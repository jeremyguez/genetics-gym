"""Level 2: rebuild the stage-A transcript linkers and the variant -> gene linker from everything_raw.ht (DuckDB).

Input (config `level2.linker_source`): `context` = step1 of 1_extract_base_from_context.py rebuilt here from the
gnomAD context HT (`hail:context_coding`), or `everything_raw` = gs://missense-scoring/mutation/everything_raw.ht
(`hail:transcripts`); one row per (variant, VEP 105 transcript consequence). Plus the ENST -> UniProt TSVs.
Outputs (work_dir/level2/):

  linkers/enst.parquet       linker_missense_enst_transcript_aa.ht: transcript-level missense, ENST
                             (2_vsm_linkers_from_base.py ht_b / ht_c; ht_b = the same rows without the aa fields)
  linkers/enst_to_uniprot.parquet   enst_to_uniprot_mapping.ht (make_uniprot_linker/1_*.py, 2_*.py)
  linkers/enst_uniprot.parquet      linker_missense_enst_transcript_aa_uniprot.ht (ht_d: enst LEFT JOIN mapping)
  linkers/refseq.parquet     linker_missense_refseq_transcript_aa.ht (ht_e: transcript-level missense, NM)
  linkers/only_snp.parquet   linker_missense_only_snp.ht (ht_a: distinct variants of the ENST linker)
  linker_all.parquet         variant -> gene rows: linker_to_tsv.py (transcript-level missense, any transcript)
                             + 3_vsm_to_gene_linkers.py run_slim (gene_id LIKE 'ENSG%', unique) + concatenation

--validate compares each output with its stage-A artifact (multiset equality of all columns).
"""

from __future__ import annotations

import argparse

from common import CSQ_ORDER, config, connect, local, log, q, reader, s, stage

AA3TO1 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
          "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
          "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Sec": "U", "Pyl": "O", "Asx": "B", "Glx": "Z",
          "Xaa": "X", "Ter": "*"}
# Hail `hgvsp.first_match_in(r".*:p.(\D+)(\d+)(\D+)")` (the '.' after 'p' matches any character)
HGVSP = r".*:p.(\D+)(\d+)(\D+)"
MISSENSE = "most_severe_consequence = 'missense_variant'"
UNIPROT_CHROMS = [str(c) for c in range(1, 23)] + ["X"]


def aa_one(expr: str) -> str:
    """convert_aa_three_to_one: three-letter code -> one letter, unknown codes kept as is."""
    cases = " ".join(f"WHEN {s(k)} THEN {s(v)}" for k, v in AA3TO1.items())
    return f"CASE {expr} {cases} ELSE {expr} END"


def aa_fields() -> str:
    m = f"regexp_matches(hgvsp, {s(HGVSP)})"
    g = [f"CASE WHEN {m} THEN regexp_extract(hgvsp, {s(HGVSP)}, {i}) END" for i in (1, 2, 3)]
    return f"CAST({g[1]} AS INTEGER) AS aa_pos, {aa_one(g[0])} AS aa_ref, {aa_one(g[2])} AS aa_alt"


def out_path(cfg: dict, name: str) -> str:
    p = local(cfg, f"level2:{name}")
    p.parent.mkdir(parents=True, exist_ok=True)
    return str(p)


def copy(con, sql: str, path: str, order: str) -> None:
    con.execute(f"COPY ({sql} ORDER BY {order}) TO {s(path)} (FORMAT parquet, COMPRESSION zstd, "
                f"ROW_GROUP_SIZE 512000)")
    n = con.execute(f"SELECT count(*) FROM read_parquet({s(path)})").fetchone()[0]
    log(f"wrote {path}: {n:,} rows")


TC_COLS = ["chrom", "pos", "ref", "alt", "transcript_id", "gene_id", "gene_symbol", "protein_id", "mane_select",
           "canonical", "hgvsp", "most_severe_consequence"]


def from_context(cfg: dict, con) -> str:
    """step1 of 1_extract_base_from_context.py on `hail:context_coding` (variants with a coding consequence):
    autosomes + chrX (:58), SNVs whose trinucleotide context (trimer_from_heptamer) is ACGT (:63-66). The
    coverage, methylation and mutation-rate annotations do not filter rows (a missing mutation rate makes step1
    fail, and it did not). process_consequences adds each transcript's most severe consequence: the first term of
    CSQ_ORDER among its consequence_terms."""
    ctx = reader(local(cfg, "hail:context_coding"))
    chroms = ", ".join(s(f"chr{c}") for c in [*range(1, 23), "X"])
    trimer = "CASE WHEN length(context) = 7 THEN substr(context, 3, 3) ELSE context END"
    order = "[" + ", ".join(s(c) for c in CSQ_ORDER) + "]"
    con.execute(f"""CREATE TEMP TABLE everything_raw AS
        SELECT * FROM {ctx} WHERE chrom IN ({chroms}) AND length(ref) = 1 AND length(alt) = 1
            AND length({trimer}) = 3 AND regexp_full_match({trimer}, '[ATCG]{{3}}')""")
    n = con.execute("SELECT count(DISTINCT (chrom, pos, ref, alt)) FROM everything_raw").fetchone()[0]
    log(f"everything_raw rebuilt from the context HT: {n:,} variants")
    return f"""(SELECT chrom, pos, ref, alt, transcript_id, gene_id, gene_symbol, protein_id, mane_select,
                       canonical, hgvsp,
                       list_filter({order}, c -> list_contains(string_split(consequence_terms, '&'), c))[1]
                           AS most_severe_consequence
                FROM everything_raw)"""


def build(cfg: dict, con) -> None:
    source = cfg["level2"]["linker_source"]
    rows = from_context(cfg, con) if source == "context" else reader(local(cfg, "hail:transcripts"))
    con.execute(f"CREATE TEMP TABLE tc AS SELECT {', '.join(TC_COLS)} FROM {rows} WHERE {MISSENSE}")
    log(f"transcript-level missense rows ({source}): {con.execute('SELECT count(*) FROM tc').fetchone()[0]:,}")
    if source == "context" and local(cfg, "hail:transcripts").exists():
        er = f"(SELECT {', '.join(TC_COLS)} FROM {reader(local(cfg, 'hail:transcripts'))} WHERE {MISSENSE})"
        na, nb, ab, ba = multiset_diff(con, "tc", er, TC_COLS)
        log(f"missense transcript rows, context HT vs everything_raw.ht: {na:,} vs {nb:,}; only context {ab:,}, "
            f"only everything_raw {ba:,}")

    # duplicated (variant, transcript) keys would make Hail's distinct() keep an arbitrary row
    dup = con.execute("SELECT count(*) FROM (SELECT 1 FROM tc GROUP BY chrom, pos, ref, alt, transcript_id "
                      "HAVING count(*) > 1)").fetchone()[0]
    log(f"duplicated (variant, transcript) keys: {dup:,}")

    enst = out_path(cfg, "linkers/enst.parquet")
    copy(con, f"""SELECT chrom, pos, ref, alt, {aa_fields()}, gene_symbol, transcript_id AS enst,
                         protein_id AS ensp, gene_id AS ensg, mane_select IS NOT NULL AS mane_select,
                         canonical IS NOT NULL AS canonical
                  FROM tc WHERE transcript_id LIKE 'ENST%'""", enst, "chrom, pos, ref, alt, enst")

    copy(con, f"SELECT DISTINCT chrom, pos, ref, alt FROM read_parquet({s(enst)})",
         out_path(cfg, "linkers/only_snp.parquet"), "chrom, pos, ref, alt")

    # the folder also holds nested copies and notebook checkpoints: only the 23 files 1_uniprot_mapping_to_ht.py reads
    folder = cfg["level2"]["raw"]["enst_to_uniprot"].rstrip("/")
    files = "[" + ", ".join(s(str(stage(cfg, f"{folder}/chr{c}_ensembl_tid_to_uniprot.tsv")))
                            for c in UNIPROT_CHROMS) + "]"
    mapping = out_path(cfg, "linkers/enst_to_uniprot.parquet")
    copy(con, f"""SELECT ensembl_transcript_id,
                         coalesce(uniprot_isoform, uniprotswissprot, uniprotsptrembl) AS uniprot_isoform,
                         split_part(coalesce(uniprot_isoform, uniprotswissprot, uniprotsptrembl), '-', 1)
                             AS uniprot_id,
                         CAST(transcript_mane_select AS BOOLEAN) AS transcript_mane_select
                  FROM read_csv({files}, delim='\\t', header=true, quote='', nullstr='', all_varchar=true)""",
         mapping, "ensembl_transcript_id, uniprot_isoform")

    # Hail left join on a non-unique right key: one row per matching mapping row
    copy(con, f"""SELECT l.*, m.uniprot_isoform, m.uniprot_id, m.transcript_mane_select
                  FROM read_parquet({s(enst)}) l
                  LEFT JOIN read_parquet({s(mapping)}) m ON l.enst = m.ensembl_transcript_id""",
         out_path(cfg, "linkers/enst_uniprot.parquet"), "chrom, pos, ref, alt, enst, uniprot_isoform")

    copy(con, f"""SELECT chrom, pos, ref, alt, {aa_fields()}, gene_symbol, transcript_id AS NM,
                         protein_id AS NP, gene_id AS ncbi, mane_select IS NOT NULL AS mane_select,
                         canonical IS NOT NULL AS canonical, mane_select AS mane_ENST
                  FROM tc WHERE transcript_id LIKE 'NM%'""",
         out_path(cfg, "linkers/refseq.parquet"), "chrom, pos, ref, alt, NM")

    # linker_to_tsv.py keeps every transcript (no ENST filter); run_slim keeps Ensembl gene ids
    copy(con, "SELECT DISTINCT chrom, pos, ref, alt, gene_id AS ensg FROM tc WHERE gene_id LIKE 'ENSG%'",
         out_path(cfg, "linker_all.parquet"), "chrom, pos, ref, alt, ensg")


def multiset_diff(con, a: str, b: str, cols: list[str]) -> tuple[int, int, int, int]:
    """(rows in a, rows in b, rows of a not in b, rows of b not in a), duplicates counted. Rows are compared through
    two independent 64-bit hashes of all their columns (EXCEPT ALL on ~800M wide rows exceeds the temp space)."""
    # as text, so that int32 / int64 columns of the same values hash alike
    fwd = ", ".join(f"CAST({q(c)} AS VARCHAR)" for c in cols)
    rev = ", ".join(f"CAST({q(c)} AS VARCHAR)" for c in reversed(cols))

    def counts(rel: str) -> str:
        return (f"SELECT h1, h2, count(*) AS n FROM (SELECT hash(ROW({fwd})) AS h1, hash(ROW({rev}, 'x')) AS h2 "
                f"FROM {rel}) GROUP BY h1, h2")

    return con.execute(f"""
        WITH ca AS ({counts(a)}), cb AS ({counts(b)})
        SELECT coalesce(sum(ca.n), 0), coalesce(sum(cb.n), 0),
               coalesce(sum(greatest(coalesce(ca.n, 0) - coalesce(cb.n, 0), 0)), 0),
               coalesce(sum(greatest(coalesce(cb.n, 0) - coalesce(ca.n, 0), 0)), 0)
        FROM ca FULL JOIN cb USING (h1, h2)""").fetchone()


def validate(cfg: dict, con) -> None:
    def ours(name: str) -> str:
        return f"read_parquet({s(str(local(cfg, 'level2:' + name)))})"

    def theirs(name: str) -> str:
        return reader(local(cfg, f"hail:stage_a_{name}"))

    checks = [
        ("enst", "linker_enst_aa", ["chrom", "pos", "ref", "alt", "aa_pos", "aa_ref", "aa_alt", "gene_symbol",
                                    "enst", "ensp", "ensg", "mane_select", "canonical"]),
        ("only_snp", "linker_only_snp", ["chrom", "pos", "ref", "alt"]),
        ("enst_to_uniprot", "enst_to_uniprot", ["ensembl_transcript_id", "uniprot_isoform", "uniprot_id",
                                                "transcript_mane_select"]),
        ("enst_uniprot", "linker_enst_aa_uniprot", ["chrom", "pos", "ref", "alt", "aa_pos", "aa_ref", "aa_alt",
                                                    "gene_symbol", "enst", "ensp", "ensg", "mane_select",
                                                    "canonical", "uniprot_isoform", "uniprot_id",
                                                    "transcript_mane_select"]),
        ("refseq", "linker_refseq_aa", ["chrom", "pos", "ref", "alt", "aa_pos", "aa_ref", "aa_alt", "gene_symbol",
                                        "NM", "NP", "ncbi", "mane_select", "canonical", "mane_ENST"]),
    ]
    for mine, stage_a, cols in checks:
        mine = f"linkers/{mine}.parquet"
        na, nb, ab, ba = multiset_diff(con, ours(mine), theirs(stage_a), cols)
        log(f"{mine} vs {stage_a}: {na:,} vs {nb:,} rows; only ours {ab:,}, only stage A {ba:,}")
    keys = ["chrom", "pos", "ref", "alt", "ensg"]
    for name, uri in [("linker_all.parquet", cfg["level1"]["linker"]),
                      ("linker_SNP_ensg_only_parquet", cfg["level2"]["validation"]["linker_slim"])]:
        na, nb, ab, ba = multiset_diff(con, ours("linker_all.parquet"), reader(stage(cfg, uri)), keys)
        log(f"linker_all vs {name}: {na:,} vs {nb:,} rows; only ours {ab:,}, only stage A {ba:,}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config")
    ap.add_argument("--validate", action="store_true", help="only compare the outputs with the stage-A files")
    args = ap.parse_args()
    cfg = config(args.config, level=2)
    con = connect(cfg)
    if not args.validate:
        build(cfg, con)
    validate(cfg, con)


if __name__ == "__main__":
    main()
