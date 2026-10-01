"""Transcript modes (config `transcripts`, `assemble.py --transcripts`): per-(variant, gene) score values built from
the per-(variant, transcript) rows of the level-2 inputs.

  original  stage A: each score collapsed per variant over the transcripts of all genes, broadcast to every gene
            (assemble.py's default path, not this module)
  mane      rows = (variant, gene) where the variant is missense (VEP 105) in the gene's MANE Select ENST transcript;
            score = max over the score rows of that transcript, NULL if none
  all       rows = linker_all; score = coalesce(max over the gene's MANE Select rows, max over its canonical rows,
            max over its other rows), over the gene's transcripts in which the variant is missense (VEP 105) only;
            `{score}_tier` says which tier gave the value (1 MANE Select, 2 canonical, 3 other)

Gene and MANE / canonical flags of each score row (rows that get no gene are dropped in mane / all):
  AM, esm1b, gmvp, sift     Julia's rows, inner join with the ENST missense linker on (variant, enst)
  mpc, polyphen, PAI3D, MisFit_D, MisFit_S    the level-2 import rows, same join
  cpt                       ENST + UniProt linker on (base accession, aa): gene and flags of the ENST transcript
  popEVE, EVE, ESM_1v       RefSeq linker on (NP, aa), RefSeq MANE Select / canonical flags (a MANE Select NM is the
                            same MANE transcript as its ENST); gene: the NCBI gene id -> Ensembl gene pair given by
                            the MANE Select NM -> mane_ENST rows (1:1), else the Ensembl genes of the same variant
                            with the same gene symbol in the ENST linker
  mpc_liftover              transcript_grch37 without version = enst of the ENST linker at the same variant
cadd, gpn_msa, phylop, mcap are variant-level (one value per variant on every source row) and are not in here.

Scores keep the stage-A sign, Hail's max (NaN ignored unless all values are NaN) and, for the 5 scores stage A
exported as TSV, the 5-significant-digit text (issue 9 is not in scope), so that the modes differ only by the
transcript rule.

Cache (work_dir/transcripts/, reused by every mode): {score}.parquet = chrom, pos, ref, alt, ensg, v_mane,
v_canonical, v_any per (variant, gene) of linker_all with a kept row; {score}_dropped.parquet = variants with a
non-NULL score row not kept (no gene, or a (variant, gene) outside linker_all), used by transcript_checks.py.
"""

from __future__ import annotations

from pathlib import Path

from common import KEYS, local, log, q, reader, s, stage
from level2_scores import SCORES, TSV, cpt_rows, enst_rows, hail_max, java_e4, linker, popeve_rows, value

KEY_SQL = ", ".join(KEYS)
VARIANT_LEVEL = {"cadd", "gpn_msa", "phylop", "mcap"}
# source table -> scores read from it
GROUPS = {"AM": ["AM"], "esm1b": ["esm1b"], "gmvp": ["gmvp"], "sift": ["sift"], "mpc": ["mpc"],
          "polyphen": ["polyphen"], "PAI3D": ["PAI3D"], "MisFit": ["MisFit_D", "MisFit_S"], "cpt": ["cpt"],
          "popeve": ["popEVE", "EVE", "ESM_1v"], "mpc_liftover": ["mpc_liftover"]}
TRANSCRIPT_SCORES = [n for members in GROUPS.values() for n in members]
MODES = ("original", "mane", "all")


def column(name: str) -> str:
    return "mpc" if name == "mpc_liftover" else SCORES[name][1]


def cache(cfg: dict, name: str, suffix: str = "") -> Path:
    return cfg["work_dir"] / "transcripts" / f"{name}{suffix}.parquet"


def enst_linker(cfg: dict) -> str:
    return f"(SELECT chrom, pos, ref, alt, enst, ensg, gene_symbol, mane_select, canonical FROM {linker(cfg, 'enst')})"


def group_rows(cfg: dict, con, group: str) -> str:
    """Score rows of one source: chrom, pos, ref, alt, ensg (NULL if the row gets no gene), mane_select, canonical
    and the score columns with the stage-A sign."""
    vals = ", ".join(f"{value(column(n))} AS {q(column(n))}" for n in GROUPS[group])
    en = enst_linker(cfg)
    if group in ("AM", "esm1b", "gmvp", "sift"):
        src = reader(local(cfg, f"hail:julia_{group}"))
        return (f"SELECT v.chrom, v.pos, v.ref, v.alt, l.ensg, l.mane_select, l.canonical, {vals} "
                f"FROM {src} v LEFT JOIN {en} l USING (chrom, pos, ref, alt, enst)")
    if group in ("mpc", "polyphen", "PAI3D", "MisFit"):
        con.execute(f"CREATE OR REPLACE TEMP TABLE vsm AS {enst_rows(cfg, con, group)}")
        return (f"SELECT v.chrom, v.pos, v.ref, v.alt, l.ensg, l.mane_select, l.canonical, {vals} "
                f"FROM vsm v LEFT JOIN {en} l USING (chrom, pos, ref, alt, enst)")
    if group == "cpt":
        con.execute(f"CREATE OR REPLACE TEMP TABLE vsm AS {cpt_rows(cfg)}")
        return (f"SELECT l.chrom, l.pos, l.ref, l.alt, l.ensg, l.mane_select, l.canonical, {vals} FROM vsm v "
                f"JOIN (SELECT chrom, pos, ref, alt, ensg, mane_select, canonical, uniprot_id, aa_pos, aa_ref, aa_alt "
                f"FROM {linker(cfg, 'enst_uniprot')}) l USING (uniprot_id, aa_pos, aa_ref, aa_alt)")
    if group == "popeve":
        return popeve_group(cfg, con, vals)
    if group == "mpc_liftover":
        src = reader(local(cfg, "hail:mpc_liftover"))
        n, n_mis, kept_mis = con.execute(f"""
            SELECT count(*), count(*) FILTER (WHERE ref_allele_mismatch),
                   count(*) FILTER (WHERE ref_allele_mismatch AND l.enst IS NOT NULL)
            FROM {src} v LEFT JOIN {en} l ON v.chrom = l.chrom AND v.pos = l.pos AND v.ref = l.ref
                AND v.alt = l.alt AND split_part(v.transcript_grch37, '.', 1) = l.enst""").fetchone()
        log(f"mpc_liftover: {n:,} rows, {n_mis:,} with ref_allele_mismatch, {kept_mis:,} of them matched (kept)")
        return (f"SELECT v.chrom, v.pos, v.ref, v.alt, l.ensg, l.mane_select, l.canonical, {vals} "
                f"FROM {src} v LEFT JOIN {en} l ON v.chrom = l.chrom AND v.pos = l.pos AND v.ref = l.ref "
                f"AND v.alt = l.alt AND split_part(v.transcript_grch37, '.', 1) = l.enst")
    raise KeyError(group)


def popeve_group(cfg: dict, con, vals: str) -> str:
    rs = linker(cfg, "refseq")
    en = enst_linker(cfg)
    con.execute(f"CREATE OR REPLACE TEMP TABLE vsm AS {popeve_rows(cfg)}")
    # gene-level NCBI -> Ensembl pairs: a MANE Select NM and its mane_ENST at the same variant
    con.execute(f"""CREATE OR REPLACE TEMP TABLE ncbi_ensg AS
        SELECT DISTINCT r.ncbi, l.ensg FROM {rs} r JOIN {en} l
            ON r.chrom = l.chrom AND r.pos = l.pos AND r.ref = l.ref AND r.alt = l.alt
           AND split_part(r.mane_ENST, '.', 1) = l.enst
        WHERE r.mane_select""")
    n_pairs, n_ncbi, n_ensg = con.execute(
        "SELECT count(*), count(DISTINCT ncbi), count(DISTINCT ensg) FROM ncbi_ensg").fetchone()
    log(f"popeve: {n_pairs:,} NCBI gene -> Ensembl gene pairs from MANE Select ({n_ncbi:,} NCBI, {n_ensg:,} Ensembl)")
    if not n_pairs == n_ncbi == n_ensg:
        raise SystemExit("the MANE NCBI -> Ensembl gene pairs are not 1:1")
    con.execute(f"""CREATE OR REPLACE TEMP TABLE popeve_joined AS
        SELECT l.chrom, l.pos, l.ref, l.alt, l.ncbi, l.gene_symbol, l.mane_select, l.canonical,
               v.popEVE, v.EVE, v.ESM_1v
        FROM vsm v JOIN (SELECT chrom, pos, ref, alt, ncbi, gene_symbol, mane_select, canonical, NP, aa_pos, aa_ref,
                                aa_alt FROM {rs}) l USING (NP, aa_pos, aa_ref, aa_alt)""")
    con.execute(f"""CREATE OR REPLACE TEMP TABLE popeve_genes AS
        WITH j AS (SELECT j.*, p.ensg AS ensg_ncbi FROM popeve_joined j LEFT JOIN ncbi_ensg p USING (ncbi))
        SELECT *, CAST(NULL AS VARCHAR) AS ensg_symbol FROM j WHERE ensg_ncbi IS NOT NULL
        UNION ALL
        SELECT u.*, g.ensg AS ensg_symbol FROM (SELECT * FROM j WHERE ensg_ncbi IS NULL) u
        LEFT JOIN (SELECT DISTINCT chrom, pos, ref, alt, gene_symbol, ensg FROM {en}) g
            ON u.chrom = g.chrom AND u.pos = g.pos AND u.ref = g.ref AND u.alt = g.alt
           AND u.gene_symbol = g.gene_symbol""")
    r = con.execute("""SELECT (SELECT count(*) FROM popeve_joined), count(*) FILTER (WHERE ensg_ncbi IS NOT NULL),
                              count(*) FILTER (WHERE ensg_symbol IS NOT NULL),
                              count(*) FILTER (WHERE ensg_ncbi IS NULL AND ensg_symbol IS NULL)
                       FROM popeve_genes""").fetchone()
    log(f"popeve: {r[0]:,} RefSeq score rows; gene from the MANE NCBI pair {r[1]:,}, from the gene symbol {r[2]:,} "
        f"(rows after fan-out), no gene {r[3]:,}")
    return (f"SELECT chrom, pos, ref, alt, coalesce(ensg_ncbi, ensg_symbol) AS ensg, mane_select, canonical, {vals} "
            f"FROM popeve_genes")


def build(cfg: dict, con, names: list[str], rebuild: bool = False) -> None:
    """Per-(variant, gene) tier maxima of the transcript-level scores (cache); needs the temp table `linker`."""
    cache(cfg, "x").parent.mkdir(parents=True, exist_ok=True)
    for group, members in GROUPS.items():
        members = [n for n in members if n in names]
        if not members:
            continue
        if not rebuild and all(cache(cfg, n).exists() and cache(cfg, n, "_dropped").exists() for n in members):
            log(f"transcript rows {group}: cached")
            continue
        con.execute(f"""CREATE OR REPLACE TEMP TABLE tr AS
            SELECT r.*, l.ensg IS NOT NULL AS kept FROM ({group_rows(cfg, con, group)}) r
            LEFT JOIN (SELECT chrom, pos, ref, alt, ensg FROM linker) l USING (chrom, pos, ref, alt, ensg)""")
        n, n_gene, n_kept = con.execute(
            "SELECT count(*), count(ensg), count(*) FILTER (WHERE kept) FROM tr").fetchone()
        log(f"transcript rows {group}: {n:,} score rows at a variant, {n_gene:,} with a gene, {n_kept:,} kept "
            f"(gene's (variant, gene) in linker_all); dropped {n - n_kept:,}")
        for name in members:
            col = q(column(name))
            for suffix, sql in [
                ("", f"SELECT {KEY_SQL}, ensg, {hail_max(col, 'mane_select')} AS v_mane, "
                     f"{hail_max(col, 'canonical')} AS v_canonical, {hail_max(col)} AS v_any "
                     f"FROM tr WHERE kept GROUP BY {KEY_SQL}, ensg"),
                ("_dropped", f"SELECT {KEY_SQL} FROM tr GROUP BY {KEY_SQL} "
                             f"HAVING bool_or(NOT kept AND {col} IS NOT NULL)")]:
                out = cache(cfg, name, suffix)
                tmp = out.with_name(out.name + ".partial")
                con.execute(f"COPY ({sql}) TO {s(str(tmp))} (FORMAT parquet, COMPRESSION zstd, "
                            f"ROW_GROUP_SIZE 512000)")
                tmp.rename(out)
            a, b, c = con.execute(f"SELECT count(*), count(v_mane), count(v_any) FROM read_parquet({s(str(cache(cfg, name)))})"
                                  ).fetchone()
            d = con.execute(f"SELECT count(*) FROM read_parquet({s(str(cache(cfg, name, '_dropped')))})").fetchone()[0]
            log(f"  {name}: {a:,} (variant, gene) pairs, {b:,} with a MANE value, {c:,} with a value; "
                f"{d:,} variants with dropped non-NULL rows")


def mode_rows(cfg: dict, con, mode: str) -> None:
    """Temp table `rows` (chrom, pos, ref, alt, ensg) of a transcript mode; needs the temp table `linker`."""
    if mode == "all":
        con.execute("CREATE TEMP TABLE rows AS SELECT chrom, CAST(pos AS BIGINT) AS pos, ref, alt, ensg FROM linker")
    else:
        mane = f"(SELECT * FROM {enst_linker(cfg)} WHERE mane_select)"
        con.execute(f"CREATE TEMP TABLE rows AS SELECT DISTINCT chrom, CAST(pos AS BIGINT) AS pos, ref, alt, ensg "
                    f"FROM {mane}")
        n_multi = con.execute(f"SELECT count(*) FROM (SELECT ensg FROM {mane} GROUP BY ensg "
                              f"HAVING count(DISTINCT enst) > 1)").fetchone()[0]
        log(f"genes with more than one MANE Select ENST: {n_multi:,}")


def mode_score_table(cfg: dict, con, name: str, mode: str) -> tuple[str, list[str]]:
    """Temp table t_{name} keyed by (variant, ensg) with the mode's FLOAT value (and its tier in mode all)."""
    v = "v_mane" if mode == "mane" else "coalesce(v_mane, v_canonical, v_any)"
    final = f"TRY_CAST({java_e4('v')} AS FLOAT)" if name in TSV else "CAST(v AS FLOAT)"
    where = "WHERE v_mane IS NOT NULL" if mode == "mane" else ""
    tier = (f", CAST(CASE WHEN {q(name)} IS NULL THEN NULL WHEN v_mane IS NOT NULL THEN 1 "
            f"WHEN v_canonical IS NOT NULL THEN 2 ELSE 3 END AS TINYINT) AS {q(name + '_tier')}"
            if mode == "all" else "")
    con.execute(f"""CREATE TEMP TABLE {q('t_' + name)} AS
        SELECT {KEY_SQL}, ensg, {q(name)}{tier} FROM (
            SELECT {KEY_SQL}, ensg, v_mane, v_canonical, {final} AS {q(name)} FROM (
                SELECT {KEY_SQL}, ensg, v_mane, v_canonical, {v} AS v
                FROM read_parquet({s(str(cache(cfg, name)))}) {where}))""")
    return "t_" + name, [name] + ([name + "_tier"] if mode == "all" else [])


def mode_count_table(cfg: dict, con, cohort: str, uri: str, mode: str) -> str:
    """gnomAD observed / expected per (variant, gene) from the missense_variant ENST rows of the gene: mane = the
    row of the gene's MANE Select ENST; all = MANE Select row, else canonical rows, else any row (max)."""
    rel = reader(stage(cfg, uri), parts="part-*.parquet")
    base = f"""SELECT CAST("locus.contig" AS VARCHAR) AS chrom, CAST("locus.position" AS BIGINT) AS pos,
                      CAST(alleles[1] AS VARCHAR) AS ref, CAST(alleles[2] AS VARCHAR) AS alt,
                      CAST(gene_id AS VARCHAR) AS ensg, CAST(transcript AS VARCHAR) AS transcript, canonical,
                      mane_select, TRY_CAST(observed AS FLOAT) AS o, TRY_CAST(expected AS FLOAT) AS e
               FROM {rel}
               WHERE annotation = 'missense_variant' AND CAST(transcript AS VARCHAR) LIKE 'ENST%'"""
    obs, exp = q("observed_" + cohort), q("expected_" + cohort)
    if mode == "mane":
        sql = f"""SELECT c.chrom, c.pos, c.ref, c.alt, c.ensg, max(o) AS {obs}, max(e) AS {exp}
                  FROM ({base}) c JOIN (SELECT * FROM {enst_linker(cfg)} WHERE mane_select) m
                    ON c.chrom = m.chrom AND c.pos = m.pos AND c.ref = m.ref AND c.alt = m.alt
                   AND c.transcript = m.enst AND c.ensg = m.ensg
                  GROUP BY ALL"""
    else:
        def tiered(x: str) -> str:
            return (f"CASE WHEN bool_or(mane_select) THEN max({x}) FILTER (WHERE mane_select) "
                    f"WHEN bool_or(canonical) THEN max({x}) FILTER (WHERE canonical) ELSE max({x}) END")
        sql = f"SELECT {KEY_SQL}, ensg, {tiered('o')} AS {obs}, {tiered('e')} AS {exp} FROM ({base}) GROUP BY ALL"
    con.execute(f"CREATE TEMP TABLE {q('c_' + cohort)} AS {sql}")
    return "c_" + cohort
