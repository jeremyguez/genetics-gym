"""Level 2: rebuild the 17 stage-A score tables (one value per variant) in DuckDB from Julia's tables, the raw score
files and the level-2 linkers (level2_linkers.py).

Families (stage-A code in genetics-gym-final-main/data_preprocessing_hail/VSMs/):
  julia     AM, mcap, esm1b, gmvp, phylop, sift   Julia's per-(variant, transcript) tables -> coalesce_VSM
  plain     cadd, gpn_msa                         raw TSV -> inner join with the missense SNVs, max (no hierarchy)
  enst      mpc, polyphen, PAI3D, MisFit_D/S      raw table -> right join with the ENST linker on (variant, enst)
                                                  -> coalesce_VSM -> Hail TSV export (5 significant digits)
  cpt       cpt                                   raw CSVs + entry -> accession -> right join with the ENST + UniProt
                                                  linker on (base accession, aa_pos, aa_ref, aa_alt) -> coalesce_VSM
  popeve    popEVE, EVE, ESM_1v                   raw CSVs (NP from the file name) -> right join with the RefSeq
                                                  linker on (NP, aa_pos, aa_ref, aa_alt) -> coalesce_VSM

coalesce_VSM (coalesce_each_VSM_functions.py:9-42), per (locus, alleles) over every transcript of every gene:
negate if HIGHER_IS_LESS_DELETERIOUS, then coalesce(max over MANE rows, max over canonical rows, max over all rows);
rows with missing flags (score row not found in the linker) only enter the last tier. Hail's agg.max ignores NaN
unless every value is NaN; reproduced. Output: work_dir/level2/scores/{score}.parquet (chrom, pos, ref, alt, column),
the column as DOUBLE, or as the text Hail's TSV export wrote for the 5 scores stage B read from .tsv.bgz.

Usage: python level2_scores.py [--validate] [family ...]   (validation compares with the stage-A file of each score)
"""

from __future__ import annotations

import argparse
import os
import shutil

from common import KEYS, config, connect, key_exprs, local, log, q, reader, s, stage

# resources/constants.py: Direction.HIGHER_IS_LESS_DELETERIOUS
NEGATED = {"esm1b", "sift_score", "gpn_msa_score", "popEVE", "ESM_1v"}
KEY_SQL = ", ".join(KEYS)

# score -> (family, output column); the output column is the stage-B column of config.yaml
SCORES = {
    "AM": ("julia", "AM_score"), "mcap": ("julia", "mcap_score"), "esm1b": ("julia", "esm1b"),
    "gmvp": ("julia", "gmvp_score"), "phylop": ("julia", "phylop"), "sift": ("julia", "sift_score"),
    "cadd": ("plain", "cadd_score"), "gpn_msa": ("plain", "gpn_msa_score"),
    "mpc": ("enst", "mpc_score"), "polyphen": ("enst", "polyphen_score"), "PAI3D": ("enst", "score_PAI3D"),
    "MisFit_D": ("enst", "MisFit_D_score"), "MisFit_S": ("enst", "MisFit_S_score"),
    "cpt": ("cpt", "cpt_score"),
    "popEVE": ("popeve", "popEVE"), "EVE": ("popeve", "EVE"), "ESM_1v": ("popeve", "ESM_1v"),
}
TSV = {"mpc", "polyphen", "PAI3D", "MisFit_D", "MisFit_S"}


def hail_max(v: str, cond: str | None = None) -> str:
    """hl.agg.filter(cond & is_defined(v), hl.agg.max(v)): NaN ignored unless all values are NaN."""
    c = f"({cond}) AND " if cond else ""
    return (f"coalesce(max({v}) FILTER (WHERE {c}{v} IS NOT NULL AND NOT isnan({v})), "
            f"max({v}) FILTER (WHERE {c}{v} IS NOT NULL))")


def value(col: str) -> str:
    return f"(-1 * {q(col)})" if col in NEGATED else q(col)


def coalesce_vsm(rows: str, cols: list[str]) -> str:
    """coalesce_VSM: rows need chrom, pos, ref, alt, mane_select, canonical and the score columns."""
    aggs = ", ".join(f"coalesce({hail_max(value(c), 'mane_select')}, {hail_max(value(c), 'canonical')}, "
                     f"{hail_max(value(c))}) AS {q(c)}" for c in cols)
    return f"SELECT {KEY_SQL}, {aggs} FROM {rows} WHERE chrom IS NOT NULL GROUP BY {KEY_SQL}"


def java_e4(x: str) -> str:
    """Text of a float64 in a Hail TSV export: Java String.format("%.4e"), which rounds the shortest decimal
    representation half-up (0.881025 -> 8.8103e-01, where C printf gives 8.8102e-01). 'NA' and 'NaN' are read
    as NULL by stage B (nullstr), so they are NULL here."""
    t6 = f"printf('%.5e', {x})"
    e = f"strpos({t6}, 'e')"
    tie = f"(TRY_CAST({t6} AS DOUBLE) = {x} AND substr({t6}, {e} - 1, 1) = '5')"
    bumped = f"CAST(substr({t6}, 1, {e} - 2) || '6' || substr({t6}, {e}) AS DOUBLE)"
    return (f"CASE WHEN {x} IS NULL OR isnan({x}) THEN NULL "
            f"WHEN isinf({x}) THEN CASE WHEN {x} > 0 THEN 'Infinity' ELSE '-Infinity' END "
            f"WHEN {tie} THEN printf('%.4e', {bumped}) ELSE printf('%.4e', {x}) END")


def write_scores(cfg: dict, con, coalesced: str, names: list[str]) -> None:
    con.execute(f"CREATE OR REPLACE TEMP TABLE coalesced AS {coalesced}")
    for name in names:
        col = SCORES[name][1]
        v = java_e4(q(col)) if name in TSV else q(col)
        out = local(cfg, f"level2:scores/{name}.parquet")
        out.parent.mkdir(parents=True, exist_ok=True)
        con.execute(f"""COPY (SELECT {KEY_SQL}, {v} AS {q(col)} FROM coalesced ORDER BY {KEY_SQL})
                        TO {s(str(out))} (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 512000)""")
        n, nn = con.execute(f"SELECT count(*), count({q(col)}) FROM read_parquet({s(str(out))})").fetchone()
        log(f"wrote {out.name}: {n:,} variants, {nn:,} with a value")


def linker(cfg: dict, name: str) -> str:
    return f"read_parquet({s(str(local(cfg, f'level2:linkers/{name}.parquet')))})"


# ---------------------------------------------------------------------------------------------- julia

def family_julia(cfg: dict, con, names: list[str]) -> None:
    for name in names:
        col = SCORES[name][1]
        rows = reader(local(cfg, f"hail:julia_{name}"))
        n_multi = con.execute(f"SELECT count(*) FROM {rows} WHERE n_alleles <> 2").fetchone()[0]
        if n_multi:
            raise SystemExit(f"{name}: {n_multi} multi-allelic rows")
        write_scores(cfg, con, coalesce_vsm(rows, [col]), [name])


# ---------------------------------------------------------------------------------------------- plain

def _plain_chunk(path, start, end, i, kind, snv_dir, out_dir):
    """One byte range of the CADD / GPN-MSA file -> rows at missense SNVs (parquet part)."""
    os.environ.setdefault("POLARS_MAX_THREADS", "2")
    import io

    import polars as pl
    from bgzf import read_lines

    cols = ["chrom", "pos", "ref", "alt", "score"] + (["phred"] if kind == "cadd" else [])
    parts = []
    for text in read_lines(path, start, end):
        schema = {c: pl.Int64 if c == "pos" else pl.String for c in cols}
        df = pl.read_csv(io.BytesIO(text), separator="\t", has_header=False, comment_prefix="#", schema=schema,
                         quote_char=None)
        df = df.select((pl.lit("chr") + pl.col("chrom")).alias("chrom"), "pos", "ref", "alt", "score")
        rng = df.group_by("chrom").agg(pl.col("pos").min().alias("lo"), pl.col("pos").max().alias("hi"))
        snv = []
        for c, lo, hi in rng.iter_rows():
            f = os.path.join(snv_dir, f"{c}.parquet")
            if os.path.exists(f):
                snv.append(pl.scan_parquet(f).filter(pl.col("pos").is_between(lo, hi))
                           .select("chrom", pl.col("pos").cast(pl.Int64), "ref", "alt").collect())
        if snv:
            parts.append(df.join(pl.concat(snv), on=["chrom", "pos", "ref", "alt"], how="semi"))
    if parts:
        pl.concat(parts).write_parquet(os.path.join(out_dir, f"part-{i:05d}.parquet"))
    return sum(p.height for p in parts)


def family_plain(cfg: dict, con, names: list[str]) -> None:
    from bgzf import parallel

    snv_dir = cfg["work_dir"] / "level2" / "tmp" / "only_snp_by_chrom"
    if not snv_dir.exists():
        snv_dir.mkdir(parents=True)
        for (c,) in con.execute(f"SELECT DISTINCT chrom FROM {linker(cfg, 'only_snp')}").fetchall():
            con.execute(f"COPY (SELECT * FROM {linker(cfg, 'only_snp')} WHERE chrom = {s(c)} ORDER BY pos) "
                        f"TO {s(str(snv_dir / (c + '.parquet')))} (FORMAT parquet, ROW_GROUP_SIZE 100000)")
    for name in names:
        col = SCORES[name][1]
        uri = cfg["level2"]["raw"][name]
        raw = local(cfg, uri)
        parts = cfg["work_dir"] / "level2" / "tmp" / f"{name}_missense"
        if not (parts / "_done").exists():
            if not raw.exists():
                _stage_raw(cfg, uri)
            shutil.rmtree(parts, ignore_errors=True)
            parts.mkdir(parents=True)
            n = sum(parallel(raw, _plain_chunk, 2000, int(cfg["level2"].get("processes", 96)), name,
                             str(snv_dir), str(parts)))
            (parts / "_done").write_text(str(n))
            log(f"{name}: {n:,} raw rows at missense SNVs")
        # import_cadd.py / import_gpn-msa.py: hl.float(score); cadd keeps defined scores only;
        # coalesce_VSM_no_hierarchy: inner join with the missense SNVs, negate, max per variant
        rows = f"(SELECT chrom, pos, ref, alt, CAST(score AS DOUBLE) AS {q(col)} FROM read_parquet({s(str(parts) + '/*.parquet')}))"
        defined = f"WHERE {q(col)} IS NOT NULL" if name == "cadd" else ""
        con.execute(f"CREATE OR REPLACE TEMP TABLE raw_rows AS SELECT * FROM {rows} {defined}")
        write_scores(cfg, con, f"SELECT {KEY_SQL}, {hail_max(value(col))} AS {q(col)} FROM raw_rows "
                               f"GROUP BY {KEY_SQL}", [name])


def _stage_raw(cfg: dict, uri: str) -> None:
    """Copy a compressed raw file without decompressing it (stage() would decompress .bgz)."""
    import subprocess

    dst = local(cfg, uri)
    dst.parent.mkdir(parents=True, exist_ok=True)
    log(f"staging {uri}")
    subprocess.run(["gsutil", "-q", "-o", "GSUtil:parallel_thread_count=32", "-o",
                    "GSUtil:sliced_object_download_max_components=32", "cp", uri, str(dst)], check=True)


# ---------------------------------------------------------------------------------------------- enst

def enst_rows(cfg: dict, con, name: str) -> str:
    """Formatted VSM table of 1_import_each_VSM_to_ht/import_*.py: chrom, pos, ref, alt, enst, score columns."""
    raw = cfg["level2"]["raw"]
    if name == "mpc":   # import_mpc.py: rename mpc -> mpc_score, transcript -> enst
        return (f"SELECT chrom, pos, ref, alt, transcript AS enst, mpc AS mpc_score "
                f"FROM {reader(local(cfg, 'hail:mpc_v4'))}")
    if name == "polyphen":   # import_polyphen.py: every ENST consequence of the context HT with a PolyPhen score
        return f"SELECT chrom, pos, ref, alt, enst, polyphen_score FROM {reader(local(cfg, 'hail:polyphen'))}"
    if name == "PAI3D":   # import_pai3d.py: enst = gene_name without version, hl.float(score_PAI3D)
        path = stage(cfg, raw["pai3d"])
        return (f"SELECT chr AS chrom, CAST(pos AS INTEGER) AS pos, non_flipped_ref AS ref, "
                f"non_flipped_alt AS alt, split_part(gene_name, '.', 1) AS enst, "
                f"CAST(score_PAI3D AS DOUBLE) AS score_PAI3D "
                f"FROM read_csv({s(str(path))}, delim=',', header=true, all_varchar=true)")
    if name == "MisFit":   # import_misfit.py: chromosomes 1-22, X, Y; missing = ''
        path = stage(cfg, raw["misfit"])
        chroms = ", ".join(s(str(c)) for c in [*range(1, 23), "X", "Y"])
        return (f"SELECT 'chr' || Chrom AS chrom, CAST(Pos AS INTEGER) AS pos, Ref AS ref, Alt AS alt, "
                f"TranscriptID AS enst, CAST(MisFit_D AS DOUBLE) AS MisFit_D_score, "
                f"CAST(MisFit_S AS DOUBLE) AS MisFit_S_score "
                f"FROM read_csv({s(str(path))}, delim='\\t', header=true, quote='', nullstr='', all_varchar=true) "
                f"WHERE Chrom IN ({chroms})")
    raise KeyError(name)


def family_enst(cfg: dict, con, names: list[str]) -> None:
    groups: dict[str, list[str]] = {}
    for n in names:
        groups.setdefault("MisFit" if n.startswith("MisFit") else n, []).append(n)
    for table, members in groups.items():
        cols = ["MisFit_D_score", "MisFit_S_score"] if table == "MisFit" else [SCORES[members[0]][1]]
        con.execute(f"CREATE OR REPLACE TEMP TABLE vsm AS {enst_rows(cfg, con, table)}")
        # join_*.py: linker.join(vsm, how='right') on (locus, alleles, enst)
        con.execute(f"""CREATE OR REPLACE TEMP TABLE joined AS
            SELECT v.*, l.mane_select, l.canonical FROM vsm v
            LEFT JOIN (SELECT chrom, pos, ref, alt, enst, mane_select, canonical FROM {linker(cfg, 'enst')}) l
            USING (chrom, pos, ref, alt, enst)""")
        n_vsm, n_join, n_flag = con.execute(
            "SELECT (SELECT count(*) FROM vsm), count(*), count(mane_select) FROM joined").fetchone()
        log(f"{table}: {n_vsm:,} score rows, {n_join:,} joined, {n_flag:,} matched to the linker")
        write_scores(cfg, con, coalesce_vsm("joined", cols), members)


# ---------------------------------------------------------------------------------------------- cpt

def cpt_rows(cfg: dict) -> str:
    """import_cpt.py: aa from `mutant`, entry from the file name, hl.float(CPT1_score), left join entry -> accession."""
    raw = cfg["level2"]["raw"]
    folder = stage(cfg, raw["cpt"])
    mapping = stage(cfg, raw["cpt_entry_to_accession"])
    return f"""
        SELECT CAST(substr(mutant, 2, length(mutant) - 2) AS INTEGER) AS aa_pos, substr(mutant, 1, 1) AS aa_ref,
               right(mutant, 1) AS aa_alt, CAST(CPT1_score AS DOUBLE) AS cpt_score, m.accession AS uniprot_id
        FROM (SELECT *, split_part(regexp_extract(filename, '[^/]*$'), '.', 1) AS entry
              FROM read_csv({s(str(folder) + '/*.csv.gz')}, delim=',', header=true, quote='', nullstr='NA',
                            all_varchar=true, filename=true)) c
        LEFT JOIN read_csv({s(str(mapping))}, delim='\\t', header=true, quote='', nullstr='NA', all_varchar=true) m
            ON c.entry = m.entry_name"""


def family_cpt(cfg: dict, con, names: list[str]) -> None:
    con.execute(f"CREATE OR REPLACE TEMP TABLE vsm AS {cpt_rows(cfg)}")
    # join_cpt.py (as run: the ENST + UniProt linker): right join on (uniprot_id, aa_pos, aa_ref, aa_alt)
    con.execute(f"""CREATE OR REPLACE TEMP TABLE joined AS
        SELECT l.chrom, l.pos, l.ref, l.alt, l.mane_select, l.canonical, v.cpt_score FROM vsm v
        LEFT JOIN (SELECT chrom, pos, ref, alt, mane_select, canonical, uniprot_id, aa_pos, aa_ref, aa_alt
                   FROM {linker(cfg, 'enst_uniprot')}) l USING (uniprot_id, aa_pos, aa_ref, aa_alt)""")
    n_vsm, n_join, n_match = con.execute(
        "SELECT (SELECT count(*) FROM vsm), count(*), count(chrom) FROM joined").fetchone()
    log(f"cpt: {n_vsm:,} score rows, {n_join:,} joined, {n_match:,} matched to the linker")
    write_scores(cfg, con, coalesce_vsm("joined", ["cpt_score"]), names)


# ---------------------------------------------------------------------------------------------- popeve

def popeve_rows(cfg: dict) -> str:
    """import_popeve.py: float columns (missing = ''), aa from `mutant`, NP = file name without '.csv'."""
    folder = stage(cfg, cfg["level2"]["raw"]["popeve"])
    return f"""
        SELECT CAST(substr(mutant, 2, length(mutant) - 2) AS INTEGER) AS aa_pos, substr(mutant, 1, 1) AS aa_ref,
               right(mutant, 1) AS aa_alt, CAST(popEVE AS DOUBLE) AS popEVE, CAST(EVE AS DOUBLE) AS EVE,
               CAST("ESM-1v" AS DOUBLE) AS ESM_1v,
               regexp_extract(filename, '([^/]*)\\.csv$', 1) AS NP
        FROM read_csv({s(str(folder) + '/*.csv')}, delim=',', header=true, quote='', nullstr='', all_varchar=true,
                      filename=true)"""


def family_popeve(cfg: dict, con, names: list[str]) -> None:
    con.execute(f"CREATE OR REPLACE TEMP TABLE vsm AS {popeve_rows(cfg)}")
    # join_popeve.py: RefSeq linker right join on (NP, aa_pos, aa_ref, aa_alt); flags are RefSeq MANE / canonical
    con.execute(f"""CREATE OR REPLACE TEMP TABLE joined AS
        SELECT l.chrom, l.pos, l.ref, l.alt, l.mane_select, l.canonical, v.popEVE, v.EVE, v.ESM_1v FROM vsm v
        LEFT JOIN (SELECT chrom, pos, ref, alt, mane_select, canonical, NP, aa_pos, aa_ref, aa_alt
                   FROM {linker(cfg, 'refseq')}) l USING (NP, aa_pos, aa_ref, aa_alt)""")
    n_vsm, n_join, n_match = con.execute(
        "SELECT (SELECT count(*) FROM vsm), count(*), count(chrom) FROM joined").fetchone()
    log(f"popeve: {n_vsm:,} score rows, {n_join:,} joined, {n_match:,} matched to the linker")
    write_scores(cfg, con, coalesce_vsm("joined", [SCORES[n][1] for n in names]), names)


FAMILIES = {"julia": family_julia, "plain": family_plain, "enst": family_enst, "cpt": family_cpt,
            "popeve": family_popeve}


# ---------------------------------------------------------------------------------------------- validation

def validate(cfg: dict, con, names: list[str]) -> None:
    """Each level-2 score table vs the stage-A file stage B reads (same column; text for the TSV sources, DOUBLE
    otherwise), then both cast to FLOAT as stage B does. Stage-A rows with a NULL key are ignored (stage B drops
    them)."""
    for name in names:
        spec = cfg["level1"]["scores"][name]
        col = SCORES[name][1]
        rel = reader(stage(cfg, spec["path"]))
        keys = key_exprs(con, rel)
        theirs = (f"(SELECT {', '.join(keys)}, {q(spec['column'])} AS v FROM {rel})")
        ours = f"(SELECT {KEY_SQL}, {q(col)} AS v FROM read_parquet({s(str(local(cfg, f'level2:scores/{name}.parquet')))}))"
        r = con.execute(f"""
            WITH t AS (SELECT * FROM {theirs} WHERE chrom IS NOT NULL AND pos IS NOT NULL),
                 o AS (SELECT * FROM {ours}),
                 j AS (SELECT o.v AS a, t.v AS b, o.chrom IS NULL AS only_t, t.chrom IS NULL AS only_o
                       FROM o FULL JOIN t USING ({KEY_SQL}))
            SELECT count(*) FILTER (WHERE only_o), count(*) FILTER (WHERE only_t),
                   count(*) FILTER (WHERE NOT only_o AND NOT only_t),
                   count(*) FILTER (WHERE NOT only_o AND NOT only_t AND a IS DISTINCT FROM b),
                   count(*) FILTER (WHERE NOT only_o AND NOT only_t AND TRY_CAST(a AS FLOAT) IS DISTINCT FROM TRY_CAST(b AS FLOAT)),
                   max(abs(TRY_CAST(a AS DOUBLE) - TRY_CAST(b AS DOUBLE)))
            FROM j""").fetchone()
        log(f"{name}: only ours {r[0]:,}, only stage A {r[1]:,}, common {r[2]:,}, differing values {r[3]:,} "
            f"(as FLOAT {r[4]:,}), max |diff| {r[5]}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config")
    ap.add_argument("--validate", action="store_true", help="only compare the outputs with the stage-A files")
    ap.add_argument("--scores", help="comma-separated subset of scores")
    ap.add_argument("families", nargs="*", help=f"among {', '.join(FAMILIES)} (default: all)")
    args = ap.parse_args()
    cfg = config(args.config, level=2)
    con = connect(cfg)
    wanted = set(args.scores.split(",")) if args.scores else set(SCORES)
    fams = args.families or list(FAMILIES)
    for fam in fams:
        names = [n for n, (f, _) in SCORES.items() if f == fam and n in wanted]
        if not names:
            continue
        if not args.validate:
            log(f"family {fam}: {', '.join(names)}")
            FAMILIES[fam](cfg, con, names)
        validate(cfg, con, names)


if __name__ == "__main__":
    main()
