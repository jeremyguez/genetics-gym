"""Assemble the analysis table in one DuckDB pass.

rows    = the variant -> gene linker (one row per missense SNV x Ensembl gene)
scores  = each source deduplicated to one value per variant (max), as FLOAT, broadcast to every gene
means   = per-gene mean of each score over the gene's rows with a value (DOUBLE, stored as FLOAT)
labels  = each benchmark normalised to TRUE / FALSE and reduced to one value per variant (bool_or)
counts  = gnomAD observed / expected on the canonical MANE Ensembl missense annotation, max per variant

This is transcript mode `original`. Modes `mane` and `all` (`--transcripts`, see transcript_scores.py) change the
rows (mane), the transcript-level scores and the counts to per-(variant, gene) values; variant-level scores and
labels are unchanged.
"""

from __future__ import annotations

import argparse

import transcript_scores as ts
from common import KEYS, bool_expr, config, connect, key_exprs, log, q, reader, s, stage

COHORT_FILTER = ("canonical AND mane_select AND annotation = 'missense_variant' "
                 "AND CAST(transcript AS VARCHAR) LIKE 'ENST%'")


def score_table(con, cfg: dict, name: str, spec: dict) -> str:
    path = stage(cfg, spec["path"])
    rel = reader(path)
    keys = key_exprs(con, rel)
    con.execute(f"""CREATE TEMP TABLE {q('s_' + name)} AS
        SELECT chrom, pos, ref, alt, max(v) AS {q(name)} FROM (
            SELECT {', '.join(keys)}, TRY_CAST({q(spec['column'])} AS FLOAT) AS v FROM {rel})
        WHERE chrom IS NOT NULL AND pos IS NOT NULL AND ref IS NOT NULL AND alt IS NOT NULL
        GROUP BY ALL""")
    return "s_" + name


def label_table(con, cfg: dict, name: str, spec: dict) -> str:
    path = stage(cfg, spec["path"])
    rel = reader(path)
    keys = key_exprs(con, rel)
    con.execute(f"""CREATE TEMP TABLE {q('l_' + name)} AS
        SELECT chrom, pos, ref, alt, bool_or(v) AS {q(name)} FROM (
            SELECT {', '.join(keys)}, {bool_expr(spec['column'])} AS v FROM {rel})
        WHERE chrom IS NOT NULL AND pos IS NOT NULL AND ref IS NOT NULL AND alt IS NOT NULL
        GROUP BY ALL""")
    return "l_" + name


def count_table(con, cfg: dict, cohort: str, uri: str) -> str:
    path = stage(cfg, uri)
    rel = reader(path, parts="part-*.parquet")
    con.execute(f"""CREATE TEMP TABLE {q('c_' + cohort)} AS
        SELECT CAST("locus.contig" AS VARCHAR) AS chrom, CAST("locus.position" AS BIGINT) AS pos,
               CAST(alleles[1] AS VARCHAR) AS ref, CAST(alleles[2] AS VARCHAR) AS alt,
               max(TRY_CAST(observed AS FLOAT)) AS {q('observed_' + cohort)},
               max(TRY_CAST(expected AS FLOAT)) AS {q('expected_' + cohort)}
        FROM {rel} WHERE {COHORT_FILTER} GROUP BY ALL""")
    return "c_" + cohort


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config")
    ap.add_argument("--level", type=int, choices=[1, 2], help="input level (default: `level` of config.yaml)")
    ap.add_argument("--transcripts", choices=ts.MODES, help="transcript mode (default: `transcripts` of config.yaml)")
    ap.add_argument("--rebuild-transcripts", action="store_true",
                    help="recompute the per-(variant, gene) cache of modes mane / all")
    ap.add_argument("--out", help="output parquet (default: work_dir/output/analysis_table[_level2].parquet in mode "
                                  "original, analysis_table_{mode}.parquet otherwise)")
    args = ap.parse_args()
    cfg = config(args.config, level=args.level)
    mode = args.transcripts or cfg.get("transcripts", "original")
    if mode not in ts.MODES:
        raise SystemExit(f"unknown transcript mode {mode!r}")
    name = ("analysis_table" + ("_level2" if cfg["level"] == 2 else "")) if mode == "original" else \
        f"analysis_table_{mode}"
    out = args.out or str(cfg["work_dir"] / "output" / f"{name}.parquet")
    log(f"level {cfg['level']} inputs, transcript mode {mode}")
    (cfg["work_dir"] / "output").mkdir(parents=True, exist_ok=True)
    con = connect(cfg)

    linker = reader(stage(cfg, cfg["linker"]))
    con.execute(f"CREATE TEMP TABLE linker AS SELECT chrom, pos, ref, alt, ensg FROM {linker}")
    n = con.execute("SELECT count(*) FROM linker").fetchone()[0]
    log(f"linker: {n:,} (variant, gene) rows")
    rows = "linker"
    if mode != "original":
        ts.build(cfg, con, [c for c in cfg["scores"] if c in ts.TRANSCRIPT_SCORES], rebuild=args.rebuild_transcripts)
        ts.mode_rows(cfg, con, mode)
        rows = "rows"
        n = con.execute("SELECT count(*) FROM rows").fetchone()[0]
        log(f"mode {mode}: {n:,} (variant, gene) rows")

    # (table, its columns, keyed by (variant, gene) rather than by variant)
    sources: list[tuple[str, list[str], bool]] = []
    tiers: list[str] = []
    for c, spec in cfg["scores"].items():
        if mode != "original" and c in ts.TRANSCRIPT_SCORES:
            t, cols = ts.mode_score_table(cfg, con, c, mode)
            sources.append((t, cols, True))
            tiers += cols[1:]
        else:
            sources.append((score_table(con, cfg, c, spec), [c], False))
        log(f"score {c}")
    for c, spec in cfg["labels"].items():
        sources.append((label_table(con, cfg, c, spec), [c], False))
        log(f"label {c}")
    for cohort, uri in cfg["counts"].items():
        cols = [f"observed_{cohort}", f"expected_{cohort}"]
        if mode == "original":
            sources.append((count_table(con, cfg, cohort, uri), cols, False))
        else:
            sources.append((ts.mode_count_table(cfg, con, cohort, uri, mode), cols, True))
        log(f"counts {cohort}")

    scores = list(cfg["scores"])
    joins = "\n".join(f"LEFT JOIN {q(t)} USING ({', '.join(KEYS + (['ensg'] if by_gene else []))})"
                      for t, _, by_gene in sources)
    cols = [c for _, cs, _ in sources for c in cs]
    con.execute(f"""CREATE TEMP TABLE wide AS
        SELECT {rows}.chrom, {rows}.pos, {rows}.ref, {rows}.alt, {rows}.ensg, {', '.join(q(c) for c in cols)}
        FROM {rows} {joins}""")
    log("joined")
    means = ", ".join(f"CAST(avg({q(c)}) FILTER (WHERE {q(c)} IS NOT NULL AND NOT isnan({q(c)})) AS FLOAT) "
                      f"AS {q(c + '_mean')}" for c in scores)
    con.execute(f"CREATE TEMP TABLE gene_means AS SELECT ensg, {means} FROM wide GROUP BY ensg")
    labels = list(cfg["labels"])
    counts = [c for cohort in cfg["counts"] for c in (f"observed_{cohort}", f"expected_{cohort}")]
    order = ["chrom", "pos", "ref", "alt", "ensg", *scores, *[c + "_mean" for c in scores], *labels, *counts, *tiers]
    select = ", ".join("CAST(w.pos AS BIGINT) AS pos" if c == "pos"
                       else f"g.{q(c)}" if c.endswith("_mean") else f"w.{q(c)}" for c in order)
    con.execute(f"""COPY (SELECT {select} FROM wide w LEFT JOIN gene_means g USING (ensg)
                          ORDER BY w.chrom, w.pos, w.ref, w.alt, w.ensg)
                    TO {s(out)} (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 512000)""")
    m = con.execute(f"SELECT count(*) FROM read_parquet({s(out)})").fetchone()[0]
    log(f"wrote {out}: {m:,} rows x {len(order)} columns")
    if m != n:
        raise SystemExit(f"row count {m:,} differs from the {rows} table's {n:,}")


if __name__ == "__main__":
    main()
