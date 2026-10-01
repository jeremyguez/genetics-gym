"""Sanity checks of the transcript modes (README.md, 'Transcript modes'), on the three assembled tables.

(a) variants with a single gene: mode all must equal mode original unless the variant has score rows dropped in
    mode all (no gene, or a gene outside linker_all); other differences are listed as exceptions
(b) rows (and variants) per mode
(c) per column: rows whose value changes original -> all and original -> mane (on the mane rows), non-NULL counts
(d) variants whose MANE Select transcripts of two or more genes contain the variant (several mane rows)
plus the tier of the mode-all values. Writes work_dir/output/transcript_checks.tsv.

Usage: python transcript_checks.py [--config C] [--original analysis_table_level2.parquet]
"""

from __future__ import annotations

import argparse

import polars as pl
from common import KEYS, config, connect, log, q, s
from transcript_scores import TRANSCRIPT_SCORES, cache

KEY_SQL = ", ".join(KEYS)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config")
    ap.add_argument("--original", help="mode-original table (default: work_dir/output/analysis_table_level2.parquet)")
    ap.add_argument("--report", help="TSV (default: work_dir/output/transcript_checks.tsv)")
    args = ap.parse_args()
    cfg = config(args.config, level=2)
    out = cfg["work_dir"] / "output"
    paths = {"original": args.original or str(out / "analysis_table_level2.parquet"),
             "mane": str(out / "analysis_table_mane.parquet"), "all": str(out / "analysis_table_all.parquet")}
    con = connect(cfg)
    for mode, p in paths.items():
        con.execute(f"CREATE VIEW {mode}_t AS SELECT * FROM read_parquet({s(p)})")
    scores = list(cfg["scores"])
    counts = [c for cohort in cfg["counts"] for c in (f"observed_{cohort}", f"expected_{cohort}")]
    cols = scores + [c + "_mean" for c in scores] + counts
    tscores = [c for c in scores if c in TRANSCRIPT_SCORES]

    # (b) and (d)
    for mode in paths:
        n, v = con.execute(f"SELECT count(*), count(DISTINCT ({KEY_SQL})) FROM {mode}_t").fetchone()
        log(f"(b) {mode}: {n:,} rows, {v:,} variants")
    v2, r2 = con.execute(f"""SELECT count(*), sum(n) FROM (SELECT count(*) AS n FROM mane_t GROUP BY {KEY_SQL}
                             HAVING count(*) > 1)""").fetchone()
    log(f"(d) variants in the MANE Select transcripts of 2+ genes: {v2:,} ({r2:,} mane rows)")

    # (c) original vs all (same rows), original vs mane (mane rows)
    sel = ", ".join(f"o.{q(c)} AS {q('o_' + c)}, a.{q(c)} AS {q('a_' + c)}" for c in cols)
    con.execute(f"""CREATE TEMP TABLE oa AS
        SELECT o.chrom, o.pos, o.ref, o.alt, o.ensg, {sel},
               count(*) OVER (PARTITION BY o.chrom, o.pos, o.ref, o.alt) = 1 AS single
        FROM original_t o JOIN all_t a USING ({KEY_SQL}, ensg)""")
    sel = ", ".join(f"o.{q(c)} AS {q('o_' + c)}, m.{q(c)} AS {q('m_' + c)}" for c in cols)
    con.execute(f"CREATE TEMP TABLE om AS SELECT {sel} FROM original_t o JOIN mane_t m USING ({KEY_SQL}, ensg)")
    n_all = con.execute("SELECT count(*) FROM oa").fetchone()[0]
    n_mane = con.execute("SELECT count(*) FROM om").fetchone()[0]
    log(f"joined: original x all {n_all:,} rows, original x mane {n_mane:,} rows")

    def stats(table: str, x: str) -> dict:
        aggs = ", ".join(f"count({q('o_' + c)}), count({q(x + '_' + c)}), "
                         f"count(*) FILTER (WHERE {q('o_' + c)} IS DISTINCT FROM {q(x + '_' + c)})" for c in cols)
        r = con.execute(f"SELECT {aggs} FROM {table}").fetchone()
        return {c: r[3 * i: 3 * i + 3] for i, c in enumerate(cols)}

    sa, sm = stats("oa", "a"), stats("om", "m")
    rows = []
    for c in cols:
        rows.append({"column": c, "orig_nonnull": sa[c][0], "all_nonnull": sa[c][1], "all_changed": sa[c][2],
                     "all_changed_pct": round(100 * sa[c][2] / n_all, 3), "orig_nonnull_on_mane_rows": sm[c][0],
                     "mane_nonnull": sm[c][1], "mane_changed": sm[c][2],
                     "mane_changed_pct": round(100 * sm[c][2] / n_mane, 3)})

    # (a) single-gene variants
    n_single = con.execute("SELECT count(*) FROM oa WHERE single").fetchone()[0]
    log(f"(a) rows of single-gene variants: {n_single:,}")
    extra = {}
    for c in scores:
        o, a = q("o_" + c), q("a_" + c)
        if c in tscores:
            dropped = f"read_parquet({s(str(cache(cfg, c, '_dropped')))})"
        else:
            dropped = f"(SELECT {KEY_SQL} FROM oa WHERE false)"
        r = con.execute(f"""
            SELECT count(*), count(d.chrom),
                   count(*) FILTER (WHERE d.chrom IS NULL AND {a} < {o}),
                   count(*) FILTER (WHERE d.chrom IS NULL AND {a} > {o}),
                   count(*) FILTER (WHERE d.chrom IS NULL AND ({a} IS NULL) <> ({o} IS NULL))
            FROM (SELECT {KEY_SQL}, {o}, {a} FROM oa WHERE single AND {o} IS DISTINCT FROM {a}) x
            LEFT JOIN {dropped} d USING ({KEY_SQL})""").fetchone()
        extra[c] = {"single_differ": r[0], "single_differ_dropped_rows": r[1], "single_exceptions": r[0] - r[1],
                    "exc_lower": r[2], "exc_higher": r[3], "exc_null_pattern": r[4]}
        log(f"(a) {c}: {r[0]:,} single-gene rows differ, {r[1]:,} at variants with dropped rows, "
            f"{r[0] - r[1]:,} exceptions (all < original {r[2]:,}, all > original {r[3]:,}, NULL pattern {r[4]:,})")
        if r[0] - r[1]:
            ex = con.execute(f"""SELECT x.* FROM (SELECT {KEY_SQL}, ensg, {o}, {a} FROM oa
                                 WHERE single AND {o} IS DISTINCT FROM {a}) x
                                 ANTI JOIN {dropped} d USING ({KEY_SQL}) LIMIT 3""").fetchall()
            log(f"    examples: {ex}")

    # tiers of mode all
    for c in tscores:
        t = q(c + "_tier")
        r = con.execute(f"SELECT count(*) FILTER (WHERE {t} = 1), count(*) FILTER (WHERE {t} = 2), "
                        f"count(*) FILTER (WHERE {t} = 3), count(*) FILTER (WHERE {t} IS NULL) FROM all_t").fetchone()
        extra[c].update({"tier_mane": r[0], "tier_canonical": r[1], "tier_other": r[2], "tier_null": r[3]})

    rep = pl.DataFrame(rows).join(
        pl.DataFrame([{"column": c, **v} for c, v in extra.items()]), on="column", how="left")
    report = args.report or str(out / "transcript_checks.tsv")
    rep.write_csv(report, separator="\t")
    with pl.Config(tbl_rows=100, tbl_cols=30, tbl_width_chars=250):
        print(rep)
    log(f"wrote {report}")


if __name__ == "__main__":
    main()
