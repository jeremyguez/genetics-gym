"""Compare the rebuilt table with Greg's, column by column on (chrom, pos, ref, alt, ensg).

Floats: equal, or within --tol (absolute); NULL must match NULL. Writes a TSV report.
"""

from __future__ import annotations

import argparse

import polars as pl

KEYS = ["chrom", "pos", "ref", "alt", "ensg"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("ours")
    ap.add_argument("target")
    ap.add_argument("--report", default="compare_report.tsv")
    ap.add_argument("--tol", type=float, default=0.0)
    args = ap.parse_args()
    ours = pl.read_parquet(args.ours)
    cols = [c for c in ours.columns if c not in KEYS]
    target = pl.read_parquet(args.target, columns=KEYS + cols)
    print(f"ours {ours.height:,} rows, target {target.height:,} rows", flush=True)
    j = ours.join(target, on=KEYS, how="full", suffix="__t", coalesce=True, nulls_equal=True)
    only_ours = j.filter(pl.col(cols[0] + "__t").is_null() & pl.col(cols[0]).is_not_null()).height
    print(f"joined {j.height:,} rows", flush=True)
    rows = []
    for c in cols:
        a, b = j[c], j[c + "__t"]
        null_diff = int((a.is_null() != b.is_null()).sum())
        if a.dtype.is_float() or b.dtype.is_float():
            d = (a.cast(pl.Float64) - b.cast(pl.Float64)).abs()
            n_diff = int((d > args.tol).sum()) + null_diff
            max_d = d.max()
        else:
            n_diff = int((a != b).fill_null(False).sum()) + null_diff
            max_d = None
        rows.append({"column": c, "rows_differing": n_diff, "null_pattern_differs": null_diff,
                     "max_abs_diff": max_d, "non_null_target": int(b.is_not_null().sum())})
    rep = pl.DataFrame(rows)
    rep.write_csv(args.report, separator="\t")
    with pl.Config(tbl_rows=100, tbl_width_chars=160):
        print(rep)
    bad = rep.filter(pl.col("rows_differing") > 0)
    print(f"{len(cols) - bad.height} / {len(cols)} columns identical; rows only in ours: {only_ours:,}; "
          f"rows: ours {ours.height:,} vs target {target.height:,}")


if __name__ == "__main__":
    main()
