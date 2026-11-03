"""Export per-variant observed/expected missense counts of the gnomAD new cohort (new_v2s).

Source: export_v2_targets.py output (gnomad_v2_targets_by_variant.parquet).
Keeps chrom, pos, ref, alt, ensg and the new-cohort counts renamed to observed/expected.
Processed one chromosome at a time to bound memory.
"""

import argparse
import os

import polars as pl
import pyarrow as pa
import pyarrow.parquet as pq
from paths import RESULTS

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]

SCHEMA = pa.schema([
    ("chrom", pa.dictionary(pa.int8(), pa.string())),
    ("pos", pa.int32()),
    ("ref", pa.dictionary(pa.int8(), pa.string())),
    ("alt", pa.dictionary(pa.int8(), pa.string())),
    ("ensg", pa.dictionary(pa.int32(), pa.string())),
    ("observed", pa.uint8()),
    ("expected", pa.float32()),
])


def load(src: str, chrom: str) -> pl.DataFrame:
    # The source repeats every chrX/chrY variant with a null ensg; such a row is dropped
    # whenever the same variant also has a row with an ensg.
    return (
        pl.scan_parquet(src)
        .filter(pl.col("chrom") == chrom)
        .select(
            "chrom", "pos", "ref", "alt", "ensg",
            pl.col("observed_gnomad_new_v2").cast(pl.UInt8).alias("observed"),
            pl.col("expected_gnomad_new_v2").cast(pl.Float32).alias("expected"),
        )
        .filter(pl.col("ensg").is_not_null() | (pl.col("ensg").count().over("pos", "ref", "alt") == 0))
        .unique(["pos", "ref", "alt", "ensg"])
        .sort("pos", "ref", "alt", "ensg")
        .collect()
    )


def main(args) -> None:
    src_chroms = set(pl.scan_parquet(args.src).select(pl.col("chrom").unique()).collect()["chrom"])
    missing = src_chroms - set(CHROMS)
    if missing:
        raise SystemExit(f"unexpected contigs in source: {sorted(missing)}")

    n = n_var = obs = 0
    exp = 0.0
    with pq.ParquetWriter(args.out, SCHEMA, compression="zstd", compression_level=22,
                          use_dictionary=["chrom", "ref", "alt", "ensg"]) as w:
        for c in CHROMS:
            df = load(args.src, c)
            if df.height == 0:
                continue
            w.write_table(df.to_arrow().cast(SCHEMA), row_group_size=1_000_000)
            var = df.unique(["pos", "ref", "alt"]).filter(pl.col("expected").is_not_null())
            n += df.height
            n_var += var.height
            obs += int(var["observed"].sum() or 0)
            exp += float(var["expected"].sum() or 0.0)
            print(f"{c}: {df.height:,} rows", flush=True)
            del df, var
    print(f"total rows {n:,}  unique variants with expected {n_var:,}  observed {obs:,}  "
          f"expected {exp:,.0f}  O/E {obs / exp:.4f}")
    print(f"written {args.out} ({os.path.getsize(args.out) / 1e6:.1f} MB)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=f"{RESULTS}/gnomad_v2_targets_by_variant.parquet")
    ap.add_argument("--out", default=f"{RESULTS}/gnomad_new_observed_expected_missense.parquet")
    main(ap.parse_args())
