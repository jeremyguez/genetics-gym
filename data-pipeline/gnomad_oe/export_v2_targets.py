"""Per-variant observed/expected of gnomad_old_v2 and gnomad_new_v2, keyed like the Genetics Gym table.

gnomad_new_v2 is the new_v2s cohort of prep_nonukb_inputs.py, gnomad_old_v2 the old_v2 cohort.
This table is the --gnomad-v2 source of `ggym data build`.

Output columns: chrom, pos, ref, alt, ensg, observed_gnomad_old_v2, expected_gnomad_old_v2,
observed_gnomad_new_v2, expected_gnomad_new_v2 (null where a variant is outside a cohort's
possible set).  ref/alt are the genomic alleles; ensg comes from the MANE transcript.
"""

import argparse

import polars as pl
from paths import RESULTS


def load(path, name):
    return pl.scan_parquet(path).select(
        "chrom", "pos", pl.col("ref_orig").alias("ref"), pl.col("alt_orig").alias("alt"), "transcript",
        pl.col("observed").cast(pl.Float32).alias(f"observed_{name}"),
        pl.col("expected").cast(pl.Float32).alias(f"expected_{name}"),
    )


def main(args):
    tx = pl.read_csv(args.tx_map, separator="\t").select("transcript", pl.col("gene_id").alias("ensg")).unique()
    key = ["chrom", "pos", "ref", "alt", "transcript"]
    df = (load(args.old, "gnomad_old_v2").join(load(args.new, "gnomad_new_v2"), on=key, how="full", coalesce=True)
          .join(tx.lazy(), on="transcript", how="left").drop("transcript").collect())
    print(f"rows {df.height:,}  missing ensg {df['ensg'].is_null().sum():,}")
    df.write_parquet(args.out, compression="zstd")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--old", default=f"{RESULTS}/mis_sites_gw_old_v2.parquet")
    ap.add_argument("--new", default=f"{RESULTS}/mis_sites_gw_new_v2s.parquet")
    ap.add_argument("--tx-map", default=f"{RESULTS}/mane_transcript_gene_id.tsv")
    ap.add_argument("--out", default=f"{RESULTS}/gnomad_v2_targets_by_variant.parquet")
    main(ap.parse_args())
