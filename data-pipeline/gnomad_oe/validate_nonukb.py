"""Compare our per-transcript missense counts with gnomAD's own non-UKB constraint table."""

import sys

import polars as pl

ours_path, gnomad_path = sys.argv[1], sys.argv[2]
chrom = sys.argv[3] if len(sys.argv) > 3 else "chr20"
g = pl.read_csv(gnomad_path, separator="\t", null_values="NA")
o = pl.read_csv(ours_path, separator="\t").filter((pl.col("chrom") == chrom) | pl.lit(chrom == "all"))
j = o.join(g, on="transcript", suffix="_g")
print(f"{j.height} genes on {chrom}")
for c in ("possible", "obs", "exp"):
    ratio = j[c] / j[f"{c}_g"]
    close = (ratio - 1).abs().lt(0.01).mean()
    print(f"{c:9s} total ours/gnomad={j[c].sum() / j[f'{c}_g'].sum():.4f}  "
          f"median ratio={ratio.median():.4f}  within 1%={close:.3f}")
