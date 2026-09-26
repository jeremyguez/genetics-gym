"""Create demo user inputs from an installed data bundle.

    python examples/make_demo_inputs.py [--out demo_inputs]

Writes:
  avg_am_popeve.parquet     a new "method": mean of the genome-wide percentile ranks
                            of AlphaMissense and popEVE (chrom, pos, ref, alt, ensg, score)
  noisy_am_chr22.tsv.gz     a partial method in another format: chr22 only, "chr"
                            prefixes, no ensg, and LOWER = more deleterious
  clinvar_constrained.tsv   a custom benchmark: ClinVar variants in the 25% most
                            LoF-constrained genes (chrom, pos, ref, alt, is_pos)

The first file needs the full bundle; the other two only need core.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import polars as pl

from geneticsgym.data.bundle import get_bundle


def pct_rank(x: np.ndarray) -> np.ndarray:
    out = np.full(x.size, np.nan, dtype=np.float32)
    ok = np.isfinite(x)
    out[ok] = pl.Series(x[ok]).rank("average").to_numpy() / ok.sum()
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="demo_inputs")
    ap.add_argument("--data", default=None)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    b = get_bundle(a.data)
    genes = b.genes.select("gene", "ensg")

    if b.has_full:
        avg = (pct_rank(b.universe_column("AM")) + pct_rank(b.universe_column("popEVE"))) / 2
        parts = []
        for p in b.universe_files:
            keys = pl.read_parquet(p["path"], columns=["chrom", "pos", "ref", "alt", "gene"])
            s = avg[p["offset"]:p["offset"] + p["n_rows"]]
            parts.append(keys.with_columns(pl.Series("score", s)).filter(pl.col("score").is_not_nan()))
        df = (pl.concat(parts).join(genes, on="gene", how="left")
              .select(pl.col("chrom").str.replace("^chr", ""), "pos", "ref", "alt", "ensg", "score"))
        df.write_parquet(out / "avg_am_popeve.parquet")
        print(f"avg_am_popeve.parquet: {df.height:,} rows")

    bench = b.scan_benchmarks().select("chrom", "pos", "ref", "alt", "ensg", "AM", "y__clinvar").collect()
    rng = np.random.default_rng(1)
    chr22 = (bench.filter(pl.col("chrom").cast(pl.Utf8).str.contains("22$") & pl.col("AM").is_not_null())
             .unique(subset=["chrom", "pos", "ref", "alt"]))
    noisy = -(chr22["AM"].to_numpy() + rng.normal(0, 0.15, chr22.height))
    (chr22.select(pl.concat_str(pl.lit("chr"), pl.col("chrom").cast(pl.Utf8).str.replace("^chr", ""))
                  .alias("CHROM"), pl.col("pos").alias("POS"), pl.col("ref").alias("REF"), pl.col("alt").alias("ALT"))
     .with_columns(pl.Series("my_score", noisy))
     .write_csv(out / "noisy_am_chr22.tsv.gz", separator="\t", compression="gzip"))
    print(f"noisy_am_chr22.tsv.gz: {chr22.height:,} rows (lower = more deleterious)")

    g = b.genes.filter(pl.col("loeuf").is_not_null())
    top = g.filter(pl.col("loeuf") <= g["loeuf"].quantile(0.25))["ensg"]
    cv = (bench.filter(pl.col("y__clinvar").is_not_null() & pl.col("ensg").is_in(top.implode()))
          .select(pl.col("chrom").cast(pl.Utf8).str.replace("^chr", ""), "pos", "ref", "alt",
                  pl.col("y__clinvar").alias("is_pos"))
          .unique(subset=["chrom", "pos", "ref", "alt"]))
    cv.write_csv(out / "clinvar_constrained.tsv", separator="\t")
    print(f"clinvar_constrained.tsv: {cv.height:,} variants ({cv['is_pos'].sum():,} pathogenic)")


if __name__ == "__main__":
    main()
