"""De novo observed / expected count benchmarks of the manuscript (reorg_check/scripts/build_denovo_oe.py), without
and with the gnomAD v4.1.3 ridge regional mutation rate.

Expected de novo count of a MANE Select missense site in N trios: 2 N mu on autosomes and PAR, 1.5 N mu on chrX
non-PAR, chrY left out; mu is the gnomAD v4.1.1 rate of the site's context, substitution and methylation level; N is
the synonymous-calibrated number of trios of build_denovo_oe.py. Observed: the case de novo variants of the binary
benchmark (one per variant).
  OUT/mu/{dd,asd,chd}_oe_mu.parquet         the manuscript's expected counts
  OUT/mu_ridge/{dd,asd,chd}_oe_mu.parquet   times the ridge rate of the site's 1-kb window for its context
                                            (rr_positions.parquet of h7_bundle_exp.py; 1 where there is none, which
                                            includes chrX), as applied to the gnomAD expected counts
The files of both folders carry the same dataset names, so that the scripts of the manuscript read either.

Usage: python build_denovo_oe_rr.py <mis_sites_v4.1.1.parquet> <core/benchmarks.parquet> <rr_positions.parquet> <out>
"""

import sys
from pathlib import Path

import polars as pl

KEY = ["chrom", "pos", "ref", "alt"]
N_TRIOS = {"dd": 31058, "asd": 14831, "chd": 2423}
LABELS = {"dd": ("DDD O/E (gnomAD mu)", "developmental disorders"),
          "asd": ("ASD O/E (gnomAD mu)", "autism"),
          "chd": ("CHD O/E (gnomAD mu)", "congenital heart disease")}


def main() -> None:
    sites_path, bench_path, rr_path, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
    rr = pl.read_parquet(rr_path).select(pl.col("chrom").cast(pl.Utf8), pl.col("pos").cast(pl.Int32), "rr")
    assert rr.select(pl.struct("chrom", "pos").is_duplicated().any()).item() is False
    sites = (pl.scan_parquet(sites_path)
             .filter(pl.col("region") != "chry_nonpar")
             .select("chrom", "pos", pl.col("ref_orig").alias("ref"), pl.col("alt_orig").alias("alt"), "region", "mu")
             .unique(subset=KEY, keep="first")
             .with_columns(ploidy=pl.when(pl.col("region") == "chrx_nonpar").then(1.5).otherwise(2.0))
             .collect()
             .join(rr, on=["chrom", "pos"], how="left"))
    auto = pl.col("chrom").is_in([f"chr{i}" for i in range(1, 23)])
    print(f"sites {sites.height:,}; with a ridge rate {sites['rr'].is_not_null().mean():.4f} "
          f"(autosomes {sites.filter(auto)['rr'].is_not_null().mean():.4f}, "
          f"chrX {sites.filter(pl.col('chrom') == 'chrX')['rr'].is_not_null().mean():.4f}); rate quantiles "
          f"{[round(sites['rr'].quantile(q), 3) for q in (0.01, 0.5, 0.99)]}", flush=True)
    sites = sites.with_columns(pl.col("rr").fill_null(1.0))
    bench = pl.read_parquet(bench_path, columns=KEY + [f"y__{c}" for c in N_TRIOS])
    for version, factor in (("mu", pl.lit(1.0)), ("mu_ridge", pl.col("rr"))):
        (out / version).mkdir(parents=True, exist_ok=True)
        for c, n in N_TRIOS.items():
            cases = bench.filter(pl.col(f"y__{c}") == 1).select(KEY).unique().with_columns(observed=pl.lit(1.0))
            d = (sites.join(cases, on=KEY, how="left")
                 .select(KEY + [pl.col("observed").fill_null(0.0),
                                (pl.col("ploidy") * n * pl.col("mu") * factor).alias("expected")]))
            d.write_parquet(out / version / f"{c}_oe_mu.parquet")
            label, disease = LABELS[c]
            how = "" if version == "mu" else " times the gnomAD v4.1.3 ridge regional rate"
            (out / version / f"{c}_oe_mu.parquet.yaml").write_text(
                f"name: {c}_oe_mu\nlabel: {label}\n"
                f"description: De novo missense variants in the {disease} cases vs the gnomAD v4.1.1 mutation-rate "
                f"expectation{how} (2 N mu, N = {n:,} synonymous-calibrated trios)\n")
            print(f"{version} {c}: sites {d.height:,}, O {d['observed'].sum():,.0f} of {cases.height:,} case "
                  f"variants, E {d['expected'].sum():,.1f}, O/E {d['observed'].sum() / d['expected'].sum():.3f}",
                  flush=True)


if __name__ == "__main__":
    main()
