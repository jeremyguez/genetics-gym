"""gnomAD v4.1.1 missense expected counts per site and per MANE transcript, in Polars.

Mirrors gnomad-constraint `apply_models` for missense sites:
  - possible: MANE Select missense SNVs with exome AN% > low_cov_cutoff, minus sites
    whose exome variant is PASS with AF > max_af (matches the release exactly;
    non-PASS and AC = 0 variants stay possible)
  - observed: exome variant with (AC > 0 & PASS & AF <= max_af)
  - expected: (slope * mu + intercept)[region, cpg] * coverage correction, with
    separate plateau models for autosomes/PAR, chrX non-PAR and chrY non-PAR
  - AN% denominator: 2 * all samples on autosomes/PAR, 2 * XX + XY on chrX non-PAR,
    XY on chrY non-PAR (the release matches only with these sex-aware denominators)
Autosomal sites come from the `everything` table; chrX/chrY sites from the
dedicated export, whose raw methylation score is binned here.
Compares the per-transcript sums to the release when --release is given.
"""

import argparse
import json
import time

import polars as pl
from paths import INPUTS

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
SITE_COLS = ["chrom", "pos", "ref_orig", "alt_orig", "context", "ref", "alt", "cpg",
             "methylation_level", "transcript", "gene", "region"]


def meth_level(raw, hi, lo):
    raw = raw.fill_null(0)
    return (
        pl.when(pl.col("cpg") & (raw > hi)).then(2)
        .when(pl.col("cpg") & (raw > lo)).then(1)
        .otherwise(0)
        .cast(pl.Int32)
    )


def load_sites(args, csqs=("missense_variant",)):
    auto = (
        pl.scan_parquet(f"{args.inputs}/everything_mane.parquet")
        .filter(pl.col("csq").is_in(csqs) & pl.col("chrom").is_in(AUTOSOMES))
        .with_columns(region=pl.lit("autosome_or_par"))
    )
    frames = [auto.select(SITE_COLS + ["csq"])]
    if not args.autosomes_only:
        x_hi, y_hi, par_hi = args.meth_x_hi, args.meth_y_hi, args.meth_par_hi
        xy = pl.scan_parquet(f"{args.inputs}/sex_chroms_mane.parquet").filter(
            pl.col("csq").is_in(csqs)
        ).with_columns(
            methylation_level=pl.when(pl.col("in_par")).then(meth_level(pl.col("meth_raw"), par_hi, 0))
            .when(pl.col("chrom") == "chrX").then(meth_level(pl.col("meth_raw"), x_hi, 0))
            .otherwise(meth_level(pl.col("meth_raw"), y_hi, 0)),
            region=pl.when(pl.col("in_par")).then(pl.lit("autosome_or_par"))
            .when(pl.col("chrom") == "chrX").then(pl.lit("chrx_nonpar"))
            .otherwise(pl.lit("chry_nonpar")),
        )
        frames.append(xy.select(SITE_COLS + ["csq"]))
    sites = pl.concat(frames)
    if args.region:
        chrom, rng = args.region.split(":")
        start, end = map(int, rng.split("-"))
        sites = sites.filter((pl.col("chrom") == chrom) & pl.col("pos").is_between(start, end))
    return sites


def build_sites(args, p, csqs=("missense_variant",)):
    denom = int(open(f"{args.inputs}/an_denominator.txt").read())
    mu = pl.read_csv(args.mu, separator="\t").select(
        "context", "ref", "alt", pl.col("methylation_level").cast(pl.Int32), "mu"
    ).lazy()
    plateau = pl.DataFrame(
        [
            {"region": r, "cpg": k == "cpg", "intercept": v[0], "slope": v[1]}
            for r, m in p["plateau"].items() for k, v in m.items()
        ]
    ).lazy()
    an = pl.scan_parquet(f"{args.inputs}/exomes_an/*.parquet")
    ex = pl.scan_parquet(f"{args.inputs}/exomes_sites/*.parquet").select(
        "chrom", "pos", pl.col("ref").alias("ref_orig"), pl.col("alt").alias("alt_orig"),
        keep=((pl.col("ac") > 0) & pl.col("pass") & (pl.col("af") <= p["max_af"])).fill_null(False),
        common=(pl.col("pass") & (pl.col("af") > p["max_af"])).fill_null(False),
    )

    n = p["an_sample_counts"]
    x_denom, y_denom = {
        "total": (denom, denom),
        "sex_aware": (2 * n["XX"] + n["XY"], n["XY"]),
        "xy_diploid": (2 * n["XX"] + n["XY"], 2 * n["XY"]),
    }[args.xy_denom]
    an_denom = (
        pl.when(pl.col("region") == "chrx_nonpar").then(x_denom)
        .when(pl.col("region") == "chry_nonpar").then(y_denom)
        .otherwise(denom)
    )
    an_pct = (pl.col("an") / an_denom * 100).floor().cast(pl.Int32)
    cov_corr = (
        pl.when(pl.col("an_pct") == 0).then(0.0)
        .when(pl.col("an_pct") >= p["high_cov_cutoff"]).then(1.0)
        .otherwise(p["cov_model"][1] * pl.col("an_pct") + p["cov_model"][0])
    )
    return (
        load_sites(args, csqs)
        .join(an, on=["chrom", "pos"], how="inner")
        .with_columns(an_pct=an_pct)
        .filter(pl.col("an_pct") > p["low_cov_cutoff"])
        .join(ex, on=["chrom", "pos", "ref_orig", "alt_orig"], how="left")
        .filter(~pl.col("common").fill_null(False))
        .with_columns(
            observed=pl.col("keep").fill_null(False).cast(pl.Int32),
            in_exomes=pl.col("keep").is_not_null(),
        )
        .join(mu, on=["context", "ref", "alt", "methylation_level"], how="left")
        .join(plateau, on=["region", "cpg"], how="left")
        .with_columns(cov_corr=cov_corr)
        .with_columns(
            expected=(pl.col("slope") * pl.col("mu") + pl.col("intercept")) * pl.col("cov_corr")
        )
        .drop("intercept", "slope", "keep", "common")
    )


def compare(tx, release):
    rel = (
        pl.scan_csv(release, separator="\t", null_values="NA", infer_schema_length=0)
        .filter(pl.col("mane_select") == "true")
        .select(
            "transcript",
            rel_obs=pl.col("mis.obs").cast(pl.Float64),
            rel_possible=pl.col("mis.possible").cast(pl.Float64),
            rel_exp=pl.col("mis.exp").cast(pl.Float64),
        )
        .collect()
    )
    tx = tx.join(rel, on="transcript", how="left")
    both = tx.drop_nulls(["rel_exp"]).filter(pl.col("transcript").str.starts_with("ENST")).with_columns(
        group=pl.when(pl.col("chrom").is_in(["chrX", "chrY"])).then(pl.col("chrom"))
        .otherwise(pl.lit("autosomes"))
    )
    for g, d in sorted(both.group_by("group"), key=lambda x: x[0][0]):
        print(f"== {g[0]}: {d.height:,} transcripts with a release value")
        for c in ["possible", "obs", "exp"]:
            a, b = d[c].cast(pl.Float64), d[f"rel_{c}"]
            rd = (a - b).abs() / b.abs().clip(lower_bound=1e-12)
            print(
                f"  {c:9s} sum ratio={a.sum() / b.sum():.6f}  exact={(a == b).mean():.3f}  "
                f"within 1e-4={(rd < 1e-4).mean():.3f}  max rel diff={rd.max():.2e}"
            )
    return tx


def main(args):
    t0 = time.time()
    p = json.load(open(args.params))
    sites = build_sites(args, p).collect()
    print(f"sites: {sites.height:,}  ({time.time() - t0:.1f}s)  missing mu: {sites['mu'].null_count()}")
    if args.sites_out:
        sites.write_parquet(args.sites_out)

    tx = sites.group_by("transcript").agg(
        pl.first("gene"),
        pl.first("chrom"),
        obs=pl.sum("observed"),
        possible=pl.len(),
        exp=pl.sum("expected"),
    )
    if args.release:
        tx = compare(tx, args.release)
    if args.tx_out:
        tx.write_csv(args.tx_out, separator="\t")
    print(f"total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", default=INPUTS)
    ap.add_argument("--params", default=f"{INPUTS}/model_params_v4.1.1.json")
    ap.add_argument("--mu", default=f"{INPUTS}/gnomad.v4.1.1.mutation_rate.tsv")
    ap.add_argument("--release", default=f"{INPUTS}/gnomad.v4.1.1.constraint_metrics.tsv")
    ap.add_argument("--region", default=None)
    ap.add_argument("--autosomes-only", action="store_true")
    ap.add_argument("--meth-x-hi", type=int, default=3)
    ap.add_argument("--meth-y-hi", type=int, default=3)
    ap.add_argument("--meth-par-hi", type=int, default=5)
    ap.add_argument("--xy-denom", choices=["total", "sex_aware", "xy_diploid"], default="sex_aware")
    ap.add_argument("--sites-out", default=None)
    ap.add_argument("--tx-out", default=None)
    main(ap.parse_args())
