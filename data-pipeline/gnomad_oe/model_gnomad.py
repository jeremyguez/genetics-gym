"""Missense expected counts with the gnomAD constraint pipeline models refitted on a cohort.

Follows gnomad-constraint `create_observed_and_possible_ht` + `build_models` +
`apply_models`; checked against the official v4.1.1 training table
(gs://gnomad/v4.1.1/constraint/training_data/), whose counts and models it matches:
  - training sites: MANE Select synonymous sites, possible/observed as in apply
    (AN% > low_cov_cutoff, PASS common variants removed)
  - plateau: per genomic region and CpG status, linear regression of the proportion
    observed on mu over (context, ref, alt, methylation_level) groups of sites with
    AN% >= high_cov_cutoff (unweighted unless --weighted); groups without any
    observed variant are left out, as Hail's linreg drops their missing y
  - coverage model: linear regression, over AN% values in [low_cov_cutoff + 1,
    high_cov_cutoff), of observed / (scale * sum(mu)), with scale = observed /
    sum(mu) on high coverage sites; the autosome/PAR model is applied to all regions
  - expected per missense site: plateau(mu) * coverage correction
Cohorts (--cohort):
  - v4:  the sites of --inputs as they are: all gnomAD v4.1.1 exomes (validation against the
         release models) or a sample-level cohort folder of prep_nonukb_inputs.py (new_v2s, old_v2)
  - new: site-level definition, v4.1.1 sites minus any site present in gnomAD v2 or UKB exomes
         (needs v2_keys/ and ukb_keys/ in --inputs; not used by run.sh)
"""

import argparse
import json
import time

import numpy as np
import polars as pl
from model_polars import build_sites
from paths import INPUTS

KEY = ["chrom", "pos", "ref_orig", "alt_orig"]


def lstsq(x, y, w=None):
    w = np.sqrt(np.ones_like(x) if w is None else w)
    return np.linalg.lstsq(np.column_stack([np.ones_like(x), x]) * w[:, None], y * w, rcond=None)[0]


def build_models(train, p, weighted):
    high = train.filter(pl.col("an_pct") >= p["high_cov_cutoff"])
    grouped = high.group_by("region", "context", "ref", "alt", "methylation_level", "cpg", "mu").agg(
        obs=pl.sum("observed"), n=pl.len()
    ).filter(pl.col("obs") > 0)
    rows = []
    for (region, cpg), g in grouped.group_by("region", "cpg"):
        a, b = lstsq(g["mu"].to_numpy(), (g["obs"] / g["n"]).to_numpy(), g["n"].to_numpy() if weighted else None)
        rows.append({"region": region, "cpg": cpg, "intercept": a, "slope": b})
    plateau = pl.DataFrame(rows).sort("region", "cpg")

    auto = train.filter(pl.col("region") == "autosome_or_par")
    auto_high = auto.filter(pl.col("an_pct") >= p["high_cov_cutoff"])
    scale = auto_high["observed"].sum() / auto_high["mu"].sum()
    low = (
        auto.filter((pl.col("an_pct") > 0) & (pl.col("an_pct") < p["high_cov_cutoff"]))
        .group_by("an_pct")
        .agg(oe=pl.sum("observed") / (scale * pl.sum("mu")))
    )
    cov = lstsq(low["an_pct"].cast(pl.Float64).to_numpy(), low["oe"].to_numpy())
    return plateau, (float(cov[0]), float(cov[1]))


def official(p):
    rows = [
        {"region": r, "cpg": k == "cpg", "off_intercept": v[0], "off_slope": v[1]}
        for r, m in p["plateau"].items() for k, v in m.items()
    ]
    return pl.DataFrame(rows)


def main(args):
    t0 = time.time()
    p = json.load(open(args.params))
    sites = build_sites(args, p, csqs=("missense_variant", "synonymous_variant"))
    if args.cohort == "new":
        for name in ("v2_keys", "ukb_keys"):
            keys = pl.scan_parquet(f"{args.inputs}/{name}/*.parquet").select(
                "chrom", "pos", ref_orig="ref", alt_orig="alt"
            ).unique()
            sites = sites.join(keys, on=KEY, how="anti")
    sites = sites.collect()
    train = sites.filter(pl.col("csq") == "synonymous_variant").unique(KEY)
    print(f"cohort {args.cohort}: {sites.height:,} site rows, {train.height:,} training sites "
          f"({time.time() - t0:.1f}s)")

    plateau, cov = build_models(train, p, args.weighted)
    print(plateau.join(official(p), on=["region", "cpg"], how="left").with_columns(
        intercept_ratio=pl.col("intercept") / pl.col("off_intercept"),
        slope_ratio=pl.col("slope") / pl.col("off_slope"),
    ).select("region", "cpg", "intercept", "slope", "intercept_ratio", "slope_ratio"))
    off_cov = p["cov_model"]
    print(f"coverage model: intercept={cov[0]:.6g} slope={cov[1]:.6g}  "
          f"(release: {off_cov[0]:.6g}, {off_cov[1]:.6g})")

    cov_corr = (
        pl.when(pl.col("an_pct") >= p["high_cov_cutoff"]).then(1.0)
        .otherwise(cov[0] + cov[1] * pl.col("an_pct"))
    )
    mis = (
        sites.filter(pl.col("csq") == "missense_variant")
        .drop("expected", "cov_corr")
        .join(plateau, on=["region", "cpg"], how="left")
        .with_columns(cov_corr=cov_corr)
        .with_columns(expected=(pl.col("intercept") + pl.col("slope") * pl.col("mu")) * pl.col("cov_corr"))
        .select(KEY + ["transcript", "gene", "region", "an_pct", "mu", "cpg", "cov_corr", "observed", "expected"])
    )
    tx = mis.group_by("transcript").agg(
        pl.first("gene"), pl.first("chrom"), obs=pl.sum("observed"), possible=pl.len(), exp=pl.sum("expected")
    ).with_columns(oe=pl.col("obs") / pl.col("exp"))

    if args.compare:
        ref = pl.read_csv(args.compare, separator="\t").select(
            "transcript", ref_obs="obs", ref_exp="exp", ref_possible="possible"
        )
        both = tx.filter(pl.col("transcript").str.starts_with("ENST")).join(ref, on="transcript").with_columns(
            group=pl.when(pl.col("chrom").is_in(["chrX", "chrY"])).then(pl.col("chrom")).otherwise(pl.lit("autosomes"))
        )
        print(f"\n== per transcript vs {args.compare}")
        for (g,), d in sorted(both.group_by("group"), key=lambda x: x[0][0]):
            r = d["exp"] / d["ref_exp"]
            print(f"  {g:9s} n={d.height:>6,}  possible identical={(d['possible'] == d['ref_possible']).mean():.4f}  "
                  f"obs identical={(d['obs'] == d['ref_obs']).mean():.4f}  exp ratio median={r.median():.4f}  "
                  f"p1={r.quantile(0.01):.4f}  p99={r.quantile(0.99):.4f}  "
                  f"sum ratio={d['exp'].sum() / d['ref_exp'].sum():.4f}")
    if args.sites_out:
        mis.write_parquet(args.sites_out)
    if args.tx_out:
        tx.sort("chrom", "gene").write_csv(args.tx_out, separator="\t")
    if args.models_out:
        plateau.with_columns(cov_intercept=cov[0], cov_slope=cov[1]).write_csv(args.models_out, separator="\t")
    print(f"total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", choices=["v4", "new"], required=True)
    ap.add_argument("--inputs", default=INPUTS)
    ap.add_argument("--params", default=f"{INPUTS}/model_params_v4.1.1.json")
    ap.add_argument("--mu", default=f"{INPUTS}/gnomad.v4.1.1.mutation_rate.tsv")
    ap.add_argument("--region", default=None, help="restrict to chrom:start-end")
    ap.add_argument("--weighted", action="store_true")
    ap.add_argument("--compare", default=None, help="per-transcript TSV (transcript, obs, exp, possible)")
    ap.add_argument("--sites-out", default=None)
    ap.add_argument("--tx-out", default=None)
    ap.add_argument("--models-out", default=None)
    ap.set_defaults(autosomes_only=False, xy_denom="sex_aware",
                    meth_x_hi=3, meth_y_hi=3, meth_par_hi=5)
    main(ap.parse_args())
