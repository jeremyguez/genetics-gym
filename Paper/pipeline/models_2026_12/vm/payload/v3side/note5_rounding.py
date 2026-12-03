"""Supplementary Note 5.4: how much the reconstruction of the new-cohort counts depends on its approximations.

AC_new = max(0, AC_nonUKB - round(AC_v2 x f)), f = 83,645 / 125,748 (gnomad_oe/prep_nonukb_inputs.py, new_v2s).
A variant with an expected count is observed in the new cohort when AC_new > 0 and it passes the filters (variants
above AF 0.1% have no expected count). Alternatives, with the expected counts unchanged:
  unrounded  observed when AC_nonUKB - AC_v2 x f > 0
  full_v2    every gnomAD v2 allele assumed in the non-UKB subset: AC_nonUKB - AC_v2 > 0
  expected   probability of observation, P(K < AC_nonUKB) with K ~ Binomial(AC_v2, f) the number of v2 alleles
             in the non-UKB subset
For each, the status changes (overall, singletons, doubletons) and the depletion of the top 5% (within genes and
genome-wide) of the 18 methods and CHIVES on the rows scored by all of them (inner merge, as Fig. 4 / Note 7.5).

Usage: GGYM_DATA=<root> python note5_rounding.py EXTRACT_DIR CHIVES_SCORES OUT_DIR
"""

import json
import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy.stats import binom, spearmanr

from geneticsgym.data.bundle import get_bundle
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import load_universes, method_data, universe_genes
from geneticsgym.metrics.depletion import depletion, topq_weights

EX, CHIVES, OUT = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
OUT.mkdir(parents=True, exist_ok=True)
F = 83645 / 125748
KEY = ["chrom", "pos", "ref", "alt"]


def norm(df):
    return df.with_columns(pl.col("chrom").cast(pl.Utf8).str.replace("^chr", ""), pl.col("pos").cast(pl.Int64))


bundle = get_bundle(None)
uni = norm(bundle.scan_universe().select(*KEY, "gnomad_obs", "gnomad_exp").collect()).with_row_index("row")
nu = norm(pl.read_parquet(f"{EX}/nonukb/*.parquet")).unique(KEY)
v2 = norm(pl.read_parquet(f"{EX}/v2/*.parquet")).unique(KEY)
d = (uni.join(nu, on=KEY, how="left").join(v2, on=KEY, how="left").sort("row")
     .with_columns(pl.col("ac").fill_null(0), pl.col("ac_v2").fill_null(0), pl.col("pass").fill_null(False)))
assert d.height == bundle.universe_rows

ac, acv2, ps = d["ac"].to_numpy().astype(float), d["ac_v2"].to_numpy().astype(float), d["pass"].to_numpy()
exp = d["gnomad_exp"].fill_null(np.nan).to_numpy().astype(float)
obs_bundle = d["gnomad_obs"].fill_null(0).to_numpy().astype(float)
has_exp = np.isfinite(exp) & (exp > 0)
raw = ac - np.round(acv2 * F)
status = {
    "main": ((raw > 0) & ps).astype(float),
    "unrounded": ((ac - acv2 * F > 0) & ps).astype(float),
    "full_v2": ((ac - acv2 > 0) & ps).astype(float),
    "expected": np.where(ps & (ac > 0), binom.cdf(ac - 1, acv2.astype(int), F), 0.0),
}

# one row per variant for the counts (the universe has one row per variant and gene)
first = d.select(pl.struct(KEY).is_first_distinct()).to_series().to_numpy()
v = has_exp & first
main = status["main"]
stats = {
    "variants_with_expected": int(v.sum()),
    "agreement_with_bundle": float((main[has_exp] == (obs_bundle[has_exp] > 0)).mean()),
    "observed_main": int(main[v].sum()),
    "observed_with_v2_carrier": int((main[v] * (acv2[v] > 0)).sum()),
    "nonukb_carried_with_v2_carrier": int(((ac[v] > 0) & (acv2[v] > 0) & ps[v]).sum()),
    "floor_applied": int(((raw[v] < 0) & (ac[v] > 0)).sum()),
}
for name in ("unrounded", "full_v2"):
    s = status[name]
    stats[f"{name}_gained"] = int(((s[v] > 0) & (main[v] == 0)).sum())
    stats[f"{name}_lost"] = int(((s[v] == 0) & (main[v] > 0)).sum())
stats["expected_sum"] = float(status["expected"][v].sum())
for k, label in ((1, "singletons"), (2, "doubletons")):
    m = v & (ac == k) & ps
    stats[f"{label}_nonukb"] = int(m.sum())
    stats[f"{label}_with_v2_carrier"] = int((m & (acv2 > 0)).sum())
    stats[f"{label}_unobserved_main"] = int((m & (main == 0)).sum())
    stats[f"{label}_unrounded_flip"] = int((m & (status["unrounded"] != main)).sum())
    stats[f"{label}_full_v2_flip"] = int((m & (status["full_v2"] != main)).sum())
    stats[f"{label}_mean_abs_expected_minus_main"] = float(np.abs(status["expected"][m] - main[m]).mean())
print(json.dumps(stats, indent=1), flush=True)
(OUT / "status.json").write_text(json.dumps(stats, indent=1))

methods = mreg.resolve([f"CHIVES={CHIVES}:score", "all"], bundle)
arr = load_universes([method_data(m, bundle) for m in methods])
names = [m.name for m in methods]
pool = np.logical_and.reduce([np.isfinite(arr[n]) for n in names]) & has_exp
gene = universe_genes(bundle)
e = np.where(pool, exp, 0.0)
rows = []
for n in names:
    s = np.where(pool, arr[n], np.nan)
    for metric, g in (("depletion_wg@0.95", gene), ("depletion@0.95", None)):
        w = topq_weights(s, 0.95, g)
        for name, o in status.items():
            o = np.where(pool, o, 0.0)
            rho = float(o.sum() / e.sum())
            rows.append({"method": n, "metric": metric, "status": name, "depletion": depletion(w, o, e, rho)})
    print(n, flush=True)
res = pl.DataFrame(rows)
res.write_csv(OUT / "depletion.tsv", separator="\t")
summary = []
for metric in ("depletion_wg@0.95", "depletion@0.95"):
    base = res.filter((pl.col("metric") == metric) & (pl.col("status") == "main")).sort("method")["depletion"]
    for name in ("unrounded", "full_v2", "expected"):
        alt = res.filter((pl.col("metric") == metric) & (pl.col("status") == name)).sort("method")["depletion"]
        diff = (alt - base).to_numpy()
        summary.append({"metric": metric, "status": name, "spearman": float(spearmanr(base, alt).statistic),
                        "max_abs_change": float(np.abs(diff).max()), "mean_change": float(diff.mean())})
pl.DataFrame(summary).write_csv(OUT / "summary.tsv", separator="\t")
print(pl.DataFrame(summary))
