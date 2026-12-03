"""Paired tests of the method comparisons stated in Supplementary Notes 3.6, 3.7 and 7.5 (Supplementary Table 8),
and balanced ClinVar re-drawn with 21 seeds (Note 7.5).

Every test compares two methods on the rows scored by all the methods of the run that reported the values
(inner merge), with the selection of that run:
  - gnomAD depletion (genome-wide or within-gene top q): one-sided z-test of D_a - D_b with the delta method
    clustered on genes (`depletion_paired`, as `ggym compare`), reported two-sided;
  - enrichment (genome-wide top q, cutoffs of the run; or within-gene top q): bootstrap of genes (variants of a
    gene resampled together, 10,000 replicates) of log(E_a / E_b), two-sided P, 95% CI of E_a / E_b.

Runs (method sets and the results file whose values and cutoffs are reproduced):
  note7  CHIVES + the 18 published methods              side/note7_cohorts            top 5% and 10%
  fig5   the four models of Fig. 5 + the 18             current-top10/fig5/evaluation top 10%
  extra  the four models, CHIVES-supp(-noAF), the 18,   side/extra/fig5_extra_evaluation top 5%
         the seven additional predictors

Usage: GGYM_DATA=<root> python sigtests.py WORK OUT_DIR
  WORK holds paper/fig5/<model>/<model>_scores.parquet, extra7/<name>.parquet, supp/<name>_scores.parquet and
  results/{note7,fig5_top10,extra}.tsv.
"""

import math
import os
import sys
from pathlib import Path

import numpy as np
import polars as pl

from geneticsgym.data.bundle import get_bundle
from geneticsgym.datasets import registry as dreg
from geneticsgym.engine.frame import arrays, balance_parent, build_frame, restrict_inner
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import load_universes, method_data
from geneticsgym.analyses.population import load_universe
from geneticsgym.metrics.depletion import depletion_paired, in_top_percentile, topq_weights

WORK, OUT = Path(sys.argv[1]), Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)
N_BOOT = 10_000
MODELS = ["featmodel", "featmodel10", "vsmmodel", "featmodel_vsm"]
EXTRA = ["VEST4", "BayesDel_noAF", "BayesDel_addAF", "ClinPred", "MetaRNN", "VARITY_R", "VARITY_R_LOO"]
AF_INPUT = ["BayesDel_addAF", "ClinPred", "MetaRNN"]
SUPP = ["CHIVES_supp", "CHIVES_supp_noAF"]
COHORTS = ["dd", "chd", "asd", "schema", "epi25", "asc"]
bundle = get_bundle(None)
PUBLISHED = [m.name for m in mreg.resolve("all", bundle)]


def model(n, name=None):
    return f"{name or n}={WORK / 'paper' / 'fig5' / n / f'{n}_scores.parquet'}:score"


RUNS = {
    "note7": [model("featmodel_vsm", "CHIVES"), "all"],
    "fig5": [*(model(n) for n in MODELS), "all"],
    "extra": [*(model(n) for n in MODELS), *(f"{n}={WORK / 'supp' / f'{n}_scores.parquet'}:score" for n in SUPP),
              "all", *(f"{n}={WORK / 'extra7' / f'{n}.parquet'}:score" for n in EXTRA)],
}
RESULTS = {"note7": "note7.tsv", "fig5": "fig5_top10.tsv", "extra": "extra.tsv"}


def best(res, dataset, metric, among):
    r = res.filter((pl.col("dataset") == dataset) & (pl.col("metric") == metric) & pl.col("method").is_in(among))
    return r.sort("value", descending=True)["method"][0]


def tests_for(run, res):
    """(dataset, metric, a, b, claim) of the run."""
    t = []
    if run == "note7":
        for m in ("depletion_wg@0.95", "depletion@0.95"):
            t.append(("gnomad", m, "CHIVES", best(res, "gnomad", m, PUBLISHED), "CHIVES vs best published"))
        for q in ("0.95", "0.9"):
            for d in COHORTS:
                t.append((d, f"enrichment@{q}", "CHIVES", best(res, d, f"enrichment@{q}", PUBLISHED),
                          "CHIVES vs best published"))
            m = f"enrichment_wg@{q}"
            t.append(("clinvar_balanced", m, "CHIVES", best(res, "clinvar_balanced", m, PUBLISHED),
                      "CHIVES vs best published"))
            if best(res, "clinvar_balanced", m, PUBLISHED) != "AM":
                t.append(("clinvar_balanced", m, "CHIVES", "AM", "CHIVES vs AlphaMissense"))
    elif run == "fig5":
        for m in ("depletion_wg@0.9", "depletion@0.9"):
            t.append(("gnomad", m, "featmodel_vsm", best(res, "gnomad", m, PUBLISHED), "CHIVES vs best published"))
            t.append(("gnomad", m, "featmodel_vsm", "vsmmodel", "CHIVES vs methods only"))
        for d in ("dd", "chd", "schema"):
            t.append((d, "enrichment@0.9", "featmodel_vsm", best(res, d, "enrichment@0.9", PUBLISHED),
                      "CHIVES vs best published"))
            t.append((d, "enrichment@0.9", "featmodel_vsm", "vsmmodel", "CHIVES vs methods only"))
        t.append(("clinvar_balanced", "enrichment_wg@0.9", "featmodel_vsm",
                  best(res, "clinvar_balanced", "enrichment_wg@0.9", PUBLISHED), "CHIVES vs best published"))
        t.append(("clinvar_balanced", "enrichment_wg@0.9", "featmodel_vsm", "vsmmodel", "CHIVES vs methods only"))
    else:
        gw = {"gnomad": ["depletion_wg@0.95", "depletion@0.95"], "dd": ["enrichment@0.95"],
              "chd": ["enrichment@0.95"], "schema": ["enrichment@0.95"]}
        for d, ms in gw.items():
            for m in ms:
                t.append((d, m, best(res, d, m, EXTRA), best(res, d, m, PUBLISHED),
                          "best additional vs best published"))
                for s in SUPP:
                    t.append((d, m, s, "featmodel_vsm", f"{s} vs CHIVES"))
        m = "enrichment_wg@0.95"
        top_other = best(res, "clinvar_balanced", m, [x for x in PUBLISHED + EXTRA if x not in AF_INPUT])
        for a in AF_INPUT:
            t.append(("clinvar_balanced", m, a, top_other, "AF-input vs best other predictor"))
            t.append(("clinvar_balanced", m, a, "featmodel_vsm", "AF-input vs CHIVES"))
        for s in SUPP:
            t.append(("clinvar_balanced", m, s, "featmodel_vsm", f"{s} vs CHIVES"))
    return t


def q_of(metric):
    return float(metric.split("@")[1])


def p_two(pa, pb):
    return min(1.0, 2 * min(pa, pb)) if math.isfinite(pa) and math.isfinite(pb) else math.nan


def gene_boot(gene, y, ta, tb, seed=0):
    """Enrichments, two-sided P and 95% CI of E_a / E_b from a bootstrap of genes."""
    ng = int(gene.max()) + 1

    def per_gene(x):
        return np.bincount(gene, x.astype(float), ng)

    P, N = per_gene(y), per_gene(~y)
    TPa, FPa, TPb, FPb = per_gene(ta & y), per_gene(ta & ~y), per_gene(tb & y), per_gene(tb & ~y)

    def enr(tp, fp, p, n):
        return (tp / p) / (fp / n)

    ea, eb = enr(TPa.sum(), FPa.sum(), P.sum(), N.sum()), enr(TPb.sum(), FPb.sum(), P.sum(), N.sum())
    rng = np.random.default_rng(seed)
    d = np.empty(N_BOOT)
    with np.errstate(divide="ignore", invalid="ignore"):
        for i in range(N_BOOT):
            w = np.bincount(rng.integers(0, ng, ng), minlength=ng)
            p, n = (w * P).sum(), (w * N).sum()
            d[i] = np.log(enr((w * TPa).sum(), (w * FPa).sum(), p, n)) - np.log(enr((w * TPb).sum(), (w * FPb).sum(), p, n))
    d = d[np.isfinite(d)]
    p = min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()))
    lo, hi = np.exp(np.quantile(d, [0.025, 0.975]))
    return ea, eb, p, lo, hi, ng


def frame(ds_name, mdatas, names):
    """Inner rows of a dataset; a gene-balanced benchmark is re-drawn from its parent on these rows (seed 1, as
    `inner_frame`)."""
    ds = dreg.resolve([ds_name], bundle)[0]
    parent = balance_parent(ds)
    if parent:
        return restrict_inner(build_frame(dreg.resolve([parent], bundle)[0], mdatas, bundle, True), names), True
    return restrict_inner(build_frame(ds, mdatas, bundle, True), names), False


def balance(df, seed):
    n_min = pl.min_horizontal(pl.col("y").cast(pl.Int64).sum().over("gene"),
                              (~pl.col("y")).cast(pl.Int64).sum().over("gene"))
    return (df.filter(pl.col("gene") >= 0)
            .with_columns(pl.col("uid").hash(seed=seed).rank("ordinal").over("gene", "y").alias("_r"),
                          n_min.alias("_n"))
            .filter(pl.col("_r") <= pl.col("_n")).drop("_r", "_n"))


ONLY = os.environ.get("SIG_DATASETS")
rows, seed_rows = [], []
for run, tokens in RUNS.items():
    res = pl.read_csv(WORK / "results" / RESULTS[run], separator="\t", infer_schema_length=100_000)
    methods = mreg.resolve(tokens, bundle)
    mdatas = [method_data(m, bundle) for m in methods]
    names = [m.name for m in methods]
    tests = [t for t in tests_for(run, res) if not ONLY or t[0] in ONLY.split(",")]
    if not tests:
        continue
    print(f"== {run}: {len(names)} methods, {len(tests)} tests", flush=True)
    ref = {(r["dataset"], r["metric"], r["method"]): r for r in res.iter_rows(named=True)}

    gtests = [t for t in tests if t[0] == "gnomad"]
    if gtests:
        uni = load_universe(bundle, "gnomad")
        arr = load_universes(mdatas)
        pool = np.logical_and.reduce([np.isfinite(arr[n]) for n in names])
        rho = uni.rho(pool)
        for d, m, a, b, claim in gtests:
            g = uni.gene if m.startswith("depletion_wg") else None
            wa = topq_weights(np.where(pool, arr[a], np.nan), q_of(m), g)
            wb = topq_weights(np.where(pool, arr[b], np.nan), q_of(m), g)
            da, db, pa, pb = depletion_paired(wa, wb, uni.obs, uni.exp, rho, uni.gene)
            rows.append({"run": run, "dataset": d, "metric": m, "a": a, "b": b, "claim": claim, "value_a": da,
                         "value_b": db, "ref_a": ref[(d, m, a)]["value"], "ref_b": ref[(d, m, b)]["value"],
                         "p_two_sided": p_two(pa, pb), "test": "delta method, genes", "ratio_lo": math.nan,
                         "ratio_hi": math.nan, "n": int(pool.sum())})
            print(rows[-1], flush=True)
        del arr, pool

    for d in sorted({t[0] for t in tests if t[0] != "gnomad"}):
        df, balanced = frame(d, mdatas, names)
        base = balance(df, 1) if balanced else df
        y = base["y"].to_numpy().astype(bool)
        _, gene = np.unique(base["gene"].to_numpy(), return_inverse=True)
        for _, m, a, b, claim in [t for t in tests if t[0] == d]:
            if m.startswith("enrichment_wg"):
                ta, tb = (in_top_percentile(arrays(base, n, "w"), q_of(m)) for n in (a, b))
            else:
                ta, tb = (arrays(base, n, "s") >= ref[(d, m, n)]["cutoff"] for n in (a, b))
            ea, eb, p, lo, hi, ng = gene_boot(gene, y, ta, tb)
            rows.append({"run": run, "dataset": d, "metric": m, "a": a, "b": b, "claim": claim, "value_a": ea,
                         "value_b": eb, "ref_a": ref[(d, m, a)]["value"], "ref_b": ref[(d, m, b)]["value"],
                         "p_two_sided": p, "test": "bootstrap of genes", "ratio_lo": lo, "ratio_hi": hi,
                         "n": int(y.size)})
            print(rows[-1], flush=True)
        if balanced and run == "note7":
            for s in range(21):
                bal = balance(df, s + 1)
                yb = bal["y"].to_numpy().astype(bool)
                _, gb = np.unique(bal["gene"].to_numpy(), return_inverse=True)
                for q in (0.95,):
                    sel = {n: in_top_percentile(arrays(bal, n, "w"), q) for n in names}
                    enr = {n: (sel[n][yb].mean()) / (sel[n][~yb].mean()) for n in names}
                    for other in ("cpt", "AM"):
                        ea, eb, p, lo, hi, _ = gene_boot(gb, yb, sel["CHIVES"], sel[other], seed=s)
                        seed_rows.append({"seed": s, "q": q, "other": other, "chives": ea, "value_other": eb,
                                          "ratio": ea / eb, "ratio_lo": lo, "ratio_hi": hi, "p_two_sided": p,
                                          "n_pos": int(yb.sum()), "n_neg": int((~yb).sum()),
                                          "rank_chives": 1 + sum(v > enr["CHIVES"] for v in enr.values()),
                                          **{f"enr_{n}": v for n, v in enr.items()}})
                    print(f"seed {s}: CHIVES {enr['CHIVES']:.1f}, CPT {enr['cpt']:.1f}, AM {enr['AM']:.1f}",
                          flush=True)
    pl.DataFrame(rows).write_csv(OUT / "tests.tsv", separator="\t")
    if seed_rows:
        pl.DataFrame(seed_rows).write_csv(OUT / "balanced_seeds.tsv", separator="\t")
print("done")
