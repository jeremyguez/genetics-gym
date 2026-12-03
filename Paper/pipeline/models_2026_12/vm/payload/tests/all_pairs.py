"""Paired tests on every Fig. 5 benchmark (gnomAD depletion, enrichment on DDD, CHD, SCHEMA and balanced ClinVar;
genome-wide and within-gene top 5%), on the rows of the Fig. 5 evaluation (inner merge over its 22 scores):
  - CHIVES (featmodel_vsm) against each of the published methods;
  - the best published method of each benchmark and metric against each of the other published methods.
Tests as in loeuf_v2/sigtests_loeuf.py: gnomAD depletion by the delta method clustered on genes; enrichment by a
paired bootstrap of genes (10,000 replicates) of log(E_a / E_b), two-sided P and 95% CI of E_a / E_b, with a normal
approximation from the bootstrap SE (p_norm) for differences beyond the bootstrap's resolution.

Usage: GGYM_DATA=<bundles> GGYM_PAPER_METHODS=all python all_pairs.py CURRENT_FIG5 OUT_TSV
"""

import math
import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy.stats import norm

from geneticsgym.analyses.population import load_universe
from geneticsgym.data.bundle import get_bundle
from geneticsgym.datasets import registry as dreg
from geneticsgym.engine.frame import arrays, balance_parent, build_frame, restrict_inner
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import load_universes, method_data
from geneticsgym.metrics.depletion import depletion_paired, in_top_percentile, topq_weights
from geneticsgym.paper import paper_methods

CUR, OUT = Path(sys.argv[1]), Path(sys.argv[2])
Q, N_BOOT = 0.95, 10_000
CHIVES = "featmodel_vsm"
HOUSE = ["featmodel", "featmodel10", "vsmmodel", "featmodel_vsm"]
LABELLED = ["dd", "chd", "schema", "clinvar_balanced"]
bundle = get_bundle(None)
tokens = [f"{n}={CUR / n / f'{n}_scores.parquet'}:score" for n in HOUSE] + [paper_methods()]
methods = mreg.resolve(tokens, bundle)
mdatas = [method_data(m, bundle) for m in methods]
names = [m.name for m in methods]
published = [n for n in names if n not in HOUSE]
res = pl.read_csv(CUR / "evaluation" / "results.tsv", separator="\t", infer_schema_length=100_000)
ref = {(r["dataset"], r["metric"], r["method"]): r for r in res.iter_rows(named=True)}


def pairs(dataset: str, metric: str) -> list[tuple[str, str, str]]:
    best = max(published, key=lambda n: ref[(dataset, metric, n)]["value"])
    return ([("chives_vs_published", CHIVES, n) for n in published]
            + [("best_vs_published", best, n) for n in published if n != best])


def gene_boot(gene, y, ta, tb, seed=0):
    ng = int(gene.max()) + 1

    def per_gene(x):
        return np.bincount(gene, x.astype(float), ng)

    P, N = per_gene(y), per_gene(~y)
    TPa, FPa, TPb, FPb = per_gene(ta & y), per_gene(ta & ~y), per_gene(tb & y), per_gene(tb & ~y)

    def enr(tp, fp, p, n):
        return (tp / p) / (fp / n)

    ea, eb = enr(TPa.sum(), FPa.sum(), P.sum(), N.sum()), enr(TPb.sum(), FPb.sum(), P.sum(), N.sum())
    rng = np.random.default_rng(seed)
    W = np.empty(N_BOOT)
    d = np.empty(N_BOOT)
    with np.errstate(divide="ignore", invalid="ignore"):
        for i in range(N_BOOT):
            w = np.bincount(rng.integers(0, ng, ng), minlength=ng)
            p, n = (w * P).sum(), (w * N).sum()
            d[i] = (np.log(enr((w * TPa).sum(), (w * FPa).sum(), p, n))
                    - np.log(enr((w * TPb).sum(), (w * FPb).sum(), p, n)))
    d = d[np.isfinite(d)]
    p = min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()))
    lo, hi = np.exp(np.quantile(d, [0.025, 0.975]))
    z = math.log(ea / eb) / d.std(ddof=1) if ea > 0 and eb > 0 else math.nan
    return ea, eb, p, float(2 * norm.sf(abs(z))), z, lo, hi


rows = []


def add(dataset, metric, kind, a, b, va, vb, p, p_norm, z, test, lo=math.nan, hi=math.nan, n=0):
    rows.append({"dataset": dataset, "metric": metric, "comparison": kind, "a": a, "b": b, "value_a": va,
                 "value_b": vb, "ref_a": ref[(dataset, metric, a)]["value"], "ref_b": ref[(dataset, metric, b)]["value"],
                 "z": z, "p_two_sided": p, "p_norm": p_norm, "ratio_lo": lo, "ratio_hi": hi, "test": test, "n": n})
    print(rows[-1], flush=True)


uni = load_universe(bundle, "gnomad")
arr = load_universes(mdatas)
pool = np.logical_and.reduce([np.isfinite(arr[n]) for n in names])
rho = uni.rho(pool)
for m in ("depletion", "depletion_wg"):
    metric = f"{m}@{Q:g}"
    g = uni.gene if m == "depletion_wg" else None
    w = {}
    for kind, a, b in pairs("gnomad", metric):
        for n in (a, b):
            if n not in w:
                w[n] = topq_weights(np.where(pool, arr[n], np.nan), Q, g)
        da, db, pa, pb = depletion_paired(w[a], w[b], uni.obs, uni.exp, rho, uni.gene)
        p = min(1.0, 2 * min(pa, pb))
        z = float(norm.isf(pa)) if pa > 0 else math.inf
        add("gnomad", metric, kind, a, b, da, db, p, p, z, "delta method, genes", n=int(pool.sum()))
    del w
del arr, pool

for d in LABELLED:
    ds = dreg.resolve([d], bundle)[0]
    parent = balance_parent(ds)
    df = restrict_inner(build_frame(dreg.resolve([parent], bundle)[0] if parent else ds, mdatas, bundle, True), names)
    if parent:
        n_min = pl.min_horizontal(pl.col("y").cast(pl.Int64).sum().over("gene"),
                                  (~pl.col("y")).cast(pl.Int64).sum().over("gene"))
        df = (df.filter(pl.col("gene") >= 0)
              .with_columns(pl.col("uid").hash(seed=1).rank("ordinal").over("gene", "y").alias("_r"), n_min.alias("_n"))
              .filter(pl.col("_r") <= pl.col("_n")).drop("_r", "_n"))
    y = df["y"].to_numpy().astype(bool)
    _, gene = np.unique(df["gene"].to_numpy(), return_inverse=True)
    for m in ("enrichment", "enrichment_wg"):
        metric = f"{m}@{Q:g}"
        for kind, a, b in pairs(d, metric):
            if m == "enrichment_wg":
                ta, tb = (in_top_percentile(arrays(df, n, "w"), Q) for n in (a, b))
            else:
                ta, tb = (arrays(df, n, "s") >= ref[(d, metric, n)]["cutoff"] for n in (a, b))
            ea, eb, p, p_norm, z, lo, hi = gene_boot(gene, y, ta, tb)
            add(d, metric, kind, a, b, ea, eb, p, p_norm, z, "bootstrap of genes", lo, hi, int(y.size))
pl.DataFrame(rows).write_csv(OUT, separator="\t")
print("done")
