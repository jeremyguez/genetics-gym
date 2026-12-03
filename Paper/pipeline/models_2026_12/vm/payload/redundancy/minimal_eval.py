"""Smallest set of methods that matches CHIVES on the Fig. 5 benchmarks.

The order of the methods is that of the forward selection of groups.py (greedy_both_nofeat: methods only, each step
adding the method that raises the mean of the within-gene and genome-wide gnomAD depletions, relative to CHIVES,
most). The models on the first k methods (no residue features) are trained as the Fig. 5 models of `ggym paper`
(in sample on the old cohort, inner rows, seed 2, 10 M rows), evaluated with CHIVES and the 18-method model of
Fig. 5 on the Fig. 5 benchmarks at the top 5%, and tested against CHIVES:
  - gnomAD depletion (genome-wide and within-gene): delta method clustered on genes, two-sided;
  - enrichment (DDD, CHD, SCHEMA genome-wide with the run's cutoffs; balanced ClinVar within gene): bootstrap of
    genes (10,000 replicates) of log(E_k / E_CHIVES), two-sided P, 95% CI of the ratio.

Usage: GGYM_DATA=<bundle> GGYM_PAPER_METHODS=all python minimal_eval.py GREEDY_TSV CURRENT_FIG5 OUT KMAX
"""

import math
import sys
from pathlib import Path

import numpy as np
import polars as pl

import geneticsgym as gg
from geneticsgym.analyses.population import load_universe
from geneticsgym.data.bundle import get_bundle
from geneticsgym.datasets import registry as dreg
from geneticsgym.engine.frame import arrays, balance_parent, build_frame, restrict_inner
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import load_universes, method_data
from geneticsgym.metrics.depletion import depletion_paired, in_top_percentile, topq_weights
from geneticsgym.paper import CHIVES_SEED, FULL, paper_methods

Q = 0.95
N_BOOT = 10_000
REF = "featmodel_vsm"
CURRENT = ("featmodel_vsm", "vsmmodel")
DATASETS = ["gnomad", "dd", "chd", "schema", "clinvar_balanced"]
LABELLED = {"dd": ["enrichment"], "chd": ["enrichment"], "schema": ["enrichment"],
            "clinvar_balanced": ["enrichment_wg"]}


def p_two(pa, pb):
    return min(1.0, 2 * min(pa, pb)) if math.isfinite(pa) and math.isfinite(pb) else math.nan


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
    return ea, eb, p, lo, hi


def train(name: str, out: Path, methods: str, features: str) -> None:
    """A Fig. 5 model (``ggym paper`` settings) on the given methods and residue features."""
    if (out / name / f"{name}_scores.parquet").exists():
        return
    gg.chives_train(name=name, mode="insample", target="gnomad_old", register=False, evaluate=False, merge="inner",
                    fit_cap=FULL["fit_cap"], depletion_dataset="gnomad", inner_methods=paper_methods(),
                    seed=CHIVES_SEED, out=out / name, figures=False, methods=methods, features=features)


def evaluate(new: list[str], new_dir: Path, cur: Path, out: Path) -> None:
    """Bench the models ``new`` (in new_dir) with the current Fig. 5 models on the Fig. 5 benchmarks, then test each
    of them and the 18-method model against CHIVES; writes out/evaluation and out/tests.tsv."""
    ms = paper_methods()
    models = ([f"{n}={cur / n / f'{n}_scores.parquet'}:score" for n in CURRENT]
              + [f"{n}={new_dir / n / f'{n}_scores.parquet'}:score" for n in new])
    gg.bench(models, datasets=DATASETS, vs=ms, merge="inner", out=out / "evaluation", figures=False,
             metrics=[f"{m}@{Q:g}" for m in ("enrichment", "depletion", "depletion_wg", "enrichment_wg")])

    res = pl.read_csv(out / "evaluation" / "results.tsv", separator="\t", infer_schema_length=100_000)
    ref = {(r["dataset"], r["metric"], r["method"]): r for r in res.iter_rows(named=True)}
    pairs = [(n, REF) for n in new + ["vsmmodel"]]

    def row(d, m, a, b, va, vb, p, test, lo=math.nan, hi=math.nan, n=0):
        return {"dataset": d, "metric": f"{m}@{Q:g}", "a": a, "b": b, "value_a": va, "value_b": vb,
                "ref_a": ref[(d, f"{m}@{Q:g}", a)]["value"], "ref_b": ref[(d, f"{m}@{Q:g}", b)]["value"],
                "p_two_sided": p, "test": test, "ratio_lo": lo, "ratio_hi": hi, "n": n}

    bundle = get_bundle(None)
    methods = mreg.resolve(models + [ms], bundle)
    mdatas = [method_data(m, bundle) for m in methods]
    names = [m.name for m in methods]
    rows = []
    uni = load_universe(bundle, "gnomad")
    arr = load_universes(mdatas)
    pool = np.logical_and.reduce([np.isfinite(arr[n]) for n in names])
    rho = uni.rho(pool)
    for m in ("depletion", "depletion_wg"):
        gn = uni.gene if m == "depletion_wg" else None
        wb = topq_weights(np.where(pool, arr[REF], np.nan), Q, gn)
        for a, b in pairs:
            wa = topq_weights(np.where(pool, arr[a], np.nan), Q, gn)
            da, db, pa, pb = depletion_paired(wa, wb, uni.obs, uni.exp, rho, uni.gene)
            rows.append(row("gnomad", m, a, b, da, db, p_two(pa, pb), "delta method, genes", n=int(pool.sum())))
            print(rows[-1], flush=True)
    del arr, pool

    for d, mets in LABELLED.items():
        ds = dreg.resolve([d], bundle)[0]
        parent = balance_parent(ds)
        df = restrict_inner(build_frame(dreg.resolve([parent], bundle)[0] if parent else ds, mdatas, bundle, True),
                            names)
        if parent:
            n_min = pl.min_horizontal(pl.col("y").cast(pl.Int64).sum().over("gene"),
                                      (~pl.col("y")).cast(pl.Int64).sum().over("gene"))
            df = (df.filter(pl.col("gene") >= 0)
                  .with_columns(pl.col("uid").hash(seed=1).rank("ordinal").over("gene", "y").alias("_r"),
                                n_min.alias("_n"))
                  .filter(pl.col("_r") <= pl.col("_n")).drop("_r", "_n"))
        y = df["y"].to_numpy().astype(bool)
        _, gene = np.unique(df["gene"].to_numpy(), return_inverse=True)
        for m in mets:
            for a, b in pairs:
                if m == "enrichment_wg":
                    ta, tb = (in_top_percentile(arrays(df, n, "w"), Q) for n in (a, b))
                else:
                    ta, tb = (arrays(df, n, "s") >= ref[(d, f"{m}@{Q:g}", n)]["cutoff"] for n in (a, b))
                ea, eb, p, lo, hi = gene_boot(gene, y, ta, tb)
                rows.append(row(d, m, a, b, ea, eb, p, "bootstrap of genes", lo, hi, int(y.size)))
                print(rows[-1], flush=True)
    pl.DataFrame(rows).write_csv(out / "tests.tsv", separator="\t")


def main(greedy: Path, cur: Path, out: Path, kmax: int) -> None:
    g = pl.read_csv(greedy, separator="\t")
    path = (g.filter((pl.col("step") > 0) & (pl.col("set") == pl.col("added")) & (pl.col("level") == "wg")
                     & (pl.col("q") == Q)).sort("step")["added"].to_list())
    print("order:", ", ".join(path), flush=True)
    new = [f"greedy{k:02d}" for k in range(1, kmax + 1)]
    out.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({"model": new, "k": list(range(1, kmax + 1)), "added": path[:kmax],
                  "methods": [",".join(path[:k]) for k in range(1, kmax + 1)]}).write_csv(out / "models.tsv",
                                                                                         separator="\t")
    for k, name in enumerate(new, 1):
        train(name, out, ",".join(path[:k]), "none")
    evaluate(new, out, cur, out)
    print("done")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4]))
