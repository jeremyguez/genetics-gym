"""Fig. 3a,b and Extended Data Fig. 5c with a bootstrap of genes: Pearson r across the 18 methods between overall
enrichment and its between-gene or within-gene component on one established dataset, and the difference of the two.

Same definitions and cutoffs as main_2026_11/reorg_check/decompose_all.py (which resamples variants); here the
Poisson(1) weights are drawn per gene (``--unit gene``: every variant of a gene shares the weight of its gene, a
variant without a gene is its own cluster) or per variant (``--unit variant``, the manuscript's v2.3 test), with the
cutoffs held fixed and the weights shared by all methods and levels. Two-sided P of the difference: 2(k + 1)/(B + 1),
k = replicates in which the difference has the opposite sign to the observed one.

    python decompose_boot.py --data BUNDLE --dataset dd --unit gene --n-boot 10000 -o OUT
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import polars as pl

from geneticsgym.data.bundle import get_bundle
from geneticsgym.datasets import registry as dreg
from geneticsgym.engine.cutoffs import CutoffResolver, cutoff_scope, dataset_cutoff
from geneticsgym.engine.frame import arrays, build_frame
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import method_data
from geneticsgym.metrics.depletion import PCT_TOL

LEVELS = ("variant", "between_gene", "within_gene")
METHODS = "AM,popEVE,mpc,MisFit_S,MisFit_D,gmvp,mcap,PAI3D,cpt,esm1b,ESM_1v,EVE,gpn_msa,cadd,polyphen,sift,phylop,REVEL"


def pearson_rows(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Row-wise Pearson r of (B, m) arrays, NaNs dropped per row."""
    out = np.full(x.shape[0], np.nan)
    for i in range(x.shape[0]):
        ok = np.isfinite(x[i]) & np.isfinite(y[i])
        if ok.sum() >= 3:
            out[i] = np.corrcoef(x[i, ok], y[i, ok])[0, 1]
    return out


def by_cluster(M: np.ndarray, gene: np.ndarray) -> np.ndarray:
    """Sum the rows of M within each gene; a row without a gene (code < 0) is its own cluster."""
    g = gene.astype(np.int64).copy()
    miss = g < 0
    g[miss] = g.max() + 1 + np.arange(int(miss.sum()))
    order = np.argsort(g, kind="stable")
    starts = np.flatnonzero(np.r_[True, np.diff(g[order]) > 0])
    return np.add.reduceat(M[order].astype(np.float64), starts, axis=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--unit", required=True, choices=["gene", "variant"])
    ap.add_argument("--q", type=float, default=0.95)
    ap.add_argument("--n-boot", type=int, default=10000)
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    bundle = get_bundle(a.data)
    mdatas = [method_data(m, bundle) for m in mreg.resolve(METHODS, bundle)]
    assert len(mdatas) == 18, [md.name for md in mdatas]
    resolver = CutoffResolver(mdatas, bundle)
    ds = dreg.resolve(a.dataset, bundle)[0]
    scope = cutoff_scope(ds)
    df = build_frame(ds, mdatas, bundle, need_gene=True)  # outer merge
    y = df["y"].to_numpy().astype(bool)
    gene = df["gene"].to_numpy()
    cols = []
    for md in mdatas:
        for lv, k in zip(LEVELS, ("s", "g", "w")):
            v = arrays(df, md.name, k)
            has = np.isfinite(v)
            if scope == "dataset":
                cut = dataset_cutoff(v[has], a.q)
            elif lv == "variant":
                cut = resolver.outer(md.name, a.q)
            elif lv == "between_gene":
                cut = md.cutoff(a.q, "g")
            else:
                cut = a.q - PCT_TOL
            sel = has & (v >= cut)
            cols.append(np.stack([sel & y, sel & ~y, has & y, has & ~y], 1))
    M = np.concatenate(cols, 1).astype(np.float32)  # n x (4 * methods * levels)
    del cols, df
    tot = M.sum(0, dtype=np.float64).reshape(-1, 4)
    E = ((tot[:, 0] / tot[:, 2]) / (tot[:, 1] / tot[:, 3])).reshape(len(mdatas), len(LEVELS))
    C = by_cluster(M, gene) if a.unit == "gene" else M.astype(np.float64)
    del M
    rng = np.random.default_rng(0)
    boots, step = [], 50 if C.shape[0] > 200000 else 500
    for b0 in range(0, a.n_boot, step):
        W = rng.poisson(1.0, size=(min(step, a.n_boot - b0), C.shape[0])).astype(np.float64)
        T = (W @ C).reshape(W.shape[0], -1, 4)
        with np.errstate(divide="ignore", invalid="ignore"):
            boots.append((T[..., 0] / T[..., 2]) / (T[..., 1] / T[..., 3]))
    B = np.concatenate(boots).reshape(a.n_boot, len(mdatas), len(LEVELS))
    base = {"dataset": ds.name, "unit": a.unit, "n_boot": a.n_boot, "n_clusters": int(C.shape[0]),
            "n_genes": int(np.unique(gene[gene >= 0]).size), "rows_without_gene": int((gene < 0).sum()),
            "n_pos": int(y.sum()), "n_neg": int((~y).sum()), "scope": scope}
    rows, r, rb = [], {}, {}
    for j, lv in ((1, "between_gene"), (2, "within_gene")):
        ok = np.isfinite(E[:, 0]) & np.isfinite(E[:, j])
        r[lv] = float(np.corrcoef(E[ok, 0], E[ok, j])[0, 1])
        rb[lv] = pearson_rows(B[:, :, 0], B[:, :, j])
        rows.append({**base, "component": lv, "pearson_r": r[lv], "ci_low": float(np.nanpercentile(rb[lv], 2.5)),
                     "ci_high": float(np.nanpercentile(rb[lv], 97.5)), "p_boot": None, "n_methods": int(ok.sum())})
    d_obs = r["between_gene"] - r["within_gene"]
    d_b = rb["between_gene"] - rb["within_gene"]
    d_ok = d_b[np.isfinite(d_b)]
    k = int((d_ok <= 0).sum() if d_obs > 0 else (d_ok >= 0).sum())
    rows.append({**base, "component": "between_minus_within", "pearson_r": d_obs,
                 "ci_low": float(np.nanpercentile(d_b, 2.5)), "ci_high": float(np.nanpercentile(d_b, 97.5)),
                 "p_boot": float(min(1.0, 2 * (k + 1) / (len(d_ok) + 1))), "n_methods": rows[-1]["n_methods"]})
    pl.DataFrame(rows).write_csv(out / f"correlations_{ds.name}_{a.unit}.tsv", separator="\t")
    print(ds.name, a.unit, [(x["component"], round(x["pearson_r"], 3), round(x["ci_low"], 3), round(x["ci_high"], 3),
                             x["p_boot"]) for x in rows], flush=True)


if __name__ == "__main__":
    main()
