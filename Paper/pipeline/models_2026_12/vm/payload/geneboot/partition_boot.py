"""Fig. 4b with a bootstrap of genes: across the 18 methods, correlation of genome-wide gnomAD depletion with its
between-gene-only and within-gene-only components, and the difference of the two.

The partition is that of ``ggym decompose`` on gnomAD (inner merge, top 5%; analyses/population.decompose_rows): the
selected sets and the gene cutoffs are held fixed, the observed and expected counts of each cell are summed per gene,
and each replicate draws one Poisson(1) weight per gene, shared by all methods, cells and the background rate rho.
Rows without a gene form one cluster. Two-sided P of the difference: 2(k + 1)/(B + 1), k = replicates in which the
difference has the opposite sign to the observed one.

    python partition_boot.py --data BUNDLE --check PARTITION_TSV --n-boot 10000 -o OUT
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl
from scipy.stats import rankdata

from geneticsgym.analyses.population import load_universe
from geneticsgym.data.bundle import get_bundle
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import load_universes, method_data
from geneticsgym.metrics.depletion import gene_mean, topq_weights

CELLS = ("both", "gene_only", "within_only", "neither")
METHODS = "AM,popEVE,mpc,MisFit_S,MisFit_D,gmvp,mcap,PAI3D,cpt,esm1b,ESM_1v,EVE,gpn_msa,cadd,polyphen,sift,phylop,REVEL"


def corr_rows(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Row-wise Pearson r of (B, m) arrays."""
    x = x - x.mean(1, keepdims=True)
    y = y - y.mean(1, keepdims=True)
    return (x * y).sum(1) / np.sqrt((x * x).sum(1) * (y * y).sum(1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--check", required=True, help="depletion_partition.tsv of the paper run, to reproduce")
    ap.add_argument("--q", type=float, default=0.95)
    ap.add_argument("--n-boot", type=int, default=10000)
    ap.add_argument("--workers", type=int, default=18)
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    bundle = get_bundle(a.data)
    mdatas = [method_data(m, bundle) for m in mreg.resolve(METHODS, bundle)]
    names = [md.name for md in mdatas]
    assert len(names) == 18, names
    uni = load_universe(bundle, "gnomad")
    scores = load_universes(mdatas)
    pool = np.logical_and.reduce([np.isfinite(s) for s in scores.values()])  # inner merge
    counted = uni.has_exp
    rho = uni.rho(pool)
    g = np.asarray(uni.gene).astype(np.int64)
    ng = int(g.max()) + 2
    code = np.where(g >= 0, g, ng - 1)  # rows without a gene: one cluster
    bg = pool & counted
    o_pool = np.bincount(code[bg], weights=uni.obs[bg], minlength=ng)
    e_pool = np.bincount(code[bg], weights=uni.exp[bg], minlength=ng)
    info = {"rows": int(g.size), "pool_rows": int(pool.sum()), "pool_rows_with_expected": int(bg.sum()),
            "genes": int(np.unique(g[bg & (g >= 0)]).size), "pool_rows_without_gene": int((bg & (g < 0)).sum()),
            "rho": rho, "n_boot": a.n_boot, "q": a.q}
    print(info, flush=True)

    def task(md):
        s = np.where(pool, scores[md.name], np.nan)
        w_gw = topq_weights(s, a.q)
        in_w = topq_weights(s, a.q, uni.gene) > 0
        gm = gene_mean(np.where(counted, s, np.nan), uni.gene)
        g_c = gm[counted & pool]
        gcut = float(np.nanquantile(g_c, a.q)) if np.isfinite(g_c).any() else np.inf
        in_g = np.nan_to_num(gm, nan=-np.inf) >= gcut
        O, E = np.zeros((4, ng)), np.zeros((4, ng))
        sel = w_gw > 0
        masks = (in_g & in_w, in_g & ~in_w, ~in_g & in_w, ~in_g & ~in_w)
        for c, mask in enumerate(masks):
            m = sel & mask
            O[c] = np.bincount(code[m], weights=(w_gw * uni.obs)[m], minlength=ng)
            E[c] = np.bincount(code[m], weights=(w_gw * uni.exp)[m], minlength=ng)
        print("  ", md.name, flush=True)
        return O, E

    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        res = list(ex.map(task, mdatas))
    O = np.stack([r[0] for r in res])  # methods x cells x genes
    E = np.stack([r[1] for r in res])
    np.savez_compressed(out / "gene_sums.npz", O=O, E=E, o_pool=o_pool, e_pool=e_pool, methods=np.array(names))

    def parts(o, e, rho_):  # (..., methods, cells) -> components, total
        comp = (e - o / rho_) / e.sum(-1, keepdims=True)
        return comp, comp.sum(-1)

    comp, total = parts(O.sum(-1), E.sum(-1), rho)
    obs = pl.DataFrame({"method": names, "total": total, **{c: comp[:, i] for i, c in enumerate(CELLS)}})
    obs.write_csv(out / "partition_observed.tsv", separator="\t")
    ref = pl.read_csv(a.check, separator="\t").select(["method", "total", *CELLS])
    j = obs.join(ref, on="method", suffix="_ref")
    assert j.height == 18
    worst = max(float((j[c] - j[f"{c}_ref"]).abs().max()) for c in ("total", *CELLS))
    print(f"largest difference from the paper run: {worst:.2e}", flush=True)
    assert worst < 1e-6, worst

    rng = np.random.default_rng(0)
    Of, Ef = O.reshape(-1, ng).T, E.reshape(-1, ng).T  # genes x (methods * cells)
    gb, wb, tb = [], [], []
    for b0 in range(0, a.n_boot, 200):
        W = rng.poisson(1.0, size=(min(200, a.n_boot - b0), ng)).astype(np.float64)
        rho_b = (W @ o_pool) / (W @ e_pool)
        c_b, t_b = parts((W @ Of).reshape(-1, 18, 4), (W @ Ef).reshape(-1, 18, 4), rho_b[:, None, None])
        gb.append(c_b[:, :, 1])
        wb.append(c_b[:, :, 2])
        tb.append(t_b)
    gb, wb, tb = np.concatenate(gb), np.concatenate(wb), np.concatenate(tb)
    np.savez_compressed(out / "replicates.npz", gene_only=gb, within_only=wb, total=tb)

    rows = []
    for stat, tr in (("spearman", lambda x: rankdata(x, axis=-1)), ("pearson", lambda x: x)):
        r_g = float(corr_rows(tr(comp[None, :, 1]), tr(total[None]))[0])
        r_w = float(corr_rows(tr(comp[None, :, 2]), tr(total[None]))[0])
        b_g, b_w = corr_rows(tr(gb), tr(tb)), corr_rows(tr(wb), tr(tb))
        d = b_g - b_w
        d = d[np.isfinite(d)]
        k = int((d <= 0).sum() if r_g > r_w else (d >= 0).sum())
        rows.append({"statistic": stat, "between_gene_only": r_g, "within_gene_only": r_w, "difference": r_g - r_w,
                     "between_ci_low": float(np.nanpercentile(b_g, 2.5)),
                     "between_ci_high": float(np.nanpercentile(b_g, 97.5)),
                     "within_ci_low": float(np.nanpercentile(b_w, 2.5)),
                     "within_ci_high": float(np.nanpercentile(b_w, 97.5)),
                     "difference_ci_low": float(np.percentile(d, 2.5)),
                     "difference_ci_high": float(np.percentile(d, 97.5)),
                     "opposite_sign": k, "replicates": int(d.size), "p_boot": min(1.0, 2 * (k + 1) / (d.size + 1))})
        print(rows[-1], flush=True)
    pl.DataFrame(rows).write_csv(out / "fig4b_gene_bootstrap.tsv", separator="\t")
    (out / "run.json").write_text(json.dumps({**info, **vars(a)}, indent=1))


if __name__ == "__main__":
    main()
