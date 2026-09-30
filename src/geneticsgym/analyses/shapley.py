"""Shapley attribution of a method's within-gene gnomAD depletion to residue features.

For a coalition S of features, a Poisson model of O/E on the within-gene percentiles of S (weighted by E)
predicts each variant's relative rate; the pool is cut into K strata of equal expected mass along that
prediction, and rho_k is the pooled O/E of stratum k. For the method's selected set T (expected mass E_k in
stratum k, E_T in total) the depletion the features forecast is

    G(S) = 1 - P_S / (E_T * rho),   P_S = sum_k rho_k * E_k,   G({}) = 0,

and A(S) = crude - G(S) is the depletion they leave unexplained. Feature f receives the Shapley value of
A(S) - A(S + f); the values add up to crude - A(all), and A(all) is reported as the method-specific part.
This "predicted" estimand never reads the observed counts inside the selected set, so strata the method
rarely selects cannot destabilise it.

Every coalition is fitted on the same training subsample, so coalitions differ only in the features they
see; by default that subsample (4 million rows) is disjoint from the evaluation subsample (4 million other
rows) on which strata, rho and the selected sets are counted, as in the manuscript. Coalitions are
independent and run side by side in worker processes (``geneticsgym.parallel``).
Features enter as within-gene percentiles because the within-gene selection holds gene composition
fixed, so only within-gene contrasts can explain it.
"""

from __future__ import annotations

import math
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import polars as pl

from geneticsgym import parallel, resources
from geneticsgym.analyses.population import Universe
from geneticsgym.chives import gbm
from geneticsgym.data.bundle import Bundle
from geneticsgym.log import info
from geneticsgym.methods.aligned import MethodData
from geneticsgym.metrics.depletion import topq_weights, within_gene_percentile

SHAPLEY_DEFAULT = ["rsasa", "foldx_ddg", "plddt", "delta_hydropathy", "blosum62", "delta_molar_mass", "hydropathy",
                   "molar_mass", "phylop"]
MAX_FEATURES = 10
STRATA = 20
FIT_CAP = 4_000_000
EVAL_CAP = 4_000_000


def run_shapley(mdatas: list[MethodData], bundle: Bundle, uni: Universe, features: list[str], q: float = 0.95,
                fit_cap: int = FIT_CAP, eval_cap: int = EVAL_CAP, seed: int = 0, max_iter: int = 60,
                max_leaf_nodes: int = 31, learning_rate: float = 0.1, strata: int = STRATA,
                pool: np.ndarray | None = None, disjoint: bool = True) -> pl.DataFrame:
    """``pool``: rows of the ranking pool (inner merge), None for every row. Selections and feature
    percentiles are taken over the pool; models are fitted on ``fit_cap`` rows with an expected count and
    evaluated on ``eval_cap`` other rows (``disjoint``), or on every counted row when ``eval_cap`` is 0."""
    k = len(features)
    if not 1 <= k <= MAX_FEATURES:
        raise ValueError(f"Shapley takes 1 to {MAX_FEATURES} features (2^k model fits); got {k}.")
    t0 = time.time()
    counted = uni.has_exp if pool is None else uni.has_exp & pool
    idx = np.flatnonzero(counted)
    n_all = idx.size

    rng = np.random.default_rng(seed + 1)
    if eval_cap and n_all > eval_cap:
        n_tr = min(fit_cap or 0, n_all - eval_cap) if disjoint else 0
        pick = rng.choice(n_all, eval_cap + n_tr, replace=False)
        ev = np.sort(pick[:eval_cap])
        tr_rows = np.sort(pick[eval_cap:]) if n_tr else None
    else:
        ev, tr_rows = np.arange(n_all), None
    if tr_rows is None:
        tr_rows = ev if not fit_cap or ev.size <= fit_cap else \
            np.sort(np.random.default_rng(seed).choice(ev, fit_cap, replace=False))
    n = ev.size
    obs_all, exp_all = uni.obs[idx], uni.exp[idx]
    obs, exp = obs_all[ev], exp_all[ev]
    rho = float(obs.sum() / exp.sum())
    X = np.empty((n, k), dtype=np.float32, order="F")
    Xtr = np.empty((tr_rows.size, k), dtype=np.float32, order="F")

    def percentile(j: int) -> None:
        col = bundle.universe_column(features[j])
        if pool is not None:
            col = np.where(pool, col, np.nan)
        pct = within_gene_percentile(col, uni.gene, ties="average")[idx]
        X[:, j], Xtr[:, j] = pct[ev], pct[tr_rows]

    pos = np.full(n_all, -1, dtype=np.int64)
    pos[ev] = np.arange(n)

    def selection(md: MethodData) -> tuple[np.ndarray, np.ndarray, float]:
        s = md.universe() if pool is None else np.where(pool, md.universe(), np.nan)
        w = topq_weights(s, q, uni.gene)[idx]
        nz = np.flatnonzero(w > 0)
        j = pos[nz]
        keep = j >= 0
        i, wi = j[keep], w[nz][keep]
        return i, wi, 1.0 - float(np.dot(wi, obs[i])) / (float(np.dot(wi, exp[i])) * rho)

    workers = resources.budget().workers_for(uni.gene.size * 40, cap=max(k, len(mdatas)))
    with ThreadPoolExecutor(max_workers=workers) as ex:
        list(ex.map(percentile, range(k)))
        sels = list(ex.map(selection, mdatas))
    names = [md.name for md in mdatas]
    sel_idx, sel_w, crude = [a for a, _, _ in sels], [b for _, b, _ in sels], [c for _, _, c in sels]
    off = np.cumsum([0] + [a.size for a in sel_idx])

    n_coal = 2 ** k
    A = np.full((n_coal, len(names)), np.nan)
    A[0] = crude
    arrays = {"X": X, "obs": obs, "exp": exp, "Xtr": Xtr,
              "ytr": (obs_all[tr_rows] / exp_all[tr_rows]).astype(np.float64), "wtr": exp_all[tr_rows],
              "sel_idx": np.concatenate(sel_idx), "sel_w": np.concatenate(sel_w), "sel_off": off}
    params = {"seed": seed, "max_iter": max_iter, "learning_rate": learning_rate,
              "max_leaf_nodes": max_leaf_nodes, "strata": strata, "rho": rho}
    per_task = n * 30 + tr_rows.size * k * 16
    workers, threads = parallel.plan(n_coal - 1, per_task)
    info(f"  Shapley: {k} features, {n_coal - 1} model fits on {tr_rows.size:,} rows, prediction and "
         f"{strata} strata on {n:,} {'other ' if disjoint and eval_cap and n_all > eval_cap else ''}rows "
         f"(of {n_all:,} counted); {workers} worker(s) x {threads} threads")
    done = 0
    for mask, a in parallel.run(_coalition, range(1, n_coal), arrays, per_task, params):
        A[mask] = a
        done += 1
        if done % max(1, (n_coal - 1) // 8) == 0 or done == n_coal - 1:
            info(f"    {done}/{n_coal - 1} coalitions ({time.time() - t0:.0f}s)")

    weights = [math.factorial(s) * math.factorial(k - s - 1) / math.factorial(k) for s in range(k)]
    label = {md.name: md.method.label for md in mdatas}
    rows = []
    for v, m in enumerate(names):
        a = A[:, v]
        for j, f in enumerate(features):
            phi = 0.0
            for mask in range(n_coal):
                if mask >> j & 1:
                    continue
                phi += weights[bin(mask).count("1")] * (a[mask] - a[mask | (1 << j)])
            rows.append({"method": m, "label": label[m], "feature": f, "value": phi})
        rows.append({"method": m, "label": label[m], "feature": "method_specific", "value": float(a[-1])})
        rows.append({"method": m, "label": label[m], "feature": "crude", "value": float(a[0])})
    return pl.DataFrame(rows)


def eweighted_cuts(z: np.ndarray, w: np.ndarray, strata: int) -> np.ndarray:
    """The strata-1 cut points splitting z into bins of equal total weight w (duplicates removed)."""
    order = np.argsort(z, kind="stable")
    cum = np.cumsum(w[order])
    goals = np.arange(1, strata) / strata * cum[-1]
    return np.unique(z[order[np.searchsorted(cum, goals, side="left")]])


def _coalition(mask: int) -> tuple[int, np.ndarray]:
    """Fit coalition ``mask``, stratify the pool on its prediction, return A(S) for every method."""
    a, p = parallel.ARRAYS, parallel.PARAMS
    X, obs, exp, Xtr = a["X"], a["obs"], a["exp"], a["Xtr"]
    cols = [X[:, j] for j in range(X.shape[1]) if mask >> j & 1]
    cols_tr = [Xtr[:, j] for j in range(Xtr.shape[1]) if mask >> j & 1]
    model = gbm.fit(gbm.design(cols_tr, None), a["ytr"], a["wtr"], seed=p["seed"],
                    max_iter=p["max_iter"], learning_rate=p["learning_rate"], max_leaf_nodes=p["max_leaf_nodes"],
                    threads=p["threads"])
    z = np.empty(exp.size, dtype=np.float32)
    pred = gbm.Predictor(model, p["threads"])
    try:
        pred.rows(cols, None, z)
    finally:
        pred.close()
    cuts = eweighted_cuts(z, exp, p["strata"])
    strat = np.searchsorted(cuts, z, side="right").astype(np.int16)
    del z
    kk = cuts.size + 1
    e_pop = np.bincount(strat, weights=exp, minlength=kk)
    o_pop = np.bincount(strat, weights=obs, minlength=kk)
    rho_k = np.divide(o_pop, e_pop, out=np.zeros(kk), where=e_pop > 0)
    off, si, sw = a["sel_off"], a["sel_idx"], a["sel_w"]
    out = np.empty(off.size - 1)
    for v in range(out.size):
        i, w = si[off[v]:off[v + 1]], sw[off[v]:off[v + 1]]
        ek = np.bincount(strat[i], weights=w * exp[i], minlength=kk)
        e_t = float(ek.sum())
        o_t = float(np.dot(w, obs[i]))
        crude = 1.0 - (o_t / e_t) / p["rho"]
        out[v] = crude - (1.0 - float((rho_k * ek).sum()) / (e_t * p["rho"]))
    return mask, out
