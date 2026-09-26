"""Shapley attribution of a method's within-gene gnomAD depletion to residue features.

For a coalition S of features, a Poisson model of O/E on the within-gene
percentiles of S (weighted by E) predicts each variant's expected rate mu_S.
The depletion of the method's selected set T left once S is accounted for is

    A(S) = 1 - O_T / sum_T(E * mu_S),      A({}) = crude depletion (mu = rho).

Feature f receives the Shapley value of A(S) - A(S + f); the values add up to
A({}) - A(all), and A(all) is reported as the method-specific part. Features
enter as within-gene percentiles because the within-gene selection holds gene
composition fixed, so only within-gene contrasts can explain it.
"""

from __future__ import annotations

import math
import time

import numpy as np
import polars as pl

from geneticsgym.analyses.population import Universe
from geneticsgym.data.bundle import Bundle
from geneticsgym.log import info
from geneticsgym.methods.aligned import MethodData
from geneticsgym.metrics.depletion import topq_weights, within_gene_percentile

SHAPLEY_DEFAULT = ["rsasa", "foldx_ddg", "plddt", "delta_hydropathy", "blosum62"]
MAX_FEATURES = 10
PREDICT_CHUNK = 4_000_000


def run_shapley(mdatas: list[MethodData], bundle: Bundle, uni: Universe, features: list[str], q: float = 0.95,
                fit_cap: int = 2_000_000, seed: int = 0, max_iter: int = 60, max_leaf_nodes: int = 31,
                learning_rate: float = 0.1) -> pl.DataFrame:
    try:
        from sklearn.ensemble import HistGradientBoostingRegressor
    except ImportError as exc:  # pragma: no cover
        raise RuntimeError("Shapley needs scikit-learn: pip install 'genetics-gym[chives]'") from exc
    k = len(features)
    if not 1 <= k <= MAX_FEATURES:
        raise ValueError(f"Shapley takes 1 to {MAX_FEATURES} features (2^k model fits); got {k}.")
    t0 = time.time()
    idx = np.flatnonzero(uni.has_exp)
    obs, exp = uni.obs[idx], uni.exp[idx]
    rho = float(obs.sum() / exp.sum())
    X = np.empty((idx.size, k), dtype=np.float32, order="F")
    for j, f in enumerate(features):
        X[:, j] = within_gene_percentile(bundle.universe_column(f), uni.gene)[idx]

    sel = {}
    for md in mdatas:
        w = topq_weights(md.universe(), q, uni.gene)[idx]
        nz = np.flatnonzero(w > 0)
        sel[md.name] = (nz, w[nz])
    union = np.unique(np.concatenate([nz for nz, _ in sel.values()]))
    where = {m: np.searchsorted(union, nz) for m, (nz, _) in sel.items()}
    o_t = {m: float(np.dot(w, obs[nz])) for m, (nz, w) in sel.items()}
    n_coal = 2 ** k
    A = {m: np.full(n_coal, np.nan) for m in sel}
    for m, (nz, w) in sel.items():
        A[m][0] = 1.0 - o_t[m] / (float(np.dot(w, exp[nz])) * rho)

    rng = np.random.default_rng(seed)
    train = np.sort(rng.choice(idx.size, min(fit_cap, idx.size), replace=False))
    y_tr = obs[train] / exp[train]
    w_tr = exp[train]
    X_tr = X[train]
    X_u = X[union]
    exp_u = exp[union]
    info(f"  Shapley: {k} features, {n_coal - 1} model fits on {train.size:,} rows, "
         f"prediction on {union.size:,} selected rows")
    for mask in range(1, n_coal):
        cols = [j for j in range(k) if mask >> j & 1]
        model = HistGradientBoostingRegressor(loss="poisson", max_iter=max_iter, learning_rate=learning_rate,
                                              max_leaf_nodes=max_leaf_nodes, early_stopping=False,
                                              random_state=seed)
        model.fit(X_tr[:, cols].astype(np.float64), y_tr, sample_weight=w_tr)
        mu = np.empty(union.size)
        for a in range(0, union.size, PREDICT_CHUNK):
            mu[a:a + PREDICT_CHUNK] = model.predict(X_u[a:a + PREDICT_CHUNK, cols].astype(np.float64))
        e_hat = exp_u * mu
        for m, (_nz, w) in sel.items():
            A[m][mask] = 1.0 - o_t[m] / float(np.dot(w, e_hat[where[m]]))
        if mask % max(1, n_coal // 8) == 0 or mask == n_coal - 1:
            info(f"    coalition {mask}/{n_coal - 1} ({time.time() - t0:.0f}s)")

    weights = [math.factorial(s) * math.factorial(k - s - 1) / math.factorial(k) for s in range(k)]
    rows = []
    label = {md.name: md.method.label for md in mdatas}
    for m, a in A.items():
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
