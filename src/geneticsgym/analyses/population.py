"""Count benchmarks evaluated on the whole missense universe (gnomAD v4 depletion).

The ranking pool of a method is every universe row it scores (outer) or every
row scored by all compared methods (inner); the observed / expected ratio
``rho`` is taken over the same pool, so D = 0 means "no better than the
method's own background".
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np

from geneticsgym import resources
from geneticsgym.data.bundle import Bundle
from geneticsgym.datasets.registry import Dataset
from geneticsgym.log import info
from geneticsgym.methods.aligned import MethodData, load_universes, universe_genes
from geneticsgym.metrics.depletion import (
    depletion_ci,
    depletion_paired,
    partition_depletion,
    topq_weights,
)
from geneticsgym.metrics.spec import Metric

COUNT_COLUMNS = {"gnomad": ("gnomad_obs", "gnomad_exp"), "gnomad_v1": ("gnomad_v1_obs", "gnomad_v1_exp")}
KERNEL_OVERHEAD = 1 << 30
MERGES = ("outer", "inner")


def inner_mask(mdatas: list[MethodData]) -> np.ndarray:
    """Universe rows scored by every method (the inner merge)."""
    return np.logical_and.reduce([np.isfinite(a) for a in load_universes(mdatas).values()])


def merge_pool(merge: str, mdatas: list[MethodData]) -> np.ndarray | None:
    """Row mask of the inner merge, or None (every row) for outer."""
    if merge not in MERGES:
        raise ValueError(f"merge must be one of {', '.join(MERGES)}")
    return inner_mask(mdatas) if merge == "inner" else None


class Universe:
    """Observed / expected counts and gene codes over the universe, loaded once."""

    def __init__(self, bundle: Bundle, dataset: str = "gnomad"):
        bundle.require_full("The gnomAD depletion benchmark")
        o, e = COUNT_COLUMNS[dataset]
        self.bundle = bundle
        self.gene = universe_genes(bundle)
        exp = bundle.universe_column(e)
        obs = bundle.universe_column(o)
        self.has_exp = np.isfinite(exp) & (exp > 0)
        self.exp = np.where(self.has_exp, exp, 0).astype(np.float64)
        self.obs = np.where(self.has_exp, np.nan_to_num(obs), 0).astype(np.float64)
        del exp, obs

    def rho(self, pool: np.ndarray) -> float:
        m = pool & self.has_exp
        return float(self.obs[m].sum() / self.exp[m].sum())


_CACHE: dict[tuple[str, str], Universe] = {}


def load_universe(bundle: Bundle, dataset: str = "gnomad") -> Universe:
    """The counts of the last dataset used, kept in memory: analyses in one process share them."""
    key = (bundle.identity, dataset)
    if key not in _CACHE:
        _CACHE.clear()
        _CACHE[key] = Universe(bundle, dataset)
    return _CACHE[key]


def _pool_mask(arrays: dict[str, np.ndarray], name: str, merge: str) -> np.ndarray:
    if merge not in MERGES:
        raise ValueError(f"merge must be one of {', '.join(MERGES)}")
    if merge == "inner":
        return np.logical_and.reduce([np.isfinite(a) for a in arrays.values()])
    return np.isfinite(arrays[name])


def bench_rows(ds: Dataset, mdatas: list[MethodData], ms: list[Metric], bundle: Bundle, merge: str) -> list[dict]:
    uni = load_universe(bundle, ds.name)
    arrays = load_universes(mdatas)
    tasks = [(md, m) for md in mdatas for m in ms]
    n = uni.gene.size

    def task(args):
        md, metric = args
        pool = _pool_mask(arrays, md.name, merge)
        s = np.where(pool, arrays[md.name], np.nan)
        q = metric.param or 0.95
        w = topq_weights(s, q, uni.gene if metric.name == "depletion_wg" else None)
        rho = uni.rho(pool)
        d, lo, hi = depletion_ci(w, uni.obs, uni.exp, rho, uni.gene)
        return {"dataset": ds.name, "dataset_label": ds.label, "method": md.name, "label": md.method.label,
                "metric": metric.key, "merge": merge, "value": d, "ci_low": lo, "ci_high": hi,
                "p_value": float("nan"), "n": int(pool.sum()), "coverage": float(pool.mean()), "rho": rho,
                "expected_share": float(np.dot(w, uni.exp) / uni.exp[pool].sum())}

    per_worker = n * 32 + KERNEL_OVERHEAD
    workers = resources.budget().workers_for(per_worker, cap=len(tasks))
    info(f"  gnomAD depletion: {len(tasks)} evaluations over {n:,} rows, {workers} worker(s)")
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(task, tasks))


def h2h_rows(ds: Dataset, mdatas: list[MethodData], metric: Metric, bundle: Bundle) -> list[dict]:
    uni = load_universe(bundle, ds.name)
    arrays = load_universes(mdatas)
    q = metric.param or 0.95
    pairs = [(a, b) for i, a in enumerate(mdatas) for b in mdatas[i + 1:]]

    def task(pair):
        a, b = pair
        pool = np.isfinite(arrays[a.name]) & np.isfinite(arrays[b.name])
        gene = uni.gene if metric.name == "depletion_wg" else None
        wa = topq_weights(np.where(pool, arrays[a.name], np.nan), q, gene)
        wb = topq_weights(np.where(pool, arrays[b.name], np.nan), q, gene)
        da, db, pa, pb = depletion_paired(wa, wb, uni.obs, uni.exp, uni.rho(pool), uni.gene)
        return a.name, b.name, da, db, pa, pb

    workers = resources.budget().workers_for(uni.gene.size * 48 + KERNEL_OVERHEAD, cap=len(pairs))
    info(f"  gnomAD head-to-head: {len(pairs)} pairs, {workers} worker(s)")
    with ThreadPoolExecutor(max_workers=workers) as ex:
        out = list(ex.map(task, pairs))
    return [{"method_a": a, "method_b": b, "value_a": da, "value_b": db, "p_a": pa, "p_b": pb}
            for a, b, da, db, pa, pb in out]


def decompose_rows(ds: Dataset, mdatas: list[MethodData], q: float, bundle: Bundle, merge: str) -> list[dict]:
    """Exact between / within split of the genome-wide top set's depletion.

    Within-gene axis: membership of the within-gene top set (any positive
    weight). Between-gene axis: the gene mean of the score, over the counted
    rows of the pool, is at or above its q-quantile over those rows.
    """
    from geneticsgym.metrics.depletion import depletion, gene_mean

    uni = load_universe(bundle, ds.name)
    arrays = load_universes(mdatas)
    counted = uni.has_exp

    def task(md):
        pool = _pool_mask(arrays, md.name, merge)
        s = np.where(pool, arrays[md.name], np.nan)
        rho = uni.rho(pool)
        w_gw = topq_weights(s, q)
        w_wg = topq_weights(s, q, uni.gene)
        g = gene_mean(np.where(counted, s, np.nan), uni.gene)
        g_c = g[counted & pool]
        gcut = float(np.nanquantile(g_c, q)) if np.isfinite(g_c).any() else np.inf
        del g_c
        in_g = np.nan_to_num(g, nan=-np.inf) >= gcut
        part = partition_depletion(w_gw, in_g, w_wg > 0, uni.obs, uni.exp, rho)
        part.update(dataset=ds.name, method=md.name, label=md.method.label, merge=merge,
                    within_gene=depletion(w_wg, uni.obs, uni.exp, rho), gene_cut=gcut)
        return part

    workers = resources.budget().workers_for(uni.gene.size * 48 + KERNEL_OVERHEAD, cap=len(mdatas))
    info(f"  gnomAD partition: {len(mdatas)} methods, {workers} worker(s)")
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(task, mdatas))
