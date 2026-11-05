"""Count benchmarks evaluated on the whole missense universe (gnomAD depletion, de novo excess).

The counts of dataset ``name`` are the universe columns ``{name}_obs`` / ``{name}_exp``.
The ranking pool of a method is every universe row it scores (outer) or every
row scored by all compared methods (inner); the observed / expected ratio
``rho`` is taken over the same pool, so D = 0 (relative O/E = 1) means "no better
than the method's own background".

With ``per_variant="max"`` the genome-wide metrics keep, for each method, one row per variant (its max-score row,
whose observed / expected counts are used); a variant is in a method's pool when any of its rows is scored.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np

from geneticsgym import resources
from geneticsgym.data.bundle import Bundle
from geneticsgym.datasets.registry import Dataset
from geneticsgym.engine import pervariant
from geneticsgym.log import info
from geneticsgym.methods.aligned import MethodData, load_universes, universe_genes
from geneticsgym.metrics.depletion import (
    WITHIN_GENE,
    as_metric,
    depletion_ci,
    depletion_paired,
    paired_as_metric,
    partition_depletion,
    topq_weights,
)
from geneticsgym.metrics.spec import Metric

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
        bundle.require_full(f"The {dataset} count benchmark")
        o, e = f"{dataset}_obs", f"{dataset}_exp"
        cols = bundle.universe_columns()
        missing = [c for c in (o, e) if c not in cols]
        if missing:
            raise ValueError(f"The installed full bundle has no {' / '.join(missing)} column for the {dataset} "
                             "count benchmark; rebuild or update the bundle.")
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


class Collapsed:
    """``per_variant="max"``: each method's universe score kept on its max-score row of every variant (the
    row whose counts it is evaluated on), and the rows of the variants it scores (for inner / pair pools)."""

    def __init__(self, mdatas: list[MethodData], bundle: Bundle):
        self.groups = pervariant.universe_groups(bundle)
        self.arrays = pervariant.collapsed_universes(mdatas)
        self._scored: dict[str, np.ndarray] = {}

    def scored(self, name: str) -> np.ndarray:
        if name not in self._scored:
            self._scored[name] = pervariant.scored_rows(self.arrays[name], self.groups)
        return self._scored[name]

    def pool(self, name: str, within: np.ndarray | None = None) -> np.ndarray:
        ok = np.isfinite(self.arrays[name])
        return ok if within is None else ok & within


def _collapsed(ms: list[Metric], per_variant: str) -> list[bool]:
    return [pervariant.check(per_variant) == "max" and m.name not in pervariant.ROW_METRICS for m in ms]


def bench_rows(ds: Dataset, mdatas: list[MethodData], ms: list[Metric], bundle: Bundle, merge: str,
               per_variant: str = "none") -> list[dict]:
    """With ``per_variant="max"``, the genome-wide metrics on the collapsed scores, then the within-gene ones
    on the (variant, gene) rows (one set of universe arrays in memory at a time)."""
    if merge not in MERGES:
        raise ValueError(f"merge must be one of {', '.join(MERGES)}")
    uni = load_universe(bundle, ds.name)
    flags = dict(zip(ms, _collapsed(ms, per_variant)))
    tasks = [(md, m) for md in mdatas for m in ms]
    n = uni.gene.size
    tagged = pervariant.check(per_variant) != "none"

    def row(md: MethodData, metric: Metric, pool: np.ndarray, score: np.ndarray, n_units: int | None) -> dict:
        s = np.where(pool, score, np.nan)
        q = metric.param or 0.95
        w = topq_weights(s, q, uni.gene if metric.name in WITHIN_GENE else None)
        rho = uni.rho(pool)
        d, lo, hi = as_metric(metric.name, *depletion_ci(w, uni.obs, uni.exp, rho, uni.gene))
        return {"dataset": ds.name, "dataset_label": ds.label, "method": md.name, "label": md.method.label,
                "metric": metric.key, "merge": merge, "value": d, "ci_low": lo, "ci_high": hi,
                "p_value": float("nan"), "n": int(pool.sum()),
                "coverage": float(pool.mean()) if n_units is None else float(pool.sum() / n_units), "rho": rho,
                "expected_share": float(np.dot(w, uni.exp) / uni.exp[pool].sum()),
                **({"per_variant": "none" if n_units is None else "max"} if tagged else {})}

    out: dict[int, dict] = {}
    workers = resources.budget().workers_for(n * 32 + KERNEL_OVERHEAD, cap=len(tasks))
    info(f"  {ds.label}: {len(tasks)} evaluations over {n:,} rows, {workers} worker(s)")
    todo = [i for i, (_, m) in enumerate(tasks) if flags[m]]
    if todo:
        col = Collapsed(mdatas, bundle)
        inner = None
        if merge == "inner":
            inner = np.logical_and.reduce([pervariant.scored_rows(col.arrays[md.name], col.groups) for md in mdatas])

        def task_max(i):
            md, metric = tasks[i]
            return row(md, metric, col.pool(md.name, inner), col.arrays[md.name], col.groups.n_variants)

        with ThreadPoolExecutor(max_workers=workers) as ex:
            out.update(zip(todo, ex.map(task_max, todo)))
        del col, inner
    todo = [i for i, (_, m) in enumerate(tasks) if not flags[m]]
    if todo:
        arrays = load_universes(mdatas)

        def task(i):
            md, metric = tasks[i]
            return row(md, metric, _pool_mask(arrays, md.name, merge), arrays[md.name], None)

        with ThreadPoolExecutor(max_workers=workers) as ex:
            out.update(zip(todo, ex.map(task, todo)))
    return [out[i] for i in range(len(tasks))]


def h2h_rows(ds: Dataset, mdatas: list[MethodData], metric: Metric, bundle: Bundle,
             per_variant: str = "none") -> list[dict]:
    """With ``per_variant="max"`` (genome-wide depletion): each pair on the variants both score, each method
    on its own max-score rows, with its own background ``rho``."""
    uni = load_universe(bundle, ds.name)
    collapse = _collapsed([metric], per_variant)[0]
    col = Collapsed(mdatas, bundle) if collapse else None
    arrays = col.arrays if collapse else load_universes(mdatas)
    if collapse:
        for md in mdatas:
            col.scored(md.name)
    q = metric.param or 0.95
    pairs = [(a, b) for i, a in enumerate(mdatas) for b in mdatas[i + 1:]]

    def task(pair):
        a, b = pair
        gene = uni.gene if metric.name in WITHIN_GENE else None
        if collapse:
            both = col.scored(a.name) & col.scored(b.name)
            pool_a, pool_b = col.pool(a.name, both), col.pool(b.name, both)
            wa = topq_weights(np.where(pool_a, arrays[a.name], np.nan), q)
            wb = topq_weights(np.where(pool_b, arrays[b.name], np.nan), q)
            res = depletion_paired(wa, wb, uni.obs, uni.exp, uni.rho(pool_a), uni.gene, rho_b=uni.rho(pool_b))
            return a.name, b.name, *paired_as_metric(metric.name, *res)
        pool = np.isfinite(arrays[a.name]) & np.isfinite(arrays[b.name])
        wa = topq_weights(np.where(pool, arrays[a.name], np.nan), q, gene)
        wb = topq_weights(np.where(pool, arrays[b.name], np.nan), q, gene)
        res = depletion_paired(wa, wb, uni.obs, uni.exp, uni.rho(pool), uni.gene)
        return a.name, b.name, *paired_as_metric(metric.name, *res)

    workers = resources.budget().workers_for(uni.gene.size * 48 + KERNEL_OVERHEAD, cap=len(pairs))
    info(f"  {ds.label} head-to-head: {len(pairs)} pairs, {workers} worker(s)")
    with ThreadPoolExecutor(max_workers=workers) as ex:
        out = list(ex.map(task, pairs))
    tag = {} if pervariant.check(per_variant) == "none" else {"per_variant": "max" if collapse else "none"}
    return [{"method_a": a, "method_b": b, "value_a": da, "value_b": db, "p_a": pa, "p_b": pb, **tag}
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
    info(f"  {ds.label} partition: {len(mdatas)} methods, {workers} worker(s)")
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(task, mdatas))
