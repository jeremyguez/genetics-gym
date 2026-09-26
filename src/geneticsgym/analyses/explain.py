"""``explain``: which residue features a method tracks, and which informative ones it misses.

* tracking      mean over genes of the within-gene Spearman correlation between
                the score and a feature (reported as its absolute value)
* performance   gnomAD depletion of the method's top 5%, within gene and genome-wide
* relevance     across methods, |Spearman| between the tracking of a feature and
                the within-gene depletion: features whose tracking goes with
                performance
* utility       the within-gene depletion reached by the feature used alone as a score
"""

from __future__ import annotations

import math
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import polars as pl
from scipy.stats import spearmanr

from geneticsgym import resources
from geneticsgym.analyses import population
from geneticsgym.analyses.common import Result, text_table
from geneticsgym.data.bundle import Bundle
from geneticsgym.datasets.registry import resolve as resolve_datasets
from geneticsgym.log import info
from geneticsgym.methods.aligned import MethodData
from geneticsgym.metrics.depletion import depletion, topq_weights
from geneticsgym.metrics.spec import parse_metrics

DEFAULT_FEATURES = ["rsasa", "foldx_ddg", "plddt", "mobidb_score", "delta_hydropathy", "blosum62",
                    "delta_molar_mass", "hydropathy", "molar_mass"]
HIGHLIGHT = ["rsasa", "foldx_ddg"]
MIN_GENE_ROWS = 10


def run(mdatas: list[MethodData], bundle: Bundle, features: list[str] | None = None, n_genes: int = 2000,
        q: float = 0.95, focus: list[str] | None = None, shapley: bool = False,
        shapley_features: list[str] | None = None, fit_cap: int = 2_000_000, seed: int = 0) -> Result:
    available = set(bundle.full_manifest.get("features", []))
    feats = features or [f for f in DEFAULT_FEATURES if f in available]
    missing = [f for f in feats if f not in available]
    if missing:
        raise ValueError(f"Unknown feature(s): {', '.join(missing)}. Available: {', '.join(sorted(available))}")
    focus = focus or []
    res = Result(kind="explain", params={"methods": [m.name for m in mdatas], "features": feats, "q": q,
                                         "n_genes": n_genes, "seed": seed, "shapley": shapley})

    info("explain: gnomAD depletion of each method (outer)")
    gnomad = resolve_datasets("gnomad", bundle)[0]
    perf_rows = population.bench_rows(gnomad, mdatas, parse_metrics([f"depletion_wg@{q}", f"depletion@{q}"]),
                                      bundle, "outer")
    perf = (pl.DataFrame(perf_rows)
            .select("method", "label", "metric", "value")
            .with_columns(pl.col("metric").str.split("@").list.first())
            .pivot(on="metric", index=["method", "label"], values="value"))
    res.tables["performance"] = perf

    uni = population.Universe(bundle, "gnomad")
    gene = uni.gene
    rows = _sample_rows(gene, n_genes, seed)
    g_sub = gene[rows]
    info(f"explain: tracking on {np.unique(g_sub).size:,} genes ({rows.size:,} rows), {len(feats)} features")
    fsub = {f: bundle.universe_column(f)[rows] for f in feats}
    ssub = {md.name: md.universe()[rows] for md in mdatas}
    labels = {md.name: md.method.label for md in mdatas}

    def track(task):
        m, f = task
        r, ng = mean_gene_spearman(ssub[m], fsub[f], g_sub)
        return {"method": m, "label": labels[m], "feature": f, "tracking": abs(r) if r == r else math.nan,
                "tracking_signed": r, "n_genes": ng}

    tasks = [(md.name, f) for md in mdatas for f in feats]
    workers = resources.budget().workers_for(rows.size * 120 + (64 << 20), cap=len(tasks))
    with ThreadPoolExecutor(max_workers=workers) as ex:
        tracking = pl.DataFrame(list(ex.map(track, tasks)))
    ssub.clear()
    res.tables["tracking"] = tracking

    info("explain: utility of each feature used alone (within-gene top 5%)")

    def util(f):
        col = bundle.universe_column(f)
        sign = _best_sign(col[rows].astype(np.float64), g_sub, uni, rows, q)
        pool = np.isfinite(col)
        w = topq_weights(sign * col, q, gene)
        return {"feature": f, "utility": depletion(w, uni.obs, uni.exp, uni.rho(pool)),
                "direction": "higher" if sign > 0 else "lower", "coverage": float(pool.mean())}

    workers = resources.budget().workers_for(gene.size * 24 + population.KERNEL_OVERHEAD, cap=len(feats))
    with ThreadPoolExecutor(max_workers=workers) as ex:
        utility = pl.DataFrame(list(ex.map(util, feats)))

    perf_wg = dict(zip(perf["method"], perf["depletion_wg"]))
    rel = []
    for f in feats:
        sub = tracking.filter(pl.col("feature") == f)
        x = sub["tracking_signed"].to_numpy()
        y = np.array([perf_wg.get(m, np.nan) for m in sub["method"]])
        ok = np.isfinite(x) & np.isfinite(y)
        rel.append(abs(spearmanr(x[ok], y[ok]).statistic) if ok.sum() >= 4 else math.nan)
    others = tracking.filter(~pl.col("method").is_in(focus)) if focus else tracking
    med = others.group_by("feature").agg(pl.col("tracking").median().alias("median_tracking"))
    utility = (utility.with_columns(pl.Series("relevance", rel))
               .join(med, on="feature", how="left"))
    res.tables["utility"] = utility
    res.params["highlight_features"] = [f for f in HIGHLIGHT if f in feats]

    if shapley:
        from geneticsgym.analyses.shapley import SHAPLEY_DEFAULT, run_shapley

        sfeats = shapley_features or [f for f in SHAPLEY_DEFAULT if f in available]
        res.tables["shapley"] = run_shapley(mdatas, bundle, uni, sfeats, q, fit_cap, seed)
        res.params["shapley_features"] = sfeats

    res.summary = summarize(tracking, utility, perf, focus, res.tables.get("shapley"))
    return res


def _sample_rows(gene: np.ndarray, n_genes: int, seed: int) -> np.ndarray:
    present = np.flatnonzero(np.bincount(gene[gene >= 0]) >= MIN_GENE_ROWS)
    if n_genes and n_genes < present.size:
        present = np.random.default_rng(seed).choice(present, n_genes, replace=False)
    keep = np.zeros(int(gene.max()) + 1, dtype=bool)
    keep[present] = True
    return np.flatnonzero((gene >= 0) & keep[np.maximum(gene, 0)])


def _best_sign(x: np.ndarray, g: np.ndarray, uni: population.Universe, rows: np.ndarray, q: float) -> int:
    """Orientation of a feature: the direction whose within-gene top-q is more depleted on the gene sample."""
    obs, exp = uni.obs[rows], uni.exp[rows]
    pool = np.isfinite(x) & (exp > 0)
    rho = float(obs[pool].sum() / exp[pool].sum()) if pool.any() else 1.0
    d_hi = depletion(topq_weights(x, q, g), obs, exp, rho)
    d_lo = depletion(topq_weights(-x, q, g), obs, exp, rho)
    return 1 if (d_hi if d_hi == d_hi else -1) >= (d_lo if d_lo == d_lo else -1) else -1


def _midranks(x: np.ndarray, g: np.ndarray) -> np.ndarray:
    """Within-gene average ranks (1-based), ties sharing their mean rank."""
    order = np.lexsort((x, g))
    xs, gs = x[order], g[order]
    n = xs.size
    gstart = np.ones(n, dtype=bool)
    gstart[1:] = gs[1:] != gs[:-1]
    gfirst = np.flatnonzero(gstart)
    gidx = np.cumsum(gstart) - 1
    tstart = gstart.copy()
    tstart[1:] |= xs[1:] != xs[:-1]
    tfirst = np.flatnonzero(tstart)
    tlast = np.append(tfirst[1:], n) - 1
    tid = np.cumsum(tstart) - 1
    mid = (tfirst[tid] + tlast[tid]) / 2.0 - gfirst[gidx] + 1.0
    out = np.empty(n)
    out[order] = mid
    return out


def mean_gene_spearman(s: np.ndarray, f: np.ndarray, g: np.ndarray, min_n: int = MIN_GENE_ROWS) -> tuple[float, int]:
    """Mean over genes of the within-gene Spearman correlation (genes with >= min_n complete rows)."""
    ok = np.isfinite(s) & np.isfinite(f) & (g >= 0)
    if ok.sum() < min_n:
        return math.nan, 0
    s, f, g = s[ok].astype(np.float64), f[ok].astype(np.float64), g[ok].astype(np.int64)
    rs, rf = _midranks(s, g), _midranks(f, g)
    ng = int(g.max()) + 1
    cnt = np.bincount(g, minlength=ng).astype(np.float64)
    safe = np.maximum(cnt, 1)
    ms = np.bincount(g, rs, ng) / safe
    mf = np.bincount(g, rf, ng) / safe
    ds, df_ = rs - ms[g], rf - mf[g]
    cov = np.bincount(g, ds * df_, ng)
    vs = np.bincount(g, ds * ds, ng)
    vf = np.bincount(g, df_ * df_, ng)
    good = (cnt >= min_n) & (vs > 0) & (vf > 0)
    if not good.any():
        return math.nan, 0
    r = cov[good] / np.sqrt(vs[good] * vf[good])
    return float(r.mean()), int(good.sum())


def summarize(tracking: pl.DataFrame, utility: pl.DataFrame, perf: pl.DataFrame, focus: list[str],
              shap: pl.DataFrame | None) -> str:
    lines = ["== gnomAD depletion of the top 5% (outer)"]
    lines.append(text_table(perf.sort("depletion_wg", descending=True, nulls_last=True)
                            .select(pl.col("label").alias("method"), "depletion_wg", "depletion")))
    lines.append("\n== Features: utility alone, relevance to performance, median tracking by other methods")
    lines.append(text_table(utility.sort("utility", descending=True, nulls_last=True)
                            .select("feature", "utility", "direction", "relevance", "median_tracking")))
    for m in focus:
        t = tracking.filter(pl.col("method") == m).join(utility.select("feature", "median_tracking", "utility"),
                                                         on="feature")
        if t.height == 0:
            continue
        t = t.with_columns((pl.col("tracking") - pl.col("median_tracking")).alias("vs_median"))
        lines.append(f"\n== {m}: tracking of each feature vs the median of the other methods")
        lines.append(text_table(t.sort("utility", descending=True).select("feature", "tracking", "median_tracking",
                                                                          "vs_median", "utility")))
        under = t.filter((pl.col("vs_median") < 0) & (pl.col("utility") > utility["utility"].median()))
        if under.height:
            lines.append("Informative features your method tracks less than most: "
                         + ", ".join(under["feature"].to_list()))
    if shap is not None and shap.height:
        lines.append("\n== Shapley attribution of the within-gene depletion")
        wide = shap.pivot(on="feature", index="method", values="value")
        lines.append(text_table(wide))
    return "\n".join(lines)
