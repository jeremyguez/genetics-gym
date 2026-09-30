"""``explain``: which residue features a method tracks, and which informative ones it misses.

* tracking      mean over genes of the within-gene Spearman correlation between
                the score and a feature (reported as its absolute value)
* performance   gnomAD depletion of the method's top 5%, within gene and genome-wide
* relevance     across methods, |Spearman| between the tracking of a feature and
                the within-gene depletion: features whose tracking goes with
                performance
* utility       the within-gene depletion reached by the feature used alone as a score
* utility_<ds>  the same feature ranking scored on a binary benchmark: enrichment of the
                within-gene top 5% (e.g. balanced ClinVar, Fig. 4d)
"""

from __future__ import annotations

import hashlib
import math
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import polars as pl
from scipy.stats import spearmanr

from geneticsgym import parallel, resources
from geneticsgym.analyses import population
from geneticsgym.analyses.common import Result, text_table
from geneticsgym.data.bundle import Bundle
from geneticsgym.datasets.registry import resolve as resolve_datasets
from geneticsgym.log import info
from geneticsgym.methods.aligned import MethodData
from geneticsgym.metrics.depletion import depletion, topq_weights
from geneticsgym.metrics.kernels import gene_lexsort
from geneticsgym.metrics.spec import parse_metrics

DEFAULT_FEATURES = ["rsasa", "foldx_ddg", "plddt", "mobidb_score", "delta_hydropathy", "blosum62",
                    "delta_molar_mass", "hydropathy", "molar_mass"]
FIG4_EXCLUDED = {"mu_snp", "blosum45", "blosum62", "blosum80", "hydropathy", "molar_mass", "initiator_methionine"}
HIGHLIGHT = ["rsasa", "foldx_ddg"]
MIN_GENE_ROWS = 10


def run(mdatas: list[MethodData], bundle: Bundle, features: list[str] | None = None, n_genes: int = 2000,
        q: float = 0.95, focus: list[str] | None = None, shapley: bool = False,
        shapley_features: list[str] | None = None, fit_cap: int | None = None, eval_cap: int | None = None,
        seed: int = 0, utility_datasets: list[str] | None = None, depletion_dataset: str = "gnomad",
        merge: str = "outer", shapley_only: bool = False) -> Result:
    """merge: outer (each method on every row it scores) or inner (every analysis restricted to the rows
    scored by all the methods, as in the manuscript's Fig. 4). shapley_only: the Shapley attribution alone,
    so that it can run beside the tracking and utility analyses."""
    from geneticsgym.analyses.shapley import EVAL_CAP, FIT_CAP

    fit_cap = FIT_CAP if fit_cap is None else fit_cap
    eval_cap = EVAL_CAP if eval_cap is None else eval_cap
    pool = population.merge_pool(merge, mdatas)
    available = set(bundle.full_manifest.get("features", []))
    feats = resolve_features(features, available)
    missing = [f for f in feats if f not in available]
    if missing:
        raise ValueError(f"Unknown feature(s): {', '.join(missing)}. Available: {', '.join(sorted(available))}")
    focus = focus or []
    res = Result(kind="explain", params={"methods": [m.name for m in mdatas], "features": feats, "q": q,
                                         "n_genes": n_genes, "seed": seed, "shapley": shapley,
                                         "utility_datasets": list(utility_datasets or []),
                                         "depletion_dataset": depletion_dataset, "merge": merge,
                                         "shapley_only": shapley_only})
    if shapley_only:
        _shapley(res, mdatas, bundle, population.load_universe(bundle, depletion_dataset), shapley_features,
                 available, q, fit_cap, eval_cap, seed, pool)
        wide = res.tables["shapley"].pivot(on="feature", index="method", values="value")
        res.summary = f"== Shapley attribution of the within-gene depletion ({merge})\n" + text_table(wide)
        return res

    info(f"explain: gnomAD depletion of each method ({merge})")
    gnomad = resolve_datasets(depletion_dataset, bundle)[0]
    perf_rows = population.bench_rows(gnomad, mdatas, parse_metrics([f"depletion_wg@{q}", f"depletion@{q}"]),
                                      bundle, merge)
    perf = (pl.DataFrame(perf_rows)
            .select("method", "label", "metric", "value")
            .with_columns(pl.col("metric").str.split("@").list.first())
            .pivot(on="metric", index=["method", "label"], values="value"))
    res.tables["performance"] = perf

    uni = population.load_universe(bundle, depletion_dataset)
    gene = uni.gene
    rows = _sample_rows(gene if pool is None else np.where(pool, gene, -1), n_genes, seed)
    g_sub = gene[rows]
    info(f"explain: tracking on {np.unique(g_sub).size:,} genes ({rows.size:,} rows, {merge}), "
         f"{len(feats)} features")
    labels = {md.name: md.method.label for md in mdatas}
    names = [md.name for md in mdatas]
    S = np.empty((rows.size, len(names)), dtype=np.float32, order="F")
    for j, md in enumerate(mdatas):
        S[:, j] = md.universe()[rows]
    F = np.empty((rows.size, len(feats)), dtype=np.float32, order="F")
    for j, f in enumerate(feats):
        F[:, j] = bundle.universe_column(f)[rows]
    out = []
    for i, j, r, ng in track_all(S, F, g_sub.astype(np.int32)):
        out.append({"method": names[i], "label": labels[names[i]], "feature": feats[j],
                    "tracking": abs(r) if r == r else math.nan, "tracking_signed": r, "n_genes": ng})
    del S, F
    tracking = (pl.DataFrame(out)
                .with_columns(pl.col("method").replace_strict({m: k for k, m in enumerate(names)}).alias("_o"))
                .sort("_o", "feature").drop("_o"))
    res.tables["tracking"] = tracking

    info("explain: utility of each feature used alone (within-gene top 5%)")
    bin_frames = _binary_frames(utility_datasets, bundle, pool)

    # a feature used alone is oriented like the methods track it (sign of their mean within-gene
    # correlation with it), not by the depletion it reaches, which would favour it
    mean_signed = dict(tracking.group_by("feature").agg(pl.col("tracking_signed").mean()).iter_rows())

    def util(f):
        col = bundle.universe_column(f)
        sign = -1 if (mean_signed.get(f) or 0) < 0 else 1
        fpool = np.isfinite(col) if pool is None else np.isfinite(col) & pool
        w = topq_weights(np.where(fpool, sign * col, np.nan), q, gene)
        out = {"feature": f, "utility": depletion(w, uni.obs, uni.exp, uni.rho(fpool)),
               "direction": "higher" if sign > 0 else "lower", "coverage": float(fpool.mean())}
        for name, (uid, y) in bin_frames.items():
            out[f"utility_{name}"] = _weighted_enrichment(w, fpool, uid, y)
        return out

    workers = resources.budget().workers_for(gene.size * 24 + population.KERNEL_OVERHEAD, cap=len(feats))
    with ThreadPoolExecutor(max_workers=workers) as ex:
        utility = pl.DataFrame(list(ex.map(util, feats)))

    targets = {"relevance": "depletion_wg"}
    for name, (uid, y) in bin_frames.items():
        info(f"explain: within-gene top 5% enrichment of each method on {name}")

        def enrich(md, uid=uid, y=y):
            s = md.universe() if pool is None else np.where(pool, md.universe(), np.nan)
            return _weighted_enrichment(topq_weights(s, q, gene), np.isfinite(s), uid, y)

        with ThreadPoolExecutor(max_workers=workers) as ex:
            vals = dict(zip(names, ex.map(enrich, mdatas)))
        perf = perf.with_columns(pl.col("method").replace_strict(vals, default=None, return_dtype=pl.Float64)
                                 .alias(f"enrichment_wg_{name}"))
        targets[f"relevance_{name}"] = f"enrichment_wg_{name}"
    res.tables["performance"] = perf

    rel_cols = {}
    for col, target in targets.items():
        perf_of = dict(zip(perf["method"], perf[target]))
        rel = []
        for f in feats:
            sub = tracking.filter(pl.col("feature") == f)
            x = sub["tracking_signed"].to_numpy()
            y = np.array([perf_of.get(m, np.nan) for m in sub["method"]], dtype=np.float64)
            ok = np.isfinite(x) & np.isfinite(y)
            rel.append(abs(spearmanr(x[ok], y[ok]).statistic) if ok.sum() >= 4 else math.nan)
        rel_cols[col] = rel
    others = tracking.filter(~pl.col("method").is_in(focus)) if focus else tracking
    med = others.group_by("feature").agg(pl.col("tracking").median().alias("median_tracking"))
    utility = (utility.with_columns([pl.Series(c, v) for c, v in rel_cols.items()])
               .join(med, on="feature", how="left"))
    res.tables["utility"] = utility
    res.params["highlight_features"] = [f for f in HIGHLIGHT if f in feats]

    if shapley:
        _shapley(res, mdatas, bundle, uni, shapley_features, available, q, fit_cap, eval_cap, seed, pool)

    res.summary = summarize(tracking, utility, perf, focus, res.tables.get("shapley"), merge)
    return res


def _shapley(res: Result, mdatas: list[MethodData], bundle: Bundle, uni: population.Universe,
             features: list[str] | None, available: set[str], q: float, fit_cap: int, eval_cap: int, seed: int,
             pool: np.ndarray | None) -> None:
    from geneticsgym.analyses.shapley import SHAPLEY_DEFAULT, run_shapley

    columns = available | set(bundle.universe_columns())
    sfeats = features or [f for f in SHAPLEY_DEFAULT if f in columns]
    missing = [f for f in sfeats if f not in columns]
    if missing:
        raise ValueError(f"Unknown Shapley feature(s): {', '.join(missing)}")
    res.tables["shapley"] = run_shapley(mdatas, bundle, uni, sfeats, q, fit_cap=fit_cap, eval_cap=eval_cap,
                                        seed=seed, pool=pool)
    res.params.update(shapley_features=sfeats, fit_cap=fit_cap, eval_cap=eval_cap)


def _patterns(M: np.ndarray, g: np.ndarray) -> tuple[list[int], list[np.ndarray]]:
    """Class of each column of M by its set of usable rows (finite, gene known), and one mask per class."""
    ids, masks, seen = [], [], {}
    for k in range(M.shape[1]):
        m = np.isfinite(M[:, k]) & (g >= 0)
        key = hashlib.blake2b(np.packbits(m).tobytes(), digest_size=16).digest()
        if key not in seen:
            seen[key] = len(masks)
            masks.append(m)
        ids.append(seen[key])
    return ids, masks


def track_all(S: np.ndarray, F: np.ndarray, g: np.ndarray,
              min_n: int = MIN_GENE_ROWS) -> list[tuple[int, int, float, int]]:
    """``mean_gene_spearman`` of every (column i of S, column j of F), as (i, j, r, n_genes).

    Pairs sharing the same complete rows form a group; within a group each column is ranked once rather
    than once per pair, and a pair only costs a per-gene sum of products. Same operations, same values.
    Columns are ranked in blocks sized to the memory budget, so small machines trade time for memory.
    """
    s_ids, s_masks = _patterns(S, g)
    f_ids, f_masks = _patterns(F, g)
    out = []
    groups = [(a, b) for a in range(len(s_masks)) for b in range(len(f_masks))]
    for n_group, (a, b) in enumerate(groups, 1):
        mi = [i for i, c in enumerate(s_ids) if c == a]
        fj = [j for j, c in enumerate(f_ids) if c == b]
        rows = np.flatnonzero(s_masks[a] & f_masks[b])
        if rows.size < min_n:
            out += [(i, j, math.nan, 0) for i in mi for j in fj]
            continue
        gg = g[rows].astype(np.int32)
        ng = int(gg.max()) + 1
        cnt = np.bincount(gg, minlength=ng).astype(np.float64)
        b_m, b_f = _block_sizes(rows.size, len(mi), len(fj))
        info(f"  tracking group {n_group}/{len(groups)}: {len(mi)} method(s) x {len(fj)} feature(s) on "
             f"{rows.size:,} rows (blocks of {b_m} x {b_f} columns)")
        done, total = 0, len(mi) * len(fj)
        for m0 in range(0, len(mi), b_m):
            ms = mi[m0:m0 + b_m]
            Dm, Vm = _rank_block(S, ms, rows, gg, ng)
            for f0 in range(0, len(fj), b_f):
                fs = fj[f0:f0 + b_f]
                Df, Vf = _rank_block(F, fs, rows, gg, ng)
                pairs = [(ki, kf) for ki in range(len(ms)) for kf in range(len(fs))]
                for ki, kf, r, n in parallel.run(_corr_task, pairs, {"Dm": Dm, "Df": Df, "Vm": Vm, "Vf": Vf,
                                                                     "g": gg, "cnt": cnt},
                                                 rows.size * 16 + (64 << 20), params={"min_n": min_n, "ng": ng},
                                                 threads_per_task=1):
                    out.append((ms[ki], fs[kf], r, n))
                del Df, Vf
                done += len(pairs)
                info(f"    {done}/{total} correlations")
            del Dm, Vm
    return out


def _block_sizes(n_rows: int, n_m: int, n_f: int) -> tuple[int, int]:
    """Method and feature columns ranked at once: each costs about 32 bytes per row (float32 input,
    float64 ranks, and their shared-memory copies); half of the remaining budget is used."""
    left = resources.budget().max_memory - resources.current_rss()
    room = max(2, int(0.5 * left) // (n_rows * 32))
    if n_m + n_f <= room:
        return n_m, n_f
    b_m = min(n_m, max(1, room // 2))
    return b_m, max(1, min(n_f, room - b_m))


def _rank_block(M: np.ndarray, cols: list[int], rows: np.ndarray, g: np.ndarray,
                ng: int) -> tuple[np.ndarray, np.ndarray]:
    """Centred within-gene midranks (rows x cols, float64) and their per-gene sums of squares (ng x cols)."""
    X = np.empty((rows.size, len(cols)), dtype=np.float32, order="F")
    for k, c in enumerate(cols):
        X[:, k] = M[rows, c]
    D = np.empty((rows.size, len(cols)), dtype=np.float64, order="F")
    V = np.empty((ng, len(cols)))
    for k, v in parallel.run(_rank_task, range(len(cols)), {"X": X, "g": g, "D": D}, rows.size * 64 + (64 << 20),
                             params={"ng": ng}, threads_per_task=1, writeback=("D",)):
        V[:, k] = v
    return D, V


def _rank_task(k: int) -> tuple[int, np.ndarray]:
    """Within-gene midranks of column k, centred on their gene mean, written into D; per-gene sum of squares."""
    a, ng = parallel.ARRAYS, parallel.PARAMS["ng"]
    g = a["g"]
    r = _midranks(a["X"][:, k].astype(np.float64), g)
    safe = np.maximum(np.bincount(g, minlength=ng).astype(np.float64), 1)
    d = r - (np.bincount(g, r, ng) / safe)[g]
    a["D"][:, k] = d
    return k, np.bincount(g, d * d, ng)


def _corr_task(pair: tuple[int, int]) -> tuple[int, int, float, int]:
    a, p = parallel.ARRAYS, parallel.PARAMS
    ki, kf = pair
    cov = np.bincount(a["g"], a["Dm"][:, ki] * a["Df"][:, kf], p["ng"])
    vs, vf = a["Vm"][:, ki], a["Vf"][:, kf]
    good = (a["cnt"] >= p["min_n"]) & (vs > 0) & (vf > 0)
    if not good.any():
        return ki, kf, math.nan, 0
    return ki, kf, float((cov[good] / np.sqrt(vs[good] * vf[good])).mean()), int(good.sum())


def resolve_features(features: list[str] | None, available: set[str]) -> list[str]:
    """Explicit list, or a preset: default (nine residue descriptors), fig4 (the manuscript's 42), all."""
    if not features or features == ["default"]:
        return [f for f in DEFAULT_FEATURES if f in available]
    if features == ["fig4"]:
        return sorted(f for f in available if f not in FIG4_EXCLUDED)
    if features == ["all"]:
        return sorted(f for f in available if f != "mu_snp")
    return features


def _binary_frames(names: list[str] | None, bundle: Bundle,
                   pool: np.ndarray | None = None) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Universe rows and labels of binary benchmarks (rows outside the universe dropped). With ``pool`` (inner
    merge), rows outside it are dropped too and a gene-balanced benchmark is re-balanced on the rows left."""
    from geneticsgym.engine.frame import balance_parent, build_frame, rebalance

    out = {}
    for ds in resolve_datasets(names or [], bundle) if names else []:
        if ds.kind != "binary":
            raise ValueError(f"--utility-datasets takes binary benchmarks; {ds.name} is {ds.kind}.")
        parent = balance_parent(ds) if pool is not None else None
        df = build_frame(resolve_datasets(parent, bundle)[0] if parent else ds, [], bundle) \
            .filter(pl.col("uid").is_not_null())
        if pool is not None:
            df = df.filter(pl.Series(pool[df["uid"].to_numpy()]))
            if parent:
                df = rebalance(df)
        out[ds.name] = (df["uid"].cast(pl.Int64).to_numpy(), df["y"].cast(pl.Boolean).to_numpy())
    return out


def _weighted_enrichment(w: np.ndarray, pool: np.ndarray, uid: np.ndarray, y: np.ndarray) -> float:
    """Enrichment of a (fractional) selection among the benchmark variants the feature covers."""
    ok = pool[uid]
    wu, yu = w[uid][ok], y[ok]
    n_pos, n_neg = yu.sum(), (~yu).sum()
    tp, fp = float(wu[yu].sum()), float(wu[~yu].sum())
    if n_pos == 0 or n_neg == 0 or fp <= 0:
        return math.nan
    return (tp / n_pos) / (fp / n_neg)


def _sample_rows(gene: np.ndarray, n_genes: int, seed: int) -> np.ndarray:
    present = np.flatnonzero(np.bincount(gene[gene >= 0]) >= MIN_GENE_ROWS)
    if n_genes and n_genes < present.size:
        present = np.random.default_rng(seed).choice(present, n_genes, replace=False)
    keep = np.zeros(int(gene.max()) + 1, dtype=bool)
    keep[present] = True
    return np.flatnonzero((gene >= 0) & keep[np.maximum(gene, 0)])


def _midranks(x: np.ndarray, g: np.ndarray) -> np.ndarray:
    """Within-gene average ranks (1-based), ties sharing their mean rank."""
    order = gene_lexsort(x, g)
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
              shap: pl.DataFrame | None, merge: str = "outer") -> str:
    lines = [f"== gnomAD depletion of the top 5% ({merge})"]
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
