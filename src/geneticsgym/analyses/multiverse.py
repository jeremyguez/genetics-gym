"""``multiverse``: how much method rankings depend on the analysis choices.

A combo is one (dataset, metric, merge) choice; each gives a ranking of the
methods (1 = best): by value for the outer and inner merges, by Copeland wins
for head-to-head. A combo is kept when no method has a missing value and at
least one pair of methods differs significantly (head-to-head: the paired test;
outer / inner: each point estimate lies outside the other method's CI).

Outputs
  ranks               one row per (combo, method)
  combos              one row per combo, with the keep flags
  rank_summary        best / median / worst / mean rank of each method over the kept combos
  axis_sensitivity    one-factor-at-a-time: mean 1 - Kendall tau_b between combos differing on one axis only,
                      and how often the top-ranked method changes
  pcoa_*              classical MDS of the combos on 1 - tau_b, with method vectors (Spearman of -rank with
                      each axis, so an arrow points toward the combos that favour the method)
"""

from __future__ import annotations

import math
from itertools import combinations
from pathlib import Path

import numpy as np
import polars as pl
from scipy.stats import kendalltau, spearmanr

from geneticsgym.analyses import bench as B
from geneticsgym.analyses import compare as C
from geneticsgym.analyses.common import Result, text_table
from geneticsgym.data.bundle import Bundle
from geneticsgym.datasets.registry import Dataset
from geneticsgym.engine import pervariant
from geneticsgym.log import info
from geneticsgym.methods.aligned import MethodData
from geneticsgym.metrics.spec import Metric, parse_metrics

DEFAULT_METRICS = ["enrichment@0.9", "enrichment@0.95", "enrichment@0.99", "auroc", "auprc", "pauc@0.05"]
COUNT_QUANTILES = (0.9, 0.95, 0.99)
MERGES = ("h2h", "outer", "inner")
AXES = {"dataset": "Dataset", "metric": "Metric", "merge": "Merging scheme"}
MIN_COMMON = 4
MIN_VECTOR_COMBOS = 10


def default_metrics(ds: Dataset) -> list[str]:
    """``DEFAULT_METRICS``, or for a count benchmark its own genome-wide metric (depletion for gnomAD,
    observed / expected for the de novo cohorts) at each of ``COUNT_QUANTILES``."""
    if ds.kind != "counts":
        return DEFAULT_METRICS
    names = dict.fromkeys(m.name for m in parse_metrics(B.default_metrics(ds)) if not m.name.endswith("_wg"))
    return [f"{n}@{q}" for n in names for q in COUNT_QUANTILES]


def _plan(datasets: list[Dataset], metrics: list[Metric] | None) -> list[tuple[list[Dataset], list[Metric]]]:
    if metrics is not None:
        return [(datasets, metrics)]
    groups: dict[tuple[str, ...], list[Dataset]] = {}
    for d in datasets:
        groups.setdefault(tuple(default_metrics(d)), []).append(d)
    return [(dss, parse_metrics(list(keys))) for keys, dss in groups.items()]


def run(mdatas: list[MethodData], datasets: list[Dataset], metrics: list[Metric] | None, bundle: Bundle,
        merges: list[str] | None = None, alpha: float = 0.05, n_boot: int = 200, require_sig: bool = True,
        n_axes: int = 6, analytic: bool = True, per_variant: str = "none",
        cutoff_scope: str | None = None) -> Result:
    """``metrics=None``: each dataset's ``default_metrics``."""
    pv = pervariant.check(per_variant)
    merges = list(merges or MERGES)
    bad = [m for m in merges if m not in MERGES]
    if bad:
        raise ValueError(f"unknown merge(s) {bad}; choose among {', '.join(MERGES)}")
    if len(mdatas) < MIN_COMMON:
        raise ValueError(f"multiverse needs at least {MIN_COMMON} methods.")
    plan = _plan(datasets, metrics)
    all_metrics = list({m.key: m for _, ms in plan for m in ms}.values())
    res = Result(kind="multiverse", params={"methods": [m.name for m in mdatas],
                                            "datasets": [d.name for d in datasets],
                                            "metrics": [m.key for m in all_metrics], "merges": merges,
                                            "alpha": alpha, "n_boot": n_boot, "require_sig": require_sig,
                                            "analytic": analytic, "per_variant": pv,
                                            "cutoff_scope": cutoff_scope or "per dataset"})
    lower = {m.key: m.lower_is_better for m in all_metrics}
    labels = {d.name: d.label for d in datasets}
    parts = []
    for merge in merges:
        info(f"multiverse: merge {merge}")
        for dss, mets in plan:
            if merge == "h2h":
                r = C.run(mdatas, dss, mets, bundle, merge="h2h", alpha=alpha, n_boot=n_boot, analytic=analytic,
                          per_variant=pv, cutoff_scope=cutoff_scope)
                parts.append(_h2h_ranks(r.tables["pairs"], r.tables["ranking"]))
            else:
                r = B.run(mdatas, dss, mets, bundle, merge=merge, n_boot=n_boot, analytic=analytic,
                          per_variant=pv, cutoff_scope=cutoff_scope)
                parts.append(_value_ranks(r.tables["results"], merge, lower))
            res.notes += [n for n in r.notes if n != pervariant.NOTE]
    ranks = pl.concat([p for p in parts if p.height], how="diagonal_relaxed")
    res = _summarise_ranks(res, ranks, labels, require_sig, n_axes)
    if pv == "max":
        res.notes.append(pervariant.NOTE)
        res.summary = "Each variant counted once (per_variant=max).\n" + res.summary
    return res


def combine(folders: list[Path], require_sig: bool = True, n_axes: int = 6) -> Result:
    """One multiverse over the combos of finished runs (e.g. the nine datasets and gnomAD, Extended Data
    Fig. 9a), from their ``ranks.tsv`` and ``combos.tsv``: nothing is re-evaluated."""
    parts, labels = [], {}
    for d in folders:
        r = pl.read_csv(Path(d) / "ranks.tsv", separator="\t")
        c = pl.read_csv(Path(d) / "combos.tsv", separator="\t")
        labels.update(dict(zip(c["dataset"].to_list(), c["dataset_label"].to_list())))
        parts.append(r.join(c.select("combo", "pass_nan", "pass_sig"), on="combo").drop("combo"))
    ranks = pl.concat(parts, how="diagonal_relaxed").with_columns(pl.col("rank").cast(pl.Int32))
    res = Result(kind="multiverse", params={"methods": ranks["method"].unique(maintain_order=True).to_list(),
                                            "datasets": list(labels), "combined_from": [str(d) for d in folders],
                                            "require_sig": require_sig})
    return _summarise_ranks(res, ranks, labels, require_sig, n_axes)


def _summarise_ranks(res: Result, ranks: pl.DataFrame, labels: dict[str, str], require_sig: bool,
                     n_axes: int) -> Result:
    ranks = ranks.with_columns(
        pl.col("dataset").replace_strict(labels, default=pl.col("dataset")).alias("dataset_label"),
        pl.concat_str(["dataset", "metric", "merge"], separator=" | ").alias("combo"))
    combos = (ranks.group_by("combo", "dataset", "dataset_label", "metric", "merge", maintain_order=True)
              .agg(pl.col("pass_nan").first(), pl.col("pass_sig").first(), pl.len().alias("n_methods")))
    combos = combos.with_columns((pl.col("pass_nan") & (pl.col("pass_sig") | (not require_sig))).alias("kept"))
    res.tables["ranks"] = ranks.select("combo", "dataset", "metric", "merge", "method", "rank", "value")
    res.tables["combos"] = combos
    kept = ranks.join(combos.filter("kept").select("combo"), on="combo")
    n_kept = kept.select("combo").n_unique()
    if n_kept < 2:
        res.summary = f"Only {n_kept} combo(s) kept out of {combos.height}: nothing to compare."
        return res
    res.tables["rank_summary"] = (kept.group_by("method").agg(
        pl.col("rank").min().alias("best"), pl.col("rank").median().alias("median"),
        pl.col("rank").max().alias("worst"), pl.col("rank").mean().round(3).alias("mean"),
        pl.len().alias("n_combos")).sort(["median", "mean", "method"]))
    rank_of, meta = _rank_vectors(kept)
    D = _distance_matrix(rank_of)
    res.tables["axis_sensitivity"] = _ofat(meta, rank_of, D)
    pc, mv, ax, neg = _pcoa(D, meta, rank_of, n_axes)
    res.tables["pcoa_combos"], res.tables["pcoa_methods"], res.tables["pcoa_axes"] = pc, mv, ax
    res.notes.append(f"PCoA negative-eigenvalue mass {neg:.2f} (1 - tau_b is not exactly Euclidean).")
    res.summary = summarize(res, combos)
    return res


def _value_ranks(results: pl.DataFrame, merge: str, lower: dict[str, bool]) -> pl.DataFrame:
    rows = []
    for (ds, metric), sub in results.group_by(["dataset", "metric"], maintain_order=True):
        v = sub["value"].cast(pl.Float64).fill_null(np.nan).to_numpy()
        lo = sub["ci_low"].cast(pl.Float64).fill_null(np.nan).to_numpy()
        hi = sub["ci_high"].cast(pl.Float64).fill_null(np.nan).to_numpy()
        pass_nan = bool(np.isfinite(v).all())
        sig = False
        for i, j in combinations(range(v.size), 2):
            if (v[i] > hi[j] or v[i] < lo[j]) and (v[j] > hi[i] or v[j] < lo[i]):
                sig = True
                break
        key = v if lower.get(metric, False) else -v
        rank = pl.Series(np.where(np.isfinite(key), key, np.inf)).rank("min").cast(pl.Int32)
        rows.append(pl.DataFrame({"dataset": ds, "metric": metric, "merge": merge, "method": sub["method"],
                                  "rank": rank, "value": v, "pass_nan": pass_nan, "pass_sig": sig}))
    return pl.concat(rows) if rows else pl.DataFrame()


def _h2h_ranks(pairs: pl.DataFrame, ranking: pl.DataFrame) -> pl.DataFrame:
    if ranking.height == 0:
        return pl.DataFrame()
    flags = pairs.group_by("dataset", "metric").agg(
        (pl.col("value_a").is_finite() & pl.col("value_b").is_finite()).all().alias("pass_nan"),
        pl.col("significant").any().alias("pass_sig"))
    return (ranking.select("dataset", "metric", "method", pl.col("rank").cast(pl.Int32))
            .with_columns(pl.lit("h2h").alias("merge"), pl.lit(None, pl.Float64).alias("value"))
            .join(flags, on=["dataset", "metric"], how="left"))


def _rank_vectors(kept: pl.DataFrame) -> tuple[dict[str, dict[str, float]], pl.DataFrame]:
    meta = kept.select("combo", "dataset", "dataset_label", "metric", "merge").unique(maintain_order=True)
    rank_of = {}
    for (combo,), sub in kept.group_by(["combo"], maintain_order=True):
        rank_of[combo] = dict(zip(sub["method"].to_list(), sub["rank"].cast(pl.Float64).to_list()))
    return rank_of, meta


def tau_distance(a: dict[str, float], b: dict[str, float]) -> float:
    common = sorted(set(a) & set(b))
    if len(common) < MIN_COMMON:
        return math.nan
    ra, rb = [a[m] for m in common], [b[m] for m in common]
    if len(set(ra)) < 2 or len(set(rb)) < 2:
        return math.nan
    tau = kendalltau(ra, rb).statistic
    return math.nan if tau != tau else 1.0 - tau


def _distance_matrix(rank_of: dict) -> np.ndarray:
    keys = list(rank_of)
    n = len(keys)
    D = np.full((n, n), np.nan)
    np.fill_diagonal(D, 0.0)
    for i in range(n):
        for j in range(i + 1, n):
            D[i, j] = D[j, i] = tau_distance(rank_of[keys[i]], rank_of[keys[j]])
    return D


def _winner(r: dict[str, float]) -> frozenset:
    best = min(r.values())
    return frozenset(m for m, v in r.items() if v == best)


def _ofat(meta: pl.DataFrame, rank_of: dict, D: np.ndarray) -> pl.DataFrame:
    rows = meta.to_dicts()
    keys = list(rank_of)
    idx = {k: i for i, k in enumerate(keys)}
    out = []
    for axis, label in AXES.items():
        others = [a for a in AXES if a != axis]
        ds, wins = [], []
        for a, b in combinations(rows, 2):
            if a[axis] != b[axis] and all(a[o] == b[o] for o in others):
                d = D[idx[a["combo"]], idx[b["combo"]]]
                if d == d:
                    ds.append(d)
                    wins.append(_winner(rank_of[a["combo"]]) != _winner(rank_of[b["combo"]]))
        n = len(ds)
        out.append({"axis": axis, "label": label, "n_pairs": n,
                    "mean_d": float(np.mean(ds)) if n else math.nan,
                    "se_d": float(np.std(ds, ddof=1) / math.sqrt(n)) if n > 1 else math.nan,
                    "median_d": float(np.median(ds)) if n else math.nan,
                    "winner_change_rate": float(np.mean(wins)) if n else math.nan})
    return pl.DataFrame(out)


def _pcoa(D: np.ndarray, meta: pl.DataFrame, rank_of: dict, n_axes: int):
    Dm = np.where(np.isfinite(D), D, 1.0)
    n = Dm.shape[0]
    J = np.eye(n) - 1.0 / n
    Bm = -0.5 * J @ (Dm ** 2) @ J
    eig, vec = np.linalg.eigh(Bm)
    order = np.argsort(eig)[::-1]
    eig, vec = eig[order], vec[:, order]
    pos = np.clip(eig, 0, None)
    var = pos / pos.sum() if pos.sum() > 0 else pos
    neg = float(np.abs(eig[eig < 0]).sum() / np.abs(eig).sum()) if np.abs(eig).sum() > 0 else 0.0
    k = min(n_axes, int((eig > 1e-12).sum()), n)
    pts = vec[:, :k] * np.sqrt(np.clip(eig[:k], 0, None))
    combos = meta.with_columns([pl.Series(f"pc{i + 1}", pts[:, i]) for i in range(max(k, 2))
                                if i < pts.shape[1]])
    for c in ("pc1", "pc2"):
        if c not in combos.columns:
            combos = combos.with_columns(pl.lit(0.0).alias(c))
    keys = list(rank_of)
    methods = sorted({m for r in rank_of.values() for m in r})
    vecs = []
    for m in methods:
        v = np.array([rank_of[c].get(m, np.nan) for c in keys])
        ok = np.isfinite(v)
        if ok.sum() < MIN_VECTOR_COMBOS:
            continue
        if np.ptp(v[ok]) == 0:
            a1 = a2 = 0.0
        else:
            a1 = spearmanr(-v[ok], combos["pc1"].to_numpy()[ok]).statistic
            a2 = spearmanr(-v[ok], combos["pc2"].to_numpy()[ok]).statistic
        vecs.append({"method": m, "pc1": float(a1), "pc2": float(a2), "length": float(math.hypot(a1, a2))})
    mv = pl.DataFrame(vecs, schema={"method": pl.Utf8, "pc1": pl.Float64, "pc2": pl.Float64, "length": pl.Float64})
    axes = pl.DataFrame({"axis": [f"pc{i + 1}" for i in range(len(eig))], "eigenvalue": eig, "var_explained": var})
    return combos, mv.sort("length", descending=True), axes, neg


def summarize(res: Result, combos: pl.DataFrame) -> str:
    kept = combos.filter("kept").height
    lines = [f"== {kept} of {combos.height} combos kept (no missing value"
             + (", at least one significant pair)" if res.params["require_sig"] else ")")]
    lines.append(text_table(res.tables["rank_summary"]))
    lines.append("\n== Ranking change when one choice varies (1 - Kendall tau_b)")
    lines.append(text_table(res.tables["axis_sensitivity"].select("label", "n_pairs", "mean_d", "median_d",
                                                                  "winner_change_rate")))
    ax = res.tables["pcoa_axes"]
    lines.append(f"\nPCoA: axis 1 {100 * ax['var_explained'][0]:.0f}%, axis 2 {100 * ax['var_explained'][1]:.0f}% "
                 "of positive inertia.")
    return "\n".join(lines)
