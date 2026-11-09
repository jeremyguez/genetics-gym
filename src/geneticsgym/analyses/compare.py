"""``compare``: rank methods against each other.

Default merge is head-to-head (h2h): every pair of methods is compared on the
variants both score, at operating points defined on that pair intersection
(genome-wide, or within the benchmark for ``cutoff_scope: dataset``),
with a one-sided paired test (Fisher on the 2x2 of selected positives and
negatives for enrichment, DeLong for AUROC, paired bootstrap for AUPRC / pAUC
and custom metrics, gene-clustered delta method for depletion). Within-gene
enrichment selects each method's top variants by its own full-pool within-gene
percentile, as in ``bench``, on the variants both methods score. Methods are
ranked by their number of significant wins (Copeland), ties broken by the mean
p-value of those wins. ``--merge outer|inner`` ranks by point value instead.
"""

from __future__ import annotations

import math
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import polars as pl

from geneticsgym import resources
from geneticsgym.analyses import bench as bench_mod
from geneticsgym.analyses import population
from geneticsgym.analyses.common import Result, leakage_table, text_table
from geneticsgym.data.bundle import Bundle
from geneticsgym.datasets.registry import Dataset
from geneticsgym.engine import pervariant
from geneticsgym.engine.cutoffs import CutoffResolver, dataset_cutoff
from geneticsgym.engine.cutoffs import cutoff_scope as scope_of
from geneticsgym.engine.frame import arrays
from geneticsgym.log import info
from geneticsgym.methods.aligned import MethodData
from geneticsgym.metrics import binary, curves
from geneticsgym.metrics.depletion import in_top_percentile
from geneticsgym.metrics.spec import Metric


def run(mdatas: list[MethodData], datasets: list[Dataset], metrics: list[Metric], bundle: Bundle,
        merge: str = "h2h", alpha: float = 0.05, n_boot: int = 200, analytic: bool = True,
        per_variant: str = "none", cutoff_scope: str | None = None) -> Result:
    """``cutoff_scope`` (genome | dataset) replaces every dataset's own scope; None keeps them."""
    pv = pervariant.check(per_variant)
    if merge in ("outer", "inner"):
        res = bench_mod.run(mdatas, datasets, metrics, bundle, merge=merge, n_boot=n_boot, analytic=analytic,
                            per_variant=pv, cutoff_scope=cutoff_scope)
        res.kind = "compare"
        res.tables["ranking"] = _rank_by_value(res.tables["results"], {m.key for m in metrics if m.lower_is_better})
        res.summary = _summary_ranking(res.tables["ranking"], merge) + "\n" + res.summary
        return res
    res = Result(kind="compare", params={"methods": [m.name for m in mdatas], "datasets": [d.name for d in datasets],
                                         "metrics": [m.key for m in metrics], "merge": merge, "alpha": alpha,
                                         "n_boot": n_boot, "analytic": analytic, "per_variant": pv,
                                         "cutoff_scope": {d.name: scope_of(d, cutoff_scope) for d in datasets}})
    resolver = CutoffResolver(mdatas, bundle, pv)
    names = [md.name for md in mdatas]
    pair_rows: list[dict] = []
    for ds in datasets:
        ms = bench_mod.metrics_for(ds, metrics)
        if not ms:
            continue
        info(f"compare: {ds.label} head-to-head over {len(mdatas) * (len(mdatas) - 1) // 2} pairs")
        if ds.is_builtin and ds.bundle == "full":
            for metric in ms:
                for r in population.h2h_rows(ds, mdatas, metric, bundle, pv):
                    tag = {"per_variant": r["per_variant"]} if "per_variant" in r else {}
                    pair_rows.append(_finish_pair(r, ds, metric, alpha) | tag)
            continue
        need_wg = any(m.name == "enrichment_wg" for m in ms)
        for df, sub, tag in bench_mod.frames(ds, mdatas, ms, bundle, merge, names, pv, gene_cols=need_wg):
            out = _h2h_frame(df, ds, mdatas, sub, resolver, alpha, n_boot, analytic, scope_of(ds, cutoff_scope))
            pair_rows += [dict(r, per_variant=tag) for r in out] if tag else out
    resolver.release()
    pairs = pl.DataFrame(pair_rows, infer_schema_length=None)
    labels = {md.name: md.method.label for md in mdatas}
    ranking = copeland(pairs, [md.name for md in mdatas], alpha) if pairs.height else pl.DataFrame()
    if ranking.height:
        ranking = ranking.with_columns(pl.col("method").replace_strict(labels, default=None).alias("label"))
    res.tables["pairs"] = pairs
    res.tables["ranking"] = ranking
    res.tables["leakage"] = leakage_table([md.method for md in mdatas], datasets)
    res.summary = _summary_ranking(ranking, merge)
    if pv == "max":
        res.notes.append(pervariant.NOTE)
        res.summary = "Each variant counted once (per_variant=max).\n" + res.summary
    return res


def _finish_pair(r: dict, ds: Dataset, metric: Metric, alpha: float) -> dict:
    va, vb, pa, pb = r["value_a"], r["value_b"], r["p_a"], r["p_b"]
    winner, p = _decide(va, vb, pa, pb, metric.lower_is_better)
    return {"dataset": ds.name, "dataset_label": ds.label, "metric": metric.key, "method_a": r["method_a"],
            "method_b": r["method_b"], "value_a": va, "value_b": vb, "n_shared": r.get("n", None),
            "winner": winner, "p_value": p, "significant": bool(winner and p < alpha)}


def _decide(va: float, vb: float, pa: float, pb: float, lower_is_better: bool = False) -> tuple[str, float]:
    if not (math.isfinite(va) and math.isfinite(vb)) or va == vb:
        return "", math.nan
    a_better = (va < vb) if lower_is_better else (va > vb)
    return ("a", pa) if a_better else ("b", pb)


def _h2h_frame(df: pl.DataFrame, ds: Dataset, mdatas: list[MethodData], ms: list[Metric],
               resolver: CutoffResolver, alpha: float, n_boot: int, analytic: bool = True,
               scope: str = "genome") -> list[dict]:
    y_all = df["y"].to_numpy() if ds.kind != "counts" else None
    g_all = df["group"].to_numpy() if "group" in df.columns else df["gene"].to_numpy()
    totals = (ds.meta.get("n_cases"), ds.meta.get("n_controls"))
    s_all = {md.name: arrays(df, md.name) for md in mdatas}
    wg = [m for m in ms if m.name == "enrichment_wg"]
    w_all = {md.name: arrays(df, md.name, "w") for md in mdatas} if wg else {}
    pairs = [(i, a, b) for i, (a, b) in enumerate((a, b) for k, a in enumerate(mdatas) for b in mdatas[k + 1:])]

    def task(item):
        idx, a, b = item
        ok_all = np.isfinite(s_all[a.name]) & np.isfinite(s_all[b.name])
        sa, sb = s_all[a.name][ok_all], s_all[b.name][ok_all]
        y = None if y_all is None else y_all[ok_all]
        out = []
        for metric in ms:
            if metric in wg:
                wa, wb = w_all[a.name], w_all[b.name]
                ok = ok_all & np.isfinite(wa) & np.isfinite(wb)
                r = _pair_wg(metric, y_all[ok], wa[ok], wb[ok])
                r.update(method_a=a.name, method_b=b.name, n=int(ok.sum()))
                out.append(_finish_pair(r, ds, metric, alpha))
                continue
            cuts = None
            if scope == "dataset" and metric.uses_cutoff:
                q = metric.param or 0.95
                cuts = (dataset_cutoff(sa, q), dataset_cutoff(sb, q))
            r = _pair_metric(metric, y, sa, sb, a.name, b.name, resolver, n_boot, seed=curves.BOOT_SEED + idx,
                             group=g_all[ok_all], totals=totals, analytic=analytic,
                             binary_labels=ds.kind == "binary", cuts=cuts)
            r.update(method_a=a.name, method_b=b.name, n=int(ok_all.sum()))
            out.append(_finish_pair(r, ds, metric, alpha))
        return out

    qs = sorted({m.param or 0.95 for m in ms if m.uses_cutoff and m not in wg}) if scope == "genome" else []
    if qs:
        resolver.prepare_pairs([(a.name, b.name) for _, a, b in pairs], qs)
    workers = resources.budget().workers_for(max(df.estimated_size() // 3, 50 << 20), cap=len(pairs))
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return [r for rs in ex.map(task, pairs) for r in rs]


def _pair_wg(metric: Metric, y, wa, wb) -> dict:
    """Within-gene enrichment of a pair: top ``q`` of each method's within-gene percentile, paired Fisher test."""
    yb = np.asarray(y, dtype=bool)
    if yb.sum() == 0 or (~yb).sum() == 0:
        return {"value_a": math.nan, "value_b": math.nan, "p_a": math.nan, "p_b": math.nan}
    q = metric.param or 0.95
    conta = binary.contingency(yb, in_top_percentile(wa, q))
    contb = binary.contingency(yb, in_top_percentile(wb, q))
    pa, pb = binary.h2h_fisher(conta, contb)
    return {"value_a": binary.enrichment_value(conta), "value_b": binary.enrichment_value(contb), "p_a": pa, "p_b": pb}


def _pair_metric(metric: Metric, y, sa, sb, a: str, b: str, resolver: CutoffResolver, n_boot: int,
                 seed: int, group=None, totals=None, analytic: bool = True, binary_labels: bool = False,
                 cuts: tuple[float, float] | None = None) -> dict:
    """``cuts``: the pair's cutoffs when not the resolver's genome-wide ones (``cutoff_scope: dataset``)."""
    nan = {"value_a": math.nan, "value_b": math.nan, "p_a": math.nan, "p_b": math.nan}
    if metric.is_custom:
        f = metric.func
        if metric.needs_cutoffs:
            ca, cb = cuts or resolver.pair(a, b, metric.param or 0.95)
            stat_a = lambda yy, ss, w: f(ss if w is None else np.repeat(ss, w.astype(int)),  # noqa: E731
                                         yy if w is None else np.repeat(yy, w.astype(int)), ca)
            stat_b = lambda yy, ss, w: f(ss if w is None else np.repeat(ss, w.astype(int)),  # noqa: E731
                                         yy if w is None else np.repeat(yy, w.astype(int)), cb)
            va, vb = stat_a(y, sa, None), stat_b(y, sb, None)
            return {"value_a": va, "value_b": vb, "p_a": math.nan, "p_b": math.nan}
        stat = lambda yy, ss, w: f(ss if w is None else np.repeat(ss, w.astype(int)),  # noqa: E731
                                   yy if w is None else np.repeat(yy, w.astype(int)))
        va, vb, pa, pb = curves.paired_boot_test(y, sa, sb, stat, n_boot=n_boot, seed=seed)
        if metric.lower_is_better:
            pa, pb = pb, pa
        return {"value_a": va, "value_b": vb, "p_a": pa, "p_b": pb}
    if metric.name == "spearman_macro":
        from geneticsgym.engine.evaluate import _spearman_macro

        va = _spearman_macro(np.asarray(y, float), sa, group)["value"]
        vb = _spearman_macro(np.asarray(y, float), sb, group)["value"]
        return {"value_a": va, "value_b": vb, "p_a": math.nan, "p_b": math.nan}
    if metric.kind == "binary" and metric.name != "spearman":
        yb = np.asarray(y, dtype=bool)
        if yb.sum() == 0 or (~yb).sum() == 0:
            return nan
        if metric.name in ("enrichment", "rate_ratio"):
            ca, cb = cuts or resolver.pair(a, b, metric.param)
            conta, contb = binary.contingency(yb, sa >= ca), binary.contingency(yb, sb >= cb)
            pa, pb = binary.h2h_fisher(conta, contb)
            if metric.name == "rate_ratio":
                n1, n0 = totals or (None, None)
                if not (n1 and n0):
                    return nan
                va, vb = binary.rate_ratio(conta, n1, n0)[0], binary.rate_ratio(contb, n1, n0)[0]
            else:
                va, vb = binary.enrichment_value(conta), binary.enrichment_value(contb)
            return {"value_a": va, "value_b": vb, "p_a": pa, "p_b": pb}
        if metric.name == "auroc":
            va, vb, pa, pb = curves.delong_paired(yb, sa, sb)
            return {"value_a": va, "value_b": vb, "p_a": pa, "p_b": pb}
        if metric.name in ("auprc", "pauc"):
            va, vb, pa, pb = curves.paired_curve_test(yb, sa, sb, metric.name, metric.param or 0.05,
                                                      n_boot=n_boot, seed=seed, analytic=analytic)
            return {"value_a": va, "value_b": vb, "p_a": pa, "p_b": pb}
    if metric.name == "spearman" and binary_labels:
        yb = np.asarray(y, dtype=bool)
        if yb.sum() == 0 or (~yb).sum() == 0:
            return nan
        va, vb, pa, pb = curves.paired_curve_test(yb, sa, sb, "spearman", n_boot=n_boot, seed=seed)
        return {"value_a": va, "value_b": vb, "p_a": pa, "p_b": pb}
    if metric.name == "spearman" or metric.kind == "continuous":
        from scipy.stats import spearmanr

        def stat(yy, ss, w):
            if w is not None:
                idx = np.repeat(np.arange(ss.size), w.astype(int))
                yy, ss = yy[idx], ss[idx]
            return float(spearmanr(yy, ss).statistic)

        va, vb, pa, pb = curves.paired_boot_test(np.asarray(y, float), sa, sb, stat, n_boot=n_boot, seed=seed)
        return {"value_a": va, "value_b": vb, "p_a": pa, "p_b": pb}
    return nan


def copeland(pairs: pl.DataFrame, methods: list[str], alpha: float) -> pl.DataFrame:
    """Rank per (dataset, metric) by significant wins, ties broken by the mean winning p-value."""
    out = []
    for (ds, metric), sub in pairs.group_by(["dataset", "metric"], maintain_order=True):
        wins = {m: 0 for m in methods}
        losses = {m: 0 for m in methods}
        ties = {m: 0 for m in methods}
        ps: dict[str, list[float]] = {m: [] for m in methods}
        for r in sub.iter_rows(named=True):
            a, b = r["method_a"], r["method_b"]
            if r["significant"]:
                w, lo = (a, b) if r["winner"] == "a" else (b, a)
                wins[w] += 1
                losses[lo] += 1
                ps[w].append(r["p_value"])
            else:
                ties[a] += 1
                ties[b] += 1
        mean_p = {m: (sum(v) / len(v) if v else math.inf) for m, v in ps.items()}
        order = sorted(methods, key=lambda m: (-wins[m], mean_p[m], m))
        rank, prev = 0, None
        for i, m in enumerate(order):
            key = (wins[m], round(mean_p[m], 12) if math.isfinite(mean_p[m]) else math.inf)
            if key != prev:
                rank, prev = i + 1, key
            out.append({"dataset": ds, "metric": metric, "method": m, "rank": rank, "wins": wins[m],
                        "losses": losses[m], "ties": ties[m],
                        "mean_p_win": mean_p[m] if math.isfinite(mean_p[m]) else math.nan})
    return pl.DataFrame(out)


def _rank_by_value(results: pl.DataFrame, lower: set[str] | None = None) -> pl.DataFrame:
    if results.height == 0:
        return results
    key = pl.when(pl.col("metric").is_in(list(lower or []))).then(-pl.col("value")).otherwise(pl.col("value"))
    return (results.with_columns(key.fill_nan(None).rank("min", descending=True)
                                 .over(["dataset", "metric"]).cast(pl.Int32).alias("rank"))
            .select("dataset", "metric", "method", "label", "rank", "value", "ci_low", "ci_high")
            .sort(["dataset", "metric", "rank"]))


def _summary_ranking(ranking: pl.DataFrame, merge: str) -> str:
    if ranking.height == 0:
        return "No comparisons."
    lines = []
    for (ds, metric), sub in ranking.group_by(["dataset", "metric"], maintain_order=True):
        lines.append(f"\n== {ds} — {metric} ({'head-to-head, Copeland' if merge == 'h2h' else merge + ' merge'})")
        cols = ["rank", "label", "wins", "losses", "ties"] if merge == "h2h" else ["rank", "label", "value",
                                                                                 "ci_low", "ci_high"]
        lines.append(text_table(sub.sort("rank").select([c for c in cols if c in sub.columns])))
    return "\n".join(lines)
