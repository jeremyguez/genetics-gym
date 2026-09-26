"""``bench``: score methods on benchmarks, each on the variants it scores (outer by default)."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import polars as pl

from geneticsgym import resources
from geneticsgym.analyses import population
from geneticsgym.analyses.common import Result, leakage_note, leakage_table, text_table
from geneticsgym.data.bundle import Bundle
from geneticsgym.datasets.registry import Dataset
from geneticsgym.engine.cutoffs import CutoffResolver
from geneticsgym.engine.evaluate import evaluate
from geneticsgym.engine.frame import arrays, build_frame, restrict_inner
from geneticsgym.log import info
from geneticsgym.methods.aligned import MethodData
from geneticsgym.metrics.spec import Metric

DEFAULT_METRICS = {"binary": ["enrichment@0.95", "auroc", "auprc"], "continuous": ["spearman"],
                   "counts": ["depletion@0.95", "depletion_wg@0.95"]}


def metrics_for(ds: Dataset, metrics: list[Metric]) -> list[Metric]:
    return [m for m in metrics if m.kind == ds.kind]


def run(mdatas: list[MethodData], datasets: list[Dataset], metrics: list[Metric], bundle: Bundle,
        merge: str = "outer", n_boot: int = 200, focus: list[str] | None = None) -> Result:
    if merge not in ("outer", "inner"):
        raise ValueError("bench supports --merge outer or inner (use `ggym compare` for head-to-head).")
    res = Result(kind="bench", params={"methods": [m.name for m in mdatas], "datasets": [d.name for d in datasets],
                                       "metrics": [m.key for m in metrics], "merge": merge, "n_boot": n_boot})
    resolver = CutoffResolver(mdatas, bundle)
    names = [md.name for md in mdatas]
    rows: list[dict] = []
    for ds in datasets:
        ms = metrics_for(ds, metrics)
        if not ms:
            res.notes.append(f"{ds.label}: no metric of kind '{ds.kind}' requested; skipped.")
            continue
        info(f"bench: {ds.label} ({ds.kind}, merge={merge})")
        if ds.is_builtin and ds.bundle == "full":
            rows += population.bench_rows(ds, mdatas, ms, bundle, merge)
            continue
        df = build_frame(ds, mdatas, bundle, need_gene=any(m.name == "depletion_wg" for m in ms))
        if merge == "inner":
            df = restrict_inner(df, names)
        rows += _evaluate_frame(df, ds, mdatas, ms, resolver, merge, names, n_boot)
    resolver.release()
    table = pl.DataFrame(rows, infer_schema_length=None)
    if table.height:
        table = _add_leakage(table, mdatas, datasets)
    res.tables["results"] = table
    res.tables["leakage"] = leakage_table([md.method for md in mdatas], datasets)
    res.summary = summarize(table, focus)
    return res


def _evaluate_frame(df: pl.DataFrame, ds: Dataset, mdatas: list[MethodData], ms: list[Metric],
                    resolver: CutoffResolver, merge: str, names: list[str], n_boot: int) -> list[dict]:
    y_all = df["y"].to_numpy() if ds.kind != "counts" else None
    obs_all = df["obs"].to_numpy() if ds.kind == "counts" else None
    exp_all = df["exp"].to_numpy() if ds.kind == "counts" else None
    gene_all = df["gene"].to_numpy()

    def task(args):
        md, metric = args
        s = arrays(df, md.name)
        ok = np.isfinite(s)
        cutoff = None
        if metric.name == "enrichment" or metric.needs_cutoffs:
            q = metric.param or 0.95
            cutoff = resolver.inner(md.name, q, names) if merge == "inner" else resolver.outer(md.name, q)
        r = evaluate(metric, None if y_all is None else y_all[ok], s[ok], cutoff=cutoff, gene=gene_all[ok],
                     obs=None if obs_all is None else obs_all[ok], exp=None if exp_all is None else exp_all[ok],
                     n_boot=n_boot)
        r.update(dataset=ds.name, dataset_label=ds.label, method=md.name, label=md.method.label,
                 metric=metric.key, merge=merge, coverage=float(ok.mean()) if ok.size else float("nan"))
        return r

    qs = sorted({m.param or 0.95 for m in ms if m.name == "enrichment" or m.needs_cutoffs})
    if merge == "inner" and qs:
        resolver.prepare_inner(names, qs)
    tasks = [(md, m) for md in mdatas for m in ms]
    workers = resources.budget().workers_for(bytes_per_worker=max(df.estimated_size() // 4, 50 << 20),
                                             cap=len(tasks))
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(task, tasks))


def _add_leakage(table: pl.DataFrame, mdatas: list[MethodData], datasets: list[Dataset]) -> pl.DataFrame:
    notes = {(ds.name, md.name): leakage_note(md.method, ds) for ds in datasets for md in mdatas}
    return table.with_columns(
        pl.struct(["dataset", "method"]).map_elements(lambda r: notes.get((r["dataset"], r["method"]), ""),
                                                      return_dtype=pl.Utf8).alias("leakage"))


def ordered_columns(table: pl.DataFrame) -> list[str]:
    first = ["dataset", "method", "metric", "value", "ci_low", "ci_high", "p_value", "n", "n_pos", "n_neg",
             "coverage", "tp", "fp", "tpr", "fpr", "cutoff", "leakage"]
    return [c for c in first if c in table.columns] + [c for c in table.columns if c not in first]


def summarize(table: pl.DataFrame, focus: list[str] | None = None) -> str:
    if table.height == 0:
        return "No results."
    lines = []
    for (ds, metric), sub in table.group_by(["dataset_label", "metric"], maintain_order=True):
        sub = (sub.with_columns(pl.col("value").fill_nan(None))
               .sort("value", descending=True, nulls_last=True).with_row_index("rank", offset=1))
        show = sub.select(
            "rank", pl.col("label").alias("method"),
            pl.col("value"), pl.col("ci_low"), pl.col("ci_high"),
            (pl.col("coverage") * 100).round(1).alias("coverage_%"),
            pl.when(pl.col("leakage") != "").then(pl.lit("!")).otherwise(pl.lit("")).alias("leak"),
        )
        lines.append(f"\n== {ds} — {metric} (higher is better)")
        lines.append(text_table(show))
    if (table["leakage"] != "").any():
        lines.append("\n'!' = possible label leakage (see leakage.tsv).")
    if "fp" in table.columns and table.filter(pl.col("value").is_nan() & (pl.col("fp") == 0)).height:
        lines.append("NA enrichment = no negative in the selected set (unbounded ratio); see the CI.")
    return "\n".join(lines)
