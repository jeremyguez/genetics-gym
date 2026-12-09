"""``bench``: score methods on benchmarks, each on the variants it scores (outer by default)."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import polars as pl

from geneticsgym import resources
from geneticsgym.analyses import population
from geneticsgym.analyses.common import Result, leakage_note, leakage_table, text_table
from geneticsgym.data.bundle import Bundle
from geneticsgym.data.split import EXPECTED_NOTE, counts_held
from geneticsgym.datasets.registry import Dataset
from geneticsgym.engine import pervariant
from geneticsgym.engine.cutoffs import CutoffResolver, dataset_cutoff
from geneticsgym.engine.cutoffs import cutoff_scope as scope_of
from geneticsgym.engine.evaluate import evaluate
from geneticsgym.engine.frame import arrays, build_frame, inner_frame
from geneticsgym.log import info, warn
from geneticsgym.methods.aligned import MethodData
from geneticsgym.metrics.spec import Metric

DEFAULT_METRICS = {"binary": ["enrichment@0.95", "auroc", "auprc"], "continuous": ["spearman"],
                   "counts": ["depletion@0.95", "depletion_wg@0.95"]}


def default_metrics(ds: Dataset) -> list[str]:
    return list(ds.meta.get("metrics") or DEFAULT_METRICS[ds.kind])


def metrics_for(ds: Dataset, metrics: list[Metric] | None) -> list[Metric]:
    """The requested metrics that apply to ``ds``; ``None`` means the dataset's own defaults."""
    if metrics is None:
        from geneticsgym.metrics.spec import parse_metrics

        return parse_metrics(default_metrics(ds))
    return [m for m in metrics if m.applies_to(ds.kind)]


def run(mdatas: list[MethodData], datasets: list[Dataset], metrics: list[Metric] | None, bundle: Bundle,
        merge: str = "outer", n_boot: int = 200, focus: list[str] | None = None, rank_boot: int = 0,
        seed: int = 0, analytic: bool = True, per_variant: str = "none",
        cutoff_scope: str | None = None, rank_boot_within: list[str] | None = None) -> Result:
    """``cutoff_scope`` (genome | dataset) replaces every dataset's own scope; None keeps them.
    ``rank_boot_within``: datasets ranked by their within-gene enrichment in the rank bootstrap."""
    if merge not in ("outer", "inner"):
        raise ValueError("bench supports --merge outer or inner (use `ggym compare` for head-to-head).")
    pv = pervariant.check(per_variant)
    res = Result(kind="bench", params={"methods": [m.name for m in mdatas], "datasets": [d.name for d in datasets],
                                       "metrics": [m.key for m in metrics] if metrics is not None else "default",
                                       "merge": merge, "n_boot": n_boot,
                                       "rank_boot": rank_boot, "rank_boot_within": rank_boot_within or [],
                                       "seed": seed,
                                       "analytic": analytic, "per_variant": pv,
                                       "cutoff_scope": {d.name: scope_of(d, cutoff_scope) for d in datasets}})
    resolver = CutoffResolver(mdatas, bundle, pv)
    names = [md.name for md in mdatas]
    rows: list[dict] = []
    for ds in datasets:
        ms = metrics_for(ds, metrics)
        if not ms:
            res.notes.append(f"{ds.label}: no metric of kind '{ds.kind}' requested; skipped.")
            continue
        if ds.is_builtin and ds.bundle == "full" and len(datasets) > 1 and counts_held(bundle, ds.name):
            res.notes.append(f"{ds.label}: skipped. {EXPECTED_NOTE}")
            warn(res.notes[-1])
            continue
        info(f"bench: {ds.label} ({ds.kind}, merge={merge})")
        if ds.is_builtin and ds.bundle == "full":
            rows += population.bench_rows(ds, mdatas, ms, bundle, merge, pv)
            continue
        if any(m.name == "rate_ratio" for m in ms) and not (ds.meta.get("n_cases") and ds.meta.get("n_controls")):
            res.notes.append(f"{ds.label}: rate_ratio needs the numbers of case and control individuals "
                             "(n_cases / n_controls in the dataset metadata); reported as NA.")
        scope = scope_of(ds, cutoff_scope)
        for df, sub, tag in frames(ds, mdatas, ms, bundle, merge, names, pv):
            out = _evaluate_frame(df, ds, mdatas, sub, resolver, merge, names, n_boot, analytic, scope)
            rows += [dict(r, per_variant=tag) for r in out] if tag else out
    table = pl.DataFrame(rows, infer_schema_length=None)
    if table.height:
        table = _add_leakage(table, mdatas, datasets)
    res.tables["results"] = table
    if rank_boot:
        rb = rank_bootstrap(mdatas, datasets, metrics, bundle, resolver, merge, rank_boot, seed, pv, cutoff_scope,
                            rank_boot_within)
        if rb is not None:
            res.tables["rank_bootstrap"] = rb
    resolver.release()
    res.tables["leakage"] = leakage_table([md.method for md in mdatas], datasets)
    res.summary = summarize(table, focus)
    if pv == "max":
        res.notes.append(pervariant.NOTE)
        res.summary = "Each variant counted once (per_variant=max).\n" + res.summary
    return res


def frames(ds: Dataset, mdatas: list[MethodData], ms: list[Metric], bundle: Bundle, merge: str, names: list[str],
           per_variant: str = "none", gene_cols: bool = True) -> list[tuple[pl.DataFrame, list[Metric], str | None]]:
    """``(frame, metrics, per_variant tag)`` to evaluate. With ``per_variant="max"``, the variant-level metrics
    on one row per variant and the gene-level ones on the (variant, gene) rows; tag None with ``none``."""

    def row_frame(sub: list[Metric]) -> pl.DataFrame:
        need_gene = gene_cols and any(m.name in ("depletion_wg", "oe_wg", "enrichment_wg") for m in sub)
        return inner_frame(ds, mdatas, bundle, names, need_gene) if merge == "inner" else \
            build_frame(ds, mdatas, bundle, need_gene=need_gene)

    if per_variant == "none":
        return [(row_frame(ms), ms, None)]
    vdf = pervariant.variant_frame(ds, mdatas, bundle, names, merge)
    gene = [m for m in ms if pervariant.row_level(m, "group" in vdf.columns)]
    var = [m for m in ms if m not in gene]
    return ([(vdf, var, "max")] if var else []) + ([(row_frame(gene), gene, "none")] if gene else [])


def _evaluate_frame(df: pl.DataFrame, ds: Dataset, mdatas: list[MethodData], ms: list[Metric],
                    resolver: CutoffResolver, merge: str, names: list[str], n_boot: int,
                    analytic: bool = True, scope: str = "genome") -> list[dict]:
    y_all = df["y"].to_numpy() if ds.kind != "counts" else None
    obs_all = df["obs"].to_numpy() if ds.kind == "counts" else None
    exp_all = df["exp"].to_numpy() if ds.kind == "counts" else None
    gene_all = df["gene"].to_numpy()
    group_all = df["group"].to_numpy() if "group" in df.columns else gene_all
    totals = (ds.meta.get("n_cases"), ds.meta.get("n_controls"))

    def task(args):
        md, metric = args
        s = arrays(df, md.name)
        ok = np.isfinite(s)
        wp = None
        if metric.name == "enrichment_wg":
            wp = arrays(df, md.name, "w")
            ok &= np.isfinite(wp)
            wp = wp[ok]
        cutoff = None
        if metric.uses_cutoff:
            q = metric.param or 0.95
            if scope == "dataset":
                cutoff = dataset_cutoff(s[ok], q)
            else:
                cutoff = resolver.inner(md.name, q, names) if merge == "inner" else resolver.outer(md.name, q)
        obs, exp, gene = obs_all, exp_all, gene_all
        if f"obs:{md.name}" in df.columns:  # counts of each method's max-score row (per_variant=max)
            obs, exp, gene = (df[f"{c}:{md.name}"].to_numpy() for c in ("obs", "exp", "gene"))
        r = evaluate(metric, None if y_all is None else y_all[ok], s[ok], cutoff=cutoff, gene=gene[ok],
                     obs=None if obs is None else obs[ok], exp=None if exp is None else exp[ok],
                     n_boot=n_boot, group=group_all[ok], totals=totals, wpct=wp, analytic=analytic)
        r.update(dataset=ds.name, dataset_label=ds.label, method=md.name, label=md.method.label,
                 metric=metric.key, merge=merge, coverage=float(ok.mean()) if ok.size else float("nan"))
        if metric.uses_cutoff:
            r["cutoff_scope"] = scope
        return r

    qs = sorted({m.param or 0.95 for m in ms if m.uses_cutoff}) if scope == "genome" else []
    if merge == "inner" and qs:
        resolver.prepare_inner(names, qs)
    elif qs and resolver.collapse:
        resolver.prepare_outer(names, qs)
    tasks = [(md, m) for md in mdatas for m in ms]
    workers = resources.budget().workers_for(bytes_per_worker=max(df.estimated_size() // 4, 50 << 20),
                                             cap=len(tasks))
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(task, tasks))


def rank_bootstrap(mdatas: list[MethodData], datasets: list[Dataset], metrics: list[Metric] | None, bundle: Bundle,
                   resolver: CutoffResolver, merge: str, n_rep: int, seed: int = 0,
                   per_variant: str = "none", cutoff_scope: str | None = None,
                   within: list[str] | None = None) -> pl.DataFrame | None:
    """Median and mean rank over the binary datasets, with 95% intervals from paired variant-level bootstraps.

    Each replicate gives every variant of a dataset a Poisson(1) weight shared by all methods and re-ranks
    the methods by enrichment at their fixed cutoff (genome-wide, or within the dataset for benchmarks with
    ``cutoff_scope: dataset``; not re-estimated in the replicates) (ties at their average rank, infinite
    enrichment first, undefined last). The datasets of ``within`` select instead the top of each method's
    within-gene percentile (the ``enrichment_wg`` selection). Variants with the same label, selected and
    scored by the same methods, are merged: a group of c variants draws one Poisson(c) weight, the
    distribution of the sum of their c weights. ``rank`` is the observed statistic, ``boot_median`` /
    ``boot_mean`` and ``rank_lo`` / ``rank_hi`` summarise its replicates (Extended Data Fig. 4c plots
    ``boot_median``).
    """
    from geneticsgym.metrics.depletion import in_top_percentile

    if metrics is None:
        from geneticsgym.metrics.spec import parse_metrics

        metrics = parse_metrics(DEFAULT_METRICS["binary"])
    metric = next((m for m in metrics if m.name == "enrichment"), None)
    binary = [d for d in datasets if d.kind == "binary" and not (d.is_builtin and d.bundle == "full")]
    if metric is None or len(binary) < 1:
        return None
    within = set(within or [])
    unknown = within - {d.name for d in binary}
    if unknown:
        raise ValueError(f"rank_boot_within: {', '.join(sorted(unknown))} not among the binary datasets")
    q = metric.param or 0.95
    names = [md.name for md in mdatas]
    k = len(names)
    info(f"bench: rank bootstrap, {n_rep} paired replicates over {len(binary)} dataset(s)")

    def one(ds: Dataset, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
        wg = ds.name in within
        # within-gene selections stay on the (variant, gene) rows with per_variant=max, as in ``frames``
        if per_variant == "max" and not wg:
            df = pervariant.variant_frame(ds, mdatas, bundle, names, merge)
        elif merge == "inner":
            df = inner_frame(ds, mdatas, bundle, names, need_gene=wg)
        else:
            df = build_frame(ds, mdatas, bundle, need_gene=wg)
        y = df["y"].to_numpy().astype(bool)
        sel = np.zeros((df.height, k), dtype=bool)
        cov = np.zeros_like(sel)
        in_dataset = scope_of(ds, cutoff_scope) == "dataset"
        for j, md in enumerate(mdatas):
            s = arrays(df, md.name)
            ok = np.isfinite(s)
            if wg:
                w = arrays(df, md.name, "w")
                ok &= np.isfinite(w)
                cov[:, j] = ok
                sel[:, j] = ok & in_top_percentile(w, q)
                continue
            if in_dataset:
                cut = dataset_cutoff(s[ok], q)
            else:
                cut = resolver.inner(md.name, q, names) if merge == "inner" else resolver.outer(md.name, q)
            cov[:, j] = ok
            sel[:, j] = ok & (s >= cut)
        first, size = row_groups(np.concatenate([y[:, None], sel, cov], axis=1))
        y, sel, cov = y[first, None], sel[first], cov[first]
        # integer weights and 0/1 indicators: every sum is an integer, exact in float32 below 2^24
        dtype = np.float32 if 2 * df.height < 1 << 24 else np.float64
        M = np.concatenate([sel & y, sel & ~y, cov & y, cov & ~y], axis=1).astype(dtype)
        obs = _ranks(_enrichment_rows(size[None, :].astype(dtype) @ M, k))[0]
        reps = np.empty((n_rep, k))
        batch = max(1, min(n_rep, (256 << 20) // (4 * max(1, size.size))))
        for b0 in range(0, n_rep, batch):
            W = rng.poisson(size, size=(min(batch, n_rep - b0), size.size)).astype(dtype)
            reps[b0:b0 + W.shape[0]] = _ranks(_enrichment_rows(W @ M, k))
        return obs, reps

    rngs = [np.random.default_rng(c) for c in np.random.SeedSequence(seed).spawn(len(binary))]
    workers = resources.budget().workers_for(512 << 20, cap=len(binary))
    with ThreadPoolExecutor(max_workers=workers) as ex:
        per_ds = list(ex.map(one, binary, rngs))
    obs_ranks = np.vstack([o for o, _ in per_ds])
    boot_ranks = np.stack([r for _, r in per_ds])
    out = []
    for stat, f in (("median", np.median), ("mean", np.mean)):
        agg = f(boot_ranks, axis=0)
        out.append(pl.DataFrame({
            "dataset": stat, "metric": metric.key, "method": names, "label": [md.method.label for md in mdatas],
            "rank": f(obs_ranks, axis=0), "boot_median": np.median(agg, axis=0), "boot_mean": agg.mean(axis=0),
            "rank_lo": np.percentile(agg, 2.5, axis=0), "rank_hi": np.percentile(agg, 97.5, axis=0),
            "n_datasets": len(binary), "n_rep": n_rep, "within_gene": ",".join(sorted(within))}).sort("rank"))
    return pl.concat(out)


def row_groups(bits: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """First row and number of rows of each group of identical rows of a boolean matrix."""
    packed = np.ascontiguousarray(np.packbits(bits, axis=1))
    keys = packed.view(np.dtype((np.void, packed.shape[1]))).ravel()
    _, first, size = np.unique(keys, return_index=True, return_counts=True)
    return first, size


def _enrichment_rows(T: np.ndarray, k: int) -> np.ndarray:
    """Enrichment per replicate (row) and method from the stacked sums [tp | fp | n_pos | n_neg]."""
    tp, fp, n_p, n_n = T[:, :k], T[:, k:2 * k], T[:, 2 * k:3 * k], T[:, 3 * k:]
    with np.errstate(divide="ignore", invalid="ignore"):
        return (tp / n_p) / (fp / n_n)


def _ranks(v: np.ndarray) -> np.ndarray:
    """Ranks along the last axis: 1 = highest, ties at their average rank, +inf first, NaN last."""
    from scipy.stats import rankdata

    key = np.where(np.isnan(v), np.inf, -np.asarray(v, dtype=np.float64))
    return rankdata(key, method="average", axis=-1)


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
