"""Python API. Every function mirrors a ``ggym`` command and returns a ``Result``.

    import geneticsgym as gg
    res = gg.bench("my_scores.parquet", datasets=["dd", "clinvar_balanced"])
    res["results"]            # polars DataFrame
    res.outdir                # folder with TSV tables, figures, spec.yaml, run.json

Every run folder can be re-drawn (``render_figures``) or re-run (``rerun``).
"""

from __future__ import annotations

import functools
import inspect
from pathlib import Path

import polars as pl
import yaml

from geneticsgym import __version__, config, resources
from geneticsgym.analyses.common import Result, default_outdir
from geneticsgym.data.bundle import get_bundle
from geneticsgym.datasets import registry as dreg
from geneticsgym.engine import pervariant
from geneticsgym.figures.render import fig, render, write_run_figures
from geneticsgym.log import info
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import method_data
from geneticsgym.metrics.spec import parse_metrics

SPEC_FILE = "spec.yaml"
_COMMANDS: dict[str, callable] = {}


def configure(threads: int | None = None, max_memory: str | int | None = None):
    return resources.configure(threads, max_memory, config.user_config())


def _recorded(command: str):
    """Write the call's arguments to ``<outdir>/spec.yaml`` so the run can be repeated with ``rerun``."""

    def deco(fn):
        sig = inspect.signature(fn)

        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            bound = sig.bind(*args, **kwargs)
            bound.apply_defaults()
            res = fn(*args, **kwargs)
            if res.outdir is not None:
                write_spec(res.outdir, command, dict(bound.arguments))
            return res

        _COMMANDS[command] = wrapper
        return wrapper

    return deco


def _plain(v):
    if isinstance(v, Path):
        return str(v)
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    if isinstance(v, dict):
        return {k: _plain(x) for k, x in v.items()}
    return v


def write_spec(outdir: Path, command: str, args: dict) -> Path:
    args = {k: _plain(v) for k, v in args.items() if k != "out"}
    spec = {"command": command, "genetics_gym": __version__, "data_version": config.DATA_VERSION, "args": args}
    path = Path(outdir) / SPEC_FILE
    path.write_text(yaml.safe_dump(spec, sort_keys=False))
    return path


def load_spec(path: str | Path) -> dict:
    p = Path(path)
    if p.is_dir():
        p = p / SPEC_FILE
    if not p.exists():
        raise FileNotFoundError(f"{p} not found")
    spec = yaml.safe_load(p.read_text()) or {}
    if "command" not in spec:
        raise ValueError(f"{p}: not a ggym spec (no 'command' key)")
    return spec


def rerun(path: str | Path, out=None, **overrides) -> Result:
    """Repeat the run described by a spec file (or a run folder holding ``spec.yaml``)."""
    spec = load_spec(path)
    cmd = spec["command"]
    if cmd not in _COMMANDS:
        raise ValueError(f"unknown command in spec: {cmd}")
    if spec.get("data_version") and spec["data_version"] != config.DATA_VERSION:
        info(f"note: spec made with data {spec['data_version']}, running with {config.DATA_VERSION}")
    args = dict(spec.get("args") or {})
    args.update(overrides)
    return _COMMANDS[cmd](**args, out=out)


def _methods(methods, vs, bundle, direction="higher", training=None):
    main = mreg.resolve(methods, bundle, direction=direction, training=training) if methods else []
    comp = []
    if vs not in (None, "none", "", []):
        comp = mreg.resolve(vs, bundle)
    out = list(main)
    for m in comp:
        if all(m.name != x.name for x in out):
            out.append(m)
    if not out:
        raise ValueError("No method selected.")
    return out, [m.name for m in main]


def _backend(figures) -> str | None:
    if figures in (False, None, "none", "no", ""):
        return None
    if figures is True:
        return config.figure_backend()
    return str(figures)


def _finish(res: Result, out, tag: str, bundle, figures, methods, specs: list[dict], formats,
            features_meta: dict | None = None) -> Result:
    outdir = Path(out) if out else default_outdir(res.kind, tag)
    res.save_tables(outdir)
    fmts = formats or config.figure_formats()
    write_run_figures(outdir, methods, specs, fmts, features_meta)
    backend = _backend(figures)
    if backend:
        try:
            res.figures = render(outdir, backend, fmts)
        except Exception as exc:  # figures must never lose the tables
            res.notes.append(f"Figure generation failed: {exc!r}")
    res.write_run_info(outdir, bundle)
    res.outdir = outdir
    return res


def _safe(s: str) -> str:
    return s.replace("@", "_").replace(".", "p").replace("/", "_")


def _bench_specs(t: pl.DataFrame, datasets, extra: dict) -> list[dict]:
    specs = [fig("bench_panels", "bench", {"results": "results"})]
    if t.height and t.select("dataset").n_unique() >= 2:
        for metric in t["metric"].unique(maintain_order=True).to_list():
            specs.append(fig("pct_of_best", f"pct_of_best_{_safe(metric)}", {"results": "results"}, metric=metric))
    for d in datasets:
        if d.kind == "binary" and not (d.is_builtin and d.bundle == "full"):
            specs.append(fig("coverage", f"coverage_{d.name}", {"results": "results"}, dataset=d.name))
    if t.height and "gnomad" in t["dataset"].to_list():
        specs.append(fig("wg_vs_gw", "depletion_wg_vs_gw", {"results": "results"}))
    if "rank_bootstrap" in extra:
        specs.append(fig("rank_bootstrap", "rank_bootstrap", {"rank_bootstrap": "rank_bootstrap"}))
    return specs


@_recorded("bench")
def bench(methods=None, datasets="core", metrics=None, vs="default", merge="outer", out=None, figures=True,
          n_boot=200, direction="higher", training=None, formats=None, data=None, rank_boot=0, seed=0,
          stat_lower_is_better=False, stat_needs_cutoffs=False, analytic=True, per_variant="none",
          cutoff_scope=None, rank_boot_within=None) -> Result:
    from geneticsgym.analyses import bench as B

    bundle = get_bundle(data)
    bundle.require_core()
    ms, focus = _methods(methods, vs, bundle, direction, training)
    dss = dreg.resolve(datasets, bundle)
    kw = {"lower_is_better": stat_lower_is_better, "needs_cutoffs": stat_needs_cutoffs}
    mets = parse_metrics(metrics, **kw) if metrics else None
    mdatas = [method_data(m, bundle) for m in ms]
    within = rank_boot_within.split(",") if isinstance(rank_boot_within, str) else rank_boot_within
    res = B.run(mdatas, dss, mets, bundle, merge=merge, n_boot=n_boot, focus=focus, rank_boot=rank_boot, seed=seed,
                analytic=analytic, per_variant=per_variant, cutoff_scope=cutoff_scope, rank_boot_within=within)
    specs = _bench_specs(res.tables["results"], dss, res.tables)
    return _finish(res, out, "_".join(focus)[:40], bundle, figures, ms, specs, formats)


@_recorded("compare")
def compare(methods="all", datasets="dd", metrics="enrichment@0.95", merge="h2h", alpha=0.05, out=None,
            figures=True, n_boot=200, vs=None, direction="higher", training=None, formats=None, data=None,
            stat_lower_is_better=False, stat_needs_cutoffs=False, analytic=True, per_variant="none",
            cutoff_scope=None) -> Result:
    from geneticsgym.analyses import compare as C

    bundle = get_bundle(data)
    bundle.require_core()
    ms, focus = _methods(methods, vs, bundle, direction, training)
    if len(ms) < 2:
        raise ValueError("compare needs at least two methods.")
    dss = dreg.resolve(datasets, bundle)
    mets = parse_metrics(metrics, lower_is_better=stat_lower_is_better, needs_cutoffs=stat_needs_cutoffs)
    mdatas = [method_data(m, bundle) for m in ms]
    res = C.run(mdatas, dss, mets, bundle, merge=merge, alpha=alpha, n_boot=n_boot, analytic=analytic,
                per_variant=per_variant, cutoff_scope=cutoff_scope)
    specs = []
    if merge == "h2h" and res.tables["ranking"].height:
        for (ds, metric), _ in res.tables["ranking"].group_by(["dataset", "metric"], maintain_order=True):
            specs.append(fig("win_matrix", f"winmatrix_{ds}_{_safe(metric)}",
                             {"pairs": "pairs", "ranking": "ranking"}, dataset=ds, metric=metric))
    elif "results" in res.tables:
        specs = _bench_specs(res.tables["results"], dss, res.tables)
        t = res.tables["results"]
        for (ds, metric), _ in t.group_by(["dataset", "metric"], maintain_order=True):
            specs.append(fig("coverage_scatter", f"coverage_{ds}_{_safe(metric)}", {"results": "results"},
                             dataset=ds, metric=metric))
    return _finish(res, out, "", bundle, figures, ms, specs, formats)


@_recorded("multiverse")
def multiverse(methods="all", datasets="core", metrics=None, merges=None, vs=None, alpha=0.05, n_boot=200,
               require_sig=True, out=None, figures=True, direction="higher", training=None, formats=None,
               data=None, analytic=True, per_variant="none", cutoff_scope=None) -> Result:
    from geneticsgym.analyses import multiverse as MV

    bundle = get_bundle(data)
    bundle.require_core()
    ms, focus = _methods(methods, vs, bundle, direction, training)
    dss = dreg.resolve(datasets, bundle)
    mets = parse_metrics(metrics) if metrics else None
    mdatas = [method_data(m, bundle) for m in ms]
    res = MV.run(mdatas, dss, mets, bundle, merges=merges, alpha=alpha, n_boot=n_boot, require_sig=require_sig,
                 analytic=analytic, per_variant=per_variant, cutoff_scope=cutoff_scope)
    specs = []
    if "rank_summary" in res.tables:
        specs = [fig("rank_range", "rank_range", {"rank_summary": "rank_summary"}),
                 fig("axis_sensitivity", "axis_sensitivity", {"axis_sensitivity": "axis_sensitivity"}),
                 fig("pcoa", "pcoa", {"pcoa_combos": "pcoa_combos", "pcoa_methods": "pcoa_methods",
                                      "pcoa_axes": "pcoa_axes"})]
    return _finish(res, out, "", bundle, figures, ms, specs, formats)


@_recorded("multiverse_combine")
def multiverse_combine(runs, out=None, figures=True, formats=None, data=None, require_sig=True) -> Result:
    """One multiverse over the combos of finished ``multiverse`` runs (their folders), without re-evaluating."""
    from geneticsgym.analyses import multiverse as MV

    bundle = get_bundle(data)
    res = MV.combine([Path(r) for r in runs], require_sig=require_sig)
    ms = mreg.resolve(res.params["methods"], bundle)
    specs = []
    if "rank_summary" in res.tables:
        specs = [fig("rank_range", "rank_range", {"rank_summary": "rank_summary"}),
                 fig("axis_sensitivity", "axis_sensitivity", {"axis_sensitivity": "axis_sensitivity"}),
                 fig("pcoa", "pcoa", {"pcoa_combos": "pcoa_combos", "pcoa_methods": "pcoa_methods",
                                      "pcoa_axes": "pcoa_axes"})]
    return _finish(res, out, "combined", bundle, figures, ms, specs, formats)


@_recorded("ascertainment")
def ascertainment(methods="all", clinvar="clinvar", balanced="clinvar_balanced", q=0.95, out=None, figures=True,
                  formats=None, data=None) -> Result:
    """Gene-level ascertainment of ClinVar against the other datasets (manuscript Extended Data Fig. 3)."""
    from geneticsgym.analyses import ascertainment as A

    bundle = get_bundle(data)
    ms = mreg.resolve(methods, bundle)
    res = A.run([method_data(m, bundle) for m in ms], bundle, clinvar=clinvar, balanced=balanced, q=q)
    return _finish(res, out, "", bundle, figures, ms, [], formats)


@_recorded("decompose")
def decompose(methods=None, datasets="dd", q=0.95, merge="outer", vs="all", out=None, figures=True,
              direction="higher", training=None, formats=None, data=None, per_variant="none") -> Result:
    from geneticsgym.analyses import decompose as D

    pervariant.require_none(per_variant, "decompose")
    bundle = get_bundle(data)
    bundle.require_core()
    ms, focus = _methods(methods, vs, bundle, direction, training)
    dss = dreg.resolve(datasets, bundle)
    mdatas = [method_data(m, bundle) for m in ms]
    res = D.run(mdatas, dss, bundle, q=q, merge=merge)
    specs = []
    if "levels" in res.tables:
        specs += [fig("decompose_scatters", "decompose_levels", {"levels": "levels"}),
                  fig("decompose_bars", "decompose_partition", {"partition": "partition"}),
                  fig("decompose_counts", "decompose_counts", {"partition": "partition"})]
    if "depletion_partition" in res.tables:
        specs.append(fig("depletion_partition", "depletion_partition",
                         {"depletion_partition": "depletion_partition"}))
    return _finish(res, out, "_".join(focus)[:40], bundle, figures, ms, specs, formats)


@_recorded("explain")
def explain(methods=None, features=None, vs="all", genes=2000, q=0.95, shapley=False, shapley_features=None,
            fit_cap=4_000_000, eval_cap=4_000_000, out=None, figures=True, direction="higher", training=None,
            formats=None, data=None, utility_datasets=None, seed=0, depletion_dataset="gnomad",
            merge="outer", shapley_only=False, per_variant="none") -> Result:
    from geneticsgym.analyses import explain as E

    pervariant.require_none(per_variant, "explain")
    bundle = get_bundle(data)
    bundle.require_full("`explain`")
    ms, focus = _methods(methods, vs, bundle, direction, training)
    mdatas = [method_data(m, bundle) for m in ms]
    res = E.run(mdatas, bundle, features=features, n_genes=genes, q=q, focus=focus, shapley=shapley,
                shapley_features=shapley_features, fit_cap=fit_cap, eval_cap=eval_cap, seed=seed,
                utility_datasets=utility_datasets, depletion_dataset=depletion_dataset, merge=merge,
                shapley_only=shapley_only)
    if shapley_only:
        return _finish(res, out, "_".join(focus)[:40], bundle, figures, ms,
                       [fig("shapley_bars", "explain_shapley", {"shapley": "shapley"})], formats,
                       features_meta=bundle.features_meta)
    specs = [fig("explain_heatmap", "explain_tracking_heatmap", {"tracking": "tracking"})]
    for f in res.params["highlight_features"]:
        specs.append(fig("tracking_vs_performance", f"explain_{f}_vs_performance",
                         {"tracking": "tracking", "performance": "performance"}, feature=f,
                         ylabel="gnomAD depletion, top 5% within gene"))
    specs.append(fig("explain_utility", "explain_utility", {"utility": "utility", "tracking": "tracking"},
                     focus=focus))
    specs.append(fig("explain_utility", "explain_relevance", {"utility": "utility", "tracking": "tracking"},
                     focus=focus, ycol="relevance",
                     ylabel="|Spearman| across methods: tracking vs within-gene depletion"))
    for ds in utility_datasets or []:
        specs.append(fig("utility_two", f"explain_utility_{ds}", {"utility": "utility"}, x="utility",
                         y=f"utility_{ds}", xlabel="Utility on gnomAD (depletion, top 5% within gene)",
                         ylabel=f"Utility on {ds} (enrichment, top 5% within gene)"))
        specs.append(fig("utility_two", f"explain_relevance_{ds}", {"utility": "utility"}, x="relevance",
                         y=f"relevance_{ds}", xlabel="Relevance to gnomAD depletion (|Spearman| across methods)",
                         ylabel=f"Relevance to {ds} enrichment (|Spearman| across methods)"))
    if "shapley" in res.tables:
        specs.append(fig("shapley_bars", "explain_shapley", {"shapley": "shapley"}))
    return _finish(res, out, "_".join(focus)[:40], bundle, figures, ms, specs, formats,
                   features_meta=bundle.features_meta)


@_recorded("chives_train")
def chives_train(name="CHIVES", methods="default", features="chives_v1", loeuf=False, shet=False, mode="oof",
                 fit_cap=10_000_000, max_iter=60, learning_rate=0.1, max_leaf_nodes=31, seed=0, folds=3,
                 evaluate=True, register=True, vs="default", out=None, figures=True, formats=None,
                 data=None, target="gnomad_old", feature_transform="raw",
                 eval_datasets=("gnomad", "dd", "chd", "schema", "clinvar_balanced"),
                 depletion_dataset="gnomad", merge="outer", inner_methods="all", per_variant="none") -> Result:
    """merge="inner": training rows, feature ranks and the evaluation restricted to the rows scored by every
    method of ``inner_methods`` (the published methods by default), as in the manuscript's Fig. 5."""
    from geneticsgym.analyses.population import merge_pool
    from geneticsgym.chives import train as T

    pervariant.require_none(per_variant, "chives train")
    bundle = get_bundle(data)
    bundle.require_full("CHIVES training")
    ms = mreg.resolve(methods, bundle) if methods not in (None, "none", "") else []
    inner = [method_data(m, bundle) for m in mreg.resolve(inner_methods, bundle)] if merge == "inner" else []
    pool = merge_pool(merge, inner)
    del inner
    outdir = Path(out) if out else default_outdir("chives", name)
    res = T.train(name=name, methods=[method_data(m, bundle) for m in ms], features=features, loeuf=loeuf,
                  shet=shet, mode=mode, fit_cap=fit_cap, max_iter=max_iter, learning_rate=learning_rate,
                  max_leaf_nodes=max_leaf_nodes, seed=seed, folds=folds, bundle=bundle, outdir=outdir,
                  target=target, feature_transform=feature_transform, depletion_dataset=depletion_dataset,
                  pool=pool, merge=merge)
    del pool
    score_path = res.params["score_file"]
    if register:
        inherited = (["clinvar"] if any(m.clinical_labels == "clinvar" for m in ms) else []) \
            + (["clinical"] if any(m.clinical_labels == "other_clinical" for m in ms) else []) \
            + (["ddd"] if any(m.ddd_gene_labels for m in ms) else [])
        mreg.register(name, score_path, column="score", label=name,
                      training=(["gnomad"] if target in ("gnomad", "gnomad_v1") else ["gnomad_v2", "ukb"]) + inherited)
        res.notes.append(f"Registered as method '{name}' (use it in any command).")
    res.save_tables(outdir)
    res.write_run_info(outdir, bundle)
    res.outdir = outdir
    if evaluate:
        info("Evaluating the new model")
        known = set(dreg.builtin_datasets(bundle))
        dss = [d for d in eval_datasets if d in known]
        mets = ["enrichment@0.95", "depletion@0.95", "depletion_wg@0.95"]
        if any("balanced" in d for d in dss):
            mets.append("enrichment_wg@0.95")
        ev = bench([score_path + ":score" if not register else name], datasets=dss, metrics=mets, vs=vs,
                   merge=merge, out=outdir / "evaluation", figures=figures, formats=formats, data=data)
        res.tables["evaluation"] = ev.tables["results"]
        res.summary += f"\n\nEvaluation ({merge} merge):\n" + ev.summary
        res.save_tables(outdir)
        res.write_run_info(outdir, bundle)
    return res


@_recorded("chives_lomo")
def chives_lomo(methods="all", features="chives_v1", feature_transform="within_gene_rank", target="gnomad_old",
                seeds=(0, 1, 2), fit_cap=10_000_000, max_iter=60, learning_rate=0.1, max_leaf_nodes=31,
                q=0.95, out=None, figures=True, formats=None, data=None, depletion_dataset="gnomad",
                merge="outer") -> Result:
    from geneticsgym.chives import train as T

    bundle = get_bundle(data)
    bundle.require_full("CHIVES leave-one-method-out")
    ms = mreg.resolve(methods, bundle)
    res = T.lomo([method_data(m, bundle) for m in ms], features, bundle, feature_transform=feature_transform,
                 target=target, seeds=list(seeds), fit_cap=fit_cap, max_iter=max_iter, learning_rate=learning_rate,
                 max_leaf_nodes=max_leaf_nodes, q=q, depletion_dataset=depletion_dataset, merge=merge)
    specs = [fig("lomo", "chives_lomo", {"lomo": "lomo"})]
    return _finish(res, out, "", bundle, figures, ms, specs, formats)


def render_figures(run_dir, backend: str | None = None, formats=None, only=None) -> dict:
    """Draw (again) the figures of a run folder from its tables, with matplotlib or R."""
    return render(run_dir, backend or config.figure_backend(), formats, only)


@_recorded("report")
def report(methods=None, vs="default", datasets="core", out=None, data=None, with_full=None,
           formats=None, per_variant="none") -> Result:
    from geneticsgym.report import html

    return html.build(methods=methods, vs=vs, datasets=datasets, out=out, data=data, with_full=with_full,
                      formats=formats, per_variant=per_variant)
