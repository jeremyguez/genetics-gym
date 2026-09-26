"""Python API. Every function mirrors a ``ggym`` command and returns a ``Result``.

    import geneticsgym as gg
    res = gg.bench("my_scores.parquet", datasets=["dd", "clinvar_balanced"])
    res["results"]            # polars DataFrame
    res.outdir                # folder with TSV tables, figures, run.json
"""

from __future__ import annotations

from pathlib import Path

import polars as pl

from geneticsgym import config, resources
from geneticsgym.analyses.common import Result, default_outdir
from geneticsgym.data.bundle import get_bundle
from geneticsgym.datasets import registry as dreg
from geneticsgym.log import info
from geneticsgym.methods import registry as mreg
from geneticsgym.methods.aligned import method_data
from geneticsgym.metrics.spec import parse_metrics


def configure(threads: int | None = None, max_memory: str | int | None = None):
    return resources.configure(threads, max_memory, config.user_config())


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


def _finish(res: Result, out, tag: str, bundle, figures: bool, make_figures) -> Result:
    outdir = Path(out) if out else default_outdir(res.kind, tag)
    res.save_tables(outdir)
    if figures:
        try:
            res.figures = make_figures(outdir / "figures") or {}
        except Exception as exc:  # figures must never lose the tables
            res.notes.append(f"Figure generation failed: {exc!r}")
    res.write_run_info(outdir, bundle)
    res.outdir = outdir
    return res


def bench(methods=None, datasets="core", metrics=None, vs="default", merge="outer", out=None, figures=True,
          n_boot=200, direction="higher", training=None, formats=None, data=None) -> Result:
    from geneticsgym.analyses import bench as B
    from geneticsgym.figures import plots

    bundle = get_bundle(data)
    bundle.require_core()
    ms, focus = _methods(methods, vs, bundle, direction, training)
    dss = dreg.resolve(datasets, bundle)
    kinds = {d.kind for d in dss}
    mets = parse_metrics(metrics) if metrics else parse_metrics([x for k in kinds for x in B.DEFAULT_METRICS[k]])
    mdatas = [method_data(m, bundle) for m in ms]
    res = B.run(mdatas, dss, mets, bundle, merge=merge, n_boot=n_boot, focus=focus)
    mmap = {m.name: m for m in ms}
    fmts = formats or config.figure_formats()

    def figs(fdir):
        t = res.tables["results"]
        out = plots.bench_panels(t, mmap, fdir, fmts)
        for metric in t["metric"].unique().to_list():
            p = plots.pct_of_best_heatmap(t, mmap, metric, fdir, fmts, name=f"pct_of_best_{metric.replace('@', '_')}")
            if p:
                out[f"pct_of_best_{metric}"] = p
        if "gnomad" in t["dataset"].to_list():
            p = plots.wg_vs_gw(t, mmap, fdir, fmts)
            if p:
                out["depletion_wg_vs_gw"] = p
        return out

    return _finish(res, out, "_".join(focus)[:40], bundle, figures, figs)


def compare(methods="all", datasets="dd", metrics="enrichment@0.95", merge="h2h", alpha=0.05, out=None,
            figures=True, n_boot=200, vs=None, direction="higher", training=None, formats=None, data=None) -> Result:
    from geneticsgym.analyses import compare as C
    from geneticsgym.figures import plots

    bundle = get_bundle(data)
    bundle.require_core()
    ms, focus = _methods(methods, vs, bundle, direction, training)
    if len(ms) < 2:
        raise ValueError("compare needs at least two methods.")
    dss = dreg.resolve(datasets, bundle)
    mets = parse_metrics(metrics)
    mdatas = [method_data(m, bundle) for m in ms]
    res = C.run(mdatas, dss, mets, bundle, merge=merge, alpha=alpha, n_boot=n_boot)
    mmap = {m.name: m for m in ms}
    fmts = formats or config.figure_formats()

    def figs(fdir):
        out = {}
        if merge == "h2h" and res.tables["ranking"].height:
            for (ds, metric), _ in res.tables["ranking"].group_by(["dataset", "metric"], maintain_order=True):
                p = plots.win_matrix(res.tables["pairs"], res.tables["ranking"], mmap, ds, metric, fdir, fmts)
                if p:
                    out[f"winmatrix_{ds}_{metric}"] = p
        elif "results" in res.tables:
            out.update(plots.bench_panels(res.tables["results"], mmap, fdir, fmts))
        return out

    return _finish(res, out, "", bundle, figures, figs)


def decompose(methods=None, datasets="dd", q=0.95, merge="outer", vs="all", out=None, figures=True,
              direction="higher", training=None, formats=None, data=None) -> Result:
    from geneticsgym.analyses import decompose as D
    from geneticsgym.figures import plots

    bundle = get_bundle(data)
    bundle.require_core()
    ms, focus = _methods(methods, vs, bundle, direction, training)
    dss = dreg.resolve(datasets, bundle)
    mdatas = [method_data(m, bundle) for m in ms]
    res = D.run(mdatas, dss, bundle, q=q, merge=merge)
    mmap = {m.name: m for m in ms}
    fmts = formats or config.figure_formats()

    def figs(fdir):
        out = {}
        if "levels" in res.tables:
            out.update(plots.decompose_scatters(res.tables["levels"], mmap, fdir, fmts))
            out.update(plots.decompose_bars(res.tables["partition"], mmap, fdir, fmts))
        if "depletion_partition" in res.tables:
            out["depletion_partition"] = plots.depletion_partition_bars(res.tables["depletion_partition"], mmap,
                                                                        fdir, fmts)
        return out

    return _finish(res, out, "_".join(focus)[:40], bundle, figures, figs)


def explain(methods=None, features=None, vs="all", genes=2000, q=0.95, shapley=False, shapley_features=None,
            fit_cap=2_000_000, out=None, figures=True, direction="higher", training=None, formats=None,
            data=None) -> Result:
    from geneticsgym.analyses import explain as E
    from geneticsgym.figures import plots

    bundle = get_bundle(data)
    bundle.require_full("`explain`")
    ms, focus = _methods(methods, vs, bundle, direction, training)
    mdatas = [method_data(m, bundle) for m in ms]
    res = E.run(mdatas, bundle, features=features, n_genes=genes, q=q, focus=focus, shapley=shapley,
                shapley_features=shapley_features, fit_cap=fit_cap)
    mmap = {m.name: m for m in ms}
    fmts = formats or config.figure_formats()
    fmeta = bundle.features_meta

    def figs(fdir):
        out = {"tracking": plots.explain_heatmap(res.tables["tracking"], mmap, fmeta, fdir, fmts)}
        perf = res.tables["performance"].select("method", pl.col("depletion_wg").alias("value"))
        for f in res.params["highlight_features"]:
            p = plots.explain_tracking_vs_performance(
                res.tables["tracking"], perf, f, mmap, fdir, fmts,
                ylabel="gnomAD depletion, top 5% within gene")
            if p:
                out[f"tracking_{f}"] = p
        out["utility"] = plots.explain_utility(res.tables["utility"], res.tables["tracking"], focus, fmeta, fdir,
                                               fmts)
        out["relevance"] = plots.explain_utility(
            res.tables["utility"], res.tables["tracking"], focus, fmeta, fdir, fmts, ycol="relevance",
            ylabel="|Spearman| across methods: tracking vs within-gene depletion", name="explain_relevance")
        if "shapley" in res.tables:
            out["shapley"] = plots.shapley_bars(res.tables["shapley"], mmap, fmeta, fdir, fmts)
        return out

    return _finish(res, out, "_".join(focus)[:40], bundle, figures, figs)


def chives_train(name="CHIVES", methods="default", features="chives_v1", loeuf=False, shet=False, mode="oof",
                 fit_cap=10_000_000, max_iter=60, learning_rate=0.1, max_leaf_nodes=31, seed=0, folds=3,
                 evaluate=True, register=True, vs="default", out=None, figures=True, formats=None,
                 data=None, target="gnomad_v2_ukb") -> Result:
    from geneticsgym.chives import train as T

    bundle = get_bundle(data)
    bundle.require_full("CHIVES training")
    ms = mreg.resolve(methods, bundle) if methods not in (None, "none", "") else []
    outdir = Path(out) if out else default_outdir("chives", name)
    res = T.train(name=name, methods=[method_data(m, bundle) for m in ms], features=features, loeuf=loeuf,
                  shet=shet, mode=mode, fit_cap=fit_cap, max_iter=max_iter, learning_rate=learning_rate,
                  max_leaf_nodes=max_leaf_nodes, seed=seed, folds=folds, bundle=bundle, outdir=outdir,
                  target=target)
    score_path = res.params["score_file"]
    if register:
        inherited = (["clinvar"] if any(m.clinical_labels == "clinvar" for m in ms) else []) \
            + (["clinical"] if any(m.clinical_labels == "other_clinical" for m in ms) else []) \
            + (["ddd"] if any(m.ddd_gene_labels for m in ms) else [])
        mreg.register(name, score_path, column="score", label=name,
                      training=(["gnomad"] if target == "gnomad" else ["gnomad_v2", "ukb"]) + inherited)
        res.notes.append(f"Registered as method '{name}' (use it in any command).")
    res.save_tables(outdir)
    res.write_run_info(outdir, bundle)
    res.outdir = outdir
    if evaluate:
        info("Evaluating the new model")
        ev = bench([score_path + ":score" if not register else name], datasets=["gnomad", "dd", "clinvar_balanced"],
                   vs=vs, out=outdir / "evaluation", figures=figures, formats=formats, data=data)
        res.tables["evaluation"] = ev.tables["results"]
        res.summary += "\n\nEvaluation (outer merge):\n" + ev.summary
        res.write_run_info(outdir, bundle)
    return res


def report(methods=None, vs="default", datasets="core", out=None, data=None, with_full=None,
           formats=None) -> Result:
    from geneticsgym.report import html

    return html.build(methods=methods, vs=vs, datasets=datasets, out=out, data=data, with_full=with_full,
                      formats=formats)
