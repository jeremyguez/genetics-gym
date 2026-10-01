"""``report``: bench, compare and decompose of a method in one self-contained HTML page."""

from __future__ import annotations

import base64
import html
import time
from pathlib import Path

import polars as pl

from geneticsgym import __version__, config
from geneticsgym.analyses.common import Result, default_outdir
from geneticsgym.data.bundle import get_bundle
from geneticsgym.log import info

CSS = """
body{font-family:Helvetica,Arial,sans-serif;max-width:1100px;margin:2em auto;color:#222;line-height:1.45}
h1{font-size:1.6em;margin-bottom:.2em} h2{border-bottom:1px solid #ccc;padding-bottom:.2em;margin-top:2em}
pre{background:#f6f6f6;padding:1em;overflow-x:auto;font-size:.8em}
img{max-width:100%;margin:.5em 0;border:1px solid #eee}
table{border-collapse:collapse;font-size:.85em} td,th{border:1px solid #ddd;padding:3px 8px}
.meta{color:#666;font-size:.9em} .note{background:#fff7e0;padding:.5em 1em;border-left:3px solid #e0a000}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(420px,1fr));gap:12px}
"""


def build(methods=None, vs="default", datasets="core", out=None, data=None, with_full=None,
          formats=None, per_variant="none") -> Result:
    from geneticsgym import api

    bundle = get_bundle(data)
    bundle.require_core()
    with_full = bundle.has_full if with_full is None else with_full
    if with_full:
        bundle.require_full("--full")
    tag = "_".join(str(m).split("/")[-1].split(".")[0] for m in (methods or []))[:40]
    outdir = Path(out) if out else default_outdir("report", tag)
    fmts = sorted(set((formats or config.figure_formats()) + ["png"]))
    ds_bench = datasets + (",gnomad" if with_full else "") if isinstance(datasets, str) else \
        list(datasets) + (["gnomad"] if with_full else [])
    ds_dec = "dd,clinvar_balanced" + (",gnomad" if with_full else "")
    cmp_methods, cmp_vs = (methods, vs) if methods else (vs, None)

    sections = []
    info("report: bench")
    b = api.bench(methods, ds_bench, vs=vs, out=outdir / "bench", formats=fmts, data=data, per_variant=per_variant)
    sections.append(("Benchmarks", "Each method on every variant it scores (outer merge), 95% CIs.", b))
    info("report: compare")
    c = api.compare(cmp_methods, "dd,clinvar_balanced", vs=cmp_vs, out=outdir / "compare", formats=fmts, data=data,
                    per_variant=per_variant)
    sections.append(("Head-to-head", "Each pair on the variants both score, one-sided paired tests, Copeland "
                     "ranking (enrichment at the top 5%).", c))
    info("report: decompose")
    d = api.decompose(methods, ds_dec, vs=vs, out=outdir / "decompose", formats=fmts, data=data)
    sections.append(("Between-gene vs within-gene", "The score split into its gene mean and its within-gene "
                     "percentile, and the top 5% partitioned by which component selects each variant.", d))

    page = _render(methods, sections, bundle)
    path = outdir / "report.html"
    path.write_text(page)
    res = Result(kind="report", params={"methods": methods, "vs": vs, "datasets": ds_bench, "full": with_full,
                                        "per_variant": per_variant})
    res.tables = {f"bench_{k}": v for k, v in b.tables.items()}
    res.notes = b.notes + c.notes + d.notes
    if per_variant != "none":
        res.notes.append("The between / within-gene decomposition is defined on (variant, gene) rows: "
                         "per_variant does not apply to it.")
    res.summary = f"Report written to {path}"
    res.outdir = outdir
    return res


def _img(p: Path) -> str:
    data = base64.b64encode(p.read_bytes()).decode()
    return f'<img src="data:image/png;base64,{data}" alt="{html.escape(p.stem)}">'


def _table(df: pl.DataFrame, max_rows: int = 60) -> str:
    head = "".join(f"<th>{html.escape(c)}</th>" for c in df.columns)
    body = []
    for r in df.head(max_rows).iter_rows():
        cells = "".join(f"<td>{_fmt(v)}</td>" for v in r)
        body.append(f"<tr>{cells}</tr>")
    return f"<table><tr>{head}</tr>{''.join(body)}</table>"


def _fmt(v) -> str:
    if isinstance(v, float):
        return "NA" if v != v else f"{v:.4g}"
    return html.escape("" if v is None else str(v))


def _render(methods, sections, bundle) -> str:
    title = ", ".join(str(m) for m in methods) if methods else "published methods"
    parts = [f"<!doctype html><html><head><meta charset='utf-8'><title>GeneticsGym report: {html.escape(title)}"
             f"</title><style>{CSS}</style></head><body>",
             f"<h1>GeneticsGym report</h1><p class='meta'>{html.escape(title)} · genetics-gym {__version__} · "
             f"data {config.DATA_VERSION} ({html.escape(str(bundle.root))}) · {time.strftime('%Y-%m-%d %H:%M')}</p>"]
    for heading, blurb, res in sections:
        parts.append(f"<h2>{html.escape(heading)}</h2><p>{html.escape(blurb)}</p>")
        for n in res.notes:
            parts.append(f"<p class='note'>{html.escape(n)}</p>")
        pngs = [p for paths in res.figures.values() for p in paths if Path(p).suffix == ".png"]
        if pngs:
            parts.append("<div class='grid'>" + "".join(_img(Path(p)) for p in pngs) + "</div>")
        parts.append(f"<details><summary>Text summary</summary><pre>{html.escape(res.summary)}</pre></details>")
        if "leakage" in res.tables and res.tables["leakage"].height:
            parts.append("<h3>Possible label leakage</h3>" + _table(res.tables["leakage"]))
        parts.append(f"<p class='meta'>Tables: {html.escape(str(res.outdir))}/</p>")
    parts.append("</body></html>")
    return "\n".join(parts)
