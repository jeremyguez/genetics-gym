"""Figures of a run folder, drawn from its tables only.

Every analysis writes, next to its TSV tables, ``methods.tsv`` (how to colour
and label each method) and ``figures.json`` (the list of figures, each a type,
a name, the tables it reads and its parameters). This module draws them with
matplotlib (``py``) or with the ggplot2 scripts shipped in ``figures/r``
(``r``), so a run can be re-drawn at any time with ``ggym figures render``.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from dataclasses import asdict
from pathlib import Path

import polars as pl

from geneticsgym.log import info, warn
from geneticsgym.metadata import current_features_table, current_methods_table
from geneticsgym.methods.registry import Method

BACKENDS = ("py", "r", "both")
R_DIR = Path(__file__).resolve().parent / "r"
R_PACKAGES = ["ggplot2", "ggrepel", "patchwork", "scales", "jsonlite", "ggnewscale"]
METHOD_COLUMNS = ["name", "label", "source", "population_af", "clinical_labels", "ddd_gene_labels", "year"]


def fig(ftype: str, name: str, tables: dict[str, str] | None = None, **params) -> dict:
    """One figure entry of ``figures.json``: ``tables`` maps a role to a table name of the run."""
    return {"type": ftype, "name": name, "tables": tables or {}, "params": params}


def write_run_figures(outdir: Path, methods: list[Method], specs: list[dict], formats: list[str],
                      features_meta: dict | None = None) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    rows = [{k: asdict(m)[k] for k in METHOD_COLUMNS} for m in methods]
    pl.DataFrame(rows, schema={"name": pl.Utf8, "label": pl.Utf8, "source": pl.Utf8, "population_af": pl.Boolean,
                               "clinical_labels": pl.Utf8, "ddd_gene_labels": pl.Boolean,
                               "year": pl.Int64}).write_csv(
        outdir / "methods.tsv", separator="\t")
    if features_meta:
        pl.DataFrame([{"feature": f, "label": m.get("label", f), "group": m.get("group", "")}
                      for f, m in features_meta.items()]).write_csv(outdir / "features.tsv", separator="\t")
    (outdir / "figures.json").write_text(json.dumps({"formats": formats, "figures": specs}, indent=2))


def refresh_metadata(outdir: Path) -> None:
    """Rewrite the descriptions in ``methods.tsv`` and ``features.tsv`` from the package, so that a run drawn again
    shows the current labels, years and training flags of the published methods and features."""
    for name, update in (("methods.tsv", current_methods_table), ("features.tsv", current_features_table)):
        p = outdir / name
        if not p.exists():
            continue
        df = pl.read_csv(p, separator="\t", infer_schema_length=None, schema_overrides={"clinical_labels": pl.Utf8}
                         if name == "methods.tsv" else None)
        new = update(df)
        if not new.equals(df):
            new.write_csv(p, separator="\t")


def load_methods(outdir: Path) -> dict[str, Method]:
    p = outdir / "methods.tsv"
    if not p.exists():
        return {}
    df = pl.read_csv(p, separator="\t", schema_overrides={"clinical_labels": pl.Utf8})
    return {r["name"]: Method(**{k: r[k] for k in METHOD_COLUMNS if k in r}) for r in df.iter_rows(named=True)}


def load_features(outdir: Path) -> dict:
    p = outdir / "features.tsv"
    if not p.exists():
        return {}
    return {r["feature"]: {"label": r["label"], "group": r["group"]}
            for r in pl.read_csv(p, separator="\t").iter_rows(named=True)}


def render(outdir: Path | str, backend: str = "py", formats: list[str] | None = None,
           only: list[str] | None = None) -> dict[str, list[Path]]:
    """Draw the figures listed in ``outdir/figures.json`` into ``outdir/figures``."""
    outdir = Path(outdir)
    spec_path = outdir / "figures.json"
    if not spec_path.exists():
        raise FileNotFoundError(f"{spec_path} not found: is {outdir} a ggym run folder?")
    spec = json.loads(spec_path.read_text())
    fmts = formats or spec.get("formats") or ["png", "pdf"]
    specs = [s for s in spec["figures"] if not only or s["name"] in only or s["type"] in only]
    if backend not in BACKENDS:
        raise ValueError(f"figure backend must be one of {', '.join(BACKENDS)}")
    refresh_metadata(outdir)
    out: dict[str, list[Path]] = {}
    if backend in ("r", "both"):
        missing = r_missing()
        if missing is None:
            warn("Rscript not found: drawing the figures with matplotlib instead (see `ggym figures install-r`).")
            backend = "py"
        elif missing:
            warn(f"R packages missing ({', '.join(missing)}): drawing with matplotlib instead "
                 "(`ggym figures install-r` installs them).")
            backend = "py"
        else:
            fdir = outdir / ("figures_r" if backend == "both" else "figures")
            out.update(_render_r(outdir, fdir, fmts, [s["name"] for s in specs]))
    if backend in ("py", "both"):
        out.update(_render_py(outdir, outdir / "figures", specs, fmts))
    return out


# ------------------------------------------------------------------ python
def _render_py(outdir: Path, fdir: Path, specs: list[dict], fmts: list[str]) -> dict[str, list[Path]]:
    from geneticsgym.figures import plots

    methods = load_methods(outdir)
    fmeta = load_features(outdir)
    cache: dict[str, pl.DataFrame] = {}

    def table(name: str) -> pl.DataFrame:
        if name not in cache:
            cache[name] = pl.read_csv(outdir / f"{name}.tsv", separator="\t", infer_schema_length=None,
                                      null_values=["", "NA", "NaN", "nan"])
        return cache[name]

    out: dict[str, list[Path]] = {}
    for s in specs:
        fn = PY_RENDERERS.get(s["type"])
        if fn is None:
            warn(f"figure type {s['type']!r} has no matplotlib renderer; skipped")
            continue
        tabs = {role: table(t) for role, t in s["tables"].items() if (outdir / f"{t}.tsv").exists()}
        if len(tabs) < len(s["tables"]):
            continue
        try:
            res = fn(plots, tabs, methods, fmeta, fdir, fmts, s["name"], **s["params"])
        except Exception as exc:  # one broken figure must not stop the others
            warn(f"figure {s['name']} failed: {exc!r}")
            continue
        if isinstance(res, dict):
            out.update({k: v for k, v in res.items() if v})
        elif res:
            out[s["name"]] = res
    return out


PY_RENDERERS = {
    "bench_panels": lambda P, t, m, f, d, fm, n, **k: P.bench_panels(t["results"], m, d, fm),
    "pct_of_best": lambda P, t, m, f, d, fm, n, metric, **k: P.pct_of_best_heatmap(t["results"], m, metric, d, fm,
                                                                                  name=n),
    "wg_vs_gw": lambda P, t, m, f, d, fm, n, **k: P.wg_vs_gw(t["results"], m, d, fm),
    "scatter_two": lambda P, t, m, f, d, fm, n, x, y, **k: P.scatter_two(t["results"], m, tuple(x), tuple(y), d, fm,
                                                                        n, k.get("xlabel"), k.get("ylabel")),
    "coverage_scatter": lambda P, t, m, f, d, fm, n, dataset, metric, **k: P.coverage_scatter(
        t["results"], m, dataset, metric, d, fm),
    "coverage": lambda P, t, m, f, d, fm, n, dataset, **k: P.coverage_lollipop(t["results"], m, dataset, d, fm, n),
    "win_matrix": lambda P, t, m, f, d, fm, n, dataset, metric, **k: P.win_matrix(t["pairs"], t["ranking"], m,
                                                                                 dataset, metric, d, fm),
    "rank_bootstrap": lambda P, t, m, f, d, fm, n, **k: P.rank_bootstrap(t["rank_bootstrap"], m, d, fm, n),
    "decompose_scatters": lambda P, t, m, f, d, fm, n, **k: P.decompose_scatters(t["levels"], m, d, fm),
    "decompose_bars": lambda P, t, m, f, d, fm, n, **k: P.decompose_bars(t["partition"], m, d, fm),
    "decompose_counts": lambda P, t, m, f, d, fm, n, **k: P.decompose_counts(t["partition"], m, d, fm),
    "depletion_partition": lambda P, t, m, f, d, fm, n, **k: P.depletion_partition_bars(t["depletion_partition"], m,
                                                                                        d, fm),
    "explain_heatmap": lambda P, t, m, f, d, fm, n, **k: P.explain_heatmap(t["tracking"], m, f, d, fm),
    "tracking_vs_performance": lambda P, t, m, f, d, fm, n, feature, ylabel, **k:
        P.explain_tracking_vs_performance(t["tracking"], t["performance"].select(
            "method", pl.col(k.get("column", "depletion_wg")).alias("value")), feature, m, d, fm, ylabel=ylabel),
    "explain_utility": lambda P, t, m, f, d, fm, n, focus, **k: P.explain_utility(
        t["utility"], t["tracking"], focus, f, d, fm, ycol=k.get("ycol", "utility"),
        ylabel=k.get("ylabel", "Feature utility: gnomAD depletion, top 5% within gene"), name=n),
    "utility_two": lambda P, t, m, f, d, fm, n, x, y, **k: P.utility_scatter(
        t["utility"], x, y, f, d, fm, n, k.get("xlabel", x), k.get("ylabel", y)),
    "shapley_bars": lambda P, t, m, f, d, fm, n, **k: P.shapley_bars(t["shapley"], m, f, d, fm),
    "rank_range": lambda P, t, m, f, d, fm, n, **k: P.rank_range(t["rank_summary"], m, d, fm, n),
    "axis_sensitivity": lambda P, t, m, f, d, fm, n, **k: P.axis_sensitivity(t["axis_sensitivity"], d, fm, n),
    "pcoa": lambda P, t, m, f, d, fm, n, **k: P.pcoa_biplot(t["pcoa_combos"], t["pcoa_methods"], t["pcoa_axes"], m,
                                                            d, fm, n),
    "lomo": lambda P, t, m, f, d, fm, n, **k: P.lomo_bars(t["lomo"], m, d, fm, n),
}


# ------------------------------------------------------------------ R
def rscript() -> str | None:
    return os.environ.get("GGYM_RSCRIPT") or shutil.which("Rscript")


def r_missing() -> list[str] | None:
    """Missing R packages ([] when all present), or None when Rscript itself is absent."""
    exe = rscript()
    if not exe:
        return None
    code = ("p <- c(" + ",".join(f'"{p}"' for p in R_PACKAGES) + "); "
            "cat(p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)], sep = '\\n')")
    try:
        r = subprocess.run([exe, "--vanilla", "-e", code], capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.TimeoutExpired):
        return None
    return [x for x in r.stdout.split() if x]


def install_r(lib: str | None = None) -> list[str]:
    """Install the missing R packages from CRAN (into ``lib`` or the user library)."""
    missing = r_missing()
    if missing is None:
        raise RuntimeError("Rscript not found. Install R (https://cran.r-project.org) and retry.")
    if not missing:
        return []
    target = lib or "Sys.getenv('R_LIBS_USER')"
    target = f"'{lib}'" if lib else target
    code = (f"lib <- {target}; dir.create(lib, recursive = TRUE, showWarnings = FALSE); "
            f"install.packages(c({','.join(repr(p) for p in missing)}), lib = lib, "
            "repos = 'https://cloud.r-project.org')")
    info(f"Installing R packages: {', '.join(missing)}")
    subprocess.run([rscript(), "-e", code], check=True)
    still = r_missing() or []
    if still:
        raise RuntimeError(f"R packages still missing after installation: {', '.join(still)}")
    return missing


def _render_r(outdir: Path, fdir: Path, fmts: list[str], names: list[str]) -> dict[str, list[Path]]:
    fdir.mkdir(parents=True, exist_ok=True)
    cmd = [rscript(), "--vanilla", str(R_DIR / "render.R"), str(outdir), str(fdir), ",".join(fmts), ",".join(names)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    out: dict[str, list[Path]] = {}
    for line in r.stdout.splitlines():
        if line.startswith("WROTE\t"):
            _, name, path = line.split("\t", 2)
            out.setdefault(name, []).append(Path(path))
    for line in (r.stderr or "").splitlines():
        if line.startswith("FAILED\t"):
            warn("R figure " + line.split("\t", 1)[1])
    if r.returncode != 0:
        warn(f"R figure rendering exited with code {r.returncode}: {r.stderr.strip()[-600:]}")
    return out
