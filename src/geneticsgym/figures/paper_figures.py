"""The manuscript's figures, drawn by the manuscript's own R scripts from the tables of ``ggym paper``.

Each figure has its R script (``figures/paper/<id>/<id>.R``, the script that drew the published figure,
with its input and output paths pointed at a work folder), the ``ggym paper`` steps it reads, and a
builder that writes those steps' tables in the formats the script expects (``figures/paper_inputs.py``).
``render("fig4")`` draws the whole figure, ``render("fig4", "b")`` one panel alone.

The R environment decides the pixels: the manuscript was drawn with the Ubuntu 26.04 R 4.5.2 packages
(``docker/figures.Dockerfile``). ``GGYM_RSCRIPT`` replaces the ``Rscript`` command, e.g. to run it in
that image; ``{dir}`` in it is replaced by the work folder.
"""

from __future__ import annotations

import os
import re
import shlex
import shutil
import subprocess
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

import polars as pl

from geneticsgym.log import info
from geneticsgym.metadata import current_methods_table, package_methods_table

HERE = Path(__file__).resolve().parent / "paper"


@dataclass(frozen=True)
class Figure:
    id: str
    title: str
    out: str                                         # stem the script writes next to itself
    steps: tuple[tuple[str, str], ...]               # (panel, step) of `ggym paper` it reads
    panels: dict[str, tuple[str, float, float]]      # letter -> (R expression, width, height in inches)
    args: tuple[str, ...] = ()
    static: tuple[str, ...] = ()                     # files of figures/paper/static copied into data/
    dpi: int = 150
    heavy: bool = False
    notes: dict = field(default_factory=dict, compare=False)


def _grid(names: str, w: float, h: float) -> dict[str, tuple[str, float, float]]:
    return {chr(ord("a") + i): (n, w, h) for i, n in enumerate(names.split())}


FIGURES = {f.id: f for f in [
    Figure("fig1", "Benchmarking practice and the multiverse of analytical choices", "figure1_no_gnomad",
           (("fig1", "multiverse"), ("ed3", "ascertainment")), _grid("pA pB pC pD", 8, 7.5), ("--no-gnomad",),
           ("extracted.csv", "extracted_benchmarks_long_normalized.csv"), dpi=200),
    Figure("fig2", "Method performance across benchmarks", "figure2",
           (("fig2", "enrichment"), ("fig2", "benchmarks_outer")),
           {**{c: (f"plots[[{i + 1}]]", 5, 4.5) for i, c in enumerate("abcde")}, "f": ("pF", 6, 5)}),
    Figure("fig3", "Between- and within-gene contributions (DDD)", "figure3", (("fig3", "ddd"),),
           _grid("pA pB pC pD", 5.75, 5.25)),
    Figure("fig4", "gnomAD depletion and its mechanistic basis", "figure",
           (("fig4", "depletion"), ("fig4", "partition"), ("fig4", "features"), ("fig4", "shapley")),
           _grid("pA pB pC pD pE pF", 7.5, 6.5), heavy=True),
    Figure("fig5", "Models trained on gnomAD depletion", "figure",
           tuple(("fig5", s) for s in ("featmodel", "featmodel10", "vsmmodel", "featmodel_vsm", "evaluation",
                                       "lomo")) + (("fig4", "depletion"),),
           _grid("pA pB pC pD", 8.5, 7.75), heavy=True),
    Figure("ed1", "Survey detail and multiverse sensitivity",
           "extended_data_figure1_no_gnomad", (("fig1", "multiverse"),),
           _grid("pA pB pC", 9, 8.5), ("--no-gnomad",), ("extracted_benchmarks_long_normalized.csv",),
           dpi=200),
    Figure("ed2", "The variant-merging scheme barely changes the ranking", "extended_data_figure2",
           (("fig2", "rank_outer"), ("fig2", "rank_inner"), ("fig2", "h2h")), _grid("pA pB pC pD", 4.3, 4.5),
           dpi=200),
    Figure("ed3", "Gene-level ascertainment of ClinVar", "clinvar_bias", (("ed3", "ascertainment"),),
           _grid("pA pB pC", 6, 5), dpi=200, heavy=True),
    Figure("ed4", "DDD discrimination and method-rank robustness", "extended_data_figure4_no_gnomad",
           (("ed4", "ddd_rate_ratio_auc"), ("ed4", "rank_bootstrap"), ("fig2", "h2h")),
           _grid("A B C D", 6.25, 6.25), ("--no-gnomad",)),
    Figure("ed5", "Method performance on the other benchmarks", "extended_data_figure5",
           (("fig2", "benchmarks_outer"),), {chr(ord("a") + i): (f"plots[[{i + 1}]]", 3.5, 3.5) for i in range(7)}),
    Figure("ed6", "Between- and within-gene contributions on ClinVar", "extended_data_figure5",
           (("ed6", "clinvar"),), _grid("pA pB pC pD pE pF", 5.75, 5)),
    Figure("ed7", "ProteinGym concordance with DDD and ClinVar", "extended_data_figure6",
           (("ed7", "proteingym"), ("ed7", "clinvar"), ("ed7", "ddd")), _grid("pA pB pC pD", 5.5, 5.3),
           static=("model_clinvar_leakage.tsv",), dpi=200),
    Figure("ed8", "What drives DDD true- and false-positive rates", "extended_data_figure7", (("fig3", "ddd"),),
           _grid("pA pB pC pD", 6.25, 4.75)),
    Figure("ed9", "The gnomAD dataset alongside the nine established datasets", "extended_data_figure_gnomad",
           (("ed9", "ten_datasets"), ("fig2", "h2h")),
           {"a": ('tagit(panel_A(ms_load()), "A")', 10.2, 9), "b": ('tagit(panel_B(), "B")', 8.8, 9)}, dpi=200),
    Figure("supp1", "Every method on every benchmark (outer merge)", "supplementary_figure_all_methods",
           (("fig2", "benchmarks_all_methods"),),
           {chr(ord("a") + i): (f"plots[[{i + 1}]]", 4.5, 4.5) for i in range(12)}),
    Figure("supp2", "Inner versus outer merge", "supplementary_figure_inner_outer",
           (("fig2", "benchmarks_outer"), ("fig2", "benchmarks_inner")),
           {**{chr(ord("a") + i): (f"plots[[{i + 1}]]", 3.5, 3.5) for i in range(12)}, "m": ("pM", 12, 4)}),
    Figure("supp3", "Head-to-head win matrices across datasets", "supplementary_figure_h2h_no_gnomad",
           (("fig2", "h2h"),), {chr(ord("a") + i): (f"plots[[{i + 1}]]", 6, 6.3) for i in range(10)},
           ("--no-gnomad",)),
    Figure("supp4", "Variant-level coverage of the methods", "supplementary_figure_coverage",
           (("fig2", "enrichment"), ("ed4", "ddd_rate_ratio_auc")), _grid("pA pB pC", 8, 8)),
    Figure("ed10", "Publication year, features used alone and amino-acid contributions", "figure",
           (("fig4", "features"), ("fig4", "shapley")), _grid("pa pb pc pd", 7.5, 7.75), dpi=170, heavy=True),
]}
ALIASES = {"fig": "fig", "figure": "fig", "ed": "ed", "edf": "ed", "extended": "ed", "supp": "supp",
           "sfig": "supp"}
FEATURE_FIGURES = {"fig4", "fig5", "ed10"}


def parse(token: str) -> tuple[str, str | None]:
    """``fig1`` -> ("fig1", None); ``fig1a`` -> ("fig1", "a"); ``ED5b`` / ``edf5b`` -> ("ed5", "b"); ``supp2m``."""
    m = re.fullmatch(r"(fig|figure|ed|edf|extended|supp|sfig)\.?\s*(\d+)([a-z])?", token.strip().lower())
    if not m:
        raise ValueError(f"not a figure: {token!r} (e.g. fig1, fig4b, ed5, ed9a)")
    fid = f"{ALIASES[m.group(1)]}{int(m.group(2))}"
    if fid not in FIGURES:
        raise ValueError(f"no {fid}; figures: {', '.join(FIGURES)}")
    panel = m.group(3)
    if panel and panel not in FIGURES[fid].panels:
        raise ValueError(f"{fid} has panels {', '.join(FIGURES[fid].panels)}")
    return fid, panel


def rscript_command(work: Path) -> list[str]:
    cmd = os.environ.get("GGYM_RSCRIPT", "Rscript")
    return shlex.split(cmd.replace("{dir}", str(work)))


def missing_note(fid: str, missing: dict[str, list[str]]) -> str | None:
    """Caption naming what the figure lacks: ``missing`` holds the absent method and feature labels."""
    names = missing.get("methods", []) + (missing.get("features", []) if fid in FEATURE_FIGURES else [])
    if not names:
        return None
    return f"Not shown: {', '.join(names)} (restricted licenses; `ggym data download --internal`)."


def methods_table(fig: Figure, root: Path) -> pl.DataFrame | None:
    """Methods of the steps the figure reads (id, label, flags, year), for the scripts' labels and colours, with the
    package's current description of the published methods."""
    parts = [pl.read_csv(f, separator="\t", infer_schema_length=None)
             for f in (root / p / s / "methods.tsv" for p, s in fig.steps) if f.exists()]
    return current_methods_table(pl.concat(parts, how="diagonal_relaxed")
                                 .unique("name", keep="first", maintain_order=True)) if parts else None


def render(fid: str, panel: str | None, root: Path, out: Path,
           fill: Callable[[Figure, Path, Path], None] | None = None, note: str | None = None,
           n_methods: int | None = None, q: float = 0.95) -> list[Path]:
    """Draw figure ``fid`` (or one panel) from the ``ggym paper`` tables under ``root`` into ``out``.

    ``fill(figure, root, data_dir)`` writes the script's input tables (default: the tool's builders);
    ``note`` is added as a caption; ``n_methods`` (default 17) is the number of methods the tables hold; ``q`` the
    quantile of the top-of-the-ranking metrics, for the axis titles.
    """
    from geneticsgym.figures import paper_inputs

    fig = FIGURES[fid]
    root, out = Path(root).resolve(), Path(out).resolve()
    work = out / "work" / fid
    if work.exists():
        shutil.rmtree(work)
    (work / "data").mkdir(parents=True)
    shutil.copy(HERE / fid / f"{fid}.R", work / f"{fid}.R")
    for shared in HERE.glob("*.R"):
        shutil.copy(shared, work / shared.name)
    for f in fig.static:
        shutil.copy(HERE / "static" / f, work / "data" / f)
    (fill or paper_inputs.build)(fig, root, work / "data")
    if note:
        (work / "ggym_note.txt").write_text(note + "\n")
    if n_methods:
        (work / "data" / "n_methods.txt").write_text(f"{n_methods}\n")
    (work / "data" / "q.txt").write_text(f"{q:g}\n")
    meth = methods_table(fig, root)
    (package_methods_table() if meth is None else meth).write_csv(work / "data" / "methods.tsv", separator="\t",
                                                                  null_value="NA")
    name = fid + (panel or "")
    if panel:
        expr, w, h = fig.panels[panel]
        (work / "ggym_panel.tsv").write_text("expr\twidth\theight\tdpi\tout\n"
                                             f"{expr}\t{w}\t{h}\t{fig.dpi}\t{work / name}\n")
    cmd = rscript_command(work) + [str(work / f"{fid}.R"), *fig.args]
    info(f"figure {name}: {' '.join(cmd[-2:])}")
    run = subprocess.run(cmd, cwd=work, capture_output=True, text=True)
    (work / "render.log").write_text(run.stdout + run.stderr)
    if run.returncode != 0:
        raise RuntimeError(f"R failed on {name} (log: {work / 'render.log'}):\n{run.stderr[-2000:]}")
    stem = work / (name if panel else fig.out)
    if not stem.with_suffix(".png").exists():
        raise RuntimeError(f"R wrote no {stem.name}.png for {name} (log: {work / 'render.log'})")
    out.mkdir(parents=True, exist_ok=True)
    written = []
    for ext in (".png", ".pdf"):
        src = stem.with_suffix(ext)
        if src.exists():
            dst = out / f"{name}{ext}"
            shutil.copy(src, dst)
            written.append(dst)
    return written
