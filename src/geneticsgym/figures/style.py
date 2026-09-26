"""Manuscript figure style for matplotlib (port of the ggplot2 ``theme_gg_eval``)."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

POPFREQ = {"Yes": "#D55E00", "No": "#0072B2"}
CLINICAL = {"clinvar": "#d62728", "other_clinical": "#ff7f0e", "none": "#1f77b4"}
CLINICAL_LABELS = {"clinvar": "ClinVar", "other_clinical": "Other clinical", "none": "No clinical labels"}
CELLS = {"gene_only": "#2E6CA4", "within_only": "#E1A730", "both": "#3B7A57", "neither": "#9B59B6"}
CELL_LABELS = {"gene_only": "between-gene only", "within_only": "within-gene only",
               "both": "both axes (overlap)", "neither": "interaction (neither alone)"}
TIERS = {"***": "#08519C", "**": "#4292C6", "*": "#C6DBEF", "ns": "#CCCCCC"}
TIER_LABELS = {"***": "p < 0.001", "**": "p < 0.01", "*": "p < 0.05", "ns": "n.s."}
USER = "#111111"
GREY = "#333333"


def _has_font(name: str) -> bool:
    from matplotlib import font_manager

    return any(f.name == name for f in font_manager.fontManager.ttflist)


def apply_style() -> None:
    plt.rcParams.update({
        # a list of families (not "sans-serif") lets matplotlib fall back glyph by glyph (e.g. ≤ is missing
        # from Noto Sans); DejaVu Sans ships with matplotlib
        "font.family": [f for f in ("Noto Sans", "Arial", "Helvetica") if _has_font(f)] + ["DejaVu Sans"],
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.titleweight": "bold",
        "axes.labelsize": 9,
        "axes.edgecolor": GREY,
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "legend.title_fontsize": 8,
        "figure.dpi": 110,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
    })


def ygrid(ax) -> None:
    ax.yaxis.grid(True, color="#EBEBEB", linewidth=0.5)
    ax.set_axisbelow(True)


def xgrid(ax) -> None:
    ax.xaxis.grid(True, color="#EBEBEB", linewidth=0.5)
    ax.set_axisbelow(True)


def panel_letter(ax, letter: str) -> None:
    ax.text(-0.12, 1.06, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom")


def save(fig, outdir: Path, name: str, formats: list[str]) -> list[Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    paths = []
    for fmt in formats:
        p = outdir / f"{name}.{fmt}"
        fig.savefig(p)
        paths.append(p)
    plt.close(fig)
    return paths


def repel_labels(ax, xs, ys, labels, colors=None, fontsize=7.5, bold=None, iters=200) -> None:
    """Place point labels without overlaps (a small ggrepel substitute)."""
    fig = ax.figure
    fig.canvas.draw()
    trans = ax.transData
    pts = trans.transform(np.column_stack([xs, ys]))
    n = len(labels)
    rng = np.random.default_rng(1)
    offs = np.column_stack([np.full(n, 6.0), np.full(n, 6.0)]) + rng.normal(0, 1, (n, 2))
    texts = []
    for i in range(n):
        t = ax.annotate(labels[i], xy=(xs[i], ys[i]), xytext=offs[i], textcoords="offset points",
                        fontsize=fontsize, color=(colors[i] if colors else "#333333"),
                        fontweight="bold" if (bold and bold[i]) else "normal",
                        arrowprops=dict(arrowstyle="-", color="#999999", lw=0.4, shrinkA=0, shrinkB=2))
        texts.append(t)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    scale = fig.dpi / 72.0
    # text sizes do not change when labels move: measure once, then shift the boxes with the offsets
    ext = np.array([t.get_window_extent(renderer).extents for t in texts])      # x0, y0, x1, y1 (pixels)
    offs0 = offs.copy()
    for _ in range(iters):
        shift = (offs - offs0) * scale
        b = ext + np.column_stack([shift, shift])
        moved = False
        for i in range(n):
            bi = b[i]
            dx = dy = 0.0
            for j in range(n):
                if i == j:
                    continue
                bj = b[j]
                if bi[0] < bj[2] and bj[0] < bi[2] and bi[1] < bj[3] and bj[1] < bi[3]:
                    cx = (bi[0] + bi[2] - bj[0] - bj[2]) / 2
                    cy = (bi[1] + bi[3] - bj[1] - bj[3]) / 2
                    dx += np.sign(cx or rng.normal()) * 1.5
                    dy += np.sign(cy or rng.normal()) * 1.5
            inside = ((bi[0] - 2 <= pts[:, 0]) & (pts[:, 0] <= bi[2] + 2)
                      & (bi[1] - 2 <= pts[:, 1]) & (pts[:, 1] <= bi[3] + 2))
            for py in pts[inside, 1]:
                dy += np.sign(((bi[1] + bi[3]) / 2 - py) or 1) * 1.5
            if dx or dy:
                offs[i] += np.array([dx, dy]) / scale
                moved = True
        if not moved:
            break
    for t, o in zip(texts, offs):
        t.set_position(o)
