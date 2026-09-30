"""Figures for each analysis, in the manuscript style.

Every function takes the analysis tables and a ``methods`` map (name ->
Method), writes the figure in the requested formats and returns the paths.
User methods are drawn in black with a bold label so they stand out.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch

from geneticsgym.figures.style import (
    CELL_LABELS,
    CELLS,
    CLINICAL,
    CLINICAL_LABELS,
    POPFREQ,
    TIER_LABELS,
    TIERS,
    USER,
    apply_style,
    panel_letter,
    repel_labels,
    save,
    xgrid,
    ygrid,
)

apply_style()


def _is_user(methods: dict, name: str) -> bool:
    m = methods.get(name)
    return m is not None and not m.is_builtin


def _pop_color(methods: dict, name: str) -> str:
    if _is_user(methods, name):
        return USER
    m = methods.get(name)
    return POPFREQ["Yes"] if (m and m.population_af) else POPFREQ["No"]


def _label(methods: dict, name: str) -> str:
    m = methods.get(name)
    return m.label if m else name


# ------------------------------------------------------------------ bench
def bench_panels(results: pl.DataFrame, methods: dict, outdir: Path, formats: list[str]) -> dict[str, list[Path]]:
    out = {}
    for (ds, metric), sub in results.group_by(["dataset", "metric"], maintain_order=True):
        sub = sub.filter(pl.col("value").is_not_nan()).sort("value")
        if sub.height == 0:
            continue
        fig, ax = plt.subplots(figsize=(4.2, 0.22 * sub.height + 1.0))
        y = np.arange(sub.height)
        vals = sub["value"].to_numpy()
        lo = sub["ci_low"].to_numpy()
        hi = sub["ci_high"].to_numpy()
        names = sub["method"].to_list()
        cols = [_pop_color(methods, n) for n in names]
        ax.hlines(y, np.nanmin(np.r_[lo, vals]) if np.isfinite(lo).any() else 0, vals, color="#DDDDDD", lw=0.8)
        err = np.vstack([vals - np.where(np.isfinite(lo), lo, vals), np.where(np.isfinite(hi), hi, vals) - vals])
        ax.errorbar(vals, y, xerr=err, fmt="none", ecolor="#777777", elinewidth=0.7, capsize=0)
        ax.scatter(vals, y, c=cols, s=[46 if _is_user(methods, n) else 26 for n in names],
                   marker="o", zorder=3, edgecolors="white", linewidths=0.4)
        leak = sub["leakage"].to_list() if "leakage" in sub.columns else [""] * sub.height
        labels = [_label(methods, n) + (" †" if lk else "") for n, lk in zip(names, leak)]
        ax.set_yticks(y, labels)
        for t, n in zip(ax.get_yticklabels(), names):
            if _is_user(methods, n):
                t.set_fontweight("bold")
        ax.set_xlabel(_metric_label(metric))
        ax.set_title(sub["dataset_label"][0] if "dataset_label" in sub.columns else ds, loc="left")
        if metric.startswith("enrichment"):
            ax.axvline(1, color="#AAAAAA", lw=0.6, ls="--")
        xgrid(ax)
        handles = [Patch(color=POPFREQ["Yes"], label="Yes"), Patch(color=POPFREQ["No"], label="No")]
        if any(_is_user(methods, n) for n in names):
            handles.append(Patch(color=USER, label="Your method"))
        ax.legend(handles=handles, title="Trained/tuned on\nhuman allele freq.", loc="center left",
                  bbox_to_anchor=(1.02, 0.5), fontsize=7, title_fontsize=7, frameon=False)
        if any(leak):
            ax.annotate("† possible label leakage (see leakage.tsv)", xy=(0, 0), xycoords="axes fraction",
                        xytext=(0, -34), textcoords="offset points", fontsize=6.5, color="#555555", va="top")
        name = f"bench_{ds}_{_safe(metric)}"
        out[name] = save(fig, outdir, name, formats)
    return out


def pct_of_best_heatmap(results: pl.DataFrame, methods: dict, metric: str, outdir: Path,
                        formats: list[str], name: str = "pct_of_best") -> list[Path]:
    """Methods x benchmarks, each cell the % of the best method in its column (Fig. 2a style)."""
    sub = results.filter(pl.col("metric") == metric)
    if sub.select("dataset").n_unique() < 2:
        return []
    sub = sub.with_columns((pl.col("value") / pl.col("value").max().over("dataset") * 100).alias("pct"))
    ds_order = sub.select("dataset", "dataset_label").unique(maintain_order=True)
    wide = sub.pivot(on="dataset", index="method", values="pct")
    order = (sub.group_by("method").agg(pl.col("pct").mean()).sort("pct", descending=True)["method"].to_list())
    wide = wide.join(pl.DataFrame({"method": order}).with_row_index("_o"), on="method").sort("_o")
    cols = [d for d in ds_order["dataset"].to_list() if d in wide.columns]
    mat = wide.select(cols).to_numpy().astype(float)
    fig, ax = plt.subplots(figsize=(0.55 * len(cols) + 2.2, 0.26 * len(order) + 1.2))
    cmap = LinearSegmentedColormap.from_list("gg", ["#F7FBFF", "#4292C6"])
    im = ax.imshow(mat, cmap=cmap, vmin=np.nanmin(mat), vmax=100, aspect="auto")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if np.isfinite(mat[i, j]):
                ax.text(j, i, f"{mat[i, j]:.0f}", ha="center", va="center", fontsize=7, color="#111111")
    labels = dict(zip(ds_order["dataset"], ds_order["dataset_label"]))
    ax.set_xticks(range(len(cols)), [labels[c] for c in cols], rotation=35, ha="right")
    names = wide["method"].to_list()
    ax.set_yticks(range(len(names)), [_label(methods, n) for n in names])
    for t, n in zip(ax.get_yticklabels(), names):
        if _is_user(methods, n):
            t.set_fontweight("bold")
    ax.set_xticks(np.arange(-0.5, len(cols)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(names)), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    ax.tick_params(which="minor", length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("% of best", fontsize=8)
    ax.set_title(_metric_label(metric), loc="left")
    return save(fig, outdir, name, formats)


def scatter_two(results: pl.DataFrame, methods: dict, x: tuple[str, str], y: tuple[str, str],
                outdir: Path, formats: list[str], name: str, xlabel: str | None = None,
                ylabel: str | None = None) -> list[Path]:
    """Performance on one benchmark against another (Fig. 2c style)."""
    a = results.filter((pl.col("dataset") == x[0]) & (pl.col("metric") == x[1])).select("method", pl.col("value")
                                                                                          .alias("x"))
    b = results.filter((pl.col("dataset") == y[0]) & (pl.col("metric") == y[1])).select("method", pl.col("value")
                                                                                          .alias("y"))
    d = a.join(b, on="method").drop_nulls()
    if d.height < 2:
        return []
    fig, ax = plt.subplots(figsize=(4.2, 3.8))
    names = d["method"].to_list()
    cols = [_pop_color(methods, n) for n in names]
    ax.scatter(d["x"], d["y"], c=cols, s=28, zorder=3)
    ax.axhline(1, color="#AAAAAA", lw=0.6, ls="--")
    ax.axvline(1, color="#AAAAAA", lw=0.6, ls="--")
    repel_labels(ax, d["x"].to_numpy(), d["y"].to_numpy(), [_label(methods, n) for n in names],
                 bold=[_is_user(methods, n) for n in names])
    ax.set_xlabel(xlabel or f"{_metric_label(x[1])} ({x[0]})")
    ax.set_ylabel(ylabel or f"{_metric_label(y[1])} ({y[0]})")
    ygrid(ax)
    return save(fig, outdir, name, formats)


def coverage_scatter(results: pl.DataFrame, methods: dict, dataset: str, metric: str, outdir: Path,
                     formats: list[str]) -> list[Path]:
    """Performance against benchmark coverage (Fig. 2d style)."""
    d = results.filter((pl.col("dataset") == dataset) & (pl.col("metric") == metric)).drop_nulls("value")
    if d.height < 2:
        return []
    cov = d["coverage"].to_numpy()
    cov = cov / np.nanmax(cov) * 100
    fig, ax = plt.subplots(figsize=(4.2, 3.8))
    names = d["method"].to_list()
    ax.scatter(cov, d["value"], c=[_pop_color(methods, n) for n in names], s=28, zorder=3)
    repel_labels(ax, cov, d["value"].to_numpy(), [_label(methods, n) for n in names],
                 bold=[_is_user(methods, n) for n in names])
    ax.set_xlabel("Benchmark coverage (% of best-covered method)")
    ax.set_ylabel(f"{_metric_label(metric)} ({d['dataset_label'][0]})")
    ygrid(ax)
    return save(fig, outdir, f"coverage_{dataset}_{_safe(metric)}", formats)


# ---------------------------------------------------------------- compare
def win_matrix(pairs: pl.DataFrame, ranking: pl.DataFrame, methods: dict, dataset: str, metric: str,
               outdir: Path, formats: list[str]) -> list[Path]:
    """Upper-triangle head-to-head matrix ordered by the Copeland ranking (Fig. 2b style)."""
    rk = ranking.filter((pl.col("dataset") == dataset) & (pl.col("metric") == metric)).sort(["rank", "method"])
    pr = pairs.filter((pl.col("dataset") == dataset) & (pl.col("metric") == metric))
    order = rk["method"].to_list()
    n = len(order)
    if n < 2:
        return []
    pos = {m: i for i, m in enumerate(order)}
    tier = np.full((n, n), "", dtype=object)
    for r in pr.iter_rows(named=True):
        a, b = r["method_a"], r["method_b"]
        if r["winner"] == "":
            continue
        win, lose = (a, b) if r["winner"] == "a" else (b, a)
        i, j = pos[win], pos[lose]
        p = r["p_value"]
        if p is None or not np.isfinite(p):
            t = "ns"
        else:
            t = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
        if i < j:
            tier[i, j] = t
        else:
            tier[j, i] = "ns" if t == "ns" else "rev"
    fig, ax = plt.subplots(figsize=(0.3 * n + 2.2, 0.3 * n + 1.6))
    for i in range(n):
        for j in range(i + 1, n):
            t = tier[i, j]
            if t == "":
                t = "ns"
            color = TIERS.get(t, "#F4CCCC")
            ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=color, edgecolor="white", lw=0.8))
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(n - 0.5, -0.5)
    labs = [_label(methods, m) for m in order]
    ax.set_xticks(range(n), labs, rotation=40, ha="right", fontsize=7.5)
    ax.set_yticks(range(n), labs, fontsize=7.5)
    for tl in (ax.get_xticklabels(), ax.get_yticklabels()):
        for t, m in zip(tl, order):
            if _is_user(methods, m):
                t.set_fontweight("bold")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    handles = [Patch(color=TIERS[k], label=TIER_LABELS[k]) for k in ("***", "**", "*", "ns")]
    ax.legend(handles=handles, title="Row outperforms column", loc="lower left", bbox_to_anchor=(0.0, 0.0),
              fontsize=7, title_fontsize=7)
    ax.set_title(f"{dataset} — {_metric_label(metric)}, head-to-head", loc="left")
    return save(fig, outdir, f"winmatrix_{dataset}_{_safe(metric)}", formats)


# -------------------------------------------------------------- decompose
def decompose_scatters(levels: pl.DataFrame, methods: dict, outdir: Path, formats: list[str]) -> dict:
    out = {}
    for ds, sub in levels.group_by("dataset", maintain_order=True):
        ds = ds[0]
        dl = sub["dataset_label"][0]
        fig, axes = plt.subplots(1, 2, figsize=(9, 4.0))
        for ax, (col, xlabel), letter in zip(axes, (("between_gene", "Between-gene enrichment (gene mean)"),
                                                    ("within_gene", "Within-gene enrichment")), "AB"):
            x = sub[col].to_numpy()
            y = sub["variant"].to_numpy()
            names = sub["method"].to_list()
            cols = [USER if _is_user(methods, n) else CLINICAL.get(methods[n].clinical_labels, CLINICAL["none"])
                    for n in names]
            ok = np.isfinite(x) & np.isfinite(y)
            if ok.sum() >= 3 and np.ptp(x[ok]) > 0 and np.ptp(y[ok]) > 0:
                k, c0 = np.polyfit(x[ok], y[ok], 1)
                xx = np.linspace(np.nanmin(x), np.nanmax(x), 10)
                ax.plot(xx, k * xx + c0, color="#BBBBBB", lw=0.9, zorder=1)
                r = np.corrcoef(x[ok], y[ok])[0, 1]
                ax.text(0.03, 0.96, f"Pearson r = {r:.3f}", transform=ax.transAxes, fontweight="bold",
                        va="top", fontsize=8)
            ax.scatter(x, y, c=cols, s=30, zorder=3)
            repel_labels(ax, x, y, [_label(methods, n) for n in names], bold=[_is_user(methods, n) for n in names])
            ax.set_xlabel(f"{xlabel} @ top 5%")
            ax.set_ylabel(f"{dl} variant enrichment @ top 5%")
            panel_letter(ax, letter)
            ygrid(ax)
        handles = [Patch(color=CLINICAL[k], label=CLINICAL_LABELS[k]) for k in CLINICAL]
        if any(_is_user(methods, n) for n in sub["method"].to_list()):
            handles.append(Patch(color=USER, label="Your method"))
        fig.legend(handles=handles, title="Training/tuning labels", loc="upper center", ncol=len(handles),
                   bbox_to_anchor=(0.5, 1.06))
        fig.tight_layout()
        name = f"decompose_levels_{ds}"
        out[name] = save(fig, outdir, name, formats)
    return out


def decompose_bars(partition: pl.DataFrame, methods: dict, outdir: Path, formats: list[str]) -> dict:
    out = {}
    for ds, sub in partition.group_by("dataset", maintain_order=True):
        ds = ds[0]
        fig, axes = plt.subplots(1, 2, figsize=(9, 0.26 * sub.height / 2 + 1.6))
        for ax, metric, letter in zip(axes, ("FPR", "TPR"), "CD"):
            d = sub.filter(pl.col("metric") == metric).sort("total")
            names = d["method"].to_list()
            y = np.arange(len(names))
            left = np.zeros(len(names))
            for cell in ("gene_only", "within_only", "both", "neither"):
                v = d[cell].to_numpy() * 100
                ax.barh(y, v, left=left, color=CELLS[cell], height=0.78, label=CELL_LABELS[cell])
                left += v
            ax.set_yticks(y, [_label(methods, n) for n in names])
            for t, n in zip(ax.get_yticklabels(), names):
                if _is_user(methods, n):
                    t.set_fontweight("bold")
            tot = left.copy()
            if tot.size >= 2 and np.sort(tot)[-1] > 2 * np.sort(tot)[-2]:
                # one bar (typically a heavily tied score selecting far more than 1 - q) would squash the rest
                xmax = np.sort(tot)[-2] * 1.25
                ax.set_xlim(0, xmax)
                for yi, v in zip(y, tot):
                    if v > xmax:
                        ax.text(xmax * 0.98, yi, f"{v:.1f}% ›", ha="right", va="center", fontsize=7, color="white",
                                fontweight="bold")
            what = "selected negatives" if metric == "FPR" else "selected positives"
            ax.set_xlabel(f"{metric} @ top 5% ({what}), %")
            panel_letter(ax, letter)
            xgrid(ax)
        h, lab = axes[0].get_legend_handles_labels()
        fig.legend(h, lab, title="Decomposition", loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.06))
        fig.tight_layout()
        name = f"decompose_partition_{ds}"
        out[name] = save(fig, outdir, name, formats)
    return out


def decompose_counts(partition: pl.DataFrame, methods: dict, outdir: Path, formats: list[str]) -> dict:
    """Numerator (selected variants by cell) and denominator (cohort scored) of FPR and TPR (ED Fig. 8 style)."""
    out = {}
    if "n_selected" not in partition.columns:
        return out
    for ds, sub in partition.group_by("dataset", maintain_order=True):
        ds = ds[0]
        nh = sub.filter(pl.col("metric") == "FPR").height
        fig, axes = plt.subplots(2, 2, figsize=(9, 0.5 * nh + 2.4))
        for col, (metric, what) in enumerate((("FPR", "benign/control"), ("TPR", "case"))):
            d = sub.filter(pl.col("metric") == metric).sort("n_selected" if metric == "FPR" else "total")
            names = d["method"].to_list()
            y = np.arange(len(names))
            ax = axes[0, col]
            left = np.zeros(len(names))
            for cell in ("gene_only", "within_only", "both", "neither"):
                v = d[f"n_{cell}"].to_numpy().astype(float)
                ax.barh(y, v, left=left, color=CELLS[cell], height=0.78, label=CELL_LABELS[cell])
                left += v
            for yi, x, r in zip(y, left, d["total"].to_numpy()):
                ax.text(x, yi, f" {100 * r:.1f}%", va="center", fontsize=6.5, color="#444444")
            ax.set_yticks(y, [_label(methods, n) for n in names])
            ax.set_xlabel(f"{what.capitalize()} variants selected at top 5%")
            panel_letter(ax, "ab"[col])
            xgrid(ax)
            ax = axes[1, col]
            ax.barh(y, d["n"].to_numpy(), color="#999999", height=0.78)
            ax.set_yticks(y, [_label(methods, n) for n in names])
            ax.set_xlabel(f"{what.capitalize()} variants scored (coverage)")
            panel_letter(ax, "cd"[col])
            xgrid(ax)
        h, lab = axes[0, 0].get_legend_handles_labels()
        fig.legend(h, lab, title="Decomposition", loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.04))
        fig.tight_layout()
        name = f"decompose_counts_{ds}"
        out[name] = save(fig, outdir, name, formats)
    return out


def depletion_partition_bars(ct: pl.DataFrame, methods: dict, outdir: Path, formats: list[str]) -> list[Path]:
    """Genome-wide depletion split into the four axis cells (Fig. 4b style)."""
    d = ct.sort("total")
    names = d["method"].to_list()
    fig, ax = plt.subplots(figsize=(5.0, 0.24 * len(names) + 1.4))
    y = np.arange(len(names))
    pos = np.zeros(len(names))
    neg = np.zeros(len(names))
    for cell in ("gene_only", "within_only", "both", "neither"):
        v = d[cell].to_numpy()
        left = np.where(v >= 0, pos, neg + v)
        ax.barh(y, np.abs(v), left=left, color=CELLS[cell], height=0.78, label=CELL_LABELS[cell])
        pos = np.where(v >= 0, pos + v, pos)
        neg = np.where(v < 0, neg + v, neg)
    tot = d["total"].to_numpy()
    ax.scatter(tot, y, marker="D", color="black", s=12, zorder=3)
    for yi, t, g in zip(y, tot, d["gene_only"].to_numpy()):
        ax.text(t, yi, f"  {100 * g / t:.0f}%", va="center", fontsize=6.5, color="#444444")
    ax.axvline(0, color="black", lw=0.5)
    ax.set_yticks(y, [_label(methods, n) for n in names])
    ax.set_xlabel("Genome-wide gnomAD O/E depletion (1 − relative O/E)")
    ax.legend(loc="lower right", title="Decomposition", fontsize=7)
    xgrid(ax)
    return save(fig, outdir, "depletion_partition", formats)


def wg_vs_gw(results: pl.DataFrame, methods: dict, outdir: Path, formats: list[str], dataset: str = "gnomad",
             q: float = 0.95) -> list[Path]:
    """Within-gene vs genome-wide depletion (Fig. 4a style)."""
    a = results.filter((pl.col("dataset") == dataset) & pl.col("metric").str.starts_with("depletion_wg"))
    b = results.filter((pl.col("dataset") == dataset) & pl.col("metric").str.starts_with("depletion@"))
    d = a.select("method", pl.col("value").alias("wg")).join(b.select("method", pl.col("value").alias("gw")),
                                                            on="method")
    if d.height < 2:
        return []
    fig, ax = plt.subplots(figsize=(4.4, 4.2))
    names = d["method"].to_list()
    lim = [min(d["wg"].min(), d["gw"].min()) - 0.03, max(d["wg"].max(), d["gw"].max()) + 0.03]
    ax.plot(lim, lim, ls="--", color="#BBBBBB", lw=0.8)
    ax.scatter(d["wg"], d["gw"], c=[_pop_color(methods, n) for n in names], s=30, zorder=3)
    repel_labels(ax, d["wg"].to_numpy(), d["gw"].to_numpy(), [_label(methods, n) for n in names],
                 bold=[_is_user(methods, n) for n in names])
    from scipy.stats import spearmanr

    rho = spearmanr(d["wg"], d["gw"]).statistic
    ax.text(0.03, 0.96, f"Spearman {rho:.2f}", transform=ax.transAxes, va="top", fontsize=8)
    ax.set_xlabel(f"gnomAD depletion, top {100 * (1 - q):g}% within gene")
    ax.set_ylabel(f"gnomAD depletion, top {100 * (1 - q):g}% genome-wide")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ygrid(ax)
    return save(fig, outdir, "depletion_wg_vs_gw", formats)


# ----------------------------------------------------------------- explain
def explain_heatmap(tracking: pl.DataFrame, methods: dict, features_meta: dict, outdir: Path,
                    formats: list[str]) -> list[Path]:
    wide = tracking.pivot(on="feature", index="method", values="tracking")
    feats = [c for c in wide.columns if c != "method"]
    names = wide["method"].to_list()
    mat = wide.select(feats).to_numpy().astype(float)
    fig, ax = plt.subplots(figsize=(0.5 * len(feats) + 2.5, 0.26 * len(names) + 1.6))
    cmap = LinearSegmentedColormap.from_list("gg", ["#FFFFFF", "#08519C"])
    im = ax.imshow(mat, cmap=cmap, vmin=0, vmax=np.nanmax(mat), aspect="auto")
    ax.set_xticks(range(len(feats)), [features_meta.get(f, {}).get("label", f) for f in feats], rotation=40,
                  ha="right")
    ax.set_yticks(range(len(names)), [_label(methods, n) for n in names])
    for t, n in zip(ax.get_yticklabels(), names):
        if _is_user(methods, n):
            t.set_fontweight("bold")
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("|within-gene Spearman| (mean over genes)", fontsize=7.5)
    ax.set_title("Feature tracking", loc="left")
    return save(fig, outdir, "explain_tracking_heatmap", formats)


def explain_tracking_vs_performance(tracking: pl.DataFrame, perf: pl.DataFrame, feature: str, methods: dict,
                                    outdir: Path, formats: list[str], ylabel: str) -> list[Path]:
    """Across methods: tracking of one feature vs performance (Fig. 4c style)."""
    d = tracking.filter(pl.col("feature") == feature).join(perf, on="method")
    if d.height < 3:
        return []
    fig, ax = plt.subplots(figsize=(4.4, 4.0))
    names = d["method"].to_list()
    ax.scatter(d["tracking"], d["value"], c=[USER if _is_user(methods, n) else "steelblue" for n in names],
               s=34, edgecolors="white", linewidths=0.4, zorder=3)
    repel_labels(ax, d["tracking"].to_numpy(), d["value"].to_numpy(), [_label(methods, n) for n in names],
                 bold=[_is_user(methods, n) for n in names])
    from scipy.stats import spearmanr

    ax.text(0.03, 0.96, f"Spearman {spearmanr(d['tracking'], d['value']).statistic:.2f}\n"
            f"Pearson {np.corrcoef(d['tracking'], d['value'])[0, 1]:.2f}", transform=ax.transAxes, va="top",
            fontsize=8)
    ax.set_xlabel(f"|Within-gene correlation of score with {feature}|")
    ax.set_ylabel(ylabel)
    ygrid(ax)
    return save(fig, outdir, f"explain_{feature}_vs_performance", formats)


def explain_utility(utility: pl.DataFrame, tracking: pl.DataFrame, user: list[str], features_meta: dict,
                    outdir: Path, formats: list[str], ycol: str = "utility",
                    ylabel: str = "Feature utility: gnomAD depletion, top 5% within gene",
                    name: str = "explain_utility") -> list[Path]:
    """Per feature: median tracking by the other methods (x) vs ``ycol``; your methods' tracking overlaid."""
    d = utility.filter(pl.col(ycol).is_not_null() & pl.col("median_tracking").is_not_null())
    if d.height < 2:
        return []
    fig, ax = plt.subplots(figsize=(4.8, 4.2))
    ax.scatter(d["median_tracking"], d[ycol], color="steelblue", s=34, zorder=3,
               label="Other methods (median)")
    labels = [features_meta.get(f, {}).get("label", f) for f in d["feature"].to_list()]
    for u in user:
        du = d.join(tracking.filter(pl.col("method") == u).select("feature", pl.col("tracking").alias("t_user")),
                    on="feature")
        ax.scatter(du["t_user"], du[ycol], color=USER, marker="x", s=30, zorder=4, label=u)
        for x0, x1, yv in zip(du["median_tracking"], du["t_user"], du[ycol]):
            ax.plot([x0, x1], [yv, yv], color="#999999", lw=0.5, zorder=2)
    repel_labels(ax, d["median_tracking"].to_numpy(), d[ycol].to_numpy(), labels)
    from scipy.stats import pearsonr

    if d.height >= 3:
        r = pearsonr(d["median_tracking"], d[ycol]).statistic
        ax.text(0.03, 0.96, f"Pearson {r:.2f}", transform=ax.transAxes, va="top", fontsize=8)
    ax.set_xlabel("Median |tracking| of the feature (within gene)")
    ax.set_ylabel(ylabel)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, fontsize=7, frameon=False)
    ygrid(ax)
    return save(fig, outdir, name, formats)


def utility_scatter(utility: pl.DataFrame, x: str, y: str, features_meta: dict, outdir: Path, formats: list[str],
                    name: str, xlabel: str, ylabel: str) -> list[Path]:
    """Utility of each feature on two targets (Fig. 4d style)."""
    d = utility.filter(pl.col(x).is_finite() & pl.col(y).is_finite())
    if d.height < 2:
        return []
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    ax.scatter(d[x], d[y], color="steelblue", s=30, zorder=3)
    repel_labels(ax, d[x].to_numpy(), d[y].to_numpy(),
                 [features_meta.get(f, {}).get("label", f) for f in d["feature"].to_list()])
    from scipy.stats import spearmanr

    if d.height >= 3:
        ax.text(0.03, 0.96, f"Spearman {spearmanr(d[x], d[y]).statistic:.2f}", transform=ax.transAxes, va="top",
                fontsize=8)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ygrid(ax)
    return save(fig, outdir, name, formats)


def shapley_bars(shap: pl.DataFrame, methods: dict, features_meta: dict, outdir: Path,
                 formats: list[str]) -> list[Path]:
    shap = shap.filter(pl.col("feature") != "crude")
    feats = [f for f in shap["feature"].unique(maintain_order=True).to_list() if f != "method_specific"]
    wide = shap.pivot(on="feature", index="method", values="value")
    wide = wide.with_columns(pl.sum_horizontal([c for c in wide.columns if c != "method"]).alias("_tot")).sort(
        "_tot")
    names = wide["method"].to_list()
    y = np.arange(len(names))
    fig, ax = plt.subplots(figsize=(6, 0.26 * len(names) + 1.6))
    cmap = plt.get_cmap("tab20")
    pos = np.zeros(len(names))
    neg = np.zeros(len(names))
    for k, f in enumerate(feats + ["method_specific"]):
        if f not in wide.columns:
            continue
        v = wide[f].fill_null(0).to_numpy()
        left = np.where(v >= 0, pos, neg + v)
        color = "#BBBBBB" if f == "method_specific" else cmap(k % 20)
        lab = "Method-specific" if f == "method_specific" else features_meta.get(f, {}).get("label", f)
        ax.barh(y, np.abs(v), left=left, color=color, height=0.78, label=lab)
        pos = np.where(v >= 0, pos + v, pos)
        neg = np.where(v < 0, neg + v, neg)
    ax.axvline(0, color="black", lw=0.5)
    ax.set_yticks(y, [_label(methods, n) for n in names])
    ax.set_xlabel("gnomAD depletion of the within-gene top 5%, Shapley attribution")
    ax.legend(loc="lower right", fontsize=6.5, ncol=2)
    xgrid(ax)
    return save(fig, outdir, "explain_shapley", formats)


# ------------------------------------------------------- coverage / ranks
def coverage_lollipop(results: pl.DataFrame, methods: dict, dataset: str, outdir: Path, formats: list[str],
                      name: str) -> list[Path]:
    """Cases and controls each method scores, as % of the best-covered method (Fig. 1d style)."""
    d = results.filter(pl.col("dataset") == dataset)
    if d.height == 0 or "n_pos" not in d.columns:
        return []
    d = (d.group_by("method").agg(pl.col("n_pos").max(), pl.col("n_neg").max())
         .with_columns((100 * pl.col("n_pos") / pl.col("n_pos").max()).alias("cases"),
                       (100 * pl.col("n_neg") / pl.col("n_neg").max()).alias("controls"))
         .sort("cases"))
    names = d["method"].to_list()
    y = np.arange(len(names))
    fig, ax = plt.subplots(figsize=(4.2, 0.22 * len(names) + 1.1))
    lo = np.minimum(d["cases"], d["controls"])
    hi = np.maximum(d["cases"], d["controls"])
    ax.hlines(y, lo, hi, color="#BBBBBB", lw=0.8)
    ax.scatter(d["cases"], y, color="#D55E00", s=22, zorder=3, label="Cases")
    ax.scatter(d["controls"], y, color="#0072B2", s=22, zorder=3, label="Controls")
    ax.set_yticks(y, [_label(methods, n) for n in names])
    _bold_user(ax.get_yticklabels(), names, methods)
    ax.set_xlabel("Variant-level coverage (% of best-covered method)")
    ax.legend(loc="lower right", fontsize=7)
    xgrid(ax)
    return save(fig, outdir, name, formats)


def rank_bootstrap(rb: pl.DataFrame, methods: dict, outdir: Path, formats: list[str], name: str) -> list[Path]:
    """Mean rank over datasets with its 95% interval over paired variant-level bootstraps (ED 4c style)."""
    stat = "mean" if "mean" in set(rb["dataset"]) else rb["dataset"][0]
    point = "boot_median" if "boot_median" in rb.columns else "rank"
    sub = rb.filter(pl.col("dataset") == stat).sort([point, "method"], descending=[True, True])
    names = sub["method"].to_list()
    y = np.arange(len(names))
    fig, ax = plt.subplots(figsize=(4.2, 0.22 * len(names) + 1.1))
    ax.hlines(y, sub["rank_lo"], sub["rank_hi"], color="#777777", lw=1.4)
    ax.scatter(sub[point], y, c=[_pop_color(methods, n) for n in names], s=26, zorder=3)
    ax.set_yticks(y, [_label(methods, n) for n in names])
    _bold_user(ax.get_yticklabels(), names, methods)
    ax.invert_xaxis()
    ax.set_xlabel(f"{stat.capitalize()} rank across {int(sub['n_datasets'][0])} datasets (95% bootstrap CI)")
    ax.set_title(_metric_label(sub["metric"][0]), loc="left")
    xgrid(ax)
    return save(fig, outdir, name, formats)


def rank_range(rs: pl.DataFrame, methods: dict, outdir: Path, formats: list[str], name: str) -> list[Path]:
    """Best / median / worst rank of each method over the multiverse of choices (Fig. 1c style)."""
    d = rs.sort(["median", "best"], descending=True)
    names = d["method"].to_list()
    y = np.arange(len(names))
    fig, ax = plt.subplots(figsize=(4.4, 0.24 * len(names) + 1.2))
    ax.hlines(y, d["best"], d["worst"], color="#9E9E9E", lw=2.2, zorder=1)
    ax.scatter(d["best"], y, color="#D62728", s=18, zorder=3, label="Best")
    ax.scatter(d["median"], y, color="black", s=18, zorder=4, label="Median")
    ax.scatter(d["worst"], y, color="#1F77B4", s=18, zorder=3, label="Worst")
    ax.set_yticks(y, [_label(methods, n) for n in names])
    _bold_user(ax.get_yticklabels(), names, methods)
    ax.invert_xaxis()
    ax.set_xlabel(f"Rank across {int(d['n_combos'].max())} analysis choices (1 = best)")
    ax.legend(loc="lower left", fontsize=7, ncol=3, bbox_to_anchor=(0, 1.0))
    xgrid(ax)
    return save(fig, outdir, name, formats)


def axis_sensitivity(sens: pl.DataFrame, outdir: Path, formats: list[str], name: str) -> list[Path]:
    """Ranking change when one analysis choice varies and the others are fixed (ED 1c style)."""
    d = sens.drop_nulls("mean_d").sort("mean_d")
    y = np.arange(d.height)
    fig, ax = plt.subplots(figsize=(4.2, 0.45 * d.height + 1.0))
    ax.barh(y, d["mean_d"], xerr=d["se_d"].fill_null(0).fill_nan(0), color="#4292C6", height=0.6,
            error_kw=dict(ecolor="#555555", lw=0.7))
    for yi, v, w in zip(y, d["mean_d"], d["winner_change_rate"]):
        ax.text(v, yi + 0.34, f"  winner changes {100 * w:.0f}%", va="center", fontsize=7, color="#444444")
    ax.set_yticks(y, d["label"].to_list())
    ax.set_xlabel("Ranking change, 1 − Kendall τ_b (mean ± s.e.)")
    xgrid(ax)
    return save(fig, outdir, name, formats)


def pcoa_biplot(combos: pl.DataFrame, mvec: pl.DataFrame, axes: pl.DataFrame, methods: dict, outdir: Path,
                formats: list[str], name: str) -> list[Path]:
    """Analysis choices embedded by their method rankings, with method directions (ED 1b / ED 9a style)."""
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    colour_by = ("dataset_label" if "dataset_label" in combos.columns else "dataset") \
        if combos.select("dataset").n_unique() > 1 else "metric"
    levels = combos[colour_by].unique(maintain_order=True).to_list()
    cmap = plt.get_cmap("tab10")
    for k, lev in enumerate(levels):
        s = combos.filter(pl.col(colour_by) == lev)
        ax.scatter(s["pc1"], s["pc2"], s=22, color=cmap(k % 10), label=lev, alpha=0.85, zorder=3)
    r = max(np.abs(combos["pc1"]).max(), np.abs(combos["pc2"]).max()) or 1
    for row in mvec.iter_rows(named=True):
        ax.annotate("", xy=(row["pc1"] * r, row["pc2"] * r), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="->", color=USER if _is_user(methods, row["method"]) else "#888888",
                                    lw=0.6))
    repel_labels(ax, (mvec["pc1"] * r).to_numpy(), (mvec["pc2"] * r).to_numpy(),
                 [_label(methods, n) for n in mvec["method"]], fontsize=6.5,
                 bold=[_is_user(methods, n) for n in mvec["method"]])
    ve = dict(zip(axes["axis"], axes["var_explained"]))
    ax.set_xlabel(f"PCo1 ({100 * ve.get('pc1', np.nan):.0f}%)")
    ax.set_ylabel(f"PCo2 ({100 * ve.get('pc2', np.nan):.0f}%)")
    ax.axhline(0, color="#DDDDDD", lw=0.5)
    ax.axvline(0, color="#DDDDDD", lw=0.5)
    ax.legend(title="Dataset" if colour_by != "metric" else "Metric", loc="center left", bbox_to_anchor=(1.02, 0.5),
              fontsize=7)
    return save(fig, outdir, name, formats)


def lomo_bars(lomo: pl.DataFrame, methods: dict, outdir: Path, formats: list[str], name: str) -> list[Path]:
    """Each method alone vs the model without it, against the complete model (Fig. 5d style)."""
    d = lomo.sort("alone")
    names = d["method"].to_list()
    y = np.arange(len(names))
    fig, ax = plt.subplots(figsize=(4.6, 0.24 * len(names) + 1.3))
    ax.axvspan(d["complete_lo"][0], d["complete_hi"][0], color="#DDDDDD", zorder=0)
    ax.axvline(d["complete"][0], color="#555555", ls="--", lw=0.8, zorder=1)
    ax.hlines(y, d["alone"], d["without"], color="#CCCCCC", lw=0.8, zorder=1)
    ax.scatter(d["alone"], y, color="#2C7BB6", s=24, zorder=3, label="Method alone")
    ax.scatter(d["without"], y, color="#E1A730", s=24, zorder=3, label="Features + other methods")
    ax.set_yticks(y, [_label(methods, n) for n in names])
    _bold_user(ax.get_yticklabels(), names, methods)
    ax.set_xlabel("gnomAD depletion, top 5% within gene")
    ax.legend(loc="lower right", fontsize=7)
    xgrid(ax)
    return save(fig, outdir, name, formats)


# ------------------------------------------------------------------ utils
def _bold_user(ticklabels, names, methods) -> None:
    for t, n in zip(ticklabels, names):
        if _is_user(methods, n):
            t.set_fontweight("bold")


def _metric_label(metric: str) -> str:
    name, _, p = metric.partition("@")
    if name == "enrichment":
        return f"Enrichment @ top {100 * (1 - float(p)):g}%"
    if name == "rate_ratio":
        return f"Rate ratio @ top {100 * (1 - float(p)):g}%"
    if name == "spearman_macro":
        return "Mean |Spearman ρ| per group"
    if name == "depletion":
        return f"Depletion, top {100 * (1 - float(p)):g}% genome-wide"
    if name == "depletion_wg":
        return f"Depletion, top {100 * (1 - float(p)):g}% within gene"
    if name == "pauc":
        return f"Partial AUROC (FPR ≤ {p})"
    return {"auroc": "AUROC", "auprc": "AUPRC", "spearman": "Spearman ρ"}.get(name, metric)


def _safe(s: str) -> str:
    return s.replace("@", "_").replace(".", "p").replace("/", "_")

