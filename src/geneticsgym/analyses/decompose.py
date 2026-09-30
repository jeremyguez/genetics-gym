"""``decompose``: how much of a method's signal is between genes vs within genes.

For each method, at the genome-wide top-q operating point:

* variant-level enrichment: the raw score, ``score >= cutoff``
* between-gene enrichment:  the gene mean score, ``gene_mean >= gene-mean cutoff``
* within-gene enrichment:   the within-gene percentile, ``percentile >= q``

and an exact four-way partition of the selected variants (the TPR and FPR at the
top-q cutoff) by whether the variant also sits in a top-q gene (between axis)
and/or in the top-q of its own gene (within axis):
between-gene only, within-gene only, both, and neither ("interaction").
For count benchmarks the depletion itself is split additively over the same cells.
"""

from __future__ import annotations

import math

import numpy as np
import polars as pl

from geneticsgym.analyses import population
from geneticsgym.analyses.common import Result, leakage_table, text_table
from geneticsgym.data.bundle import Bundle
from geneticsgym.datasets.registry import Dataset
from geneticsgym.engine.cutoffs import CutoffResolver
from geneticsgym.engine.frame import arrays, build_frame, inner_frame
from geneticsgym.log import info, warn
from geneticsgym.methods.aligned import MethodData
from geneticsgym.metrics import binary
from geneticsgym.metrics.depletion import PCT_TOL, in_top_percentile

CELLS = ("gene_only", "within_only", "both", "neither")


def run(mdatas: list[MethodData], datasets: list[Dataset], bundle: Bundle, q: float = 0.95,
        merge: str = "outer") -> Result:
    res = Result(kind="decompose", params={"methods": [m.name for m in mdatas],
                                           "datasets": [d.name for d in datasets], "q": q, "merge": merge})
    usable = []
    for md in mdatas:
        if md.has_gene_stats:
            usable.append(md)
        else:
            warn(f"{md.name}: no gene assignment (add an `ensg` column or install the full bundle); skipped.")
    resolver = CutoffResolver(usable, bundle)
    levels, parts, counts = [], [], []
    for ds in datasets:
        info(f"decompose: {ds.label} (q={q}, merge={merge})")
        if ds.kind == "counts" and ds.is_builtin:
            counts += population.decompose_rows(ds, usable, q, bundle, merge)
            continue
        if ds.kind != "binary":
            warn(f"{ds.label}: decomposition is defined for binary and count benchmarks; skipped.")
            continue
        df = inner_frame(ds, usable, bundle, [md.name for md in usable], need_gene=True) if merge == "inner" \
            else build_frame(ds, usable, bundle, need_gene=True)
        y_all = df["y"].to_numpy().astype(bool)
        for md in usable:
            s_all, g_all, w_all = (arrays(df, md.name, k) for k in ("s", "g", "w"))
            ok = np.isfinite(s_all) & np.isfinite(g_all) & np.isfinite(w_all)
            y, s, g, w = y_all[ok], s_all[ok], g_all[ok], w_all[ok]
            if y.sum() == 0 or (~y).sum() == 0:
                continue
            cut_s = resolver.inner(md.name, q, [m.name for m in usable]) if merge == "inner" \
                else resolver.outer(md.name, q)
            cut_g = md.cutoff(q, "g")
            sel, in_g, in_w = s >= cut_s, g >= cut_g, in_top_percentile(w, q)
            row = {"dataset": ds.name, "dataset_label": ds.label, "method": md.name, "label": md.method.label,
                   "n_pos": int(y.sum()), "n_neg": int((~y).sum())}
            # outer: each level on the rows where its own score exists (as in the manuscript), so an
            # unscored variant still counts at the gene level when its gene has a mean
            for level, v, cut in (("variant", s_all, cut_s), ("between_gene", g_all, cut_g),
                                  ("within_gene", w_all, q - PCT_TOL)):
                has = np.isfinite(v) if merge == "outer" else ok
                c = binary.contingency(y_all[has], v[has] >= cut)
                lo, hi = binary.enrichment_ci(c)
                row.update({level: binary.enrichment_value(c), f"{level}_ci_low": lo, f"{level}_ci_high": hi})
            levels.append(row)
            for metric, cls in (("TPR", y), ("FPR", ~y)):
                n = int(cls.sum())
                pr = {"dataset": ds.name, "dataset_label": ds.label, "method": md.name,
                      "label": md.method.label, "metric": metric,
                      "total": float((sel & cls).sum() / n), "n": n, "n_selected": int((sel & cls).sum())}
                cells = {"both": in_g & in_w, "gene_only": in_g & ~in_w, "within_only": ~in_g & in_w,
                         "neither": ~in_g & ~in_w}
                for cname, cm in cells.items():
                    pr[cname] = float((sel & cls & cm).sum() / n)
                    pr[f"n_{cname}"] = int((sel & cls & cm).sum())
                parts.append(pr)
    resolver.release()
    lv = pl.DataFrame(levels, infer_schema_length=None)
    pt = pl.DataFrame(parts, infer_schema_length=None)
    ct = pl.DataFrame(counts, infer_schema_length=None)
    if lv.height:
        res.tables["levels"] = lv
        res.tables["partition"] = pt
    if ct.height:
        res.tables["depletion_partition"] = ct
    res.tables["leakage"] = leakage_table([md.method for md in usable], datasets)
    res.summary = summarize(lv, pt, ct)
    return res


def between_share(pt: pl.DataFrame) -> pl.DataFrame:
    """Share of true positives selected through the between-gene axis only."""
    return (pt.filter(pl.col("metric") == "TPR")
            .with_columns((pl.col("gene_only") / pl.col("total")).alias("between_only_share"),
                          ((pl.col("gene_only") + pl.col("both")) / pl.col("total")).alias("between_any_share"))
            .select("dataset", "method", "label", "total", "between_only_share", "between_any_share"))


def pearson(x: np.ndarray, y: np.ndarray) -> float:
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3 or np.ptp(x[ok]) == 0 or np.ptp(y[ok]) == 0:
        return math.nan
    return float(np.corrcoef(x[ok], y[ok])[0, 1])


def summarize(lv: pl.DataFrame, pt: pl.DataFrame, ct: pl.DataFrame) -> str:
    lines = []
    if lv.height:
        for ds, sub in lv.group_by("dataset_label", maintain_order=True):
            ds = ds[0]
            share = between_share(pt.filter(pl.col("dataset_label") == ds))
            tab = sub.join(share.select("method", "between_only_share"), on="method", how="left").sort(
                "variant", descending=True).select(
                pl.col("label").alias("method"), "variant", "between_gene", "within_gene",
                (pl.col("between_only_share") * 100).round(0).alias("TP_between_only_%"))
            r_b = pearson(sub["variant"].to_numpy(), sub["between_gene"].to_numpy())
            r_w = pearson(sub["variant"].to_numpy(), sub["within_gene"].to_numpy())
            lines.append(f"\n== {ds}: enrichment by level (Pearson r with variant level: "
                         f"between {r_b:.2f}, within {r_w:.2f})")
            lines.append(text_table(tab))
    if ct.height:
        for ds, sub in ct.group_by("dataset", maintain_order=True):
            tab = sub.sort("total", descending=True).select(
                pl.col("label").alias("method"), pl.col("total").alias("depletion_gw"), "within_gene",
                "gene_only", "within_only", "both", "neither",
                (pl.col("gene_only") / pl.col("total") * 100).round(0).alias("between_only_%"))
            lines.append(f"\n== {ds[0]}: depletion of the genome-wide top set, split by axis")
            lines.append(text_table(tab))
    return "\n".join(lines) if lines else "No results."
