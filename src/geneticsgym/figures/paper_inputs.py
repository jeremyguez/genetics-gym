"""Input tables of the manuscript's figure scripts, written from the tables of ``ggym paper``.

One builder per figure writes, into the script's ``data/`` folder, the files it reads, with the
columns, labels and row order of the tables the manuscript was drawn from.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import polars as pl

from geneticsgym.metadata import current_methods_table

DATASET_LABEL = {"dd": "DDD", "asd": "ASD", "chd": "CHD", "asc": "ASC", "clinvar": "ClinVar", "schema": "SCHEMA",
                 "epi25": "Epi25", "genebass": "Genebass", "fine_mapped": "Fine-mapped GWAS", "gnomad_chr20": "gnomAD"}
DATASET_ORDER = {d: i for i, d in enumerate(DATASET_LABEL, 1)}
MULTIVERSE_LABEL = {**DATASET_LABEL, "genebass": "genebass", "fine_mapped": "fine-mapped",
                    "gnomad_chr20": "gnomAD (chr20)"}
GRID_ORDER = {"dd": 0, "asd": 1, "chd": 2, "asc": 3, "clinvar": 4, "schema": 5, "epi25": 6, "genebass": 7,
              "fine_mapped": 8, "gnomad_chr20": 9}
# benchmark panels in the style of the preprint: dataset -> (title, metric, y axis)
BENCH_PANELS = {"dd": ("DDD", "enrichment@0.95", "Enrichment"),
                "clinvar_balanced": ("ClinVar (balanced), within gene", "enrichment_wg@0.95",
                                     "Within-gene enrichment"),
                "schema": ("SCHEMA", "enrichment@0.95", "Enrichment"),
                "fine_mapped": ("Fine-mapped GWAS", "enrichment@0.95", "Enrichment"),
                "asd": ("ASD", "enrichment@0.95", "Enrichment"),
                "chd": ("CHD", "enrichment@0.95", "Enrichment"),
                "asc": ("ASC", "enrichment@0.95", "Enrichment"),
                "epi25": ("Epi25", "enrichment@0.95", "Enrichment"),
                "clinvar": ("ClinVar", "enrichment@0.95", "Enrichment"),
                "genebass": ("Genebass", "enrichment@0.95", "Enrichment"),
                "gnomad_chr20": ("gnomAD (chr20)", "enrichment@0.95", "Enrichment"),
                "dd_oe": ("DDD (observed / expected)", "oe@0.95", "Relative observed / expected")}
# fig2 step holding a benchmark when it is not the merge's own step ({merge} filled in)
BENCH_STEP = {"clinvar_balanced": "balanced_wg_{merge}"}
FIG2_BENCHMARKS = ["dd", "schema", "clinvar", "clinvar_balanced", "fine_mapped"]
# Fig. 2f: datasets of the publication-year-adjusted comparison, with their type
YEAR_TEST_DATASETS = {"dd": "De novo", "asd": "De novo", "chd": "De novo", "asc": "Case–control",
                      "schema": "Case–control", "epi25": "Case–control", "clinvar": "Clinical",
                      "clinvar_balanced": "Clinical", "genebass": "Common variants",
                      "fine_mapped": "Common variants"}
# phyloP's score version (Zoonomia, 2023) postdates the method by far: left out of the year-adjusted comparison
YEAR_TEST_EXCLUDE = {"phylop"}
# MisFit-D learns from allele counts within genes only (gene-level selection is MisFit-S's): hard to place in either
# group of Fig. 2f, so left out of its test
FIG2F_EXCLUDE = YEAR_TEST_EXCLUDE | {"MisFit_D"}
ED5_BENCHMARKS = ["asd", "chd", "asc", "epi25", "genebass", "dd_oe"]
TRACKING_NAME = {"AM": "AM_score", "cadd": "cadd_score", "cpt": "cpt_score", "esm1b": "esm1b", "ESM_1v": "ESM_1v",
                 "EVE": "EVE", "gmvp": "gmvp_score", "gpn_msa": "gpn_msa_score", "mcap": "mcap_score",
                 "MisFit_D": "MisFit_D_score", "MisFit_S": "MisFit_S_score", "mpc": "mpc_score", "phylop": "phylop",
                 "polyphen": "polyphen_score", "popEVE": "popEVE", "PAI3D": "score_PAI3D", "sift": "sift_score"}
# feature names as spelled in the manuscript's tracking table (they are the figure's labels)
TRACKING_FEATURES = ["Aromatic", "Charged", "Nonpolar_Neutral", "Polar_Neutral", "SUMOylation", "acetylation",
                     "af2bind_pocket", "all_uniprot_sites", "chain", "compositional_bias", "cross_link",
                     "delta_hydropathy", "delta_molar_mass", "disulfide_bond", "domain", "druggability_score",
                     "foldx_ddg", "glycosylation", "hydropathy", "intra_chain_hydrogen_bond",
                     "intra_chain_nonbonded_interaction", "intra_chain_salt_bridge", "intramembrane", "lipidation",
                     "methylation", "mobidb_score", "molar_mass", "motif",
                     "peptide", "phosphorylation", "plddt", "propeptide", "region", "repeat", "rsasa", "signal",
                     "ss_helix", "ss_loop_coil", "ss_undefined", "topological_domain", "transit_peptide",
                     "transmembrane", "ubiquitination", "zinc_finger"]
SHAPLEY_FEATURES = ["rsasa", "foldx_ddg", "plddt", "delta_hydropathy", "delta_molar_mass", "hydropathy",
                    "molar_mass", "phylop"]
ALONE_FEATURES = ["rsasa", "foldx_ddg", "plddt", "delta_hydropathy", "delta_molar_mass"]
HOUSE = ["featmodel", "featmodel10", "vsmmodel", "featmodel_vsm"]
# the order in which the manuscript's pipeline listed the methods (row order of its per-method tables)
PIPELINE = ["AlphaMissense", "ESM-1v", "ESM-1b", "EVE", "popEVE", "CPT", "GPN-MSA", "MisFit-D", "MisFit-S", "gMVP",
            "M-CAP", "PrimateAI-3D", "CADD", "MPC", "PolyPhen-2", "SIFT", "phyloP", "REVEL"]


def _pipeline(df: pl.DataFrame, col: str = "model") -> pl.DataFrame:
    rank = {m: i for i, m in enumerate(PIPELINE)}
    return df.sort(pl.col(col).replace_strict(rank, default=len(rank), return_dtype=pl.Int64), maintain_order=True)


def _q(root: Path) -> str:
    """Quantile of the run's top-of-the-ranking metrics, as spelled in their names (``0.95``)."""
    meta = root / "paper.json"
    return f"{json.loads(meta.read_text()).get('q', 0.95) if meta.exists() else 0.95:g}"


def _at(root: Path, metric: str) -> str:
    """``enrichment@0.95`` -> the same metric at the run's quantile."""
    return metric.replace("@0.95", f"@{_q(root)}")


def _t(root: Path, panel: str, step: str, table: str) -> pl.DataFrame:
    return pl.read_csv(root / panel / step / f"{table}.tsv", separator="\t", infer_schema_length=None,
                       null_values=["", "NA", "NaN"])


def _w(df: pl.DataFrame, data: Path, name: str) -> None:
    df.write_csv(data / name, separator="\t", null_value="NA")


def _r_order(col: str) -> pl.Expr:
    """Alphabetical order of R's order() in an English locale: case and punctuation ignored first."""
    return pl.col(col).str.to_lowercase().str.replace_all(r"[^a-z0-9]", "")


def _metric_value(res: pl.DataFrame, dataset: str, metric: str) -> pl.DataFrame:
    return res.filter((pl.col("dataset") == dataset) & (pl.col("metric") == metric))


# ------------------------------------------------------------------------------------------------ helpers
def _winmatrix(pairs: pl.DataFrame, ranking: pl.DataFrame, dataset: str, labels: dict) -> pl.DataFrame:
    """Upper-triangle win matrix: row = better-ranked method, tier of its win (blank: upset or tie)."""
    r = ranking.filter(pl.col("dataset") == dataset).sort("rank", maintain_order=True)
    idx = {m: i for i, m in enumerate(r["method"])}
    rows = []
    for p in pairs.filter(pl.col("dataset") == dataset).iter_rows(named=True):
        a, b = p["method_a"], p["method_b"]
        better, worse = (a, b) if idx[a] <= idx[b] else (b, a)
        w = a if p["winner"] == "a" else b if p["winner"] == "b" else None
        pv = p["p_value"]
        tier = (("***" if pv < 0.001 else "**" if pv < 0.01 else "*") if p["significant"] else "ns") \
            if w == better else ""
        rows.append({"row_label": labels[better], "row_rank": idx[better] + 1, "col_label": labels[worse],
                     "col_rank": idx[worse] + 1, "tier": tier})
    # pairs in the manuscript's order (method_a before method_b in its pipeline): tiles are drawn in this order
    pos = {m: i for i, m in enumerate(PIPELINE)}
    key = [min(pos.get(r["row_label"], 99), pos.get(r["col_label"], 99)) * 100
           + max(pos.get(r["row_label"], 99), pos.get(r["col_label"], 99)) for r in rows]
    return pl.DataFrame([r for _, r in sorted(zip(key, rows), key=lambda t: t[0])])


def _popfreq(root: Path, panel: str, step: str) -> set[str]:
    """Labels of the methods that incorporate genome-wide population constraint."""
    m = current_methods_table(_t(root, panel, step, "methods"))
    return set(m.filter(pl.col("gene_constraint"))["label"])


def _labels(root: Path, panel: str = "fig2", step: str = "enrichment") -> dict[str, str]:
    """Method id -> label, from the methods table of a step the figure reads."""
    m = _t(root, panel, step, "methods")
    return dict(zip(m["name"], m["label"]))


def _clinical(root: Path, panel: str, step: str) -> dict[str, str]:
    m = _t(root, panel, step, "methods")
    return dict(zip(m["label"], m["clinical_labels"]))


def _levels(levels: pl.DataFrame, dataset: str, clinical: dict) -> pl.DataFrame:
    return (levels.filter(pl.col("dataset") == dataset)
            .select(pl.col("label").alias("model"), "variant", pl.col("between_gene").alias("gene_mean"),
                    "within_gene", pl.col("label").replace_strict(clinical, default="none").alias("clinvar_training"))
            .pipe(_pipeline))


def _partition_fractions(part: pl.DataFrame, dataset: str) -> pl.DataFrame:
    return (part.filter(pl.col("dataset") == dataset)
            .select(pl.col("label").alias("model"), "metric", "total", "both", "gene_only", "within_only", "neither"))


def _coverage_metrics(res: pl.DataFrame, dataset: str, metric: str) -> pl.DataFrame:
    """Rows of the manuscript's metrics.tsv the coverage panels read (scored cases and controls per method)."""
    return (res.filter((pl.col("dataset") == dataset) & (pl.col("metric") == metric))
            .select(pl.lit(f"is_pos_{dataset}").alias("eval"), pl.col("method").alias("score"),
                    pl.lit("auc").alias("stat"), pl.col("n_pos").cast(pl.Float64), pl.col("n_neg").cast(pl.Float64)))


def _ranks_long(ranks: pl.DataFrame, combos: pl.DataFrame, labels: dict) -> pl.DataFrame:
    c = combos.select("combo", "pass_nan", "pass_sig")
    d = (ranks.join(c, on="combo")
         .with_columns(pl.col("method").replace_strict(labels).alias("method"),
                       pl.col("dataset").replace_strict(MULTIVERSE_LABEL).alias("benchmark"),
                       pl.col("merge").alias("mode"),
                       pl.col("metric").str.replace("^auroc$", "auc")))
    d = d.with_columns(pl.concat_str(["benchmark", "mode", "metric"], separator=" | ").alias("combo"))
    return d.select("method", "benchmark", "mode", "metric", "combo", "rank", "value", "pass_nan", "pass_sig") \
        .sort("mode", "benchmark", "metric", "rank", maintain_order=True)


def _benchmarks(root: Path, data: Path, steps: dict[str, str], datasets: list[str]) -> None:
    """Tables of benchmark_panels.R: ``steps`` maps a merge to the fig2 step holding it; the methods are ordered by
    their DDD enrichment in the first."""
    parts = []
    for merge, step in steps.items():
        for ds in datasets:
            res = _t(root, "fig2", BENCH_STEP.get(ds, step).format(merge=merge), "results")
            parts.append(res.filter((pl.col("dataset") == ds) & (pl.col("metric") == _at(root, BENCH_PANELS[ds][1])))
                         .select(pl.lit(merge).alias("merge"), "dataset", "method", "label", "value", "ci_low",
                                 "ci_high"))
    tab = pl.concat(parts)
    first = next(iter(steps))
    ddd = _metric_value(_t(root, "fig2", steps[first], "results"), "dd", _at(root, BENCH_PANELS["dd"][1]))
    _w(tab, data, "benchmarks.tsv")
    _w(pl.DataFrame({"dataset": datasets, "title": [BENCH_PANELS[d][0] for d in datasets],
                     "ylab": [BENCH_PANELS[d][2] for d in datasets]}), data, "panels.tsv")
    _w(ddd.sort("value", descending=True).select("label"), data, "method_order.tsv")


def _shapley_csv(root: Path) -> pl.DataFrame:
    s = _t(root, "fig4", "shapley", "shapley")
    wide = s.pivot(on="feature", index="method", values="value")
    return wide.select(pl.lit("insample").alias("mode"), pl.lit("predicted").alias("estimand"),
                       pl.col("method").alias("vsm"), pl.lit("wg").alias("selection"), "crude",
                       pl.col("method_specific").alias("specific"),
                       *[pl.col(f).alias(f"share_{f}") for f in SHAPLEY_FEATURES if f in wide.columns])


def _gnomad_wg(root: Path) -> pl.DataFrame:
    p = _t(root, "fig4", "features", "performance")
    return p.select(pl.col("method").alias("score"), pl.col("depletion_wg").alias("depletion"))


# ------------------------------------------------------------------------------------------------ figures
def fig1(root: Path, data: Path) -> None:
    labels = _labels(root, "fig1", "multiverse")
    rs = _t(root, "fig1", "multiverse", "rank_summary")
    _w(rs.select(pl.col("method").replace_strict(labels), pl.col("best").alias("best_rank"),
                 pl.col("worst").alias("worst_rank"), pl.col("median").alias("median_rank"),
                 pl.col("mean").round(2).alias("mean_rank"), "n_combos").sort("median_rank", "best_rank"),
       data, "multiverse_ranks_summary_h2h_sig_no_gnomad.tsv")
    _w(_t(root, "ed3", "ascertainment", "gene_baselines"), data, "gene_baselines.tsv")


def year_adjusted_effect(value: np.ndarray, group: np.ndarray, year: np.ndarray, n_perm: int = 100_000,
                         seed: int = 0) -> dict:
    """Ranks gained by ``group`` (rank 1 = lowest value), adjusted for the rank of ``year``: the group's
    coefficient in the OLS of the ranks on (group, year rank), its 95% CI, and a two-sided Freedman-Lane P value
    (residuals of the ranks ~ year rank permuted ``n_perm`` times)."""
    from scipy.stats import rankdata, t as student

    r = rankdata(value)
    X = np.column_stack([np.ones_like(r), group.astype(float), rankdata(year)])
    n, k = X.shape
    xtx_inv = np.linalg.inv(X.T @ X)

    def coef_t(Y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        beta = xtx_inv @ X.T @ Y
        s2 = ((Y - X @ beta) ** 2).sum(0) / (n - k)
        return beta[1], beta[1] / np.sqrt(s2 * xtx_inv[1, 1])

    b, t_obs = coef_t(r[:, None])
    se = b[0] / t_obs[0]
    Z = X[:, [0, 2]]
    fit = Z @ np.linalg.lstsq(Z, r, rcond=None)[0]
    rng = np.random.default_rng(seed)
    resid = r - fit
    t_null = np.concatenate([coef_t(fit[:, None] + rng.permuted(np.tile(resid[:, None], (1, m)), axis=0))[1]
                             for m in np.diff(np.r_[0:n_perm:10_000, n_perm])])
    half = student.ppf(0.975, n - k) * se
    return {"effect": float(b[0]), "ci_low": float(b[0] - half), "ci_high": float(b[0] + half),
            "p_value": float((np.sum(np.abs(t_null) >= abs(t_obs[0])) + 1) / (n_perm + 1)), "n_methods": n}


def fig2(root: Path, data: Path) -> None:
    _benchmarks(root, data, {"outer": "benchmarks_outer"}, FIG2_BENCHMARKS)
    meta = current_methods_table(_t(root, "fig2", "benchmarks_outer", "methods")) \
        .filter(~pl.col("name").is_in(FIG2F_EXCLUDE))
    rows = []
    for ds, kind in YEAR_TEST_DATASETS.items():
        step = BENCH_STEP.get(ds, "benchmarks_{merge}").format(merge="outer")
        metric = _at(root, BENCH_PANELS[ds][1])
        t = (_metric_value(_t(root, "fig2", step, "results"), ds, metric).select("method", "value")
             .join(meta.select(pl.col("name").alias("method"), "gene_constraint", "year"), on="method")
             .drop_nulls().filter(pl.col("value").is_not_nan()))
        e = year_adjusted_effect(t["value"].to_numpy(), t["gene_constraint"].to_numpy(), t["year"].to_numpy())
        title = {"clinvar_balanced": "Bal. ClinVar", "fine_mapped": "FM GWAS"}.get(ds) or DATASET_LABEL[ds]
        rows.append({"dataset": ds, "title": title, "type": kind, **e})
    _w(pl.DataFrame(rows), data, "panelF_popfreq_year.tsv")


def fig3(root: Path, data: Path) -> None:
    clinical = _clinical(root, "fig3", "ddd")
    _w(_levels(_t(root, "fig3", "ddd", "levels"), "dd", clinical), data, "enrich_levels_cd.tsv")
    _w(_partition_fractions(_t(root, "fig3", "ddd", "partition"), "dd"), data, "fpr_exact_gw_decomp.tsv")
    _w(_partition_fractions(_t(root, "ed6", "clinvar", "partition"), "clinvar"), data,
       "fpr_exact_gw_decomp_clinvar.tsv")


def fig4(root: Path, data: Path) -> None:
    dep = _t(root, "fig4", "depletion", "results").pivot(on="metric", index="method", values="value")
    _w(dep.select(pl.col("method").alias("vsm"), pl.col(_at(root, "depletion_wg@0.95")).alias("wg"),
                  pl.col(_at(root, "depletion@0.95")).alias("gw")), data, "crude.tsv")
    p = _t(root, "fig4", "partition", "depletion_partition")
    _w(p.select(pl.col("method").alias("model"), pl.col("total").alias("crude"), "gene_cut",
                *[c for k in ("both", "gene_only", "within_only", "neither")
                  for c in (pl.col(k), pl.col(f"share_{k}").alias(f"{k}_wE"))]), data, "panelB.tsv")
    _w(_gnomad_wg(root), data, "ygnomad.tsv")
    perf = _t(root, "fig4", "features", "performance")
    _w(perf.select(pl.lit("within_gene").alias("level"), pl.lit("is_pos_clinvar").alias("eval"),
                   pl.lit("none").alias("filter"), pl.col("method").alias("score"), pl.lit("enrichment").alias("stat"),
                   pl.lit(float(_q(root))).alias("threshold"), pl.col("enrichment_wg_clinvar_balanced").alias("value")),
       data, "clinvar_wg_metrics.tsv")
    tr = _t(root, "fig4", "features", "tracking")
    spelled = {f.lower(): f for f in TRACKING_FEATURES}
    wide = (tr.with_columns(pl.col("feature").str.to_lowercase().replace_strict(spelled, default=None))
            .drop_nulls("feature").pivot(on="feature", index="method", values="tracking_signed"))
    cols = [f for f in TRACKING_FEATURES if f in wide.columns]
    _w(wide.select(pl.lit("mean over genes").alias("gene"),
                   pl.col("method").replace_strict(TRACKING_NAME, default=pl.col("method")).alias("vsm"),
                   *cols), data, "mech_vsm_gene_corr.tsv")
    _shapley_csv(root).write_csv(data / "shapley.csv")


def fig5(root: Path, data: Path) -> None:
    # metric names at 0.95 whatever the run's quantile: the tables below keep the manuscript's columns
    ev = (_t(root, "fig5", "evaluation", "results")
          .with_columns(pl.col("metric").str.replace(f"@{_q(root)}$", "@0.95", literal=False)))
    g = ev.filter(pl.col("dataset") == "gnomad").pivot(on="metric", index="method",
                                                       values=["value", "expected_share"])
    dep = g.select(pl.col("method").alias("score"),
                   pl.when(pl.col("method").is_in(HOUSE)).then(pl.lit("house")).otherwise(pl.lit("method")).alias("kind"),
                   pl.when(pl.col("method").is_in(HOUSE)).then(pl.lit("insample")).otherwise(pl.lit("")).alias("fit"),
                   pl.col("value_depletion_wg@0.95").alias("wg"),
                   pl.col("expected_share_depletion_wg@0.95").alias("fE_wg"),
                   pl.col("value_depletion@0.95").alias("gw"),
                   pl.col("expected_share_depletion@0.95").alias("fE_gw"))
    oof = pl.when(pl.col("method").is_in(HOUSE)).then(pl.col("method") + "_oof").otherwise(pl.col("method"))
    b = ev.filter(pl.col("metric").eq("enrichment@0.95") & pl.col("dataset").is_in(["dd", "chd", "schema"]))
    enr = b.select(("is_pos_" + pl.col("dataset")).alias("eval"), oof.alias("score"), "cutoff", "n_pos", "n_neg",
                   (pl.col("tp") + pl.col("fp")).alias("n_sel"), "tp", "fp", "tpr", "fpr",
                   pl.col("value").alias("enrichment"))
    c = ev.filter(pl.col("metric").eq("enrichment_wg@0.95") & (pl.col("dataset") == "clinvar_balanced"))
    cv = c.select(oof.alias("score"), "n_pos", "n_neg", (pl.col("tp") + pl.col("fp")).alias("n_sel"), "tp", "fp",
                  pl.col("value").alias("enrichment")).sort("enrichment", descending=True)
    for name, df in (("house_depletion", dep), ("bench_enrich_gw", enr), ("bench_clinvar_wg", cv)):
        _w(df, data, f"{name}.tsv")
        _w(df, data, f"{name}_nodms.tsv")
    lo = _t(root, "fig5", "lomo", "lomo")
    _w(lo.select(pl.col("method").alias("vsm"), pl.col("alone").alias("crude"), pl.col("without").alias("D_model"),
                 pl.col("complete").alias("D_complete"), "gap"), data, "panelD5_ensemble.tsv")
    reps = _t(root, "fig5", "lomo", "lomo_complete")
    _w(reps.select(pl.int_range(1, pl.len() + 1).alias("rep"), pl.col("depletion_wg").alias("D_model")), data,
       "panelD5_ensemble_reps.tsv")


def ed1(root: Path, data: Path) -> None:
    labels = _labels(root, "fig1", "multiverse")
    _w(_ranks_long(_t(root, "fig1", "multiverse", "ranks"), _t(root, "fig1", "multiverse", "combos"), labels), data,
       "h2h_multiverse_ranks_long.tsv")


def ed2(root: Path, data: Path) -> None:
    h2h = _t(root, "fig2", "h2h", "ranking")
    rows = []
    for ds, bench in (("dd", "DDD"), ("clinvar", "ClinVar")):
        hr = dict(zip(h2h.filter(pl.col("dataset") == ds)["label"], h2h.filter(pl.col("dataset") == ds)["rank"]))
        for comp in ("outer", "inner"):
            r = _t(root, "fig2", f"rank_{comp}", "ranking").filter(pl.col("dataset") == ds).sort("rank")
            rows += [{"bench": bench, "comparison": comp, "method": m, "ref": int(k), "h2h": int(hr[m])}
                     for m, k in zip(r["label"], r["rank"])]
    _w(pl.DataFrame(rows), data, "panel_ranks.tsv")


def ed3(root: Path, data: Path) -> None:
    for t in ("concentration", "heatmap", "gene_baselines"):
        _w(_t(root, "ed3", "ascertainment", t), data, f"{t}.tsv")
    ma = _t(root, "ed3", "ascertainment", "method_attention")
    _w(ma.select("model", "rho_pubs", "partial_rho_pubs_given_loeuf", "rho_loeuf", "partial_rho_loeuf_given_pubs",
                 "gain"), data, "method_attention.tsv")


def ed4(root: Path, data: Path) -> None:
    res = _t(root, "ed4", "ddd_rate_ratio_auc", "results")
    for metric, name in (("rate_ratio@0.95", "ddd_rate_ratio_at_0p95.tsv"), ("auroc", "ddd_auc.tsv")):
        t = _metric_value(res, "dd", _at(root, metric)).select(pl.col("label").alias("model"), "value",
                                                    pl.col("ci_low").alias("ci_lower"),
                                                    pl.col("ci_high").alias("ci_upper"))
        _w(t.sort("value", descending=True), data, name)
    rb = _t(root, "ed4", "rank_bootstrap", "rank_bootstrap").filter(pl.col("dataset") == "mean")
    _w(rb.select(pl.col("label").alias("model"), pl.col("rank").alias("mean_rank"), "boot_mean", "boot_median",
                 "rank_lo", "rank_hi").sort("mean_rank"), data, "panelA_meanrank_bootstrap_no_gnomad.tsv")
    cv = _metric_value(_t(root, "fig2", "balanced_wg_outer", "results"), "clinvar_balanced",
                       _at(root, "enrichment_wg@0.95")).select("method", "label", pl.col("value").alias("x_value"))
    dd = _metric_value(_t(root, "fig2", "benchmarks_outer", "results"), "dd",
                       _at(root, "enrichment@0.95")).select("method", pl.col("value").alias("y_value"))
    _w(cv.join(dd, on="method").select("method", pl.col("label").alias("score_label"), "x_value", "y_value")
       .sort("y_value", descending=True), data, "panelD_clinvar_wg_ddd_enrichment.tsv")


def _grid(root: Path, clinvar: str, datasets: list[str]) -> pl.DataFrame:
    """Win matrices of ``datasets``; balanced ClinVar from its within-gene head-to-head."""
    labels = _labels(root, "fig2", "h2h")
    parts = []
    for ds in datasets:
        key = "clinvar" if ds == clinvar else ds
        step = "h2h_wg" if ds == "clinvar_balanced" else "h2h"
        m = _winmatrix(_t(root, "fig2", step, "pairs"), _t(root, "fig2", step, "ranking"), ds, labels)
        parts.append(m.select(pl.lit(DATASET_LABEL[key]).alias("bench"),
                              pl.lit(GRID_ORDER[key]).alias("bench_order"), pl.all()))
    return pl.concat(parts)


def ed5(root: Path, data: Path) -> None:
    _benchmarks(root, data, {"outer": "benchmarks_outer"}, ED5_BENCHMARKS)


def supp3(root: Path, data: Path) -> None:
    _benchmarks(root, data, {"outer": "benchmarks_outer", "inner": "benchmarks_inner"},
                FIG2_BENCHMARKS + ED5_BENCHMARKS)


def supp1(root: Path, data: Path) -> None:
    res = _t(root, "fig2", "enrichment", "results")
    _w(_coverage_metrics(res, "clinvar", _at(root, "enrichment@0.95")), data, "clinvar_coverage_metrics.tsv")
    _w(_coverage_metrics(_t(root, "ed4", "ddd_rate_ratio_auc", "results"), "dd", "auroc"), data,
       "ddd_coverage_metrics.tsv")
    d = _metric_value(res, "dd", _at(root, "enrichment@0.95"))
    tot = d["n_pos"].max() + d["n_neg"].max()
    _w(d.select(pl.col("method").alias("score"), pl.col("label").alias("model"), pl.col("value").alias("enrichment"),
                ((pl.col("n_pos") + pl.col("n_neg")) / tot).alias("coverage")).sort("enrichment", descending=True),
       data, "panelD_ddd_enrichment_coverage.tsv")


def supp4(root: Path, data: Path) -> None:
    others = ["asd", "chd", "asc", "schema", "epi25", "genebass", "fine_mapped", "gnomad_chr20"]
    _w(_grid(root, "clinvar_balanced", ["dd", "clinvar_balanced", *others]), data, "winmatrix_grid.tsv")
    _w(_grid(root, "clinvar", ["clinvar", *others]), data, "winmatrix_grid_full.tsv")


def ed6(root: Path, data: Path) -> None:
    clinical = _clinical(root, "ed6", "clinvar")
    lv = _t(root, "ed6", "clinvar", "levels")
    _w(_levels(lv, "clinvar", clinical), data, "enrich_levels_cd.tsv")
    _w(_levels(lv, "clinvar_balanced", clinical), data, "enrich_levels_balanced.tsv")
    _w(_partition_fractions(_t(root, "ed6", "clinvar", "partition"), "clinvar"), data, "fpr_exact_gw_decomp.tsv")
    _w(_partition_fractions(_t(root, "fig3", "ddd", "partition"), "dd"), data, "fpr_exact_gw_decomp_ddd.tsv")


def ed7(root: Path, data: Path) -> None:
    pg = _t(root, "ed7", "proteingym", "results").select("label", pl.col("value").alias("pg_outer"))
    cv = _t(root, "ed7", "clinvar", "results").filter(pl.col("dataset") == "clinvar")
    dd = _t(root, "ed7", "ddd", "results").filter(pl.col("dataset") == "dd")

    def wide(t: pl.DataFrame, a: str, b: str) -> pl.DataFrame:
        return t.pivot(on="metric", index="label", values="value").select(
            "label", pl.col("spearman").abs().alias(a), pl.col("spearman_macro").alias(b))

    _w(_pipeline(pg.join(wide(cv, "clinvar_variant", "clinvar_macro"), on="label").rename({"label": "model"})),
       data, "pg_clinvar_spearman.tsv")
    _w(_pipeline(pg.join(wide(dd, "bench_variant", "bench_macro"), on="label").rename({"label": "model"})),
       data, "ddd_spearman.tsv")


def supp2(root: Path, data: Path) -> None:
    p = _t(root, "fig3", "ddd", "partition").filter(pl.col("dataset") == "dd")
    _w(p.select(pl.col("label").alias("model"), "metric", pl.col("n").alias("n_total"),
                *[pl.col(f"n_{c}").alias(c) for c in ("both", "gene_only", "within_only", "neither")]),
       data, "num_denom_decomp.tsv")


def ed8(root: Path, data: Path) -> None:
    labels = _labels(root, "fig2", "h2h")
    _w(_ranks_long(_t(root, "ed9", "ten_datasets", "ranks"), _t(root, "ed9", "ten_datasets", "combos"), labels),
       data, "h2h_multiverse_ranks_long.tsv")
    m = _winmatrix(_t(root, "fig2", "h2h", "pairs"), _t(root, "fig2", "h2h", "ranking"), "gnomad_chr20", labels)
    _w(m.select(pl.lit("gnomAD").alias("bench"), pl.lit(9).alias("bench_order"), pl.all()), data,
       "winmatrix_gnomad.tsv")
    _benchmarks(root, data, {"outer": "benchmarks_outer"}, ["gnomad_chr20"])


def ed9(root: Path, data: Path) -> None:
    _w(_gnomad_wg(root), data, "ygnomad.tsv")
    perf = _t(root, "fig4", "features", "performance")
    ut = _t(root, "fig4", "features", "utility").filter(pl.col("feature").is_in(ALONE_FEATURES))
    rows = pl.concat([
        perf.select(pl.col("method").alias("score"), pl.col("depletion_wg").alias("gnomad"),
                    pl.col("enrichment_wg_clinvar_balanced").alias("clinvar"),
                    pl.lit(1.0).alias("clinvar_labelled_with_value"), pl.lit(True).alias("is_method")),
        ut.select(("feat_" + pl.col("feature")).alias("score"), pl.col("utility").alias("gnomad"),
                  pl.col("utility_clinvar_balanced").alias("clinvar"),
                  pl.col("coverage").alias("clinvar_labelled_with_value"), pl.lit(False).alias("is_method"))])
    _w(rows, data, "feature_alone_utility.tsv")
    _shapley_csv(root).write_csv(data / "shapley.csv")


BUILDERS = {name: fn for name, fn in globals().items() if name[:3] in ("fig", "ed1", "ed2", "ed3", "ed4", "ed5",
                                                                        "ed6", "ed7", "ed8", "ed9", "sup")
            and callable(fn) and name[-1].isdigit()}


def build(fig, root: Path, data: Path) -> None:
    BUILDERS[fig.id](root, data)
