"""Input folders of the reorganized figures: copies of the work folders of the current renders, with their tables
edited (datasets dropped or swapped), plus the new figures' scripts (ed5_new.R, ed7_new.R, s9_new.R).
Genebass is dropped from every figure of the reorganized manuscript."""

import shutil
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
M11 = HERE.parents[1]
AF = M11 / "results_af/current/figures/work"
BW = M11 / "results_af/current/figures_balanced_wg/work"
Q = {"top10": M11 / "results_af_q/current-top10", "top1": M11 / "results_af_q/current-top1"}
PKG = M11.parents[2] / "genetics-gym/src/geneticsgym/figures/paper"
RC = HERE.parent


def rd(p):
    return pl.read_csv(p, separator="\t", infer_schema_length=None)


def wr(df, p):
    df.write_csv(p, separator="\t")


GB = ["genebass", "Genebass"]
NG = RC / "no_genebass"


def drop_gb(p, col="dataset"):
    wr(rd(p).filter(~pl.col(col).is_in(GB)), p)


ED3_METRICS = {"enrichment@0.95": "enrichment", "auroc": "auroc", "auprc": "auprc", "pauc@0.05": "pauc"}


def ed3_metrics(d):
    """Extended Data Figure 3: DDD values of each metric (outer merge; O/E on the gnomAD-mu counts) and the pairs of
    methods each one resolves (paired gene bootstrap, one-sided P < 0.05), over all pairs and over the nine methods
    leading on enrichment."""
    mc = M11 / "metrics_compare/full"
    keep = ["method", "label", "value", "ci_low", "ci_high"]
    b = rd(mc / "bench_outer/results.tsv").filter(pl.col("dataset") == "dd")
    oe = rd(RC / "denovo_oe/bench/results.tsv").filter((pl.col("dataset") == "dd_oe_mu") & (pl.col("metric") == "oe@0.95"))
    # ggym's O/E is relative to the missense-wide ratio rho; times rho, it is against the mutation-rate expectation
    oe = oe.with_columns(pl.col(c) * pl.col("rho") for c in ("value", "ci_low", "ci_high"))
    vals = pl.concat([b.filter(pl.col("metric") == k).select(*keep, pl.lit(m).alias("metric"))
                      for k, m in ED3_METRICS.items()] + [oe.select(*keep, pl.lit("oe").alias("metric"))])
    wr(vals, d / "data/ddd_metrics.tsv")
    auprc = b.filter(pl.col("metric") == "auprc")
    wr(pl.DataFrame({"metric": ["auroc", "auprc", "pauc", "oe", "enrichment"],
                     "baseline": [0.5, float((auprc["n_pos"] / (auprc["n_pos"] + auprc["n_neg"])).median()), 0.5, 1, 1]}),
       d / "data/ddd_baselines.tsv")
    top9 = vals.filter(pl.col("metric") == "enrichment").sort("value", descending=True)["method"].head(9)
    cols = ["metric", "method_a", "method_b", "p_one"]
    pairs = pl.concat([rd(mc / "pairs.tsv").filter(pl.col("dataset") == "dd").select(cols),
                       rd(RC / "denovo_oe/oe_gene_boot_dd.tsv").select(cols)])
    in9 = pl.col("method_a").is_in(top9) & pl.col("method_b").is_in(top9)
    wr(pairs.group_by("metric", maintain_order=True).agg(
        n_all=pl.len(), resolved_all=(pl.col("p_one") < 0.05).sum(),
        n_top9=in9.sum(), resolved_top9=((pl.col("p_one") < 0.05) & in9).sum()), d / "data/ddd_pairs_resolved.tsv")


def fresh(name, src):
    dst = HERE / name
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("*.png", "*.pdf", "render.log"))
    for shared in PKG.glob("*.R"):
        shutil.copy(shared, dst / shared.name)
    return dst


TITLES = {"dd": "DDD", "schema": "SCHEMA", "epi25": "Epi25", "clinvar": "ClinVar", "fine_mapped": "Fine-mapped GWAS"}


def fig2_like(name, src, q_root=None, at="enrichment@0.95", datasets=("dd", "schema", "epi25", "clinvar", "fine_mapped")):
    d = fresh(name, src)
    shutil.copy(PKG / "fig2/fig2.R", d / "fig2.R")
    panels = pl.DataFrame({"dataset": list(datasets), "title": [TITLES[x] for x in datasets],
                           "ylab": ["Enrichment"] * len(datasets)})
    wr(panels, d / "data/panels.tsv")
    bench = rd(d / "data/benchmarks.tsv").filter(pl.col("dataset").is_in(panels["dataset"].to_list()))
    f = d / "data/panelF_popfreq_year.tsv"
    wr(rd(f).filter(~pl.col("dataset").is_in(["clinvar_balanced", *GB])), f)
    if "epi25" not in datasets:
        wr(bench, d / "data/benchmarks.tsv")
        return d
    if q_root is None:
        ep = rd(AF / "ed5/data/benchmarks.tsv").filter(pl.col("dataset") == "epi25")
    else:
        res = rd(q_root / "fig2/benchmarks_outer/results.tsv")
        ep = res.filter((pl.col("dataset") == "epi25") & (pl.col("metric") == at) & (pl.col("merge") == "outer")) \
            .select("merge", "dataset", "method", "label", "value", "ci_low", "ci_high")
    assert ep.height == 18, (name, ep.height)
    wr(pl.concat([bench, ep.select(bench.columns)], how="vertical_relaxed"), d / "data/benchmarks.tsv")
    return d


def multiverse_long(d):
    f = d / "data/h2h_multiverse_ranks_long.tsv"
    wr(rd(f).filter(~pl.col("benchmark").is_in(GB)), f)


def ed4():
    """Extended Data Figure 4 (old 5): without Genebass; ASD and CHD as observed / expected after DDD, against the
    gnomAD v4.1.1 mutation-rate expectation (scripts/build_denovo_oe.py; the bundle's asd_oe / chd_oe expectations
    do not follow the mutation rate)."""
    d = fresh("ed4", AF / "ed5")
    for f in ("panels.tsv", "benchmarks.tsv"):
        wr(rd(d / "data" / f).filter(~pl.col("dataset").is_in([*GB, "dd_oe"])), d / "data" / f)
    oe = {"asd_oe": "ASD", "chd_oe": "CHD"}
    f = d / "data/panels.tsv"
    wr(pl.concat([rd(f), pl.DataFrame({"dataset": list(oe), "title": [f"{t} (observed / expected)" for t in oe.values()],
                                       "ylab": ["Observed / expected"] * len(oe)})]), f)
    f = d / "data/benchmarks.tsv"
    bench = rd(f)
    # against the mutation-rate expectation (ggym's O/E is relative to the missense-wide ratio rho), as Extended
    # Data Fig. 3d
    res = rd(RC / "denovo_oe/bench/results.tsv").filter(
        pl.col("dataset").is_in([f"{k}_mu" for k in oe]) & (pl.col("metric") == "oe@0.95")
        & (pl.col("merge") == "outer")).with_columns(pl.col("dataset").str.strip_suffix("_mu"),
                                                     *(pl.col(c) * pl.col("rho") for c in ("value", "ci_low", "ci_high")))
    assert res.height == 18 * len(oe), res.height
    wr(pl.concat([bench, res.select(bench.columns)], how="vertical_relaxed"), f)
    r = (d / "ed5.R").read_text()
    assert r.count("width = 11, height = 14") == 2
    (d / "ed5.R").write_text(r.replace("width = 11, height = 14", "width = 11, height = 18.5"))
    shutil.copy(HERE / "ed4_new.R", d / "ed4_new.R")


def main():
    # Figure 1: panel d without balanced ClinVar; panel c over the eight datasets
    d = fresh("fig1", AF / "fig1")
    f = d / "data/gene_baselines.tsv"
    wr(rd(f).filter(~pl.col("dataset").is_in(["ClinVar balanced", *GB])), f)
    long = rd(AF / "ed1/data/h2h_multiverse_ranks_long.tsv").filter(
        pl.col("pass_sig") & ~pl.col("benchmark").is_in([*GB, "gnomAD (chr20)"]))
    summ = long.group_by("method").agg(best_rank=pl.col("rank").min(), worst_rank=pl.col("rank").max(),
                                       median_rank=pl.col("rank").median(), mean_rank=pl.col("rank").mean().round(2),
                                       n_combos=pl.col("combo").n_unique())
    f = d / "data/multiverse_ranks_summary_h2h_sig_no_gnomad.tsv"
    wr(summ.select(rd(f).columns).sort("median_rank", "mean_rank"), f)
    shutil.copy(HERE / "fig1_new.R", d / "fig1_new.R")

    # Extended Data Figures 1 and 8 (gnomAD in context): multiverse without Genebass; the ordination of ED1 (old c)
    # is now Fig. 2e
    d = fresh("ed1", AF / "ed1")
    multiverse_long(d)
    r = (d / "ed1.R").read_text()
    for old, new in [
            ('pC <- tagit(panel_C(ms), "C")\n', ""),
            ("final <- wrap_elements(full = (pA | pB)) /\n"
             "         wrap_elements(full = (plot_spacer() | pC | plot_spacer()) + plot_layout(widths = c(0.5, 1, 0.5))) +\n"
             "  plot_layout(heights = c(1, 1.05))",
             "final <- pA | pB"),
            ("width = 18, height = 17", "width = 18, height = 8.5")]:
        assert r.count(old) >= 1, old
        r = r.replace(old, new)
    (d / "ed1.R").write_text(r)
    shutil.copy(HERE / "ed1_new.R", d / "ed1_new.R")
    multiverse_long(fresh("ed8", AF / "ed9"))

    # Supplementary Figures 4 (inner merge) and 5 (win matrices)
    d = fresh("s4", BW / "supp2")
    drop_gb(d / "data/panels.tsv")
    drop_gb(d / "data/benchmarks.tsv")
    d = fresh("s5", BW / "supp3")
    for f in ("winmatrix_grid.tsv", "winmatrix_grid_full.tsv"):
        wr(rd(d / "data" / f).filter(pl.col("bench") != "Genebass"), d / "data" / f)

    # Figure 2: DDD, SCHEMA, ClinVar and fine-mapped GWAS in a-d, the multiverse ordination in e, f without balanced
    # ClinVar. Supplementary Figures 7, 8: Epi25 in c, ClinVar in d, f without balanced ClinVar
    d = fig2_like("fig2", BW / "fig2", datasets=("dd", "schema", "clinvar", "fine_mapped"))
    (d / "fig2.R").unlink()
    for f in ("fig2_new.R", "fig2_vertical.R", "pcoa_panel.R"):
        shutil.copy(HERE / f, d / f)
    shutil.copy(HERE / "pcoa_selection/boot_ranks.tsv", d / "data/pcoa_boot_ranks.tsv")
    wr(rd(AF / "ed9/data/h2h_multiverse_ranks_long.tsv").filter(~pl.col("benchmark").is_in(GB)),
       d / "data/h2h_multiverse_ranks_long.tsv")
    fig2_like("s7", Q["top10"] / "figures/work/fig2", Q["top10"], "enrichment@0.9")
    fig2_like("s8", Q["top1"] / "figures/work/fig2", Q["top1"], "enrichment@0.99")

    # Extended Data Figure 2 (old 3): panels a,b, without balanced ClinVar
    d = fresh("ed2", BW / "ed3")
    shutil.copy(HERE / "ed2_new.R", d / "ed2_new.R")
    drop_gb(d / "data/concentration.tsv")
    drop_gb(d / "data/gene_baselines.tsv")
    r = (d / "ed3.R").read_text()
    r = r.replace('conc <- rd("data/concentration.tsv") |>',
                  'conc <- rd("data/concentration.tsv") |> dplyr::filter(dataset != "ClinVar balanced") |>')
    r = r.replace('fig <- (pA | pB) / (pC | pD) + plot_annotation(tag_levels = "A")',
                  'fig <- (pA | pB) + plot_annotation(tag_levels = "A")')
    r = r.replace("width = 12, height = 10", "width = 12, height = 5.4")
    # larger text, no subtitles (their content is in the legend)
    for old, new in [
            ('theme_classic(base_size = 9) +\n  theme(plot.tag = element_text(face = "bold", size = 11),\n'
             '        plot.subtitle = element_text(size = 7.5), legend.text = element_text(size = 7),\n'
             '        legend.title = element_text(size = 7.5))',
             'theme_classic(base_size = 17) +\n  theme(plot.tag = element_text(face = "bold", size = 21),\n'
             '        legend.text = element_text(size = 15), legend.title = element_text(size = 15))'),
            ("geom_line(linewidth = 0.7)", "geom_line(linewidth = 1.1)"),
            ("legend.position.inside = c(0.2, 0.72)", "legend.position.inside = c(0.24, 0.68)"),
            ("sprintf(\"%.2g\", rel))),\n            size = 2.4)", "sprintf(\"%.2g\", rel))),\n            size = 4.2)"),
            ('strip.text = element_text(face = "bold"), aspect.ratio = 1)',
             'strip.text = element_text(face = "bold"), aspect.ratio = 1,\n'
             '                   legend.position = "bottom", legend.key.width = unit(1.6, "cm"))'),
            ('fig <- (pA | pB) + plot_annotation(tag_levels = "A")',
             'fig <- (pA | pB) + plot_layout(widths = c(1, 1.9)) + plot_annotation(tag_levels = "A")'),
            ('y = "Cumulative share of cases",\n       subtitle = sprintf("Half of the cases lie in %s genes (ClinVar) '
             'vs %s (DDD)",\n                          comma(n50$n[n50$dataset == "ClinVar"]),\n'
             '                          comma(n50$n[n50$dataset == "DDD"]))) +',
             'y = "Cumulative share of cases") +'),
            ('y = "LOEUF quintile",\n       subtitle = "At equal constraint, ClinVar cases track how much a gene is '
             'studied") +', 'y = "LOEUF quintile") +'),
            ("width = 12, height = 5.4", "width = 13, height = 6.2")]:
        assert old in r, old
        r = r.replace(old, new)
    (d / "ed3.R").write_text(r)

    # Extended Data Figure 3 (old 4): c and d with original ClinVar
    d = fresh("ed3", BW / "ed4")
    rb = rd(NG / "rank_boot_clinvar_orig/rank_bootstrap.tsv").filter(pl.col("dataset") == "mean")
    wr(rb.select(pl.col("label").alias("model"), pl.col("rank").alias("mean_rank"), "boot_mean", "boot_median",
                 "rank_lo", "rank_hi").sort("mean_rank"), d / "data/panelA_meanrank_bootstrap_no_gnomad.tsv")
    bench = rd(BW / "fig2/data/benchmarks.tsv")
    cv = bench.filter(pl.col("dataset") == "clinvar").select("method", pl.col("label").alias("score_label"),
                                                             pl.col("value").alias("x_value"))
    dd = bench.filter(pl.col("dataset") == "dd").select("method", pl.col("value").alias("y_value"))
    wr(cv.join(dd, on="method").sort("y_value", descending=True), d / "data/panelD_clinvar_wg_ddd_enrichment.tsv")
    r = (d / "ed4.R").read_text()
    r = r.replace('x = sprintf("Within-gene enrichment @ top %s (balanced ClinVar)", TOP_PCT)',
                  'x = sprintf("Enrichment @ top %s (ClinVar)", TOP_PCT)')
    r = r.replace("N_BENCH <- if (NO_GNOMAD) 9 else 10", "N_BENCH <- if (NO_GNOMAD) 8 else 9")
    (d / "ed4.R").write_text(r)
    ed3_metrics(d)
    shutil.copy(HERE / "ed3_new.R", d / "ed3_new.R")

    ed4()

    # Extended Data Figure 5 (new): eight-dataset decomposition + old ED6 d-f partitions
    d = fresh("ed5", AF / "ed6")
    for f in ("levels_long.tsv", "correlations.tsv"):
        wr(rd(RC / "decompose_all_outer" / f).filter(~pl.col("dataset").is_in(GB)), d / "data" / f)
    shutil.copy(HERE / "ed5_new.R", d / "ed5_new.R")

    # Extended Data Figure 7 (new): balanced ClinVar
    d = fresh("ed7", BW / "ed3")
    for f in ("benchmarks.tsv", "panels.tsv", "method_order.tsv"):
        shutil.copy(BW / "fig2/data" / f, d / "data" / f)
    shutil.copy(HERE / "ed7_new.R", d / "ed7_new.R")

    # Supplementary Figure 9 (new): robustness of the ClinVar evaluation
    d = fresh("s9", BW / "ed4")
    for q in ("top10", "top1"):
        src = Q[q] / "figures/work/fig2/data"
        b = rd(src / "benchmarks.tsv").filter(pl.col("dataset") == "clinvar_balanced")
        wr(b, d / f"data/balanced_{q}.tsv")
        shutil.copy(src / "method_order.tsv", d / f"data/method_order_{q}.tsv")
        wr(rd(src / "panelF_popfreq_year.tsv").with_columns(pl.lit(q).alias("q")), d / f"data/panelF_{q}.tsv")
    wr(rd(BW / "fig2/data/panelF_popfreq_year.tsv").with_columns(pl.lit("top5").alias("q")),
       d / "data/panelF_top5.tsv")
    orig = rd(NG / "rank_boot_clinvar_orig/rank_bootstrap.tsv").filter(pl.col("dataset") == "mean")
    wr(orig.select(pl.col("label").alias("model"), "boot_median", "rank_lo", "rank_hi"),
       d / "data/meanrank_original.tsv")
    bal = rd(NG / "rank_boot_bal/rank_bootstrap.tsv").filter(pl.col("dataset") == "mean")
    wr(bal.select(pl.col("label").alias("model"), pl.col("rank").alias("mean_rank"), "boot_mean", "boot_median",
                  "rank_lo", "rank_hi").sort("mean_rank"), d / "data/panelA_meanrank_bootstrap_no_gnomad.tsv")
    shutil.copy(HERE / "s9_new.R", d / "s9_new.R")
    print("prepared")


if __name__ == "__main__":
    main()
