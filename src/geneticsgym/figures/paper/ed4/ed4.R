#!/usr/bin/env Rscript
# Extended Data Figure 4: method-rank robustness + DDD discrimination metrics.
#
# Reads ONLY from ./data/ and rebuilds all panels from flat tables, matching the
# production figure helpers (theme_gg_eval vendored inline). See
# extended_data_figure4_repro.md for provenance.
#
#   A  Rate ratio @ top 5% of scores (DDD), 95% CI, baseline = 1
#   B  AUC ROC (DDD), 95% DeLong CI, baseline = 0.5
#   C  Mean rank across 10 benchmarks - Enrichment @ top 5% (forest, 95% CI)
#   D  h2h (Copeland) rank, ClinVar vs DDD, enrichment @ top 5%
#
# Usage:    Rscript make_extended_data_figure4.R [--no-gnomad]
# Requires: ggplot2, ggrepel, patchwork, readr.
# Outputs:  extended_data_figure4.{png,pdf} beside this script
#           (extended_data_figure4_no_gnomad.* with --no-gnomad: panel C uses
#           panelA_meanrank_bootstrap_no_gnomad.tsv, 9 benchmarks).

suppressPackageStartupMessages({
  library(readr); library(ggplot2); library(ggrepel); library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")

# ---- vendored theme_gg_eval (from eval/figures_r/R/theme.R) -----------------
theme_gg_eval <- function(base_size = 11, base_family = "") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      aspect.ratio = 1,
      axis.line  = element_line(colour = "black", linewidth = 0.4),
      axis.ticks = element_line(colour = "black", linewidth = 0.4),
      axis.title = element_text(face = "plain", colour = "black"),
      axis.text  = element_text(colour = "black"),
      plot.title = element_text(face = "plain", size = base_size, hjust = 0),
      legend.position = "right",
      legend.key   = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "plain")
    )
}
BS <- 13
NO_GNOMAD <- "--no-gnomad" %in% commandArgs(TRUE)
SUFFIX <- if (NO_GNOMAD) "_no_gnomad" else ""
N_BENCH <- if (NO_GNOMAD) 9 else 10
tag_theme <- theme(plot.tag = element_text(face = "bold", size = 18),
                   plot.tag.position = "topleft")

POPFREQ_YES <- c("AlphaMissense", "MisFit-D", "MisFit-S", "M-CAP",
                 "MPC", "gMVP", "PrimateAI-3D", "popEVE")
classify_popfreq <- function(model)
  factor(ifelse(model %in% POPFREQ_YES, "Yes", "No"), levels = c("Yes", "No"))
popfreq_scale <- scale_colour_manual(
  name = "Trained/tuned on human allele freq.", drop = FALSE,
  values = c("Yes" = "#D55E00", "No" = "#0072B2"))

# ----------------------------------------------------------------- A meanrank
# Dots = bootstrap median of the mean rank across the 10 benchmarks (centre of
# interval, bias-aware); error bars = 95% paired variant-level bootstrap CI
# (provenance/bootstrap_meanrank.py, VSM2 outer enrichment @ top 5%).
panel_meanrank <- function() {
  bs <- read_tsv(file.path(DATA, paste0("panelA_meanrank_bootstrap", SUFFIX, ".tsv")),
                 show_col_types = FALSE)
  n_methods <- nrow(bs)
  bs$model <- factor(bs$model, levels = bs$model[order(bs$boot_median)])
  bs$popfreq <- classify_popfreq(as.character(bs$model))

  ggplot(bs, aes(x = boot_median, y = model)) +
    geom_vline(xintercept = c(1, n_methods), linetype = "dashed",
               colour = "grey70", linewidth = 0.3) +
    geom_errorbarh(aes(xmin = rank_lo, xmax = rank_hi),
                   height = 0, colour = "grey50", linewidth = 0.4) +
    geom_point(aes(colour = popfreq), size = 2.6) +
    popfreq_scale +
    scale_x_reverse(breaks = seq(1, n_methods, by = max(1, floor(n_methods / 5)))) +
    scale_y_discrete(limits = rev) +
    labs(title = NULL,
         x = sprintf("Median rank across %d benchmarks (95%% CI)", N_BENCH),
         y = NULL, tag = "C") +
    theme_gg_eval(base_size = BS) +
    theme(aspect.ratio = NULL) + tag_theme
}

# ------------------------------------------------------------ B/C forest dots
forest_dot <- function(df, y_lab, tag, baseline) {
  df$model <- factor(df$model, levels = df$model[order(df$value)])
  df$popfreq <- classify_popfreq(as.character(df$model))
  lo <- min(c(df$ci_lower, df$value), na.rm = TRUE)
  hi <- max(c(df$ci_upper, df$value), na.rm = TRUE)
  rng <- max(hi - lo, 1e-4); pad <- 0.08 * rng
  y_lo <- min(lo - pad, baseline - pad)
  y_hi <- max(hi + pad, baseline + pad)
  ggplot(df, aes(x = model, y = value)) +
    geom_hline(yintercept = baseline, linetype = "dashed",
               colour = "grey50", linewidth = 0.4) +
    geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                  width = 0.18, linewidth = 0.5, na.rm = TRUE) +
    geom_point(aes(colour = popfreq), size = 2.6) +
    popfreq_scale +
    coord_flip(ylim = c(y_lo, y_hi)) +
    labs(title = NULL, x = NULL, y = y_lab, tag = tag) +
    theme_gg_eval(base_size = BS) +
    theme(aspect.ratio = NULL,
          axis.text.x = element_text(angle = 0, hjust = 0.5)) + tag_theme
}

# ------------------------------------------------------------- D rank scatter
# Per-method head-to-head (Copeland) rank under enrichment @ top 5%: ClinVar (x)
# vs DDD (y). Axes reversed so the best method (rank 1) sits top-right.
panel_D <- function() {
  df <- read_tsv(file.path(DATA, "panelD_clinvar_ddd_h2h_ranks.tsv"), show_col_types = FALSE)
  df$popfreq <- classify_popfreq(as.character(df$score_label))
  n <- nrow(df); brk <- c(1, 5, 10, 15, n)
  ggplot(df, aes(x = clinvar_rank, y = ddd_rank)) +
    geom_point(aes(colour = popfreq), size = 2.6) +
    geom_text_repel(aes(label = score_label), size = 3.6, colour = "grey20",
                    box.padding = 0.45, point.padding = 0.3, min.segment.length = 0,
                    segment.colour = "grey60", segment.size = 0.25,
                    max.overlaps = Inf, force = 4, seed = 1) +
    popfreq_scale +
    scale_x_reverse(breaks = brk) +
    scale_y_reverse(breaks = brk) +
    labs(title = NULL, tag = "D",
         x = "Head-to-head rank (ClinVar balanced, enrichment @ top 5%)",
         y = "Head-to-head rank (DDD, enrichment @ top 5%)") +
    theme_gg_eval(base_size = BS) + theme(aspect.ratio = NULL) + tag_theme
}

A <- forest_dot(read_tsv(file.path(DATA, "ddd_rate_ratio_at_0p95.tsv"),
                         show_col_types = FALSE),
                y_lab = "Rate ratio @ top 5% of scores (DDD)", tag = "A", baseline = 1)
B <- forest_dot(read_tsv(file.path(DATA, "ddd_auc.tsv"), show_col_types = FALSE),
                y_lab = "Area under ROC (DDD)", tag = "B", baseline = 0.5)
C <- panel_meanrank()
D <- panel_D()

final <- (A | B) / (C | D) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top", legend.justification = "left",
        legend.title = element_text(size = BS - 2),
        legend.text = element_text(size = BS - 2))

out_stem <- paste0("extended_data_figure4", SUFFIX)
source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(out_stem, ".png")), final,
       width = 12.5, height = 12.5, dpi = 150)
ggsave(file.path(here, paste0(out_stem, ".pdf")), final,
       width = 12.5, height = 12.5)
cat(sprintf("Wrote %s.png and .pdf\n", out_stem))
