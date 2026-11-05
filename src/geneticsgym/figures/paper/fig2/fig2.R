#!/usr/bin/env Rscript
# Figure 2 of the paper: benchmark results in the style of the preprint (A-D) and the ClinVar / coverage
# comparisons (E, F).
#
# Reads ONLY from ./data/ (copied alongside this script).
#
#   A-D  DDD (rate ratio), balanced ClinVar, SCHEMA, fine-mapped GWAS (enrichment): the six methods of the
#        preprint at their top-5% cutoff with 95% CIs, outer merge, ordered by their DDD rate ratio
#   E    ClinVar (balanced) enrichment@5% vs DDD enrichment@5%, coloured by allele-freq training
#   F    DDD enrichment@5% vs benchmark coverage
#
# Requires: ggplot2, ggrepel, patchwork, readr, dplyr, tidyr, scales.
# Outputs:  figure2.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(ggrepel); library(patchwork); library(scales)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
OUT_STEM <- "figure2"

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
      legend.title = element_text(size = base_size - 1),
      legend.text  = element_text(size = base_size - 1),
      strip.background = element_blank(),
      strip.text = element_text(face = "plain")
    )
}
BS <- 17
tag_theme <- theme(plot.tag = element_text(face = "bold", size = 22),
                   plot.tag.position = "topleft")

# Methods trained on allele frequency (shared colour key for panels C and D).
POPFREQ_YES <- c("AlphaMissense", "MisFit-D", "MisFit-S", "M-CAP",
                 "MPC", "gMVP", "PrimateAI-3D", "popEVE")
POPFREQ_LEVELS <- c("Yes", "No")
popfreq_scale <- scale_colour_manual(
  name = "Trained/tuned on human allele freq.", drop = FALSE,
  values = c("Yes" = "#D55E00", "No" = "#0072B2"))
classify_popfreq <- function(model) factor(
  ifelse(model %in% POPFREQ_YES, POPFREQ_LEVELS[1], POPFREQ_LEVELS[2]),
  levels = POPFREQ_LEVELS)

# ================================================================= C scatter
panel_C <- function() {
  df <- read_tsv(file.path(DATA, "panelC_clinvar_ddd_enrichment5.tsv"), show_col_types = FALSE)
  df$popfreq <- classify_popfreq(df$score_label)
  ggplot(df, aes(x = x_value, y = y_value)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_point(aes(colour = popfreq), size = 2.8) +
    geom_text_repel(aes(label = score_label), size = 4.4, colour = "grey20",
                    box.padding = 0.5, point.padding = 0.3,
                    min.segment.length = 0, segment.colour = "grey60",
                    segment.size = 0.25, max.overlaps = Inf,
                    force = 4, force_pull = 0.5, max.iter = 20000, seed = 1) +
    popfreq_scale +
    labs(title = NULL, tag = "E",
         x = "Enrichment @ top 5% of scores (ClinVar balanced)",
         y = "Enrichment @ top 5% of scores (DDD)") +
    theme_gg_eval(base_size = BS) +
    theme(aspect.ratio = NULL) + tag_theme
}

# ================================================================= D coverage
panel_D <- function() {
  df <- read_tsv(file.path(DATA, "panelD_ddd_enrichment_coverage.tsv"), show_col_types = FALSE)
  df$popfreq <- classify_popfreq(df$model)
  ggplot(df, aes(x = coverage, y = enrichment)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_point(aes(colour = popfreq), size = 2.8) +
    geom_text_repel(aes(label = model), size = 4.4, colour = "grey20",
                    box.padding = 0.55, point.padding = 0.3,
                    min.segment.length = 0, segment.colour = "grey60",
                    segment.size = 0.25, max.overlaps = Inf,
                    force = 4, force_pull = 0.5, max.iter = 20000, seed = 1) +
    popfreq_scale +
    scale_x_continuous(labels = percent_format(accuracy = 1),
                       expand = expansion(mult = c(0.05, 0.05))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    labs(title = NULL, tag = "F",
         x = "Benchmark coverage (% of best-covered method)",
         y = "Enrichment @ top 5% of scores (DDD)") +
    theme_gg_eval(base_size = BS) + theme(aspect.ratio = NULL) + tag_theme
}

# ================================================================= A-D benchmarks
source(file.path(here, "benchmark_panels.R"))
plots <- bench_panels(read_benchmarks(DATA), "outer", base_size = BS - 4)
top <- wrap_plots(plots, nrow = 1, guides = "collect") &
  theme(legend.position = "right", legend.text = element_text(size = BS - 5),
        legend.title = element_text(size = BS - 4)) & tag_theme
pE <- panel_C()
pF <- panel_D()
# E and F share one colour key (allele-freq training), collected under the row.
bottom <- (pE | pF) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
final <- wrap_elements(full = top) / wrap_elements(full = bottom) + plot_layout(heights = c(0.55, 1))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(OUT_STEM, ".png")), final, width = 14, height = 11.5, dpi = 150)
ggsave(file.path(here, paste0(OUT_STEM, ".pdf")), final, width = 14, height = 11.5)
cat(sprintf("Wrote %s.png and %s.pdf\n", OUT_STEM, OUT_STEM))
