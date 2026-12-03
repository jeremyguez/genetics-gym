#!/usr/bin/env Rscript
# GeneticsGym manuscript, Supplementary Fig. 1. Produced by `./render.sh supp1` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Supplementary figure: variant-level coverage of the methods (formerly Figure 1d, Extended Data Figure 1d and
# Figure 2d).
#   A  ClinVar coverage per method, cases and controls (% of the best-covered method)
#   B  same for DDD
#   C  DDD enrichment at the top 5% versus coverage, coloured by allele-frequency training
#
# Reads ONLY from ./data/ (copied alongside this script).
# Requires: ggplot2, ggrepel, patchwork, readr, dplyr, scales.
# Outputs:  supplementary_figure_coverage.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(ggrepel); library(patchwork); library(scales)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
source(file.path(here, "coverage_panels.R"))

POPFREQ_YES <- POPFREQ_LABELS

panel_C <- function() {
  df <- read_tsv(file.path(DATA, "panelD_ddd_enrichment_coverage.tsv"), show_col_types = FALSE) |>
    mutate(popfreq = factor(ifelse(model %in% POPFREQ_YES, "Yes", "No"), levels = c("Yes", "No")))
  ggplot(df, aes(x = coverage, y = enrichment)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_point(aes(colour = popfreq), size = 3.2) +
    geom_text_repel(aes(label = model), size = 5, colour = "grey20",
                    box.padding = 0.55, point.padding = 0.3,
                    min.segment.length = 0, segment.colour = "grey60",
                    segment.size = 0.25, max.overlaps = Inf,
                    force = 4, force_pull = 0.5, max.iter = 20000, seed = 1) +
    scale_colour_manual(name = "Incorporates genome-wide population constraint", drop = FALSE,
                        values = c("Yes" = "#D55E00", "No" = "#0072B2")) +
    scale_x_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0.05, 0.05))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    labs(x = "Benchmark coverage (% of best-covered method)", y = sprintf("Enrichment @ top %s of scores (DDD)", TOP_PCT)) +
    theme_classic(base_size = 19) +
    theme(axis.text = element_text(size = 16), legend.position = "bottom")
}

tagit <- function(p, t) p + labs(tag = t) + theme(plot.tag = element_text(face = "bold", size = 28))
pA <- tagit(coverage_panel(file.path(DATA, "clinvar_coverage_metrics.tsv"), "ClinVar"), "a")
pB <- tagit(coverage_panel(file.path(DATA, "ddd_coverage_metrics.tsv"), "DDD"), "b")
pC <- tagit(panel_C(), "c")
final <- wrap_elements(full = (pA | pB)) /
         wrap_elements(full = (plot_spacer() | pC | plot_spacer()) + plot_layout(widths = c(0.3, 1, 0.3)))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "supplementary_figure_coverage.png"), final, width = 16, height = 16, dpi = 150,
       bg = "white")
ggsave(file.path(here, "supplementary_figure_coverage.pdf"), final, width = 16, height = 16)
cat("Wrote supplementary_figure_coverage.png and .pdf\n")
