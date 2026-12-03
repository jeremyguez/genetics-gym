#!/usr/bin/env Rscript
# GeneticsGym manuscript, Supplementary Fig. 7. Produced by `./render.sh supp7` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Figure 2 of the paper: benchmark results in the style of the preprint (A-E) and the advantage of the methods
# that incorporate gene-level population constraint across datasets (F).
#
# Reads ONLY from ./data/ (copied alongside this script).
#
#   A-E  enrichment on DDD, SCHEMA, ClinVar, balanced ClinVar (within gene) and fine-mapped GWAS: every method at
#        its top-5% cutoff with 95% CIs, outer merge, ordered by their DDD enrichment
#   F    ranks gained by the methods that incorporate gene-level population constraint on each dataset, adjusted for
#        publication year (panelF_popfreq_year.tsv), coloured by dataset type
#   A-E are coloured by whether the method incorporates gene-level population constraint, with one shared legend.
# (DDD enrichment vs coverage, formerly panel D, is in the supplementary coverage figure)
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
source(file.path(here, "methods_meta.R"))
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

# Methods that incorporate gene-level population constraint (shared colour key for panels C and D).
POPFREQ_YES <- POPFREQ_LABELS
POPFREQ_LEVELS <- c("Yes", "No")
popfreq_scale <- scale_colour_manual(
  name = "Incorporates gene-level\npopulation constraint", drop = FALSE,
  values = c("Yes" = "#D55E00", "No" = "#0072B2"))
classify_popfreq <- function(model) factor(
  ifelse(model %in% POPFREQ_YES, POPFREQ_LEVELS[1], POPFREQ_LEVELS[2]),
  levels = POPFREQ_LEVELS)

# ================================================================= A-E benchmarks
source(file.path(here, "benchmark_panels.R"))

# ================================================================= F year-adjusted advantage
TYPE_COLS <- c("De novo" = "#882255", "Case–control" = "#CC6677", "Clinical" = "#44AA99",
               "Common variants" = "#88CCEE")
panel_F <- function() {
  eff <- read_tsv(file.path(DATA, "panelF_popfreq_year.tsv"), show_col_types = FALSE) |>
    arrange(effect) |>
    mutate(title = factor(title, levels = title), type = factor(type, levels = names(TYPE_COLS)),
           sig = factor(ifelse(p_value < 0.05, "P < 0.05", "P ≥ 0.05"), levels = c("P < 0.05", "P ≥ 0.05")),
           lab = ifelse(p_value < 0.001, "P < 0.001", sprintf("P = %.3f", p_value)))
  xmax <- max(eff$ci_high) + 4.5
  ggplot(eff, aes(effect, title)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high, colour = type), width = 0, orientation = "y") +
    geom_point(aes(colour = type, shape = sig), size = 3, fill = "white", stroke = 1.1) +
    geom_text(aes(x = xmax, label = lab), hjust = 1, size = 4.2, colour = "grey30") +
    scale_colour_manual(values = TYPE_COLS, name = NULL) +
    scale_shape_manual(values = c("P < 0.05" = 16, "P ≥ 0.05" = 21), name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(min(eff$ci_low) - 0.5, xmax)) +
    labs(tag = "F", y = NULL,
         x = "Rank advantage of\nconstraint-based methods") +
    guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
    theme_gg_eval(base_size = BS - 1) +
    theme(aspect.ratio = NULL, legend.position = "bottom") + tag_theme
}

# ================================================================= assembly
plots <- lapply(bench_panels(read_benchmarks(DATA), "outer", base_size = BS - 1), `+`, tag_theme)
# F's left side is not aligned (its dataset names would widen the right column's left margin and squeeze B and D),
# nor is its x title (aligned with E's slanted method names, it would sit far below its axis).
pF <- free(free(panel_F(), type = "panel", side = "l"), type = "label", side = "b")
final <- wrap_plots(c(plots, list(pF)), ncol = 2, guides = "collect") & theme(legend.position = "bottom")

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(OUT_STEM, ".png")), final, width = 12, height = 15, dpi = 150)
ggsave(file.path(here, paste0(OUT_STEM, ".pdf")), final, width = 12, height = 15, device = cairo_pdf)
cat(sprintf("Wrote %s.png and %s.pdf\n", OUT_STEM, OUT_STEM))
