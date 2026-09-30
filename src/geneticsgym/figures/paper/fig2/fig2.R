#!/usr/bin/env Rscript
# Figure 2 of the paper: a self-contained 2x2 composite (panels A-D).
#
# Reads ONLY from ./data/ (copied alongside this script) and rebuilds every
# panel from flat tables, independent of the rest of the repo. The look matches
# the production figure helpers (theme_gg_eval vendored inline below). See
# figure2_repro.md for the exact provenance of every data file.
#
#   A  Enrichment @ top 5% heatmap (% of best per benchmark), 17 methods x 10
#   B  DDD head-to-head win matrix (enrichment @ top 5%)
#   C  ClinVar enrichment@5% vs DDD enrichment@5%, coloured by allele-freq training
#   D  DDD enrichment@5% vs benchmark coverage
#
# Usage:   Rscript make_figure2.R          # v1 (unbalanced ClinVar)
#          Rscript make_figure2.R --v2     # v2 (balanced ClinVar, cf 0.4-0.6)
#          add --no-gnomad to drop the gnomAD column of panel A (9 benchmarks);
#          outputs then get a _no_gnomad suffix.
# Requires: ggplot2, ggrepel, patchwork, readr, dplyr, tidyr, scales.
# Outputs:  figure2.{png,pdf} (or figure2_v2.{png,pdf}) beside this script.
#
# --v2 reads ./data_v2/ instead of ./data/. There the is_pos_clinvar column
# (panel A ClinVar tile column and panel C x axis) comes from the balanced
# ClinVar run (per-gene case fraction cf in [0.4, 0.6]); panels B and D are
# DDD-only and identical to v1. See provenance/extract_data.R --v2.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(ggrepel); library(patchwork); library(scales)
})

V2 <- "--v2" %in% commandArgs(TRUE)
NO_GNOMAD <- "--no-gnomad" %in% commandArgs(TRUE)

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, if (V2) "data_v2" else "data")
OUT_STEM <- paste0(if (V2) "figure2_v2" else "figure2", if (NO_GNOMAD) "_no_gnomad" else "")
# gnomAD-new is presented as a separate benchmark, not part of the established panel.
EXCLUDE_BENCHMARKS <- c("gnomAD", "gnomAD (chr20)")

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

# ================================================================= A heatmap
panel_A <- function() {
  df <- read_tsv(file.path(DATA, "cross_enrichment_at_0p95.tsv"), show_col_types = FALSE) |>
    mutate(bundle_label = ifelse(bundle_label == "ClinVar", "ClinVar balanced", bundle_label),
           bundle_order = ifelse(bundle_label == "ClinVar balanced", 5.5, bundle_order))
  full <- read_tsv(file.path(DATA, "cross_enrichment_full.tsv"),
                   show_col_types = FALSE) |> filter(bundle_label == "ClinVar")
  df <- bind_rows(df, full)
  if (NO_GNOMAD) df <- df |> filter(bundle_label != "gnomAD")
  df <- df |>
    filter(!bundle_label %in% EXCLUDE_BENCHMARKS) |>
    group_by(bundle_label) |>
    mutate(norm_value = value / max(value) * 100) |>
    ungroup()
  agg <- df |> group_by(model) |>
    summarise(mean_norm = mean(norm_value), .groups = "drop")
  df$model <- factor(df$model, levels = agg$model[order(-agg$mean_norm)])
  bl <- df |> distinct(bundle_label, bundle_order) |> arrange(bundle_order)
  df$bundle_label <- factor(df$bundle_label, levels = bl$bundle_label)
  df$cell_text <- sprintf("%d", as.integer(round(df$norm_value)))

  ggplot(df, aes(x = bundle_label, y = model, fill = norm_value)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = cell_text), size = (BS - 3) / .pt, colour = "black") +
    scale_fill_gradient(low = "#F7FBFF", high = "#4292C6", name = "% of best",
                        limits = c(NA, 100)) +
    scale_y_discrete(limits = rev) +
    labs(title = NULL, x = NULL, y = NULL, tag = "A") +
    theme_gg_eval(base_size = BS) +
    theme(aspect.ratio = NULL, plot.title = element_text(hjust = 0.5),
          axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1)) + tag_theme
}

# ================================================================= B win matrix
# DDD head-to-head tournament (enrichment @ top 5%). Rows/cols = 17 methods by
# the Copeland leaderboard (rank 1 = best, top-left). Upper triangle: cell = the
# row method's outcome vs the column method (paired one-sided test).
TIER_COLS <- c("***" = "#08519C", "**" = "#4292C6", "*" = "#C6DBEF", "ns" = "grey80")
TIER_LEVELS <- c("***", "**", "*", "ns")
panel_B <- function() {
  d <- read_tsv(file.path(DATA, "panelB_ddd_winmatrix.tsv"), show_col_types = FALSE,
                na = character())
  d$tier[d$tier == ""] <- NA
  ord <- unique(rbind(
    data.frame(label = d$row_label, rank = d$row_rank),
    data.frame(label = d$col_label, rank = d$col_rank)))
  ord <- ord[order(ord$rank), ]
  lev <- ord$label
  d$row_label <- factor(d$row_label, levels = rev(lev))
  d$col_label <- factor(d$col_label, levels = lev)
  d$tier <- factor(d$tier, levels = TIER_LEVELS)

  ggplot(d, aes(x = col_label, y = row_label, fill = tier)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_manual(values = TIER_COLS, na.value = "white", breaks = TIER_LEVELS,
                      labels = c("p < 0.001", "p < 0.01", "p < 0.05", "n.s."),
                      name = "Row outperforms column", drop = FALSE) +
    coord_fixed() +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE, title.position = "left",
                               title.vjust = 0.5)) +
    labs(title = NULL, x = NULL, y = NULL, tag = "B") +
    theme_gg_eval(base_size = BS) +
    theme(aspect.ratio = NULL, axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, size = BS - 5),
          axis.text.y = element_text(size = BS - 5),
          legend.position = "bottom",
          legend.title = element_text(size = BS - 4),
          legend.text = element_text(size = BS - 4)) + tag_theme
}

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
    labs(title = NULL, tag = "C",
         x = if (V2) "Enrichment @ top 5% of scores (ClinVar, balanced 40-60%)"
             else "Enrichment @ top 5% of scores (ClinVar balanced)",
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
    labs(title = NULL, tag = "D",
         x = "Benchmark coverage (% of best-covered method)",
         y = "Enrichment @ top 5% of scores (DDD)") +
    theme_gg_eval(base_size = BS) + theme(aspect.ratio = NULL) + tag_theme
}

# Wrap each panel as a standalone element so patchwork does NOT align axis-text
# widths/heights across panels (otherwise A's long method names widen C's y-axis
# gutter, and B's angled x labels deepen A's x-axis gutter).
W <- function(p) wrap_elements(full = p)
top <- W(panel_A()) | W(panel_B())
# C and D share one colour key (allele-freq training): collect a single legend
# on top of the C|D row.
bottom <- (panel_C() | panel_D()) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
final <- top / W(bottom)

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(OUT_STEM, ".png")), final, width = 14, height = 13.5, dpi = 150)
ggsave(file.path(here, paste0(OUT_STEM, ".pdf")), final, width = 14, height = 13.5)
cat(sprintf("Wrote %s.png and %s.pdf\n", OUT_STEM, OUT_STEM))
