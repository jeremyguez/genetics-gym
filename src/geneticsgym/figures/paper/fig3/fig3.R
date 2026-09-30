#!/usr/bin/env Rscript
# Figure 3 of the paper: a self-contained 2x2 composite (panels A-D).
#
# Reads ONLY from ./data/ (copied alongside this script), re-plots every panel
# from those flat tables, and assembles them with patchwork in the layout
#   A B
#   C D
# Independent of the rest of the repo: it runs on its own as long as ./data/ is
# present. See figure3_repro.md for the exact provenance of every data file and
# the commands that regenerate them from the raw evaluation table.
#
#   A  between-gene enrichment (gene mean)  vs  DDD variant enrichment@5%   (outer, VSM2)
#   B  within-gene enrichment               vs  DDD variant enrichment@5%   (outer, VSM2)
#   C  DDD FPR : exact between/within decomposition (all methods except SIFT, VSM2)
#   D  DDD TPR : exact between/within decomposition (all methods except SIFT, VSM2)
#
# This is the DDD version; the ClinVar counterpart is Extended Data Figure 5.
# The ProteinGym-vs-ClinVar/DDD Spearman scatters live in Extended Data Figure 6.
#
# Usage:   Rscript make_figure3.R
# Requires: ggplot2, patchwork, ggrepel, readr, dplyr, tidyr, scales.
# Outputs:  figure3.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(ggrepel); library(patchwork); library(scales)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")

# ----------------------------------------------------------- shared aesthetics
train_cols <- c(clinvar = "#d62728", other_clinical = "#ff7f0e", none = "#1f77b4")
train_labs <- c(clinvar = "ClinVar", other_clinical = "Other clinical",
                none = "No clinical labels")
tr_factor <- function(x) factor(x, levels = c("clinvar", "other_clinical", "none"))

# Generic coloured scatter (panels A,B): cross-model Pearson r annotated top-left,
# points coloured by ClinVar training-label leakage.
scatter <- function(df, xvar, yvar, xlab, ylab, tag) {
  r <- cor(df[[yvar]], df[[xvar]], method = "pearson")
  xlo <- min(df[[xvar]]); xhi <- max(df[[xvar]]); xpad <- 0.04 * (xhi - xlo)
  ylo <- min(df[[yvar]]); yhi <- max(df[[yvar]]); ypad <- 0.04 * (yhi - ylo)
  ggplot(df, aes(.data[[xvar]], .data[[yvar]])) +
    geom_smooth(method = "lm", se = FALSE, colour = "grey70", linewidth = 0.5) +
    geom_point(aes(colour = clinvar_training), size = 2.4) +
    geom_text_repel(aes(label = model), size = 3.3, max.overlaps = 20, seed = 1,
                    box.padding = 0.5, point.padding = 0.3, force = 2) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.6,
             label = sprintf("Pearson r = %.3f", r), size = 4, fontface = "bold") +
    scale_colour_manual(values = train_cols, labels = train_labs, drop = FALSE,
                        name = "Training/tuning labels",
                        guide = guide_legend(nrow = 1)) +
    coord_cartesian(xlim = c(xlo - xpad, xhi + xpad), ylim = c(ylo - ypad, yhi + ypad)) +
    labs(x = xlab, y = ylab, tag = tag) +
    theme_classic(base_size = 11) +
    theme(plot.tag = element_text(face = "bold", size = 13),
          plot.tag.position = "topleft",
          axis.title = element_text(size = 13.5),
          axis.text = element_text(size = 11.5))
}

# ------------------------------------------------------------------ A,B panels
cd <- read_tsv(file.path(DATA, "enrich_levels_cd.tsv"), show_col_types = FALSE) |>
  mutate(clinvar_training = tr_factor(clinvar_training))

pA <- scatter(cd, "gene_mean", "variant",
              "Between-gene enrichment @5% (gene mean)",
              "DDD variant enrichment @5% (outer)", "A")
pB <- scatter(cd, "within_gene", "variant",
              "Within-gene enrichment @5%",
              "DDD variant enrichment @5% (outer)", "B")

# ------------------------------------------------------------------ C,D panels
comp_levels <- c("gene_only", "within_only", "both", "neither")
comp_labs <- c(gene_only = "between-gene only", within_only = "within-gene only",
               both = "both axes (overlap)", neither = "interaction (neither alone)")
comp_cols <- setNames(c("#2E6CA4", "#E1A730", "#3B7A57", "#9B59B6"), comp_levels)
# All evaluated methods except SIFT: SIFT's FPR (~14%, ~4x the next) is a pure
# within-gene outlier that compresses the x-scale and dominates any variance
# summary, so it is dropped from these decomposition panels.
dec <- read_tsv(file.path(DATA, "fpr_exact_gw_decomp.tsv"), show_col_types = FALSE) |>
  filter(model != "SIFT")

stack <- function(metric, xlab, tag, sort_desc) {
  sub <- dec |> filter(.data$metric == !!metric)
  ord <- sub |> arrange(if (sort_desc) desc(total) else total)
  sub$model <- factor(sub$model, levels = ord$model)
  long <- sub |> select(model, all_of(comp_levels)) |>
    pivot_longer(-model, names_to = "comp", values_to = "value") |>
    mutate(comp = factor(comp, levels = rev(comp_levels)))
  ggplot(long, aes(value, model, fill = comp)) +
    geom_col(width = 0.72, colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = comp_cols, breaks = comp_levels, labels = comp_labs,
                      name = "Decomposition", guide = guide_legend(nrow = 1)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.02)),
                       labels = label_percent(accuracy = 0.1)) +
    labs(x = xlab, y = NULL, tag = tag) +
    theme_classic(base_size = 11) +
    theme(plot.tag = element_text(face = "bold", size = 13),
          plot.tag.position = "topleft",
          axis.title = element_text(size = 13.5),
          axis.text = element_text(size = 11.5))
}

pC <- stack("FPR", "FPR @ top 5% (selected negatives)", "C", sort_desc = TRUE)
pD <- stack("TPR", "TPR @ top 5% (selected positives)", "D", sort_desc = FALSE)

# ----------------------------------------------------------------- assemble
# Top row: enrichment scatters (A,B) with the shared "Training labels" legend.
# Bottom row: decomposition bars (C,D) with the decomposition legend. Wrapping
# each block with wrap_elements() isolates their internal axis layouts, so the
# wide model labels of C/D no longer shove the A y-axis title against the border.
scat <- (pA | pB) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top", legend.justification = "center",
        legend.text = element_text(size = 12), legend.title = element_text(size = 13),
        plot.margin = margin(4, 4, 4, 6))

bar <- (pC | pD) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.text = element_text(size = 12), legend.title = element_text(size = 13),
        plot.margin = margin(4, 4, 4, 6))

final <- wrap_elements(full = scat) / wrap_elements(full = bar) +
  plot_layout(heights = c(1, 1))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "figure3.png"), final, width = 11.5, height = 10.5, dpi = 150)
ggsave(file.path(here, "figure3.pdf"), final, width = 11.5, height = 10.5)
cat("Wrote figure3.png and figure3.pdf\n")
