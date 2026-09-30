#!/usr/bin/env Rscript
# Extended Data Figure 7: what drives DDD TPR / FPR at the genome-wide top-5%
# operating point — numerator (selection, decomposed) vs denominator (coverage).
#
# Self-contained: reads ONLY ./data/num_denom_decomp.tsv (see
# extended_data_figure7_repro.md for provenance) and re-plots a 2x2 grid for the
# same methods shown in Figure 3 panels C/D (all evaluated methods except SIFT).
# Columns match the main figure: left = false/benign (FPR), right = true/pathogenic (TPR):
#   A  Numerator  - benign variants selected @ top 5% (drives FPR),
#                   stacked by the exact between/within decomposition
#   B  Numerator  - pathogenic variants selected @ top 5% (drives TPR), same stacks
#   C  Denominator- benign variants in cohort (per-method coverage)
#   D  Denominator- pathogenic variants in cohort (per-method coverage)
#
# Usage:   Rscript make_extended_data_figure7.R
# Requires: ggplot2, patchwork, readr, dplyr, tidyr, scales.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(patchwork); library(scales)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")

comp_levels <- c("gene_only", "within_only", "both", "neither")
comp_labs <- c(gene_only = "between-gene only", within_only = "within-gene only",
               both = "both axes (overlap)", neither = "interaction (neither alone)")
comp_cols <- setNames(c("#2E6CA4", "#E1A730", "#3B7A57", "#9B59B6"), comp_levels)
pos_col <- "#6B6B6B"; neg_col <- "#6B6B6B"

# All evaluated methods except SIFT (matching Figure 3 panels E/F): SIFT's benign
# selection (~32k within-gene) is a pure within-gene outlier that compresses the
# x-scale, so it is dropped here too.
d <- read_tsv(file.path(DATA, "num_denom_decomp.tsv"), show_col_types = FALSE) |>
  filter(model != "SIFT") |>
  mutate(numerator = both + gene_only + within_only + neither,
         rate = numerator / n_total)

# Per-metric model orders ("best" at top):
#  - A,C (FPR/benign): by benign selected (numerator) descending -> fewest
#    selected benign (best specificity) on top.
#  - B,D (TPR/pathogenic): by TPR rate ascending -> highest sensitivity on top.
ord_tpr <- d |> filter(metric == "TPR") |> arrange(rate) |> pull(model)
ord_fpr <- d |> filter(metric == "FPR") |> arrange(desc(numerator)) |> pull(model)

# ---- numerator panels (decomposed stacked counts) ----
num_panel <- function(metric_, title, tag, ord) {
  sub <- d |> filter(metric == metric_) |> mutate(model = factor(model, levels = ord))
  long <- sub |> select(model, all_of(comp_levels)) |>
    pivot_longer(-model, names_to = "comp", values_to = "value") |>
    mutate(comp = factor(comp, levels = rev(comp_levels)))
  rate <- sub |> select(model, numerator, n_total, rate)
  ggplot(long, aes(value, model, fill = comp)) +
    geom_col(width = 0.72, colour = "white", linewidth = 0.2) +
    geom_text(data = rate, aes(numerator, model, label = sprintf("%.1f%%", 100 * rate)),
              inherit.aes = FALSE, hjust = -0.12, size = 3) +
    scale_fill_manual(values = comp_cols, breaks = comp_levels, labels = comp_labs,
                      name = "Selection decomposition", guide = guide_legend(nrow = 1)) +
    scale_x_continuous(labels = label_number(scale_cut = cut_short_scale()),
                       expand = expansion(mult = c(0, 0.22))) +
    labs(title = title, x = "# variants selected @ top 5% (numerator)", y = NULL, tag = tag) +
    theme_classic(base_size = 11) +
    theme(plot.tag = element_text(face = "bold", size = 13), plot.tag.position = "topleft",
          plot.title = element_text(size = 11.5, face = "bold"),
          axis.title = element_text(size = 12), axis.text = element_text(size = 11))
}

# ---- denominator panels (cohort size = coverage) ----
den_panel <- function(metric_, title, tag, fill, ord) {
  sub <- d |> filter(metric == metric_) |> mutate(model = factor(model, levels = ord))
  ggplot(sub, aes(n_total, model)) +
    geom_col(width = 0.72, fill = fill) +
    geom_text(aes(label = label_number(scale_cut = cut_short_scale())(n_total)),
              hjust = -0.12, size = 3) +
    scale_x_continuous(labels = label_number(scale_cut = cut_short_scale()),
                       expand = expansion(mult = c(0, 0.18))) +
    labs(title = title, x = "# variants in cohort (denominator)", y = NULL, tag = tag) +
    theme_classic(base_size = 11) +
    theme(plot.tag = element_text(face = "bold", size = 13), plot.tag.position = "topleft",
          plot.title = element_text(size = 11.5, face = "bold"),
          axis.title = element_text(size = 12), axis.text = element_text(size = 11))
}

pA <- num_panel("FPR", "Benign selected (drives FPR)", "A", ord_fpr)
pB <- num_panel("TPR", "Pathogenic selected (drives TPR)", "B", ord_tpr)
pC <- den_panel("FPR", "Benign in cohort (coverage)", "C", neg_col, ord_fpr)
pD <- den_panel("TPR", "Pathogenic in cohort (coverage)", "D", pos_col, ord_tpr)

final <- (pA | pB) / (pC | pD) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.text = element_text(size = 11),
        legend.title = element_text(size = 12))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "extended_data_figure7.png"), final, width = 12.5, height = 9.5, dpi = 150)
ggsave(file.path(here, "extended_data_figure7.pdf"), final, width = 12.5, height = 9.5)
cat("Wrote extended_data_figure7.png and .pdf\n")
