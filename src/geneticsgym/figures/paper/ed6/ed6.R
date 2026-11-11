#!/usr/bin/env Rscript
# Extended Data Figure 5 (ClinVar version of Figure 3): a self-contained 2x2
# composite (panels A-D). Figure 3 itself shows the DDD version; this is the
# ClinVar counterpart, identical construction with the ClinVar eval column.
#
# Reads ONLY from ./data/ (copied alongside this script), re-plots every panel
# from those flat tables, and assembles them with patchwork in the layout
#   A B
#   C D
# Independent of the rest of the repo: it runs on its own as long as ./data/ is
# present. See extended_data_figure5_repro.md for the exact provenance of every data file and
# the commands that regenerate them from the raw evaluation table.
#
#   A  between-gene enrichment (gene mean)  vs  ClinVar variant enrichment@5%   (outer, VSM2)
#   B  within-gene enrichment               vs  ClinVar variant enrichment@5%   (outer, VSM2)
#   C  ClinVar TPR : exact between/within decomposition, as shares of the TPR (all methods except SIFT)
#   D  ClinVar FPR : same for the FPR, in the order of C
#
# The ProteinGym-vs-ClinVar Spearman scatters (former panels A/B) moved to
# Extended Data Figure 6.
#
# Usage:   Rscript make_extended_data_figure5.R
# Requires: ggplot2, patchwork, ggrepel, readr, dplyr, tidyr, scales.
# Outputs:  extended_data_figure5.{png,pdf} beside this script.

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

# ----------------------------------------------------------- shared aesthetics
train_cols <- c(clinvar = "#d62728", other_clinical = "#ff7f0e", none = "#1f77b4")
train_labs <- c(clinvar = "ClinVar", other_clinical = "Other clinical",
                none = "No clinical labels")
tr_factor <- function(x) factor(x, levels = c("clinvar", "other_clinical", "none"))

# Generic coloured scatter (panels A,B): cross-model Pearson r annotated top-left,
# points coloured by ClinVar training-label leakage.
scatter <- function(df, xvar, yvar, xlab, ylab, tag) {
  constant_x <- diff(range(df[[xvar]])) < 1e-9
  r <- if (constant_x) NA else cor(df[[yvar]], df[[xvar]], method = "pearson")
  xlo <- min(df[[xvar]]); xhi <- max(df[[xvar]])
  xpad <- if (constant_x) 0.5 else 0.04 * (xhi - xlo)
  ylo <- min(df[[yvar]]); yhi <- max(df[[yvar]]); ypad <- 0.04 * (yhi - ylo)
  ggplot(df, aes(.data[[xvar]], .data[[yvar]])) +
    (if (constant_x) NULL else
       geom_smooth(method = "lm", se = FALSE, colour = "grey70", linewidth = 0.5)) +
    geom_point(aes(colour = clinvar_training), size = 2.4) +
    geom_text_repel(aes(label = model), size = 3.3, max.overlaps = 20, seed = 1,
                    box.padding = 0.5, point.padding = 0.3, force = 2) +
    annotate("text", x = if (constant_x) Inf else -Inf, y = Inf,
             hjust = if (constant_x) 1.05 else -0.1, vjust = 1.6,
             label = if (constant_x) "x = 1 for every method\n(by construction)"
                     else sprintf("Pearson r = %.3f", r),
             size = 4, fontface = "bold") +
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
              sprintf("Between-gene enrichment @%s (gene mean)", TOP_PCT),
              sprintf("ClinVar variant enrichment @%s (outer)", TOP_PCT), "A")
pB <- scatter(cd, "within_gene", "variant",
              sprintf("Within-gene enrichment @%s", TOP_PCT),
              sprintf("ClinVar variant enrichment @%s (outer)", TOP_PCT), "B")

# ------------------------------------------------------------------ E,F panels
bal <- read_tsv(file.path(DATA, "enrich_levels_balanced.tsv"), show_col_types = FALSE) |>
  mutate(clinvar_training = tr_factor(clinvar_training))
pE <- scatter(bal, "gene_mean", "variant",
              sprintf("Between-gene enrichment @%s (gene mean)", TOP_PCT),
              sprintf("Balanced ClinVar variant enrichment @%s", TOP_PCT), "E")
pF <- scatter(bal, "within_gene", "variant",
              sprintf("Within-gene enrichment @%s", TOP_PCT),
              sprintf("Balanced ClinVar variant enrichment @%s", TOP_PCT), "F")

# ------------------------------------------------------------------ C,D panels
# All evaluated methods except SIFT, as in Figure 3c,d.
source(file.path(here, "decomp_bars.R"))
dec <- read_tsv(file.path(DATA, "fpr_exact_gw_decomp.tsv"), show_col_types = FALSE) |>
  filter(model != "SIFT")
ord <- tpr_share_order(dec)
pC <- decomp_bars(dec, "TPR", sprintf("Share of the TPR @ top %s (TPR at right)", TOP_PCT), "C", ord)
pD <- decomp_bars(dec, "FPR", sprintf("Share of the FPR @ top %s (FPR at right)", TOP_PCT), "D", ord)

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

scat_bal <- (pE | pF) + plot_layout(guides = "collect") &
  theme(legend.position = "none", plot.margin = margin(4, 4, 4, 6))

final <- wrap_elements(full = scat) / wrap_elements(full = bar) / wrap_elements(full = scat_bal) +
  plot_layout(heights = c(1, 1, 0.9))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "extended_data_figure5.png"), final, width = 11.5, height = 15, dpi = 150)
ggsave(file.path(here, "extended_data_figure5.pdf"), final, width = 11.5, height = 15)
cat("Wrote extended_data_figure5.png and extended_data_figure5.pdf\n")
