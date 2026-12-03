#!/usr/bin/env Rscript
# GeneticsGym manuscript, Fig. 3. Produced by `./render.sh fig3` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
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
#   C  DDD TPR : exact between/within decomposition, as shares of the TPR (all methods except SIFT),
#      methods by their between-gene-only share
#   D  between-gene-only share of the TPR, DDD vs ClinVar (all evaluated methods)
#
# This is the DDD version; the ClinVar counterpart, and the DDD FPR, are in Extended Data Figure 6.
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
source(file.path(here, "methods_meta.R"))

# ----------------------------------------------------------- shared aesthetics
train_cols <- c(clinvar = "#d62728", other_clinical = "#ff7f0e", none = "#1f77b4")
train_labs <- c(clinvar = "ClinVar", other_clinical = "Other clinical",
                none = "No clinical labels")
tr_factor <- function(x) factor(x, levels = c("clinvar", "other_clinical", "none"))

# Generic coloured scatter (panels A,B): cross-model Pearson r annotated top-left,
# points coloured by use of clinical labels.
scatter <- function(df, xvar, yvar, xlab, ylab, tag) {
  r <- cor(df[[yvar]], df[[xvar]], method = "pearson")
  xlo <- min(df[[xvar]]); xhi <- max(df[[xvar]]); xpad <- 0.04 * (xhi - xlo)
  ylo <- min(df[[yvar]]); yhi <- max(df[[yvar]]); ypad <- 0.04 * (yhi - ylo)
  xlo <- xlo - xpad; xhi <- xhi + xpad; ylo <- ylo - ypad; yhi <- yhi + ypad
  ggplot(df, aes(.data[[xvar]], .data[[yvar]])) +
    geom_smooth(method = "lm", se = FALSE, colour = "grey70", linewidth = 0.5) +
    geom_point(aes(colour = clinvar_training), size = 2.4) +
    geom_text_repel(aes(label = model), size = 3.3, max.overlaps = 20, seed = 1,
                    box.padding = 0.5, point.padding = 0.3, force = 2) +
    annotate("text", x = xlo, y = yhi, hjust = -0.05, vjust = 1,
             label = sprintf("r = %.2f", r), size = 4, fontface = "bold") +
    scale_colour_manual(values = train_cols, labels = train_labs, drop = FALSE,
                        name = "Training/tuning labels",
                        guide = guide_legend(nrow = 1)) +
    coord_cartesian(xlim = c(xlo, xhi), ylim = c(ylo, yhi)) +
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
              sprintf("DDD variant enrichment @%s (outer)", TOP_PCT), "a")
pB <- scatter(cd, "within_gene", "variant",
              sprintf("Within-gene enrichment @%s", TOP_PCT),
              sprintf("DDD variant enrichment @%s (outer)", TOP_PCT), "b")

# ------------------------------------------------------------------ C panel
# All evaluated methods except SIFT: SIFT's FPR (~14%, ~4x the next) is a pure
# within-gene outlier, so it is dropped from these decomposition panels.
source(file.path(here, "decomp_bars.R"))
dec <- read_tsv(file.path(DATA, "fpr_exact_gw_decomp.tsv"), show_col_types = FALSE) |>
  filter(model != "SIFT")
ord <- tpr_share_order(dec)
pC <- decomp_bars(dec, "TPR", sprintf("Share of the TPR @ top %s (TPR at right)", TOP_PCT), "c", ord)

# ------------------------------------------------------------------ D panel
# Between-gene-only share of the TPR, DDD vs ClinVar, all evaluated methods (SIFT included).
tpr_share <- function(f) {
  read_tsv(f, show_col_types = FALSE) |> filter(metric == "TPR") |>
    transmute(model, share = 100 * gene_only / total)
}
sh <- inner_join(tpr_share(file.path(DATA, "fpr_exact_gw_decomp.tsv")),
                 tpr_share(file.path(DATA, "fpr_exact_gw_decomp_clinvar.tsv")),
                 by = "model", suffix = c("_ddd", "_clinvar"))
sh <- mutate(sh, popfreq = factor(ifelse(model %in% DECOMP_POPFREQ, "Yes", "No"), levels = c("Yes", "No")))
r_sh <- cor(sh$share_ddd, sh$share_clinvar, method = "pearson")
lim <- c(0, 1.05 * max(sh$share_ddd, sh$share_clinvar))
pD <- ggplot(sh, aes(share_ddd, share_clinvar)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.5) +
  geom_point(aes(colour = popfreq), size = 2.4) +
  scale_colour_manual(values = c("Yes" = "#D55E00", "No" = "#0072B2"), guide = "none") +
  geom_text_repel(aes(label = model), size = 3.3, max.overlaps = 20, seed = 1,
                  box.padding = 0.5, point.padding = 0.3, force = 2) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.6,
           label = sprintf("r = %.2f", r_sh), size = 4, fontface = "bold") +
  coord_cartesian(xlim = lim, ylim = lim) +
  labs(x = sprintf("Between-gene-only share of the DDD TPR @%s (%%)", TOP_PCT),
       y = sprintf("Between-gene-only share\nof the ClinVar TPR @%s (%%)", TOP_PCT), tag = "d") +
  theme_classic(base_size = 11) +
  theme(plot.tag = element_text(face = "bold", size = 13),
        plot.tag.position = "topleft",
        axis.title = element_text(size = 13.5),
        axis.text = element_text(size = 11.5))

# ----------------------------------------------------------------- assemble
# Top row: enrichment scatters (A,B) with the shared "Training labels" legend.
# Bottom row: decomposition bars (C) with the decomposition legend, and the D scatter. Wrapping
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
