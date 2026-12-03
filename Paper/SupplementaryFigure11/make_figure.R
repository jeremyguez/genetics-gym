#!/usr/bin/env Rscript
# GeneticsGym manuscript, Supplementary Fig. 11. Produced by `./render.sh supp11` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Supplementary Figure for the matching note (self-contained from ./data, built by analysis.py):
#   a  ratio of between- to within-gene enrichment on ClinVar vs ranks gained on DDD relative to ProteinGym
#   b  the same ratio vs ranks gained on DDD relative to balanced ClinVar

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(patchwork); library(ggrepel)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
DATA <- file.path(here, "data")
source(file.path(here, "figure_font.R"))

m <- read_tsv(file.path(DATA, "matching.tsv"), show_col_types = FALSE) |>
  mutate(constraint = factor(ifelse(gene_constraint, "Yes", "No"), levels = c("Yes", "No")))
st <- read_tsv(file.path(DATA, "stats.tsv"), show_col_types = FALSE)

panel <- function(yvar, contrast, ylab, tag) {
  s <- st |> filter(contrast == !!contrast, profile == "ratio_clinvar", subset == "all")
  p_txt <- if (s$p_perm < 0.001) "P < 0.001" else sprintf("P = %.3f", s$p_perm)
  ggplot(m, aes(ratio_clinvar, .data[[yvar]])) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
    geom_point(aes(colour = constraint), size = 2.4) +
    geom_text_repel(aes(label = label), size = 3.2, max.overlaps = 30, seed = 1,
                    box.padding = 0.45, point.padding = 0.25, force = 2, min.segment.length = 0.2) +
    annotate("text", x = 0, y = Inf, hjust = 0, vjust = 1.5, size = 4, fontface = "bold",
             label = sprintf("Spearman \u03c1 = %.2f (%s)", s$rho, p_txt)) +
    scale_x_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
    scale_colour_manual(values = c("Yes" = "#D55E00", "No" = "#0072B2"),
                        name = "Incorporates genome-wide population constraint") +
    labs(x = "Between- / within-gene enrichment on ClinVar", y = ylab, tag = tag) +
    theme_classic(base_size = 11) +
    theme(plot.tag = element_text(face = "bold", size = 13), axis.title = element_text(size = 12.5),
          axis.text = element_text(size = 11), legend.position = "bottom")
}

pA <- panel("gain_dd_vs_proteingym", "dd vs proteingym", "Ranks gained on DDD\nrelative to ProteinGym", "a")
pB <- panel("gain_dd_vs_clinvar_balanced", "dd vs clinvar_balanced",
            "Ranks gained on DDD\nrelative to balanced ClinVar", "b")
final <- (pA | pB) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(here, "supplementary_figure_matching.png"), final, width = 11.5, height = 5.4, dpi = 150)
ggsave(file.path(here, "supplementary_figure_matching.pdf"), final, width = 11.5, height = 5.4, device = cairo_pdf)
cat("Wrote supplementary_figure_matching.png and .pdf\n")
