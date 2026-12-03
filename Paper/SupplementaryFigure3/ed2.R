#!/usr/bin/env Rscript
# GeneticsGym manuscript, Supplementary Fig. 3. Produced by `./render.sh supp3` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data Figure 2: method-rank concordance across evaluation modes.
#
# Reads ONLY from ./data/ and rebuilds the 2x2 rank-rank scatter from a single
# flat table, independent of the rest of the repo. See
# extended_data_figure2_repro.md for the provenance of the data file.
#
# Enrichment @ top 5% method rankings (n = 17 VEP models) compared across the
# three evaluation modes, head-to-head (h2h / "versus") always on the x-axis:
#   A  DDD      outer  vs head-to-head
#   B  DDD      inner  vs head-to-head
#   C  ClinVar  outer  vs head-to-head
#   D  ClinVar  inner  vs head-to-head
# Rank 1 = best, placed top-right (both axes reversed). Methods that move >= 2
# rank positions relative to head-to-head are highlighted + labelled.
#
# Usage:    Rscript make_extended_data_figure2.R
# Requires: ggplot2, ggrepel, patchwork, readr.
# Outputs:  extended_data_figure2.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr); library(ggplot2); library(ggrepel); library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))

# ---- vendored theme_gg_eval (from eval/figures_r/R/theme.R) -----------------
theme_gg_eval <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      aspect.ratio = 1,
      axis.line  = element_line(colour = "black", linewidth = 0.4),
      axis.ticks = element_line(colour = "black", linewidth = 0.4),
      axis.title = element_text(colour = "black"),
      axis.text  = element_text(colour = "black"),
      plot.title = element_text(face = "plain", size = base_size, hjust = 0.5)
    )
}

ACCENT <- "#C0392B"; BASE <- "#0072B2"

df <- read_tsv(file.path(DATA, "panel_ranks.tsv"), show_col_types = FALSE)
df$moved <- abs(df$h2h - df$ref) >= 2
N <- length(unique(df$method))

panel <- function(bench, comp) {
  d <- df[df$bench == bench & df$comparison == comp, ]
  rho <- suppressWarnings(cor(d$ref, d$h2h, method = "spearman"))
  ggplot(d, aes(x = h2h, y = ref)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey60", linewidth = 0.5) +
    geom_point(aes(colour = moved, size = moved)) +
    geom_text_repel(data = d[d$moved, ], aes(label = method),
                    size = 3.1, colour = "grey15", max.overlaps = Inf,
                    box.padding = 0.5, point.padding = 0.3,
                    min.segment.length = 0, segment.colour = "grey65",
                    segment.size = 0.25, seed = 1) +
    scale_colour_manual(values = c(`TRUE` = ACCENT, `FALSE` = BASE), guide = "none") +
    scale_size_manual(values = c(`TRUE` = 2.6, `FALSE` = 1.9), guide = "none") +
    scale_x_reverse(breaks = seq(1, N, 2), limits = c(N + 0.5, 0.5)) +
    scale_y_reverse(breaks = seq(1, N, 2), limits = c(N + 0.5, 0.5)) +
    annotate("label", x = N - 0.5, y = 1.5, label = sprintf("rho == %.3f", rho),
             parse = TRUE, size = 3.4, fill = "white", colour = "black",
             hjust = 0, vjust = 1) +
    coord_fixed() +
    labs(x = "head-to-head rank", y = paste0(comp, " rank"),
         title = sprintf("%s \u00b7 %s vs head-to-head", bench, comp)) +
    theme_gg_eval()
}

pA <- panel("DDD", "outer")
pB <- panel("DDD", "inner")
pC <- panel("ClinVar", "outer")
pD <- panel("ClinVar", "inner")

fig <- (pA | pB) / (pC | pD) +
  plot_annotation(
    tag_levels = "a",
    title = sprintf("Enrichment @ top %s \u2014 method-rank concordance across modes (n = %d)", TOP_PCT, N),
    caption = paste("Rank 1 = best (top-right). Red + labelled: rank moves",
                    "\u2265 2 positions vs head-to-head. Dashed: perfect agreement."),
    theme = theme(plot.title = element_text(hjust = 0.5, size = 13),
                  plot.caption = element_text(hjust = 0.5, size = 8.5, colour = "grey40"),
                  plot.tag = element_text(face = "bold", size = 16))
  )

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "extended_data_figure2.png"), fig,
       width = 8.6, height = 9.0, dpi = 200)
ggsave(file.path(here, "extended_data_figure2.pdf"), fig,
       width = 8.6, height = 9.0, device = cairo_pdf)
cat("Wrote extended_data_figure2.png and .pdf\n")
