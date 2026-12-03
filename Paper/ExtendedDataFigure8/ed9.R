#!/usr/bin/env Rscript
# GeneticsGym manuscript, Supplementary Fig. 12 (and the panels of Extended Data Fig. 8, assembled by ed8_4panels.R). Produced by `./render.sh supp12` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data Figure (gnomAD benchmark in context of the eight established benchmarks).
#
#   Panel A  multiverse ordination of Fig. 2e (pcoa_panel.R) with gnomAD added, in two versions:
#              projected: axes of Fig. 2e (eight established datasets), gnomAD bootstrap replicates projected on them
#              refit:     PCoA recomputed with the gnomAD combos included
#   Panel B  head-to-head win matrix on the binary gnomAD benchmark over the whole genome (enrichment @ top 5%,
#            paired one-sided test; side/gnomad_binary_vs_depletion/h2h_genome.py, which reproduces the chr20
#            matrix of `ggym compare` exactly, kept in data/winmatrix_gnomad_chr20.tsv). Same construction as the
#            Extended Data Figure 3 matrices, which show the 9 established benchmarks only.
#   Supplementary figure (Supplementary Note 6.6), panels a, b: binary gnomAD enrichment (whole genome; positive =
#            no rare allele observed in the new cohort) versus gnomAD depletion, both at the same top 5% of each
#            method, within genes (a) and genome-wide (b), log y axis, dashed least-squares line.
#
# Self-contained: reads ONLY from ./data/ (h2h_multiverse_ranks_long.tsv and pcoa_boot_ranks.tsv as in Fig. 2,
#   the gnomAD rows of the Extended Data Figure 3 win matrices, and binary_vs_depletion.tsv from
#   side/gnomad_binary_vs_depletion/compute_genome.py).
#
# Usage:    Rscript ed9.R
# Requires: ggplot2, patchwork, readr, dplyr, tidyr, ggrepel, scales.
# Outputs:  extended_data_figure_gnomad_{projected,refit}.{png,pdf} and
#           supplementary_figure_binary_vs_depletion.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})
set.seed(1)

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))

# --------------------------------------------------------------------------- #
# Panel A: ordination of Fig. 2e with gnomAD
# --------------------------------------------------------------------------- #
TYPE_COLS <- c("De novo" = "#882255", "Case–control" = "#CC6677", "Clinical" = "#44AA99",
               "Common variants" = "#88CCEE", "Population" = "#DDAA33")
source(file.path(here, "pcoa_panel.R"))
PCOA_VERSIONS <- list(projected = list(fit = PCOA_LAB, project = PCOA_GNOMAD),
                      refit = list(fit = c(PCOA_LAB, PCOA_GNOMAD), project = character(0)))

# --------------------------------------------------------------------------- #
# Panel B: identical to one Extended Data Figure 3 matrix, gnomAD rows
# --------------------------------------------------------------------------- #
TIER_COLS <- c("***" = "#08519C", "**" = "#4292C6", "*" = "#C6DBEF", "ns" = "grey80")
TIER_LEVELS <- c("***", "**", "*", "ns")

panel_B <- function() {
  d <- read_tsv(file.path(DATA, "winmatrix_gnomad.tsv"), show_col_types = FALSE,
                na = character())
  d$tier[d$tier == ""] <- NA
  ord <- unique(rbind(
    data.frame(label = d$row_label, rank = d$row_rank),
    data.frame(label = d$col_label, rank = d$col_rank)))
  ord <- ord[order(ord$rank), ]
  lev <- short_name(ord$label)
  d$row_label <- factor(short_name(d$row_label), levels = rev(lev))
  d$col_label <- factor(short_name(d$col_label), levels = lev)
  d$tier <- factor(d$tier, levels = TIER_LEVELS)
  ggplot(d, aes(x = col_label, y = row_label, fill = tier)) +
    geom_tile(colour = "white", linewidth = 0.3, show.legend = TRUE) +
    scale_fill_manual(values = TIER_COLS, na.value = "white",
                      breaks = TIER_LEVELS,
                      labels = c("p < 0.001", "p < 0.01", "p < 0.05", "n.s."),
                      name = "Row outperforms column", drop = FALSE) +
    coord_fixed() +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 22) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 19, colour = "black"),
          axis.text.y = element_text(size = 19, colour = "black"),
          axis.line = element_blank(), axis.ticks = element_blank(),
          legend.position = "bottom", legend.direction = "horizontal",
          legend.title = element_text(size = 20),
          legend.text = element_text(size = 19)) +
    guides(fill = guide_legend(title.position = "top", title.hjust = 0.5, nrow = 1))
}

# --------------------------------------------------------------------------- #
# Panels C, D: binary gnomAD enrichment versus gnomAD depletion
# --------------------------------------------------------------------------- #
source(file.path(here, "benchmark_panels.R"))
BVD <- read_tsv(file.path(DATA, "binary_vs_depletion.tsv"), show_col_types = FALSE) |>
  mutate(popfreq = factor(ifelse(method %in% POPFREQ_IDS, "Yes", "No"), levels = c("Yes", "No")),
         name = short_name(label))

panel_bvd <- function(sc, scope_label, base_size = 22) {
  d <- filter(BVD, scope == sc)
  ggplot(d, aes(depletion, enrichment, colour = popfreq)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey75", linewidth = 0.5,
                linetype = "dashed") +
    geom_point(size = 3.2) +
    geom_text_repel(aes(label = name), size = base_size / 3.6, show.legend = FALSE, seed = 1, max.overlaps = Inf,
                    box.padding = 0.3, min.segment.length = 0.2, segment.colour = "grey70") +
    annotate("text", x = Inf, y = min(d$enrichment), hjust = 1.05, vjust = 0, size = base_size / 3.4,
             label = sprintf("Pearson r = %.2f\nSpearman ρ = %.2f", cor(d$depletion, d$enrichment),
                             cor(d$depletion, d$enrichment, method = "spearman"))) +
    scale_y_continuous(trans = "log2") +
    scale_colour_manual(values = BENCH_POPFREQ_COLS, name = "Incorporates genome-wide\npopulation constraint",
                        drop = FALSE) +
    labs(x = sprintf("gnomAD depletion, top %s %s", TOP_PCT, scope_label),
         y = sprintf("Binary gnomAD enrichment, top %s", TOP_PCT)) +
    theme_classic(base_size = base_size) +
    theme(axis.text = element_text(colour = "black"), aspect.ratio = 1)
}

# --------------------------------------------------------------------------- #
# Assemble: A | B, once per ordination version; C | D as their own supplementary figure (panels a, b)
# --------------------------------------------------------------------------- #
tagit <- function(p, t) p + labs(tag = t) +
  theme(plot.tag = element_text(face = "bold", size = 32))
pCD <- (tagit(panel_bvd("wg", "within genes"), "a") | tagit(panel_bvd("gw", "genome-wide"), "b")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal") &
  guides(colour = guide_legend(title.position = "left", nrow = 1))
source(file.path(here, "ggym_panel.R")); ggym_panel()

supp_stem <- file.path(here, "supplementary_figure_binary_vs_depletion")
ggsave(paste0(supp_stem, ".png"), pCD, width = 19, height = 10.5, dpi = 200, bg = "white")
ggsave(paste0(supp_stem, ".pdf"), pCD, width = 19, height = 10.5, device = cairo_pdf)
cat("Wrote supplementary_figure_binary_vs_depletion.png and .pdf\n")

for (v in names(PCOA_VERSIONS)) {
  pA <- panel_pcoa(DATA, base_size = 22, fit = PCOA_VERSIONS[[v]]$fit, project = PCOA_VERSIONS[[v]]$project,
                   mark = PCOA_GNOMAD) +
    theme(legend.position = "bottom")
  # wrap_elements(): B has coord_fixed(), so aligning the two panels would shrink A
  final <- (wrap_elements(full = tagit(pA, "a")) |
            wrap_elements(full = tagit(panel_B(), "b"))) +
    plot_layout(widths = c(1.15, 1))
  out_stem <- paste0("extended_data_figure_gnomad_", v)
  ggsave(file.path(here, paste0(out_stem, ".png")), final, width = 19, height = 10, dpi = 200, bg = "white")
  ggsave(file.path(here, paste0(out_stem, ".pdf")), final, width = 19, height = 10, device = cairo_pdf)
  cat(sprintf("Wrote %s.png and .pdf\n", out_stem))
}
