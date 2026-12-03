#!/usr/bin/env Rscript
# GeneticsGym manuscript, Supplementary Fig. 5. Produced by `./render.sh supp5` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Supplementary figure (formerly Extended Data Figure 5, with Figure 2b's DDD matrix): head-to-head win
# matrices of the benchmarks.
#
# Reads ONLY from ./data/winmatrix_grid.tsv and winmatrix_grid_full.tsv and rebuilds a grid of head-to-head
# "win matrices", one per benchmark.
#
# Each matrix: rows/cols are the 17 methods ordered by the Copeland leaderboard
# (rank 1 = best, top-left). Upper triangle only; cell = the row method's
# outcome vs the column method on enrichment @ top 5% (paired one-sided test).
#
# Usage:    Rscript supp3.R [--no-gnomad]
# Requires: ggplot2, patchwork, readr.
# Outputs:  supplementary_figure_h2h.{png,pdf} beside this script
#           (supplementary_figure_h2h_no_gnomad.* with --no-gnomad).

suppressPackageStartupMessages({
  library(readr); library(ggplot2); library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))

theme_gg_eval <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line  = element_line(colour = "black", linewidth = 0.4),
      axis.ticks = element_line(colour = "black", linewidth = 0.4),
      axis.text  = element_text(colour = "black"),
      plot.title = element_text(face = "plain", size = base_size, hjust = 0.5)
    )
}

TIER_COLS <- c("***" = "#08519C", "**" = "#4292C6", "*" = "#C6DBEF", "ns" = "grey80")
TIER_LEVELS <- c("***", "**", "*", "ns")

df <- read_tsv(file.path(DATA, "winmatrix_grid.tsv"), show_col_types = FALSE,
               na = character())
df$tier[df$tier == ""] <- NA
# Balanced ClinVar (this directory's run) goes last (panel I); full ClinVar comes from Paper/.
is_bal <- df$bench == "ClinVar"
df$bench[is_bal] <- "ClinVar balanced"
df$bench_order[is_bal] <- 9.5
full <- read_tsv(file.path(DATA, "winmatrix_grid_full.tsv"),
                 show_col_types = FALSE, na = character())
full <- full[full$bench == "ClinVar", ]
full$tier[full$tier == ""] <- NA
df <- rbind(df, full)
NO_GNOMAD <- "--no-gnomad" %in% commandArgs(TRUE)
if (NO_GNOMAD) df <- df[!grepl("^gnomAD", df$bench), ]
SUFFIX <- if (NO_GNOMAD) "_no_gnomad" else ""

one_matrix <- function(bench) {
  d <- df[df$bench == bench, ]
  ord <- unique(rbind(
    data.frame(label = d$row_label, rank = d$row_rank),
    data.frame(label = d$col_label, rank = d$col_rank)))
  ord <- ord[order(ord$rank), ]
  lev <- ord$label
  d$row_label <- factor(d$row_label, levels = rev(lev))
  d$col_label <- factor(d$col_label, levels = lev)
  d$tier <- factor(d$tier, levels = TIER_LEVELS)
  ggplot(d, aes(x = col_label, y = row_label, fill = tier)) +
    # show.legend = TRUE keeps a key for tiers absent from this panel, so every
    # panel yields the same legend and guides = "collect" merges them into one.
    geom_tile(colour = "white", linewidth = 0.3, show.legend = TRUE) +
    scale_fill_manual(values = TIER_COLS, na.value = "white",
                      breaks = TIER_LEVELS,
                      labels = c("p < 0.001", "p < 0.01", "p < 0.05", "n.s."),
                      name = "Row outperforms column", drop = FALSE) +
    coord_fixed() +
    labs(x = NULL, y = NULL, title = bench) +
    theme_gg_eval(base_size = 12) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 11.5),
          axis.text.y = element_text(size = 11.5),
          plot.title = element_text(size = 15),
          axis.line = element_blank(), axis.ticks = element_blank())
}

benches <- unique(df[order(df$bench_order), ]$bench)
plots <- lapply(benches, one_matrix)

fig <- wrap_plots(plots, ncol = 4, guides = "collect") +
  plot_annotation(
    tag_levels = "A",
    title = sprintf("Head-to-head win matrices \u2014 enrichment @ top %s (alpha = 0.05)", TOP_PCT),
    theme = theme(plot.title = element_text(hjust = 0.5, size = 16),
                  plot.tag = element_text(face = "bold", size = 16))
  ) & theme(legend.position = "bottom",
            legend.title = element_text(size = 13),
            legend.text = element_text(size = 12))

out_stem <- paste0("supplementary_figure_h2h", SUFFIX)
source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(out_stem, ".png")), fig,
       width = 18, height = 14.09, dpi = 150)
ggsave(file.path(here, paste0(out_stem, ".pdf")), fig,
       width = 18, height = 14.09, device = cairo_pdf)
cat(sprintf("Wrote %s.png and .pdf\n", out_stem))
