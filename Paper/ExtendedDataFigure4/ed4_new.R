#!/usr/bin/env Rscript
# GeneticsGym manuscript, Extended Data Fig. 4. Produced by `./render.sh ed4` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data Figure 4 (reorganized manuscript): the other datasets, in the style of figure2_vertical (methods on
# the y axis, best DDD enrichment at the top, names shown on the left column), two panels per row.
#
# Reads ONLY from ./data/ (written by prepare.py, ed4).
#
#   A  ASD enrichment     B  ASD observed / expected (gnomAD mutation rates)
#   C  CHD enrichment     D  CHD observed / expected
#   E  ASC enrichment     F  Epi25 enrichment
#
# Requires: ggplot2, patchwork, readr, dplyr.
# Outputs:  extended_data_figure4.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
source(file.path(here, "benchmark_panels.R"))
OUT_STEM <- "extended_data_figure4"

BS <- 19
tag_theme <- theme(plot.tag = element_text(face = "bold", size = 24), plot.tag.position = "topleft")
PANELS <- c(asd = "ASD", asd_oe = "ASD", chd = "CHD", chd_oe = "CHD", asc = "ASC", epi25 = "Epi25")
XLAB <- c(asd = "Enrichment", chd = "Enrichment", asc = "Enrichment", epi25 = "Enrichment",
          asd_oe = "Observed / expected", chd_oe = "Observed / expected")

b <- read_benchmarks(DATA)
tab <- b$tab |> filter(merge == "outer")
order <- b$order[b$order %in% tab$label]

panel_v <- function(ds, tag, show_methods) {
  d <- tab |> filter(dataset == ds) |>
    mutate(label = factor(label, levels = rev(order)),
           popfreq = factor(ifelse(label %in% BENCH_POPFREQ, "Yes", "No"), levels = c("Yes", "No")))
  ggplot(d, aes(value, label, colour = popfreq)) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.4) +
    geom_linerange(aes(xmin = ci_low, xmax = ci_high), linewidth = 0.6, na.rm = TRUE) +
    geom_point(size = 2.6, na.rm = TRUE) +
    scale_y_discrete(limits = rev(order), labels = short_name(rev(order))) +
    scale_colour_manual(values = BENCH_POPFREQ_COLS, name = "Incorporates genome-wide\npopulation constraint",
                        drop = FALSE) +
    labs(title = PANELS[[ds]], tag = tag, x = XLAB[[ds]], y = NULL) +
    theme_classic(base_size = BS) +
    theme(plot.title = element_text(size = BS + 0.5, hjust = 0.5),
          axis.text.y = if (show_methods) element_text(colour = "black", size = BS - 3, margin = margin(r = 6))
                        else element_blank(),
          axis.ticks.y = if (show_methods) element_line() else element_blank(),
          axis.text.x = element_text(size = BS - 2), axis.title.x = element_text(size = BS + 1))
}

panels <- Map(function(ds, i) panel_v(ds, letters[i], i %% 2 == 1) + tag_theme, names(PANELS), seq_along(PANELS))
final <- wrap_plots(panels, ncol = 2) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.title = element_text(size = BS + 1),
        legend.text = element_text(size = BS + 1))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(OUT_STEM, ".png")), final, width = 13, height = 19.5, dpi = 150)
ggsave(file.path(here, paste0(OUT_STEM, ".pdf")), final, width = 13, height = 19.5, device = cairo_pdf)
cat(sprintf("Wrote %s.png and %s.pdf\n", OUT_STEM, OUT_STEM))
