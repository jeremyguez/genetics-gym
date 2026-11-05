#!/usr/bin/env Rscript
# Extended Data Figure 5: the benchmarks not shown in Figure 2a-d, in the same style: the six methods of the
# preprint at their top-5% cutoff with 95% CIs, outer merge, ordered by their DDD rate ratio. The last panel is
# DDD again, measured by the observed / expected ratio of de novo variants instead of the rate ratio.
#
# Reads ONLY from ./data/ (copied alongside this script).
# Requires: ggplot2, patchwork, readr, dplyr.
# Outputs:  extended_data_figure5.{png,pdf} beside this script.

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "benchmark_panels.R"))

plots <- bench_panels(read_benchmarks(DATA), "outer", base_size = 11)
final <- wrap_plots(plots, ncol = 4, guides = "collect") & theme(legend.position = "right")

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "extended_data_figure5.png"), final, width = 13, height = 6.5, dpi = 150)
ggsave(file.path(here, "extended_data_figure5.pdf"), final, width = 13, height = 6.5)
cat("Wrote extended_data_figure5.png and .pdf\n")
