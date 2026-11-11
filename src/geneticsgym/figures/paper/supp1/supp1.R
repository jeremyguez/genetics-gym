#!/usr/bin/env Rscript
# Supplementary figure: every benchmark with every method, outer merge, in the style of Figure 2a-d: each
# method's value at its top-5% cutoff with its 95% CI, the methods ordered by their DDD rate ratio and coloured
# by allele-frequency training.
#
# Reads ONLY from ./data/ (copied alongside this script).
# Requires: ggplot2, patchwork, readr, dplyr.
# Outputs:  supplementary_figure_all_methods.{png,pdf} beside this script.

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
source(file.path(here, "benchmark_panels.R"))

plots <- bench_panels(read_benchmarks(DATA), "outer", base_size = 11)
final <- wrap_plots(plots, ncol = 3, guides = "collect") & theme(legend.position = "bottom")

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "supplementary_figure_all_methods.png"), final, width = 14, height = 17, dpi = 150)
ggsave(file.path(here, "supplementary_figure_all_methods.pdf"), final, width = 14, height = 17)
cat("Wrote supplementary_figure_all_methods.png and .pdf\n")
