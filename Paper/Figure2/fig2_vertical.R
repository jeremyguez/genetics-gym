#!/usr/bin/env Rscript
# GeneticsGym manuscript, Fig. 2. Produced by `./render.sh fig2` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Figure 2 (reorganized manuscript), vertical variant: as fig2_new.R, with the benchmark panels A-D side by side and
# the methods on the y axis (best DDD enrichment at the top, names shown once, on A).
#
# Reads ONLY from ./data/ (copied alongside this script).
#
# Requires: ggplot2, ggrepel, patchwork, readr, dplyr, tidyr, scales.
# Outputs:  figure2_vertical.{png,pdf} beside this script.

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
OUT_STEM <- "figure2_vertical"

BS <- 19
tag_theme <- theme(plot.tag = element_text(face = "bold", size = 24), plot.tag.position = "topleft")
TYPE_COLS <- c("De novo" = "#882255", "Case–control" = "#CC6677", "Clinical" = "#44AA99",
               "Common variants" = "#88CCEE")

# ================================================================= A-D benchmarks, methods on y
source(file.path(here, "benchmark_panels.R"))

bench_panel_v <- function(d, title, xlab, tag, order, show_methods) {
  d <- d |> mutate(label = factor(label, levels = rev(order)),
                   popfreq = factor(ifelse(label %in% BENCH_POPFREQ, "Yes", "No"), levels = c("Yes", "No")))
  ggplot(d, aes(value, label, colour = popfreq)) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.4) +
    geom_linerange(aes(xmin = ci_low, xmax = ci_high), linewidth = 0.6, na.rm = TRUE) +
    geom_point(size = 2.6, na.rm = TRUE) +
    scale_y_discrete(limits = rev(order), labels = short_name(rev(order))) +
    scale_colour_manual(values = BENCH_POPFREQ_COLS, name = "Incorporates genome-wide\npopulation constraint",
                        drop = FALSE) +
    labs(title = title, tag = tag, x = xlab, y = NULL) +
    theme_classic(base_size = BS) +
    theme(plot.title = element_text(size = BS + 0.5, hjust = 0.5),
          axis.text.y = if (show_methods) element_text(colour = "black", size = BS - 3, margin = margin(r = 6))
                        else element_blank(),
          axis.ticks.y = if (show_methods) element_line() else element_blank(),
          axis.text.x = element_text(size = BS - 2), axis.title.x = element_text(size = BS + 1))
}

b <- read_benchmarks(DATA)
tab <- b$tab |> filter(merge == "outer")
order <- b$order[b$order %in% tab$label]
bench <- lapply(seq_len(nrow(b$panels)), function(i) {
  p <- b$panels[i, ]
  bench_panel_v(filter(tab, dataset == p$dataset), p$title, p$ylab, letters[i], order, i == 1) + tag_theme
})

# ================================================================= E ordination
source(file.path(here, "pcoa_panel.R"))

# ================================================================= F year-adjusted advantage
panel_F <- function(BS) {
  eff <- read_tsv(file.path(DATA, "panelF_popfreq_year.tsv"), show_col_types = FALSE) |>
    arrange(effect) |>
    mutate(title = factor(title, levels = title), type = factor(type, levels = names(TYPE_COLS)),
           sig = factor(ifelse(p_value < 0.05, "P < 0.05", "P ≥ 0.05"), levels = c("P < 0.05", "P ≥ 0.05")),
           lab = ifelse(p_value < 0.001, "P < 0.001", sprintf("P = %.3f", p_value)))
  xmax <- max(eff$ci_high) + 12
  ggplot(eff, aes(effect, title)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high, colour = type), width = 0, orientation = "y",
                  linewidth = 0.7) +
    geom_point(aes(colour = type, shape = sig), size = 3.6, fill = "white", stroke = 1.2) +
    geom_text(aes(x = xmax, label = lab), hjust = 1, size = BS / 3.6, colour = "grey30") +
    scale_colour_manual(values = TYPE_COLS, guide = "none") +
    scale_shape_manual(values = c("P < 0.05" = 16, "P ≥ 0.05" = 21), name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(min(eff$ci_low) - 0.5, xmax)) +
    labs(y = NULL, x = "Rank advantage of\nconstraint-based methods") +
    guides(shape = guide_legend(ncol = 1)) +
    theme_classic(base_size = BS) +
    theme(axis.text = element_text(colour = "black"))
}

# ================================================================= assembly
top <- wrap_plots(bench, nrow = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.title = element_text(size = BS + 1),
        legend.text = element_text(size = BS + 1))
BS_EF <- BS + 3
pE <- panel_pcoa(DATA, base_size = BS_EF) + labs(tag = "e") + tag_theme
pF <- panel_F(BS_EF) + labs(tag = "f") + tag_theme
bottom <- (pE | pF) + plot_layout(widths = c(1.9, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.title = element_text(size = BS_EF - 1),
        legend.text = element_text(size = BS_EF - 1))
final <- wrap_elements(full = top) / wrap_elements(full = bottom) + plot_layout(heights = c(1.5, 1.3))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(OUT_STEM, ".png")), final, width = 16, height = 19.5, dpi = 150)
ggsave(file.path(here, paste0(OUT_STEM, ".pdf")), final, width = 16, height = 19.5, device = cairo_pdf)
cat(sprintf("Wrote %s.png and %s.pdf\n", OUT_STEM, OUT_STEM))
