#!/usr/bin/env Rscript
# GeneticsGym manuscript, Extended Data Fig. 3. Produced by `./render.sh ed3` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data Figure 3 (reorganized manuscript): benchmark metrics on DDD, in the style of figure2_vertical (methods
# on the y axis, best DDD enrichment at the top, names shown once, on A).
#
# Reads ONLY from ./data/ (written by prepare.py, ed3_metrics).
#
#   A  AUROC                      B  AUPRC
#   C  partial AUROC (FPR <= 5%)  D  observed / expected de novo counts at the top 5% (gnomAD mutation rates)
#   E  pairs of methods each metric resolves (paired gene bootstrap, one-sided P < 0.05)
#
# Requires: ggplot2, patchwork, readr, dplyr, tidyr.
# Outputs:  extended_data_figure3.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
source(file.path(here, "benchmark_panels.R"))
OUT_STEM <- "extended_data_figure3"

BS <- 19
tag_theme <- theme(plot.tag = element_text(face = "bold", size = 24), plot.tag.position = "topleft")
METRIC_LAB <- c(auroc = "AUROC", auprc = "AUPRC", pauc = "Partial AUROC", oe = "Observed / expected",
                enrichment = "Enrichment")
X_LAB <- c(auroc = "AUROC", auprc = "AUPRC", pauc = "Partial AUROC\n(FPR ≤ 5%)", oe = "O/E at the top 5%")

vals <- read_tsv(file.path(DATA, "ddd_metrics.tsv"), show_col_types = FALSE)
base <- read_tsv(file.path(DATA, "ddd_baselines.tsv"), show_col_types = FALSE)
order <- vals |> filter(metric == "enrichment") |> arrange(desc(value)) |> pull(label)

metric_panel <- function(m, tag, show_methods) {
  d <- vals |> filter(metric == m) |>
    mutate(label = factor(label, levels = rev(order)),
           popfreq = factor(ifelse(label %in% BENCH_POPFREQ, "Yes", "No"), levels = c("Yes", "No")))
  ggplot(d, aes(value, label, colour = popfreq)) +
    geom_vline(xintercept = base$baseline[base$metric == m], linetype = "dashed", linewidth = 0.4) +
    geom_linerange(aes(xmin = ci_low, xmax = ci_high), linewidth = 0.6, na.rm = TRUE) +
    geom_point(size = 2.6, na.rm = TRUE) +
    scale_y_discrete(limits = rev(order), labels = short_name(rev(order))) +
    scale_x_continuous(n.breaks = 4) +
    scale_colour_manual(values = BENCH_POPFREQ_COLS, name = "Incorporates genome-wide\npopulation constraint",
                        drop = FALSE) +
    labs(title = METRIC_LAB[[m]], tag = tag, x = X_LAB[[m]], y = NULL) +
    theme_classic(base_size = BS) +
    theme(plot.title = element_text(size = BS + 0.5, hjust = 0.5),
          axis.text.y = if (show_methods) element_text(colour = "black", size = BS - 3, margin = margin(r = 6))
                        else element_blank(),
          axis.ticks.y = if (show_methods) element_line() else element_blank(),
          axis.text.x = element_text(size = BS - 2), axis.title.x = element_text(size = BS + 1))
}

panels <- Map(metric_panel, c("auroc", "auprc", "pauc", "oe"), letters[1:4], c(TRUE, FALSE, FALSE, FALSE))
top <- wrap_plots(lapply(panels, `+`, tag_theme), nrow = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.title = element_text(size = BS + 1),
        legend.text = element_text(size = BS + 1))

# ================================================================= E pairs resolved
pr <- read_tsv(file.path(DATA, "ddd_pairs_resolved.tsv"), show_col_types = FALSE)
SET_LAB <- c(all = sprintf("All %d pairs", pr$n_all[1]), top9 = sprintf("%d pairs among the nine\nleading methods",
                                                                        pr$n_top9[1]))
pe <- pr |>
  pivot_longer(c(resolved_all, resolved_top9), names_to = "set", values_to = "resolved") |>
  mutate(set = factor(sub("resolved_", "", set), levels = c("all", "top9")),
         n = ifelse(set == "all", n_all, n_top9), pct = 100 * resolved / n,
         metric = factor(METRIC_LAB[metric], levels = rev(METRIC_LAB[c("auroc", "auprc", "pauc", "enrichment", "oe")])))
SET_COLS <- c(all = "#4D4D4D", top9 = "#BDBDBD")
pE <- ggplot(pe, aes(pct, metric, fill = set)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.75) +
  geom_text(aes(label = sprintf("%d/%d", resolved, n)), position = position_dodge(width = 0.78),
            hjust = -0.12, size = (BS - 3) / .pt, colour = "grey15") +
  scale_fill_manual(values = SET_COLS, labels = SET_LAB, name = NULL, breaks = c("all", "top9")) +
  scale_x_continuous(limits = c(0, 112), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
  labs(x = "Pairs of methods resolved on DDD (%)", y = NULL, tag = "e") +
  theme_classic(base_size = BS + 1) +
  theme(axis.text.y = element_text(colour = "black", size = BS), axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = BS - 2), legend.position = "right",
        legend.text = element_text(size = BS - 1), legend.key.spacing.y = unit(0.4, "cm"),
        legend.key.size = unit(0.6, "cm"), legend.key.justification = "center") +
  tag_theme

bottom <- (plot_spacer() | pE | plot_spacer()) + plot_layout(widths = c(0.08, 1, 0.08))
final <- wrap_elements(full = top) / wrap_elements(full = bottom) + plot_layout(heights = c(1.55, 1))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(OUT_STEM, ".png")), final, width = 16, height = 13, dpi = 150)
ggsave(file.path(here, paste0(OUT_STEM, ".pdf")), final, width = 16, height = 13, device = cairo_pdf)
cat(sprintf("Wrote %s.png and %s.pdf\n", OUT_STEM, OUT_STEM))
