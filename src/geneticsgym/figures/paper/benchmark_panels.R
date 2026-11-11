# Benchmark panels in the style of the preprint's Figure 1, shared by Figure 2a-d, Extended Data Figure 5 and the
# supplementary benchmark figures: one panel per benchmark, each method's value at its top-5% cutoff with its
# 95% CI, the methods in one order for every panel (their DDD rate ratio, best first).
#
# Reads data/benchmarks.tsv (merge, dataset, method, label, value, ci_low, ci_high), data/panels.tsv (dataset,
# title, ylab, in panel order) and data/method_order.tsv (label, in order).

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(patchwork)
})

# the preprint's colours for its six methods
SIX_COLOURS <- c("popEVE" = "#007BC3", "MisFit-S" = "#C7247B", "MPC" = "#B25D91",
                 "AlphaMissense" = "#EF7C12", "ESM-1v" = "#8FDA05", "PrimateAI-3D" = "#F4B95A")
SIX_SHORT <- c("AlphaMissense" = "AM", "PrimateAI-3D" = "PAI-3D")
BENCH_POPFREQ <- POPFREQ_LABELS
BENCH_POPFREQ_COLS <- c("Yes" = "#D55E00", "No" = "#0072B2")

read_benchmarks <- function(data) {
  list(tab = read_tsv(file.path(data, "benchmarks.tsv"), show_col_types = FALSE),
       panels = read_tsv(file.path(data, "panels.tsv"), show_col_types = FALSE),
       order = read_tsv(file.path(data, "method_order.tsv"), show_col_types = FALSE)$label)
}

# One panel, methods named on the x axis. The six preprint methods keep the preprint's colours and short names;
# otherwise the methods are coloured by allele-frequency training, as in Figure 2f.
bench_panel <- function(d, title, ylab, tag, order, base_size = 10) {
  six <- all(order %in% names(SIX_COLOURS))
  d <- d |> mutate(label = factor(label, levels = order),
                   popfreq = factor(ifelse(label %in% BENCH_POPFREQ, "Yes", "No"), levels = c("Yes", "No")))
  p <- ggplot(d, aes(label, value, colour = if (six) label else popfreq)) +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4) +
    geom_linerange(aes(ymin = ci_low, ymax = ci_high), linewidth = if (six) 0.6 else 0.45, na.rm = TRUE) +
    geom_point(size = if (six) 3.4 else 1.6, na.rm = TRUE) +
    scale_x_discrete(limits = order, labels = if (six) ifelse(order %in% names(SIX_SHORT), SIX_SHORT[order], order)
                     else waiver()) +
    labs(title = title, tag = tag, x = NULL, y = ylab) +
    theme_classic(base_size = base_size) +
    theme(plot.title = element_text(size = base_size + 0.5),
          plot.tag = element_text(face = "bold", size = base_size + 3))
  if (six) {
    p + scale_colour_manual(values = SIX_COLOURS, limits = order, name = NULL,
                            guide = guide_legend(nrow = 1, override.aes = list(size = 3.5))) +
      theme(axis.text.x = element_text(colour = "black", size = base_size - 2, margin = margin(t = 7)),
            axis.ticks.x = element_blank(), legend.text = element_text(size = base_size))
  } else {
    p + scale_colour_manual(values = BENCH_POPFREQ_COLS, name = "Trained/tuned on human allele freq.",
                            drop = FALSE) +
      theme(axis.text.x = element_text(angle = 60, hjust = 1, size = base_size - 2.5))
  }
}

# Panels of ``b`` (from read_benchmarks) for one merge, tagged from ``first_tag``.
bench_panels <- function(b, merge_ = "outer", first_tag = 1, base_size = 10) {
  tab <- b$tab |> filter(merge == merge_)
  lapply(seq_len(nrow(b$panels)), function(i) {
    p <- b$panels[i, ]
    bench_panel(filter(tab, dataset == p$dataset), p$title, p$ylab, LETTERS[first_tag + i - 1], b$order,
                base_size)
  })
}
