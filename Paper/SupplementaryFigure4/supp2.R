#!/usr/bin/env Rscript
# GeneticsGym manuscript, Supplementary Fig. 4. Produced by `./render.sh supp4` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Supplementary figure: inner versus outer merge for the methods of Figure 2a-e and Extended Data Figure 5.
#   A-K  every benchmark with the inner merge (only the variants scored by every method), same style and
#        method order as the outer panels of Figure 2a-e and Extended Data Figure 5
#   L    change of each method's value from the outer to the inner merge, per benchmark; above each benchmark,
#        the largest change of a method's rank
#
# Reads ONLY from ./data/ (copied alongside this script).
# Requires: ggplot2, patchwork, readr, dplyr.
# Outputs:  supplementary_figure_inner_outer.{png,pdf} beside this script.

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
source(file.path(here, "benchmark_panels.R"))

b <- read_benchmarks(DATA)
plots <- bench_panels(b, "inner", base_size = 13)

delta <- b$tab |>
  select(merge, dataset, label, value) |>
  tidyr::pivot_wider(names_from = merge, values_from = value) |>
  filter(!is.na(inner), !is.na(outer)) |>
  group_by(dataset) |>
  mutate(change = inner / outer - 1,
         rank_shift = abs(rank(-inner, ties.method = "min") - rank(-outer, ties.method = "min"))) |>
  ungroup() |>
  left_join(b$panels |> select(dataset, title), by = "dataset") |>
  mutate(title = factor(title, levels = b$panels$title), label = factor(label, levels = b$order),
         popfreq = factor(ifelse(label %in% BENCH_POPFREQ, "Yes", "No"), levels = c("Yes", "No")))
shift <- delta |> group_by(title) |> summarise(max_shift = max(rank_shift), .groups = "drop")
pM <- ggplot(delta, aes(title, change, colour = popfreq, group = label)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_point(position = position_dodge(width = 0.75), size = 1.6) +
  geom_text(data = shift, aes(title, Inf, label = paste0("max rank\nshift: ", max_shift)), inherit.aes = FALSE,
            vjust = 1.1, size = 3, lineheight = 0.9) +
  scale_colour_manual(values = BENCH_POPFREQ_COLS, name = "Incorporates gene-level population constraint",
                      drop = FALSE) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = NULL, y = "Inner vs outer merge\n(change of the value)", tag = LETTERS[length(plots) + 1]) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.tag = element_text(face = "bold", size = 14),
        legend.position = "right")

grid <- wrap_plots(plots, ncol = 4) &
  theme(legend.position = "none", axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 10))
final <- wrap_elements(full = grid) / pM + plot_layout(heights = c(3, 1.1))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "supplementary_figure_inner_outer.png"), final, width = 16, height = 17, dpi = 150)
ggsave(file.path(here, "supplementary_figure_inner_outer.pdf"), final, width = 16, height = 17)
cat("Wrote supplementary_figure_inner_outer.png and .pdf\n")
