# 100% stacked bars of the exact between/within decomposition of the FPR or TPR at the top-5% cutoff, shared by
# Figure 3c,d and Extended Data Figure 6c,d: each bar is one method's rate split into its four parts, as shares
# of that rate, with the rate itself printed at the end of the bar. A dot before each bar marks whether the
# method was trained or tuned on human allele frequency.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(scales)
})

DECOMP_LEVELS <- c("gene_only", "within_only", "both", "neither")
DECOMP_LABELS <- c(gene_only = "between-gene only", within_only = "within-gene only",
                   both = "both axes (overlap)", neither = "interaction (neither alone)")
DECOMP_COLS <- setNames(c("#2E6CA4", "#E1A730", "#3B7A57", "#9B59B6"), DECOMP_LEVELS)
DECOMP_POPFREQ <- c("AlphaMissense", "MisFit-D", "MisFit-S", "M-CAP", "MPC", "gMVP", "PrimateAI-3D", "popEVE")

# Methods by their between-gene-only share of the TPR, largest at the top (factor levels, bottom first).
tpr_share_order <- function(dec) {
  dec |> filter(metric == "TPR") |> arrange(gene_only / total) |> pull(model)
}

decomp_bars <- function(dec, metric_, xlab, tag, order) {
  sub <- dec |> filter(metric == metric_, model %in% order) |>
    mutate(model = factor(model, levels = order),
           popfreq = factor(ifelse(model %in% DECOMP_POPFREQ, "Yes", "No"), levels = c("Yes", "No")))
  long <- sub |> select(model, total, all_of(DECOMP_LEVELS)) |>
    pivot_longer(all_of(DECOMP_LEVELS), names_to = "comp", values_to = "value") |>
    mutate(share = value / total, comp = factor(comp, levels = rev(DECOMP_LEVELS)))
  ggplot(long, aes(share, model)) +
    geom_col(aes(fill = comp), width = 0.72, colour = "white", linewidth = 0.2) +
    geom_point(data = sub, aes(x = -0.035, y = model, colour = popfreq), size = 2.2) +
    geom_text(data = sub, aes(x = 1.02, y = model, label = label_percent(accuracy = 0.1)(total)),
              hjust = 0, size = 3.6, colour = "grey25") +
    scale_fill_manual(values = DECOMP_COLS, breaks = DECOMP_LEVELS, labels = DECOMP_LABELS,
                      name = "Decomposition", guide = guide_legend(nrow = 1, order = 1)) +
    scale_colour_manual(values = c("Yes" = "#D55E00", "No" = "#0072B2"), drop = FALSE,
                        name = "Trained/tuned on human allele freq.", guide = guide_legend(order = 2)) +
    scale_x_continuous(limits = c(-0.06, 1.17), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0)),
                       labels = label_percent(accuracy = 1)) +
    labs(x = xlab, y = NULL, tag = tag) +
    theme_classic(base_size = 11) +
    theme(plot.tag = element_text(face = "bold", size = 13),
          plot.tag.position = "topleft",
          axis.title = element_text(size = 13.5),
          axis.text = element_text(size = 11.5))
}
