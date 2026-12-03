#!/usr/bin/env Rscript
# GeneticsGym manuscript, Extended Data Fig. 1. Produced by `./render.sh ed1` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data Figure 1 (reorganized manuscript): the data and computations of ed1.R (--no-gnomad), restyled to
# match figure1_new (one type scale, frameless legends, sentence-case labels, muted palette, CIs without end caps).
#
# Reads ONLY ./data/ (flat tables copied alongside this script).
#
#   A  most-used benchmark resources, restricted to the assessed methods (literature survey)
#   B  multiverse axis effects: mean ranking shift (1 - Kendall tau_b) between combos differing on one axis,
#      with the rate at which the top-ranked method changes (gnomAD combos excluded)
#
# Requires: ggplot2, patchwork, readr, dplyr, tidyr.
# Outputs:  extended_data_figure1_no_gnomad.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
OUT_STEM <- "extended_data_figure1_no_gnomad"

BS <- 23
INK <- "grey15"
nature_theme <- function() {
  theme_classic(base_size = BS) +
    theme(text = element_text(colour = INK),
          axis.text = element_text(colour = INK, size = BS - 3),
          axis.title = element_text(size = BS - 1),
          axis.line = element_line(linewidth = 0.4, colour = INK),
          axis.ticks = element_line(linewidth = 0.4, colour = INK),
          legend.text = element_text(size = BS - 3),
          legend.title = element_text(size = BS - 2),
          legend.background = element_blank(),
          legend.key = element_blank(),
          plot.margin = margin(8, 14, 8, 8))
}

# Literature `method` names of the scores assessed in this work; CADD 1.6 and 1.7 collapse to one method.
ASSESSED_LIT_METHODS <- c(
  "AlphaMissense", "ESM-1b", "ESM-1v", "EVE", "popEVE", "CPT-1", "GPN-MSA", "MisFit", "gMVP", "M-CAP",
  "PrimateAI-3D", "CADD 1.6", "CADD 1.7", "MPC", "PolyPhen2 HumVar and HumDiv models", "SIFT", "phyloP", "REVEL")
ASSESSED_CANON <- c("CADD 1.6" = "CADD", "CADD 1.7" = "CADD")

# --------------------------------------------------------------------------- A
panel_A <- function() {
  long_all <- read_csv(file.path(DATA, "extracted_benchmarks_long_normalized.csv"), show_col_types = FALSE)
  long <- long_all %>%
    filter(method %in% ASSESSED_LIT_METHODS) %>%
    mutate(method = recode(method, !!!ASSESSED_CANON))
  n_methods <- long %>% distinct(method) %>% nrow()
  plot_group <- c("ProteinGym" = "ProteinGym / MAVE", "MAVE_DMS" = "ProteinGym / MAVE",
                  "UniProt_humsavar" = "UniProt humsavar")
  TOP_N <- 8
  ONEOFF <- "Custom"
  base0 <- long %>%
    filter(!benchmark_source_norm %in% c("(unattached)", "")) %>%
    mutate(src = recode(benchmark_source_norm, !!!plot_group))
  # custom = any unmatched benchmark plus any named source used by one method of the whole survey
  singleton_named <- long_all %>%
    filter(!benchmark_source_norm %in% c("(unattached)", "", "custom")) %>%
    distinct(method, benchmark_source_norm) %>%
    count(benchmark_source_norm, name = "nm") %>%
    filter(nm == 1) %>%
    pull(benchmark_source_norm)
  base <- base0 %>% mutate(is_oneoff = benchmark_source_norm == "custom" | benchmark_source_norm %in% singleton_named)
  top_labels <- base %>%
    filter(!is_oneoff) %>%
    distinct(method, src) %>%
    count(src, name = "n") %>%
    arrange(desc(n), src) %>%
    slice_head(n = TOP_N) %>%
    pull(src)
  base <- base %>%
    mutate(disp = case_when(is_oneoff ~ ONEOFF, src %in% top_labels ~ src, TRUE ~ NA_character_)) %>%
    filter(!is.na(disp))
  metrics <- base %>%
    filter(metric_norm != "") %>%
    group_by(method, disp) %>%
    summarise(metrics = list(unique(metric_norm)), .groups = "drop") %>%
    mutate(sole_type = case_when(
      lengths(metrics) == 1 & vapply(metrics, function(m) m[1] == "AUROC", logical(1)) ~ "AUROC only",
      lengths(metrics) == 1 & vapply(metrics, function(m) m[1] == "Spearman", logical(1)) ~ "Spearman only",
      TRUE ~ "Other metrics"))
  typed <- base %>%
    distinct(method, disp) %>%
    left_join(metrics %>% select(method, disp, sole_type), by = c("method", "disp")) %>%
    mutate(sole_type = replace_na(sole_type, "Other metrics")) %>%
    count(disp, sole_type, name = "n") %>%
    group_by(disp) %>%
    mutate(pct = 100 * n / n_methods) %>%
    ungroup()
  ord <- typed %>%
    filter(disp != ONEOFF) %>%
    group_by(disp) %>%
    summarise(total = sum(pct), .groups = "drop") %>%
    arrange(desc(total)) %>%
    pull(disp)
  fill_ord <- c("AUROC only", "Spearman only", "Other metrics")
  typed <- typed %>% mutate(resource = factor(disp, levels = rev(c(ONEOFF, ord))),
                            sole_type = factor(sole_type, levels = fill_ord))
  totals <- typed %>% group_by(resource) %>% summarise(pct = sum(pct), .groups = "drop")
  fill_cols <- c("AUROC only" = "#08519C", "Spearman only" = "#6BAED6", "Other metrics" = "#DEEBF7")
  ggplot(typed, aes(pct, resource, fill = sole_type)) +
    geom_col(width = 0.72) +
    geom_text(data = totals, aes(pct, resource, label = sprintf("%.0f%%", pct)), inherit.aes = FALSE,
              hjust = -0.2, size = (BS - 3) / .pt, colour = INK) +
    scale_fill_manual(values = fill_cols, name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0)), limits = c(0, max(totals$pct) * 1.18)) +
    labs(y = NULL, x = "Assessed methods using the resource (%)") +
    nature_theme() +
    theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          legend.position = "inside", legend.position.inside = c(0.98, 0.04),
          legend.justification = c(1, 0), legend.key.size = unit(0.6, "cm"))
}

# --------------------------------------------------------------------------- B
MS_MIN_COMMON <- 4L
MS_AXES <- c("benchmark", "metric", "mode")
MS_AXIS_LAB <- c(benchmark = "Dataset", metric = "Metric", mode = "Merging scheme")

tau_dist <- function(a, b) {
  common <- intersect(names(a), names(b))
  if (length(common) < MS_MIN_COMMON) return(NA_real_)
  ra <- a[common]; rb <- b[common]
  if (length(unique(ra)) < 2 || length(unique(rb)) < 2) return(NA_real_)
  tau <- suppressWarnings(cor(ra, rb, method = "kendall"))
  if (is.na(tau)) NA_real_ else 1 - tau
}

panel_B <- function() {
  long <- read_tsv(file.path(DATA, "h2h_multiverse_ranks_long.tsv"), show_col_types = FALSE) %>%
    filter(pass_sig, benchmark != "gnomAD (chr20)") %>%
    select(combo, benchmark, mode, metric, method, rank)
  meta <- long %>% distinct(combo, benchmark, mode, metric) %>% arrange(combo)
  rank_of <- lapply(split(long, long$combo), function(s) setNames(s$rank, s$method))
  winner_changed <- function(a, b) !setequal(names(a)[a == min(a)], names(b)[b == min(b)])
  ofat_axis <- function(axis) {
    others <- setdiff(MS_AXES, axis)
    d <- numeric(0); wc <- logical(0)
    for (g in split(meta, interaction(meta[[others[1]]], meta[[others[2]]], drop = TRUE))) {
      cs <- g$combo
      if (length(cs) < 2) next
      for (i in seq_len(length(cs) - 1L)) for (j in (i + 1L):length(cs)) {
        di <- tau_dist(rank_of[[cs[i]]], rank_of[[cs[j]]])
        if (is.na(di)) next
        d <- c(d, di)
        wc <- c(wc, winner_changed(rank_of[[cs[i]]], rank_of[[cs[j]]]))
      }
    }
    tibble(axis = axis, mean_d = mean(d), se_d = sd(d) / sqrt(length(d)), winner_change_rate = mean(wc))
  }
  ofat <- bind_rows(lapply(MS_AXES, ofat_axis)) %>% mutate(axis_lab = MS_AXIS_LAB[axis])
  ofat <- ofat %>% mutate(axis_lab = factor(axis_lab, levels = ofat$axis_lab[order(-ofat$mean_d)]))
  fill_cols <- c("Dataset" = "#6E6E6E", "Metric" = "#ADADAD", "Merging scheme" = "#E3E3E3")
  ggplot(ofat, aes(axis_lab, mean_d, fill = axis_lab)) +
    geom_col(width = 0.62, colour = INK, linewidth = 0.3) +
    geom_linerange(aes(ymin = mean_d - se_d, ymax = mean_d + se_d), linewidth = 0.7, colour = INK) +
    geom_text(aes(y = mean_d + se_d, label = sprintf("Top method\nchanges: %.0f%%", 100 * winner_change_rate)),
              vjust = -0.25, size = (BS - 4) / .pt, lineheight = 0.9, colour = INK) +
    scale_fill_manual(values = fill_cols, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    labs(x = "Choice varied", y = expression("Mean ranking shift (1 " - tau[b] * ")")) +
    nature_theme() +
    theme(axis.ticks.x = element_blank())
}

# --------------------------------------------------------------------------- assembly
fig <- (panel_A() | panel_B()) + plot_layout(widths = c(1.1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 26, colour = "black"))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(OUT_STEM, ".png")), fig, width = 16, height = 7.5, dpi = 150, bg = "white")
ggsave(file.path(here, paste0(OUT_STEM, ".pdf")), fig, width = 16, height = 7.5, device = cairo_pdf)
cat(sprintf("Wrote %s.png and %s.pdf\n", OUT_STEM, OUT_STEM))
