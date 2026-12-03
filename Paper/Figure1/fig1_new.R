#!/usr/bin/env Rscript
# GeneticsGym manuscript, Fig. 1. Produced by `./render.sh fig1` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Figure 1 (reorganized manuscript): the data and computations of fig1.R (--no-gnomad), restyled to match Figure 2
# (one type scale, frameless legends, sentence-case labels, CIs without end caps).
#
# Reads ONLY ./data/ (flat tables copied alongside this script).
#
#   A  most-used benchmark resources        (literature survey)
#   B  claims of state of the art           (literature survey)
#   C  method rank range over the multiverse (h2h + outer + inner, significance-filtered, gnomAD excluded)
#   D  enrichment of the gene-level-only scores (publications, LOEUF)
#
# Requires: ggplot2, patchwork, readr, dplyr, tidyr, forcats.
# Outputs:  figure1_new.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(forcats); library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
OUT_STEM <- "figure1_new"

BS <- 21
INK <- "grey15"
CONSTRAINT_COL <- "#D55E00"   # gene-level population constraint, as in Figure 2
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

# --------------------------------------------------------------------------- A
panel_A <- function() {
  long <- read_csv(file.path(DATA, "extracted_benchmarks_long_normalized.csv"), show_col_types = FALSE)
  n_papers <- read_csv(file.path(DATA, "extracted.csv"), show_col_types = FALSE) %>% distinct(method) %>% nrow()
  plot_group <- c("ProteinGym" = "ProteinGym / MAVE", "MAVE_DMS" = "ProteinGym / MAVE",
                  "UniProt_humsavar" = "UniProt humsavar")
  TOP_N <- 8
  ONEOFF <- "Custom"
  base0 <- long %>%
    filter(!benchmark_source_norm %in% c("(unattached)", "")) %>%
    mutate(src = recode(benchmark_source_norm, !!!plot_group))
  # custom = a benchmark used once across the corpus: any unmatched benchmark plus any named source used by one method
  singleton_named <- base0 %>%
    filter(benchmark_source_norm != "custom") %>%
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
    mutate(pct = 100 * n / n_papers) %>%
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
    scale_x_continuous(expand = expansion(mult = c(0, 0)), limits = c(0, max(totals$pct) * 1.15)) +
    labs(y = NULL, x = "Papers using the resource (%)") +
    nature_theme() +
    theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          legend.position = "inside", legend.position.inside = c(0.98, 0.04),
          legend.justification = c(1, 0), legend.key.size = unit(0.55, "cm"))
}

# --------------------------------------------------------------------------- B
panel_B <- function() {
  df <- read_csv(file.path(DATA, "extracted.csv"), show_col_types = FALSE)
  bench_bin_ord <- c("1", "2", "3", "4+", "custom")
  bench_labels <- c("1", "2", "3", "4 or more", "Custom only")
  bench_fill <- c("1" = "#DEEBF7", "2" = "#9ECAE1", "3" = "#4292C6", "4+" = "#08306B", "custom" = "#B2182B")
  plot_group <- c("ProteinGym" = "Protein Gym / MAVE", "MAVE_DMS" = "Protein Gym / MAVE")
  bench_long <- read_csv(file.path(DATA, "extracted_benchmarks_long_normalized.csv"), show_col_types = FALSE) %>%
    filter(!benchmark_source_norm %in% c("(unattached)", "")) %>%
    mutate(src = recode(benchmark_source_norm, !!!plot_group),
           unit_id = if_else(benchmark_source_norm == "custom", paste0("custom::", benchmark_name), src))
  singleton_named <- bench_long %>%
    filter(benchmark_source_norm != "custom") %>%
    distinct(method, benchmark_source_norm) %>%
    count(benchmark_source_norm, name = "nm") %>%
    filter(nm == 1) %>%
    pull(benchmark_source_norm)
  per_method_bench <- bench_long %>%
    group_by(method) %>%
    summarise(n_bench = n_distinct(unit_id),
              has_reused_named = any(benchmark_source_norm != "custom" & !(benchmark_source_norm %in% singleton_named)),
              .groups = "drop")
  d6 <- df %>%
    left_join(per_method_bench, by = "method") %>%
    mutate(n_bench = coalesce(n_bench, 0L), has_reused_named = coalesce(has_reused_named, FALSE),
           claim = ifelse(grepl("insufficient", claims_sota, ignore.case = TRUE) | is.na(claims_sota) |
                            claims_sota == "", "NA", claims_sota),
           bench_bin = case_when(n_bench == 0 ~ "0",
                                 n_bench >= 1 & !has_reused_named ~ "custom",
                                 n_bench >= 4 ~ "4+",
                                 n_bench >= 1 ~ as.character(n_bench),
                                 TRUE ~ NA_character_)) %>%
    filter(claim %in% c("yes", "no")) %>%
    count(claim, bench_bin, name = "n") %>%
    mutate(pct = 100 * n / sum(n),
           claim = factor(claim, levels = c("yes", "no"), labels = c("Yes", "No")),
           bench_bin = factor(bench_bin, levels = bench_bin_ord))
  claim_tot <- d6 %>% group_by(claim) %>% summarise(pct = sum(pct), .groups = "drop")
  ggplot(d6, aes(claim, pct, fill = bench_bin)) +
    geom_col(width = 0.62, colour = "white", linewidth = 0.3) +
    geom_text(data = claim_tot, aes(claim, pct, label = sprintf("%.0f%%", pct)), inherit.aes = FALSE,
              vjust = -0.4, size = (BS - 3) / .pt, colour = INK) +
    scale_fill_manual(values = bench_fill, breaks = bench_bin_ord, labels = bench_labels, drop = FALSE,
                      name = "Number of\nbenchmarks used") +
    scale_y_continuous(expand = expansion(mult = c(0, 0)), limits = c(0, 100), breaks = seq(0, 100, 20)) +
    labs(x = "Claims state of the art", y = "Papers (%)") +
    nature_theme() +
    theme(axis.ticks.x = element_blank(),
          legend.position = "inside", legend.position.inside = c(0.98, 0.98),
          legend.justification = c(1, 1), legend.key.size = unit(0.55, "cm"))
}

# --------------------------------------------------------------------------- C
panel_C <- function() {
  summary <- read_tsv(file.path(DATA, "multiverse_ranks_summary_h2h_sig_no_gnomad.tsv"), show_col_types = FALSE)
  n_methods <- nrow(summary)
  summary <- summary %>%
    arrange(median_rank, best_rank) %>%
    mutate(method = fct_rev(fct_inorder(method)))
  points_df <- summary %>%
    select(method, best_rank, median_rank, worst_rank) %>%
    pivot_longer(c(best_rank, median_rank, worst_rank), names_to = "kind", values_to = "rank") %>%
    mutate(kind = factor(kind, levels = c("worst_rank", "median_rank", "best_rank"),
                         labels = c("Worst", "Median", "Best")))
  ggplot(summary, aes(y = method)) +
    geom_segment(aes(x = worst_rank, xend = best_rank, yend = method), linewidth = 0.7, colour = "grey75") +
    geom_point(data = points_df, aes(rank, method, shape = kind, fill = kind, size = kind, colour = kind),
               stroke = 0.6) +
    scale_shape_manual(values = c("Best" = 21, "Median" = 23, "Worst" = 21), name = "Rank") +
    scale_fill_manual(values = c("Best" = "#4292C6", "Median" = INK, "Worst" = "#B2182B"), name = "Rank") +
    scale_colour_manual(values = c("Best" = "#4292C6", "Median" = INK, "Worst" = "#B2182B"), name = "Rank") +
    scale_size_manual(values = c("Best" = 2.8, "Median" = 3.8, "Worst" = 2.8), name = "Rank") +
    scale_x_reverse(breaks = unique(c(1, seq(5, n_methods, by = 5), n_methods)),
                    limits = c(n_methods + 0.5, 0.5)) +
    labs(x = "Rank across benchmark choices", y = NULL) +
    nature_theme() +
    theme(axis.ticks.y = element_blank(), axis.text.y = element_text(size = 16), legend.position = "bottom")
}

# --------------------------------------------------------------------------- D
DS_ORDER <- c("ClinVar", "DDD", "ASD", "CHD", "SCHEMA", "Epi25", "ASC")
panel_D <- function() {
  bl <- read_tsv(file.path(DATA, "gene_baselines.tsv"), show_col_types = FALSE) %>%
    filter(dataset %in% DS_ORDER) %>%
    mutate(dataset = factor(dataset, levels = rev(DS_ORDER)),
           score = factor(score, levels = c("Publications", "Constraint (LOEUF)")),
           ci_low = if_else(ci_high - ci_low > 1e-9, ci_low, NA_real_))
  dodge <- position_dodge(width = 0.55)
  ggplot(bl, aes(enrichment, dataset, colour = score, group = score)) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
    geom_linerange(aes(xmin = ci_low, xmax = ci_high), linewidth = 0.7, position = dodge, na.rm = TRUE) +
    geom_point(size = 3, position = dodge) +
    scale_colour_manual(values = c("Publications" = "#6A51A3", "Constraint (LOEUF)" = CONSTRAINT_COL),
                        name = "Gene-level score only") +
    labs(x = "Enrichment at the top 5% of variants", y = NULL) +
    nature_theme() +
    theme(axis.ticks.y = element_blank(),
          legend.position = "inside", legend.position.inside = c(0.98, 0.04),
          legend.justification = c(1, 0))
}

# --------------------------------------------------------------------------- assembly
fig <- (panel_A() | panel_B()) / (panel_C() | panel_D()) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 24, colour = "black"))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(OUT_STEM, ".png")), fig, width = 16, height = 14.5, dpi = 150, bg = "white")
ggsave(file.path(here, paste0(OUT_STEM, ".pdf")), fig, width = 16, height = 14.5, device = cairo_pdf)
cat(sprintf("Wrote %s.png and %s.pdf\n", OUT_STEM, OUT_STEM))
