#!/usr/bin/env Rscript
# Figure 1 of the paper: a self-contained 2x2 composite (panels A-D).
#
# Self-contained for plotting: reads ONLY ./data/ (flat tables copied alongside
# this script) and writes figure1.{pdf,png}, with no access to the rest of the
# repo or any database. See figure1_repro.md / provenance/ for how ./data/ was
# produced.
#
#   Panel A  most-used benchmark resources        (literature survey, opus run)
#   Panel B  claims of state-of-the-art           (literature survey, opus run)
#   Panel C  method rank sensitivity (multiverse) (this work; h2h + outer + inner,
#            significance-filtered multiverse -- multiverse_ranks_summary_h2h_sig.tsv)
#   Panel D  enrichment of gene-level-only scores (publications, LOEUF), formerly Extended Data Fig. 3c
#
# Usage:  Rscript make_figure1.R               # 10 benchmarks
#         Rscript make_figure1.R --no-gnomad    # 9 benchmarks (gnomAD excluded)
# Requires: ggplot2, patchwork, readr, dplyr, tidyr, forcats.
# Outputs: figure1.{pdf,png} (or figure1_no_gnomad.{pdf,png}) beside this script.
#
# --no-gnomad reads multiverse_ranks_summary_h2h_sig_no_gnomad.tsv for panel C
# (aggregate_ranks_h2h.py --pattern h2h_main_out, i.e. the 9 non-gnomAD bundles).

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(forcats)
  library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
NO_GNOMAD <- "--no-gnomad" %in% commandArgs(TRUE)
SUFFIX <- if (NO_GNOMAD) "_no_gnomad" else ""

# --------------------------------------------------------------------------- #
# Panel A — most-used benchmark resources (ported from plot_top_benchmarks.R)
# --------------------------------------------------------------------------- #
panel_A <- function() {
  long <- read_csv(file.path(DATA, "extracted_benchmarks_long_normalized.csv"),
                   show_col_types = FALSE)
  n_papers <- read_csv(file.path(DATA, "extracted.csv"), show_col_types = FALSE) %>%
    distinct(method) %>% nrow()

  plot_group <- c("ProteinGym" = "Protein Gym / MAVE", "MAVE_DMS" = "Protein Gym / MAVE")
  TOP_N <- 8
  ONEOFF <- "Custom"

  base0 <- long %>%
    filter(!benchmark_source_norm %in% c("(unattached)", "")) %>%
    mutate(src = recode(benchmark_source_norm, !!!plot_group))

  # custom = benchmark used a single time across the corpus: any unmatched
  # benchmark (bespoke, by construction unique) plus any named source used by
  # exactly one method.
  singleton_named <- base0 %>%
    filter(benchmark_source_norm != "custom") %>%
    distinct(method, benchmark_source_norm) %>%
    count(benchmark_source_norm, name = "nm") %>%
    filter(nm == 1) %>%
    pull(benchmark_source_norm)

  base <- base0 %>%
    mutate(is_oneoff = benchmark_source_norm == "custom" |
                       benchmark_source_norm %in% singleton_named)

  # top-N most-reused NAMED sources (custom excluded from the ranking)
  top_labels <- base %>%
    filter(!is_oneoff) %>%
    distinct(method, src) %>%
    count(src, name = "n") %>%
    arrange(desc(n), src) %>%
    slice_head(n = TOP_N) %>%
    pull(src)

  # display group: Custom, else a top-N named source, else dropped
  # (no "other" catch-all bar)
  base <- base %>%
    mutate(disp = case_when(
      is_oneoff          ~ ONEOFF,
      src %in% top_labels ~ src,
      TRUE                ~ NA_character_
    )) %>%
    filter(!is.na(disp))

  metrics <- base %>%
    filter(metric_norm != "") %>%
    group_by(method, disp) %>%
    summarise(metrics = list(unique(metric_norm)), .groups = "drop") %>%
    mutate(
      sole_type = case_when(
        lengths(metrics) == 1 & vapply(metrics, function(m) m[1] == "AUROC", logical(1))
          ~ "only AUROC",
        lengths(metrics) == 1 & vapply(metrics, function(m) m[1] == "Spearman", logical(1))
          ~ "only Spearman",
        TRUE ~ "other"
      )
    )

  users <- base %>% distinct(method, disp)

  typed <- users %>%
    left_join(metrics %>% select(method, disp, sole_type),
              by = c("method", "disp")) %>%
    mutate(sole_type = replace_na(sole_type, "other")) %>%
    count(disp, sole_type, name = "n") %>%
    group_by(disp) %>%
    mutate(pct = 100 * n / n_papers) %>%
    ungroup()

  # Custom pinned first (top of chart), then top-N by decreasing share
  ord <- typed %>%
    filter(disp != ONEOFF) %>%
    group_by(disp) %>%
    summarise(total = sum(pct), .groups = "drop") %>%
    arrange(desc(total)) %>%
    pull(disp)
  lev <- c(ONEOFF, ord)
  fill_ord <- c("only AUROC", "only Spearman", "other")
  typed <- typed %>%
    mutate(
      resource = factor(disp, levels = rev(lev)),
      sole_type = factor(sole_type, levels = fill_ord)
    )
  totals <- typed %>% group_by(resource) %>%
    summarise(pct = sum(pct), .groups = "drop")
  fill_cols <- c("only AUROC" = "#2166AC", "only Spearman" = "#4393C3",
                 "other" = "#D1E5F0")

  ggplot(typed, aes(x = resource, y = pct, fill = sole_type)) +
    geom_col(width = 0.7) +
    geom_text(data = totals,
              aes(x = resource, y = pct, label = sprintf("%.0f%%", pct)),
              inherit.aes = FALSE, hjust = -0.15, size = 6) +
    scale_fill_manual(values = fill_cols, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15)),
                       limits = c(0, max(totals$pct) * 1.15)) +
    coord_flip() +
    labs(x = NULL, y = "Papers using the benchmark resource (%)",
         title = NULL) +
    theme_classic(base_size = 19) +
    theme(
      axis.text.y  = element_text(size = 17),
      axis.text.x  = element_text(size = 16),
      axis.title.x = element_text(size = 18),
      plot.margin  = margin(10, 16, 10, 10),
      legend.position      = c(0.98, 0.02),
      legend.justification = c(1, 0),
      legend.background    = element_rect(fill = "white", color = "black", linewidth = 0.3),
      legend.key.size      = unit(0.8, "cm"),
      legend.text          = element_text(size = 15),
      legend.title         = element_blank()
    ) +
    guides(fill = guide_legend(nrow = 3, byrow = FALSE))
}

# --------------------------------------------------------------------------- #
# Panel B — claims state of the art (ported from plot_extraction_categories.R)
# --------------------------------------------------------------------------- #
panel_B <- function() {
  df <- read_csv(file.path(DATA, "extracted.csv"), show_col_types = FALSE)
  n_papers <- nrow(df)

  bench_bin_ord <- c("1", "2", "3", "4+", "custom")
  bench_fill <- c("1" = "#C6DBEF", "2" = "#6BAED6",
                  "3" = "#2171B5", "4+" = "#08306B", "custom" = "#D7301F")
  claim_ord <- c("yes", "no")

  plot_group <- c("ProteinGym" = "Protein Gym / MAVE", "MAVE_DMS" = "Protein Gym / MAVE")
  bench_long <- read_csv(file.path(DATA, "extracted_benchmarks_long_normalized.csv"),
                         show_col_types = FALSE) %>%
    filter(!benchmark_source_norm %in% c("(unattached)", "")) %>%
    mutate(
      src = recode(benchmark_source_norm, !!!plot_group),
      unit_id = if_else(benchmark_source_norm == "custom",
                        paste0("custom::", benchmark_name), src)
    )

  # named sources used by a single method count as custom (same notion as panel A)
  singleton_named <- bench_long %>%
    filter(benchmark_source_norm != "custom") %>%
    distinct(method, benchmark_source_norm) %>%
    count(benchmark_source_norm, name = "nm") %>%
    filter(nm == 1) %>%
    pull(benchmark_source_norm)

  # a benchmark is reused-named if its source is named AND shared by >=2 methods;
  # methods with no reused-named benchmark are "custom".
  per_method_bench <- bench_long %>%
    group_by(method) %>%
    summarise(n_bench = n_distinct(unit_id),
              has_reused_named = any(benchmark_source_norm != "custom" &
                                     !(benchmark_source_norm %in% singleton_named)),
              .groups = "drop")

  d6 <- df %>%
    left_join(per_method_bench, by = "method") %>%
    mutate(
      n_bench = coalesce(n_bench, 0L),
      has_reused_named = coalesce(has_reused_named, FALSE),
      claim = ifelse(grepl("insufficient", claims_sota, ignore.case = TRUE) |
                       is.na(claims_sota) | claims_sota == "", "NA", claims_sota),
      bench_bin = case_when(
        n_bench == 0 ~ "0",
        n_bench >= 1 & !has_reused_named ~ "custom",
        n_bench >= 4 ~ "4+",
        n_bench >= 1 ~ as.character(n_bench),
        TRUE ~ NA_character_
      )
    ) %>%
    filter(claim %in% c("yes", "no")) %>%
    count(claim, bench_bin, name = "n")
  # renormalise over papers with a determinate claim (yes/no) so the two
  # columns sum to 100% (NA/insufficient papers are excluded entirely).
  d6 <- d6 %>% mutate(pct = 100 * n / sum(n))

  claim_tot <- d6 %>% group_by(claim) %>%
    summarise(pct = sum(pct), .groups = "drop")
  d6 <- d6 %>% mutate(claim = factor(claim, levels = claim_ord),
                      bench_bin = factor(bench_bin, levels = bench_bin_ord))
  claim_tot <- claim_tot %>% mutate(claim = factor(claim, levels = claim_ord))

  ggplot(d6, aes(x = claim, y = pct, fill = bench_bin)) +
    geom_col(width = 0.7, color = "grey35", linewidth = 0.15) +
    geom_text(data = claim_tot,
              aes(x = claim, y = pct, label = sprintf("%.1f%%", pct)),
              inherit.aes = FALSE, vjust = -0.25, size = 6) +
    scale_fill_manual(values = bench_fill, name = "Number of Benchmarks",
                      breaks = bench_bin_ord, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0)),
                       limits = c(0, min(100, max(claim_tot$pct) * 1.2)),
                       breaks = pretty) +
    labs(x = "Claims state of the art", y = "% of papers",
         title = NULL, subtitle = NULL) +
    theme_classic(base_size = 19) +
    theme(
      axis.text.x   = element_text(size = 17, angle = 0, hjust = 0.5),
      axis.text.y   = element_text(size = 16),
      axis.title    = element_text(size = 18),
      plot.margin   = margin(10, 10, 10, 10),
      legend.position = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.background = element_rect(fill = "white", color = "black", linewidth = 0.3),
      legend.key.size = unit(0.8, "cm"),
      legend.text  = element_text(size = 15),
      legend.title = element_text(size = 16)
    )
}

# --------------------------------------------------------------------------- #
# Panel C — multiverse rank range (ported from plot_rank_range.R)
# --------------------------------------------------------------------------- #
panel_C <- function() {
  summary <- read_tsv(file.path(DATA, paste0("multiverse_ranks_summary_h2h_sig", SUFFIX, ".tsv")),
                      show_col_types = FALSE)
  n_methods <- nrow(summary)
  n_combos  <- summary$n_combos[1]

  summary <- summary %>%
    arrange(median_rank, best_rank) %>%
    mutate(method = fct_rev(fct_inorder(method)))

  points_df <- summary %>%
    select(method, best_rank, median_rank, worst_rank) %>%
    pivot_longer(cols = c(best_rank, median_rank, worst_rank),
                 names_to = "kind", values_to = "rank") %>%
    mutate(kind = factor(kind,
             levels = c("best_rank", "median_rank", "worst_rank"),
             labels = c("Best rank", "Median", "Worst rank")))

  ggplot(summary, aes(y = method)) +
    geom_segment(aes(x = worst_rank, xend = best_rank, yend = method),
                 linewidth = 0.8, colour = "grey55") +
    geom_point(data = points_df, aes(x = rank, y = method, colour = kind),
               size = 4) +
    scale_colour_manual(name = NULL,
      values = c("Best rank" = "red", "Median" = "black", "Worst rank" = "blue")) +
    scale_x_reverse(breaks = seq(1, n_methods, by = 1),
                    limits = c(n_methods + 0.5, 0.5)) +
    labs(title = NULL, x = "rank", y = NULL) +
    theme_classic(base_size = 19) +
    theme(
      axis.text   = element_text(size = 16),
      axis.title.x = element_text(size = 18),
      legend.position = "bottom",
      legend.text = element_text(size = 16),
      legend.key.size = unit(0.8, "cm")
    )
}

# --------------------------------------------------------------------------- #
# Panel D — enrichment of scores that only know the gene (publications, LOEUF),
# formerly Extended Data Figure 3c
# --------------------------------------------------------------------------- #
DS_COLS <- c("ClinVar", "ClinVar balanced", "DDD", "ASD", "CHD", "Genebass", "SCHEMA", "Epi25", "ASC")
panel_D <- function() {
  bl <- read_tsv(file.path(DATA, "gene_baselines.tsv"), show_col_types = FALSE) %>%
    mutate(dataset = factor(dataset, levels = rev(DS_COLS)),
           ci_low = if_else(ci_high - ci_low > 1e-9, ci_low, NA_real_))
  dodge <- position_dodge(width = 0.5)
  ggplot(bl, aes(enrichment, dataset, colour = score, group = score)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.25, linewidth = 0.8, position = dodge,
                   na.rm = TRUE) +
    geom_point(size = 4.5, position = dodge) +
    scale_colour_manual(values = c("Publications" = "#C0392B", "Constraint (LOEUF)" = "#1F618D"),
                        name = "Gene-level score only") +
    labs(x = "Enrichment at the top 5% of variants", y = NULL) +
    theme_classic(base_size = 19) +
    theme(
      axis.text    = element_text(size = 16),
      axis.title.x = element_text(size = 18),
      legend.position = c(0.97, 0.03),
      legend.justification = c("right", "bottom"),
      legend.text = element_text(size = 16),
      legend.title = element_text(size = 16),
      legend.background = element_rect(fill = scales::alpha("white", 0.9), colour = NA)
    )
}

# --------------------------------------------------------------------------- #
# Assemble 2x2 with letter tags
# --------------------------------------------------------------------------- #
pA <- panel_A(); pB <- panel_B(); pC <- panel_C(); pD <- panel_D()

fig <- (pA | pB) / (pC | pD) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 28))

source(file.path(here, "ggym_panel.R")); ggym_panel()
out_pdf <- file.path(here, paste0("figure1", SUFFIX, ".pdf"))
out_png <- file.path(here, paste0("figure1", SUFFIX, ".png"))
ggsave(out_pdf, fig, width = 16, height = 15)
ggsave(out_png, fig, width = 16, height = 15, dpi = 200, bg = "white")
cat("Wrote", out_pdf, "and", out_png, "\n")
