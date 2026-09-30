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
#   Panel D  ClinVar variant-level coverage       (this work)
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
  ONEOFF <- "One-off / custom"

  base0 <- long %>%
    filter(!benchmark_source_norm %in% c("(unattached)", "")) %>%
    mutate(src = recode(benchmark_source_norm, !!!plot_group))

  # one-off = benchmark used a single time across the corpus: any custom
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

  # top-N most-reused NAMED sources (one-off excluded from the ranking)
  top_labels <- base %>%
    filter(!is_oneoff) %>%
    distinct(method, src) %>%
    count(src, name = "n") %>%
    arrange(desc(n), src) %>%
    slice_head(n = TOP_N) %>%
    pull(src)

  # display group: One-off/custom, else a top-N named source, else dropped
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

  # One-off/custom pinned first (top of chart), then top-N by decreasing share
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

  bench_bin_ord <- c("1", "2", "3", "4+", "one-off / custom")
  bench_fill <- c("1" = "#C6DBEF", "2" = "#6BAED6",
                  "3" = "#2171B5", "4+" = "#08306B", "one-off / custom" = "#D7301F")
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

  # named sources used by a single method = one-off (same notion as panel A)
  singleton_named <- bench_long %>%
    filter(benchmark_source_norm != "custom") %>%
    distinct(method, benchmark_source_norm) %>%
    count(benchmark_source_norm, name = "nm") %>%
    filter(nm == 1) %>%
    pull(benchmark_source_norm)

  # a benchmark is reused-named if its source is named AND shared by >=2 methods;
  # methods with no reused-named benchmark are "one-off / custom".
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
        n_bench >= 1 & !has_reused_named ~ "one-off / custom",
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
# Panel D — ClinVar variant-level coverage (ported from plot_coverage)
# --------------------------------------------------------------------------- #
# Stem-resolved publication labels (mirrors gg_eval figures_r io.R).
default_score_label <- function(score) {
  m <- c(
    # legacy VSM percentile stems
    "AM_score" = "AlphaMissense", "ESM_1v" = "ESM-1v", "esm1b" = "ESM-1b",
    "EVE" = "EVE", "popEVE" = "popEVE", "cpt_score" = "CPT",
    "gpn_msa_score" = "GPN-MSA", "MisFit_D_score" = "MisFit-D",
    "MisFit_S_score" = "MisFit-S", "gmvp_score" = "gMVP",
    "mcap_score" = "M-CAP", "score_PAI3D" = "PrimateAI-3D",
    "cadd_score" = "CADD", "mpc_score" = "MPC",
    "polyphen_score" = "PolyPhen-2", "sift_score" = "SIFT",
    "phylop" = "phyloP",
    # VSM2 raw bare-score columns (merge_v2)
    "AM" = "AlphaMissense", "cpt" = "CPT", "gpn_msa" = "GPN-MSA",
    "MisFit_D" = "MisFit-D", "MisFit_S" = "MisFit-S", "gmvp" = "gMVP",
    "mcap" = "M-CAP", "PAI3D" = "PrimateAI-3D", "cadd" = "CADD",
    "mpc" = "MPC", "polyphen" = "PolyPhen-2", "sift" = "SIFT"
  )
  suffixes <- c("_percentile_with_anchor", "_anchor_percentile", "_percentile")
  resolve_one <- function(s) {
    if (s %in% names(m)) return(unname(m[s]))
    stem <- s
    for (suf in suffixes) if (endsWith(s, suf)) { stem <- substr(s, 1, nchar(s) - nchar(suf)); break }
    if (stem %in% names(m)) unname(m[stem]) else s
  }
  vapply(score, resolve_one, character(1))
}

panel_D <- function() {
  metrics <- read_tsv(file.path(DATA, "clinvar_coverage_metrics.tsv"),
                      show_col_types = FALSE, na = c("", "NA", "NaN", "nan"))
  eval_name <- metrics$eval[1]

  df <- metrics %>%
    filter(eval == eval_name, stat %in% c("auc", "auprc", "pauc")) %>%
    filter(is.finite(n_pos) & is.finite(n_neg)) %>%
    group_by(score) %>% slice(1) %>% ungroup() %>%
    select(score, n_pos, n_neg)

  total_pos <- max(df$n_pos, na.rm = TRUE)
  total_neg <- max(df$n_neg, na.rm = TRUE)
  df <- df %>% mutate(pos_cov = n_pos / total_pos, neg_cov = n_neg / total_neg,
                      label = default_score_label(score),
                      ord = 0.5 * (pos_cov + neg_cov))

  lev <- df %>% arrange(ord) %>% pull(label)  # worst at bottom -> best on top
  long <- bind_rows(
    df %>% transmute(label, value = pos_cov, class = "Cases"),
    df %>% transmute(label, value = neg_cov, class = "Controls")
  ) %>%
    mutate(label = factor(label, levels = lev),
           class = factor(class, levels = c("Cases", "Controls")))

  vals <- long$value[is.finite(long$value)]
  data_min <- min(vals); data_max <- max(vals)
  data_range <- max(data_max - data_min, 1e-4)
  pad <- 0.08 * data_range
  y_lo <- max(0, data_min - pad)
  y_hi <- min(1, max(data_max + pad, 1.0 + pad))

  # Explicit per-class horizontal offset instead of position_dodge: dodging a
  # geom_segment tilts the sticks (the two endpoints sit at different y and get
  # slightly different horizontal shifts). Fixed numeric offsets keep them
  # parallel; the dots dodge fine either way.
  off <- 0.55 / 4   # matches the previous position_dodge(width = 0.55) separation
  long <- long %>%
    mutate(xpos = as.numeric(label) + ifelse(class == "Cases", -off, off))

  ggplot(long, aes(x = xpos, y = value, colour = class)) +
    geom_segment(aes(xend = xpos, y = y_lo, yend = value),
                 linewidth = 0.5, alpha = 0.55) +
    geom_point(size = 2.6) +
    geom_hline(yintercept = 1.0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    scale_x_continuous(breaks = seq_along(lev), labels = lev) +
    scale_colour_manual(values = c("Cases" = "#D55E00", "Controls" = "#0072B2"),
                        name = NULL) +
    coord_flip(ylim = c(y_lo, y_hi)) +
    labs(title = NULL, x = NULL,
         y = "Coverage in ClinVar (% of best-covered method)",
         caption = sprintf("Cases n = %d, controls n = %d",
                           as.integer(total_pos), as.integer(total_neg))) +
    theme_classic(base_size = 19) +
    theme(
      axis.text    = element_text(size = 16),
      axis.title.x = element_text(size = 18),
      plot.caption = element_text(size = 14),
      legend.position = c(0.90, 0.02),
      legend.justification = c("right", "bottom"),
      legend.text = element_text(size = 16),
      legend.key.size = unit(0.8, "cm"),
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
