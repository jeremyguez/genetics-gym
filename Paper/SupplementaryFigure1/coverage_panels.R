# Variant-level coverage of each method among the cases and controls of a dataset (% of the best-covered method),
# shared by the supplementary coverage figure (formerly Figure 1d and Extended Data Figure 1d).

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2)
})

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

coverage_panel <- function(path, bench) {
  metrics <- read_tsv(path, show_col_types = FALSE, na = c("", "NA", "NaN", "nan"))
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
  # slightly different horizontal shifts). Fixed numeric offsets keep them parallel.
  off <- 0.55 / 4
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
         y = sprintf("Coverage in %s (%% of best-covered method)", bench),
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
