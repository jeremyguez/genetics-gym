#!/usr/bin/env Rscript
# Extended Data Figure 1: benchmark usage across the VEP literature.
#
# Built from the latest claude-opus-4-8 extraction run (same tables as
# Figure1/data_opus). Self-contained: reads ONLY from ./data/ copied alongside
# this script. See extended_data_figure1_repro.md for provenance.
#
#   Panel A  most-used benchmark RESOURCES, but restricted to only the 17
#            variant-effect predictors we benchmark in this work (mirrors the
#            logic of main-text Figure 1A on the assessed-method subset).
#   Panel B  multiverse sensitivity: which axis (benchmark / metric / merge
#            scheme) reshuffles the method ranking the most. OFAT view -- mean
#            ranking shift (1 - Kendall tau_b) over pairs of combos differing on
#            a single axis, with the rate at which the rank-1 method changes.
#   Panel C  ordination (PCoA on 1 - tau_b) of the multiverse combos coloured by
#            benchmark, with method biplot arrows -> the benchmarks that favour
#            each method. Shows the ~2 benchmark families (clinical/population vs
#            de novo cohorts).
#            Panels B/C are built from data/h2h_multiverse_ranks_long.tsv, the
#            VSM2 h2h multiverse rank table (see Paper/MultiverseSensitivity).
#   Panel D  DDD case/control variant-level COVERAGE per method (counterpart of
#            main-text Figure 1D, which shows the same lollipop for ClinVar).
#            (Benchmark FAMILIES, formerly a panel here, moved to Supplementary
#            Fig. 1.) Source: data/ddd_coverage_metrics.tsv = `is_pos_dd` rows of
#            the h2h multiverse outer bundle (VSM2 raw-score, ensg-linked).
#
# Usage:    Rscript make_extended_data_figure1.R [--no-gnomad]
# Requires: ggplot2, patchwork, readr, dplyr, tidyr, forcats, scales, ggrepel.
# Outputs:  extended_data_figure1.{png,pdf} beside this script
#           (extended_data_figure1_no_gnomad.* with --no-gnomad, which drops the
#           gnomAD combos from panels B/C).

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(forcats)
  library(patchwork)
  library(ggrepel)
})
set.seed(1)

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
NO_GNOMAD <- "--no-gnomad" %in% commandArgs(TRUE)
SUFFIX <- if (NO_GNOMAD) "_no_gnomad" else ""

# Literature `method` names (in extracted_benchmarks_long_normalized.csv) for
# the scores we assess in our code (resources/constants.py / Fig 1D label
# map). CADD 1.6 and CADD 1.7 are collapsed to a single CADD method; MisFit
# covers both MisFit-D and MisFit-S; popEVE/EVE/ESM-1v are separate methods.
ASSESSED_LIT_METHODS <- c(
  "AlphaMissense", "ESM-1b", "ESM-1v", "EVE", "popEVE",
  "CPT-1", "GPN-MSA", "MisFit", "gMVP", "M-CAP",
  "PrimateAI-3D", "CADD 1.6", "CADD 1.7", "MPC",
  "PolyPhen2 HumVar and HumDiv models", "SIFT", "phyloP", "REVEL"
)
# Collapse method-name variants to a single canonical method.
ASSESSED_CANON <- c("CADD 1.6" = "CADD", "CADD 1.7" = "CADD")

# --------------------------------------------------------------------------- #
# Multiverse machinery shared by panels B (axis effects) and C (ordination).
# A *combo* = (benchmark x mode x metric) -> a ranking of the methods; distance
# between two combos = 1 - Kendall tau_b on the methods they share. Same data
# and dissimilarity as Paper/MultiverseSensitivity.
# --------------------------------------------------------------------------- #
MS_MIN_COMMON <- 4L
MS_AXES <- c("benchmark", "metric", "mode")
MS_AXIS_LAB <- c(benchmark = "Benchmark", metric = "Metric", mode = "Merge scheme")
MS_DIRECT <- c("DDD", "ClinVar", "fine-mapped", "gnomAD (chr20)", "genebass")

ms_tau_dist <- function(a, b) {
  common <- intersect(names(a), names(b))
  if (length(common) < MS_MIN_COMMON) return(NA_real_)
  ra <- a[common]; rb <- b[common]
  if (length(unique(ra)) < 2 || length(unique(rb)) < 2) return(NA_real_)
  tau <- suppressWarnings(cor(ra, rb, method = "kendall"))
  if (is.na(tau)) return(NA_real_)
  1 - tau
}

ms_load <- function() {
  long <- read_tsv(file.path(DATA, "h2h_multiverse_ranks_long.tsv"),
                   show_col_types = FALSE) %>%
    filter(pass_sig, !(NO_GNOMAD & benchmark == "gnomAD (chr20)")) %>%
    select(combo, benchmark, mode, metric, method, rank)
  meta <- long %>% distinct(combo, benchmark, mode, metric) %>% arrange(combo)
  combos <- meta$combo
  rank_of <- lapply(combos, function(cc) {
    s <- long %>% filter(combo == cc); setNames(s$rank, s$method)
  })
  names(rank_of) <- combos
  n <- length(combos)
  D <- matrix(0, n, n, dimnames = list(combos, combos))
  for (i in seq_len(n - 1L)) for (j in (i + 1L):n) {
    d <- ms_tau_dist(rank_of[[combos[i]]], rank_of[[combos[j]]])
    D[i, j] <- D[j, i] <- if (is.na(d)) 1 else d
  }
  list(long = long, meta = meta, combos = combos, rank_of = rank_of,
       D = D, methods = sort(unique(long$method)))
}

# --------------------------------------------------------------------------- #
# Panel B — axis effects (OFAT): mean ranking shift + winner-change per axis
# --------------------------------------------------------------------------- #
panel_B <- function(ms) {
  rank_of <- ms$rank_of; meta <- ms$meta
  winner_changed <- function(a, b) {
    wa <- names(a)[a == min(a)]; wb <- names(b)[b == min(b)]; !setequal(wa, wb)
  }
  ofat_axis <- function(axis) {
    others <- setdiff(MS_AXES, axis)
    d <- numeric(0); wc <- logical(0)
    groups <- split(meta, interaction(meta[[others[1]]], meta[[others[2]]],
                                       drop = TRUE))
    for (g in groups) {
      if (nrow(g) < 2) next
      cs <- g$combo
      for (i in seq_len(length(cs) - 1L)) for (j in (i + 1L):length(cs)) {
        di <- ms_tau_dist(rank_of[[cs[i]]], rank_of[[cs[j]]])
        if (is.na(di)) next
        d <- c(d, di)
        wc <- c(wc, winner_changed(rank_of[[cs[i]]], rank_of[[cs[j]]]))
      }
    }
    tibble(axis = axis, mean_d = mean(d), se_d = sd(d) / sqrt(length(d)),
           winner_change_rate = mean(wc))
  }
  ofat <- bind_rows(lapply(MS_AXES, ofat_axis)) %>%
    mutate(axis_lab = MS_AXIS_LAB[axis])
  ord <- ofat %>% arrange(desc(mean_d)) %>% pull(axis_lab)
  ofat <- ofat %>% mutate(axis_lab = factor(axis_lab, levels = ord))
  fillcol <- c("Benchmark" = "#4575B4", "Metric" = "#D73027",
               "Merge scheme" = "#1A9850")

  ggplot(ofat, aes(axis_lab, mean_d, fill = axis_lab)) +
    geom_col(width = 0.65, color = "grey25", linewidth = 0.2) +
    geom_errorbar(aes(ymin = mean_d - se_d, ymax = mean_d + se_d),
                  width = 0.18, linewidth = 0.4) +
    geom_text(aes(label = sprintf("#1 changes\n%.0f%%", 100 * winner_change_rate)),
              vjust = -0.3, size = 6.2, lineheight = 0.9) +
    scale_fill_manual(values = fillcol, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
    labs(x = NULL, y = expression("Mean ranking shift  " * (1 - tau[b])),
         title = NULL) +
    theme_classic(base_size = 22) +
    theme(axis.text.x  = element_text(size = 21),
          axis.text.y  = element_text(size = 18),
          axis.title.y = element_text(size = 21))
}

# --------------------------------------------------------------------------- #
# Panel C — ordination (PCoA on 1 - tau_b), benchmark families + method biplot
# --------------------------------------------------------------------------- #
panel_C <- function(ms) {
  meta <- ms$meta; D <- ms$D; combos <- ms$combos
  rank_of <- ms$rank_of; methods_all <- ms$methods
  n <- length(combos)
  legend_bm <- sort(setdiff(unique(meta$benchmark), MS_DIRECT))

  pcoa <- cmdscale(as.dist(D), k = 2, eig = TRUE)
  ve <- pmax(pcoa$eig, 0) / sum(pmax(pcoa$eig, 0))
  scores <- bind_cols(meta, setNames(as.data.frame(pcoa$points[, 1:2]),
                                     c("PC1", "PC2")))
  cent <- scores %>% group_by(benchmark) %>%
    summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

  # method arrows: corr of SCORE (= -rank) with axes -> point toward favouring
  rank_mat <- matrix(NA_real_, n, length(methods_all),
                     dimnames = list(combos, methods_all))
  for (cc in combos) { r <- rank_of[[cc]]; rank_mat[cc, names(r)] <- r }
  load_df <- lapply(methods_all, function(m) {
    v <- rank_mat[, m]; ok <- !is.na(v)
    if (sum(ok) < 10) return(NULL)
    tibble(method = m,
           a1 = suppressWarnings(cor(-v[ok], scores$PC1[ok], method = "spearman")),
           a2 = suppressWarnings(cor(-v[ok], scores$PC2[ok], method = "spearman")))
  }) %>% bind_rows() %>% mutate(len = sqrt(a1^2 + a2^2)) %>% arrange(desc(len))
  sc <- 0.9 * max(abs(c(scores$PC1, scores$PC2))) / max(load_df$len)
  arrows_df <- load_df %>% mutate(x = a1 * sc, y = a2 * sc)
  ell_ok <- scores %>% count(benchmark) %>% filter(n >= 4) %>% pull(benchmark)

  ggplot(scores, aes(PC1, PC2, color = benchmark)) +
    { if (length(ell_ok))
        stat_ellipse(data = filter(scores, benchmark %in% ell_ok),
                     aes(group = benchmark), level = 0.68, linewidth = 0.3,
                     alpha = 0.5) } +
    geom_point(size = 1.8, alpha = 0.5) +
    geom_segment(data = arrows_df, inherit.aes = FALSE,
                 aes(x = 0, y = 0, xend = x, yend = y),
                 arrow = arrow(length = unit(0.16, "cm")),
                 color = "grey25", linewidth = 0.35) +
    geom_text_repel(data = arrows_df, inherit.aes = FALSE,
                    aes(x = x, y = y, label = method), size = 4.6,
                    color = "grey15", segment.color = "grey70",
                    segment.size = 0.3, box.padding = 0.45, point.padding = 0.2,
                    force = 4, min.segment.length = 0, max.overlaps = Inf,
                    seed = 1) +
    geom_label_repel(data = filter(cent, benchmark %in% MS_DIRECT) %>%
                       mutate(lab = sub(" \\(chr20\\)", "", benchmark)),
                     aes(label = lab), size = 5, label.size = 0,
                     fill = alpha("white", 0.75), box.padding = 0.35,
                     point.padding = 0.2, force = 4, min.segment.length = 0,
                     max.overlaps = Inf, seed = 1, show.legend = FALSE) +
    scale_color_discrete(breaks = legend_bm, name = "Benchmark") +
    scale_x_continuous(expand = expansion(mult = 0.16)) +
    scale_y_continuous(expand = expansion(mult = 0.12)) +
    labs(x = sprintf("PCoA 1 (%.0f%%)", 100 * ve[1]),
         y = sprintf("PCoA 2 (%.0f%%)", 100 * ve[2]),
         title = NULL) +
    theme_classic(base_size = 20) +
    theme(axis.title.y = element_text(size = 20, margin = margin(r = 4)),
          axis.title.x = element_text(size = 20),
          axis.text    = element_text(size = 16),
          legend.position = "bottom",
          legend.text  = element_text(size = 16),
          legend.title = element_text(size = 17))
}

# --------------------------------------------------------------------------- #
# Panel A — most-used benchmark resources, restricted to the 17 assessed methods
# (mirrors main-text Figure 1A panel_A, but on the assessed-method subset and
# with the denominator = number of assessed methods present)
# --------------------------------------------------------------------------- #
panel_A <- function() {
  long_all <- read_csv(file.path(DATA, "extracted_benchmarks_long_normalized.csv"),
                       show_col_types = FALSE)
  long <- long_all %>%
    filter(method %in% ASSESSED_LIT_METHODS) %>%
    mutate(method = recode(method, !!!ASSESSED_CANON))

  # denominator: number of distinct assessed methods present in the corpus
  n_methods <- long %>% distinct(method) %>% nrow()

  plot_group <- c("ProteinGym" = "Protein Gym / MAVE", "MAVE_DMS" = "Protein Gym / MAVE")
  TOP_N <- 8
  ONEOFF <- "Custom"

  base0 <- long %>%
    filter(!benchmark_source_norm %in% c("(unattached)", "")) %>%
    mutate(src = recode(benchmark_source_norm, !!!plot_group))

  # custom = any unmatched benchmark (bespoke, by construction unique) plus any
  # named source used by exactly one paper of the whole survey (as in Fig. 1a
  # and the Methods), not of the assessed subset.
  singleton_named <- long_all %>%
    filter(!benchmark_source_norm %in% c("(unattached)", "", "custom")) %>%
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
    mutate(pct = 100 * n / n_methods) %>%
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
    labs(x = NULL, y = "Assessed methods using the benchmark resource (%)",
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
# Assemble: (A resources | B axis effects) / (C ordination)
# --------------------------------------------------------------------------- #
ms <- ms_load()
tagit <- function(p, t) p + labs(tag = t) +
  theme(plot.tag = element_text(face = "bold", size = 28))
pA <- tagit(panel_A(), "A"); pB <- tagit(panel_B(ms), "B")
pC <- tagit(panel_C(ms), "C")

# A and D carry long y-axis tick labels. In a 2x2 patchwork the column is shared
# (A above C, B above D), so patchwork reserves one wide left gutter per column
# and B/C's y-axis TITLE ends up at the gutter's outer edge, far from its own
# (short) axis. wrap_elements() makes each ROW an independent grob -> no column
# sharing across rows, so each y-axis title sits next to its own axis.
final <- wrap_elements(full = (pA | pB)) /
         wrap_elements(full = (plot_spacer() | pC | plot_spacer()) + plot_layout(widths = c(0.5, 1, 0.5))) +
  plot_layout(heights = c(1, 1.05))

out_stem <- paste0("extended_data_figure1", SUFFIX)
source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(out_stem, ".png")), final,
       width = 18, height = 17, dpi = 200, bg = "white")
ggsave(file.path(here, paste0(out_stem, ".pdf")), final,
       width = 18, height = 17)
cat(sprintf("Wrote %s.png and .pdf\n", out_stem))
