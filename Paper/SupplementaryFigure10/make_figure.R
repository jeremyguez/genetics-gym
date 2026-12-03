#!/usr/bin/env Rscript
# GeneticsGym manuscript, Supplementary Fig. 10. Produced by `./render.sh supp10` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Supplementary Figure for the ClinVar note (self-contained from ./data, built by
# eval/runs/clinvar_note_cv2026/experiments.py; calibration.tsv comes from
# eval/runs/clinvar_note/calibration.py, which does not use the benchmark labels).
#   a  within-gene top-5% selection rate of case and control sets (per method + median)
#   b  control swap and mirror: between- vs within-gene enrichment (median over methods)
#   c  within-gene top-5% rate of ClinVar B/LB and P/LP by first ClinVar release
#   d  ClinGen PP3/BP4 interval likelihood ratios, ClinVar B/LB vs rare gnomAD reference

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(ggrepel); library(scales)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
DATA <- file.path(here, "data")
source(file.path(here, "figure_font.R"))

theme_gg <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(axis.text = element_text(colour = "black"),
          plot.title = element_text(size = base_size, hjust = 0),
          legend.position = "bottom")
}
CASE_COL <- "#D55E00"; CTRL_COL <- "#0072B2"; POP_COL <- "#009E73"

# ---------------------------------------------------------------- a
lad <- read_tsv(file.path(DATA, "ladder.tsv"), show_col_types = FALSE) |>
  filter(level == "within")
SET_ORDER <- c("ClinVar P/LP (benchmark)", "DDD cases",
               "Random (mutation-rate weighted)", "DDD controls", "gnomAD v4 observed variants",
               "Benchmark negatives not in ClinVar", "ClinVar negatives (benchmark)",
               "ClinVar B/LB", "B/LB, >=2 stars", "B/LB, 0-1 star",
               "B/LB, AF < 0.1% or absent", "B/LB, AF >= 1%")
SET_LABEL <- c("ClinVar P/LP (benchmark)" = "ClinVar P/LP", "DDD cases" = "DDD cases",
               "Random (mutation-rate weighted)" = "Random (mutation-weighted)",
               "DDD controls" = "DDD controls", "gnomAD v4 observed variants" = "gnomAD-observed",
               "Benchmark negatives not in ClinVar" = "Benchmark negatives, not B/LB",
               "ClinVar negatives (benchmark)" = "Benchmark negatives, all",
               "ClinVar B/LB" = "ClinVar B/LB", "B/LB, >=2 stars" = "B/LB, \u22652 stars",
               "B/LB, 0-1 star" = "B/LB, 0\u20131 star",
               "B/LB, AF < 0.1% or absent" = "B/LB, AF < 0.1%", "B/LB, AF >= 1%" = "B/LB, AF \u2265 1%")
lad <- lad |>
  mutate(kind = case_when(set %in% c("ClinVar P/LP (benchmark)", "DDD cases") ~ "Cases",
                          set %in% c("Random (mutation-rate weighted)", "DDD controls",
                                     "gnomAD v4 observed variants") ~ "Uncurated controls",
                          TRUE ~ "Curated / benchmark controls"),
         set = factor(SET_LABEL[set], levels = rev(SET_LABEL[SET_ORDER])))
med <- lad |> group_by(set, kind) |> summarise(rate = median(rate), .groups = "drop")
pa <- ggplot(lad, aes(rate * 100, set, colour = kind)) +
  geom_vline(xintercept = 5, linetype = "dashed", colour = "grey55") +
  geom_point(alpha = 0.35, size = 1.2, position = position_jitter(height = 0.15, seed = 1)) +
  geom_point(data = med, shape = 124, size = 6, stroke = 1.2) +
  scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 10, 30), labels = c("0.1", "0.3", "1", "3", "10", "30")) +
  scale_colour_manual(values = c("Cases" = CASE_COL, "Uncurated controls" = POP_COL,
                                 "Curated / benchmark controls" = CTRL_COL), name = NULL) +
  labs(x = "% in the top 5% of their own gene (log scale)", y = NULL,
       title = "a  Within-gene rank of case and control variants") +
  theme_gg() + guides(colour = guide_legend(nrow = 2))

# ---------------------------------------------------------------- b
sw <- read_tsv(file.path(DATA, "swap.tsv"), show_col_types = FALSE) |>
  group_by(case, control) |>
  summarise(between = median(enr_between), within = median(enr_within), .groups = "drop") |>
  mutate(case = recode(case, "ClinVar P/LP (benchmark)" = "ClinVar P/LP cases",
                       "DDD cases" = "DDD cases"),
         control = recode(control, "ClinVar negatives (benchmark)" = "benchmark negatives",
                          "ClinVar B/LB" = "ClinVar B/LB", "gnomAD v4 observed variants" = "gnomAD-observed",
                          "Random (mutation-rate weighted)" = "random", "DDD controls" = "DDD controls"))
pb <- ggplot(sw, aes(between, within, colour = case)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 2.4) +
  geom_text_repel(aes(label = control), size = 3, show.legend = FALSE, seed = 2,
                  min.segment.length = 0, box.padding = 0.4) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = c("ClinVar P/LP cases" = CASE_COL, "DDD cases" = "#CC79A7"), name = NULL) +
  labs(x = "Between-gene enrichment (median over methods)",
       y = "Within-gene enrichment (median over methods)",
       title = "b  Swapping controls moves the decomposition") +
  theme_gg()

# ---------------------------------------------------------------- c
tb <- read_tsv(file.path(DATA, "time_benign.tsv"), show_col_types = FALSE,
               col_types = cols(first_release = col_character())) |>
  mutate(period = recode(first_release, "20171231" = "\u22642017", "20191231" = "2018\u201319",
                         "20220103" = "2020\u201321", "20240107" = "2022\u201323", "20260923" = "2024\u201326"),
         period = factor(period, levels = c("\u22642017", "2018\u201319", "2020\u201321", "2022\u201323", "2024\u201326")))
tbs <- tb |> group_by(class, period) |>
  summarise(med = median(within), lo = quantile(within, 0.25), hi = quantile(within, 0.75),
            .groups = "drop")
pc <- ggplot(tbs, aes(period, med * 100, group = class, colour = class)) +
  geom_ribbon(aes(ymin = lo * 100, ymax = hi * 100, fill = class), alpha = 0.15, colour = NA) +
  geom_line() + geom_point(size = 2) +
  facet_wrap(~class, scales = "free_y", ncol = 1) +
  scale_colour_manual(values = c("B/LB" = CTRL_COL, "P/LP" = CASE_COL), guide = "none") +
  scale_fill_manual(values = c("B/LB" = CTRL_COL, "P/LP" = CASE_COL), guide = "none") +
  labs(x = "First classified in ClinVar", y = "% in top 5% of own gene (median, IQR)",
       title = "c  Recently added benign variants rank lower in their gene") +
  theme_gg() + theme(axis.text.x = element_text(angle = 30, hjust = 1))

# ---------------------------------------------------------------- d
cal <- read_tsv(file.path(DATA, "calibration.tsv"), show_col_types = FALSE) |>
  filter(published_points > 0, is.finite(LR_clinvar), frac_P > 0) |>
  mutate(score = recode(score, AM = "AlphaMissense", esm1b = "ESM1b"),
         bin = factor(sprintf("+%d", published_points), levels = sprintf("+%d", 1:4)),
         hi_pi = pmin(`LR_pop_pi0.1`, 60))
cal_long <- bind_rows(
  cal |> transmute(score, bin, ref = "ClinVar B/LB", lr = LR_clinvar, lo = NA_real_, hi = NA_real_),
  cal |> transmute(score, bin, ref = "Rare gnomAD variants", lr = `LR_pop_pi0.0441`,
                   lo = `LR_pop_pi0.02`, hi = hi_pi))
thr <- data.frame(y = 2.406^(1:4), lab = c("Supporting", "Moderate", "+3", "Strong"))
pd <- ggplot(cal_long, aes(bin, lr, colour = ref)) +
  geom_hline(data = thr, aes(yintercept = y), linetype = "dotted", colour = "grey55") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, position = position_dodge(0.5), na.rm = TRUE) +
  geom_point(size = 2.4, position = position_dodge(0.5)) +
  facet_wrap(~score) +
  scale_y_log10(breaks = c(1, 2.4, 5.8, 13.9, 33.5, 100), labels = c("1", "2.4", "5.8", "13.9", "33.5", "100")) +
  scale_colour_manual(values = c("ClinVar B/LB" = CTRL_COL, "Rare gnomAD variants" = POP_COL),
                      name = "Benign reference") +
  labs(x = "Published PP3 score interval (points)", y = "Interval likelihood ratio (log)",
       title = "d  Pathogenic evidence strength depends on the benign reference") +
  theme_gg()

fig <- (pa | pb) / (free(pc, side = "l") | pd) + plot_layout(heights = c(1, 1))
ggsave(file.path(here, "supplementary_figure_clinvar.png"), fig, width = 13.5, height = 11, dpi = 200)
ggsave(file.path(here, "supplementary_figure_clinvar.pdf"), fig, width = 13.5, height = 11, device = cairo_pdf)
cat("wrote supplementary_figure_clinvar.{png,pdf}\n")
