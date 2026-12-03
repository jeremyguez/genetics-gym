#!/usr/bin/env Rscript
# GeneticsGym manuscript, Supplementary Fig. 9. Produced by `./render.sh supp9` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Supplementary Figure 9 (reorganized manuscript): robustness of the comparisons to the ClinVar evaluation.
#   A,B within-gene enrichment on balanced ClinVar at the top 10% and 1% (former Supplementary Figures 6d, 7d)
#   C   year-adjusted rank advantage of constraint-based methods, ClinVar and balanced ClinVar, top 10/5/1%
#   D   mean rank across the eight datasets with original (x) or within-gene balanced ClinVar (y)
#   E   balanced ClinVar within gene vs DDD (former Extended Data Figure 4d)
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(ggrepel); library(patchwork)
})
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))), error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
source(file.path(here, "benchmark_panels.R"))
rd <- function(f) read_tsv(file.path(DATA, f), show_col_types = FALSE)
POPFREQ_YES <- POPFREQ_LABELS
popfreq <- function(x) factor(ifelse(x %in% POPFREQ_YES, "Yes", "No"), levels = c("Yes", "No"))
popfreq_scale <- scale_colour_manual(values = c("Yes" = "#D55E00", "No" = "#0072B2"), drop = FALSE,
                                     name = "Incorporates gene-level\npopulation constraint")
th <- theme_classic(base_size = 11) + theme(plot.tag = element_text(face = "bold", size = 15))

bal <- function(q, title, tag) {
  d <- rd(sprintf("balanced_%s.tsv", q))
  ord <- rd(sprintf("method_order_%s.tsv", q))$label
  bench_panel(d, title, "Within-gene enrichment", tag, ord[ord %in% d$label], base_size = 11)
}
pA <- bal("top10", "Balanced ClinVar, top 10% within gene", "A")
pB <- bal("top1", "Balanced ClinVar, top 1% within gene", "B")

eff <- bind_rows(rd("panelF_top10.tsv"), rd("panelF_top5.tsv"), rd("panelF_top1.tsv")) |>
  filter(dataset %in% c("clinvar", "clinvar_balanced")) |>
  mutate(version = ifelse(dataset == "clinvar", "ClinVar", "Balanced ClinVar (within gene)"),
         thr = factor(c(top10 = "Top 10%", top5 = "Top 5%", top1 = "Top 1%")[q],
                      levels = c("Top 1%", "Top 5%", "Top 10%")),
         sig = factor(ifelse(p_value < 0.05, "P < 0.05", "P ≥ 0.05"), levels = c("P < 0.05", "P ≥ 0.05")))
pC <- ggplot(eff, aes(effect, thr, colour = version)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0, linewidth = 0.7,
                 position = position_dodge(width = 0.5)) +
  geom_point(aes(shape = sig), size = 3, fill = "white", stroke = 1.1, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = c("ClinVar" = "#44AA99", "Balanced ClinVar (within gene)" = "#117733"), name = NULL) +
  scale_shape_manual(values = c("P < 0.05" = 16, "P ≥ 0.05" = 21), name = NULL, drop = FALSE) +
  labs(x = "Rank advantage of\nconstraint-based methods", y = NULL, tag = "C") +
  th + theme(legend.position = "bottom", legend.direction = "vertical")

mr <- rd("meanrank_original.tsv") |> rename(x = boot_median, x_lo = rank_lo, x_hi = rank_hi) |>
  inner_join(rd("panelA_meanrank_bootstrap_no_gnomad.tsv") |>
               select(model, y = boot_median, y_lo = rank_lo, y_hi = rank_hi), by = "model") |>
  mutate(popfreq = popfreq(model))
rho <- cor(mr$x, mr$y, method = "spearman")
pD <- ggplot(mr, aes(x, y)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbar(aes(ymin = y_lo, ymax = y_hi), width = 0, colour = "grey75") +
  geom_errorbarh(aes(xmin = x_lo, xmax = x_hi), height = 0, colour = "grey75") +
  geom_point(aes(colour = popfreq), size = 2.4) +
  geom_text_repel(aes(label = model), size = 2.7, seed = 1, max.overlaps = Inf, segment.colour = "grey70") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5, label = sprintf("Spearman rho = %.2f", rho),
           size = 3.8, fontface = "bold") +
  scale_x_reverse() + scale_y_reverse() + popfreq_scale +
  labs(x = "Mean rank, eight datasets with ClinVar", y = "Mean rank, with balanced ClinVar (within gene)",
       tag = "D") +
  guides(colour = "none") + th + theme(aspect.ratio = 1)

de <- rd("panelD_clinvar_wg_ddd_enrichment.tsv") |> mutate(popfreq = popfreq(score_label))
pE <- ggplot(de, aes(x_value, y_value)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_point(aes(colour = popfreq), size = 2.4) +
  geom_text_repel(aes(label = score_label), size = 2.7, seed = 1, max.overlaps = Inf, segment.colour = "grey70") +
  popfreq_scale +
  labs(x = sprintf("Within-gene enrichment @ top %s (balanced ClinVar)", TOP_PCT),
       y = sprintf("Enrichment @ top %s (DDD)", TOP_PCT), tag = "E") +
  guides(colour = "none") + th + theme(aspect.ratio = 1)

final <- (pA | pB) / (pC | pD | pE) + plot_layout(heights = c(1, 1.1), guides = "collect") &
  theme(legend.position = "bottom")
source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "s9_new.png"), final, width = 15, height = 11.5, dpi = 150)
ggsave(file.path(here, "s9_new.pdf"), final, width = 15, height = 11.5)
cat("Wrote s9_new\n")
