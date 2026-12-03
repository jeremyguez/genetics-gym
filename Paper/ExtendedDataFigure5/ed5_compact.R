#!/usr/bin/env Rscript
# GeneticsGym manuscript, Extended Data Fig. 5. Produced by `./render.sh ed5` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data Figure 5, compact layout: ClinVar shown explicitly like DDD in Figure 3a,b, the other datasets
# summarized by their correlations.
#   A-B  ClinVar: overall vs between-gene and overall vs within-gene enrichment (data/levels_long.tsv)
#   C    Pearson r across methods between overall enrichment and the between-gene or within-gene enrichment, per
#        dataset, with 95% paired Poisson bootstrap intervals (data/correlations.tsv)
#   D-F  partitions of the top 5%: DDD FPR, ClinVar TPR, ClinVar FPR
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(ggrepel); library(patchwork); library(scales)
})
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))), error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
source(file.path(here, "decomp_bars.R"))

DS <- c(dd = "DDD", asd = "ASD", chd = "CHD", asc = "ASC", schema = "SCHEMA", epi25 = "Epi25",
        clinvar = "ClinVar", fine_mapped = "Fine-mapped GWAS")
COMP_COLS <- c("Between-gene" = "#E08214", "Within-gene" = "#1B9E77")
train_cols <- c(clinvar = "#d62728", other_clinical = "#ff7f0e", none = "#1f77b4")
train_labs <- c(clinvar = "ClinVar", other_clinical = "Other clinical", none = "No clinical labels")
tag_th <- theme(plot.tag = element_text(face = "bold", size = 17), plot.tag.position = "topleft")

# ---------------------------------------------------------------- A-B
train <- read_tsv(file.path(DATA, "enrich_levels_cd.tsv"), show_col_types = FALSE) |>
  select(model, clinvar_training)
cv <- read_tsv(file.path(DATA, "levels_long.tsv"), show_col_types = FALSE) |>
  filter(dataset == "clinvar") |>
  select(label, level, enrichment) |>
  pivot_wider(names_from = level, values_from = enrichment) |>
  left_join(train, by = c("label" = "model")) |>
  mutate(clinvar_training = factor(coalesce(clinvar_training, "none"), levels = names(train_cols)))

scatter <- function(df, xvar, xlab, tag) {
  r <- cor(df$variant, df[[xvar]], method = "pearson")
  ggplot(df, aes(.data[[xvar]], variant)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey75", linewidth = 0.6) +
    geom_point(aes(colour = clinvar_training), size = 2.6) +
    geom_text_repel(aes(label = label), size = 3.9, max.overlaps = 20, seed = 1, segment.colour = "grey70",
                    segment.size = 0.25, min.segment.length = 0.2) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5, label = sprintf("r = %.2f", r),
             size = 5, fontface = "bold") +
    scale_colour_manual(values = train_cols, labels = train_labs, drop = FALSE,
                        name = "Training/tuning labels") +
    labs(x = xlab, y = "Overall enrichment (ClinVar)", tag = tag) +
    theme_classic(base_size = 14) + theme(aspect.ratio = 1) + tag_th
}
pA <- scatter(cv, "between_gene", "Between-gene enrichment", "a")
pB <- scatter(cv, "within_gene", "Within-gene enrichment", "b")

# ---------------------------------------------------------------- C
cor_t <- read_tsv(file.path(DATA, "correlations.tsv"), show_col_types = FALSE) |>
  filter(component %in% c("between_gene", "within_gene")) |>
  mutate(comp = ifelse(component == "between_gene", "Between-gene", "Within-gene"),
         ds = factor(DS[dataset], levels = rev(DS)))
p_t <- read_tsv(file.path(DATA, "correlations.tsv"), show_col_types = FALSE) |>
  filter(component == "between_minus_within") |>
  mutate(ds = factor(DS[dataset], levels = rev(DS)),
         p_lab = ifelse(p_boot < 0.001, "P < 0.001", ifelse(p_boot < 0.1, sprintf("P = %.3f", p_boot), sprintf("P = %.2f", p_boot))))
pC <- ggplot(cor_t, aes(pearson_r, ds, colour = comp)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.8, orientation = "y",
                position = position_dodge(width = 0.6)) +
  geom_point(size = 3, position = position_dodge(width = 0.6)) +
  geom_text(data = p_t, aes(x = 1.04, y = ds, label = p_lab), inherit.aes = FALSE, hjust = 0, size = 4.5,
            colour = ifelse(p_t$p_boot < 0.05, "black", "grey55")) +
  scale_colour_manual(values = COMP_COLS, name = NULL) +
  scale_x_continuous(limits = c(-0.1, 1.38), breaks = seq(0, 1, 0.25)) +
  labs(x = "Pearson r with overall enrichment", y = NULL, tag = "c") +
  theme_classic(base_size = 14) +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.02), legend.justification = c(0, 0),
        axis.text.y = element_text(colour = "black")) + tag_th

# ---------------------------------------------------------------- D-F
read_dec <- function(f) read_tsv(file.path(DATA, f), show_col_types = FALSE) |> filter(model != "SIFT")
dec_ddd <- read_dec("fpr_exact_gw_decomp_ddd.tsv")
dec <- read_dec("fpr_exact_gw_decomp.tsv")
# each panel by its own between-gene-only share, largest at the top
share_order <- function(dec, metric_) dec |> filter(metric == metric_) |> arrange(gene_only / total) |> pull(model)
pD <- decomp_bars(dec_ddd, "FPR", sprintf("Share of the DDD FPR @ top %s", TOP_PCT), "d", share_order(dec_ddd, "FPR"))
pE <- decomp_bars(dec, "TPR", sprintf("Share of the ClinVar TPR @ top %s", TOP_PCT), "e", share_order(dec, "TPR"))
pF <- decomp_bars(dec, "FPR", sprintf("Share of the ClinVar FPR @ top %s", TOP_PCT), "f", share_order(dec, "FPR"))
bigger_rates <- function(p) {
  for (i in seq_along(p$layers)) if (inherits(p$layers[[i]]$geom, "GeomText")) p$layers[[i]]$aes_params$size <- 4.3
  p
}
pD <- bigger_rates(pD); pE <- bigger_rates(pE); pF <- bigger_rates(pF)
bars <- (pD | pE | pF) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.title = element_text(size = 16), legend.text = element_text(size = 15),
        legend.key.size = unit(7, "mm"),
        axis.title = element_text(size = 15.5), axis.text = element_text(size = 13.5)) & tag_th

top <- (pA | pB | pC) + plot_layout(guides = "collect", widths = c(1, 1, 1)) &
  theme(legend.position = "bottom", legend.title = element_text(size = 15.5), legend.text = element_text(size = 15),
        axis.title = element_text(size = 15.5), axis.text = element_text(size = 13.5))
final <- wrap_elements(full = top) / wrap_elements(full = bars) + plot_layout(heights = c(1, 1.1))
source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "ed5_compact.png"), final, width = 16, height = 12, dpi = 150)
cat("Wrote ed5_compact\n")
