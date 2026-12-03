#!/usr/bin/env Rscript
# GeneticsGym manuscript, Extended Data Fig. 7. Produced by `./render.sh ed7` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data Figure 7 (reorganized manuscript): reducing the impact of gene-level ascertainment on ClinVar.
#   a  concentration of cases across genes: ClinVar, balanced ClinVar, DDD   (former Extended Data Figure 3a)
#   b  enrichment on ClinVar (Figure 2c) vs within-gene enrichment on balanced ClinVar, with ranks
#   c,d publication / constraint tracking vs loss of enrichment               (former Extended Data Figure 3c,d)
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(ggrepel); library(patchwork); library(scales)
})
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))), error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
source(file.path(here, "benchmark_panels.R"))
rd <- function(f) read_tsv(file.path(DATA, f), show_col_types = FALSE)
POPFREQ_YES <- POPFREQ_LABELS
th <- theme_classic(base_size = 14) +
  theme(plot.tag = element_text(face = "bold", size = 18),
        legend.text = element_text(size = 12), legend.title = element_text(size = 12.5))
LABEL_SIZE <- 3.4
POINT_SIZE <- 2.6
# Correlation text anchored at the data extremes (-Inf/Inf positions are lost on a log scale).
corner_text <- function(label, x, y, hjust, vjust) {
  annotate("text", x = x, y = y, hjust = hjust, vjust = vjust, label = label, size = 4.6, fontface = "bold",
           lineheight = 0.9)
}

# A
ds_cols <- c("ClinVar" = "#C0392B", "ClinVar balanced" = "#E59866", "DDD" = "#1F618D")
conc <- rd("concentration.tsv") |> filter(dataset %in% names(ds_cols)) |>
  mutate(dataset = factor(dataset, levels = names(ds_cols)))
pA <- ggplot(conc, aes(n_genes, cum_share, colour = dataset)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey70") +
  geom_line(linewidth = 0.8) +
  scale_x_log10(labels = comma) + scale_y_continuous(labels = percent) +
  scale_colour_manual(values = ds_cols, name = NULL) +
  labs(x = "Genes, ranked by number of cases (log)", y = "Cumulative share of cases", tag = "a") +
  th + theme(legend.position = "inside", legend.position.inside = c(0.25, 0.8), aspect.ratio = 1)

# b
rk <- function(ds) read_benchmarks(DATA)$tab |> filter(merge == "outer", dataset == ds) |>
  transmute(label, value, rank = rank(-value))
bd <- inner_join(rk("clinvar"), rk("clinvar_balanced"), by = "label", suffix = c("_cv", "_bal")) |>
  mutate(popfreq = ifelse(label %in% POPFREQ_YES, "Yes", "No"),
         lab = sprintf("%s (%d→%d)", label, rank_cv, rank_bal))
rB <- cor(log(bd$value_cv), log(bd$value_bal))
pC <- ggplot(bd, aes(value_cv, value_bal, colour = popfreq)) +
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = FALSE, colour = "grey75", linewidth = 0.5) +
  geom_point(size = POINT_SIZE) +
  geom_text_repel(aes(label = lab), size = LABEL_SIZE, colour = "black", seed = 1, max.overlaps = Inf,
                  segment.colour = "grey70") +
  corner_text(sprintf("r = %.2f", rB), min(bd$value_cv), max(bd$value_bal), 0, 1) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = c(No = "#0072B2", Yes = "#D55E00"),
                      name = "Incorporates genome-wide\npopulation constraint") +
  labs(x = sprintf("Enrichment at the top %s, ClinVar (log)", TOP_PCT),
       y = sprintf("Within-gene enrichment at the top %s,\nbalanced ClinVar (log)", TOP_PCT), tag = "b") +
  th + theme(legend.position = "bottom", aspect.ratio = 1)

# c, d
ma <- rd("method_attention.tsv") |>
  mutate(popfreq = ifelse(model %in% POPFREQ_YES, "Yes", "No"), constraint = -partial_rho_loeuf_given_pubs)
partial_r <- function(x, y, z) {
  res <- function(v) residuals(lm(v ~ z))
  cor(res(x), res(y))
}
attention_panel <- function(x, other, other_name, xlab, tag) {
  r <- cor(ma[[x]], log(ma$gain))
  pr <- partial_r(ma[[x]], log(ma$gain), ma[[other]])
  ggplot(ma, aes(.data[[x]], gain, colour = popfreq)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey70") +
    geom_point(size = POINT_SIZE) +
    geom_text_repel(aes(label = model), size = LABEL_SIZE, colour = "black", seed = 1, max.overlaps = Inf,
                    segment.colour = "grey70") +
    corner_text(sprintf("r = %.2f\nr = %.2f controlling for\n%s tracking", r, pr, other_name),
                max(ma[[x]]), min(ma$gain), 1, 0) +
    scale_y_log10() +
    scale_colour_manual(values = c(No = "#0072B2", Yes = "#D55E00"),
                        name = "Incorporates genome-wide\npopulation constraint") +
    labs(x = xlab, y = "Enrichment, ClinVar / balanced ClinVar within gene (log)", tag = tag) +
    th + theme(legend.position = "bottom", aspect.ratio = 1)
}
pD <- attention_panel("partial_rho_pubs_given_loeuf", "constraint", "constraint",
                      "Gene-mean score vs publications\n(partial Spearman, controlling for LOEUF)", "c")
pE <- attention_panel("constraint", "partial_rho_pubs_given_loeuf", "publication",
                      "Gene-mean score vs constraint (-LOEUF)\n(partial Spearman, controlling for publications)", "d")

final <- (pA | pC) / (pD | pE)
source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "ed7_new.png"), final, width = 12, height = 12.5, dpi = 150)
ggsave(file.path(here, "ed7_new.pdf"), final, width = 12, height = 12.5, device = cairo_pdf)
cat("Wrote ed7_new\n")
