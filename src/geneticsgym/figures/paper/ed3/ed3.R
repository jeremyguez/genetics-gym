#!/usr/bin/env Rscript
# ClinVar ascertainment bias (exploratory, not part of the manuscript).
#   A  concentration of cases across genes, per dataset
#   B  mean cases per gene by constraint x publication quintile, ClinVar vs DDD
#   C  methods whose gene-mean score tracks publications lose most on balanced ClinVar scored within gene
#   D  the same for constraint
# (the enrichment of gene-level-only scores, formerly panel C, is Figure 1d)
# Reads data/*.tsv (build_panels.py) and method_attention.tsv (method_attention.py).

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(ggrepel)
  library(patchwork); library(scales)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
rd <- function(f) read_tsv(file.path(here, f), show_col_types = FALSE)

POPFREQ_YES <- POPFREQ_LABELS
theme_ed <- theme_classic(base_size = 9) +
  theme(plot.tag = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 7.5), legend.text = element_text(size = 7),
        legend.title = element_text(size = 7.5))

# A --------------------------------------------------------------------------
ds_cols <- c("ClinVar" = "#C0392B", "ClinVar balanced" = "#E59866", "DDD" = "#1F618D",
             "ASD" = "#5DADE2", "CHD" = "#48C9B0", "Genebass" = "#7D3C98",
             "SCHEMA" = "#7F8C8D", "Epi25" = "#B3B6B7", "ASC" = "#D5D8DC")
conc <- rd("data/concentration.tsv") |>
  mutate(dataset = factor(dataset, levels = names(ds_cols)))
n50 <- conc |> group_by(dataset) |> summarise(n = min(n_genes[cum_share >= 0.5]))
pA <- ggplot(conc, aes(n_genes, cum_share, colour = dataset)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey70") +
  geom_line(linewidth = 0.7) +
  scale_x_log10(labels = comma) + scale_y_continuous(labels = percent) +
  scale_colour_manual(values = ds_cols, name = NULL) +
  labs(x = "Genes, ranked by number of cases (log)", y = "Cumulative share of cases",
       subtitle = sprintf("Half of the cases lie in %s genes (ClinVar) vs %s (DDD)",
                          comma(n50$n[n50$dataset == "ClinVar"]),
                          comma(n50$n[n50$dataset == "DDD"]))) +
  theme_ed + theme(legend.position = "inside", legend.position.inside = c(0.2, 0.72),
                   aspect.ratio = 1)

# B --------------------------------------------------------------------------
hm <- rd("data/heatmap.tsv") |>
  mutate(dataset = factor(dataset, levels = c("ClinVar", "DDD")))
pB <- ggplot(hm, aes(factor(pub_q), factor(loeuf_q), fill = rel)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(rel >= 10, sprintf("%.0f", rel), sprintf("%.2g", rel))),
            size = 2.4) +
  facet_wrap(~dataset) +
  scale_fill_gradient2(trans = "log10", low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "Cases per gene\n(x overall mean)",
                       breaks = c(0.01, 0.1, 1, 5), labels = c("0.01", "0.1", "1", "5")) +
  scale_y_discrete(limits = rev, labels = c("5\n(tolerant)", "4", "3", "2", "1\n(constrained)")) +
  scale_x_discrete(labels = c("1\n(few)", "2", "3", "4", "5\n(many)")) +
  labs(x = "Publications per gene (quintile)", y = "LOEUF quintile",
       subtitle = "At equal constraint, ClinVar cases track how much a gene is studied") +
  theme_ed + theme(strip.background = element_blank(),
                   strip.text = element_text(face = "bold"), aspect.ratio = 1)

# C --------------------------------------------------------------------------
ma <- rd("data/method_attention.tsv") |>
  mutate(popfreq = ifelse(model %in% POPFREQ_YES, "Yes", "No"),
         constraint = -partial_rho_loeuf_given_pubs)
# Spearman correlation across methods of x with the loss, and its partial version controlling for the other tracking
partial_rho <- function(x, y, z) {
  res <- function(v) residuals(lm(rank(v) ~ rank(z)))
  cor(res(x), res(y))
}
attention_panel <- function(x, other, other_name, xlab) {
  rho <- cor(ma[[x]], ma$gain, method = "spearman")
  prho <- partial_rho(ma[[x]], ma$gain, ma[[other]])
  ggplot(ma, aes(.data[[x]], gain, colour = popfreq)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey70") +
    geom_point(size = 2) +
    geom_text_repel(aes(label = model), size = 2.4, colour = "black", seed = 1,
                    max.overlaps = Inf, segment.colour = "grey70") +
    scale_y_log10() +
    scale_colour_manual(values = c(No = "#1f77b4", Yes = "#d95f02"),
                        name = "Incorporates genome-wide population constraint") +
    labs(x = xlab, y = "Enrichment, ClinVar / balanced ClinVar within gene (log)",
         subtitle = sprintf("Spearman rho = %.2f; %.2f controlling for %s tracking", rho, prho, other_name)) +
    theme_ed + theme(legend.position = "bottom", aspect.ratio = 1)
}
# C: tracking publications at equal constraint; D: tracking constraint (low LOEUF) at equal publications
pC <- attention_panel("partial_rho_pubs_given_loeuf", "constraint", "constraint",
                      "Gene-mean score vs publications\n(partial Spearman, controlling for LOEUF)")
pD <- attention_panel("constraint", "partial_rho_pubs_given_loeuf", "publication",
                      "Gene-mean score vs constraint (-LOEUF)\n(partial Spearman, controlling for publications)")

fig <- (pA | pB) / (pC | pD) + plot_annotation(tag_levels = "a")
source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "clinvar_bias.png"), fig, width = 12, height = 10, dpi = 200)
ggsave(file.path(here, "clinvar_bias.pdf"), fig, width = 12, height = 10)
cat("wrote clinvar_bias.{png,pdf}\n")
