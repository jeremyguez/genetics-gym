#!/usr/bin/env Rscript
# GeneticsGym manuscript, Extended Data Fig. 6. Produced by `./render.sh ed6` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data Figure 6: ProteinGym concordance with the clinical/constraint
# benchmarks. Cross-model scatters relating each method's ProteinGym
# |Spearman rho| (outer) to its DDD (A,B) and ClinVar (C,D) Spearman rho (outer),
# at the variant level (A,C) and the within-gene level (B,D). Points coloured by
# use of clinical labels (methods table, clinical_labels).
#
# Reads ONLY from ./data/ (copied alongside this script) and re-plots every panel
# from flat tables. Independent of the rest of the repo: it runs on its own as
# long as ./data/ is present. See extended_data_figure6_repro.md for provenance.
#
#   A  DDD variant-level Spearman rho     (outer)  vs  |Spearman rho| (ProteinGym, outer)
#   B  DDD within-gene Spearman rho       (outer)  vs  |Spearman rho| (ProteinGym, outer)
#   C  ClinVar variant-level Spearman rho (outer)  vs  |Spearman rho| (ProteinGym, outer)
#   D  ClinVar within-gene Spearman rho   (outer)  vs  |Spearman rho| (ProteinGym, outer)
#
# Usage:    Rscript make_extended_data_figure6.R
# Requires: ggplot2, ggrepel, patchwork, readr, dplyr.
# Outputs:  extended_data_figure6.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(ggrepel); library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))

train_cols <- c(clinvar = "#d62728", other_clinical = "#ff7f0e", none = "#1f77b4")
train_labs <- c(clinvar = "ClinVar", other_clinical = "Other clinical",
                none = "No clinical labels")
tr_factor <- function(x) factor(x, levels = c("clinvar", "other_clinical", "none"))

leak <- read_tsv(file.path(DATA, "methods.tsv"), show_col_types = FALSE) |>
  select(model = label, clinvar_training = clinical_labels)

# Cross-model Pearson r annotated top-left; points coloured by use of clinical labels.
scatter <- function(df, xvar, yvar, xlab, ylab, tag) {
  r <- cor(df[[yvar]], df[[xvar]], method = "pearson")
  xlo <- min(df[[xvar]]); xhi <- max(df[[xvar]]); xpad <- 0.04 * (xhi - xlo)
  ylo <- min(df[[yvar]]); yhi <- max(df[[yvar]]); ypad <- 0.04 * (yhi - ylo)
  ggplot(df, aes(.data[[xvar]], .data[[yvar]])) +
    geom_smooth(method = "lm", se = FALSE, colour = "grey70", linewidth = 0.5) +
    geom_point(aes(colour = clinvar_training), size = 2.4) +
    geom_text_repel(aes(label = model), size = 3.3, max.overlaps = 20, seed = 1,
                    box.padding = 0.5, point.padding = 0.3, force = 2) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.6,
             label = sub("-0[.]00$", "0.00", sprintf("r = %.2f", r)), size = 4, fontface = "bold") +
    scale_colour_manual(values = train_cols, labels = train_labs, drop = FALSE,
                        name = "Training/tuning labels",
                        guide = guide_legend(nrow = 1)) +
    coord_cartesian(xlim = c(xlo - xpad, xhi + xpad), ylim = c(ylo - ypad, yhi + ypad)) +
    labs(x = xlab, y = ylab, tag = tag) +
    theme_classic(base_size = 11) +
    theme(plot.tag = element_text(face = "bold", size = 13),
          plot.tag.position = "topleft",
          axis.title = element_text(size = 13.5),
          axis.text = element_text(size = 11.5))
}

# A,B: ClinVar (columns clinvar_variant / clinvar_macro)
ab <- read_tsv(file.path(DATA, "pg_clinvar_spearman.tsv"), show_col_types = FALSE) |>
  filter(model != "phyloP") |>
  left_join(leak, by = "model") |>
  mutate(clinvar_training = tr_factor(clinvar_training))

# C,D: DDD (columns bench_variant / bench_macro), same y-axis (ProteinGym).
dd <- read_tsv(file.path(DATA, "ddd_spearman.tsv"), show_col_types = FALSE) |>
  filter(model != "phyloP") |>
  left_join(leak, by = "model") |>
  mutate(clinvar_training = tr_factor(clinvar_training))

py <- expression("|Spearman " * rho * "| (ProteinGym, outer)")
pA <- scatter(dd, "bench_variant", "pg_outer",
              expression("DDD variant-level Spearman " * rho * " (outer)"), py, "a")
pB <- scatter(dd, "bench_macro", "pg_outer",
              expression("DDD within-gene Spearman " * rho * " (outer)"), py, "b")
pC <- scatter(ab, "clinvar_variant", "pg_outer",
              expression("ClinVar variant-level Spearman " * rho * " (outer)"), py, "c")
pD <- scatter(ab, "clinvar_macro", "pg_outer",
              expression("ClinVar within-gene Spearman " * rho * " (outer)"), py, "d")

fig <- (pA | pB) / (pC | pD) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top", legend.justification = "center",
        legend.text = element_text(size = 12), legend.title = element_text(size = 13))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "extended_data_figure6.png"), fig, width = 11, height = 10.6, dpi = 200)
ggsave(file.path(here, "extended_data_figure6.pdf"), fig, width = 11, height = 10.6)
cat("Wrote extended_data_figure6.png and extended_data_figure6.pdf\n")
