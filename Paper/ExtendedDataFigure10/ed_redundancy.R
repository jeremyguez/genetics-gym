#!/usr/bin/env Rscript
# GeneticsGym manuscript, Extended Data Fig. 10. Produced by `./render.sh ed10` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data figure of the redundancy analysis of Fig. 5: as Fig. 5e (CHIVES refitted without each group, then
# without each member of the group alone, and without the methods trained on clinical variants) on the benchmarks
# not shown there: gnomAD depletion within gene, balanced ClinVar within gene, DDD, CHD and SCHEMA. The panels share
# their columns, labelled under the last one.
# Usage: Rscript ed_redundancy.R REDUNDANCY_DIR OUT_STEM
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
args <- commandArgs(TRUE)
red <- normalizePath(args[1])
out <- args[2]
source(file.path(red, "figure_font.R"))

BS <- 20
PT <- BS * 0.185
TOPQ <- 0.95
TOP_PCT <- "5%"
source(file.path(red, "logo_panel.R"))
groups <- group_table(red)
tests <- logo_tests(red)
rows <- logo_lomo_rows(red, groups, group_label = "Whole group")

panel <- function(ds, met, title, labels = FALSE) {
  p <- logo_panel(rows, tests, ds, sprintf(met, TOPQ), sprintf(title, TOP_PCT), labels = labels,
                  what = "the group or input", flip = TRUE)
  ref <- sub(".*= (.*)\\)$", "\\1", get_labs(p)$x)
  p + labs(x = sprintf("%s\nchange (%% of CHIVES = %s)", sprintf(title, TOP_PCT), ref))
}
pA <- panel("gnomad", "depletion_wg@%g", "gnomAD depletion,\nwithin-gene top %s")
pB <- panel("clinvar_balanced", "enrichment_wg@%g", "ClinVar balanced,\nwithin-gene top %s (LR+)")
pC <- panel("dd", "enrichment@%g", "DDD,\ngenome-wide top %s (LR+)")
pD <- panel("chd", "enrichment@%g", "CHD,\ngenome-wide top %s (LR+)")
pE <- panel("schema", "enrichment@%g", "SCHEMA,\ngenome-wide top %s (LR+)", labels = TRUE)

fig <- pA / pB / pC / pD / pE +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = BS + 6))
ggsave(paste0(out, ".png"), fig, width = 20, height = 26.15, dpi = 150, bg = "white", limitsize = FALSE)
ggsave(paste0(out, ".pdf"), fig, width = 20, height = 26.15, limitsize = FALSE, device = cairo_pdf)
message(sprintf("Wrote %s.png", out))
