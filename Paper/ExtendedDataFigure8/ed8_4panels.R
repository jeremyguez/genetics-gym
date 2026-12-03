# GeneticsGym manuscript, Extended Data Fig. 8. Produced by `./render.sh ed8` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data Figure 8 of manuscript v2.3 in its four-panel layout: the ordination with gnomAD (a) and the binary
# gnomAD win matrix (b) over binary gnomAD enrichment against gnomAD depletion within genes (c) and genome-wide (d).
#
# reorg_check/figures/ed8/ed9.R draws a | b and c | d as two figures; the four-panel image of the v2.3 document
# stacks them. This script sources ed9.R of a work copy of that folder (draw_v23.py's _work/supp12, whose
# data/binary_vs_depletion.tsv is the model's) and saves the stack, one file per ordination version.
#
# Usage: Rscript ed8_4panels.R WORK_DIR        (writes WORK_DIR/extended_data_figure_gnomad_4panels_<version>.png, .pdf)

args <- commandArgs(trailingOnly = TRUE)
work <- normalizePath(args[1])
# ed9.R locates its folder from --file=; sourced from here, that would be this script's folder
commandArgs <- function(...) c("R", paste0("--file=", file.path(work, "ed9.R")))
source(file.path(work, "ed9.R"), local = FALSE)

for (v in names(PCOA_VERSIONS)) {
  pA <- panel_pcoa(DATA, base_size = 22, fit = PCOA_VERSIONS[[v]]$fit, project = PCOA_VERSIONS[[v]]$project,
                   mark = PCOA_GNOMAD) +
    theme(legend.position = "bottom")
  top <- (wrap_elements(full = tagit(pA, "a")) | wrap_elements(full = tagit(panel_B(), "b"))) +
    plot_layout(widths = c(1.15, 1))
  bottom <- (tagit(panel_bvd("wg", "within genes"), "c") | tagit(panel_bvd("gw", "genome-wide"), "d")) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.direction = "horizontal") &
    guides(colour = guide_legend(title.position = "left", nrow = 1))
  # 9.5 in over 10.5 in: the heights of the v2.3 image (the c | d figure alone is 10.5 in high)
  final <- wrap_elements(full = top) / wrap_elements(full = bottom) + plot_layout(heights = c(9.5, 10.5))
  stem <- file.path(work, paste0("extended_data_figure_gnomad_4panels_", v))
  ggplot2::ggsave(paste0(stem, ".png"), final, width = 19, height = 20, dpi = 200, bg = "white")
  ggplot2::ggsave(paste0(stem, ".pdf"), final, width = 19, height = 20, device = cairo_pdf)
  cat(sprintf("Wrote %s.png and .pdf\n", basename(stem)))
}
