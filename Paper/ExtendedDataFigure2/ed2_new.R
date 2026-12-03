#!/usr/bin/env Rscript
# GeneticsGym manuscript, Extended Data Fig. 2. Produced by `./render.sh ed2` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data Figure 2 (reorganized manuscript): panels A and B of ed3.R (ClinVar ascertainment bias), restyled to
# match figure1_new (one type scale, frameless legends, sentence-case labels, muted palette).
#
# Reads ONLY ./data/ (flat tables copied alongside this script).
#
#   A  concentration of cases across genes, per dataset
#   B  mean cases per gene by constraint x publication quintile, ClinVar vs DDD
#
# Requires: ggplot2, patchwork, readr, dplyr, scales.
# Outputs:  clinvar_bias.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(patchwork); library(scales)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
OUT_STEM <- "clinvar_bias"
rd <- function(f) read_tsv(file.path(DATA, f), show_col_types = FALSE)

BS <- 22
INK <- "grey15"
nature_theme <- function() {
  theme_classic(base_size = BS) +
    theme(text = element_text(colour = INK),
          axis.text = element_text(colour = INK, size = BS - 3),
          axis.title = element_text(size = BS - 1),
          axis.line = element_line(linewidth = 0.4, colour = INK),
          axis.ticks = element_line(linewidth = 0.4, colour = INK),
          legend.text = element_text(size = BS - 3),
          legend.title = element_text(size = BS - 2),
          legend.background = element_blank(),
          legend.key = element_blank(),
          plot.margin = margin(8, 14, 8, 8))
}

# --------------------------------------------------------------------------- A
# ClinVar in red, de novo cohorts in blues, case-control studies in greys
DS_COLS <- c("ClinVar" = "#B2182B", "DDD" = "#08519C", "ASD" = "#4292C6", "CHD" = "#9ECAE1",
             "SCHEMA" = "#525252", "Epi25" = "#969696", "ASC" = "#CCCCCC")
panel_A <- function() {
  conc <- rd("concentration.tsv") %>%
    filter(dataset %in% names(DS_COLS)) %>%
    mutate(dataset = factor(dataset, levels = names(DS_COLS)))
  ggplot(conc, aes(n_genes, cum_share, colour = dataset)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
    geom_line(linewidth = 1) +
    scale_x_log10(breaks = c(1, 100, 10000), labels = comma) +
    scale_y_continuous(labels = percent, limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
    scale_colour_manual(values = DS_COLS, name = NULL) +
    labs(x = "Genes ranked by number of cases", y = "Cumulative share of cases") +
    nature_theme() +
    theme(aspect.ratio = 1, legend.position = "inside", legend.position.inside = c(0.02, 1),
          legend.justification = c(0, 1), legend.key.height = unit(0.5, "cm"),
          legend.key.width = unit(0.5, "cm"), legend.key.spacing.x = unit(0.15, "cm"))
}

# --------------------------------------------------------------------------- B
panel_B <- function() {
  hm <- rd("heatmap.tsv") %>% mutate(dataset = factor(dataset, levels = c("ClinVar", "DDD")))
  ggplot(hm, aes(factor(pub_q), factor(loeuf_q), fill = rel)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = case_when(rel < 0.01 ~ "<0.01", rel < 1 ~ sprintf("%.2f", rel),
                                    TRUE ~ sprintf("%.1f", rel))),
              size = (BS - 9) / .pt, colour = INK) +
    facet_wrap(~dataset) +
    scale_fill_gradient2(trans = "log10", low = "#4A7BB7", mid = "white", high = "#C0504D", midpoint = 0,
                         name = "Relative cases\nper gene",
                         breaks = c(0.01, 0.1, 1, 5), labels = c("0.01", "0.1", "1", "5")) +
    scale_y_discrete(limits = rev, labels = c("5\n(tolerant)", "4", "3", "2", "1\n(constrained)")) +
    scale_x_discrete(labels = c("1\n(fewest)", "2", "3", "4", "5\n(most)")) +
    labs(x = "Publications per gene (quintile)", y = "LOEUF quintile") +
    nature_theme() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          strip.background = element_blank(), strip.text = element_text(size = BS - 1, face = "bold"),
          axis.text.y = element_text(lineheight = 0.85), panel.spacing = unit(2.2, "lines"),
          legend.position = "right", legend.key.height = unit(1.4, "cm"), legend.key.width = unit(0.5, "cm"))
}

# --------------------------------------------------------------------------- assembly
fig <- (panel_A() | panel_B()) + plot_layout(widths = c(1.15, 2)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 26, colour = "black"))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(OUT_STEM, ".png")), fig, width = 17.5, height = 6.6, dpi = 150, bg = "white")
ggsave(file.path(here, paste0(OUT_STEM, ".pdf")), fig, width = 17.5, height = 6.6, device = cairo_pdf)
cat(sprintf("Wrote %s.png and %s.pdf\n", OUT_STEM, OUT_STEM))
