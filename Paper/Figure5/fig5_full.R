#!/usr/bin/env Rscript
# GeneticsGym manuscript, Fig. 5. Produced by `./render.sh fig5` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Fig. 5 with the redundancy panels. A-C are those of fig5.R (its code is evaluated up to its panel D, unchanged);
# then D, dendrogram of the 18 methods, CHIVES and its residue features (average linkage on 1 - |Spearman|,
# genome-wide, as dendrogram.py); E, genome-wide gnomAD depletion of CHIVES refitted without each group (as
# logo_fig.py) then without each member of the group alone, and without the methods trained on clinical variants.
# Usage: Rscript fig5_full.R FIG5_WORK_DIR REDUNDANCY_DIR OUT_STEM
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel); library(patchwork); library(dendextend)
})
args <- commandArgs(TRUE)
here <- normalizePath(args[1])
red <- normalizePath(args[2])
out <- args[3]

ex <- parse(file.path(here, "fig5.R"))
first <- vapply(ex, function(e) deparse(e)[1], "")
for (i in seq_len(which(startsWith(first, "ens <- fread"))[1] - 1))
  if (!grepl("^(here <-|if \\(length\\(here\\))", first[i])) eval(ex[[i]], globalenv())

source(file.path(red, "logo_panel.R"))
source(file.path(red, "figure_font.R"))
groups <- group_table(red)
grp_tab <- groups$tab
group_cols <- groups$cols

# ============================================================= D  dendrogram
cm <- fread(file.path(red, "corr_all/spearman_all_gw.tsv"))
M <- as.matrix(cm[, -1])
dimnames(M) <- list(cm$name, cm$name)
hc <- hclust(as.dist(1 - abs(M)), "average")
gd <- as.ggdend(as.dendrogram(hc))
leaves <- as.data.table(gd$labels)[, name := as.character(label)]
leaves <- merge(leaves[, .(x, name)], grp_tab, by = "name")
stopifnot(nrow(leaves) == nrow(M))
pD <- ggplot() +
  geom_segment(data = gd$segments, aes(x, y, xend = xend, yend = yend), colour = "grey35", linewidth = 0.9) +
  geom_text(data = leaves, aes(x, -0.02, label = label, colour = group), angle = 90, hjust = 1,
            size = LBL * 1.4, fontface = "bold", key_glyph = "point") +
  scale_colour_manual(values = group_cols, breaks = names(group_cols), name = NULL) +
  scale_y_continuous(limits = c(-0.55, max(gd$segments$y)), breaks = seq(0, 1, 0.2),
                     expand = expansion(mult = c(0, 0.03))) +
  scale_x_continuous(expand = expansion(add = 0.6)) +
  labs(x = NULL, y = "1 \u2212 |Spearman|, genome-wide") +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 8, shape = 15)),
         y = guide_axis(cap = "both")) +
  theme_classic(base_size = BS) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        axis.text.y = element_text(size = BS - 3), axis.title.y = element_text(size = BS - 1, hjust = 0.8),
        legend.position = "right", legend.text = element_text(size = BS + 2),
        legend.key.spacing.y = unit(10, "pt"))

# ============================================================= E  leave one group out, then one member out
pE <- logo_panel(logo_lomo_rows(red, groups, group_label = "Whole group"), logo_tests(red), "gnomad", sprintf("depletion@%g", TOPQ),
                 sprintf("gnomAD depletion, genome-wide top %s", TOP_PCT), what = "the group or input",
                 flip = TRUE)
pE <- pE + labs(x = sprintf("gnomAD depletion,\ngenome-wide top %s\nchange (%% of CHIVES = %s)", TOP_PCT,
                            sub(".*= (.*)\\)$", "\\1", get_labs(pE)$x)))

top_tag <- function(p, tag) p + labs(title = tag) +
  theme(plot.title = element_text(face = "bold", size = BS + 6), plot.title.position = "plot")
top <- (guide_area() / (top_tag(pA, "a") + top_tag(pB, "b") + top_tag(pC, "c") + plot_layout(ncol = 3)) +
         plot_layout(guides = "collect", heights = c(0.06, 1))) &
  scale_colour_manual(values = pop_cols, drop = FALSE, name = "Incorporates genome-wide population constraint") &
  theme(legend.direction = "horizontal",
        legend.title = element_text(size = BS - 2, face = "bold"), legend.text = element_text(size = BS - 2),
        legend.background = element_blank())
fig <- free(top) /
  free(pD) /
  pE +
  plot_layout(heights = c(1, 0.75, 0.75)) +
  plot_annotation(tag_levels = list(c("", "", "", "d", "e"))) &
  theme(plot.tag = element_text(face = "bold", size = BS + 6))
ggsave(paste0(out, ".png"), fig, width = 21, height = 24.23, dpi = 150, bg = "white", limitsize = FALSE)
ggsave(paste0(out, ".pdf"), fig, width = 21, height = 24.23, limitsize = FALSE, device = cairo_pdf)
message(sprintf("Wrote %s.png", out))
