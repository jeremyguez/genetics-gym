#!/usr/bin/env Rscript
# GeneticsGym manuscript, Fig. 4. Produced by `./render.sh fig4` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Test version of Figure 4 in journal style (180 mm wide, Helvetica 5-7 pt, lowercase bold panel letters, thin
# lines, panel areas aligned across rows and columns). Panels as in fig4_test.R: a, b as in fig4.R; c, each feature
# used alone, gnomAD depletion against balanced ClinVar enrichment; d, the same depletion against the median tracking
# by the methods; e, the Shapley split of the within-gene depletion; f, the structural, amino-acid and conservation
# shares of the feature-explained depletion against within-gene depletion. Pearson correlations throughout, on the
# raw values. Runs fig4.R up to its assembly step for the data and writes fig4_nature.{png,pdf} beside this script;
# fig4.R, fig4_test.R and their outputs are left untouched.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(ggrepel); library(patchwork)})

out_dir <- tryCatch(dirname(normalizePath(sub("^--file=", "",
             grep("^--file=", commandArgs(FALSE), value = TRUE)))), error = function(e) ".")
FIG4 <- out_dir  # fig4.R, its helpers and data/ are beside this script

src <- readLines(file.path(FIG4, "fig4.R"))
src <- src[seq_len(grep("^fig <- ", src) - 1)]
src <- sub('^if \\(length\\(here\\) == 0 .*$', sprintf('here <- "%s"', FIG4), src)
eval(parse(text = src))
source(file.path(FIG4, "ggym_panel.R"))

am <- function(x) {
  if (is.factor(x)) levels(x)[levels(x) == "AlphaMissense"] <- "AM" else x[x == "AlphaMissense"] <- "AM"
  x
}
dtA[, label := am(label)]
prt[, label := am(label)]
LB[, label := am(label)]
lvF <- am(lvF)

# ---------------------------------------------------------------- style
PT <- ggplot2::.pt
TXT <- 6 / PT
LAB <- 5 / PT
LW <- 0.25
PS <- 1.3
th <- theme_classic(base_size = 7, base_family = GGYM_FONT) +
  theme(axis.line = element_line(linewidth = LW), axis.ticks = element_line(linewidth = LW),
        axis.ticks.length = unit(1.5, "pt"), axis.text = element_text(size = 6, colour = "black"),
        axis.title = element_text(size = 7), legend.text = element_text(size = 6),
        legend.title = element_text(size = 6, face = "bold"), legend.key.size = unit(7, "pt"),
        legend.key.spacing.y = unit(1, "pt"), legend.margin = margin(0, 0, 0, 0),
        legend.background = element_blank(), plot.margin = margin(4, 8, 4, 4),
        plot.tag = element_text(size = 8, face = "bold"))
repel <- function(data, ...) ggrepel::geom_text_repel(data = data, aes(label = label), size = LAB, seed = 1,
                                                      max.overlaps = Inf, segment.size = 0.2,
                                                      segment.colour = "grey60", box.padding = 0.2,
                                                      point.padding = 0.1, min.segment.length = 0.1,
                                                      show.legend = FALSE, ...)
corlab <- function(x, y) {
  ct <- cor.test(x, y, method = "pearson")
  sprintf("r = %.2f, %s", ct$estimate,
          if (ct$p.value < 0.001) "P < 0.001" else sprintf("P = %s", signif(ct$p.value, 1)))
}
corner <- function(lab) annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.4, size = TXT, label = lab)
# The y titles of the scatter panels are drawn at a fixed distance from their axis: the column-wide axis title slot is
# widened by the method names of the bar panel in the same column (patchwork 1.3.2 fails on free() in two columns).
ytitle <- function(lab, off, ymin = -Inf) list(
  annotation_custom(grid::textGrob(lab, x = unit(-off, "mm"), rot = 90,
                                   gp = grid::gpar(fontsize = 7, fontfamily = GGYM_FONT, lineheight = 0.9)),
                    ymin = ymin),
  coord_cartesian(clip = "off"))
WG <- sprintf("gnomAD depletion, top %s within gene", TOP_PCT)

# ---------------------------------------------------------------- a
pa <- ggplot(dtA, aes(wg, gw, colour = pop)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey70", linetype = "dashed", linewidth = LW) +
  geom_point(size = PS) +
  ggrepel::geom_text_repel(aes(label = label), size = LAB, seed = 1, max.overlaps = Inf, segment.size = 0.2,
                           box.padding = 0.2, min.segment.length = 0.1, show.legend = FALSE) +
  corner(sprintf("Genome-wide minus within gene:\n%.2f with constraint, %.2f without",
                 gapA[pop == "Yes", m], gapA[pop == "No", m])) +
  scale_colour_manual(values = pop_cols, name = "Genome-wide\npopulation\nconstraint") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = WG, y = NULL) + ytitle(sprintf("gnomAD depletion, top %s genome-wide", TOP_PCT), 6.6) +
  th + theme(legend.position = "inside", legend.position.inside = c(0.99, 0.01), legend.justification = c(1, 0))

# ---------------------------------------------------------------- b
bar_axis <- function(x0, x1) list(
  annotate("segment", x = x0, xend = x1, y = 0.4, yend = 0.4, linewidth = LW),
  theme(axis.ticks.y = element_blank(), axis.line = element_blank()))
pb <- ggplot(LB, aes(share, label)) +
  geom_col(aes(fill = cell), width = 0.72, colour = "white", linewidth = 0.1) +
  geom_point(data = prt, aes(x = -0.035, y = label, colour = pop), size = 0.9, show.legend = FALSE) +
  geom_text(data = prt, aes(x = 1.015, y = label, label = sprintf("%.2f", crude)), hjust = 0, size = LAB,
            colour = "grey25") +
  scale_fill_manual(values = comp_col, labels = comp_lab, breaks = comp_lv, name = NULL,
                    guide = guide_legend(nrow = 2)) +
  scale_colour_manual(values = pop_cols) +
  scale_x_continuous(limits = c(-0.06, 1.1), breaks = seq(0, 1, 0.25), expand = c(0, 0),
                     labels = scales::label_percent(accuracy = 1)) +
  scale_y_discrete(expand = expansion(add = 0.6)) +
  labs(x = sprintf("Share of gnomAD depletion, top %s genome-wide", TOP_PCT), y = NULL) +
  coord_cartesian(clip = "off") +
  th + theme(legend.position = "bottom") + bar_axis(0, 1)

# ---------------------------------------------------------------- c, d (features alone)
FAMILIES <- c("Structure", "Amino acid", "Domains and regions", "Sites and modifications")
fam_cols <- c("Structure" = "#3182bd", "Amino acid" = "#a50f15", "Domains and regions" = "#E08214",
              "Sites and modifications" = "grey60")
t <- fread(file.path(out_dir, "t3_features.tsv"))
setnames(t, 1, "feature")
t[, cv_enr_alone := cv_enr_alone_v11]
fam <- fread(file.path(out_dir, "data", "fig61_loadings.tsv"))[, .(feature, family)]
t <- merge(t, fam, by = "feature")
stopifnot(nrow(t) == 44)
t[, `:=`(family = factor(family, levels = FAMILIES), label = relabel(feature))]
dh <- t[feature == "delta_hydropathy"]

pc <- ggplot(t, aes(dep_alone, cv_enr_alone, colour = family)) +
  geom_hline(yintercept = 1, colour = "grey85", linewidth = LW) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = LW) +
  geom_point(size = PS) +
  repel(t[dep_alone >= 0.06 | cv_enr_alone >= 2.5]) +
  corner(corlab(t$dep_alone, t$cv_enr_alone)) +
  scale_colour_manual(values = fam_cols, name = NULL, drop = FALSE) +
  scale_y_log10(expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = paste(WG, "\n(feature alone)"), y = NULL) +
  ytitle(sprintf("Balanced ClinVar enrichment (LR+),\ntop %s within gene (feature alone)", TOP_PCT), 6.8, ymin = 0) +
  th + theme(legend.position = "inside", legend.position.inside = c(0.99, 0.07), legend.justification = c(1, 0))

pd <- ggplot(t, aes(med_track, dep_alone, colour = family)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = LW) +
  geom_point(size = PS) +
  geom_point(data = dh, size = 3.2, shape = 21, colour = "black", stroke = 0.4) +
  repel(t[(dep_alone >= 0.03 | med_track >= 0.25 | feature == "hydropathy") & feature != "delta_hydropathy"]) +
  ggrepel::geom_text_repel(data = dh, aes(label = label), size = 6 / PT, fontface = "bold", nudge_x = 0.06,
                           nudge_y = 0.01, segment.size = 0.25, segment.colour = "grey40", seed = 1,
                           show.legend = FALSE) +
  corner(corlab(t$med_track, t$dep_alone)) +
  scale_colour_manual(values = fam_cols, guide = "none") +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.06))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = "Median tracking across methods", y = NULL) + ytitle(paste(WG, "\n(feature alone)"), 7.9) +
  th

# ---------------------------------------------------------------- e (Shapley split, from fig4.R)
rect <- function(d) geom_rect(data = d, aes(xmin = lo, xmax = hi, fill = feat,
                                            ymin = as.integer(label) - 0.36, ymax = as.integer(label) + 0.36),
                              colour = "white", linewidth = 0.1)
leg <- function(order, title) guide_legend(order = order, ncol = 1, title = title, title.position = "top")
e_lo <- min(S$lo); e_hi <- max(sh$crude) * 1.13
e_min <- e_lo - 0.02 * (e_hi - e_lo)
pe <- ggplot() +
  rect(S[feat %in% struct_feats]) +
  scale_fill_manual(values = struct_cols, labels = pretty_sh[struct_feats], breaks = struct_feats,
                    guide = leg(1, "Structure")) +
  ggnewscale::new_scale_fill() +
  rect(S[feat %in% aa_feats]) +
  scale_fill_manual(values = aa_cols, labels = pretty_sh[aa_feats], breaks = aa_feats, guide = leg(2, "Amino acid")) +
  ggnewscale::new_scale_fill() +
  rect(S[feat == "phylop"]) +
  scale_fill_manual(values = cons_cols, labels = pretty_sh["phylop"], breaks = "phylop",
                    guide = leg(3, "Conservation")) +
  ggnewscale::new_scale_fill() +
  rect(S[feat == "specific"]) +
  scale_fill_manual(values = spec_col, labels = pretty_sh["specific"], breaks = "specific",
                    guide = leg(4, "Other")) +
  geom_vline(xintercept = 0, linewidth = LW) +
  geom_point(data = sh[, .(crude, yy = seq_len(.N))], aes(crude, yy), shape = 18, size = 1.1) +
  geom_text(data = data.table(y = seq_along(lvF), x = sh$crude, p = pctF), aes(x, y, label = paste0(p, "%")),
            hjust = -0.35, size = LAB, colour = "grey25") +
  scale_y_continuous(breaks = seq_along(lvF), labels = lvF, expand = expansion(add = 0.6)) +
  scale_x_continuous(limits = c(e_min, e_hi), breaks = seq(0, 0.4, 0.1), expand = c(0, 0)) +
  labs(x = WG, y = NULL) +
  coord_cartesian(clip = "off") +
  th + theme(legend.position = "bottom", legend.box = "horizontal", legend.justification = "center") +
  bar_axis(0, 0.4)

# ---------------------------------------------------------------- f (shares vs depletion)
shF <- sh[vsm != "phylop"]
shF[, `:=`(struct = share_rsasa + share_foldx_ddg + share_plddt,
           aa = share_delta_hydropathy + share_delta_molar_mass + share_hydropathy + share_molar_mass,
           cons = share_phylop)]
shF[, expl := struct + aa + cons]
GRP <- c("Structure", "Amino acid", "Conservation")
grp_cols <- c("Structure" = "#3182bd", "Amino acid" = "#a50f15", "Conservation" = "#238b45")
fl <- melt(shF[, .(label, crude, Structure = struct / expl, `Amino acid` = aa / expl, Conservation = cons / expl)],
           id.vars = c("label", "crude"), variable.name = "group", value.name = "frac")
fl[, group := factor(group, levels = GRP)]
grp_lab <- fl[, .(lab = sprintf("%s (%s)", group, corlab(crude, frac))), keyby = group][, setNames(lab, group)]
pf <- ggplot(fl, aes(crude, frac, colour = group)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4) +
  geom_point(size = PS) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), expand = expansion(mult = c(0.05, 0.08))) +
  scale_colour_manual(values = grp_cols, labels = grp_lab, name = NULL, guide = guide_legend(ncol = 1)) +
  labs(x = WG, y = NULL) + ytitle("Share of feature-explained depletion", 7.3) +
  th + theme(legend.position = "bottom", legend.direction = "vertical")

# ---------------------------------------------------------------- assemble
PANEL <- 56
fig <- wrap_plots(pa, pb, pc, pd, pe, pf, ncol = 2) +
  plot_layout(widths = unit(rep(PANEL, 2), "mm"), heights = unit(rep(PANEL, 3), "mm")) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold", family = GGYM_FONT))
W <- 170 / 25.4
H <- 228 / 25.4
ggsave(file.path(out_dir, "fig4_nature.png"), fig, width = W, height = H, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "fig4_nature.pdf"), fig, width = W, height = H, device = cairo_pdf, bg = "white")
cat("Wrote fig4_nature.png and .pdf\n")
