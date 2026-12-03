#!/usr/bin/env Rscript
# Copy of narrative_fig5_cv2026.R with the sample-level cohort split of gnomad_exp_repro:
# house models trained on gnomad_old_v2 (UKB + v2 samples of v4; OE_STEM=gnomad_old_v2,
# FIG5_HOUSE=oldv2) and panel A measured on gnomad_new_v2 (the other v4 samples,
# FIG5_EVAL_STEM=gnomad_new_v2).  Panels B and C use the same scores; panel D is the
# ablation fitted on old v2 and measured on new v2 (vm_run_chantier_v2.sh, step fig5d).
# Run by gg-eval-work/logs_fig5_oldv2/run.sh.
# =====================================================================
# Figure 5 (A-D) -- house models trained on gnomAD v2+UKB, benchmarked on gnomAD new.
#
# Same panels as narrative_fig5.R.  The four models are fitted in sample on the
# v2+UKB counts (featmodel_score.py, OE_STEM=gnomad_v2_ukb); panel A measures
# them on gnomAD new (house_depletion_v2ukb_on_new.py), whose variants are absent
# from v2 and UKB; B and C are the independent benchmarks with the same scores
# (bench_enrich.py / bench_clinvar_wg.py, FIG5_TAG=_v2ukb_ins).  CHIVES is the
# seed-0 fit (fig5_variant.py, tag nodms).  D is the ensemble ablation fitted on
# v2+UKB and measured on gnomAD new (panelD5_v2ukb_on_new.py).
# =====================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel); library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
N_METHODS <- if (file.exists(file.path(DATA, "n_methods.txt"))) {
  as.integer(readLines(file.path(DATA, "n_methods.txt")))
} else 17L
dep_tsv <- file.path(DATA, "house_depletion.tsv")
enr_tsv <- file.path(DATA, "bench_enrich_gw.tsv")
cv_tsv  <- file.path(DATA, "bench_clinvar_wg.tsv")
ens_tsv <- file.path(DATA, "panelD5_ensemble.tsv")
rep_tsv <- file.path(DATA, "panelD5_ensemble_reps.tsv")
stopifnot(file.exists(ens_tsv))
variant <- "nodms"
dms_tag <- "dms"
dms_label <- "CHIVES + DMS"
variants <- "nodms"
var_tsv <- function(f, v) sub("[.]tsv$", sprintf("_%s.tsv", v), f)
stopifnot(file.exists(dep_tsv), file.exists(enr_tsv), file.exists(cv_tsv))
for (v in variants)
  stopifnot(file.exists(var_tsv(dep_tsv, v)), file.exists(var_tsv(enr_tsv, v)),
            file.exists(var_tsv(cv_tsv, v)))
# Key of the corrected Both when it is plotted beside the uncorrected one; the
# "_oof" suffix stays last because panel A appends it to the depletion keys.
dms_key <- function(both) sub("(_oof)?$", "_dms\\1", both)
# Both rows of the standard tables are replaced by those of the variant(s).
swap_both <- function(f, both) {
  a <- fread(f)[score != both]
  for (v in variants) {
    b <- fread(var_tsv(f, v))[score == both]
    if (variant == "both" && v == dms_tag) b[, score := dms_key(both)]
    a <- rbind(a, b, fill = TRUE)
  }
  a
}

pretty_vsm_key <- meta_labels(c(
  AM = "AlphaMissense", ESM_1v = "ESM-1v", EVE = "EVE", MisFit_D = "MisFit-D",
  MisFit_S = "MisFit-S", PAI3D = "PAI3D", cadd = "CADD", cpt = "CPT",
  esm1b = "ESM-1b", gmvp = "gMVP", gpn_msa = "GPN-MSA", mcap = "M-CAP",
  mpc = "MPC", phylop = "PhyloP", polyphen = "PolyPhen", popEVE = "popEVE",
  sift = "SIFT"))
# The three rungs plotted, and only those: the ladder is
#   features -> features + LOEUF -> features + methods (CHIVES).
# LOEUF (gnomAD v2.1.1, so no benchmark individual) is estimated from
# loss-of-function counts, a variant set disjoint from the missense depletion
# being predicted.  LOEUF is added to the descriptors alone and never on top of
# CHIVES: on gnomAD it barely helps there (+0.004 to +0.008 genome-wide) and it
# lowers the within-gene enrichment on balanced ClinVar, so that rung reports
# nothing the first two do not.
# The results tables carry it, and the 15-descriptor pair, either way.
pretty_house <- c(
  featmodel_oof = "Features only", featmodel10_oof = "Features + LOEUF",
  featmodel_vsm_oof = if (variant == "dms") dms_label else "CHIVES")
if (variant == "both") pretty_house <- c(pretty_house, featmodel_vsm_dms_oof = dms_label)
N_PTS <- N_METHODS + length(pretty_house)
POPFREQ_YES <- popfreq_labels(pretty_vsm_key)
pop_cols <- c("Yes" = "#D55E00", "No" = "#0072B2", "Model trained here" = "black")
HOUSE <- names(pretty_house)

# The results tables carry more house models than the figure plots, so every
# panel is restricted to KEEP rather than to whatever happens to be in its file.
KEEP <- c(names(pretty_vsm_key), HOUSE)
nice <- function(s) ifelse(s %in% HOUSE, pretty_house[s], pretty_vsm_key[s])
grp <- function(s) {
  lab <- nice(s)
  factor(ifelse(s %in% HOUSE, "Model trained here",
                ifelse(lab %in% POPFREQ_YES, "Yes", "No")),
         levels = c("Yes", "No", "Model trained here"))
}

# One knob for the whole figure.  Theme sizes are in points and geom text sizes
# are in millimetres, so the geom sizes are derived from BS rather than written
# out, and a change to BS moves every mark together instead of only the axes.
BS <- 20
LBL <- BS * 0.22     # point labels
NOTE <- BS * 0.305   # the corner annotation of each scatter
PT <- BS * 0.185     # published-method marker; house models are 1.5x
# No aspect.ratio: a panel with a fixed ratio cannot stretch to fill its cell, so
# it is centred inside it and patchwork can no longer line the panel edges up
# across the grid.  The canvas is sized so the cells come out near square anyway.
sc_theme <- theme_classic(base_size = BS) +
  theme(axis.title = element_text(size = BS - 1),
        axis.text = element_text(size = BS - 3),
        legend.title = element_text(size = BS - 5, face = "bold"),
        legend.text = element_text(size = BS - 5),
        legend.key.size = unit(BS * 0.023, "cm"),
        legend.background = element_rect(fill = alpha("white", 0.7), colour = NA))

# Published methods and house models share one scale but not one mark: a filled
# circle for the field, a filled diamond for a model, so a reader can find the
# three models without reading a single label.
scat <- function(dt, xlab, ylab, note, logx = FALSE, legend_pos = c(0.99, 0.02),
                 logy = FALSE, ytop = 0.18) {
  # The note is placed in panel coordinates, so it sits at the same height in every
  # panel whatever the scale (data-coordinate -Inf/Inf would be dropped under a log scale).
  p <- ggplot(dt, aes(x, y, colour = g)) +
    geom_point(data = dt[g != "Model trained here"], size = PT) +
    geom_point(data = dt[g == "Model trained here" & label != "CHIVES"], size = PT * 1.5, shape = 18) +
    geom_point(data = dt[label == "CHIVES"], size = PT * 2, shape = 18, show.legend = FALSE) +
    ggrepel::geom_text_repel(
      aes(label = label, fontface = ifelse(g == "Model trained here", "bold", "plain"),
          size = ifelse(label == "CHIVES", LBL * 1.3, LBL),
          point.size = ifelse(label == "CHIVES", PT * 2, ifelse(g == "Model trained here", PT * 1.5, PT))),
      max.overlaps = Inf, min.segment.length = 0.6, point.padding = unit(1, "pt"),
      box.padding = 0.3, seed = 1, show.legend = FALSE) +
    scale_colour_manual(values = pop_cols, drop = FALSE,
                        name = "Incorporates genome-wide\npopulation constraint") +
    scale_size_identity() +
    annotation_custom(grid::textGrob(note, x = unit(0.04, "npc"), y = unit(0.95, "npc"), hjust = 0, vjust = 1,
                                     gp = grid::gpar(fontsize = NOTE * .pt, col = "grey15", lineheight = 1.05))) +
    labs(x = xlab, y = ylab) + sc_theme +
    theme(legend.position = legend_pos,
          legend.justification = c(if (legend_pos[1] > 0.5) 1 else 0,
                                   if (legend_pos[2] > 0.5) 1 else 0))
  if (logx)
    p <- p + scale_x_log10(expand = expansion(mult = c(0.07, 0.10)))
  if (logy)
    p <- p + scale_y_log10(expand = expansion(mult = c(0.06, 0.22)))
  else
    p <- p + scale_y_continuous(expand = expansion(mult = c(0.06, ytop)))
  p
}

# ============================================================= A  wg vs gw
dep <- swap_both(dep_tsv, "featmodel_vsm")[kind == "method" | fit == "insample"]
dep[kind == "house", score := paste0(score, "_oof")]
dep <- dep[score %in% KEEP]
dtA <- dep[, .(score, x = wg, y = gw, label = nice(score), g = grp(score))]
stopifnot(nrow(dtA) == N_PTS, !any(is.na(dtA$label)))
pA <- scat(dtA, sprintf("gnomAD new cohort depletion, top %s within gene", TOP_PCT),
           sprintf("gnomAD new cohort depletion, top %s genome-wide", TOP_PCT),
           sprintf("r = %.2f", cor(dtA$x, dtA$y))) +
  geom_abline(slope = 1, intercept = 0, colour = "grey75", linetype = "dashed")

# ============================================================= B  DDD vs CHD
enr <- swap_both(enr_tsv, "featmodel_vsm_oof")[score %in% KEEP]
mk <- function(ex, ey, dx, dy) {
  a <- dx[eval == ex, .(score, x = enrichment)]
  b <- dy[eval == ey, .(score, y = enrichment)]
  m <- merge(a, b, by = "score")
  m[, `:=`(label = nice(score), g = grp(score))]
  m[!is.na(label)]
}
dtB <- mk("is_pos_dd", "is_pos_chd", enr, enr)
stopifnot(nrow(dtB) == N_PTS)
pB <- scat(dtB, sprintf("DDD, genome-wide top %s  (LR+)", TOP_PCT),
           sprintf("CHD, genome-wide top %s  (LR+)", TOP_PCT),
           sprintf("r = %.2f", cor(dtB$x, dtB$y)),
           ytop = 0.08, legend_pos = c(0.99, 0.02))

# ============================================================= C  SCHEMA vs ClinVar
cvw <- swap_both(cv_tsv, "featmodel_vsm_oof")[score %in% KEEP, .(score, y = enrichment)]
dtC <- merge(enr[eval == "is_pos_schema", .(score, x = enrichment)], cvw,
             by = "score")
dtC[, `:=`(label = nice(score), g = grp(score))]
dtC <- dtC[!is.na(label)]
stopifnot(nrow(dtC) == N_PTS)
pC <- scat(dtC, sprintf("SCHEMA, genome-wide top %s  (LR+)", TOP_PCT),
           sprintf("ClinVar balanced, within-gene top %s  (LR+)", TOP_PCT),
           sprintf("r = %.2f", cor(dtC$x, dtC$y)),
           logy = TRUE, legend_pos = c(0.99, 0.02))

# ============================================================= D  ensemble ablation
ens <- fread(ens_tsv)
ens[, label := pretty_vsm_key[vsm]]
setorder(ens, crude)
ens[, yy := seq_len(.N)]
D_full <- ens$D_complete[1]
band <- if (file.exists(rep_tsv)) fread(rep_tsv) else NULL
seg_col <- c("alone" = "#0072B2", "rest of field" = "#D9A21B")
LD <- rbind(ens[, .(label, yy, v = crude, what = "alone")],
            ens[, .(label, yy, v = D_model, what = "rest of field")])
LD[, what := factor(what, levels = names(seg_col))]

pD <- ggplot()
if (!is.null(band) && nrow(band) > 1)
  pD <- pD + annotate("rect", xmin = min(band$D_model), xmax = max(band$D_model),
                      ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.8)
pD <- pD +
  geom_vline(xintercept = D_full, colour = "grey35", linetype = "dashed",
             linewidth = 0.45) +
  annotate("text", x = D_full, y = nrow(ens) + 1.2, hjust = 1, vjust = 0.4,
           size = LBL, colour = "grey30",
           label = sprintf("complete model (all %s)  ", num_word(nrow(ens)))) +
  geom_segment(data = ens, aes(x = crude, xend = D_model, y = yy, yend = yy),
               colour = "grey70", linewidth = 0.5) +
  geom_point(data = LD, aes(v, yy, colour = what), size = PT * 1.05) +
  geom_text(data = ens[abs(gap) > 0.01],
            aes(x = D_model, y = yy, label = sprintf("%+.3f", -gap)),
            hjust = 1.25, size = LBL * 0.94, colour = "grey20") +
  scale_colour_manual(values = seg_col, name = NULL,
                      labels = c("the method alone",
                                 "features + the other methods")) +
  scale_y_continuous(breaks = ens$yy, labels = ens$label,
                     limits = c(0.4, nrow(ens) + 1.6), expand = c(0.01, 0.01)) +
  scale_x_continuous(expand = expansion(mult = c(0.04, 0.06))) +
  labs(x = "Within-gene gnomAD depletion  (1 \u2212 relative O/E)", y = NULL) +
  theme_classic(base_size = BS) +
  theme(axis.text.y = element_text(size = BS - 3),
        axis.text.x = element_text(size = BS - 3),
        axis.title.x = element_text(size = BS - 1),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.key.size = unit(BS * 0.023, "cm"),
        legend.text = element_text(size = BS - 5),
        legend.margin = margin(t = -2))

# A single 2x2 layout, so patchwork aligns the panel regions across both rows
# despite D's wide method labels.
# free() keeps B's axis title next to its axis instead of aligning it with
# D's wide method labels below.
fig <- pA + free(pB, type = "label", side = "l") + pC + pD +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = BS + 6))

source(file.path(here, "ggym_panel.R")); ggym_panel()
out <- file.path(here, "figure.png")
ggsave(out, fig, width = 17, height = 15.5, dpi = 150, limitsize = FALSE)
ggsave(sub("[.]png$", ".pdf", out), fig, width = 17, height = 15.5,
       limitsize = FALSE)
message(sprintf("Wrote %s", out))
