#!/usr/bin/env Rscript
# =====================================================================
# Figure 4 -- six panels, 3 x 2, all reading the same gnomAD O/E quantity.
# Axis labels harmonised: 'tracking' and 'utility' named on the axes, the same
# depletion wording in every panel (defined in the legend).
#
#   A  per-method  : within-gene depletion vs genome-wide depletion, coloured by
#                    whether the method incorporates gene-level population constraint.
#   B  per-method  : exact partition of the GENOME-WIDE depletion into
#                    between-gene / within-gene / both / neither cells
#   C  per-method  : |association with rSASA| vs within-gene depletion
#   D  per-feature : |Spearman with gnomAD| vs |Spearman with ClinVar|
#   E  per-feature : median |feature-association| across methods vs |Spearman|
#   F  per-method  : exact Shapley split of the WITHIN-GENE depletion over the
#                    nine covariates, entered as their rank inside the gene
#
# A and B set up the two axes and show where each method's genome-wide advantage
# comes from; C, D and E work at the feature level; F closes on what the
# covariates account for once the between-gene channel is out of reach.
#
# The two decomposition panels are horizontal, which is what lets the methods'
# labelled bars share a row with a square scatter.
# =====================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel); library(patchwork)
  library(ggnewscale)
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
mech_tsv  <- file.path(DATA, "mech_vsm_gene_corr.tsv")
cv_tsv    <- file.path(DATA, "clinvar_wg_metrics.tsv")
shap_csv  <- file.path(DATA, "shapley.csv")
fig_tag   <- "newv2_labels"
part_tsv  <- file.path(DATA, "panelB.tsv")
crude_tsv <- file.path(DATA, "crude.tsv")
yg_tsv    <- file.path(DATA, "ygnomad.tsv")
stopifnot(file.exists(cv_tsv), file.exists(shap_csv), file.exists(part_tsv))
EVAL <- "gnomad_new_oe"

pretty_vsm_key <- meta_labels(c(
  AM = "AlphaMissense", ESM_1v = "ESM-1v", EVE = "EVE", MisFit_D = "MisFit-D",
  MisFit_S = "MisFit-S", PAI3D = "PAI3D", cadd = "CADD", cpt = "CPT",
  esm1b = "ESM-1b", gmvp = "gMVP", gpn_msa = "GPN-MSA", mcap = "M-CAP",
  mpc = "MPC", phylop = "PhyloP", polyphen = "PolyPhen", popEVE = "popEVE",
  sift = "SIFT"))
# The classification of Figure 2, so the colour means the same thing there and here.
POPFREQ_YES <- popfreq_labels(pretty_vsm_key)
pop_cols <- c("Yes" = "#D55E00", "No" = "#0072B2")

score2mech <- c(
  AM = "AM_score", ESM_1v = "ESM_1v", EVE = "EVE", MisFit_D = "MisFit_D_score",
  MisFit_S = "MisFit_S_score", PAI3D = "score_PAI3D", cadd = "cadd_score",
  cpt = "cpt_score", esm1b = "esm1b", gmvp = "gmvp_score",
  gpn_msa = "gpn_msa_score", mcap = "mcap_score", mpc = "mpc_score",
  phylop = "phylop", polyphen = "polyphen_score", popEVE = "popEVE",
  sift = "sift_score")
pretty_vsm <- c(
  AM_score = "AlphaMissense", ESM_1v = "ESM-1v", EVE = "EVE",
  MisFit_D_score = "MisFit-D", MisFit_S_score = "MisFit-S", score_PAI3D = "PAI3D",
  cadd_score = "CADD", cpt_score = "CPT", esm1b = "ESM-1b", gmvp_score = "gMVP",
  gpn_msa_score = "GPN-MSA", mcap_score = "M-CAP", mpc_score = "MPC",
  phylop = "PhyloP", polyphen_score = "PolyPhen", popEVE = "popEVE",
  sift_score = "SIFT")
# methods named in neither map keep their id as tracking name
NEW_IDS <- setdiff(names(pretty_vsm_key), names(score2mech))
score2mech <- c(score2mech, setNames(NEW_IDS, NEW_IDS))
pretty_vsm <- c(pretty_vsm, pretty_vsm_key[NEW_IDS])
pretty_feat <- c(
  plddt = "pLDDT", rsasa = "Rel. solvent accessibility", foldx_ddg = "FoldX \u0394\u0394G",
  mobidb_score = "Disorder (MobiDB)", delta_hydropathy = "\u0394 Hydropathy",
  blosum62 = "BLOSUM62", delta_molar_mass = "\u0394 Molar mass",
  hydropathy = "Hydropathy", molar_mass = "Molar mass", mutability = "Mutability",
  intra_chain_hydrogen_bond = "Intra-chain H-bond", disulfide_bond = "Disulfide bond",
  active_site = "Active site", binding_site = "Binding site", site = "Site",
  ss_helix = "Helix", ss_strand = "Strand", ss_loop_coil = "Loop / coil",
  ss_turn = "Turn", ss_bridge = "Bridge", ss_undefined = "SS undefined",
  glycosylation = "Glycosylation", lipidation = "Lipidation",
  modified_residue = "Modified residue", cross_link = "Cross-link",
  coiled_coil = "Coiled coil", compositional_bias = "Compositional bias",
  domain = "Domain", region = "Region", repeat_region = "Repeat",
  motif = "Motif", dna_binding = "DNA binding", nucleotide_binding = "NT binding",
  calcium_binding = "Ca binding", transmembrane = "Transmembrane",
  intramembrane = "Intramembrane", zinc_finger = "Zinc finger",
  topological_domain = "Topological domain", signal = "Signal peptide",
  propeptide = "Propeptide", peptide = "Peptide", chain = "Chain",
  transit_peptide = "Transit peptide")
relabel <- function(x) ifelse(x %in% names(pretty_feat), pretty_feat[x], x)

BS <- 15
scatter_theme <- theme_classic(base_size = BS) +
  theme(aspect.ratio = 1,
        axis.title = element_text(size = BS - 1),
        axis.text = element_text(size = BS - 3))
bar_theme <- theme_classic(base_size = BS) +
  theme(axis.text.y = element_text(size = BS - 4),
        axis.title.x = element_text(size = BS - 1),
        legend.key.size = unit(0.36, "cm"),
        legend.text = element_text(size = BS - 6),
        legend.title = element_text(size = BS - 5, face = "bold"),
        legend.spacing.y = unit(0.05, "cm"),
        legend.margin = margin(0, 0, 0, 0))

base_panel <- function(dt, xlab, ylab, corlab, psize, lsize) {
  ggplot(dt, aes(x, y)) +
    geom_point(shape = 21, size = psize, fill = "steelblue", colour = "white",
               stroke = 0.4) +
    ggrepel::geom_text_repel(aes(label = label), size = lsize, max.overlaps = 30,
                             colour = "grey20", seed = 1) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.15, vjust = 1.25, size = 5,
             colour = "grey15", lineheight = 1.05, label = corlab) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.18))) +
    labs(x = xlab, y = ylab) + scatter_theme
}

# ---- shared inputs for C / D / E -------------------------------------------
mech      <- fread(mech_tsv)
feat_cols <- setdiff(names(mech), c("gene", "vsm"))
drop_feat <- intersect(c("mu_snp", "mutability"), feat_cols)
avg <- mech[, lapply(.SD, mean, na.rm = TRUE), by = vsm, .SDcols = feat_cols]
X   <- as.matrix(avg[, ..feat_cols]); X[is.na(X)] <- 0
rownames(X) <- avg$vsm

if (nzchar(yg_tsv)) {
  m_yg <- fread(yg_tsv)
  y_gnomad <- setNames(m_yg$depletion, score2mech[m_yg$score])
} else {
  m_oe <- fread(oe_tsv)[eval == EVAL & stat == "obs_exp_ratio" & filter == "none"]
  y_gnomad <- setNames(1 - m_oe$adjustment_ratio, score2mech[m_oe$score])
}
y_gnomad <- y_gnomad[!is.na(names(y_gnomad))]
m_cv <- fread(cv_tsv)[stat == "enrichment" & filter == "none" &
                      level == "within_gene"]
y_clinvar <- setNames(m_cv$value, score2mech[m_cv$score])
y_clinvar <- y_clinvar[!is.na(names(y_clinvar))]
feat_cor <- function(yy) {
  cc <- intersect(rownames(X), names(yy))
  abs(apply(X[cc, ], 2,
            function(col) suppressWarnings(cor(col, yy[cc], method = "spearman"))))
}
featB <- setdiff(feat_cols, drop_feat)
gx <- feat_cor(y_gnomad); cy <- feat_cor(y_clinvar)

# =========================================================== A  wg vs gw
if (nzchar(crude_tsv)) {
  dtA <- fread(crude_tsv)[vsm %in% names(pretty_vsm_key)]
} else {
  cr <- fread(crude_csv)[estimand == "predicted" & mode == "insample" &
                         vsm %in% names(pretty_vsm_key)]
  dtA <- merge(cr[selection == "wg", .(vsm, wg = crude)],
               cr[selection == "gw", .(vsm, gw = crude)], by = "vsm")
}
dtA[, label := pretty_vsm_key[vsm]]
dtA[, pop := factor(ifelse(label %in% POPFREQ_YES, "Yes", "No"),
                    levels = c("Yes", "No"))]
stopifnot(nrow(dtA) == N_METHODS)
rhoA <- cor(dtA$wg, dtA$gw, method = "spearman")
gapA <- dtA[, .(m = mean(gw - wg)), by = pop]
pA <- ggplot(dtA, aes(wg, gw, colour = pop)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey75", linetype = "dashed") +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(aes(label = label), size = 3.5, max.overlaps = 30,
                           seed = 1, show.legend = FALSE) +
  scale_colour_manual(values = pop_cols, name = "Incorporates gene-level\npopulation constraint") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.12, vjust = 1.25, size = 5,
           colour = "grey15", lineheight = 1.05,
           label = sprintf("Spearman %.2f\nmean gap  %.2f vs %.2f", rhoA,
                           gapA[pop == "Yes", m], gapA[pop == "No", m])) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.20))) +
  labs(x = sprintf("gnomAD depletion, top %s within gene", TOP_PCT),
       y = sprintf("gnomAD depletion, top %s genome-wide", TOP_PCT)) +
  scatter_theme +
  theme(legend.position = c(0.99, 0.02), legend.justification = c(1, 0),
        legend.title = element_text(size = BS - 5, face = "bold"),
        legend.text = element_text(size = BS - 5),
        legend.key.size = unit(0.35, "cm"),
        legend.background = element_rect(fill = alpha("white", 0.7), colour = NA))

# =========================================================== B  between/within
prt <- fread(part_tsv)
prt[, label := pretty_vsm_key[model]]
comp_lv <- c("gene_only", "within_only", "both", "neither")
comp_lab <- c(gene_only = "between-gene only", within_only = "within-gene only",
              both = "both axes (overlap)",
              neither = "interaction (neither alone)")
comp_col <- setNames(c("#2E6CA4", "#E1A730", "#3B7A57", "#9B59B6"), comp_lv)
lvB <- prt[order(crude)]$label
LB <- melt(prt, id.vars = c("label", "crude"), measure.vars = comp_lv,
           variable.name = "cell", value.name = "v")
LB[, `:=`(label = factor(label, levels = lvB),
          cell = factor(as.character(cell), levels = comp_lv))]
# Stack positives rightward from zero and negatives leftward, so a cell that is
# enriched rather than depleted reads as a bar crossing the axis.
setorder(LB, label, cell)
LB[, `:=`(lo = NA_real_, hi = NA_real_)]
for (lb in lvB) {
  ix <- which(LB$label == lb)
  cp <- 0; cn <- 0
  for (k in ix) {
    v <- LB$v[k]
    if (v >= 0) { LB$lo[k] <- cp; LB$hi[k] <- cp + v; cp <- cp + v }
    else        { LB$lo[k] <- cn + v; LB$hi[k] <- cn;  cn <- cn + v }
  }
}
prtO <- prt[order(crude)]
prtO[, yy := seq_len(.N)]
pctB <- prtO[, round(100 * gene_only / crude)]
pB <- ggplot() +
  geom_rect(data = LB, aes(xmin = lo, xmax = hi, fill = cell,
                           ymin = as.integer(label) - 0.4,
                           ymax = as.integer(label) + 0.4),
            colour = "white", linewidth = 0.12) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.35) +
  geom_point(data = prtO, aes(x = crude, y = yy), shape = 18, size = 2.2) +
  geom_text(data = data.table(y = seq_along(lvB), x = prtO$crude, p = pctB),
            aes(x, y, label = paste0(p, "%")), hjust = -0.35, size = 2.7,
            colour = "grey25") +
  scale_fill_manual(values = comp_col, labels = comp_lab, breaks = comp_lv,
                    name = "Decomposition") +
  scale_y_continuous(breaks = seq_along(lvB), labels = lvB,
                     expand = c(0.015, 0.015)) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.13))) +
  labs(x = sprintf("gnomAD depletion, top %s genome-wide", TOP_PCT), y = NULL) +
  bar_theme +
  theme(legend.position = c(0.98, 0.03), legend.justification = c(1, 0),
        legend.background = element_rect(fill = alpha("white", 0.75), colour = NA))

# =========================================================== C / D / E
ccC <- intersect(rownames(X), names(y_gnomad))
dtC <- data.table(vsm = ccC, x = abs(X[ccC, "rsasa"]), y = y_gnomad[ccC])
dtC[, label := ifelse(vsm %in% names(pretty_vsm), pretty_vsm[vsm], vsm)]
dtC[, pop := factor(ifelse(label %in% POPFREQ_YES, "Yes", "No"),
                    levels = c("Yes", "No"))]
pC <- ggplot(dtC, aes(x, y, colour = pop)) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(aes(label = label), size = 3.5, max.overlaps = 30,
                           seed = 1, show.legend = FALSE) +
  scale_colour_manual(values = pop_cols, name = "Incorporates gene-level\npopulation constraint") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.15, vjust = 1.25, size = 5,
           colour = "grey15", lineheight = 1.05,
           label = sprintf("Spearman %.2f\nPearson %.2f",
                           cor(dtC$x, dtC$y, method = "spearman"),
                           cor(dtC$x, dtC$y))) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.18))) +
  labs(x = "Within-gene tracking of relative solvent accessibility",
       y = sprintf("gnomAD depletion, top %s within gene", TOP_PCT)) +
  scatter_theme +
  theme(legend.position = c(0.99, 0.02), legend.justification = c(1, 0),
        legend.title = element_text(size = BS - 5, face = "bold"),
        legend.text = element_text(size = BS - 5),
        legend.key.size = unit(0.35, "cm"),
        legend.background = element_rect(fill = alpha("white", 0.7), colour = NA))

dtD <- data.table(feature = featB, x = gx[featB], y = cy[featB],
                  label = relabel(featB))
pD <- base_panel(dtD,
                 "Utility, gnomAD",
                 "Utility, balanced ClinVar",
                 sprintf("Spearman %.2f\nPearson %.2f",
                         cor(dtD$x, dtD$y, method = "spearman", use = "complete.obs"),
                         cor(dtD$x, dtD$y, use = "complete.obs")), 3.0, 3.0) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = "dashed")

dtE <- data.table(feature = featB, x = apply(abs(X), 2, median)[featB],
                  y = gx[featB], label = relabel(featB))
pE <- base_panel(dtE,
                 "Median tracking across methods",
                 "Utility, gnomAD",
                 sprintf("Spearman %.2f\nPearson %.2f",
                         cor(dtE$x, dtE$y, method = "spearman", use = "complete.obs"),
                         cor(dtE$x, dtE$y, use = "complete.obs")), 3.0, 3.0)

# =========================================================== F  Shapley wg
FEATS <- c("rsasa", "foldx_ddg", "plddt", "delta_hydropathy",
           "delta_molar_mass", "hydropathy", "molar_mass", "phylop")
pretty_sh <- c(rsasa = "rSASA", foldx_ddg = "FoldX \u0394\u0394G", plddt = "pLDDT",
               delta_hydropathy = "\u0394 hydropathy",
               delta_molar_mass = "\u0394 molar mass", hydropathy = "Hydropathy",
               molar_mass = "Molar mass", phylop = "PhyloP",
               specific = "Method-specific")
struct_feats <- c("rsasa", "foldx_ddg", "plddt")
aa_feats <- c("delta_hydropathy", "delta_molar_mass", "hydropathy", "molar_mass")
struct_cols <- c(rsasa = "#08519c", foldx_ddg = "#3182bd", plddt = "#6baed6")
aa_cols <- c(delta_hydropathy = "#a50f15",
             delta_molar_mass = "#fb6a4a", hydropathy = "#fc9272",
             molar_mass = "#fcbba1")
cons_cols <- c(phylop = "#238b45")
spec_col <- c(specific = "grey35")

sh <- fread(shap_csv)[estimand == "predicted" & mode == "insample" &
                      selection == "wg" & vsm %in% names(pretty_vsm_key)]
stopifnot(nrow(sh) == N_METHODS)
FEATS <- FEATS[paste0("share_", FEATS) %in% names(sh)]
struct_feats <- intersect(struct_feats, FEATS)
sh[, label := pretty_vsm_key[vsm]]
setorder(sh, crude)
lvF <- sh$label
comp_order <- c(FEATS, "specific")
segs <- list(); k <- 1
for (i in seq_len(nrow(sh))) {
  vals <- c(sapply(FEATS, function(f) sh[[paste0("share_", f)]][i]),
            specific = sh$specific[i])
  cp <- 0; cn <- 0
  for (f in comp_order[vals > 0]) {
    h <- vals[[f]]
    segs[[k]] <- data.table(label = sh$label[i], feat = f, lo = cp, hi = cp + h)
    cp <- cp + h; k <- k + 1
  }
  for (f in comp_order[vals < 0]) {
    h <- vals[[f]]
    segs[[k]] <- data.table(label = sh$label[i], feat = f, lo = cn + h, hi = cn)
    cn <- cn + h; k <- k + 1
  }
}
S <- rbindlist(segs)
S[, label := factor(label, levels = lvF)]
S[, feat := factor(feat, levels = comp_order)]
pctF <- round(100 * rowSums(as.matrix(sh[, paste0("share_", FEATS), with = FALSE])) /
              sh$crude)

rectF <- function(d) geom_rect(
  data = d, aes(xmin = lo, xmax = hi, fill = feat,
                ymin = as.integer(label) - 0.4, ymax = as.integer(label) + 0.4),
  colour = "white", linewidth = 0.12)
pF <- ggplot() +
  rectF(S[feat %in% struct_feats]) +
  scale_fill_manual(values = struct_cols, labels = pretty_sh[struct_feats],
                    name = "Structure", breaks = struct_feats,
                    guide = guide_legend(order = 1)) +
  ggnewscale::new_scale_fill() +
  rectF(S[feat %in% aa_feats]) +
  scale_fill_manual(values = aa_cols, labels = pretty_sh[aa_feats],
                    name = "Amino acid", breaks = aa_feats,
                    guide = guide_legend(order = 2)) +
  ggnewscale::new_scale_fill() +
  rectF(S[feat == "phylop"]) +
  scale_fill_manual(values = cons_cols, labels = pretty_sh["phylop"],
                    name = "Conservation", breaks = "phylop",
                    guide = guide_legend(order = 3)) +
  ggnewscale::new_scale_fill() +
  rectF(S[feat == "specific"]) +
  scale_fill_manual(values = spec_col, labels = pretty_sh["specific"],
                    name = NULL, breaks = "specific",
                    guide = guide_legend(order = 4)) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.35) +
  geom_point(data = sh[, .(crude, yy = seq_len(.N))], aes(x = crude, y = yy),
             shape = 18, size = 2.2) +
  geom_text(data = data.table(y = seq_along(lvF), x = sh$crude, p = pctF),
            aes(x, y, label = paste0(p, "%")), hjust = -0.3, size = 2.7,
            colour = "grey25") +
  scale_y_continuous(breaks = seq_along(lvF), labels = lvF,
                     expand = c(0.015, 0.015)) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.13))) +
  labs(x = sprintf("gnomAD depletion, top %s within gene", TOP_PCT), y = NULL) +
  bar_theme

fig <- (pA | pB) / (pC | pD) / (pE | pF) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 20))

source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, "figure.png"), fig, width = 15, height = 19.5, dpi = 150, limitsize = FALSE)
ggsave(file.path(here, "figure.pdf"), fig, width = 15, height = 19.5, limitsize = FALSE)
