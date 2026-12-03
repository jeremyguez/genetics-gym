#!/usr/bin/env Rscript
# GeneticsGym manuscript, Supplementary Figs 13 and 14. Produced by `./render.sh supp13 supp14` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Supplementary Note 6 figures, from the tables written by analyses/c2_note6.py (analyses/results/).
#   Figure A (axes)        a  similarity of each method's PC1 and PC2 to the consensus axes, with a random score
#                          b  consensus loadings of the 44 features on PC1 and PC2, grouped by family
#   Figure B (performance) a  within-gene gnomAD depletion of each method by PC1 quintile
#                          b  depletion of single features used as scores, by PC1 quintile
#                          c  GO terms with the lowest and highest mean depletion, and the best method in each
# Outputs: supp_note6_axes.{png,pdf} and supp_note6_performance.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(ggrepel)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
RES <- file.path(here, "data")
source(file.path(here, "figure_font.R"))

POPFREQ_YES <- c("AlphaMissense", "MisFit-S", "MPC", "gMVP", "PrimateAI-3D", "popEVE")
pop_cols <- c("Yes" = "#D55E00", "No" = "#0072B2")
pop_of <- function(m) factor(ifelse(m %in% POPFREQ_YES, "Yes", "No"), levels = c("Yes", "No"))
pop_scale <- scale_colour_manual(values = pop_cols, name = "Incorporates genome-wide\npopulation constraint")

FEATURE_LABEL <- c(
  plddt = "pLDDT", rsasa = "rSASA", foldx_ddg = "FoldX ΔΔG", mobidb_score = "Disorder (MobiDB)",
  ss_helix = "Helix", ss_loop_coil = "Loop/coil", ss_undefined = "SS undefined",
  intra_chain_hydrogen_bond = "Hydrogen bond", intra_chain_nonbonded_interaction = "Nonbonded interaction",
  intra_chain_salt_bridge = "Salt bridge", disulfide_bond = "Disulfide bond", af2bind_pocket = "AF2BIND pocket",
  druggability_score = "Druggability", nonpolar_neutral = "Nonpolar reference", polar_neutral = "Polar reference",
  charged = "Charged reference", aromatic = "Aromatic reference", hydropathy = "Reference hydropathy",
  molar_mass = "Reference molar mass", delta_hydropathy = "Δ hydropathy", delta_molar_mass = "Δ molar mass",
  blosum62 = "BLOSUM62", domain = "Domain", region = "Region", `repeat` = "Repeat", motif = "Motif",
  zinc_finger = "Zinc finger", compositional_bias = "Compositional bias", transmembrane = "Transmembrane",
  intramembrane = "Intramembrane", topological_domain = "Topological domain", signal = "Signal peptide",
  transit_peptide = "Transit peptide", propeptide = "Propeptide", peptide = "Peptide", chain = "Chain",
  all_uniprot_sites = "Binding/active site", acetylation = "Acetylation", methylation = "Methylation",
  phosphorylation = "Phosphorylation", SUMOylation = "SUMOylation", ubiquitination = "Ubiquitination",
  glycosylation = "Glycosylation", lipidation = "Lipidation", cross_link = "Cross-link")
FAMILIES <- c("Structure", "Amino acid", "Domains and regions", "Sites and modifications")

BS <- 13
base_theme <- theme_classic(base_size = BS) +
  theme(plot.tag = element_text(face = "bold", size = BS + 5), legend.position = "bottom")

# ------------------------------------------------------------------ Figure A
m <- fread(file.path(RES, "fig61_matched.tsv"))
setnames(m, 1, "method")
rand <- m[method == "Random"]
m <- m[method != "Random"]
mm <- melt(m, id.vars = "method", measure.vars = c("cos_PC1", "cos_PC2"), variable.name = "pc", value.name = "cos")
mm[, pc := factor(sub("cos_", "", pc), labels = c("Axis 1 (PC1)", "Axis 2 (PC2)"))]
ord <- m[order((cos_PC1 + cos_PC2) / 2), method]
mm[, method := factor(method, levels = ord)]
rr <- data.table(pc = factor(c("Axis 1 (PC1)", "Axis 2 (PC2)")), cos = c(rand$cos_PC1, rand$cos_PC2))
pA <- ggplot(mm, aes(cos, method, colour = pop_of(as.character(method)))) +
  geom_vline(data = rr, aes(xintercept = cos), linetype = "dashed", colour = "grey40") +
  geom_text(data = rr, aes(cos, -Inf, label = "random\nscore"), inherit.aes = FALSE, hjust = 1.1, vjust = -0.3,
            size = 3.3, colour = "grey30", lineheight = 0.85) +
  geom_point(size = 3) +
  facet_wrap(~pc, ncol = 2) +
  pop_scale +
  scale_x_continuous(limits = c(0.5, 1), breaks = seq(0.5, 1, 0.1)) +
  labs(x = "Similarity to the consensus axis (|cosine|)", y = NULL, tag = "a") +
  base_theme + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))

ld <- fread(file.path(RES, "fig61_loadings.tsv"))
ld[, family := factor(family, levels = FAMILIES)]
ld[, label := FEATURE_LABEL[feature]]
ld <- ld[order(family, PC1)]
ld[, label := factor(label, levels = unique(label))]
ll <- melt(ld, id.vars = c("feature", "label", "family"), measure.vars = c("PC1", "PC2"),
           variable.name = "pc", value.name = "loading")
ll[, pc := factor(pc, labels = c("Axis 1\n(PC1)", "Axis 2\n(PC2)"))]
lim <- max(abs(ll$loading))
pB <- ggplot(ll, aes(pc, label, fill = loading)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%+.2f", loading)), size = 3.2,
            colour = ifelse(abs(ll$loading) > 0.6 * lim, "white", "black")) +
  facet_grid(family ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim),
                       name = "Loading", guide = guide_colourbar(barwidth = unit(5, "cm"), title.vjust = 0.8)) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, tag = "b") +
  base_theme + theme(strip.placement = "outside", strip.background = element_blank(),
                     strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1),
                     axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "bottom",
                     panel.spacing.y = unit(0.25, "lines"))

figA <- (pA | pB) + plot_layout(widths = c(1, 1))
ggsave(file.path(here, "supp_note6_axes.png"), figA, width = 13, height = 9.53, dpi = 150)
ggsave(file.path(here, "supp_note6_axes.pdf"), figA, width = 13, height = 9.53, device = cairo_pdf)

# ------------------------------------------------------------------ Figure B
q <- fread(file.path(RES, "fig62_quintiles.tsv"))[axis == "PC1"]
q[, pop := pop_of(vep)]
lab <- q[quintile == 5]
pC <- ggplot(q, aes(quintile, depletion, group = vep, colour = pop)) +
  geom_line(aes(linewidth = vep == "AlphaMissense")) +
  geom_point(size = 1.6) +
  geom_text_repel(data = lab, aes(label = vep), direction = "y", hjust = 0, nudge_x = 0.25, size = 3.2,
                  segment.size = 0.25, segment.colour = "grey60", min.segment.length = 0, box.padding = 0.12,
                  xlim = c(5.1, NA), show.legend = FALSE) +
  scale_linewidth_manual(values = c(`TRUE` = 1.3, `FALSE` = 0.5), guide = "none") +
  scale_x_continuous(breaks = 1:5, labels = c("1\n(weak structural\ncontrast)", "2", "3", "4", "5\n(strong structural\ncontrast)"),
                     expand = expansion(add = c(0.2, 1.6))) +
  pop_scale +
  labs(x = "Gene quintile of axis 1 (PC1)", y = "gnomAD depletion,\ntop 5% within gene", tag = "a") +
  base_theme

f <- fread(file.path(RES, "fig62_features.tsv"))
f[, label := ifelse(feature == "methods (mean)", "Mean of the 18 methods", FEATURE_LABEL[feature])]
kind_cols <- c("structure" = "#7B3294", "amino acid" = "#1B7837", "methods" = "black")
fl <- f[quintile == 5]
pD <- ggplot(f, aes(quintile, depletion, group = feature, colour = kind)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_line(aes(linetype = kind == "methods"), linewidth = 0.9) +
  geom_point(size = 1.8) +
  geom_text_repel(data = fl, aes(label = label), direction = "y", hjust = 0, nudge_x = 0.25, size = 3.4,
                  segment.size = 0.25, segment.colour = "grey60", xlim = c(5.1, NA), show.legend = FALSE) +
  scale_colour_manual(values = kind_cols, breaks = c("structure", "amino acid"),
                      labels = c("Structural feature", "Amino-acid feature"), name = NULL) +
  scale_linetype_manual(values = c(`TRUE` = "dashed", `FALSE` = "solid"), guide = "none") +
  scale_x_continuous(breaks = 1:5, expand = expansion(add = c(0.2, 1.9))) +
  labs(x = "Gene quintile of axis 1 (PC1)", y = "gnomAD depletion of the feature\nused as a score, top 5% within gene",
       tag = "b") +
  base_theme

g <- fread(file.path(RES, "fig62_go.tsv"))
g <- g[order(mean_depletion)]
sel <- rbind(head(g, 10)[, side := "Lowest depletion"], tail(g, 10)[, side := "Highest depletion"])
sel[, side := factor(side, levels = c("Lowest depletion", "Highest depletion"))]
sel[, term_s := ifelse(nchar(term) > 48, paste0(substr(term, 1, 46), "…"), term)]
sel[, term_s := factor(term_s, levels = unique(term_s))]
dep_cols <- grep("^dep_", names(sel), value = TRUE)
long <- melt(sel, id.vars = c("term_s", "side", "best"), measure.vars = dep_cols, variable.name = "method",
             value.name = "dep")
long[, method := sub("^dep_", "", method)]
pE <- ggplot(long, aes(dep, term_s)) +
  geom_point(aes(colour = pop_of(method)), alpha = 0.35, size = 1.4) +
  geom_point(data = long[method == "AlphaMissense"], shape = 18, size = 3.6, colour = pop_cols[["Yes"]]) +
  geom_point(data = sel, aes(mean_depletion, term_s), shape = 124, size = 5, colour = "black") +
  geom_text(data = sel, aes(x = Inf, y = term_s, label = best), hjust = 1, size = 3.1, colour = "grey20") +
  facet_grid(side ~ ., scales = "free_y", space = "free_y") +
  pop_scale +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.28))) +
  labs(x = "gnomAD depletion, top 5% within gene (genes of the GO term)", y = NULL, tag = "c",
       caption = "Dots: the 18 methods (diamond: AlphaMissense); bar: their mean; right: best method") +
  base_theme + theme(strip.background = element_blank(), strip.text.y = element_text(face = "bold", angle = -90),
                     legend.position = "none", plot.caption = element_text(size = BS - 3, colour = "grey30"))

figB <- free((pC | pD) + plot_layout(guides = "collect") & theme(legend.position = "bottom"), side = "l") / pE +
  plot_layout(heights = c(1, 1.35))
ggsave(file.path(here, "supp_note6_performance.png"), figB, width = 15, height = 14, dpi = 150)
ggsave(file.path(here, "supp_note6_performance.pdf"), figB, width = 15, height = 14, device = cairo_pdf)
cat("Wrote supp_note6_axes and supp_note6_performance (.png, .pdf)\n")
