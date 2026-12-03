#!/usr/bin/env Rscript
# GeneticsGym manuscript, Supplementary Fig. 6. Produced by `./render.sh supp6` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Supplementary version of the Fig. 5 benchmark panels (A-C of fig5.R) with the seven supplementary methods
# and CHIVES-supp. Every point is evaluated on the same rows: those scored by the 18 methods, the 7 extra methods
# and the house models (inner merge), so the values of the 18 differ slightly from Fig. 5.
# Input: results.tsv of side/extra18.py (fig5_extra_evaluation), the first argument if given; output:
# supp_fig_extra.png / .pdf next to this file, or in the directory of the second argument.
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel); library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
args <- commandArgs(TRUE)
res_tsv <- if (length(args) >= 1) args[1] else file.path(here, "data", "results.tsv")
out_dir <- if (length(args) >= 2) args[2] else here
source(file.path(here, "figure_font.R"))
# The methods-only model is evaluated but not plotted, as in Fig. 5.
res <- fread(res_tsv)[method != "vsmmodel"]

pretty <- c(
  AM = "AlphaMissense", ESM_1v = "ESM-1v", EVE = "EVE", MisFit_D = "MisFit-D",
  MisFit_S = "MisFit-S", PAI3D = "PAI3D", cadd = "CADD", cpt = "CPT",
  esm1b = "ESM-1b", gmvp = "gMVP", gpn_msa = "GPN-MSA", mcap = "M-CAP",
  mpc = "MPC", phylop = "PhyloP", polyphen = "PolyPhen", popEVE = "popEVE",
  sift = "SIFT",
  REVEL = "REVEL", VEST4 = "VEST4", BayesDel_noAF = "BayesDel (noAF)",
  BayesDel_addAF = "BayesDel (addAF)", ClinPred = "ClinPred", MetaRNN = "MetaRNN",
  VARITY_R = "VARITY_R", VARITY_R_LOO = "VARITY_R (LOO)",
  featmodel = "Features only", featmodel10 = "Features + LOEUF",
  featmodel_vsm = "CHIVES", CHIVES_supp_noAF = "CHIVES + supp. methods",
  CHIVES_supp = "CHIVES + supp. methods (AF input)")
HOUSE <- c("featmodel", "featmodel10", "featmodel_vsm", "CHIVES_supp_noAF", "CHIVES_supp")
EXTRA <- c("VEST4", "BayesDel_noAF", "BayesDel_addAF", "ClinPred", "MetaRNN", "VARITY_R", "VARITY_R_LOO")
# the variant's own gnomAD allele frequency is an input of the model
AF_INPUT <- c("BayesDel_addAF", "ClinPred", "MetaRNN")
POPFREQ_YES <- c("AM", "MisFit_S", "mpc", "gmvp", "PAI3D", "popEVE")
stopifnot(all(unique(res$method) %in% names(pretty)))

pop_cols <- c("Yes" = "#D55E00", "No" = "#0072B2", "AF as input" = "#CC79A7", "Model trained here" = "black")
# The models trained here are told apart by their symbol, not by text labels, which overlapped where they cluster.
HOUSE_ORDER <- c("featmodel_vsm", "CHIVES_supp_noAF", "CHIVES_supp", "featmodel10", "featmodel")
shapes <- c("Published (18)" = 16, "Supplementary (7)" = 17,
            setNames(c(23, 5, 9, 15, 0), pretty[HOUSE_ORDER]))
grp <- function(s) factor(ifelse(s %in% HOUSE, "Model trained here",
                          ifelse(s %in% AF_INPUT, "AF as input",
                          ifelse(s %in% POPFREQ_YES, "Yes", "No"))), levels = names(pop_cols))
set_kind <- function(s) factor(ifelse(s %in% HOUSE, pretty[s],
                               ifelse(s %in% EXTRA, "Supplementary (7)", "Published (18)")),
                               levels = names(shapes))

val <- function(ds, met) res[dataset == ds & metric == met, .(method, v = value)]
pair <- function(dx, mx, dy, my) {
  m <- merge(val(dx, mx)[, .(method, x = v)], val(dy, my)[, .(method, y = v)], by = "method")
  m[, `:=`(label = pretty[method], g = grp(method), k = set_kind(method))]
  stopifnot(nrow(m) == length(pretty))
  m
}

BS <- 20
LBL <- BS * 0.23
NOTE <- BS * 0.305
PT <- BS * 0.185
sc_theme <- theme_classic(base_size = BS) +
  theme(axis.title = element_text(size = BS - 1),
        axis.text = element_text(size = BS - 3),
        legend.title = element_text(size = BS - 3, face = "bold"),
        legend.text = element_text(size = BS - 3),
        legend.key.size = unit(BS * 0.03, "cm"))

scat <- function(dt, xlab, ylab, logy = FALSE, ytop = 0.18) {
  ax <- min(dt$x)
  ay <- max(dt$y) * (if (logy) 1.8 else 1.06)
  note <- sprintf("Spearman %.2f", cor(dt$x, dt$y, method = "spearman"))
  house <- dt$g == "Model trained here"
  p <- ggplot(dt, aes(x, y, colour = g, shape = k)) +
    geom_point(data = dt[!house], size = PT) +
    geom_point(data = dt[house], size = PT * 1.6, stroke = 1.6, fill = "black") +
    ggrepel::geom_text_repel(
      aes(label = ifelse(house, "", label), point.size = ifelse(house, PT * 2.4, PT)),
      size = LBL, max.overlaps = Inf, min.segment.length = 0, segment.colour = "grey55",
      box.padding = 0.45, point.padding = 0.2, force = 2, max.time = 5, max.iter = 1e5,
      seed = 1, show.legend = FALSE) +
    scale_colour_manual(values = pop_cols, drop = FALSE,
                        name = "Incorporates genome-wide\npopulation constraint",
                        guide = guide_legend(override.aes = list(shape = c(16, 16, 16, 18)))) +
    scale_shape_manual(values = shapes, drop = FALSE, name = "Method set",
                       guide = guide_legend(override.aes = list(size = PT * 1.3, stroke = 1.3, fill = "black"))) +
    scale_continuous_identity(aesthetics = "point.size") +
    annotate("text", x = ax, y = ay, hjust = 0, vjust = 1, size = NOTE,
             colour = "grey15", label = note) +
    labs(x = xlab, y = ylab) + sc_theme
  if (logy)
    p <- p + scale_y_log10(expand = expansion(mult = c(0.06, 0.22)))
  else
    p <- p + scale_y_continuous(expand = expansion(mult = c(0.06, ytop)))
  p
}

pA <- scat(pair("gnomad", "depletion_wg@0.95", "gnomad", "depletion@0.95"),
           "gnomAD new cohort depletion, top 5% within gene",
           "gnomAD new cohort depletion, top 5% genome-wide") +
  geom_abline(slope = 1, intercept = 0, colour = "grey75", linetype = "dashed")
pB <- scat(pair("dd", "enrichment@0.95", "chd", "enrichment@0.95"),
           "DDD, genome-wide top 5%  (LR+)", "CHD, genome-wide top 5%  (LR+)", ytop = 0.08)
pC <- scat(pair("schema", "enrichment@0.95", "clinvar_balanced", "enrichment_wg@0.95"),
           "SCHEMA, genome-wide top 5%  (LR+)", "ClinVar balanced, within-gene top 5%  (LR+)",
           logy = TRUE) +
  scale_x_continuous(expand = expansion(mult = c(0.22, 0.12)))

fig <- pA + pB + pC + guide_area() +
  plot_layout(ncol = 2, guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = BS + 6))
out <- file.path(out_dir, "supp_fig_extra.png")
ggsave(out, fig, width = 18, height = 16, dpi = 150, limitsize = FALSE)
ggsave(sub("[.]png$", ".pdf", out), fig, width = 18, height = 16, limitsize = FALSE)
message(sprintf("Wrote %s", out))
