#!/usr/bin/env Rscript
# GeneticsGym manuscript, Extended Data Fig. 9. Produced by `./render.sh ed9` in the Paper folder (see ../README.md).
# Figure numbers and file names in the comments below may be those of earlier drafts.
# Extended Data Fig. 9 of manuscript v3: features used alone as scores, alongside the 18 methods.
#   a  within-gene gnomAD depletion versus within-gene balanced ClinVar enrichment (panel c of the v2.3 figure,
#      unchanged: data/ygnomad.tsv, data/feature_alone_utility.tsv)
#   b  within-gene enrichment on DDD versus SCHEMA (data/feature_alone_enrichment.tsv, feature_alone_cohorts.py);
#      the confidence intervals are in that table, not drawn
# The publication-year panels of the v2.3 figure are dropped. Run by draw_ed9_features.py in a work folder.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork) })
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
pretty <- meta_labels(c(AM = "AlphaMissense", mcap = "M-CAP", esm1b = "ESM-1b", gmvp = "gMVP",
  phylop = "phyloP", sift = "SIFT", cadd = "CADD", cpt = "CPT-1", gpn_msa = "GPN-MSA", ESM_1v = "ESM-1v",
  EVE = "EVE", popEVE = "popEVE", PAI3D = "PrimateAI-3D", MisFit_D = "MisFit-D", MisFit_S = "MisFit-S",
  mpc = "MPC", polyphen = "PolyPhen-2"))
F5 <- c(rsasa = "Relative solvent accessibility", foldx_ddg = "FoldX ΔΔG", plddt = "pLDDT",
        delta_hydropathy = "Δ hydropathy", delta_molar_mass = "Δ molar mass")
KIND_COLS <- c(Method = "grey35", `Feature alone` = "#B2182B")
KIND_SHAPES <- c(Method = 16, `Feature alone` = 17)

BS <- 15
th <- theme_classic(base_size = BS) +
  theme(aspect.ratio = 1, plot.tag = element_text(face = "bold", size = 20),
        axis.title = element_text(size = BS - 1), axis.text = element_text(size = BS - 3))
scales_kind <- list(scale_colour_manual(values = KIND_COLS, name = NULL),
                    scale_shape_manual(values = KIND_SHAPES, name = NULL))

# ---------------------------------------------------------------- a
g <- fread(file.path(DATA, "ygnomad.tsv"))[, .(method = score, gnomad = depletion)]
fa <- fread(file.path(DATA, "feature_alone_utility.tsv"))
perf <- merge(g, fa[is_method == TRUE, .(method = score, clinvar)], by = "method")
perf[, label := pretty[method]]
stopifnot(nrow(perf) == 18)
da <- rbind(perf[, .(label, gnomad, clinvar, kind = "Method")],
            fa[score %in% paste0("feat_", names(F5)),
               .(label = F5[sub("^feat_", "", score)], gnomad, clinvar, kind = "Feature alone")])
stopifnot(nrow(da) == 23)
pa <- ggplot(da, aes(gnomad, clinvar, colour = kind, shape = kind)) + geom_point(size = 3.2) +
  geom_text_repel(aes(label = label), size = 3.7, max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  scale_y_log10() + scales_kind +
  labs(x = sprintf("gnomAD depletion, top %s within gene", TOP_PCT),
       y = sprintf("Balanced ClinVar enrichment, top %s within gene", TOP_PCT), tag = "a") + th

# ---------------------------------------------------------------- b
e <- fread(file.path(DATA, "feature_alone_enrichment.tsv"))[label %in% c("y__dd", "y__schema")]
e[, ds := ifelse(label == "y__dd", "ddd", "schema")]
w <- dcast(e, score ~ ds, value.var = c("enrichment", "ci_low", "ci_high"))
w[, kind := ifelse(startsWith(score, "feat:"), "Feature alone", "Method")]
w <- w[kind == "Method" | score %in% paste0("feat:", names(F5))]
w[, label := ifelse(kind == "Method", pretty[score], F5[sub("^feat:", "", score)])]
stopifnot(nrow(w) == 23, !anyNA(w$label))
pb <- ggplot(w, aes(enrichment_ddd, enrichment_schema, colour = kind, shape = kind)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_point(size = 3.2) +
  geom_text_repel(aes(label = label), size = 3.7, max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  scales_kind +
  labs(x = sprintf("DDD enrichment, top %s within gene", TOP_PCT),
       y = sprintf("SCHEMA enrichment, top %s within gene", TOP_PCT), tag = "b") + th

fig <- (pa | pb) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.text = element_text(size = BS - 1))
out <- file.path(here, "figure.png")
ggsave(out, fig, width = 12.4, height = 7, dpi = 170)
ggsave(sub("[.]png$", ".pdf", out), fig, width = 12.4, height = 7, device = cairo_pdf)
ct <- function(x, y) { t <- cor.test(x, y); sprintf("r = %.2f (P = %.1g)", t$estimate, t$p.value) }
m <- w[kind == "Method"]
cat("b, 18 methods, DDD versus SCHEMA:", ct(log(m$enrichment_ddd), log(m$enrichment_schema)), "\n")
print(w[order(-enrichment_ddd), .(label, kind, ddd = round(enrichment_ddd, 2), schema = round(enrichment_schema, 3))])
cat("wrote", out, "\n")
