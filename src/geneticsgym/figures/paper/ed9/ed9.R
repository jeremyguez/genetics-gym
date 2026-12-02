#!/usr/bin/env Rscript
# Extended Data figure for the feature analyses of Fig. 4c-f.
#   a,b  within-gene performance vs publication year of the score version used
#        (gnomAD depletion; balanced ClinVar TPR/FPR), phyloP excluded as in Fig. 2f
#   c    five continuous features used alone as scores, alongside the methods
#   d    amino-acid fraction of the feature-explained within-gene depletion (Fig. 4f)
#        vs within-gene depletion, phyloP (itself the conservation feature) excluded
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork) })
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))
N_METHODS <- if (file.exists(file.path(DATA, "n_methods.txt"))) {
  as.integer(readLines(file.path(DATA, "n_methods.txt")))
} else 17L
pretty <- meta_labels(c(AM = "AlphaMissense", mcap = "M-CAP", esm1b = "ESM-1b", gmvp = "gMVP",
  phylop = "phyloP", sift = "SIFT", cadd = "CADD", cpt = "CPT-1", gpn_msa = "GPN-MSA", ESM_1v = "ESM-1v",
  EVE = "EVE", popEVE = "popEVE", PAI3D = "PrimateAI-3D", MisFit_D = "MisFit-D", MisFit_S = "MisFit-S",
  mpc = "MPC", polyphen = "PolyPhen-2"))
# publication year of the score version evaluated (methods/builtin.yaml)
year <- META_YEAR
POPFREQ_YES <- POPFREQ_IDS

g <- fread(file.path(DATA, "ygnomad.tsv"))[, .(method = score, gnomad = depletion)]
fa <- fread(file.path(DATA, "feature_alone_utility.tsv"))
perf <- merge(g, fa[is_method == TRUE, .(method = score, clinvar)], by = "method")
perf[, `:=`(year = year[method], label = pretty[method],
            pop = factor(ifelse(method %in% POPFREQ_YES, "Yes", "No"), c("Yes", "No")))]
stopifnot(nrow(perf) == N_METHODS, !anyNA(perf$year))
# phyloP's score version (Zoonomia, 2023) postdates the method by far: left out of the year panels
perf_year <- perf[method != "phylop"]
pop_cols <- c(Yes = "#D55E00", No = "#0072B2")

BS <- 15
th <- theme_classic(base_size = BS) +
  theme(aspect.ratio = 1, plot.tag = element_text(face = "bold", size = 20),
        axis.title = element_text(size = BS - 1), axis.text = element_text(size = BS - 3))
corlab <- function(x, y) {
  ct <- cor.test(x, y, method = "spearman", exact = FALSE)
  sprintf("Spearman %.2f (P = %.1g)", ct$estimate, ct$p.value)
}
ann <- function(lab) annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.4, size = 5,
                              colour = "grey15", label = lab)

yr <- function(y, ylab, tag, logy = FALSE) {
  p <- ggplot(perf_year, aes(year, .data[[y]], colour = pop)) + geom_point(size = 3) +
    geom_text_repel(aes(label = label), size = 3.7, max.overlaps = Inf, seed = 1, show.legend = FALSE) +
    scale_colour_manual(values = pop_cols, name = "Incorporates genome-wide\npopulation constraint") +
    scale_x_continuous(breaks = seq(2010, 2025, 5), expand = expansion(mult = c(0.08, 0.08))) +
    ann(corlab(perf_year$year, perf_year[[y]])) +
    labs(x = "Publication year of the score version", y = ylab, tag = tag) + th
  if (logy) p + scale_y_log10(expand = expansion(mult = c(0.06, 0.18)))
  else p + scale_y_continuous(expand = expansion(mult = c(0.06, 0.18)))
}
pa <- yr("gnomad", sprintf("gnomAD depletion, top %s within gene", TOP_PCT), "a")
pb <- yr("clinvar", sprintf("Balanced ClinVar enrichment, top %s within gene", TOP_PCT), "b", logy = TRUE)

F5 <- c(rsasa = "Relative solvent accessibility", foldx_ddg = "FoldX ΔΔG", plddt = "pLDDT",
        delta_hydropathy = "Δ hydropathy", delta_molar_mass = "Δ molar mass")
dc <- rbind(perf[, .(label, gnomad, clinvar, kind = "Method")],
            fa[score %in% paste0("feat_", names(F5)),
               .(label = F5[sub("^feat_", "", score)], gnomad, clinvar, kind = "Feature alone")])
pc <- ggplot(dc, aes(gnomad, clinvar, colour = kind, shape = kind)) + geom_point(size = 3.2) +
  geom_text_repel(aes(label = label), size = 3.7, max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  scale_y_log10() +
  scale_colour_manual(values = c(Method = "grey35", `Feature alone` = "#B2182B"), name = NULL) +
  scale_shape_manual(values = c(Method = 16, `Feature alone` = 17), name = NULL) +
  labs(x = sprintf("gnomAD depletion, top %s within gene", TOP_PCT), y = sprintf("Balanced ClinVar enrichment, top %s within gene", TOP_PCT),
       tag = "c") + th + theme(legend.position = c(0.22, 0.93), legend.text = element_text(size = BS - 2))

sh <- fread(file.path(DATA, "shapley.csv"))[
  estimand == "predicted" & mode == "insample" & selection == "wg" & vsm != "phylop"]
AA <- c("delta_hydropathy", "delta_molar_mass", "hydropathy", "molar_mass")
ALL <- c("rsasa", "foldx_ddg", "plddt", AA, "phylop")
ALL <- ALL[paste0("share_", ALL) %in% names(sh)]
AA <- intersect(AA, ALL)
sh[, aa_frac := rowSums(.SD[, paste0("share_", AA), with = FALSE]) /
                rowSums(.SD[, paste0("share_", ALL), with = FALSE])]
sh <- merge(sh, g, by.x = "vsm", by.y = "method")
sh[, label := pretty[vsm]]
stopifnot(nrow(sh) == N_METHODS - 1)
pd <- ggplot(sh, aes(aa_frac, gnomad)) + geom_point(size = 3, colour = "#B2182B") +
  geom_text_repel(aes(label = label), size = 3.7, max.overlaps = Inf, seed = 1) +
  ann(corlab(sh$aa_frac, sh$gnomad)) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.18))) +
  labs(x = "Amino-acid fraction of the\nfeature-explained depletion (Fig. 4f)",
       y = sprintf("gnomAD depletion, top %s within gene", TOP_PCT), tag = "d") + th

fig <- (pa | pb) / (pc | pd) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
source(file.path(here, "ggym_panel.R")); ggym_panel()
out <- file.path(here, "figure.png")
ggsave(out, fig, width = 15, height = 15.5, dpi = 170)
ggsave(sub("[.]png$", ".pdf", out), fig, width = 15, height = 15.5, device = cairo_pdf)
cat("a:", corlab(perf_year$year, perf_year$gnomad), "| b:", corlab(perf_year$year, perf_year$clinvar),
    "| d:", corlab(sh$aa_frac, sh$gnomad), "\nwrote", out, "\n")
