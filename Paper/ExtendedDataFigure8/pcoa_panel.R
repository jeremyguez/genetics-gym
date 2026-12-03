# Figure 2e: multiverse ordination of the datasets (outer merge). PCoA of the rankings of the 18 published methods
# (1 - Kendall tau) over the combos of the eight established datasets (enrichment at the top 10% and 5%, AUPRC,
# pAUC at 5%); gnomAD and balanced ClinVar are introduced later in the paper. Each dataset is drawn as the 95%
# ellipse of the gene-level Poisson bootstrap replicates of its top-5% ranking projected on the axes (Gower's
# out-of-sample formula), labelled at their mean.
# Grey arrows: methods (Spearman correlation of - rank with the axes).
# `fit` sets the datasets whose combos define the axes; datasets in `project` only have their bootstrap replicates
# projected on these axes (gnomAD in Extended Data Fig. 8a).
#
# Reads data/h2h_multiverse_ranks_long.tsv and data/pcoa_boot_ranks.tsv.
# Needs TYPE_COLS (dataset type -> colour) from the calling script.

PCOA_METRICS <- c("enrichment@0.9", "enrichment@0.95", "auprc", "pauc@0.05")
PCOA_LAB <- c(dd = "DDD", asd = "ASD", chd = "CHD", asc = "ASC", schema = "SCHEMA", epi25 = "Epi25",
              clinvar = "ClinVar", fine_mapped = "fine-mapped")
PCOA_GNOMAD <- c(gnomad = "gnomAD (chr20)")
PCOA_TYPE <- c(DDD = "De novo", ASD = "De novo", CHD = "De novo", SCHEMA = "Case–control", Epi25 = "Case–control",
               ASC = "Case–control", ClinVar = "Clinical", `fine-mapped` = "Common variants",
               `gnomAD (chr20)` = "Population")
PCOA_PRETTY <- c(`fine-mapped` = "Fine-mapped\nGWAS", `gnomAD (chr20)` = "gnomAD")
PCOA_MAIN <- "enrichment@0.95"

# `mark`: datasets drawn with a point at their mean and the label set above it (ellipses too small to see).
panel_pcoa <- function(data, base_size = 16, fit = PCOA_LAB, project = character(0), mark = character(0)) {
  # the gnomAD replicates are stored under its own metric name (depletion)
  boot <- read_tsv(file.path(data, "pcoa_boot_ranks.tsv"), show_col_types = FALSE) |>
    filter(dataset %in% names(c(fit, project))) |>
    mutate(benchmark = c(fit, project)[dataset], metric = sub("^depletion@", "enrichment@", metric))
  ref <- read_tsv(file.path(data, "h2h_multiverse_ranks_long.tsv"), show_col_types = FALSE) |>
    filter(pass_sig, mode == "outer", metric %in% PCOA_METRICS, benchmark %in% fit) |>
    select(benchmark, metric, method, rank)
  long <- ref |>
    mutate(combo = paste(benchmark, metric, sep = " | "))
  methods <- sort(unique(long$method))
  meta <- long |> distinct(combo, benchmark, metric) |> arrange(combo)
  R <- t(sapply(meta$combo, function(cc) { s <- filter(long, combo == cc); setNames(s$rank, s$method)[methods] }))
  stopifnot(!anyNA(R))

  D <- 1 - cor(t(R), method = "kendall")
  p <- cmdscale(as.dist(D), k = 2, eig = TRUE)
  X <- p$points; lam <- p$eig[1:2]; ve <- pmax(p$eig, 0) / sum(pmax(p$eig, 0))
  n <- nrow(D); J <- diag(n) - 1 / n; bdiag <- diag(-0.5 * J %*% D^2 %*% J)
  project <- function(rk) {  # rk: methods x replicates
    d <- 1 - cor(t(R), rk, method = "kendall")
    t(sweep(0.5 * t(X) %*% (bdiag - d^2), 1, lam, "/"))
  }
  stopifnot(max(abs(project(t(R[1:3, , drop = FALSE])) - X[1:3, ])) < 1e-8)

  s <- bind_cols(meta, PC1 = X[, 1], PC2 = X[, 2])
  # strong selection on the left, the de novo cohorts below
  sgn <- ifelse(c(mean(s$PC1[s$benchmark == "SCHEMA"]) > 0, mean(s$PC2[s$benchmark == "CHD"]) > 0), -1, 1)
  s <- mutate(s, PC1 = sgn[1] * PC1, PC2 = sgn[2] * PC2)

  reps <- boot |> filter(rep > 0, metric %in% PCOA_MAIN)
  bp <- bind_rows(lapply(split(reps, reps$benchmark), function(b) {
    w <- b |> select(rep, method, rank) |> tidyr::pivot_wider(names_from = rep, values_from = rank)
    pr <- project(as.matrix(w[match(methods, w$method), -1]))
    tibble(benchmark = b$benchmark[1], PC1 = sgn[1] * pr[, 1], PC2 = sgn[2] * pr[, 2])
  })) |> mutate(type = factor(PCOA_TYPE[benchmark], levels = names(TYPE_COLS)))
  cent <- bp |> group_by(benchmark, type) |> summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop") |>
    mutate(label = ifelse(benchmark %in% names(PCOA_PRETTY), PCOA_PRETTY[benchmark], benchmark))

  arrows <- tibble(method = methods,
                   a1 = apply(R, 2, function(v) cor(-v, s$PC1, method = "spearman")),
                   a2 = apply(R, 2, function(v) cor(-v, s$PC2, method = "spearman")))
  sc <- 0.9 * max(abs(c(s$PC1, s$PC2))) / max(sqrt(arrows$a1^2 + arrows$a2^2))
  arrows <- mutate(arrows, x = a1 * sc, y = a2 * sc, method = short_name(method))

  types <- intersect(unique(PCOA_TYPE), as.character(bp$type))
  pad <- function(r) r + c(-1, 1) * 0.06 * diff(r)
  rng <- pad(range(c(bp$PC1, arrows$x))); rngy <- pad(range(c(bp$PC2, arrows$y)))
  cent <- mutate(cent, ny = ifelse(benchmark %in% mark, 0.05 * diff(rngy), 0))
  ggplot(bp, aes(PC1, PC2)) +
    geom_hline(yintercept = 0, colour = "grey88", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey88", linewidth = 0.3) +
    stat_ellipse(aes(group = benchmark, colour = type, fill = type), level = 0.95, geom = "polygon",
                 linewidth = 0.6, alpha = 0.12) +
    geom_segment(data = arrows, aes(x = 0, y = 0, xend = x, yend = y), inherit.aes = FALSE,
                 colour = "grey65", linewidth = 0.35, arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
    geom_text_repel(data = arrows, aes(x, y, label = method), inherit.aes = FALSE, size = base_size / 4.6,
                    colour = "grey40", segment.colour = "grey85", segment.size = 0.25, min.segment.length = 0.3,
                    box.padding = 0.15, point.padding = 0.05, max.overlaps = Inf, seed = 1) +
    geom_point(data = filter(cent, benchmark %in% mark), aes(PC1, PC2, colour = type), inherit.aes = FALSE,
               size = base_size / 6, show.legend = FALSE) +
    geom_text_repel(data = cent, aes(PC1, PC2, label = label, colour = type), fontface = "bold", nudge_y = cent$ny,
                    size = base_size / 3.6, lineheight = 0.85, bg.colour = "white", bg.r = 0.15, box.padding = 0.15,
                    min.segment.length = 0.5, segment.size = 0.3, max.overlaps = Inf, seed = 2, show.legend = FALSE) +
    scale_colour_manual(values = TYPE_COLS, limits = types, name = "Dataset type") +
    scale_fill_manual(values = TYPE_COLS, limits = types, name = "Dataset type") +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(alpha = 0.35))) +
    scale_x_continuous(breaks = scales::breaks_pretty(4)) + scale_y_continuous(breaks = scales::breaks_pretty(4)) +
    coord_equal(xlim = rng, ylim = rngy, expand = FALSE) +
    labs(x = sprintf("PCoA 1 (%.0f%%)", 100 * ve[1]), y = sprintf("PCoA 2 (%.0f%%)", 100 * ve[2])) +
    theme_classic(base_size = base_size) +
    theme(axis.text = element_text(colour = "black"))
}
