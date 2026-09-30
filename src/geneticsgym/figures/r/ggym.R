# GeneticsGym ggplot2 panels, in the manuscript style.
#
# Every panel function takes tables of a ggym run folder (read with ggym_table)
# and the method metadata (ggym_methods) and returns a ggplot object, so figures
# can be drawn one panel at a time (render.R) or assembled with patchwork.
#
#   source(system("ggym figures r-lib", intern = TRUE))   # or the path of this file
#   run <- "ggym_out/compare-..."
#   p <- panel_win_matrix(ggym_table(run, "pairs"), ggym_table(run, "ranking"),
#                         ggym_methods(run), "dd", "enrichment@0.95")

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(scales)
})

GGYM_BS <- getOption("ggym.base_size", 11)

theme_gg_eval <- function(base_size = GGYM_BS, base_family = "") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(colour = "black", linewidth = 0.4),
      axis.ticks = element_line(colour = "black", linewidth = 0.4),
      axis.title = element_text(face = "plain", colour = "black"),
      axis.text = element_text(colour = "black"),
      plot.title = element_text(face = "plain", size = base_size, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1, colour = "grey30", hjust = 0),
      legend.position = "right",
      legend.key = element_blank(),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 1),
      strip.background = element_blank(),
      strip.text = element_text(face = "plain"),
      plot.tag = element_text(face = "bold", size = base_size + 5)
    )
}

POPFREQ_COLS <- c("Yes" = "#D55E00", "No" = "#0072B2", "Your method" = "#111111")
CLINICAL_COLS <- c("ClinVar" = "#d62728", "Other clinical" = "#ff7f0e", "No clinical labels" = "#1f77b4",
                   "Your method" = "#111111")
CELL_COLS <- c("between-gene only" = "#2E6CA4", "within-gene only" = "#E1A730",
               "both axes (overlap)" = "#3B7A57", "interaction (neither alone)" = "#9B59B6")
CELL_KEYS <- c(gene_only = "between-gene only", within_only = "within-gene only",
               both = "both axes (overlap)", neither = "interaction (neither alone)")
TIER_COLS <- c("***" = "#08519C", "**" = "#4292C6", "*" = "#C6DBEF", "ns" = "grey80")
TIER_LABELS <- c("p < 0.001", "p < 0.01", "p < 0.05", "n.s.")

# ------------------------------------------------------------------ reading
ggym_table <- function(run, name) {
  p <- file.path(run, paste0(name, ".tsv"))
  if (!file.exists(p)) stop("table not found: ", p)
  utils::read.delim(p, sep = "\t", stringsAsFactors = FALSE, na.strings = c("", "NA", "NaN", "nan"),
                    check.names = FALSE)
}

ggym_methods <- function(run) {
  p <- file.path(run, "methods.tsv")
  if (!file.exists(p)) return(data.frame(name = character(), label = character(), source = character(),
                                         population_af = logical(), clinical_labels = character()))
  m <- utils::read.delim(p, sep = "\t", stringsAsFactors = FALSE)
  m$population_af <- as.logical(m$population_af)
  m
}

ggym_features <- function(run) {
  p <- file.path(run, "features.tsv")
  if (!file.exists(p)) return(data.frame(feature = character(), label = character(), group = character()))
  utils::read.delim(p, sep = "\t", stringsAsFactors = FALSE)
}

# ------------------------------------------------------------------ method metadata
m_label <- function(methods, x) {
  lab <- methods$label[match(x, methods$name)]
  ifelse(is.na(lab), x, lab)
}
m_user <- function(methods, x) {
  s <- methods$source[match(x, methods$name)]
  !is.na(s) & s != "builtin"
}
m_popfreq <- function(methods, x) {
  af <- methods$population_af[match(x, methods$name)]
  out <- ifelse(!is.na(af) & af, "Yes", "No")
  out[m_user(methods, x)] <- "Your method"
  factor(out, levels = names(POPFREQ_COLS))
}
m_clinical <- function(methods, x) {
  cl <- methods$clinical_labels[match(x, methods$name)]
  out <- ifelse(cl %in% "clinvar", "ClinVar", ifelse(cl %in% "other_clinical", "Other clinical",
                                                     "No clinical labels"))
  out[m_user(methods, x)] <- "Your method"
  factor(out, levels = names(CLINICAL_COLS))
}
popfreq_scale <- function(aes = "colour") {
  scale_discrete_manual(aes, values = POPFREQ_COLS, name = "Trained/tuned on\nhuman allele freq.",
                        drop = TRUE)
}
face_of <- function(methods, x) ifelse(m_user(methods, x), "bold", "plain")

metric_label <- function(metric) {
  parts <- strsplit(metric, "@", fixed = TRUE)[[1]]
  name <- parts[1]
  p <- if (length(parts) > 1) as.numeric(parts[2]) else NA
  top <- function(p) sprintf("top %s%%", format(round(100 * (1 - p), 2)))
  switch(name,
         enrichment = paste("Enrichment @", top(p), "of scores"),
         enrichment_wg = paste("Enrichment @", top(p), "within gene"),
         rate_ratio = paste("Rate ratio @", top(p)),
         depletion = paste0("gnomAD depletion, ", top(p), " genome-wide"),
         depletion_wg = paste0("gnomAD depletion, ", top(p), " within gene"),
         pauc = sprintf("Partial AUROC (FPR \u2264 %s)", parts[2]),
         auroc = "AUROC", auprc = "AUPRC", spearman = "Spearman \u03c1",
         spearman_macro = "Mean |Spearman \u03c1| per group", metric)
}

repel <- function(mapping = NULL, size = 3.2, ...) {
  geom_text_repel(mapping = mapping, size = size, colour = "grey20", box.padding = 0.45, point.padding = 0.25,
                  min.segment.length = 0, segment.colour = "grey60", segment.size = 0.25, max.overlaps = Inf,
                  force = 3, max.iter = 20000, seed = 1, ...)
}

cor_label <- function(x, y, method = "pearson", prefix = NULL) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return("")
  r <- suppressWarnings(cor(x[ok], y[ok], method = method))
  sprintf("%s = %.2f", prefix %||% (if (method == "pearson") "Pearson r" else "Spearman \u03c1"), r)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# ------------------------------------------------------------------ bench / compare
panel_bench <- function(results, methods, dataset, metric) {
  d <- results[results$dataset == dataset & results$metric == metric & is.finite(results$value), ]
  if (!nrow(d)) return(NULL)
  d$lab <- m_label(methods, d$method)
  d$lab <- factor(d$lab, levels = d$lab[order(d$value)])
  d$pf <- m_popfreq(methods, d$method)
  base <- if (grepl("^(enrichment|rate_ratio)", metric)) 1 else if (metric == "auroc") 0.5 else NA
  ggplot(d, aes(value, lab)) +
    { if (is.finite(base)) geom_vline(xintercept = base, linetype = "dashed", colour = "grey60",
                                      linewidth = 0.4) } +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0, colour = "grey45", linewidth = 0.5) +
    geom_point(aes(colour = pf), size = 2.4) +
    popfreq_scale() +
    labs(x = metric_label(metric), y = NULL,
         title = if ("dataset_label" %in% names(d)) d$dataset_label[1] else dataset) +
    theme_gg_eval() +
    theme(axis.text.y = element_text(face = face_of(methods, d$method[order(d$value)])))
}

panel_pct_of_best <- function(results, methods, metric, datasets = NULL) {
  d <- results[results$metric == metric & is.finite(results$value), ]
  if (!is.null(datasets)) d <- d[d$dataset %in% datasets, ]
  d$pct <- ave(d$value, d$dataset, FUN = function(v) v / max(v) * 100)
  ord <- aggregate(pct ~ method, d, mean)
  d$lab <- factor(m_label(methods, d$method), levels = m_label(methods, ord$method[order(-ord$pct)]))
  dl <- unique(d[, c("dataset", "dataset_label")])
  lev <- if (is.null(datasets)) dl$dataset_label else dl$dataset_label[match(datasets, dl$dataset)]
  d$ds <- factor(d$dataset_label, levels = unique(lev[!is.na(lev)]))
  ggplot(d, aes(ds, lab, fill = pct)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%d", as.integer(round(pct)))), size = (GGYM_BS - 3) / .pt) +
    scale_fill_gradient(low = "#F7FBFF", high = "#4292C6", name = "% of best", limits = c(NA, 100)) +
    scale_y_discrete(limits = rev) +
    labs(x = NULL, y = NULL) +
    theme_gg_eval() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1))
}

panel_win_matrix <- function(pairs, ranking, methods, dataset, metric) {
  rk <- ranking[ranking$dataset == dataset & ranking$metric == metric, ]
  rk <- rk[order(rk$rank, rk$method, method = "radix"), ]
  pr <- pairs[pairs$dataset == dataset & pairs$metric == metric, ]
  lev <- m_label(methods, rk$method)
  pos <- setNames(seq_along(rk$method), rk$method)
  cells <- list()
  for (i in seq_len(nrow(pr))) {
    a <- pr$method_a[i]; b <- pr$method_b[i]; w <- pr$winner[i]
    p <- pr$p_value[i]
    t <- if (is.na(w) || w == "") "ns" else if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
    win <- if (!is.na(w) && w == "b") b else a
    lose <- if (!is.na(w) && w == "b") a else b
    if (pos[win] < pos[lose]) {
      cells[[length(cells) + 1]] <- data.frame(row = win, col = lose, tier = t)
    } else {
      cells[[length(cells) + 1]] <- data.frame(row = lose, col = win, tier = "ns")
    }
  }
  d <- do.call(rbind, cells)
  d$row <- factor(m_label(methods, d$row), levels = rev(lev))
  d$col <- factor(m_label(methods, d$col), levels = lev)
  d$tier <- factor(d$tier, levels = names(TIER_COLS))
  ggplot(d, aes(col, row, fill = tier)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_manual(values = TIER_COLS, breaks = names(TIER_COLS), labels = TIER_LABELS,
                      name = "Row outperforms column", drop = FALSE) +
    scale_x_discrete(drop = FALSE) + scale_y_discrete(drop = FALSE) +
    coord_fixed() +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    labs(x = NULL, y = NULL) +
    theme_gg_eval() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, size = GGYM_BS - 3),
          axis.text.y = element_text(size = GGYM_BS - 3), legend.position = "bottom")
}

scatter_frame <- function(results, x, y) {
  a <- results[results$dataset == x[1] & results$metric == x[2], c("method", "value")]
  b <- results[results$dataset == y[1] & results$metric == y[2], c("method", "value")]
  names(a)[2] <- "x"; names(b)[2] <- "y"
  d <- merge(a, b, by = "method")
  d[is.finite(d$x) & is.finite(d$y), ]
}

panel_scatter_two <- function(results, methods, x, y, xlab = NULL, ylab = NULL, log = FALSE, ref = 1,
                              colour = c("popfreq", "clinical"), cor = NULL, shapes = NULL) {
  colour <- match.arg(colour)
  d <- scatter_frame(results, x, y)
  if (nrow(d) < 2) return(NULL)
  d$lab <- m_label(methods, d$method)
  d$col <- if (colour == "popfreq") m_popfreq(methods, d$method) else m_clinical(methods, d$method)
  d$shape <- if (is.null(shapes)) "Published" else ifelse(d$method %in% shapes, "Trained here", "Published")
  p <- ggplot(d, aes(x, y)) +
    { if (!is.null(ref)) list(geom_hline(yintercept = ref, linetype = "dashed", colour = "grey60", linewidth = 0.4),
                              geom_vline(xintercept = ref, linetype = "dashed", colour = "grey60", linewidth = 0.4)) } +
    geom_point(aes(colour = col, shape = shape), size = 2.6) +
    repel(aes(label = lab, fontface = face_of(methods, method))) +
    scale_shape_manual(values = c("Published" = 16, "Trained here" = 18), guide = if (is.null(shapes)) "none" else "legend",
                       name = NULL) +
    labs(x = xlab %||% paste0(metric_label(x[2]), " (", x[1], ")"),
         y = ylab %||% paste0(metric_label(y[2]), " (", y[1], ")")) +
    theme_gg_eval()
  p <- p + if (colour == "popfreq") popfreq_scale() else
    scale_colour_manual(values = CLINICAL_COLS, name = "Training labels", drop = TRUE)
  if (log) p <- p + scale_x_log10() + scale_y_log10()
  if (!is.null(cor)) p <- p + annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.4, fontface = "bold",
                                       label = cor_label(d$x, d$y, cor), size = GGYM_BS / .pt)
  p
}

panel_coverage_scatter <- function(results, methods, dataset, metric) {
  d <- results[results$dataset == dataset & results$metric == metric & is.finite(results$value), ]
  if (nrow(d) < 2) return(NULL)
  d$cov <- d$coverage / max(d$coverage, na.rm = TRUE)
  d$lab <- m_label(methods, d$method)
  d$pf <- m_popfreq(methods, d$method)
  ggplot(d, aes(cov, value)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_point(aes(colour = pf), size = 2.6) +
    repel(aes(label = lab)) +
    popfreq_scale() +
    scale_x_continuous(labels = percent_format(accuracy = 1)) +
    labs(x = "Dataset coverage (% of best-covered method)",
         y = paste0(metric_label(metric), " (", d$dataset_label[1], ")")) +
    theme_gg_eval()
}

panel_coverage <- function(results, methods, dataset) {
  d <- results[results$dataset == dataset & !is.na(results$n_pos), ]
  if (!nrow(d)) return(NULL)
  d <- aggregate(cbind(n_pos, n_neg) ~ method, d, max)
  d$Cases <- 100 * d$n_pos / max(d$n_pos)
  d$Controls <- 100 * d$n_neg / max(d$n_neg)
  lev <- m_label(methods, d$method[order(d$Cases)])
  long <- rbind(data.frame(method = d$method, what = "Cases", v = d$Cases),
                data.frame(method = d$method, what = "Controls", v = d$Controls))
  long$lab <- factor(m_label(methods, long$method), levels = lev)
  ggplot(long, aes(v, lab)) +
    geom_line(aes(group = lab), colour = "grey75", linewidth = 0.5) +
    geom_point(aes(colour = what), size = 2.4) +
    scale_colour_manual(values = c(Cases = "#D55E00", Controls = "#0072B2"), name = NULL) +
    labs(x = "Variant-level coverage (% of best-covered method)", y = NULL) +
    theme_gg_eval() + theme(legend.position = "bottom")
}

panel_rank_bootstrap <- function(rb, methods) {
  stat <- if ("mean" %in% rb$dataset) "mean" else rb$dataset[1]
  rb <- rb[rb$dataset == stat, ]
  rb$point <- if ("boot_median" %in% names(rb)) rb$boot_median else rb$rank
  rb$lab <- factor(m_label(methods, rb$method), levels = m_label(methods, rb$method[order(-rb$point, rb$method, method = "radix")]))
  rb$pf <- m_popfreq(methods, rb$method)
  ggplot(rb, aes(point, lab)) +
    geom_errorbarh(aes(xmin = rank_lo, xmax = rank_hi), height = 0, colour = "grey45", linewidth = 0.6) +
    geom_point(aes(colour = pf), size = 2.4) +
    popfreq_scale() +
    scale_x_reverse() +
    labs(x = sprintf("%s rank across %d datasets (95%% bootstrap CI)", tools::toTitleCase(stat), rb$n_datasets[1]),
         y = NULL) +
    theme_gg_eval()
}

panel_rank_agreement <- function(rx, ry, methods, xlab, ylab, highlight_shift = 2, colour = "popfreq") {
  d <- merge(rx[, c("method", "rank")], ry[, c("method", "rank")], by = "method", suffixes = c("_x", "_y"))
  d$lab <- m_label(methods, d$method)
  d$col <- if (colour == "popfreq") m_popfreq(methods, d$method) else
    factor(ifelse(abs(d$rank_x - d$rank_y) >= highlight_shift, "Moves \u2265 2", "Stable"),
           levels = c("Moves \u2265 2", "Stable"))
  n <- max(c(d$rank_x, d$rank_y))
  rho <- suppressWarnings(cor(d$rank_x, d$rank_y, method = "spearman"))
  p <- ggplot(d, aes(rank_x, rank_y)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_point(aes(colour = col), size = 2.6) +
    repel(aes(label = lab)) +
    scale_x_reverse(limits = c(n + 0.5, 0.5)) + scale_y_reverse(limits = c(n + 0.5, 0.5)) +
    annotate("text", x = n + 0.5, y = 0.5, hjust = 0, vjust = 1, label = sprintf("Spearman \u03c1 = %.2f", rho),
             size = GGYM_BS / .pt, fontface = "bold") +
    labs(x = xlab, y = ylab) + theme_gg_eval() + theme(aspect.ratio = 1)
  if (colour == "popfreq") p + popfreq_scale() else
    p + scale_colour_manual(values = c("Moves \u2265 2" = "#d62728", "Stable" = "grey30"), name = NULL)
}

# ------------------------------------------------------------------ multiverse
panel_rank_range <- function(rs, methods) {
  rs$lab <- factor(m_label(methods, rs$method),
                   levels = m_label(methods, rs$method[order(-rs$median, -rs$mean, rs$method, method = "radix")]))
  long <- rbind(data.frame(lab = rs$lab, what = "Best", v = rs$best),
                data.frame(lab = rs$lab, what = "Median", v = rs$median),
                data.frame(lab = rs$lab, what = "Worst", v = rs$worst))
  long$what <- factor(long$what, levels = c("Best", "Median", "Worst"))
  ggplot() +
    geom_segment(data = rs, aes(x = best, xend = worst, y = lab, yend = lab), colour = "grey70", linewidth = 1.2) +
    geom_point(data = long, aes(v, lab, colour = what), size = 2.4) +
    scale_colour_manual(values = c(Best = "#d62728", Median = "black", Worst = "#1f77b4"), name = NULL) +
    scale_x_reverse(breaks = pretty_breaks()) +
    labs(x = sprintf("Rank across %d analysis choices (1 = best)", max(rs$n_combos)), y = NULL) +
    theme_gg_eval() + theme(legend.position = "bottom")
}

panel_axis_sensitivity <- function(sens) {
  sens <- sens[is.finite(sens$mean_d), ]
  sens$label <- factor(sens$label, levels = sens$label[order(sens$mean_d)])
  ggplot(sens, aes(mean_d, label)) +
    geom_col(fill = "#4292C6", width = 0.6) +
    geom_errorbarh(aes(xmin = mean_d - se_d, xmax = mean_d + se_d), height = 0, colour = "grey30") +
    geom_text(aes(x = mean_d + ifelse(is.finite(se_d), se_d, 0),
                  label = sprintf("  winner changes %.0f%%", 100 * winner_change_rate)),
              hjust = 0, size = (GGYM_BS - 2) / .pt, colour = "grey25") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.45))) +
    labs(x = "Ranking change, 1 \u2212 Kendall \u03c4b (mean \u00b1 s.e.)", y = NULL) +
    theme_gg_eval()
}

panel_pcoa <- function(combos, mvec, axes, methods, direct = NULL) {
  ve <- setNames(axes$var_explained, axes$axis)
  combos$ds <- if ("dataset_label" %in% names(combos)) combos$dataset_label else combos$dataset
  sc <- 0.9 * max(abs(c(combos$pc1, combos$pc2))) / max(sqrt(mvec$pc1^2 + mvec$pc2^2))
  mvec$x <- mvec$pc1 * sc; mvec$y <- mvec$pc2 * sc
  mvec$lab <- m_label(methods, mvec$method)
  cent <- aggregate(cbind(pc1, pc2) ~ ds, combos, mean)
  ell <- names(which(table(combos$ds) >= 4))
  ggplot(combos, aes(pc1, pc2, colour = ds)) +
    stat_ellipse(data = combos[combos$ds %in% ell, ], aes(group = ds), level = 0.68, linewidth = 0.3,
                 alpha = 0.5) +
    geom_point(size = 1.6, alpha = 0.6) +
    geom_segment(data = mvec, inherit.aes = FALSE, aes(x = 0, y = 0, xend = x, yend = y),
                 arrow = arrow(length = unit(0.14, "cm")), colour = "grey25", linewidth = 0.3) +
    geom_text_repel(data = mvec, inherit.aes = FALSE, aes(x, y, label = lab), size = 2.8, colour = "grey15",
                    segment.colour = "grey70", max.overlaps = 30, seed = 1) +
    { if (!is.null(direct)) geom_label_repel(data = cent[cent$ds %in% direct, ], aes(label = ds), size = 2.9,
                                             label.size = 0, fill = alpha("white", 0.7), show.legend = FALSE,
                                             seed = 1) } +
    labs(x = sprintf("PCoA 1 (%.0f%%)", 100 * ve["pc1"]), y = sprintf("PCoA 2 (%.0f%%)", 100 * ve["pc2"]),
         colour = "Dataset") +
    theme_gg_eval()
}

# ------------------------------------------------------------------ decompose
LEVEL_LABELS <- c(between_gene = "Between-gene enrichment (gene mean)", within_gene = "Within-gene enrichment")

panel_decompose_level <- function(levels, methods, dataset, level = c("between_gene", "within_gene"),
                                  q = 0.95) {
  level <- match.arg(level)
  d <- levels[levels$dataset == dataset, ]
  d$x <- d[[level]]; d$y <- d$variant
  d$lab <- m_label(methods, d$method)
  d$cl <- m_clinical(methods, d$method)
  dl <- d$dataset_label[1]
  top <- sprintf("top %s%%", format(100 * (1 - q)))
  ggplot(d, aes(x, y)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey70", linewidth = 0.6) +
    geom_point(aes(colour = cl), size = 2.6) +
    repel(aes(label = lab)) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.4, fontface = "bold",
             label = cor_label(d$x, d$y), size = GGYM_BS / .pt) +
    scale_colour_manual(values = CLINICAL_COLS, name = "Training/tuning labels", drop = TRUE) +
    labs(x = paste(LEVEL_LABELS[[level]], "@", top), y = paste(dl, "variant enrichment @", top)) +
    theme_gg_eval()
}

panel_decompose_bars <- function(partition, methods, dataset, metric = c("FPR", "TPR"),
                                 exclude = NULL) {
  metric <- match.arg(metric)
  d <- partition[partition$dataset == dataset & partition$metric == metric & !partition$method %in% exclude, ]
  lev <- m_label(methods, d$method[order(d$total)])
  long <- do.call(rbind, lapply(names(CELL_KEYS), function(k)
    data.frame(method = d$method, cell = CELL_KEYS[[k]], v = 100 * d[[k]])))
  long$lab <- factor(m_label(methods, long$method), levels = lev)
  long$cell <- factor(long$cell, levels = rev(unname(CELL_KEYS)))
  what <- if (metric == "FPR") "selected negatives" else "selected positives"
  ggplot(long, aes(v, lab, fill = cell)) +
    geom_col(width = 0.78) +
    scale_fill_manual(values = CELL_COLS, breaks = unname(CELL_KEYS), name = "Decomposition") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = sprintf("%s @ top 5%% (%s), %%", metric, what), y = NULL) +
    theme_gg_eval() + theme(legend.position = "bottom")
}

panel_decompose_counts <- function(partition, methods, dataset, metric = c("FPR", "TPR"),
                                   what = c("selected", "cohort"), exclude = NULL) {
  metric <- match.arg(metric); what <- match.arg(what)
  d <- partition[partition$dataset == dataset & partition$metric == metric & !partition$method %in% exclude, ]
  ord <- if (metric == "FPR") order(d$n_selected) else order(d$total)
  lev <- m_label(methods, d$method[ord])
  cls <- if (metric == "FPR") "benign/control" else "case"
  if (what == "cohort") {
    d$lab <- factor(m_label(methods, d$method), levels = lev)
    return(ggplot(d, aes(n, lab)) + geom_col(fill = "grey60", width = 0.78) +
             scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.05))) +
             labs(x = sprintf("%s variants scored (coverage)", tools::toTitleCase(cls)), y = NULL) +
             theme_gg_eval())
  }
  long <- do.call(rbind, lapply(names(CELL_KEYS), function(k)
    data.frame(method = d$method, cell = CELL_KEYS[[k]], v = d[[paste0("n_", k)]])))
  long$lab <- factor(m_label(methods, long$method), levels = lev)
  long$cell <- factor(long$cell, levels = rev(unname(CELL_KEYS)))
  d$lab <- factor(m_label(methods, d$method), levels = lev)
  ggplot(long, aes(v, lab)) +
    geom_col(aes(fill = cell), width = 0.78) +
    geom_text(data = d, aes(x = n_selected, label = sprintf(" %.1f%%", 100 * total)), hjust = 0,
              size = (GGYM_BS - 3) / .pt, colour = "grey30") +
    scale_fill_manual(values = CELL_COLS, breaks = unname(CELL_KEYS), name = "Decomposition") +
    scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.15))) +
    labs(x = sprintf("%s variants selected @ top 5%%", tools::toTitleCase(cls)), y = NULL) +
    theme_gg_eval() + theme(legend.position = "bottom")
}

panel_wg_vs_gw <- function(results, methods, dataset = "gnomad", q = 0.95, shapes = NULL) {
  wg <- results[results$dataset == dataset & results$metric == sprintf("depletion_wg@%s", q), c("method", "value")]
  gw <- results[results$dataset == dataset & results$metric == sprintf("depletion@%s", q), c("method", "value")]
  d <- merge(wg, gw, by = "method", suffixes = c("_wg", "_gw"))
  d$lab <- m_label(methods, d$method)
  d$pf <- m_popfreq(methods, d$method)
  d$shape <- if (is.null(shapes)) "Published" else ifelse(d$method %in% shapes, "Trained here", "Published")
  lim <- range(c(d$value_wg, d$value_gw)) + c(-0.03, 0.03)
  top <- sprintf("top %s%%", format(100 * (1 - q)))
  ggplot(d, aes(value_wg, value_gw)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_point(aes(colour = pf, shape = shape), size = 2.8) +
    repel(aes(label = lab)) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.4, label = cor_label(d$value_wg, d$value_gw,
                                                                                         "spearman"),
             size = GGYM_BS / .pt) +
    scale_shape_manual(values = c("Published" = 16, "Trained here" = 18),
                       guide = if (is.null(shapes)) "none" else "legend", name = NULL) +
    popfreq_scale() +
    coord_equal(xlim = lim, ylim = lim) +
    labs(x = paste("gnomAD depletion,", top, "within gene"), y = paste("gnomAD depletion,", top, "genome-wide")) +
    theme_gg_eval()
}

panel_depletion_partition <- function(ct, methods) {
  lev <- m_label(methods, ct$method[order(ct$total)])
  long <- do.call(rbind, lapply(names(CELL_KEYS), function(k)
    data.frame(method = ct$method, cell = CELL_KEYS[[k]], v = ct[[k]])))
  long$lab <- factor(m_label(methods, long$method), levels = lev)
  long$cell <- factor(long$cell, levels = rev(unname(CELL_KEYS)))
  ct$lab <- factor(m_label(methods, ct$method), levels = lev)
  ggplot(long, aes(v, lab)) +
    geom_col(aes(fill = cell), width = 0.78) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_point(data = ct, aes(x = total), shape = 18, size = 2.2) +
    geom_text(data = ct, aes(x = total, label = sprintf("  %.0f%%", 100 * gene_only / total)), hjust = 0,
              size = (GGYM_BS - 3) / .pt, colour = "grey30") +
    scale_fill_manual(values = CELL_COLS, breaks = unname(CELL_KEYS), name = "Decomposition") +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    labs(x = "Genome-wide gnomAD depletion (1 \u2212 relative O/E)", y = NULL) +
    theme_gg_eval() + theme(legend.position = "bottom")
}

# ------------------------------------------------------------------ explain
f_label <- function(features, f) {
  lab <- features$label[match(f, features$feature)]
  ifelse(is.na(lab), f, lab)
}

panel_tracking_vs_performance <- function(tracking, performance, methods, feature, column = "depletion_wg",
                                          ylab = "gnomAD depletion, top 5% within gene") {
  d <- merge(tracking[tracking$feature == feature, c("method", "tracking")],
             data.frame(method = performance$method, y = performance[[column]]), by = "method")
  d$lab <- m_label(methods, d$method)
  ggplot(d, aes(tracking, y)) +
    geom_point(aes(colour = m_user(methods, method)), size = 2.6) +
    scale_colour_manual(values = c(`FALSE` = "steelblue", `TRUE` = "#111111"), guide = "none") +
    repel(aes(label = lab)) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.3, size = GGYM_BS / .pt,
             label = paste(cor_label(d$tracking, d$y, "spearman"), cor_label(d$tracking, d$y), sep = "\n")) +
    labs(x = sprintf("|Within-gene correlation of score with %s|", feature), y = ylab) +
    theme_gg_eval()
}

panel_utility_two <- function(utility, features, x = "utility", y = "utility_clinvar_balanced",
                              xlab = "Utility on gnomAD", ylab = "Utility on balanced ClinVar (within gene)") {
  d <- utility[is.finite(utility[[x]]) & is.finite(utility[[y]]), ]
  d$x <- d[[x]]; d$y <- d[[y]]
  d$lab <- f_label(features, d$feature)
  ggplot(d, aes(x, y)) +
    geom_point(colour = "steelblue", size = 2.4) +
    repel(aes(label = lab), size = 2.8) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.4, label = cor_label(d$x, d$y, "spearman"),
             size = GGYM_BS / .pt) +
    labs(x = xlab, y = ylab) + theme_gg_eval()
}

panel_utility <- function(utility, features, tracking = NULL, focus = NULL, ycol = "utility",
                          ylab = "Feature utility: gnomAD depletion, top 5% within gene") {
  d <- utility[is.finite(utility[[ycol]]) & is.finite(utility$median_tracking), ]
  d$y <- d[[ycol]]
  d$lab <- f_label(features, d$feature)
  p <- ggplot(d, aes(median_tracking, y)) +
    geom_point(colour = "steelblue", size = 2.4) +
    repel(aes(label = lab), size = 2.8) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.4, label = cor_label(d$median_tracking, d$y),
             size = GGYM_BS / .pt) +
    labs(x = "Median |tracking| of the feature (within gene)", y = ylab) + theme_gg_eval()
  if (!is.null(tracking) && length(focus)) {
    u <- merge(d, tracking[tracking$method %in% focus, c("method", "feature", "tracking")], by = "feature")
    p <- p + geom_segment(data = u, aes(x = median_tracking, xend = tracking, yend = y), colour = "grey60",
                          linewidth = 0.3) +
      geom_point(data = u, aes(x = tracking), shape = 4, colour = "#111111", size = 2)
  }
  p
}

panel_shapley <- function(shap, methods, features) {
  shap <- shap[shap$feature != "crude", ]
  tot <- aggregate(value ~ method, shap, sum)
  lev <- m_label(methods, tot$method[order(tot$value)])
  feats <- setdiff(unique(shap$feature), "method_specific")
  shap$f <- ifelse(shap$feature == "method_specific", "Method-specific", f_label(features, shap$feature))
  cols <- c(setNames(hue_pal()(length(feats)), f_label(features, feats)), "Method-specific" = "grey75")
  shap$f <- factor(shap$f, levels = rev(names(cols)))
  shap$lab <- factor(m_label(methods, shap$method), levels = lev)
  ggplot(shap, aes(value, lab, fill = f)) +
    geom_col(width = 0.78) + geom_vline(xintercept = 0, linewidth = 0.3) +
    scale_fill_manual(values = cols, breaks = names(cols), name = NULL) +
    labs(x = "gnomAD depletion of the within-gene top 5%, Shapley attribution", y = NULL) +
    theme_gg_eval() + theme(legend.position = "bottom")
}

# ------------------------------------------------------------------ CHIVES
panel_lomo <- function(lomo, methods) {
  lomo$lab <- factor(m_label(methods, lomo$method), levels = m_label(methods, lomo$method[order(lomo$alone)]))
  long <- rbind(data.frame(lab = lomo$lab, what = "Method alone", v = lomo$alone),
                data.frame(lab = lomo$lab, what = "Features + other methods", v = lomo$without))
  ggplot() +
    annotate("rect", xmin = lomo$complete_lo[1], xmax = lomo$complete_hi[1], ymin = -Inf, ymax = Inf,
             fill = "grey85") +
    geom_vline(xintercept = lomo$complete[1], linetype = "dashed", colour = "grey35") +
    geom_segment(data = lomo, aes(x = alone, xend = without, y = lab, yend = lab), colour = "grey80") +
    geom_point(data = long, aes(v, lab, colour = what), size = 2.4) +
    scale_colour_manual(values = c("Method alone" = "#2C7BB6", "Features + other methods" = "#E1A730"),
                        name = NULL) +
    labs(x = "gnomAD depletion, top 5% within gene", y = NULL) +
    theme_gg_eval() + theme(legend.position = "bottom")
}
