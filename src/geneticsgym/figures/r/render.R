#!/usr/bin/env Rscript
# Draw the figures listed in <run>/figures.json with ggplot2.
#   Rscript render.R <run_dir> <out_dir> <formats: png,pdf> [<names: a,b>]
# Prints "WROTE\t<name>\t<path>" per file (read by geneticsgym.figures.render) and
# "FAILED\t<name>: <message>" on stderr for a figure that could not be drawn.

suppressPackageStartupMessages(library(jsonlite))

args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "ggym.R"))

run <- args[1]
fdir <- args[2]
formats <- strsplit(args[3], ",", fixed = TRUE)[[1]]
only <- if (length(args) >= 4 && nzchar(args[4])) strsplit(args[4], ",", fixed = TRUE)[[1]] else NULL
dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

spec <- fromJSON(file.path(run, "figures.json"), simplifyVector = FALSE)
methods <- ggym_methods(run)
features <- ggym_features(run)
cache <- list()
tab <- function(name) {
  if (is.null(cache[[name]])) cache[[name]] <<- ggym_table(run, name)
  cache[[name]]
}
safe <- function(s) gsub("/", "_", gsub(".", "p", gsub("@", "_", s, fixed = TRUE), fixed = TRUE), fixed = TRUE)
rows_h <- function(n, per = 0.2, extra = 1.3) max(2.5, per * n + extra)

save_plot <- function(p, name, w, h) {
  if (is.null(p)) return(invisible())
  for (f in formats) {
    path <- file.path(fdir, paste0(name, ".", f))
    if (f == "png") ggsave(path, p, width = w, height = h, dpi = 300, bg = "white")
    else ggsave(path, p, width = w, height = h, bg = "white")
    cat("WROTE\t", name, "\t", path, "\n", sep = "")
  }
}

draw <- function(s) {
  t <- s$tables; k <- s$params; n <- s$name
  switch(s$type,
    bench_panels = {
      r <- tab(t$results)
      for (key in unique(paste(r$dataset, r$metric, sep = "\t"))) {
        dm <- strsplit(key, "\t")[[1]]
        m <- sum(r$dataset == dm[1] & r$metric == dm[2])
        save_plot(panel_bench(r, methods, dm[1], dm[2]), paste0("bench_", dm[1], "_", safe(dm[2])), 5.2,
                  rows_h(m))
      }
    },
    pct_of_best = {
      r <- tab(t$results)
      save_plot(panel_pct_of_best(r, methods, k$metric), n, 0.55 * length(unique(r$dataset)) + 3,
                rows_h(length(unique(r$method)), 0.26, 1.6))
    },
    wg_vs_gw = save_plot(panel_wg_vs_gw(tab(t$results), methods), n, 5.2, 4.6),
    scatter_two = save_plot(panel_scatter_two(tab(t$results), methods, unlist(k$x), unlist(k$y), k$xlabel,
                                              k$ylabel, isTRUE(k$log)), n, 5.2, 4.6),
    coverage_scatter = save_plot(panel_coverage_scatter(tab(t$results), methods, k$dataset, k$metric), n, 5.2,
                                 4.6),
    coverage = {
      r <- tab(t$results)
      save_plot(panel_coverage(r, methods, k$dataset), n, 4.8, rows_h(length(unique(r$method)), 0.22, 1.5))
    },
    win_matrix = {
      rk <- tab(t$ranking)
      m <- sum(rk$dataset == k$dataset & rk$metric == k$metric)
      save_plot(panel_win_matrix(tab(t$pairs), rk, methods, k$dataset, k$metric), n, 0.3 * m + 2.8,
                0.3 * m + 2.6)
    },
    rank_bootstrap = {
      rb <- tab(t$rank_bootstrap)
      save_plot(panel_rank_bootstrap(rb, methods), n, 5, rows_h(nrow(rb)))
    },
    rank_range = {
      rs <- tab(t$rank_summary)
      save_plot(panel_rank_range(rs, methods), n, 4.8, rows_h(nrow(rs), 0.24, 1.6))
    },
    axis_sensitivity = save_plot(panel_axis_sensitivity(tab(t$axis_sensitivity)), n, 5, 2.4),
    pcoa = save_plot(panel_pcoa(tab(t$pcoa_combos), tab(t$pcoa_methods), tab(t$pcoa_axes), methods), n, 7, 5.4),
    decompose_scatters = {
      lv <- tab(t$levels)
      for (ds in unique(lv$dataset)) {
        p <- (panel_decompose_level(lv, methods, ds, "between_gene") + labs(tag = "A")) |
          (panel_decompose_level(lv, methods, ds, "within_gene") + labs(tag = "B"))
        save_plot(p + plot_layout(guides = "collect") & theme(legend.position = "bottom"),
                  paste0("decompose_levels_", ds), 10, 5.2)
      }
    },
    decompose_bars = {
      pt <- tab(t$partition)
      for (ds in unique(pt$dataset)) {
        m <- sum(pt$dataset == ds & pt$metric == "TPR")
        p <- (panel_decompose_bars(pt, methods, ds, "FPR") + labs(tag = "C")) |
          (panel_decompose_bars(pt, methods, ds, "TPR") + labs(tag = "D"))
        save_plot(p + plot_layout(guides = "collect") & theme(legend.position = "bottom"),
                  paste0("decompose_partition_", ds), 10, rows_h(m, 0.24, 1.8))
      }
    },
    decompose_counts = {
      pt <- tab(t$partition)
      if (!"n_selected" %in% names(pt)) return(invisible())
      for (ds in unique(pt$dataset)) {
        m <- sum(pt$dataset == ds & pt$metric == "TPR")
        p <- (panel_decompose_counts(pt, methods, ds, "FPR", "selected") + labs(tag = "A") |
                panel_decompose_counts(pt, methods, ds, "TPR", "selected") + labs(tag = "B")) /
          (panel_decompose_counts(pt, methods, ds, "FPR", "cohort") + labs(tag = "C") |
             panel_decompose_counts(pt, methods, ds, "TPR", "cohort") + labs(tag = "D"))
        save_plot(p + plot_layout(guides = "collect") & theme(legend.position = "bottom"),
                  paste0("decompose_counts_", ds), 11, 2 * rows_h(m, 0.22, 1.2))
      }
    },
    depletion_partition = {
      ct <- tab(t$depletion_partition)
      save_plot(panel_depletion_partition(ct, methods), n, 6, rows_h(nrow(ct), 0.24, 1.8))
    },
    explain_heatmap = {
      tr <- tab(t$tracking)
      tr$lab <- m_label(methods, tr$method)
      tr$f <- f_label(features, tr$feature)
      p <- ggplot(tr, aes(f, lab, fill = tracking)) + geom_tile(colour = "white") +
        scale_fill_gradient(low = "white", high = "#08519C", name = "|within-gene\nSpearman|") +
        labs(x = NULL, y = NULL) + theme_gg_eval() +
        theme(axis.line = element_blank(), axis.ticks = element_blank(),
              axis.text.x = element_text(angle = 40, hjust = 1))
      save_plot(p, n, 0.5 * length(unique(tr$feature)) + 3.5, rows_h(length(unique(tr$method)), 0.26, 1.8))
    },
    tracking_vs_performance = save_plot(panel_tracking_vs_performance(tab(t$tracking), tab(t$performance),
                                                                      methods, k$feature, ylab = k$ylabel),
                                        n, 5.2, 4.6),
    explain_utility = save_plot(panel_utility(tab(t$utility), features, tab(t$tracking), unlist(k$focus),
                                              k$ycol %||% "utility",
                                              k$ylabel %||% "Feature utility: gnomAD depletion, top 5% within gene"),
                                n, 5.4, 4.8),
    utility_two = save_plot(panel_utility_two(tab(t$utility), features, k$x, k$y, k$xlabel, k$ylabel), n, 5.4,
                            4.8),
    shapley_bars = {
      sh <- tab(t$shapley)
      save_plot(panel_shapley(sh, methods, features), n, 7, rows_h(length(unique(sh$method)), 0.26, 2.2))
    },
    lomo = {
      lo <- tab(t$lomo)
      save_plot(panel_lomo(lo, methods), n, 5.2, rows_h(nrow(lo), 0.24, 1.8))
    },
    message("no ggplot renderer for figure type ", s$type)
  )
}

for (s in spec$figures) {
  if (!is.null(only) && !(s$name %in% only) && !(s$type %in% only)) next
  ok <- tryCatch({ draw(s); TRUE }, error = function(e) {
    message("FAILED\t", s$name, ": ", conditionMessage(e))
    FALSE
  })
}
