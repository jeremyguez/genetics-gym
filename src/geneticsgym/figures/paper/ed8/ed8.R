#!/usr/bin/env Rscript
# Extended Data Figure (gnomAD benchmark in context of the nine established benchmarks).
#
#   Panel A  ordination (PCoA on 1 - Kendall tau_b) of the multiverse combos of all
#            10 benchmarks, gnomAD included, coloured by benchmark, with method
#            biplot arrows. Same construction as Extended Data Figure 1 panel C,
#            which shows the 9 established benchmarks only.
#   Panel B  head-to-head win matrix on gnomAD (enrichment @ top 5%, paired
#            one-sided test). Same construction as the Extended Data Figure 3
#            matrices, which show the 9 established benchmarks only.
#   Panel C  enrichment @ top 5% of every method on gnomAD (chr20), outer merge, in the style of
#            Figure 2a-e.
#
# Self-contained: reads ONLY from ./data/ (copies of
#   ExtendedDataFigure1/data/h2h_multiverse_ranks_long.tsv and the gnomAD rows of
#   ExtendedDataFigure3/data/winmatrix_grid.tsv; see their repro notes).
#
# Usage:    Rscript make_extended_data_figure_gnomad.R
# Requires: ggplot2, patchwork, readr, dplyr, ggrepel.
# Outputs:  extended_data_figure_gnomad.{png,pdf} beside this script.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})
set.seed(1)

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)))),
          error = function(e) ".")
if (length(here) == 0 || here == "") here <- "."
DATA <- file.path(here, "data")
source(file.path(here, "methods_meta.R"))

# --------------------------------------------------------------------------- #
# Panel A: identical to Extended Data Figure 1 panel C, gnomAD combos kept
# --------------------------------------------------------------------------- #
MS_MIN_COMMON <- 4L
MS_DIRECT <- c("DDD", "ClinVar", "fine-mapped", "gnomAD (chr20)", "genebass")

ms_tau_dist <- function(a, b) {
  common <- intersect(names(a), names(b))
  if (length(common) < MS_MIN_COMMON) return(NA_real_)
  ra <- a[common]; rb <- b[common]
  if (length(unique(ra)) < 2 || length(unique(rb)) < 2) return(NA_real_)
  tau <- suppressWarnings(cor(ra, rb, method = "kendall"))
  if (is.na(tau)) return(NA_real_)
  1 - tau
}

ms_load <- function() {
  long <- read_tsv(file.path(DATA, "h2h_multiverse_ranks_long.tsv"),
                   show_col_types = FALSE) %>%
    filter(pass_sig) %>%
    select(combo, benchmark, mode, metric, method, rank)
  meta <- long %>% distinct(combo, benchmark, mode, metric) %>% arrange(combo)
  combos <- meta$combo
  rank_of <- lapply(combos, function(cc) {
    s <- long %>% filter(combo == cc); setNames(s$rank, s$method)
  })
  names(rank_of) <- combos
  n <- length(combos)
  D <- matrix(0, n, n, dimnames = list(combos, combos))
  for (i in seq_len(n - 1L)) for (j in (i + 1L):n) {
    d <- ms_tau_dist(rank_of[[combos[i]]], rank_of[[combos[j]]])
    D[i, j] <- D[j, i] <- if (is.na(d)) 1 else d
  }
  list(long = long, meta = meta, combos = combos, rank_of = rank_of,
       D = D, methods = sort(unique(long$method)))
}

panel_A <- function(ms) {
  meta <- ms$meta; D <- ms$D; combos <- ms$combos
  rank_of <- ms$rank_of; methods_all <- ms$methods
  n <- length(combos)
  legend_bm <- sort(setdiff(unique(meta$benchmark), MS_DIRECT))

  pcoa <- cmdscale(as.dist(D), k = 2, eig = TRUE)
  ve <- pmax(pcoa$eig, 0) / sum(pmax(pcoa$eig, 0))
  scores <- bind_cols(meta, setNames(as.data.frame(pcoa$points[, 1:2]),
                                     c("PC1", "PC2")))
  cent <- scores %>% group_by(benchmark) %>%
    summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

  # method arrows: corr of SCORE (= -rank) with axes -> point toward favouring
  rank_mat <- matrix(NA_real_, n, length(methods_all),
                     dimnames = list(combos, methods_all))
  for (cc in combos) { r <- rank_of[[cc]]; rank_mat[cc, names(r)] <- r }
  load_df <- lapply(methods_all, function(m) {
    v <- rank_mat[, m]; ok <- !is.na(v)
    if (sum(ok) < 10) return(NULL)
    tibble(method = m,
           a1 = suppressWarnings(cor(-v[ok], scores$PC1[ok], method = "spearman")),
           a2 = suppressWarnings(cor(-v[ok], scores$PC2[ok], method = "spearman")))
  }) %>% bind_rows() %>% mutate(len = sqrt(a1^2 + a2^2)) %>% arrange(desc(len))
  sc <- 0.9 * max(abs(c(scores$PC1, scores$PC2))) / max(load_df$len)
  arrows_df <- load_df %>% mutate(x = a1 * sc, y = a2 * sc)
  ell_ok <- scores %>% count(benchmark) %>% filter(n >= 4) %>% pull(benchmark)

  ggplot(scores, aes(PC1, PC2, color = benchmark)) +
    { if (length(ell_ok))
        stat_ellipse(data = filter(scores, benchmark %in% ell_ok),
                     aes(group = benchmark), level = 0.68, linewidth = 0.3,
                     alpha = 0.5) } +
    geom_point(size = 1.8, alpha = 0.5) +
    geom_segment(data = arrows_df, inherit.aes = FALSE,
                 aes(x = 0, y = 0, xend = x, yend = y),
                 arrow = arrow(length = unit(0.16, "cm")),
                 color = "grey25", linewidth = 0.35) +
    geom_text_repel(data = arrows_df, inherit.aes = FALSE,
                    aes(x = x, y = y, label = method), size = 4.6,
                    color = "grey15", segment.color = "grey70",
                    segment.size = 0.3, box.padding = 0.45, point.padding = 0.2,
                    force = 4, min.segment.length = 0, max.overlaps = Inf,
                    seed = 1) +
    geom_label_repel(data = filter(cent, benchmark %in% MS_DIRECT) %>%
                       mutate(lab = sub(" \\(chr20\\)", "", benchmark)),
                     aes(label = lab), size = 5, label.size = 0,
                     fill = alpha("white", 0.75), box.padding = 0.35,
                     point.padding = 0.2, force = 4, min.segment.length = 0,
                     max.overlaps = Inf, seed = 1, show.legend = FALSE) +
    scale_color_discrete(breaks = legend_bm, name = "Benchmark") +
    scale_x_continuous(expand = expansion(mult = 0.16)) +
    scale_y_continuous(expand = expansion(mult = 0.12)) +
    labs(x = sprintf("PCoA 1 (%.0f%%)", 100 * ve[1]),
         y = sprintf("PCoA 2 (%.0f%%)", 100 * ve[2]),
         title = NULL) +
    theme_classic(base_size = 20) +
    theme(axis.title.y = element_text(size = 20, margin = margin(r = 4)),
          axis.title.x = element_text(size = 20),
          axis.text    = element_text(size = 16),
          legend.position = "bottom",
          legend.text  = element_text(size = 16),
          legend.title = element_text(size = 17))
}

# --------------------------------------------------------------------------- #
# Panel B: identical to one Extended Data Figure 3 matrix, gnomAD rows
# --------------------------------------------------------------------------- #
TIER_COLS <- c("***" = "#08519C", "**" = "#4292C6", "*" = "#C6DBEF", "ns" = "grey80")
TIER_LEVELS <- c("***", "**", "*", "ns")

panel_B <- function() {
  d <- read_tsv(file.path(DATA, "winmatrix_gnomad.tsv"), show_col_types = FALSE,
                na = character())
  d$tier[d$tier == ""] <- NA
  ord <- unique(rbind(
    data.frame(label = d$row_label, rank = d$row_rank),
    data.frame(label = d$col_label, rank = d$col_rank)))
  ord <- ord[order(ord$rank), ]
  lev <- ord$label
  d$row_label <- factor(d$row_label, levels = rev(lev))
  d$col_label <- factor(d$col_label, levels = lev)
  d$tier <- factor(d$tier, levels = TIER_LEVELS)
  ggplot(d, aes(x = col_label, y = row_label, fill = tier)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_manual(values = TIER_COLS, na.value = "white",
                      breaks = TIER_LEVELS,
                      labels = c("p < 0.001", "p < 0.01", "p < 0.05", "n.s."),
                      name = "Row outperforms column", drop = FALSE) +
    coord_fixed() +
    labs(x = NULL, y = NULL,
         title = sprintf("gnomAD: head-to-head wins, enrichment @ top %s", TOP_PCT)) +
    theme_classic(base_size = 18) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 15, colour = "black"),
          axis.text.y = element_text(size = 15, colour = "black"),
          plot.title = element_text(size = 18, hjust = 0.5),
          axis.line = element_blank(), axis.ticks = element_blank(),
          legend.position = "bottom", legend.direction = "horizontal",
          legend.title = element_text(size = 16),
          legend.text = element_text(size = 15)) +
    guides(fill = guide_legend(title.position = "top", title.hjust = 0.5, nrow = 1))
}

# --------------------------------------------------------------------------- #
# Panel C: enrichment @ top 5% on gnomAD, in the style of Figure 2a-e
# --------------------------------------------------------------------------- #
source(file.path(here, "benchmark_panels.R"))

# --------------------------------------------------------------------------- #
# Assemble: A | B over C
# --------------------------------------------------------------------------- #
tagit <- function(p, t) p + labs(tag = t) +
  theme(plot.tag = element_text(face = "bold", size = 28))
pC <- tagit(bench_panels(read_benchmarks(DATA), "outer", base_size = 18)[[1]], "C") +
  labs(title = NULL) + theme(legend.position = "right")
# wrap_elements(): B has coord_fixed(), so aligning the two panels would shrink A
final <- ((wrap_elements(full = tagit(panel_A(ms_load()), "A")) |
           wrap_elements(full = tagit(panel_B(), "B"))) +
          plot_layout(widths = c(1.15, 1))) / wrap_elements(full = pC) +
  plot_layout(heights = c(9, 5))

out_stem <- "extended_data_figure_gnomad"
source(file.path(here, "ggym_panel.R")); ggym_panel()
ggsave(file.path(here, paste0(out_stem, ".png")), final,
       width = 19, height = 14, dpi = 200, bg = "white")
ggsave(file.path(here, paste0(out_stem, ".pdf")), final,
       width = 19, height = 14)
cat(sprintf("Wrote %s.png and .pdf\n", out_stem))
