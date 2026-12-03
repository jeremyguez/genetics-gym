# Leave-one-group-out panels shared by fig5_full.R and ed_redundancy.R: one row per model, the change of a benchmark
# relative to CHIVES with its 95% interval. The caller defines BS and PT.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})

NO_FEAT <- "All residue features"

group_table <- function(red) {
  grp_tab <- fread(file.path(red, "groups.tsv"))
  cols <- unique(grp_tab[, .(group, colour)])
  list(tab = grp_tab, cols = setNames(cols$colour, cols$group))
}

# Rows from top to bottom: the groups of logo/, all residue features, then (control = TRUE) the model of
# logo_clinvar/ without the four methods trained on clinical variants. `block` separates the three kinds.
logo_rows <- function(red, groups, control = FALSE) {
  m <- fread(file.path(red, "logo/models.tsv"))
  m <- m[order(startsWith(group, "Residue features"), group == "Vertebrate conservation summary")]
  rows <- data.table(src = "logo", model = c(m$model, "vsmmodel"), group = c(m$group, NO_FEAT),
                     block = c(rep(1L, nrow(m)), 2L))
  rows[, colour := ifelse(group == NO_FEAT, "#333333", groups$cols[group])]
  members <- vapply(rows$group, function(g)
    paste(groups$tab[group == g & name != "CHIVES", label], collapse = ", "), "")
  rows[, ylab := ifelse(group == NO_FEAT, group, sprintf("%s\n(%s)", group, members))]
  if (control) {
    c <- fread(file.path(red, "logo_clinvar/models.tsv"))[left_out == "gmvp,mpc,REVEL,mcap"]
    stopifnot(nrow(c) == 1)
    rows <- rbind(rows, data.table(src = "clinvar", model = c$model, group = c$group, block = 3L, colour = "#000000",
                                   ylab = "Trained on clinical data\n(gMVP, MPC, REVEL, M-CAP)"))
  }
  rows[, yy := rev(seq_len(.N))]
  rows[]
}

logo_tests <- function(red) rbind(
  fread(file.path(red, "logo/tests.tsv"))[, src := "logo"],
  fread(file.path(red, "logo_clinvar/tests.tsv"))[a != "vsmmodel"][, src := "clinvar"],
  if (file.exists(file.path(red, "lomo_all/tests.tsv")))
    fread(file.path(red, "lomo_all/tests.tsv"))[a != "vsmmodel"][, src := "lomo"])

# Rows of the leave-one-out of each method and residue feature (lomo_all/), grouped and coloured as in groups.tsv.
lomo_rows <- function(red, groups) {
  m <- fread(file.path(red, "lomo_all/models.tsv"))
  tab <- groups$tab[name != "CHIVES"]
  tab[, block := match(group, unique(group))]
  rows <- merge(tab, m[, .(model, left_out)], by.x = "name", by.y = "left_out", sort = FALSE)
  stopifnot(nrow(rows) == nrow(tab))
  rows <- rows[match(tab$name, name), .(src = "lomo", model, block, colour, ylab = label)]
  rows[, yy := rev(seq_len(.N))]
  rows[]
}

# Rows of logo_rows() with, under each group of several members, the leave-one-out of each member (lomo_all/):
# group rows bold with large points, member rows plain with smaller points. `group_label` replaces the name of the
# groups of several members (the colours identify them); a group of one member is labelled by that member.
logo_lomo_rows <- function(red, groups, group_label = NULL) {
  logo <- logo_rows(red, groups, control = TRUE)
  lomo <- lomo_rows(red, groups)
  lomo[, group := groups$tab[name != "CHIVES", group]]
  rows <- rbindlist(lapply(seq_len(nrow(logo)), function(i) {
    g <- logo[i]
    sub <- lomo[group == g$group]
    lab <- if (!g$group %in% names(groups$cols)) g$ylab
           else if (is.null(group_label)) g$group
           else if (nrow(sub) == 1) sub$ylab
           else group_label
    head <- g[, .(src, model, colour, ylab = lab, face = "bold", pt = 1)]
    if (nrow(sub) > 1) head <- rbind(head, sub[, .(src, model, colour, ylab, face = "plain", pt = 0.6)])
    head[, block := i]
  }), use.names = TRUE)
  rows[, yy := rev(seq_len(.N))]
  rows[]
}

logo_panel <- function(rows, tests, ds, met, title, labels = TRUE, narrow = FALSE, what = "the group",
                       flip = FALSE) {
  d <- merge(rows, tests[dataset == ds & metric == met], by.x = c("src", "model"), by.y = c("src", "a"))
  stopifnot(nrow(d) == nrow(rows))
  d[, `:=`(v = (value_a / value_b - 1) * 100, lo = (ratio_lo - 1) * 100, hi = (ratio_hi - 1) * 100,
           fill = ifelse(p_two_sided < 0.05, colour, "white"))]
  # The gnomAD delta-method test is a Wald z test on D_a - D_b, so its SE follows from P and the difference.
  d[is.na(lo) & startsWith(test, "delta"), `:=`(
    lo = (value_a - value_b - 1.96 * abs(value_a - value_b) / qnorm(p_two_sided / 2, lower.tail = FALSE)) / value_b * 100,
    hi = (value_a - value_b + 1.96 * abs(value_a - value_b) / qnorm(p_two_sided / 2, lower.tail = FALSE)) / value_b * 100)]
  if (!"pt" %in% names(d)) d[, pt := 1]
  ord <- rows[order(yy)]
  face <- if ("face" %in% names(ord)) ord$face else "bold"
  seps <- ord[, .(y = yy[-1] - 0.5, change = diff(block) != 0)][change == TRUE, y]
  p <- ggplot(d) +
    geom_vline(xintercept = 0, colour = "grey55", linetype = "dashed", linewidth = 0.45) +
    geom_hline(yintercept = seps, colour = "grey80", linewidth = 0.4) +
    geom_segment(data = d[is.finite(lo)], aes(x = lo, xend = hi, y = yy, yend = yy, colour = colour),
                 linewidth = 1, alpha = 0.6) +
    geom_point(aes(v, yy, colour = colour, fill = fill, size = PT * 2.1 * pt), shape = 21, stroke = 1.6) +
    scale_colour_identity() + scale_fill_identity() + scale_size_identity() +
    scale_y_continuous(breaks = ord$yy, labels = if (labels) ord$ylab else NULL, expand = expansion(add = 0.5),
                       transform = if (flip) "reverse" else "identity") +
    labs(x = sprintf("%s:\nchange when %s is left out%s(%% of CHIVES = %.3g)", title, what,
                     if (narrow || flip) "\n" else " ", d$value_b[1]),
         y = NULL) +
    theme_classic(base_size = BS)
  # With flip, the rows run left to right (top row first) and the change is on the vertical axis.
  if (flip) return(p + coord_flip() +
    theme(axis.text.x = element_text(size = BS - 3, colour = ord$colour, face = face, lineheight = 0.9,
                                     angle = 45, hjust = 1, vjust = 1),
          axis.text.y = element_text(size = BS - 3), axis.title.y = element_text(size = BS - 1)))
  p + theme(axis.text.y = element_text(size = BS - 3, colour = ord$colour, face = face, lineheight = 0.9),
            axis.text.x = element_text(size = BS - 3), axis.title.x = element_text(size = BS - 1))
}
