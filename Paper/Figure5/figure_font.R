# Sourced by the figure scripts drawn outside `ggym paper`: every figure is set in Helvetica (resolved by
# fontconfig, e.g. to Nimbus Sans when Helvetica itself is absent), as with ggym_panel.R of genetics-gym.
GGYM_FONT <- "Helvetica"
for (g in c("text", "label")) ggplot2::update_geom_defaults(g, list(family = GGYM_FONT))
if (requireNamespace("ggrepel", quietly = TRUE)) {
  for (g in list(ggrepel::GeomTextRepel, ggrepel::GeomLabelRepel))
    ggplot2::update_geom_defaults(g, list(family = GGYM_FONT))
}

ggym_font <- function(p) {
  th <- ggplot2::theme(text = ggplot2::element_text(family = GGYM_FONT),
                       geom = ggplot2::element_geom(family = GGYM_FONT))
  if (inherits(p, "patchwork"))
    return((p & th) + patchwork::plot_annotation(theme = ggplot2::theme(text = ggplot2::element_text(family = GGYM_FONT))))
  if (inherits(p, "ggplot")) return(p + th)
  p
}

# Panels inside wrap_elements() escape the theme above: the default family ("" or "sans") is also replaced in the
# grob tree drawn on the device.
ggym_font_grob <- function(g) {
  ff <- g$gp$fontfamily
  if (!is.null(ff)) {
    ff[ff %in% c("", "sans")] <- GGYM_FONT
    g$gp$fontfamily <- ff
  }
  if (inherits(g, "gtable")) g$grobs <- lapply(g$grobs, ggym_font_grob)
  if (inherits(g, "gTree") && length(g$children)) g$children[] <- lapply(g$children, ggym_font_grob)
  g
}

registerS3method("grid.draw", "ggym_fonted", function(x, recording = TRUE) {
  p <- x$plot
  g <- if (inherits(p, "patchwork")) patchwork::patchworkGrob(p) else if (inherits(p, "ggplot")) ggplot2::ggplotGrob(p) else p
  grid::grid.draw(grid::gTree(children = grid::gList(ggym_font_grob(g)), gp = grid::gpar(fontfamily = GGYM_FONT)))
}, envir = asNamespace("grid"))

ggsave <- function(filename, plot = ggplot2::last_plot(), ..., bg = NULL) {
  plot <- ggym_font(plot)
  if (is.null(bg)) bg <- if (inherits(plot, "ggplot"))
    ggplot2::calc_element("plot.background", ggplot2::complete_theme(plot$theme))@fill %||% "transparent" else "transparent"
  ggplot2::ggsave(filename, structure(list(plot = plot), class = "ggym_fonted"), ..., bg = bg)
}
