# Sourced by every figure script just before it saves the figure. When the work folder holds ggym_panel.tsv
# (written by `ggym paper fig4b`: an R expression naming one panel, e.g. "pA" or "panel_A()", its width and
# height in inches, dpi and output stem), that panel alone is saved and the script stops there. A file
# rather than environment variables, so that it also reaches a script run in a container.
ggym_panel <- function(env = parent.frame()) {
  f <- file.path(get("here", envir = env), "ggym_panel.tsv")
  if (!file.exists(f)) return(invisible(FALSE))
  a <- read.delim(f, stringsAsFactors = FALSE, quote = "")
  p <- eval(parse(text = a$expr), envir = env)
  ggsave(paste0(a$out, ".png"), p, width = a$width, height = a$height, dpi = a$dpi, bg = "white",
         limitsize = FALSE)
  ggsave(paste0(a$out, ".pdf"), p, width = a$width, height = a$height, limitsize = FALSE)
  quit(save = "no")
}

# When the work folder holds ggym_note.txt (methods or features absent from the installed data), every figure
# saved by the script carries it as a caption; without it, ggsave is ggplot2's.
ggym_caption <- function(p, note) {
  if (inherits(p, "patchwork")) return(p + patchwork::plot_annotation(caption = note))
  if (inherits(p, "ggplot")) return(p + ggplot2::labs(caption = note))
  patchwork::wrap_elements(full = p) + patchwork::plot_annotation(caption = note)
}

# Every figure is set in Helvetica (resolved by fontconfig, e.g. to Nimbus Sans when Helvetica itself is absent).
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
  f <- file.path(get("here", envir = globalenv()), "ggym_note.txt")
  if (file.exists(f)) plot <- ggym_caption(plot, paste(readLines(f), collapse = "\n"))
  plot <- ggym_font(plot)
  if (is.null(bg)) bg <- if (inherits(plot, "ggplot"))
    ggplot2::calc_element("plot.background", ggplot2::complete_theme(plot$theme))@fill %||% "transparent" else "transparent"
  ggplot2::ggsave(filename, structure(list(plot = plot), class = "ggym_fonted"), ..., bg = bg)
}
