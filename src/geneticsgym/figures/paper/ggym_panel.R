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

ggsave <- function(filename, plot = ggplot2::last_plot(), ...) {
  f <- file.path(get("here", envir = globalenv()), "ggym_note.txt")
  if (file.exists(f)) plot <- ggym_caption(plot, paste(readLines(f), collapse = "\n"))
  ggplot2::ggsave(filename, plot, ...)
}
