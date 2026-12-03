PanelGridSize <- function(n, panel_width = 3, panel_height = 5,
                          max_ncol = 5, min_width = 10) {
  stopifnot(n >= 1)
  ncol <- min(n, max_ncol)
  nrow <- ceiling(n / ncol)
  list(
    ncol   = ncol,
    nrow   = nrow,
    width  = max(ncol * panel_width, min_width),
    height = nrow * panel_height
  )
}

SaveWrappedPanelsPdf <- function(ls_p, outdir, filename, title = NULL, subtitle = NULL, ...) {
  grid_size <- PanelGridSize(length(ls_p), ...)
  p_knit <- patchwork::wrap_plots(ls_p, ncol = grid_size$ncol) +
    patchwork::plot_annotation(title = title, subtitle = subtitle)

  print(stringr::str_glue(
    "{filename}: {length(ls_p)} panels -> {grid_size$ncol} cols x {grid_size$nrow} rows, ",
    "{grid_size$width} x {grid_size$height} inch"
  ))

  pdf(file.path(outdir, filename), width = grid_size$width, height = grid_size$height)
  print(p_knit)
  dev.off()

  p_knit
}
