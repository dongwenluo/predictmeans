## Figures for a paper: one style (sizes, fonts, resolution) in one place, a theme, the print size, and saving.
## No statistics: these change how a ggplot looks and how it is written to a file.

## The general style: column widths of most journals (mm), the tallest figure, the smallest text, resolution.
pm_publish_style_defaults <- list(base_size = 9, family = "sans", min_pt = 7, line_pt = 0.5,
                                  single = 85, onehalf = 120, double = 175, max_height = 230,
                                  dpi = 600, grid = "none", legend = "right")

#' Publication Style, Theme, Figure Size and Saving
#'
#' @description
#' Figures from predictmeans (\code{autoplot()} of any result) or any other \pkg{ggplot2} plot, made ready for a
#' journal:
#' \itemize{
#'   \item \code{pm_publish_style()} returns the style: text size and font, the smallest text allowed, column
#'     widths, the tallest figure and the resolution. Change it for a session with
#'     \code{options(predictmeans.publish = list(base_size = 8, dpi = 1000))} or for one call through its
#'     arguments.
#'   \item \code{theme_publish()}: white, black axes, no grid, all text at one size.
#'   \item \code{pm_figure()} applies the theme, sets the letters and other text in the plot to the same size,
#'     takes the title, subtitle and caption out of the figure (a journal prints them in the figure legend; they
#'     are kept with the figure, and \code{pm_save()} prints them) and stores the print size.
#'   \item \code{pm_save()} writes TIFF, PNG, PDF, EPS or SVG at the print size and resolution, and reports the
#'     size, resolution and smallest text.
#' }
#' @param ... For \code{pm_publish_style()}: settings that replace those of the style for this call
#'   (\code{base_size}, \code{family}, \code{min_pt}, \code{line_pt}, \code{single}, \code{onehalf},
#'   \code{double}, \code{max_height}, \code{dpi}, \code{grid}, \code{legend}). Not used otherwise.
#' @param base_size,family Text size (pt) and font family; the style's by default.
#' @param grid \code{"none"}, \code{"y"} (light lines across) or \code{"xy"}.
#' @param legend \code{"right"}, \code{"top"}, \code{"bottom"} or \code{"none"}.
#' @param p,plot A \code{ggplot} object.
#' @param width \code{"single"}, \code{"onehalf"} or \code{"double"} (column widths of the style), or a width in mm.
#' @param height Height in mm; by default 3/4 of the width (cut to the style's \code{max_height}).
#' @param text \code{"legend"} (the default): the title, subtitle and caption leave the figure for its legend;
#'   \code{"keep"}: they stay in it.
#' @param file File name; the type is taken from its extension (\code{.tiff}, \code{.tif}, \code{.png},
#'   \code{.pdf}, \code{.eps}, \code{.svg}).
#' @param dpi Resolution of TIFF and PNG files; the style's by default.
#' @param quiet \code{TRUE}: no report.
#' @return \code{pm_publish_style()}: a list. \code{theme_publish()}: a ggplot2 theme. \code{pm_figure()}: the
#'   plot, with attribute \code{"pm_figure"} (width, height, the legend text). \code{pm_save()}: invisibly, a list
#'   with the file, its size in mm and its resolution.
#' @seealso \code{\link{autoplot.predictmeans}}, \code{\link{autoplot_forest}}
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#' pm <- predictmeans(fm, "nitro", adj = "tukey")
#' fig <- pm_figure(ggplot2::autoplot(pm, type = "bar", interval = "ci", letters = TRUE))
#' fig
#' pm_save(fig, file.path(tempdir(), "Fig1.pdf"))
#' @name pm_publish_style
#' @export
pm_publish_style <- function(...) {
  user <- getOption("predictmeans.publish", list())
  if (!is.list(user)) stop("options(predictmeans.publish =) must be a list.", call. = FALSE)
  s <- utils::modifyList(utils::modifyList(pm_publish_style_defaults, user), list(...))
  bad <- setdiff(names(s), names(pm_publish_style_defaults))
  if (length(bad)) {
    stop("The style has ", paste(names(pm_publish_style_defaults), collapse = ", "), "; not ",
         paste(bad, collapse = ", "), ".", call. = FALSE)
  }
  if (s$base_size < s$min_pt) {
    warning("base_size ", s$base_size, " pt is below the smallest text of the style (", s$min_pt, " pt).",
            call. = FALSE)
  }
  s
}

## ggplot2 draws linewidth in mm: 'pt' points of line are pt / .pt mm (and not thinner than the style's line_pt
## allows for axes).
pm_pt_lw <- function(pt) pt / ggplot2::.pt

#' @rdname pm_publish_style
#' @export
theme_publish <- function(base_size = NULL, family = NULL, grid = NULL, legend = NULL) {
  st <- pm_publish_style()
  bs <- if (is.null(base_size)) st$base_size else base_size
  fam <- if (is.null(family)) st$family else family
  grid <- match.arg(if (is.null(grid)) st$grid else grid, c("none", "y", "xy"))
  legend <- match.arg(if (is.null(legend)) st$legend else legend, c("right", "top", "bottom", "none"))
  lw <- pm_pt_lw(st$line_pt)
  one <- ggplot2::rel(1)
  th <- ggplot2::theme_classic(base_size = bs, base_family = fam) +
    ggplot2::theme(text = ggplot2::element_text(colour = "black", size = bs),
                   axis.text = ggplot2::element_text(colour = "black", size = one),
                   axis.title = ggplot2::element_text(size = one),
                   axis.line = ggplot2::element_line(colour = "black", linewidth = lw),
                   axis.ticks = ggplot2::element_line(colour = "black", linewidth = lw),
                   axis.ticks.length = grid::unit(1.2, "mm"),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = one, hjust = 0),
                   legend.title = ggplot2::element_text(size = one), legend.text = ggplot2::element_text(size = one),
                   legend.key.size = grid::unit(4, "mm"), legend.background = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(size = one, face = "plain", hjust = 0),
                   plot.subtitle = ggplot2::element_text(size = one), plot.caption = ggplot2::element_text(size = one),
                   plot.margin = ggplot2::margin(2, 3, 2, 2, "mm"), legend.position = legend)
  if (grid != "none") {
    th <- th + ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = "grey88",
                                                                         linewidth = pm_pt_lw(0.25)))
  }
  if (grid == "xy") {
    th <- th + ggplot2::theme(panel.grid.major.x = ggplot2::element_line(colour = "grey88",
                                                                         linewidth = pm_pt_lw(0.25)))
  }
  th
}

## The print size of a figure in mm: from the call, else from pm_figure(), else a single column.
pm_figure_size <- function(plot, width = NULL, height = NULL, st = pm_publish_style()) {
  m <- attr(plot, "pm_figure")
  width <- if (!is.null(width)) width else if (!is.null(m$width)) m$width else "single"
  if (is.null(height)) height <- m$height
  w <- if (is.numeric(width)) width else switch(as.character(width), single = st$single, onehalf = st$onehalf,
                                                 double = st$double,
                                                 stop("width: \"single\", \"onehalf\", \"double\" or mm.", call. = FALSE))
  h <- if (is.null(height)) round(0.75 * w) else height
  cut <- h > st$max_height
  list(w = w, h = min(h, st$max_height), cut = cut)
}

#' @rdname pm_publish_style
#' @export
pm_figure <- function(p, width = "single", height = NULL, grid = NULL, legend = NULL, text = c("legend", "keep")) {
  if (!inherits(p, "ggplot")) stop("pm_figure() takes a ggplot (e.g. autoplot() of a result).", call. = FALSE)
  text <- match.arg(text)
  st <- pm_publish_style()
  pm_figure_size(p, width, height, st)                          # (checks width)
  lab <- function(z) { v <- p$labels[[z]]; if (is.character(v) && length(v) == 1L && nzchar(v)) v else NULL }
  legend_text <- c(title = lab("title"), subtitle = lab("subtitle"), caption = lab("caption"))
  legend_text <- gsub("\\s*\n\\s*", " ", legend_text)
  legend_text[] <- paste0(toupper(substr(legend_text, 1, 1)), substring(legend_text, 2))   # (each a sentence)
  p <- p + theme_publish(grid = grid, legend = legend)
  if (text == "legend") p <- p + ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL)
  # text in the panels (letters, labels of LSD bars) at the size of the rest
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, c("GeomText", "GeomLabel"))) {
      l <- p$layers[[i]]                                              # a copy: the plot passed in stays as it was
      p$layers[[i]] <- structure(list2env(as.list(l, all.names = TRUE), parent = parent.env(l)), class = class(l))
      p$layers[[i]]$aes_params$size <- st$base_size / ggplot2::.pt
      p$layers[[i]]$aes_params$family <- st$family
    }
  }
  attr(p, "pm_figure") <- list(width = width, height = height, legend = legend_text)
  p
}

## The sizes (pt) of the text of a plot: the theme's elements and the text layers.
pm_figure_text_pt <- function(p) {
  th <- ggplot2::theme_get() + p$theme
  base <- th$text$size
  el <- c("axis.text.x", "axis.text.y", "axis.title.x", "axis.title.y", "legend.text", "legend.title", "strip.text.x",
          "plot.title", "plot.caption")
  sz <- vapply(el, function(e) {
    v <- tryCatch(ggplot2::calc_element(e, th)$size, error = function(err) NULL)
    if (is.null(v)) NA_real_ else as.numeric(v)
  }, numeric(1))
  lay <- unlist(lapply(p$layers, function(l) if (inherits(l$geom, c("GeomText", "GeomLabel")))
    (if (is.null(l$aes_params$size)) 3.88 else l$aes_params$size) * ggplot2::.pt))
  round(c(base, sz, lay), 1)
}

#' @rdname pm_publish_style
#' @export
pm_save <- function(plot, file, width = NULL, height = NULL, dpi = NULL, quiet = FALSE) {
  if (!inherits(plot, "ggplot")) stop("pm_save() takes a ggplot (use pm_figure() first).", call. = FALSE)
  st <- pm_publish_style()
  s <- pm_figure_size(plot, width, height, st)
  res <- if (is.null(dpi)) st$dpi else dpi
  ext <- tolower(tools::file_ext(file))
  inch <- function(mm) mm / 25.4
  cairo <- isTRUE(capabilities("cairo"))
  switch(ext,
         png = grDevices::png(file, width = s$w, height = s$h, units = "mm", res = res, bg = "white",
                              type = if (cairo) "cairo" else getOption("bitmapType")),
         tif = , tiff = grDevices::tiff(file, width = s$w, height = s$h, units = "mm", res = res, bg = "white",
                                        compression = "lzw", type = if (cairo) "cairo" else getOption("bitmapType")),
         pdf = if (cairo) grDevices::cairo_pdf(file, width = inch(s$w), height = inch(s$h)) else
           grDevices::pdf(file, width = inch(s$w), height = inch(s$h), useDingbats = FALSE),
         eps = if (cairo) grDevices::cairo_ps(file, width = inch(s$w), height = inch(s$h)) else
           grDevices::postscript(file, width = inch(s$w), height = inch(s$h), horizontal = FALSE, onefile = FALSE,
                                 paper = "special"),
         svg = if (cairo) grDevices::svg(file, width = inch(s$w), height = inch(s$h)) else
           stop("SVG needs R built with cairo.", call. = FALSE),
         stop("pm_save() writes .tiff, .tif, .png, .pdf, .eps or .svg files.", call. = FALSE))
  tryCatch(print(plot), finally = grDevices::dev.off())
  raster <- ext %in% c("png", "tif", "tiff")
  pt <- pm_figure_text_pt(plot)
  if (!quiet) {
    message("Saved ", basename(file), ": ", format(s$w), " x ", format(s$h), " mm",
            if (raster) paste0(", ", res, " dpi") else " (vector)", "; smallest text ", min(pt, na.rm = TRUE), " pt",
            if (min(pt, na.rm = TRUE) < st$min_pt) paste0(" (below the style's ", st$min_pt, " pt)"), ".",
            if (s$cut) paste0(" The height was cut to the style's ", st$max_height, " mm."))
    leg <- attr(plot, "pm_figure")$legend
    if (length(leg)) message("For the figure legend: ", paste(leg, collapse = ". "))
  }
  invisible(list(file = file, width_mm = s$w, height_mm = s$h, dpi = if (raster) res))
}
