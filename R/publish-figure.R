## Figures for a paper: one style (sizes, fonts, resolution) in one place, a theme, the print size, and saving.
## No statistics: these change how a ggplot looks and how it is written to a file.

## The general style: column widths of most journals (mm), the tallest figure, the smallest text, resolution.
pm_publish_style_defaults <- list(base_size = c(single = 9, onehalf = 10, double = 11), family = "sans",
                                  min_pt = 7, line_pt = 0.5,
                                  single = 85, onehalf = 120, double = 175, max_height = 230,
                                  dpi = 600, grid = "none", legend = "auto")

#' Publication Style, Theme, Figure Size and Saving
#'
#' @description
#' Figures from predictmeans (\code{autoplot()} of any result) or any other \pkg{ggplot2} plot, made ready for a
#' journal:
#' \itemize{
#'   \item \code{pm_publish_style()} returns the style: text size (by default 9, 10 and 11 pt for single, 1.5 and
#'     double column figures; one number for all, or sizes named by width, e.g. \code{c(single = 8, double = 10)},
#'     the others kept) and font, the smallest text allowed, column
#'     widths, the tallest figure and the resolution. Change it for a session with
#'     \code{options(predictmeans.publish = list(base_size = 8, dpi = 1000))} or for one call through its
#'     arguments.
#'   \item \code{theme_publish()}: white, black axes, no grid, all text at one size.
#'   \item \code{pm_figure()} applies the theme, sets the letters and other text in the plot to the same size,
#'     takes the title, subtitle and caption out of the figure (a journal prints them in the figure legend; they
#'     are kept with the figure, and \code{pm_save()} prints them) and stores the print size. It fits the plot
#'     to that width: text at the style's size for the width, the legend on top of bar charts (in as many rows
#'     as needed) and on the right of other plots,
#'     letters wider than their bar read upright, x labels wider than their place at 45 degrees (90 when the ticks
#'     are close), room for the label of the LSD bar, and a message when the panel titles are cut.
#'   \item \code{pm_save()} writes TIFF, PNG, PDF, EPS or SVG at the print size and resolution, and reports the
#'     size, resolution and smallest text.
#' }
#' @param ... For \code{pm_publish_style()}: settings that replace those of the style for this call
#'   (\code{base_size}, \code{family}, \code{min_pt}, \code{line_pt}, \code{single}, \code{onehalf},
#'   \code{double}, \code{max_height}, \code{dpi}, \code{grid}, \code{legend}). Not used otherwise.
#' @param base_size,family Text size (pt) and font family; the style's by default (its single-column size for
#'   \code{theme_publish()}).
#' @param grid \code{"none"}, \code{"y"} (light lines across) or \code{"xy"}.
#' @param legend \code{"auto"} (the default): on top for bar charts (\code{pm_figure()} sets the keys in as many
#'   rows as the width needs), on the right for other plots; or \code{"top"}, \code{"bottom"}, \code{"right"},
#'   \code{"none"}.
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
#' @seealso \code{\link{autoplot.predictmeans}}, \code{\link{autoplot_forest}}, \code{\link{pm_publish}} (tables),
#'   \code{\link{pm_equation}} (equations)
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#' pm <- predictmeans(fm, "nitro", adj = "tukey")
#' summary(pm)
#' fig <- pm_figure(ggplot2::autoplot(pm, type = "bar", letters = TRUE))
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
  if (!is.numeric(s$base_size) || !length(s$base_size) || anyNA(s$base_size)) {
    stop("base_size: one size in pt, or one for each width (single, onehalf, double).", call. = FALSE)
  }
  if (length(s$base_size) > 1L) {
    nm <- names(s$base_size)
    w <- names(pm_publish_style_defaults$base_size)
    if (is.null(nm) || any(!nzchar(nm)) || !all(nm %in% w) || anyDuplicated(nm)) {
      stop("base_size: one size in pt, or sizes named by width, e.g. c(single = 8, onehalf = 9, double = 10).",
           call. = FALSE)
    }
    s$base_size <- c(s$base_size, pm_publish_style_defaults$base_size[setdiff(w, nm)])[w]   # widths not given: defaults
  }
  if (any(s$base_size < s$min_pt)) {
    warning("base_size ", min(s$base_size), " pt is below the smallest text of the style (", s$min_pt, " pt).",
            call. = FALSE)
  }
  s
}

## ggplot2 draws linewidth in mm: 'pt' points of line are pt / .pt mm (and not thinner than the style's line_pt
## allows for axes).
pm_pt_lw <- function(pt) pt / ggplot2::.pt

## The text size (pt) of a figure of width w mm: the style's one size, or its size for the narrowest column
## width that holds w (single, onehalf, double; the double's for anything wider).
pm_style_size <- function(st, w = st$single) {
  bs <- st$base_size
  if (length(bs) == 1L) return(unname(bs))
  bs <- bs[c("single", "onehalf", "double")]
  unname(if (w <= st$single) bs[1] else if (w <= st$onehalf) bs[2] else bs[3])
}

#' @rdname pm_publish_style
#' @export
theme_publish <- function(base_size = NULL, family = NULL, grid = NULL, legend = NULL) {
  st <- pm_publish_style()
  bs <- if (is.null(base_size)) pm_style_size(st) else base_size
  fam <- if (is.null(family)) st$family else family
  grid <- match.arg(if (is.null(grid)) st$grid else grid, c("none", "y", "xy"))
  legend <- match.arg(if (is.null(legend)) st$legend else legend, c("auto", "right", "top", "bottom", "none"))
  if (legend == "auto") legend <- "right"                       # (pm_figure() decides by the plot)
  lw <- pm_pt_lw(st$line_pt)
  one <- ggplot2::rel(1)
  th <- ggplot2::theme_classic(base_size = bs, base_family = fam) +
    ggplot2::theme(text = ggplot2::element_text(colour = "black", size = bs),
                   axis.text = ggplot2::element_text(colour = "black", size = one),
                   axis.title = ggplot2::element_text(size = one),
                   axis.line = ggplot2::element_line(colour = "black", linewidth = lw),
                   axis.ticks = ggplot2::element_line(colour = "black", linewidth = lw),
                   axis.ticks.length = grid::unit(1.2, "mm"),
                   strip.background = ggplot2::element_blank(), panel.spacing = grid::unit(4, "mm"),
                   strip.text = ggplot2::element_text(size = one, hjust = 0),
                   legend.title = ggplot2::element_text(size = one), legend.text = ggplot2::element_text(size = one),
                   legend.key.size = grid::unit(4, "mm"), legend.background = ggplot2::element_blank(),
                   legend.margin = ggplot2::margin(0, 0, 0, 0),
                   legend.box.spacing = grid::unit(if (legend == "right") 3 else 1.5, "mm"),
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

## A legend above or below the panels in as many rows as the figure's width needs: its title and labels measured
## at the figure's text size (about 0.55 em a character) plus each key; the same number of rows for every
## aesthetic with a legend, so merged legends (colour and line type) stay one.
pm_figure_legend_rows <- function(p, width_mm, size_pt) {
  b <- ggplot2::ggplot_build(p)
  aes <- c("fill", "colour", "linetype", "shape")
  sc <- Filter(function(x) !is.null(x) && !identical(x$guide, "none") && !inherits(x, "ScaleContinuous"),
               lapply(stats::setNames(aes, aes), function(a) b$plot$scales$get_scales(a)))
  if (!length(sc)) return(p)
  labs <- unique(unlist(lapply(sc, function(x) as.character(x$get_labels()))))
  ttl <- unique(unlist(lapply(names(sc), function(a) {
    t <- b$plot$labels[[a]]
    if (is.character(t)) t
  })))
  em <- size_pt * 0.3528 * 0.55                                  # mm a character
  need <- em * (sum(nchar(labs)) + sum(nchar(ttl)) + 1) + length(labs) * 8      # (key 4 mm and gaps)
  rows <- max(1L, as.integer(ceiling(need / (0.95 * width_mm))))
  if (rows == 1L) return(p)
  g <- lapply(sc, function(x) ggplot2::guide_legend(nrow = rows, byrow = TRUE))
  p + do.call(ggplot2::guides, g)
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
  sz <- pm_figure_size(p, width, height, st)
  bs <- pm_style_size(st, sz$w)
  pos <- if (is.null(legend)) st$legend else legend
  # (bar charts: the legend on top; other plots: on the right, maintainer 2026-12-09)
  if (pos == "auto") pos <- if (any(vapply(p$layers, function(l) inherits(l$geom, c("GeomCol", "GeomBar")), TRUE)))
    "top" else "right"
  if (is.null(legend) && identical(p$theme$legend.position, "none")) pos <- "none"   # (a plot without a legend)
  p <- p + theme_publish(base_size = bs, grid = grid, legend = pos)
  if (pos %in% c("top", "bottom")) p <- pm_figure_legend_rows(p, sz$w, bs)
  if (text == "legend") p <- p + ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL)
  # text in the panels (letters, labels of LSD bars) at the size of the rest
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, c("GeomText", "GeomLabel"))) {
      l <- p$layers[[i]]                                              # a copy: the plot passed in stays as it was
      p$layers[[i]] <- structure(list2env(as.list(l, all.names = TRUE), parent = parent.env(l)), class = class(l))
      p$layers[[i]]$aes_params$size <- bs / ggplot2::.pt
      p$layers[[i]]$aes_params$family <- st$family
    }
  }
  p <- pm_figure_upright_letters(p, sz$w, sz$h, bs)
  p <- pm_figure_fit_check(p, sz$w, bs)
  attr(p, "pm_figure") <- list(width = width, height = height, legend = legend_text)
  p
}

## The fit of a figure at its print width (estimates at the figure's text size, about 0.55 em a character): room
## at the left for the label above the LSD/SED bar (the x scale's left expansion widened when needed), and a
## the x labels at 45 degrees (90 when the ticks are too close) when wider than their category, and a message when the panel titles are wider than the
## panels.
pm_figure_fit_check <- function(p, width_mm, size_pt) {
  b <- ggplot2::ggplot_build(p)
  pp <- b$layout$panel_params[[1]]
  sx <- b$plot$scales$get_scales("x")
  if (is.null(pp$x.range) || is.null(sx) || !inherits(sx, "ScaleDiscrete")) return(p)
  ncol <- max(b$layout$layout$COL)
  em <- size_pt * 0.3528 * 0.55
  mm_unit <- (width_mm - 16) / ncol / diff(pp$x.range)
  # the bar's label: half its width, and 0.5 mm, left of the bar's x
  ilab <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomText") && !is.null(l$data$xb), TRUE))
  if (length(ilab)) {
    d <- p$layers[[ilab[1]]]$data
    ex <- sx$expand
    if (length(ex) == 4) {
      # (capitals: about 0.7 em; widening the scale makes a unit narrower, so solved in two steps)
      half_mm <- max(nchar(as.character(d$label)), na.rm = TRUE) * em * 1.3 / 2 + 1
      need <- ex[2]
      for (k in 1:2) {
        u <- (width_mm - 16) / ncol / (diff(pp$x.range) + need - ex[2])
        need <- max(ex[2], 1 - min(d$xb) + half_mm / u)
      }
      if (need > ex[2]) {
        sx2 <- sx$clone()
        sx2$expand <- ggplot2::expansion(add = c(need, ex[4]))
        p <- suppressMessages(p + sx2)
        mm_unit <- (width_mm - 16) / ncol / (diff(pp$x.range) + need - ex[2])
      }
    }
  }
  # x labels wider than their category: at 45 degrees, ending at their tick; upright (90 degrees) only when the
  # ticks are closer than a line of text across the slant
  xl <- as.character(pp$x$get_labels())
  if (any(nchar(xl) * em > 0.95 * mm_unit)) {
    line_mm <- size_pt * 0.3528 * 1.2
    p <- p + ggplot2::theme(axis.text.x = if (mm_unit * sin(pi / 4) >= line_mm)
      ggplot2::element_text(angle = 45, hjust = 1, vjust = 1) else
        ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
  }
  facets <- setdiff(names(b$layout$layout), c("PANEL", "ROW", "COL", "SCALE_X", "SCALE_Y"))
  strips <- unlist(lapply(b$layout$layout[facets], as.character))
  if (length(strips) && max(nchar(strips) + 2 + max(nchar(facets))) * em > (width_mm - 16) / ncol) {
    message("At ", width_mm, " mm the panel titles of the ", ncol, " panel columns are cut: use a wider figure ",
            "(width = \"onehalf\" or \"double\") or fewer panels.")
  }
  p
}

## Letters of autoplot(letters = TRUE) wider than their bar at the figure's size read upright (bottom to top),
## starting at the same place above the bar; the blank layer after them gives the room they then take. The widths
## are estimates at the figure's text size (about 0.55 em a character; the panels about the figure less 16 mm of
## axes, and less the legend rows on top).
pm_figure_upright_letters <- function(p, width_mm, height_mm, size_pt) {
  il <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomText") && !is.null(l$data$.lab), TRUE))
  if (length(il) != 1L) return(p)
  lab <- p$layers[[il]]$data$.lab
  n <- max(c(0, nchar(lab[!is.na(lab)])))
  if (n < 2) return(p)
  b <- ggplot2::ggplot_build(p)
  pp <- b$layout$panel_params[[1]]
  ncol <- max(b$layout$layout$COL)
  nrow <- max(b$layout$layout$ROW)
  em <- size_pt * 0.3528 * 0.55
  bars <- b$data[[which(vapply(p$layers, function(l) inherits(l$geom, c("GeomCol", "GeomBar")), TRUE))[1]]]
  if (is.null(bars) || is.null(bars$xmin)) return(p)
  bar_mm <- min(bars$xmax - bars$xmin, na.rm = TRUE) * (width_mm - 16) / ncol / diff(pp$x.range)
  if (n * em <= 1.1 * bar_mm) return(p)
  l <- p$layers[[il]]
  # (upright, the letters start just above the bar: half the gap of a line of text)
  dl <- l$data
  dl$.ly <- dl$.ly - ifelse(dl$.vj == 0, 1, -1) * 0.015 * diff(pp$y.range)
  l$data <- dl
  l$mapping$hjust <- l$mapping$vjust
  l$mapping$vjust <- NULL
  l$aes_params$angle <- 90
  l$aes_params$vjust <- 0.5
  p$layers[[il]] <- l
  # room above (below for negative bars): the upright letters are n characters high, not one line
  ib <- il + 1L
  if (ib <= length(p$layers) && inherits(p$layers[[ib]]$geom, "GeomBlank") && !is.null(p$layers[[ib]]$data$.ly)) {
    bl <- p$layers[[ib]]
    bl <- structure(list2env(as.list(bl, all.names = TRUE), parent = parent.env(bl)), class = class(bl))
    panel_h <- (height_mm - 20) / nrow
    extra <- (n - 1) * em * diff(pp$y.range) / panel_h
    d <- bl$data
    d$.ly <- d$.ly + ifelse(d$.vj == 0, extra, -extra)
    bl$data <- d
    p$layers[[ib]] <- bl
  }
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

## Opens a graphics device with 'open' (a function, or NULL); TRUE when a new device is then the current one. A
## device that cannot start only warns (e.g. cairo on macOS without XQuartz): that is a failure here, not a plot
## drawn on whatever device was open before.
pm_open_device <- function(open) {
  if (is.null(open)) return(FALSE)
  before <- grDevices::dev.list()
  tryCatch(suppressWarnings(open()), error = function(e) NULL)
  new <- setdiff(grDevices::dev.list(), before)
  length(new) > 0 && grDevices::dev.cur() %in% new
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
  ok <- c("png", "tif", "tiff", "pdf", "eps", "svg")
  if (!ext %in% ok) stop("pm_save() writes .tiff, .tif, .png, .pdf, .eps or .svg files.", call. = FALSE)
  w <- s$w; h <- s$h
  bitmap <- function(type) {
    if (ext == "png") grDevices::png(file, width = w, height = h, units = "mm", res = res, bg = "white", type = type) else
      grDevices::tiff(file, width = w, height = h, units = "mm", res = res, bg = "white", compression = "lzw",
                      type = type)
  }
  # cairo first (the same text on every platform); the platform's own device where cairo cannot open (macOS
  # without XQuartz: R's cairo devices load its X11 module, and fail with only a warning)
  cairo <- switch(ext, png = , tif = , tiff = function() bitmap("cairo"),
                  pdf = function() grDevices::cairo_pdf(file, width = inch(w), height = inch(h)),
                  eps = function() grDevices::cairo_ps(file, width = inch(w), height = inch(h)),
                  svg = function() grDevices::svg(file, width = inch(w), height = inch(h)))
  own <- switch(ext, png = , tif = , tiff = function() bitmap(getOption("bitmapType")),
                pdf = function() grDevices::pdf(file, width = inch(w), height = inch(h), useDingbats = FALSE),
                eps = function() grDevices::postscript(file, width = inch(w), height = inch(h), horizontal = FALSE,
                                                       onefile = FALSE, paper = "special"),
                svg = NULL)
  if (!pm_open_device(if (isTRUE(capabilities("cairo"))) cairo) && !pm_open_device(own)) {
    stop("pm_save() could not open a ", toupper(ext), " device here", if (ext == "svg") " (SVG needs cairo)",
         ": use another format.", call. = FALSE)
  }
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
