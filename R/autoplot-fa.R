## Plots of pm_fa() results: built from their tables, no statistics computed here.

#' Plots of a Factor Analytic Summary
#'
#' @description
#' \code{autoplot()} draws a result of \code{\link{pm_fa}}: the biplot of genotypes and sites, the genetic variance
#' explained at each site, overall performance against stability, or overall performance with its limits.
#' \code{plot()} draws the same and prints it. For a figure in a paper add \code{\link{pm_figure}}.
#' @param object,x A result of \code{pm_fa()}.
#' @param type \describe{
#'   \item{\code{"biplot"}}{(the default with two or more factors) genotype scores as points, site loadings as arrows,
#'     all multiplied by one number to fit. The effect of a genotype at a site from these two factors is proportional
#'     to the projection of its point on the arrow; sites with a small angle between them rank genotypes alike.}
#'   \item{\code{"pve"}}{(the default with one factor) the percentage of the genetic variance of each site that the
#'     factors explain, with the total; dashed: all sites together.}
#'   \item{\code{"stability"}}{overall performance (OP) against RMSD: the best and most stable genotypes are at the
#'     bottom right; dotted: the median RMSD. Two or more factors.}
#'   \item{\code{"performance"}}{OP of the \code{top} genotypes with its limits.}
#' }
#' @param factors The two factors of the biplot.
#' @param top Number of genotypes, those of the highest OP, to mark and name (\code{"performance"}: to draw;
#'   \code{Inf} for all).
#' @param \dots For \code{plot()}: arguments of \code{autoplot()}. In \code{autoplot()} an argument the method does not
#'   take stops.
#' @return A \code{ggplot} object (\code{plot()} returns it invisibly).
#' @seealso \code{\link{pm_fa}}, \code{\link{pm_figure}}
#' @examples
#' ## see pm_fa()
#' @aliases plot.pm_fa
#' @exportS3Method ggplot2::autoplot
autoplot.pm_fa <- function(object, type = c("biplot", "pve", "stability", "performance"), factors = c(1, 2),
                           top = 10, ...) {
  pm_check_dots(...)
  k <- object$settings$k
  type <- if (missing(type) && k == 1) "pve" else match.arg(type)
  if (!is.numeric(top) || length(top) != 1 || is.na(top) || top < 0) stop("'top' must be one number.", call. = FALSE)
  if (k == 1 && type %in% c("biplot", "stability")) {
    stop("The ", if (type == "biplot") "biplot" else "plot of performance against stability", " needs two or more ",
         "factors; this model has one. type = \"performance\" draws OP with its limits, \"pve\" the variance ",
         "explained.", call. = FALSE)
  }
  g <- object$genotypes
  rank <- order(-g$estimate)
  g$top <- replace(rep(FALSE, nrow(g)), utils::head(rank, top), TRUE)
  g$name <- as.character(g[[1]])
  switch(type, biplot = pm_fa_biplot(object, g, factors), pve = pm_fa_pve(object),
         stability = pm_fa_stability(object, g),
         performance = pm_fa_performance(object, g[rank, ][g$top[rank], ]))
}

#' @rdname autoplot.pm_fa
#' @exportS3Method plot pm_fa
plot.pm_fa <- function(x, ...) pm_plot_via_autoplot(x, ...)

pm_fa_pct <- function(v) paste0(format(round(v, 1), nsmall = 1, trim = TRUE), "%")
pm_fa_signs <- function(object) {
  if (!"fa_mixed_signs" %in% pm_advice_get(object)$id) return(NULL)
  "FA1 loadings of both signs: compare genotypes by site, not by OP."
}

## Genotypes as points, those marked filled and named
pm_fa_points <- function(d) {
  sty <- pm_style_defaults
  list(ggplot2::geom_point(data = d[!d$top, ], shape = 1, size = 1.8, colour = sty$points,
                           alpha = pm_point_alpha(nrow(d))),
       ggplot2::geom_point(data = d[d$top, ], shape = 21, size = 2.6, fill = sty$palette[3], colour = "white"))
}

pm_fa_biplot <- function(object, g, factors) {
  sty <- pm_style_defaults
  s <- object$settings
  if (!is.numeric(factors) || length(factors) != 2 || anyNA(factors) || !all(factors %in% seq_len(s$k)) ||
      factors[1] == factors[2]) {
    stop("'factors' must be two of the ", s$k, " factors, e.g. factors = c(1, 2).", call. = FALSE)
  }
  fa <- paste0("FA", factors)
  d <- data.frame(x = g[[fa[1]]], y = g[[fa[2]]], top = g$top, name = g$name)
  l <- data.frame(x = object$sites[[fa[1]]], y = object$sites[[fa[2]]], name = as.character(object$sites[[1]]))
  size <- max(sqrt(l$x^2 + l$y^2))
  times <- if (size > 0) signif(0.9 * max(sqrt(d$x^2 + d$y^2))/size, 2) else 1
  l$x <- l$x * times
  l$y <- l$y * times
  pct <- pm_fa_pct(object$factors$percent[factors])
  axis <- function(j) paste0(fa[j], " score (", pct[j], " of the genetic variance)")
  labels <- rbind(cbind(l, bold = rep(TRUE, nrow(l))), cbind(d[d$top, names(l)], bold = rep(FALSE, sum(d$top))))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_hline(yintercept = 0, colour = sty$guide, linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, colour = sty$guide, linewidth = 0.3) +
    pm_fa_points(d) +
    ggplot2::geom_segment(data = l, ggplot2::aes(x = 0, y = 0, xend = .data$x, yend = .data$y), colour = sty$line,
                          linewidth = 0.7, arrow = grid::arrow(length = grid::unit(2, "mm"), type = "closed")) +
    pm_geom_labels(labels, d, lines = data.frame(x = 0, y = 0, xend = l$x, yend = l$y)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(x = axis(1), y = axis(2),
                  title = pm_wrap_title(paste0("Biplot of ", s$genotype, " (points) and ", s$site, " (arrows)"), 14),
                  caption = paste0("Arrows: loadings x ", times, if (any(d$top)) paste0(
                    ". Filled: the ", sum(d$top), " of highest overall performance"), ".")) +
    pm_theme()
}

pm_fa_pve <- function(object) {
  sty <- pm_style_defaults
  s <- object$settings
  d <- object$sites
  site <- factor(d[[1]], levels = d[[1]][order(d$percent, na.last = FALSE)])
  FA <- object$factors$factor
  bars <- data.frame(site = rep(site, s$k), factor = factor(rep(FA, each = nrow(d)), levels = rev(FA)),
                     percent = unlist(d[paste0("percent.", FA)], use.names = FALSE))
  overall <- object$factors$cumulative[s$k]
  ggplot2::ggplot(bars, ggplot2::aes(x = .data$percent, y = .data$site)) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$factor), width = 0.7, colour = "white", linewidth = 0.5,
                      orientation = "y", na.rm = TRUE) +
    ggplot2::geom_vline(xintercept = overall, linetype = sty$ref_linetype, colour = sty$guide, linewidth = 0.5) +
    ggplot2::geom_text(data = data.frame(site = site, percent = 110, label = pm_fa_pct(d$percent)),
                       ggplot2::aes(label = .data$label), hjust = 1, size = 3.2, colour = "grey10") +
    ggplot2::scale_fill_manual(values = stats::setNames(pm_group_scales(sty, s$k)[[2]]$palette(s$k), FA), breaks = FA,
                               name = NULL, guide = if (s$k == 1) "none" else "legend") +
    ggplot2::scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 111), expand = c(0, 0)) +
    ggplot2::labs(x = "genetic variance explained (%)", y = s$site,
                  title = pm_wrap_title(paste0("Genetic variance explained by ", if (s$k == 1) "one factor" else
                    paste(s$k, "factors")), 14),
                  caption = paste0("Dashed: all sites together, ", pm_fa_pct(overall), ".")) +
    pm_theme(open = TRUE)
}

pm_fa_stability <- function(object, g) {
  sty <- pm_style_defaults
  s <- object$settings
  d <- data.frame(x = g$estimate, y = g$rmsd, top = g$top, name = g$name)
  half <- stats::median(d$y)
  span <- range(d$x) + c(-0.1, 0.1) * diff(range(d$x))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_vline(xintercept = 0, colour = sty$guide, linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = half, linetype = 3, colour = sty$guide, linewidth = 0.5) +
    pm_fa_points(d) +
    pm_geom_labels(cbind(d[d$top, ], bold = rep(FALSE, sum(d$top))), d,
                   lines = data.frame(x = span[1], y = half, xend = span[2], yend = half)) +
    ggplot2::labs(x = "overall performance (OP)", y = "RMSD from the FA1 effects (small: stable)",
                  title = pm_wrap_title(paste0("Performance and stability of ", s$genotype), 14),
                  caption = paste(c(paste0("Dotted: median RMSD", if (any(d$top)) paste0(
                    ". Filled: the ", sum(d$top), " of highest OP"), "."), pm_fa_signs(object)), collapse = "\n")) +
    pm_theme()
}

pm_fa_performance <- function(object, g) {
  if (!nrow(g)) stop("'top' must be at least 1 for type = \"performance\".", call. = FALSE)
  s <- object$settings
  d <- data.frame(est = g$estimate, lo = g$conf.low, hi = g$conf.high, sig = "TRUE",
                  row = factor(g$name, levels = rev(g$name)))
  title <- paste0("Overall performance with ", 100 * s$conf_level, "% prediction limits")
  p <- pm_forest(d, ref = 0, xlab = "overall performance (OP)", title = pm_wrap_title(title, 14),
                 caption = pm_fa_signs(object))
  if (nrow(d) <= 60) return(p)
  p + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
}

## Text labels (data: x, y, name, and bold) beside their points, placed when the plot is drawn, at its size and that of
## the text: each label in turn takes the best of eight directions at three distances, so that it overlaps no other
## label, stays in the panel and covers few of the 'points' (x, y) and 'lines' (x, y, xend, yend). One that had to move
## away gets a thin line to its point.
pm_geom_labels <- function(data, points, lines = NULL) {
  if (!nrow(data)) return(NULL)
  data$face <- ifelse(data$bold, "bold", "plain")
  ggplot2::layer(geom = pm_GeomLabels, stat = "identity", position = "identity", data = data,
                 mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$name, fontface = .data$face),
                 inherit.aes = FALSE, show.legend = FALSE,
                 params = list(points = points, lines = lines, size = 3, colour = "grey10"))
}

pm_GeomLabels <- ggplot2::ggproto(
  "pm_GeomLabels", ggplot2::GeomText,
  draw_panel = function(data, panel_params, coord, points = NULL, lines = NULL) {
    at <- function(x, y) coord$transform(data.frame(x = x, y = y), panel_params)
    obstacles <- at(points$x, points$y)
    if (!is.null(lines)) {
      t <- seq(0, 1, length.out = 40)                                          # (a line: points along it)
      obstacles <- rbind(obstacles, at(as.vector(outer(lines$x, 1 - t) + outer(lines$xend, t)),
                                       as.vector(outer(lines$y, 1 - t) + outer(lines$yend, t))))
    }
    grid::gTree(labels = coord$transform(data, panel_params), obstacles = obstacles, cl = "pm_labels")
  })

#' @exportS3Method grid::makeContent
makeContent.pm_labels <- function(x) {
  mm <- function(u, f) f(u, "mm", valueOnly = TRUE)
  panel <- c(mm(grid::unit(1, "npc"), grid::convertWidth), mm(grid::unit(1, "npc"), grid::convertHeight))
  d <- x$labels
  gp <- lapply(seq_len(nrow(d)), function(i) {
    grid::gpar(fontsize = d$size[i] * ggplot2::.pt, fontfamily = d$family[i], fontface = d$fontface[i],
               col = d$colour[i])
  })
  text <- lapply(seq_len(nrow(d)), function(i) grid::textGrob(as.character(d$label[i]), gp = gp[[i]]))
  w <- vapply(text, function(g) mm(grid::grobWidth(g), grid::convertWidth), 0)
  h <- d$size * 1.1
  p <- pm_label_place(d$x * panel[1], d$y * panel[2], w, h, x$obstacles$x * panel[1], x$obstacles$y * panel[2], panel)
  for (i in seq_along(text)) {
    text[[i]]$x <- grid::unit(p$x[i], "mm")
    text[[i]]$y <- grid::unit(p$y[i], "mm")
  }
  link <- if (any(p$far)) {                                                  # (from the point to the edge of the label)
    dx <- d$x * panel[1] - p$x
    dy <- d$y * panel[2] - p$y
    t <- pmin((w/2 + 0.4)/abs(dx), (h/2 + 0.4)/abs(dy))
    at <- function(v) grid::unit(v[p$far], "mm")
    grid::segmentsGrob(at(p$x + dx), at(p$y + dy), at(p$x + t * dx), at(p$y + t * dy),
                       gp = grid::gpar(col = pm_style_defaults$guide, lwd = 0.5))
  }
  grid::setChildren(x, do.call(grid::gList, c(list(link), text)[c(!is.null(link), rep(TRUE, length(text)))]))
}

## Centres of labels of width w and height h for the points x, y, all in mm, in a panel of that size; far: moved away
pm_label_place <- function(x, y, w, h, ox, oy, panel) {
  out <- data.frame(x = x, y = y, far = FALSE)
  angle <- c(0, 4, 2, 6, 1, 7, 3, 5) * pi/4                                   # (right, left, above, below, corners)
  try <- expand.grid(a = angle, r = c(0, 4, 9))
  gap <- 1.3
  for (i in seq_along(x)) {
    cx <- x[i] + cos(try$a) * (w[i]/2 + gap + try$r)
    cy <- y[i] + sin(try$a) * (h[i]/2 + gap + try$r)
    cost <- vapply(seq_along(cx), function(j) {
      k <- seq_len(i - 1)
      label <- pmax(0, (w[i] + w[k])/2 + 0.8 - abs(cx[j] - out$x[k])) * pmax(0, (h[i] + h[k])/2 - abs(cy[j] - out$y[k]))
      outside <- max(0, w[i]/2 - cx[j], cx[j] + w[i]/2 - panel[1]) + max(0, h[i]/2 - cy[j], cy[j] + h[i]/2 - panel[2])
      covers <- function(px, py) sum(abs(cx[j] - px) < w[i]/2 + 1 & abs(cy[j] - py) < h[i]/2 + 1)
      10 * sum(label) + 10 * outside + covers(ox, oy) + 3 * covers(x[-i], y[-i])          # (named points count more)
    }, 0)
    best <- which.min(cost + 0.25 * try$r + 0.01 * seq_along(cx))
    out$x[i] <- cx[best]
    out$y[i] <- cy[best]
    out$far[i] <- try$r[best] > 0
  }
  out
}
