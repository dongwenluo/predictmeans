## Forest plots of contrastmeans() and varcomp() results: built from their tables, no statistics computed here
## (the drawing is pm_forest(), R/autoplot.R, shared with the pairs plot of predictmeans()).

#' Forest Plots of Contrasts and Variance Components
#'
#' @description
#' \code{autoplot()} draws the contrasts of \code{\link{contrastmeans}} or the variance components of
#' \code{\link{varcomp}} as a forest plot: one row per estimate with its confidence limits and a dashed reference
#' line (0, or 1 for ratios). \code{plot()} draws the same and prints it. Nothing is computed: the numbers are those
#' of the result's table. For a figure in a paper add \code{\link{pm_figure}}.
#' @param object A result of \code{contrastmeans()} or \code{varcomp()}.
#' @param scale For contrasts: \code{"auto"} (the default) draws ratios (of means, odds, ...) on a log axis when the
#'   result has them (log or logit link), else the differences; \code{"model"} the contrasts on the model scale.
#' @param x A result, for \code{plot()}.
#' @param \dots For \code{plot()}: arguments of \code{autoplot()}. Otherwise not used.
#' @return A \code{ggplot} object (\code{plot()} returns it invisibly).
#' @details
#' Contrasts: a filled point marks an adjusted p-value (\code{p.adj}) below the level of the result; the limits are
#' simultaneous when the result has them (\code{adj.conf.low}, \code{adj.conf.high}), else not adjusted, as in
#' \code{pm_publish()}. Variance components: points without limits when the result has none
#' (\code{ci = FALSE}); covariances are drawn with the variances, on the same (variance) scale.
#' @seealso \code{\link{contrastmeans}}, \code{\link{varcomp}}, \code{\link{pm_figure}}
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#' cm <- contrastmeans(fm, "nitro", ctrmatrix = rbind("0.2 - 0" = c(-1, 1, 0, 0), "0.4 - 0" = c(-1, 0, 1, 0),
#'                                                     "0.6 - 0" = c(-1, 0, 0, 1)), adj = "holm")
#' ggplot2::autoplot(cm)
#' ggplot2::autoplot(varcomp(fm))
#' @name autoplot_forest
#' @aliases autoplot.contrastmeans autoplot.pm_varcomp plot.contrastmeans plot.pm_varcomp
#' @exportS3Method ggplot2::autoplot
autoplot.contrastmeans <- function(object, scale = c("auto", "model"), ...) {
  scale <- match.arg(scale)
  ct <- object$contrasts
  if (is.null(ct) || !nrow(ct)) stop("There are no contrasts to plot.", call. = FALSE)
  s <- object$settings
  rcol <- pm_ratio_col(ct)
  ratio <- !is.na(rcol) && scale == "auto"
  f <- if (ratio) exp else identity
  p <- if (is.null(ct$p.adj)) ct$p.value else ct$p.adj
  sim <- !is.null(ct$adj.conf.low)                                    # simultaneous limits: those of p.adj
  d <- data.frame(est = f(ct$estimate), lo = f(ct[[if (sim) "adj.conf.low" else "conf.low"]]),
                  hi = f(ct[[if (sim) "adj.conf.high" else "conf.high"]]),
                  sig = as.character(!is.na(p) & p < s$level), row = ct$contrast)
  inf <- is.infinite(ct$estimate)
  d$sig[inf] <- ifelse(ct$estimate[inf] < 0, "-Inf", "+Inf")
  d$row <- factor(d$row, levels = rev(unique(d$row)))
  what <- if (ratio) pm_ratio_label(rcol) else "contrast"
  adj <- !is.null(s$adjust) && !identical(s$adjust, "none")
  pm_forest(d, ref = if (ratio) 1 else 0, log = ratio,
            xlab = if (ratio) paste0(what, " (log axis)") else "contrast, model scale",
            title = pm_wrap_title(paste0(if (ratio) paste0(what, "s") else "Contrasts", " of '", s$modelterm, "' with ",
                                         (1 - s$level) * 100, "% ", if (sim) "simultaneous " else "",
                                         "confidence limits"), 14),
            caption = paste0("Filled points: ", if (adj) "adjusted p" else "p", " < ", s$level,
                             if (adj) paste0(" (", s$adjust, "); the limits are ",
                                             if (sim) "simultaneous" else "not adjusted")))
}

#' @rdname autoplot_forest
#' @exportS3Method ggplot2::autoplot
autoplot.pm_varcomp <- function(object, ...) {
  tab <- object
  class(tab) <- "data.frame"                                   # (keeps names such as "2.5 %")
  if (is.null(tab$vcov)) stop("This varcomp() result has no column 'vcov'.", call. = FALSE)
  lim <- grep("%$", names(tab), value = TRUE)
  d <- data.frame(est = tab$vcov, lo = if (length(lim) == 2) tab[[lim[1]]] else NA_real_,
                  hi = if (length(lim) == 2) tab[[lim[2]]] else NA_real_, sig = "TRUE", row = rownames(object))
  d$row <- factor(d$row, levels = rev(unique(d$row)))
  meth <- attr(object, "ci_method")
  pm_forest(d, ref = 0, xlab = "variance (covariance)",
            title = pm_wrap_title(paste0("Variance components", if (length(lim) == 2)
              paste0(" with ", format(diff(as.numeric(sub(" ?%$", "", lim)))), "% confidence limits")), 14),
            caption = if (length(lim) == 2 && length(meth)) paste0("Limits by the ", meth, " method"))
}

#' @rdname autoplot_forest
#' @exportS3Method plot contrastmeans
plot.contrastmeans <- function(x, ...) pm_plot_via_autoplot(x, ...)

#' @rdname autoplot_forest
#' @exportS3Method plot pm_varcomp
plot.pm_varcomp <- function(x, ...) pm_plot_via_autoplot(x, ...)
