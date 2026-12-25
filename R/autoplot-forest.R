## Forest plots of contrastmeans() and varcomp() results: built from their tables, no statistics computed here
## (the drawing is pm_forest(), R/autoplot.R, shared with the pairs plot of predictmeans()).

#' Forest Plots of Contrasts, Slopes, Random Effects and Variance Components
#'
#' @description
#' \code{autoplot()} draws the contrasts of \code{\link{contrastmeans}}, the slopes of \code{\link{pm_slopes}} (or
#' their pairwise differences), the random effects of \code{\link{se_ranef}} (a caterpillar plot) or the variance
#' components of \code{\link{varcomp}} as a forest plot: one row per estimate with its limits and a dashed
#' reference line (0, or 1 for ratios). \code{plot()} draws the same and prints it. Nothing is computed: the
#' numbers are those of the result's table. For a figure in a paper add \code{\link{pm_figure}}.
#' @param object A result of \code{contrastmeans()}, \code{pm_slopes()}, \code{se_ranef()} or \code{varcomp()}.
#' @param what For slopes: \code{"slopes"} (the default) or \code{"pairs"}, their pairwise differences.
#' @param scale For contrasts: \code{"auto"} (the default) draws ratios (of means, odds, ...) on a log axis when the
#'   result has them (log or logit link), else the differences; \code{"model"} the contrasts on the model scale.
#' @param x A result, for \code{plot()}.
#' @param \dots For \code{plot()}: arguments of \code{autoplot()}. In \code{autoplot()} an argument the method does not
#'   take stops (a misspelled one names the closest, e.g. \code{typr} for \code{type}).
#' @return A \code{ggplot} object (\code{plot()} returns it invisibly).
#' @details
#' Contrasts: a filled point marks an adjusted p-value (\code{p.adj}) below the level of the result; the limits are
#' simultaneous when the result has them (\code{adj.conf.low}, \code{adj.conf.high}), else not adjusted, as in
#' \code{pm_publish()}. Slopes are on the model (link) scale, at the covariate value of the result
#' (\code{settings$at}); filled points as for contrasts. Random effects: one panel per grouping factor and term,
#' the levels sorted by their estimate, with the limits of the result (prediction or conditional, see
#' \code{\link{se_ranef}}); row labels are left out above 60 levels in a panel. Variance components: points
#' without limits when the result has none (\code{ci = FALSE}); covariances are drawn with the variances, on the
#' same (variance) scale.
#' @seealso \code{\link{contrastmeans}}, \code{\link{varcomp}}, \code{\link{pm_figure}}
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#' ctr <- rbind("0.2 - 0" = c(-1, 1, 0, 0), "0.4 - 0" = c(-1, 0, 1, 0), "0.6 - 0" = c(-1, 0, 0, 1))
#' cm <- contrastmeans(fm, "nitro", ctrmatrix = ctr, adj = "holm")
#' ggplot2::autoplot(cm)
#' ggplot2::autoplot(varcomp(fm))
#' ggplot2::autoplot(se_ranef(fm))
#' Oats$n <- as.numeric(as.character(Oats$nitro))
#' fs <- lmer(yield ~ n*Variety + (1|Block/Variety), data = Oats)
#' ggplot2::autoplot(pm_slopes(fs, "n", "Variety", adj = "tukey"), what = "pairs")
#' @name autoplot_forest
#' @aliases autoplot.contrastmeans autoplot.pm_varcomp plot.contrastmeans plot.pm_varcomp
#' @aliases autoplot.pm_slopes plot.pm_slopes autoplot.pm_ranef plot.pm_ranef
#' @exportS3Method ggplot2::autoplot
autoplot.contrastmeans <- function(object, scale = c("auto", "model"), ...) {
  pm_check_dots(...)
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
  d <- pm_mv_panels(d, s)                                     # (several responses: R/multi-response.R)
  what <- if (ratio) pm_ratio_label(rcol, s$average) else "contrast"
  adj <- !is.null(s$adjust) && !identical(s$adjust, "none")
  pm_forest(d, ref = if (ratio) 1 else 0, log = ratio,
            xlab = if (ratio) paste0(what, " (log axis)") else "contrast, model scale",
            title = pm_wrap_title(paste0(if (ratio) paste0(what, "s") else "Contrasts", " of '", s$modelterm, "' with ",
                                         (1 - s$level) * 100, "% ", if (sim) "simultaneous " else "",
                                         "confidence limits"), 14),
            caption = paste0("Filled points: ", if (adj) "adjusted p" else "p", " < ", s$level,
                             if (adj) paste0(" (", s$adjust, "); the limits are ",
                                             if (sim) "simultaneous" else "not adjusted")),
            free_x = !is.null(d$by), ncol = if (!is.null(d$by)) 1)
}

#' @rdname autoplot_forest
#' @exportS3Method ggplot2::autoplot
autoplot.pm_varcomp <- function(object, ...) {
  pm_check_dots(...)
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

#' @rdname autoplot_forest
#' @exportS3Method ggplot2::autoplot
autoplot.pm_slopes <- function(object, what = c("slopes", "pairs"), ...) {
  pm_check_dots(...)
  what <- match.arg(what)
  s <- object$settings
  tab <- object[[what]]
  if (is.null(tab) || !nrow(tab)) {
    stop(if (what == "pairs") "There are no pairs of slopes: the slopes are equal by the model (no interaction)." else
      "There are no slopes to plot.", call. = FALSE)
  }
  bayes <- inherits(object, "pm_bayesslopes")                        # (posterior summaries, R/bayes-curves.R)
  adj <- what == "pairs" && !is.null(s$adjust) && !identical(s$adjust, "none") && !bayes
  sim <- what == "pairs" && !is.null(tab$adj.conf.low)                 # simultaneous limits: those of p.adj
  row <- if (what == "pairs") paste(tab$level1, "-", tab$level2) else {
    lab <- setdiff(names(tab), c("estimate", "std.error", "df", "statistic", "p.value", "conf.low", "conf.high",
                                 "estimable", "posterior.sd", "pd", "scale"))
    if (length(lab)) do.call(paste, c(lapply(tab[lab], as.character), sep = ":")) else "slope"
  }
  lo <- tab[[if (sim) "adj.conf.low" else "conf.low"]]
  hi <- tab[[if (sim) "adj.conf.high" else "conf.high"]]
  # filled: p < level; Bayesian: the interval (simultaneous band for adjusted pairs) excludes 0
  p <- if (adj) tab$p.adj else tab$p.value
  sig <- if (bayes) !is.na(lo) & (lo > 0 | hi < 0) else !is.na(p) & p < s$level
  d <- data.frame(est = tab$estimate, lo = lo, hi = hi, sig = as.character(sig), row = row)
  inf <- is.infinite(tab$estimate)
  d$sig[inf] <- ifelse(tab$estimate[inf] < 0, "-Inf", "+Inf")
  d$row <- factor(d$row, levels = rev(unique(d$row)))
  d <- pm_mv_panels(d, s)                                     # (several responses: R/multi-response.R)
  at <- if (length(s$at)) paste0("; slopes at ", s$covariate, " = ", format(signif(s$at, 4)))
  pm_forest(d, ref = 0, xlab = paste0(if (what == "pairs") "difference of slopes" else "slope", " of ", s$covariate,
                                      " (per unit, ", if (identical(s$scale, "response")) "response" else "model", " scale)"),
            title = pm_wrap_title(paste0(if (what == "pairs") "Differences of the slopes" else "Slopes", " of '",
                                         s$covariate, "'", if (length(s$modelterm) && nzchar(s$modelterm))
                                           paste0(" by '", s$modelterm, "'"), " with ", (1 - s$level) * 100, "% ",
                                         if (sim) "simultaneous " else "", if (bayes) "credible intervals" else
                                           "confidence limits"), 14),
            caption = paste0(if (bayes) paste0("Filled points: the ", if (sim) "simultaneous ", "interval excludes 0") else
                               paste0("Filled points: ", if (adj) "adjusted p" else "p", " < ", s$level,
                                      if (adj) paste0(" (", s$adjust, "); the limits are ",
                                                      if (sim) "simultaneous" else "not adjusted")), at),
            free_x = !is.null(d$by), ncol = if (!is.null(d$by)) 1)
}

#' @rdname autoplot_forest
#' @exportS3Method ggplot2::autoplot
autoplot.pm_ranef <- function(object, ...) {
  pm_check_dots(...)
  s <- attr(object, "settings")
  tab <- as.data.frame(object)
  if (!nrow(tab)) stop("There are no random effects to plot.", call. = FALSE)
  key <- if (length(unique(tab$term)) > 1 || length(unique(tab$group)) > 1) paste0(tab$group, ": ", tab$term) else NULL
  panel <- if (is.null(key)) rep("all", nrow(tab)) else key
  # rows sorted by estimate within each panel; a panel prefix keeps them apart (dropped from the labels)
  o <- order(panel, tab$estimate)
  ids <- paste(panel, tab$level, sep = "\r")
  d <- data.frame(est = tab$estimate, lo = tab$conf.low, hi = tab$conf.high, sig = "TRUE",
                  row = factor(ids, levels = unique(ids[o])))
  if (!is.null(key)) d$by <- factor(key, levels = unique(key))
  lv <- if (is.null(s$conf_level)) 0.95 else s$conf_level
  p <- pm_forest(d, ref = 0, xlab = paste0("random effect", if (!is.null(s$scale) && s$scale != "identity")
    paste0(" (", s$scale, " scale)")),
    title = pm_wrap_title(paste0("Random effects with ", lv * 100, "% limits"), 14),
    caption = if (length(s$limits)) paste0("Limits: ", s$limits, if (length(s$type)) paste0(" (", s$type, " SE)")),
    free_x = length(unique(tab$term)) > 1) +
    ggplot2::scale_y_discrete(labels = function(x) sub("^[^\r]*\r", "", x))
  # (no row labels where they would overlap: more than 60 levels in a panel)
  if (max(table(panel)) > 60) p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                                                      axis.ticks.y = ggplot2::element_blank())
  p
}

#' @rdname autoplot_forest
#' @exportS3Method plot pm_slopes
plot.pm_slopes <- function(x, ...) pm_plot_via_autoplot(x, ...)

#' @rdname autoplot_forest
#' @exportS3Method plot pm_ranef
plot.pm_ranef <- function(x, ...) pm_plot_via_autoplot(x, ...)
