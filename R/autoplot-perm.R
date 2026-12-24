## Plots of permutation and bootstrap results: the distribution of each resampled statistic with its observed
## value, read from the result (nothing is resampled here). Freedman-Lane results keep their statistics in
## perm$stats (pm_perm_statset(), R/perm-stats.R); the raw scheme, bootmodels() and permlmer() keep them in the
## form of pm_perm_dist() (2026-12-09; before, they were dropped).

## The resampled statistics of a result: 'obs' (one per test), 'T' (tests x resamples), 'p' (the result's
## p-values), 'names', 'stat' (the statistic of each test, e.g. "F", "|t|", "Chisq", "LRT"), 'coef' (TRUE for
## coefficients), 'resample' ("permutation" or "bootstrap").
pm_perm_dist <- function(obs, T, p, names, stat, coef, resample = "permutation") {
  T <- matrix(as.numeric(T), nrow = length(obs), dimnames = list(names, NULL))
  list(obs = unname(as.numeric(obs)), T = T, p = unname(as.numeric(p)), names = names,
       stat = rep_len(stat, length(obs)), coef = rep_len(coef, length(obs)), resample = resample)
}

## The distribution of a result of permmodels(), bootmodels() or permlmer(), or NULL.
pm_perm_dist_of <- function(x) {
  if (!is.null(attr(x, "perm_dist"))) return(attr(x, "perm_dist"))
  if (is.list(x) && !is.null(x$dist)) return(x$dist)
  st <- if (is.list(x) && !is.null(x$perm)) x$perm$stats
  if (is.null(st)) return(NULL)
  cf <- startsWith(st$names, "coef:")
  pm_perm_dist(st$obs, st$T, st$p, sub("^coef:", "", st$names), ifelse(st$kind == "t", "|t|", st$kind), cf,
               if (isTRUE(x$perm$flip)) "sign flip" else "permutation")
}

#' Plots of Permutation and Bootstrap Tests
#'
#' @description
#' \code{autoplot()} draws, for each test of a \code{\link{permmodels}}, \code{\link{bootmodels}} or
#' \code{\link{permlmer}} result, the histogram of the permuted (or bootstrapped) statistic with its observed value
#' as a dashed line; the panel title gives the test and its p-value from the result's table. \code{plot()} draws the
#' same and prints it. Nothing is resampled again: the statistics are those the result kept.
#' @param object A result of \code{permmodels()}, \code{bootmodels()} or \code{permlmer()}.
#' @param which \code{"terms"} (the default: the tests of the ANOVA table), \code{"coefficients"} (|t| of each
#'   coefficient), \code{"all"}, or the names of the tests to draw.
#' @param bins Number of bins of each histogram.
#' @param x A result, for \code{plot()}.
#' @param \dots For \code{plot()}: arguments of \code{autoplot()}. In \code{autoplot()} an argument the method does not
#'   take stops (a misspelled one names the closest, e.g. \code{typr} for \code{type}).
#' @return A \code{ggplot} object (\code{plot()} returns it invisibly).
#' @details The p-value is the share of resampled statistics at least as large as the observed one, (b + 1)/(B + 1)
#'   (see \code{\link{permmodels}}): the area of the histogram to the right of the line. Results made before
#'   predictmeans 2.0.2 with the raw scheme, by \code{bootmodels()} or \code{permlmer()} did not keep their
#'   statistics and cannot be drawn.
#' @seealso \code{\link{permmodels}}, \code{\link{bootmodels}}, \code{\link{permlmer}}, \code{\link{permstats}}
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lm(yield ~ Block + nitro*Variety, data = Oats)
#' pr <- permmodels(fm, nperm = 199, seed = 1)
#' ggplot2::autoplot(pr)
#' @name autoplot_perm
#' @aliases autoplot.pm_permmodels autoplot.pm_permlmer plot.pm_permmodels plot.pm_permlmer
#' @exportS3Method ggplot2::autoplot
autoplot.pm_permmodels <- function(object, which = "terms", bins = 30, ...) {
  pm_check_dots(...)
  pm_perm_plot(pm_perm_dist_of(object), which, bins)
}

#' @rdname autoplot_perm
#' @exportS3Method ggplot2::autoplot
autoplot.pm_permlmer <- function(object, which = "all", bins = 30, ...) {
  pm_check_dots(...)
  pm_perm_plot(pm_perm_dist_of(object), which, bins)
}

#' @rdname autoplot_perm
#' @exportS3Method plot pm_permmodels
plot.pm_permmodels <- function(x, ...) pm_plot_via_autoplot(x, ...)

#' @rdname autoplot_perm
#' @exportS3Method plot pm_permlmer
plot.pm_permlmer <- function(x, ...) pm_plot_via_autoplot(x, ...)

## Histograms of the resampled statistics (one panel per test), the observed value as the reference line.
pm_perm_plot <- function(dist, which = "terms", bins = 30) {
  if (is.null(dist)) {
    stop("This result keeps no resampled statistics: cluster randomisation of clmm fits keeps only p-values, and ",
         "results made before predictmeans 2.0.2 kept none (run them again).", call. = FALSE)
  }
  keep <- if (identical(which, "terms")) !dist$coef else if (identical(which, "coefficients")) dist$coef else
    if (identical(which, "all")) rep(TRUE, length(dist$names)) else dist$names %in% which
  if (is.character(which) && !which[1] %in% c("terms", "coefficients", "all") && !all(which %in% dist$names)) {
    stop("No test named ", paste(setdiff(which, dist$names), collapse = ", "), "; the tests are ",
         paste(dist$names, collapse = ", "), ".", call. = FALSE)
  }
  keep <- keep & is.finite(dist$obs) & !is.na(dist$p)          # (no test: intercept, residuals)
  if (!any(keep)) stop("There is no test to plot for which = ", deparse(which), ".", call. = FALSE)
  fp <- function(p) if (p < 1e-4) "< 1e-04" else paste("=", format(signif(p, 3)))
  lab <- paste0(dist$names[keep], ": ", dist$stat[keep], ", p ", vapply(dist$p[keep], fp, ""))
  lab <- factor(lab, levels = lab)
  ix <- which(keep)
  d <- do.call(rbind, lapply(seq_along(ix), function(k) {
    v <- dist$T[ix[k], ]
    data.frame(value = v[is.finite(v)], test = lab[k])
  }))
  o <- data.frame(value = dist$obs[keep], test = lab)
  sty <- pm_style_defaults
  B <- max(rowSums(is.finite(dist$T[keep, , drop = FALSE])))   # (failed refits, kept as NA, are not counted)
  kind <- switch(dist$resample, bootstrap = c("Bootstrap", "bootstrap samples"),
                 "sign flip" = c("Sign-flip", "sign flips (wild bootstrap)"), c("Permutation", "permutations"))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$value)) +
    ggplot2::geom_histogram(bins = bins, fill = sty$band, colour = sty$line, linewidth = 0.2) +
    ggplot2::geom_vline(data = o, ggplot2::aes(xintercept = .data$value), linetype = sty$ref_linetype,
                        colour = sty$ref, linewidth = sty$ref_linewidth) +
    ggplot2::facet_wrap(~ test, scales = "free") +
    ggplot2::labs(x = "statistic", y = "count",
                  title = paste0(kind[1], " distributions of the test statistics"),
                  caption = pm_wrap_title(paste0(B, " ", kind[2], "; dashed line: the observed statistic; ",
                    "p = share of resampled statistics at least as large"), 11, rel = 1)) +
    pm_theme()
}
