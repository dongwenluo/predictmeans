#' Standardised Differences (Effect Sizes) with an Explicit SD
#'
#' Divides each difference of a \code{\link{predictmeans}} or \code{\link{contrastmeans}} result by an SD that you
#' choose, with a standard error and limits that include the uncertainty of that SD, as
#' \code{emmeans::eff_size()}.
#'
#' @details
#' The effect size is d = estimate / \code{sigma}, on the scale of the differences (the model or link scale; a
#' log-transformed response gives differences of logs). Its standard error is the delta-method one of
#' \code{emmeans::eff_size()}: \eqn{\sqrt{(SE/\sigma)^2 + d^2 / (2\,edf)}}{sqrt((SE/sigma)^2 + d^2/(2 edf))}, where
#' \eqn{1/(2\,edf)}{1/(2 edf)} is the variance of \eqn{\log \hat\sigma}{log(sigma hat)} on \code{edf} degrees of
#' freedom (\code{edf = Inf}: the SD taken as known). The limits are pointwise, d \eqn{\pm} t(df) SE with the df of
#' each difference (\code{emmeans::eff_size()} uses the df of the means after regridding: 6.8 instead of 45 for the
#' subplot factor of a split plot; the effect sizes and SEs agree). No p-values: test the differences themselves.
#'
#' Which SD is a choice, not a default, so it must be given: for \code{lm(fm)} \code{sigma(fm)} on
#' \code{df.residual(fm)} df; for a mixed model the SD of the population the effect is judged against, e.g. the
#' total \code{sqrt(sum(as.data.frame(VarCorr(fm))$vcov))} or the residual one, with an approximate \code{edf} (e.g.
#' the number of units minus the fixed effects). For a binomial (logit) model, \code{sigma = pi / sqrt(3)} gives the
#' latent-scale d of Chinn (2000).
#'
#' @param x a \code{predictmeans()} result (its \code{pairs}) or a \code{contrastmeans()} result (its
#'   \code{contrasts}).
#' @param sigma the SD, one positive number.
#' @param edf the degrees of freedom of \code{sigma} (positive; \code{Inf} for a known SD).
#' @param conf_level confidence level of the limits.
#' @return A data frame of class \code{pm_eff_size}: the key columns of the differences, \code{effect.size},
#'   \code{std.error}, \code{df}, \code{conf.low}, \code{conf.high}; \code{sigma} and \code{edf} as attributes.
#' @references Chinn, S. (2000). A simple method for converting an odds ratio to effect size for use in
#'   meta-analysis. \emph{Statistics in Medicine} 19, 3127-3131.
#' @seealso \code{emmeans::eff_size()}
#' @examples
#' fm <- lm(breaks ~ wool * tension, data = warpbreaks)
#' pm <- predictmeans(fm, "tension", adj = "tukey")
#' pm_eff_size(pm, sigma = sigma(fm), edf = df.residual(fm))
#' @export
pm_eff_size <- function(x, sigma, edf, conf_level = 0.95) {
  d <- if (inherits(x, "predictmeans")) x$pairs else if (inherits(x, "contrastmeans")) x$contrasts else
    stop("pm_eff_size() takes a predictmeans() or contrastmeans() result.", call. = FALSE)
  if (is.null(d) || !nrow(d)) stop("the result has no differences: give at least two means.", call. = FALSE)
  if (is.null(d$std.error)) stop("the differences have no standard errors (a Bayesian result? divide the draws ",
                                 "by sigma instead).", call. = FALSE)
  if (!is.numeric(sigma) || length(sigma) != 1 || !is.finite(sigma) || sigma <= 0)
    stop("'sigma' must be one positive number: the SD the differences are divided by.", call. = FALSE)
  if (!is.numeric(edf) || length(edf) != 1 || is.na(edf) || edf <= 0)
    stop("'edf' must be one positive number (the df of sigma; Inf when it is known).", call. = FALSE)
  if (!is.numeric(conf_level) || length(conf_level) != 1 || conf_level <= 0 || conf_level >= 1)
    stop("'conf_level' must be between 0 and 1.", call. = FALSE)
  keys <- names(d)[seq_len(match("estimate", names(d)) - 1)]
  es <- d$estimate / sigma
  se <- sqrt((d$std.error / sigma)^2 + es^2 / (2 * edf))
  df <- if (is.null(d$df)) Inf else d$df
  crit <- stats::qt(1 - (1 - conf_level) / 2, df)
  out <- data.frame(d[keys], effect.size = es, std.error = se, df = df, conf.low = es - crit * se,
                    conf.high = es + crit * se, stringsAsFactors = FALSE, check.names = FALSE)
  rownames(out) <- NULL
  structure(out, class = c("pm_eff_size", "data.frame"), sigma = sigma, edf = edf, conf_level = conf_level)
}

#' @exportS3Method print pm_eff_size
print.pm_eff_size <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  cat("Differences / sigma = ", format(signif(attr(x, "sigma"), digits)), " (edf = ", format(attr(x, "edf")),
      "); ", 100 * attr(x, "conf_level"), "% limits, pointwise.\n", sep = "")
  print(structure(x, class = "data.frame"), digits = digits, ...)
  invisible(x)
}
