## tidy() and glance() of the results that keep the layout of 1.x or of base R (varcomp(), anova tables,
## permmodels(), bootmodels(), permlmer(), survmeans(), R2_model(), ...): their tables keep their names when
## printed or indexed, and tidy() gives them in the package's vocabulary through one rename table,
## pm_tidy_names(). The 2.0 tables (means, pairs, contrasts, slopes, se_ranef()) already use it.

#' Tidy Tables of predictmeans Results
#'
#' @description
#' \code{tidy()} returns any result of the package as a plain data frame with one vocabulary of column names, and
#' \code{glance()} (where a result has one) a one-row summary. \code{tidy} and \code{glance} are the generics of
#' package \pkg{generics} (also used by \pkg{broom}), re-exported by predictmeans. The printed results and their
#' elements keep their names (\code{varcomp()}: \code{vcov}, \code{SE}; \code{permmodels()}: \code{Pr(>|t|)},
#' \code{Perm_p_value}; ...); only \code{tidy()} renames:
#' \tabular{ll}{
#'   \code{term} \tab the row: model term, coefficient, variance component or model (the row names) \cr
#'   \code{estimate}, \code{std.error} \tab the value and its standard error (\code{Estimate}, \code{SE},
#'     \code{vcov}, \code{surv}, \code{median}, ...) \cr
#'   \code{conf.low}, \code{conf.high} \tab limits (\code{2.5 \%}, \code{lower.CL}, ...) \cr
#'   \code{statistic} \tab t, z, F or chi-square (\code{t value}, \code{F value}, \code{F}, \code{Chisq}) \cr
#'   \code{df} \tab degrees of freedom; \code{df1}, \code{df2} for an F test with a denominator df \cr
#'   \code{p.value} \tab the model's p-value (\code{Pr(>|t|)}, \code{Pr(>F)}, \code{Pr(>Chisq)}) \cr
#'   \code{p.perm}, \code{p.boot} \tab permutation and bootstrap p-values (\code{Perm_p_value}, \code{Perm-p},
#'     \code{Boot_p_value}) \cr
#'   \code{sumsq}, \code{meansq}, \code{deviance} \tab sums of squares, mean squares, -2 log likelihood (as
#'     \pkg{broom}) \cr
#' }
#' Means, pairs, contrasts and slopes are described in \code{\link{tidy.predictmeans}} (with \code{scale =}).
#' @param x A result of \code{\link{varcomp}}, \code{\link{heritability}}, \code{\link{pm_check}},
#'   \code{\link{pm_joint}}, \code{\link{permmodels}} or \code{\link{bootmodels}}, \code{\link{permlmer}},
#'   \code{anova()} of an lmer or \code{\link{semireg}} fit, \code{\link{survmeans}}, \code{\link{R2_model}},
#'   \code{\link{residvariogram}}, \code{\link{semireg}}, \code{\link{contrastmeans}}, \code{\link{covariatemeans}},
#'   \code{\link{semipred}} or \code{\link{pm_slopes}}.
#' @param what Which table of a result with several: \code{permmodels()}, \code{bootmodels()}:
#'   \code{"coefficients"} or \code{"anova"} (the default: the one the result has, coefficients first);
#'   \code{anova()} of a semireg fit: \code{"fixed"} or \code{"smooth"}; \code{survmeans()}: \code{"curves"} or
#'   \code{"medians"}; \code{semireg()}: \code{"fixed"} (the default, the fixed-effect coefficients) or
#'   \code{"smooths"}.
#' @param ... Not used.
#' @return A data frame without row names (they are in \code{term}); \code{glance()}: one row. Values are those the
#'   result stores: \code{permmodels()} and \code{bootmodels()} store their tables rounded to 4 decimals (a p-value
#'   below 0.00005 is 0; printed \code{<1e-04}), \code{varcomp()} its table to 4 decimals; the others are unrounded.
#' @seealso \code{\link{predictmeans}} (its tables), \code{\link{tidy.pm_curves}} (curves), \code{\link{pm_publish}}
#'   (tables for a paper)
#' @examples
#'   library(predictmeans)
#'   Oats <- as.data.frame(nlme::Oats)
#'   Oats$nitro <- factor(Oats$nitro)
#'   fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#'   tidy(varcomp(fm))
#'   tidy(anova(fm))
#'   tidy(R2_model(fm))
#'   cm <- contrastmeans(fm, "nitro", ctrmatrix = rbind(c(-1, 1, 0, 0), c(0, -1, 1, 0)))
#'   glance(cm)
#' @usage
#' \method{tidy}{pm_varcomp}(x, ...)
#' \method{tidy}{pm_heritability}(x, ...)
#' \method{tidy}{pm_check}(x, ...)
#' \method{tidy}{pm_joint}(x, ...)
#' \method{tidy}{pm_permmodels}(x, what = c("coefficients", "anova"), ...)
#' \method{tidy}{pm_permlmer}(x, ...)
#' \method{tidy}{pm_anova}(x, ...)
#' \method{tidy}{pm_semi_anova}(x, what = c("fixed", "smooth"), ...)
#' \method{tidy}{pm_survmeans}(x, what = c("curves", "medians"), ...)
#' \method{tidy}{pm_r2}(x, ...)
#' \method{tidy}{pm_bayes_r2}(x, ...)
#' \method{tidy}{pm_variogram}(x, ...)
#' \method{glance}{semireg}(x, ...)
#' \method{glance}{contrastmeans}(x, ...)
#' \method{glance}{pm_curves}(x, ...)
#' \method{glance}{pm_slopes}(x, ...)
#' @name tidy_results
#' @aliases tidy.pm_varcomp tidy.pm_heritability tidy.pm_check tidy.pm_joint tidy.pm_permmodels tidy.pm_permlmer
#' @aliases tidy.pm_anova tidy.pm_semi_anova tidy.pm_survmeans tidy.pm_r2 tidy.pm_variogram glance.semireg
#' @aliases glance.contrastmeans glance.pm_curves glance.pm_slopes tidy.pm_bayes_r2
NULL

#' @importFrom generics tidy glance
#' @export
generics::tidy
#' @export
generics::glance

## The one rename table of tidy(): names of 1.x and base-R tables -> the package's vocabulary. A table with a
## denominator df (Df.res, DenDF, ...) calls its numerator df 'df1' and the denominator 'df2' (as pm_joint()).
## Limits named by a percentage ("2.5 %", "97.5 %") become conf.low and conf.high in their order. Row names that
## are not 1..n go to a first column 'term'. Classes and attributes are dropped: a plain data frame.
pm_tidy_names <- function(tab, term = "term") {
  map <- c(Estimate = "estimate", "Std. Error" = "std.error", SE = "std.error", vcov = "estimate",
           "t value" = "statistic", "z value" = "statistic", "F value" = "statistic", F = "statistic",
           F.ratio = "statistic", Chisq = "statistic", "LR Chisq" = "statistic",
           "Pr(>|t|)" = "p.value", "Pr(>|z|)" = "p.value", "Pr(>F)" = "p.value", "Pr(>Chisq)" = "p.value",
           "Pr(>Chi)" = "p.value", Perm_p_value = "p.perm", "Perm-p" = "p.perm", "Permuted Pr(>|t|)" = "p.perm",
           Boot_p_value = "p.boot", lower.CL = "conf.low", upper.CL = "conf.high", Df = "df", NumDF = "df",
           numDF = "df", Df.res = "df2", DenDF = "df2", denDF = "df2", "Sum Sq" = "sumsq", "Mean Sq" = "meansq",
           "-2*log(L)" = "deviance")
  rn <- rownames(tab)
  out <- as.data.frame(unclass(as.data.frame(tab, stringsAsFactors = FALSE)), stringsAsFactors = FALSE,
                       check.names = FALSE, optional = TRUE)
  nm <- names(out)
  hit <- nm %in% names(map)
  nm[hit] <- map[nm[hit]]
  pct <- grep("^[0-9.]+ ?%$", nm)
  if (length(pct) == 2) nm[pct] <- c("conf.low", "conf.high")
  if ("df2" %in% nm) nm[nm == "df"] <- "df1"
  names(out) <- nm
  if (!is.null(rn) && !identical(rn, as.character(seq_len(nrow(out)))) && !term %in% nm) {
    out <- cbind(stats::setNames(data.frame(rn, stringsAsFactors = FALSE), term), out)
  }
  rownames(out) <- NULL
  out
}

## (one table of a result with several: the default is the first the result has)
pm_tidy_pick <- function(x, what, choices, slots = choices) {
  i <- if (is.null(what)) which(!vapply(slots, function(s) is.null(x[[s]]), logical(1)))[1] else
    match(match.arg(what, choices), choices)
  if (is.na(i) || is.null(x[[slots[i]]])) {
    stop("There is no '", if (is.null(what)) choices[1] else what, "' table in this result.", call. = FALSE)
  }
  x[[slots[i]]]
}

#' @exportS3Method generics::tidy pm_varcomp
tidy.pm_varcomp <- function(x, ...) pm_tidy_names(x)

#' @exportS3Method generics::tidy pm_heritability
tidy.pm_heritability <- function(x, ...) pm_tidy_names(x)

#' @exportS3Method generics::tidy pm_check
tidy.pm_check <- function(x, ...) pm_tidy_names(x)

#' @exportS3Method generics::tidy pm_joint
tidy.pm_joint <- function(x, ...) pm_tidy_names(x)

#' @exportS3Method generics::tidy pm_permmodels
tidy.pm_permmodels <- function(x, what = c("coefficients", "anova"), ...) {
  pm_tidy_names(pm_tidy_pick(x, if (!missing(what)) what, c("coefficients", "anova"), c("COEFFICENTS", "ANOVA")))
}

#' @exportS3Method generics::tidy pm_permlmer
tidy.pm_permlmer <- function(x, ...) pm_tidy_names(x)

#' @exportS3Method generics::tidy pm_anova
tidy.pm_anova <- function(x, ...) pm_tidy_names(x)

#' @exportS3Method generics::tidy pm_semi_anova
tidy.pm_semi_anova <- function(x, what = c("fixed", "smooth"), ...) {
  pm_tidy_names(pm_tidy_pick(x, if (!missing(what)) what, c("fixed", "smooth")))
}

#' @exportS3Method generics::tidy pm_survmeans
tidy.pm_survmeans <- function(x, what = c("curves", "medians"), ...) {
  out <- pm_tidy_pick(x, if (!missing(what)) what, c("curves", "medians"))
  names(out)[names(out) %in% c("surv", "median")] <- "estimate"
  pm_tidy_names(out)
}

#' @exportS3Method generics::tidy pm_r2
tidy.pm_r2 <- function(x, ...) {
  data.frame(term = names(x), estimate = unname(as.numeric(x)), stringsAsFactors = FALSE)
}

#' @exportS3Method generics::tidy pm_bayes_r2
tidy.pm_bayes_r2 <- function(x, ...) {
  out <- pm_tidy_names(x)
  names(out)[names(out) == "R2"] <- "term"
  out
}

#' @exportS3Method generics::tidy pm_variogram
tidy.pm_variogram <- function(x, ...) pm_tidy_names(x)

## glance(): one row describing a result of means, contrasts, curves or slopes (as glance.predictmeans(), from the
## settings and the table tidy() gives by default)
pm_glance_result <- function(x, tab) {
  s <- x$settings
  chr <- function(v) if (is.null(v) || !length(v)) NA_character_ else paste(v, collapse = ", ")
  num <- function(v) if (is.null(v) || !length(v)) NA_real_ else as.numeric(v)[1]
  data.frame(modelterm = chr(s$modelterm), n.rows = NROW(tab), df.method = chr(s$df_method),
             adjust = chr(s$adjust), level = num(s$level), vcov = chr(s$vcov),
             vcov.adjust = isTRUE(s$vcov_adjust), model.class = chr(s$model_class), stringsAsFactors = FALSE)
}

#' @exportS3Method generics::glance contrastmeans
glance.contrastmeans <- function(x, ...) pm_glance_result(x, x$contrasts)

#' @exportS3Method generics::glance pm_curves
glance.pm_curves <- function(x, ...) pm_glance_result(x, x[[pm_curve_what(x)]])

#' @exportS3Method generics::glance pm_slopes
glance.pm_slopes <- function(x, ...) pm_glance_result(x, x$slopes)

#' @exportS3Method generics::tidy pm_eff_size
tidy.pm_eff_size <- function(x, ...) pm_tidy_names(x)
