
#' Denominator Degrees of Freedom of the Means or Contrasts of an lmer, dwreml or mmrm Model
#'
#' @description
#' The denominator df of each mean of a model term, or of each row of a contrast matrix, for an \code{lmer} or
#'   \code{dwreml} fit (\code{mmrm}: by the method the model was fitted with): Kenward-Roger
#'   (default), Satterthwaite, containment or between-within (the last two only for
#'   \code{lmer}).
#' @usage
#' df_term(model, modelterm, covariate=NULL, ctrmatrix=NULL, ctrnames=NULL,
#'         df_method=c("Kenward-Roger", "Satterthwaite", "containment",
#'           "between-within", "KR-expected", "KR-average"), ...)
#' @param model Model object returned by \code{lmer}, \code{dwreml} or \code{mmrm::mmrm}.
#' @param modelterm Name (in "quotes") of the model term whose means get df, as written in the model formula,
#'   e.g. "A" or "A:B".
#' @param covariate Name (in "quotes") of a covariate in the \code{model}, passed to \code{\link{Kmatrix}}.
#' @param ctrmatrix A contrast matrix on the fixed-effect coefficients (one column per coefficient of
#'   \code{fixef(model)}; \code{dwreml}, \code{mmrm}: per estimable coefficient of \code{pm_coef(model)}). When given,
#'   \code{modelterm} is ignored (except for "containment" and "between-within", which need it).
#' @param ctrnames Names of the rows of \code{ctrmatrix}, e.g. c("A vs D", "C vs B").
#' @param df_method The method for the degrees of freedom (called \code{type} before 2.0): "Kenward-Roger" (the
#'   default), "Satterthwaite", "containment", "between-within", "KR-expected" or "KR-average".
#'   Kenward-Roger needs a REML fit; for models fitted by ML, Satterthwaite is used with a warning.
#'   "containment" gives the SAS \code{DDFM=CONTAIN} df of \code{modelterm} (needed then) for every row, and
#'   "between-within" the SAS \code{DDFM=BETWITHIN} df (see \code{\link{predictmeans}}). "Kenward-Roger" uses the
#'   observed information of the variance parameters, as SAS \code{DDFM=KR}; "KR-expected" the expected
#'   information, as \pkg{pbkrtest} and \pkg{emmeans}; "KR-average" the average information, as Genstat.
#' @param ... Arguments removed in 2.0 (\code{type}, \code{vcov_adj}) stop with their 2.0 spelling.
#' @details
#' Kenward-Roger df that cannot be computed fall back to Satterthwaite with a warning. The Satterthwaite df equal
#' those of \pkg{lmerTest} and the Kenward-Roger df those of \pkg{pbkrtest} (\code{"KR-expected"}) and SAS
#' \code{DDFM=KR}
#' (\href{https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-satterthwaite.R}{\code{tests/testthat/test-satterthwaite.R}},
#' \href{https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-kr-sas.R}{\code{test-kr-sas.R}}).
#' @return A numeric vector of df, one per mean of \code{modelterm} (rows of \code{Kmatrix(model, modelterm)$K})
#'   or per row of \code{ctrmatrix}.
#' @seealso \code{\link{predictmeans}} (argument \code{df_method}), \code{\link{anova.lmerMod}},
#'   \code{\link{contrastmeans}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lmer(yield ~ nitro*Variety+(1|Block/Variety), data=Oats)
#' df_term(fm, "nitro:Variety")
#' df_term(fm, "nitro:Variety", df_method = "containment")
#' # two contrasts of the 12 coefficients
#' cm <- rbind(c(-1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
#'             c(0, 0, 1, 0, 0, 0, 0, -1, 0, 0, 0, 0))
#' df_term(fm, ctrmatrix=cm, df_method="Satterthwaite")
#' @name df_term
NULL

#' @export
df_term <- function(model, modelterm, covariate=NULL, ctrmatrix=NULL, ctrnames=NULL,
                    df_method=c("Kenward-Roger", "Satterthwaite", "containment", "between-within", "KR-expected", "KR-average"), ...) {
  model <- pm_unsupported_stop(model, fun = "df_term")     # scam, gss, SpATS, fields, rms (R/foreign.R)
  pm_defunct("df_term", match.call(), strict = TRUE, formals_of = formals(sys.function()))
  pm_bayes_refuse(model, "df_term()")                    # (Bayesian fits: no df, R/bayes-core.R)
  type <- if (missing(df_method) && inherits(model, "mmrm")) "auto" else match.arg(df_method)  # (mmrm: the fit's own)
  pm_df_term(model, modelterm, covariate, ctrmatrix, ctrnames, type = type)
}

## df_term() for the package's own callers: 'vcov_adj', a Kenward-Roger
## adjusted covariance already computed for 'type', is not computed again.
pm_df_term <- function(model, modelterm, covariate=NULL, ctrmatrix=NULL, ctrnames=NULL, type=c("Kenward-Roger", "Satterthwaite", "containment", "between-within", "KR-expected", "KR-average"), vcov_adj=NULL) {

  if (inherits(model, "mmrm")) {                                  # (the df of the fit: pm_df_rule(), R/inference.R)
    return(pm_df_term_dwreml(model, modelterm, covariate, ctrmatrix, ctrnames, type))
  }
  if (inherits(model, "dwreml")) {
    return(pm_df_term_dwreml(model, modelterm, covariate, ctrmatrix, ctrnames, match.arg(type)))    # (R/anova-dwreml.R)
  }
  if (!inherits(model, "lmerMod")) {
    stop("df_term() takes an lmer(), dwreml() or mmrm() fit",
         if (inherits(model, "semireg")) " (for a semireg() fit: anova(fit) has the df)", ".", call. = FALSE)
  }

  type <- as.character(type)
  type <- match.arg(type)
  # the df method and its ingredients, decided as for every other function
  # (pm_df_method(), R/inference.R); a caller's 'vcov_adj' was made for 'type'
  if (is.null(vcov_adj)) {
    dfm <- pm_df_method(model, type)
    type <- dfm$df_type
    vcov_adj <- dfm$vcov_adj
  } else {
    if (type %in% c("KR-expected", "KR-average")) type <- "Kenward-Roger"
    if (type == "Kenward-Roger" && !getME(model, "is_REML")) {
      warning("Kenward-Roger df need a REML fit: using Satterthwaite instead")
      type <- "Satterthwaite"
    }
  }

  if (type %in% c("containment", "between-within")) {
    # one df per term (SAS DDFM=CONTAIN, DDFM=BETWITHIN): every row gets the df of 'modelterm'
    if (missing(modelterm)) stop(type, " df need 'modelterm'")
    cdf <- if (type == "containment") pm_containment_df(model) else pm_betwithin_df(model)
    d <- pm_term_df(cdf, modelterm)
    if (is.null(d)) stop("'", modelterm, "' is not a term of the model")
    n_row <- if (is.null(ctrmatrix)) nrow(Kmatrix(model, modelterm, covariate)$K) else NROW(rbind(ctrmatrix))
    return(rep(d, n_row))
  }

  if (!is.null(ctrmatrix)) {
    if (is.vector(ctrmatrix)) {
      Lc <- matrix(ctrmatrix, nrow=1)
    } else {
      Lc <- ctrmatrix
    }
    stopifnot(is.numeric(Lc), ncol(Lc)==length(fixef(model)))

    if (!is.null(ctrnames)) {
      rownames(Lc) <- ctrnames
    }
  } else {
    Lc <- Kmatrix(model, modelterm, covariate)$K
  }

  if (type=="Kenward-Roger") {
    # All rows at once; same values as pbkrtest::Lb_ddf() row by row.
    ddf <- if (is.null(vcov_adj) || inherits(vcov_adj, "pm_satt")) NULL else
      try(pm_kr_ddf(Lc, V0=vcov(model), Vadj=vcov_adj), silent=TRUE)

    # rows that cannot be estimated (confounded factors) may give NaN: not a failure
    if (is.null(ddf) || inherits(ddf, "try-error") ||
        any(ddf >= nrow(model.frame(model)) | ddf <= 0, na.rm = TRUE)) {
      warning("Unable to compute Kenward-Roger Df: using Satterthwaite instead")
      type <- "Satterthwaite"
    }
  }

  if (type == "Satterthwaite") {
    # all rows at once; same values as lmerTest. 'vcov_adj' may carry the
    # Satterthwaite ingredients already computed for this model.
    parts <- if (inherits(vcov_adj, "pm_satt")) vcov_adj else pm_satt_parts(model)
    ddf <- pm_satt_ddf(Lc, parts)
  }
  return(ddf)
}
