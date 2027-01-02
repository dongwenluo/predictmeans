## gee::gee fits (class c("gee", "glm")): the glm route with gee's robust (sandwich) covariance and Wald z tests, as
## emmeans (vcov.method = "robust.variance", df Inf) and the GEE theory (Liang and Zeger 1986): the sandwich is a
## large-sample estimate. geepack::geeglm and survey::svyglm take the glm route as it is (their vcov() is the
## sandwich and the design-based covariance); test-gee-survey.R.

#' @exportS3Method pm_vcov gee
pm_vcov.gee <- function(model, ...) {
  if (inherits(model, "geeglm")) return(NextMethod())   # (geeglm inherits "gee": its vcov() is the sandwich)
  V <- as.matrix(model$robust.variance)
  dimnames(V) <- list(names(stats::coef(model)), names(stats::coef(model)))
  V
}

#' @exportS3Method NULL
pm_df_rule.gee <- function(model, df_method, kr_info) {
  if (inherits(model, "geeglm")) return(NextMethod())
  pm_df_rule_z(model, df_method)
}

## GEE and survey fits have no likelihood: their dispersion (the residual variance of a gaussian fit) is the one of
## their own summary, with its robust or design-based SE (gee::gee: none). Not sigma(): for svyglm it returns the
## variance, and df.residual() is the design df, so phi = sum(r^2)/df was many times too large (2026-12-24).
pm_gee_dispersion <- function(model) {
  if (inherits(model, "geeglm")) {
    if (isTRUE(model$geese$model$scale.fix)) return(c(as.numeric(model$geese$model$scale.value %||% 1)[1], NA))
    return(as.numeric(unlist(summary(model)$dispersion[1, 1:2])))
  }
  if (inherits(model, "gee")) return(c(as.numeric(model$scale), NA))
  d <- summary(model)$dispersion                                       # (svyglm: svyvar() of the Pearson residuals)
  c(as.numeric(d)[1], sqrt(as.numeric(attr(d, "var"))[1]))
}

## The residual variance of a fit; NA when it differs by row (a dispersion model of glmmTMB).
pm_sigma2 <- function(model) {
  if (inherits(model, "glmmTMB") && !pm_tmb_one_sigma(model)) return(NA_real_)
  if (inherits(model, c("svyglm", "gee"))) pm_gee_dispersion(model)[1] else stats::sigma(model)^2
}

#' @exportS3Method NULL
pm_vc_by_class.gee <- function(model, ci, level, information) {
  d <- pm_gee_dispersion(model)
  gaussian <- identical(stats::family(model)$family, "gaussian")
  names(d)[1] <- if (gaussian) "residual" else "dispersion"
  out <- pm_vc_table(d[1], se = d[[2]], type = "var", ci = ci, level = level)
  attr(out, "note") <- if (inherits(model, "svyglm")) {
    "The variance of the residuals in the population, with its design-based SE."
  } else if (inherits(model, "geeglm")) {
    "The scale parameter of the GEE fit, with its robust SE; its correlations are in summary()."
  } else "The scale parameter of the GEE fit; its correlations are in summary()."
  out
}
#' @exportS3Method NULL
pm_vc_by_class.svyglm <- pm_vc_by_class.gee

#' @exportS3Method NULL
pm_std_resid.gee <- function(model) {
  r <- stats::residuals(model, type = "pearson")
  stats::setNames(as.vector(r)/sqrt(pm_sigma2(model)), names(r))
}
#' @exportS3Method NULL
pm_std_resid.svyglm <- pm_std_resid.gee
#' @exportS3Method NULL
pm_resid_kind.gee <- function(model) {
  list(glmlike = !identical(stats::family(model)$family, "gaussian"), rlab = "Standardized Pearson residuals")
}
#' @exportS3Method NULL
pm_resid_kind.svyglm <- pm_resid_kind.gee

#' @exportS3Method NULL
pm_r2_parts.gee <- function(model) {
  svy <- inherits(model, "svyglm")
  stop("R2_model() does not handle ", if (svy) "svyglm" else "GEE", " fits: it needs the variance of independent ",
       "observations or of a mixed model", if (svy) " (survey::psrsq() gives pseudo-R2 for a survey design)", ".",
       call. = FALSE)
}
#' @exportS3Method NULL
pm_r2_parts.svyglm <- pm_r2_parts.gee

#' @exportS3Method NULL
pm_perm_check.gee <- function(model, method) {
  stop("permmodels() does not handle GEE fits: permuted rows would ignore the clusters. Use a mixed model (lmer, ",
       "glmer), or the Wald tests of pm_joint().", call. = FALSE)
}

## The 'waves' of a geeglm fit, which does not keep them (NULL: none in its call): from its data, in the rows of the
## fit.
pm_gee_waves <- function(model, n) {
  w <- stats::getCall(model)$waves
  if (is.null(w)) return(NULL)
  w <- tryCatch(eval(w, pm_model_rows(model), pm_fit_env(model)), error = function(e) NULL)
  if (length(w) != n) {
    pm_gee_waves_stop()
  }
  w
}

pm_gee_waves_stop <- function() {
  stop("The 'waves' of this geeglm fit can't be found again for its rows (or have changed since the fit): give them ",
       "as a variable of the data (waves = time) and keep the data as they were.", call. = FALSE)
}

## Wald tests with the robust or design-based covariance: F with the df of the t tests, chi-square when these are z
## tests (as survey::regTermTest(method = "Wald")). A likelihood ratio would ignore the clusters or the design.
pm_anova_gee <- function(model, type, type3_map = NULL) {
  tab <- pm_anova_wald(model, type, layout = "default", type3_map = type3_map)
  z <- (inherits(model, "gee") && !inherits(model, "geeglm")) || pm_fixed_dispersion(model)
  df <- if (z) Inf else pm_model_df(model)
  if (!is.finite(df)) return(tab)
  stat <- tab$Chisq/tab$Df
  pm_anova_result(data.frame(stat, tab$Df, df, stats::pf(stat, tab$Df, df, lower.tail = FALSE)), rownames(tab),
                  c("F", "Df", "Df.res", "Pr(>F)"), attr(tab, "heading"))
}
