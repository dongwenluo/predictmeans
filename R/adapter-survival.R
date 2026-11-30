## Native adapters for survival models (dev/review-classes-2.md, Step C2): survival::coxph (with strata(),
## cluster = and frailty() terms), coxme::coxme and survival::survreg. Wald z tests (likelihood fits, no residual
## variance), as SAS PROC PHREG and LIFEREG. Checked against SAS (dev/sas/survival.sas, test-survival.R).
##
## What the numbers are (pm_scale_name(), used by pm_back_label()):
##   coxph, coxme  the means are log relative hazards against a baseline (no intercept: covariates at 0, first
##                 levels); only their differences, log hazard ratios, do not depend on it. Back-transformed: hazards
##                 relative to that baseline; with a frailty or random effect, for a typical cluster (conditional).
##   survreg       the means are on the log-time scale; back-transformed (exp) they are the median survival time
##                 (lognormal, loglogistic), the mean survival time (exponential) or the characteristic time at which
##                 63% have had the event (Weibull); differences are log time ratios.

## The fixed-effect terms of a Cox model: strata(), frailty(), cluster(), tt(), ridge() and pspline() terms left out
#' @exportS3Method NULL
pm_fixed_terms.coxph <- function(model) {
  tt <- stats::terms(model)
  sp <- unlist(attr(tt, "specials"))
  if (!length(sp)) return(tt)
  fac <- attr(tt, "factors")
  drop <- which(colSums(fac[sp, , drop = FALSE]) > 0)
  if (!length(drop)) return(tt)
  if (length(drop) == ncol(fac)) stop("The Cox model has no fixed effects besides strata or frailty terms.", call. = FALSE)
  stats::drop.terms(tt, drop, keep.response = TRUE)
}
#' @exportS3Method NULL
pm_fixed_terms.survreg <- pm_fixed_terms.coxph

## The design of a Cox model has no intercept (it is absorbed in the baseline hazard)
pm_surv_basis <- function(model, newdata, contrasts = NULL, xlev = NULL) {
  tt <- stats::delete.response(pm_fixed_terms(model))
  X <- pm_basis.default(model, newdata, terms = tt, contrasts = contrasts, xlev = xlev)
  X[, colnames(X) != "(Intercept)", drop = FALSE]
}

#' @exportS3Method pm_basis coxph
pm_basis.coxph <- function(model, newdata, contrasts = NULL, xlev = NULL, ...) {
  pm_surv_basis(model, newdata, contrasts, xlev)
}
#' @exportS3Method pm_linkinv coxph
pm_linkinv.coxph <- function(model, ...) exp
#' @exportS3Method NULL
pm_df_rule.coxph <- function(model, df_method, kr_info) pm_df_rule_z(model, df_method)

#' @exportS3Method pm_coef coxme
pm_coef.coxme <- function(model, ...) coxme::fixef(model)
#' @exportS3Method pm_vcov coxme
pm_vcov.coxme <- function(model, ...) {
  V <- as.matrix(stats::vcov(model))
  dimnames(V) <- list(names(coxme::fixef(model)), names(coxme::fixef(model)))
  V
}
#' @exportS3Method pm_basis coxme
pm_basis.coxme <- function(model, newdata, contrasts = NULL, xlev = NULL, ...) {
  pm_surv_basis(model, newdata, contrasts, xlev)
}
#' @exportS3Method pm_contrasts coxme
pm_contrasts.coxme <- function(model, ...) model$contrasts
#' @exportS3Method pm_linkinv coxme
pm_linkinv.coxme <- function(model, ...) exp
#' @exportS3Method NULL
pm_df_rule.coxme <- function(model, df_method, kr_info) pm_df_rule_z(model, df_method)

#' @exportS3Method pm_vcov survreg
pm_vcov.survreg <- function(model, ...) {
  b <- stats::coef(model)
  V <- as.matrix(stats::vcov(model))
  keep <- names(b)[!is.na(b)]
  V[keep, keep, drop = FALSE]                        # (without the Log(scale) row)
}
#' @exportS3Method pm_basis survreg
pm_basis.survreg <- function(model, newdata, contrasts = NULL, xlev = NULL, ...) {
  tt <- stats::delete.response(pm_fixed_terms(model))
  pm_basis.default(model, newdata, terms = tt, contrasts = contrasts, xlev = xlev)
}
#' @exportS3Method pm_linkinv survreg
pm_linkinv.survreg <- function(model, ...) {
  d <- survival::survreg.distributions[[model$dist]]
  if (!is.null(d$trans) && isTRUE(all.equal(d$trans(c(1, 2)), log(c(1, 2))))) exp
}
#' @exportS3Method NULL
pm_df_rule.survreg <- function(model, df_method, kr_info) pm_df_rule_z(model, df_method)

## Likelihood fits without a residual variance: Wald z tests; another df_method does not apply
pm_df_rule_z <- function(model, df_method) {
  if (df_method != "auto") {
    warning("'df_method = \"", df_method, "\"' does not apply to ", class(model)[1], " models (Wald z tests); ignored.",
            call. = FALSE)
  }
  list(df_type = "asymptotic", vcov_adj = NULL)
}

## What the back-transformed values of a class are (pm_back_label()), or NULL for the general rule
pm_scale_name <- function(model) UseMethod("pm_scale_name")
#' @exportS3Method NULL
pm_scale_name.default <- function(model) NULL
#' @exportS3Method NULL
pm_scale_name.pm_foreign <- function(model) attr(model, "pm_foreign")$scale_label
#' @exportS3Method NULL
pm_scale_name.coxph <- function(model) {
  paste0("hazard relative to the baseline (covariates at 0, first levels)",
         if (length(pm_surv_groups(model))) paste0(", for a typical ", paste(pm_surv_groups(model), collapse = " and ")))
}
#' @exportS3Method NULL
pm_scale_name.coxme <- pm_scale_name.coxph
#' @exportS3Method NULL
pm_scale_name.survreg <- function(model) {
  switch(model$dist,
         lognormal = , loglogistic = "median survival time",
         exponential = "mean survival time",
         weibull = "characteristic survival time (63% have had the event; exp of the location)",
         "exp of the location (time scale)")
}

## Grouping factors of a frailty or random effect, whose effect the hazards are conditional on
pm_surv_groups <- function(model) {
  if (inherits(model, "coxme")) return(names(coxme::VarCorr(model)))
  tt <- stats::terms(model)
  i <- attr(tt, "specials")$frailty
  if (!length(i)) return(character(0))
  vapply(i, function(k) all.vars(attr(tt, "variables")[[k + 1]])[1], character(1))
}
