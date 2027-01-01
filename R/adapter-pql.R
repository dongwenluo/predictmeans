## MASS::glmmPQL fits (class c("glmmPQL", "lme")): penalized quasi-likelihood. The fit is an lme() fit by ML to a
## working response on the link scale, 'zz', with known weights 'invwt' (both kept in fit$data), but its call names the
## response of the user. Read as an lme fit of that response it gave a wrong likelihood: 3123 Satterthwaite df where the
## working model has 88 (dev/review-classes-3.md, A2).
##
## pm_pql_working() (by pm_unpad(), at the entry of every front end) makes it the working lme fit, with the family.
## - df: by grouping level (inner-outer), as for every GLMM; here nlme's own, those of summary(fit).
## - covariance: that of summary(fit), ML times N/(N - p), since the dispersion is estimated by ML.
## - varcomp(), R2_model(), residplot(), pm_check(), se_ranef(): of the working model. Its residual variance is the
##   dispersion.
## Functions that refit the model stop (pm_means_only, R/foreign.R): PQL has no likelihood, and a refit of the working
## model alone is not a PQL fit.
pm_pql_working <- function(model) {
  if (inherits(model, "pm_pql")) return(model)
  cl <- model$call
  f <- stats::formula(model)
  tt <- model$terms                                      # (the response of the user there: labels, pm_data())
  tt[[2]] <- attr(tt, "variables")[[2]] <- f[[2]]
  if (!is.null(attr(tt, "predvars"))) attr(tt, "predvars")[[2]] <- f[[2]]
  if (isTRUE(model$have_offset)) {             # (MASS adds the offset to the fitted values of the working model)
    f <- model$fixed2
    fitted <- model$data$zz - model$residuals
    model$pm_offset <- as.vector(model$fitted[, 1] - fitted[, 1])
    model$fitted <- fitted
  }
  attr(model$data, "terms") <- NULL        # (of MASS's model frame: log(x) would be looked up, not computed)
  model$terms <- tt
  f[[2]] <- quote(zz)
  cl$fixed <- f
  cl$weights <- quote(nlme::varFixed(~ invwt))
  cl$method <- "ML"
  cl$family <- cl$niter <- cl$verbose <- NULL
  cl[[1]] <- quote(nlme::lme)
  model$call <- cl
  class(model) <- c("glmmPQL", "pm_pql", "lme")
  model
}

## residplot(): the normalized residuals of the working model against the linear predictor; the means next to the
## observed values on the scale of the response.
#' @exportS3Method NULL
pm_resid_data.glmmPQL <- function(model) {
  model <- pm_pql_working(model)
  d <- pm_resid_data.default(model)
  d$x <- as.vector(model$fitted[, ncol(model$fitted)]) + (if (is.null(model$pm_offset)) 0 else model$pm_offset)
  d$fitted <- model$family$linkinv(d$x)
  attr(d, "xlab") <- "Linear predictor"
  d
}

#' @exportS3Method stats::family
family.pm_pql <- function(object, ...) object$family

## df_method = "residual": as glmer, the observations less the coefficients and the parameters of the variances
#' @exportS3Method NULL
pm_model_df.pm_pql <- function(model, ...) {
  model$dims$N - length(nlme::fixef(model)) - length(stats::coef(model$modelStruct))
}

#' @exportS3Method pm_vcov pm_pql
pm_vcov.pm_pql <- function(model, ...) {
  p <- length(nlme::fixef(model))
  stats::vcov(model) * model$dims$N / (model$dims$N - p)
}
