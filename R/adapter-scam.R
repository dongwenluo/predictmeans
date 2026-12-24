## scam fits (shape-constrained additive models, Pya and Wood 2015; class c("scam", "glm", "lm")).
## The linear predictor is X beta with X = predict(fit, type = "lpmatrix") and beta = fit$coefficients.t, the
## constrained coefficients (exp() of the working ones in the shape-constrained smooths); vcov(fit) = fit$Vp.t is
## their Bayesian covariance by the delta method, conditional on the smoothing parameters (scam has no correction
## for their uncertainty). X vcov X' equals predict(se.fit = TRUE) exactly; the working coefficients and fit$Vp do
## not (they are on another scale). Kmatrix() takes scam fits through the mgcv route (pm_smooth_fit(): the basis
## from lpmatrix, the smooths' terms and random-effect exclusion), the df are mgcv's residual df.
#' @exportS3Method pm_coef scam
pm_coef.scam <- function(model, ...) model$coefficients.t
#' @exportS3Method pm_vcov scam
pm_vcov.scam <- function(model, ...) as.matrix(model$Vp.t)
#' @exportS3Method pm_basis scam
pm_basis.scam <- function(model, newdata, exclude = NULL, ...) {
  pm_need("scam", "'scam' models")
  X <- stats::predict(model, newdata = pm_logicals_back(newdata, model), type = "lpmatrix", exclude = exclude)
  colnames(X) <- names(model$coefficients.t)
  X
}
#' @exportS3Method NULL
pm_model_df.scam <- function(model, ...) model$df.residual

## mgcv-type fits whose basis is the linear predictor matrix of their own predict(): gam (and bam, gamm's $gam) and
## scam. One test for the route of Kmatrix() and the readers of smooth terms.
pm_smooth_fit <- function(model) inherits(model, c("gam", "scam"))
