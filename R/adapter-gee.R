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
