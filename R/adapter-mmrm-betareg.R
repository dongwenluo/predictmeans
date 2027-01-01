## Native adapters for mmrm and betareg (dev/review-classes-2.md, Step C).
##
## mmrm (repeated measures): coefficients, covariance and df come from the fit. Its df method is chosen when the
## model is fitted (mmrm(method = "Satterthwaite", "Kenward-Roger", ...)); for Kenward-Roger vcov() is already the
## adjusted covariance. The df of each row are mmrm::df_1d(); a joint F test takes mmrm::df_md() (df and, for
## Kenward-Roger, its scaled F statistic). Checked against SAS PROC MIXED (test-mmrm-betareg.R).
##
## betareg (proportions): the mean model only; its precision model does not enter the means. Wald z tests, as
## betareg's summary and emmeans (ML fit, no residual variance); the inverse link gives the mean proportion.

#' @exportS3Method pm_coef mmrm
pm_coef.mmrm <- function(model, ...) stats::coef(model, complete = TRUE)
#' @exportS3Method pm_vcov mmrm
pm_vcov.mmrm <- function(model, ...) {
  if (isTRUE(model$pm_unadjusted)) model$vcov <- "Asymptotic"      # (resampling: pm_mm_unadjusted(), R/mmrm-parts.R)
  as.matrix(stats::vcov(model))
}
#' @exportS3Method pm_contrasts mmrm
pm_contrasts.mmrm <- function(model, ...) {
  ctr <- attr(mmrm::component(model, "x_matrix"), "contrasts")
  # mmrm keeps the levels without data: their coefficients are NA and the contrasts have rows no mean can use
  fr <- mmrm::component(model, "full_frame")
  for (f in names(ctr)) if (is.matrix(ctr[[f]]) && !is.null(fr[[f]])) {
    gone <- setdiff(rownames(ctr[[f]]), as.character(fr[[f]]))
    if (length(gone)) {
      stop("Factor '", f, "' of this mmrm fit has levels without data, drop them (droplevels()) and refit: ",
           paste(utils::head(gone, 5), collapse = ", "), if (length(gone) > 5) ", ...", ".", call. = FALSE)
    }
  }
  ctr
}
#' @exportS3Method pm_linkinv mmrm
pm_linkinv.mmrm <- function(model, ...) NULL

## mmrm's df method, as fitted ("Satterthwaite", "Kenward-Roger", "Residual", "Between-Within"), and the label of
## the df with the covariance of the estimates when it is not the model-based one (mmrm(vcov = ): "Kenward-Roger",
## "Kenward-Roger-Linear", "Empirical", ...)
pm_mmrm_method <- function(model) mmrm::component(model, "method")
pm_mmrm_label <- function(model) {
  v <- model$vcov
  paste0(pm_mmrm_method(model), " (mmrm", if (is.character(v) && v != "Asymptotic") paste0(", vcov = \"", v, "\""), ")")
}

## df of each row of L (columns: the estimable coefficients), or with joint = TRUE the df of the joint F test of
## the rows, with mmrm's F statistic (scaled for Kenward-Roger) as attribute "stat"
#' @exportS3Method pm_df mmrm
pm_df.mmrm <- function(model, L, joint = FALSE, ...) {
  pm_need("mmrm", "'mmrm' models")
  L <- rbind(L)
  if (joint) {
    r <- mmrm::df_md(model, L)
    return(structure(as.numeric(r$denom_df), stat = as.numeric(r$f_stat)))
  }
  d <- vapply(seq_len(nrow(L)), function(i) {
    if (all(L[i, ] == 0)) Inf else as.numeric(mmrm::df_1d(model, L[i, ])$df)
  }, numeric(1))
  structure(d, label = pm_mmrm_label(model))
}

## df_method: mmrm's df are those of the fit (also for "residual": mmrm has no df.residual()); a method mmrm offers
## needs a refit, the others are not available. own = TRUE: pm_inference() takes the df from pm_df() for any df_method.
#' @exportS3Method NULL
pm_df_rule.mmrm <- function(model, df_method, kr_info) {
  fitted_as <- pm_mmrm_method(model)
  offered <- c("satterthwaite", "kenward-roger", "residual", "between-within")
  if (df_method != "auto" && tolower(df_method) != tolower(fitted_as)) {
    warning(if (tolower(df_method) %in% offered) {
      paste0("The mmrm fit uses ", fitted_as, " df; for '", df_method, "' refit with mmrm(method = ...).")
    } else {
      paste0("'df_method = \"", df_method, "\"' is not available for mmrm fits; the fit's ", fitted_as, " df are used.")
    }, call. = FALSE)
  }
  list(df_type = NULL, vcov_adj = NULL, own = TRUE)
}

#' @exportS3Method pm_coef betareg
pm_coef.betareg <- function(model, ...) stats::coef(model, model = "mean")
#' @exportS3Method pm_vcov betareg
pm_vcov.betareg <- function(model, ...) as.matrix(stats::vcov(model, model = "mean"))
#' @exportS3Method pm_contrasts betareg
pm_contrasts.betareg <- function(model, ...) model$contrasts$mean
#' @exportS3Method pm_linkinv betareg
pm_linkinv.betareg <- function(model, ...) model$link$mean$linkinv

#' @exportS3Method NULL
pm_df_rule.betareg <- function(model, df_method, kr_info) pm_df_rule_z(model, df_method)
