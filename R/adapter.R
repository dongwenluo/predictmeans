## Model adapter: the few things predictmeans needs to know about a model.
##
## Kmatrix(), predictmeans(), contrastmeans() and covariatemeans() get these
## through the generics below. The default methods work for any model class
## with the usual methods (coef, vcov, terms, df.residual, family); to support
## a class that lacks them, or that needs something special (e.g. per-contrast
## degrees of freedom), write methods for these generics only. See ?pm_coef.
##
## The other features keep their class code in internal generics, one method
## per class (dev/review-classes-2.md, Step A); a new class adds methods there:
##   df rules            pm_df_rule() (R/inference.R), pm_model_df() (R/mymodelparm.R)
##   residual plots      pm_resid_data(), pm_resid_kind() (R/residplot.R), pm_std_resid(),
##                       pm_ranef_list(), pm_re_levels(), pm_fixed_terms(), pm_fit_warnings()
##                       (R/diag-adapter.R)
##   R2_model()          pm_r2_parts() (R/r2-classes.R), pm_r2_mixed_parts() (R/R2_glmm.R)
##   varcomp()           pm_vc_by_class() (R/varcomp.R), pm_vc_boot_parts_fit() (R/vc-test.R)
##   se_ranef()          pm_ranef_cov() (R/ranef-cov.R)
##   permmodels()        pm_perm_raw(), pm_perm_statistic(), pm_perm_check() (R/permmodels.R),
##                       pm_fl_design() (R/perm-fl.R), pm_lmm_parts() (R/perm-fl-refit.R)
##   bootmodels()        pm_boot_fit(), pm_coef_table() (R/boot-parts.R)
##   CookD()             pm_cookd_setup() (R/CookD.R)
##   frequency weights   pm_freq_w() (R/Kmatrix.R)
## Still decided by class in place: anova() (R/anova.R), pm_check(), and some
## option checks of pm_setup() and pm_model_info().

#' Supporting a New Model Class
#'
#' @description
#' \code{\link{Kmatrix}}, \code{\link{predictmeans}}, \code{\link{contrastmeans}} and \code{\link{covariatemeans}} get
#' everything they need from a model through these seven generics. Their default methods work for any model class with
#' the usual methods (\code{coef}, \code{vcov}, \code{terms}, \code{df.residual}, \code{family}), so many classes need
#' no extra code. For a class that lacks one of these, or needs something special, write a method for the
#' corresponding generic only; nothing inside predictmeans needs to change.
#' @details
#' \describe{
#'   \item{\code{pm_coef(model)}}{Named fixed-effect estimates, with \code{NA} for aliased coefficients.
#'   Default: \code{coef(model)}; methods for \code{lme}, \code{merMod} and \code{glmmTMB} return the fixed effects.}
#'   \item{\code{pm_vcov(model)}}{Covariance matrix of the non-aliased estimates. Default: \code{vcov(model)}.}
#'   \item{\code{pm_basis(model, newdata, ...)}}{Design matrix of the fixed effects for \code{newdata}, with columns
#'   named as in \code{pm_coef(model)}: the columns are matched to the coefficients by name, and a coefficient
#'   without a column stops with a message (a column for an aliased coefficient may be there or not). Default:
#'   \code{model.matrix()} of the model's terms (with their stored
#'   \code{predvars}, so \code{poly()}, \code{ns()}, \code{scale()} etc. use the fitted basis), contrasts and factor
#'   levels. The \code{gam} method uses the linear predictor matrix of package \pkg{mgcv}.}
#'   \item{\code{pm_data(model)}}{The data used to fit the model. The default method (see \code{\link{pm_data}})
#'   finds them from the \code{data} argument of the call, \code{getData()} or the model frame; \code{Kmatrix()} uses
#'   a \code{pm_data()} method only when the class has its own.}
#'   \item{\code{pm_df(model, L)}}{Denominator degrees of freedom for each row of \code{L}, or \code{NULL} (the
#'   default) to use the model's single residual df: \code{df.residual(model)}, or \code{Inf} (normal-based) when
#'   there is none. Kenward-Roger df for \code{lmer} and the rules of \pkg{nlme} for \code{lme} are built in.}
#'   \item{\code{pm_linkinv(model)}}{Inverse link function used to back-transform the means, or \code{NULL} for
#'   none. Default: the inverse link of \code{family(model)} unless it is the identity.}
#'   \item{\code{pm_contrasts(model)}}{The contrasts of the factors used in the fit, as for the
#'   \code{contrasts.arg} argument of \code{model.matrix()}. Default: \code{model$contrasts}, else those of
#'   \code{model.matrix(model)}; a method is only needed for a class that has neither.}
#' }
#' The model also needs a \code{terms()} method for its fixed effects (used to find the variables in the model), and
#' its call (\code{getCall()}) or a \code{pm_data()} method so that the data can be found.
#' @usage
#' pm_coef(model, ...)
#' pm_vcov(model, ...)
#' pm_basis(model, newdata, ...)
#' pm_df(model, L, ...)
#' pm_linkinv(model, ...)
#' pm_contrasts(model, ...)
#' @section What a new class gets:
#' \describe{
#'   \item{Means, pairs and contrasts}{\code{predictmeans()}, \code{contrastmeans()}, \code{pm_joint()},
#'   \code{pm_slopes()}, \code{Kmatrix()} need \code{coef()} (or \code{pm_coef()}), \code{vcov()} (or
#'   \code{pm_vcov()}) and \code{terms()}, plus the data (found from the call, or a \code{pm_data()} method).
#'   The columns of \code{pm_basis()} are matched to the coefficients by name.}
#'   \item{Residual plots}{\code{residplot()} and \code{pm_check()} also need \code{fitted()} and
#'   \code{residuals()} methods (residuals divided by their SD); without them they stop and say so.}
#'   \item{The rest}{\code{anova()}, \code{CookD()}, \code{R2_model()}, \code{varcomp()}, \code{se_ranef()},
#'   \code{permmodels()} and \code{bootmodels()} have their own code for the classes they list, and stop with
#'   that list for any other class. For package developers: most of that code is held in internal generics, one
#'   method per class (\code{pm_vc_by_class()}, \code{pm_r2_parts()}, \code{pm_resid_data()}, ...; not exported), so
#'   a new class is added there in the package's own code; \code{anova()}, \code{pm_check()} and some option checks
#'   still decide by class directly.}
#' }
#' @section Classes without an adapter (emmeans, marginaleffects):
#' \code{mmrm} (df from the fit: \code{mmrm::df_1d()}, \code{df_md()}), \code{betareg} (the mean model, z
#' tests) and the survival models \code{survival::coxph} (with strata, \code{cluster =} and \code{frailty()}),
#' \code{coxme::coxme} and \code{survival::survreg} (z tests; checked against SAS PHREG and LIFEREG) have adapters
#' in predictmeans; \code{MASS::glm.nb} works as a \code{glm}. For a class that predictmeans
#' has no code for and that has no methods for these generics, the means functions take the linear basis from
#' another package, chosen once in this order:
#' \enumerate{
#'   \item \pkg{emmeans}, when it supports the class (\code{emm_basis()}; for example \code{rq}, \code{gee},
#'   \code{geeglm}): its design rows for predictmeans' own grid, coefficients, covariance, df of each
#'   mean and contrast, and link. A basis that is not linear in the coefficients (emmeans'
#'   response-scale modes, e.g. of \code{zeroinfl}), a multivariate basis (\code{rq} with several \code{tau}) and
#'   fits summarised by posterior draws (\code{brmsfit}, \code{MCMCglmm}) stop with a message. A joint F test takes
#'   the class's df for several rows when emmeans has them, else the smallest df.
#'   \item the default methods above, when \code{coef()} and \code{vcov()} agree in size (as before).
#'   \item \pkg{marginaleffects}: the basis is the derivative of its link-scale predictions with respect to the
#'   coefficients, used only when those predictions are exactly linear in them (checked on every grid; an offset
#'   or a non-linear predictor stops); df as for any class without its own (\code{df.residual()}, else normal).
#' }
#' Grid, weights, empty cells, pairs, adjustments and plots are predictmeans' own, so the means equal those of
#' emmeans for the same grid and weights; an offset is left out (0), as for every class, where emmeans adds its mean.
#' The back-transformed values are named by emmeans' scale (e.g. \code{"hazard"}) or as the inverse link of the
#' class's linear predictor, never as a mean or median, and \code{bias_adjust} needs \code{sigma}. The result says
#' where the basis came from (\code{settings$source}, advice \code{foreign_basis}); \code{df_method = "residual"}
#' replaces emmeans' df. Permutation, bootstrap, \code{varcomp()} and the other functions of the section above
#' still need code for the class.
#' @param model A fitted model.
#' @param newdata A data frame of predictor values (the reference grid).
#' @param L A matrix of linear functions of the coefficients, one row per contrast or mean.
#' @param \dots Further arguments. Kmatrix() passes \code{terms}, \code{contrasts} and \code{xlev} to
#'   \code{pm_basis()}, and \code{exclude} for \code{gam} models.
#' @return
#' As described in Details.
#' @seealso \code{\link{Kmatrix}}, \code{\link{pm_data}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#'   library(predictmeans)
#'   # A made-up model class that wraps lm() and has only four methods. (Methods are
#'   # found where predictmeans looks for them: in a package's namespace or, as
#'   # here, in the global environment; registerS3method() also works.)
#'   fit_mymodel <- function(formula, data) {
#'     structure(list(fit = lm(formula, data), call = match.call()), class = "mymodel")
#'   }
#'   registerS3method("coef", "mymodel", function(object, ...) coef(object$fit))
#'   registerS3method("vcov", "mymodel", function(object, ...) vcov(object$fit))
#'   registerS3method("terms", "mymodel", function(x, ...) terms(x$fit))
#'   registerS3method("df.residual", "mymodel", function(object, ...) object$fit$df.residual)
#'
#'   Oats <- as.data.frame(nlme::Oats)
#'   Oats$nitro <- factor(Oats$nitro)
#'   m <- fit_mymodel(yield ~ Block + nitro*Variety, data = Oats)
#'   predictmeans(m, "nitro")$means
#'
#'   # Degrees of freedom of its own, e.g. normal-based:
#'   registerS3method("pm_df", "mymodel", function(model, L, ...) rep(Inf, nrow(L)))
#'   predictmeans(m, "nitro")$means
#' @name pm_coef
#' @aliases pm_vcov pm_basis pm_df pm_linkinv pm_contrasts
NULL

## Fixed-effect estimates (named; NA for aliased coefficients).
#' @export
pm_coef <- function(model, ...) UseMethod("pm_coef")
#' @exportS3Method pm_coef default
pm_coef.default <- function(model, ...) stats::coef(model)
#' @exportS3Method pm_coef lm
pm_coef.lm <- function(model, ...) {
  # lm, glm, aov: the stored estimates keep the aliased ones as NA (coef() of an
  # aov fit leaves them out); a multivariate lm has a matrix, left to coef()
  b <- model$coefficients
  if (is.numeric(b) && !is.matrix(b)) b else stats::coef(model)
}
#' @exportS3Method pm_coef lme
pm_coef.lme <- function(model, ...) nlme::fixef(model)
#' @exportS3Method pm_coef merMod
pm_coef.merMod <- function(model, ...) {
  pm_mer_finite(model)
  lme4::fixef(model)
}
#' @exportS3Method pm_coef glmmTMB
pm_coef.glmmTMB <- function(model, ...) {
  pm_need_tmb()
  if (inherits(model, "pm_tmb_ord")) return(pm_ord_latent(model)$coef)             # (ordinal(): R/ordinal-engines.R)
  glmmTMB::fixef(model)$cond
}

## Covariance matrix of the (non-aliased) fixed-effect estimates.
#' @export
pm_vcov <- function(model, ...) UseMethod("pm_vcov")
#' @exportS3Method pm_vcov default
pm_vcov.default <- function(model, ...) as.matrix(stats::vcov(model))
#' @exportS3Method pm_vcov merMod
pm_vcov.merMod <- function(model, ...) {
  own <- pm_glmer_info(model)                               # (raw years, large units: R/glmm-vcov.R)
  if (is.null(own)) as.matrix(stats::vcov(model)) else own$vcov
}
#' @exportS3Method pm_vcov glmmTMB
pm_vcov.glmmTMB <- function(model, ...) {
  pm_need_tmb()
  if (inherits(model, "pm_tmb_ord")) return(pm_ord_latent(model)$vcov)
  V <- as.matrix(stats::vcov(model)$cond)
  if (!isTRUE(pm_tmb_disp_limit(model)$reached)) return(V)
  Vf <- pm_tmb_vcov_full(model)[seq_len(nrow(V)), seq_len(nrow(V)), drop = FALSE]
  if (identical(rownames(Vf), rownames(V))) Vf else V
}

## The dispersion parameter of a glmmTMB family that ends in a simpler one (no overdispersion): NULL when the family has
## no such limit or a dispersion model; else its log value, the family and whether the fit has reached the limit (over
## boundary_est, R/advice.R). Used by pm_tmb_vcov_full() and the advice (R/fit-health.R).
pm_tmb_disp_limit <- function(model) {
  fam <- pm_health_family(model)
  est <- glmmTMB::fixef(model)$disp
  if (is.na(fam) || length(est) != 1 || !is.finite(est)) return(NULL)
  base <- sub("^truncated_", "", fam)
  if (!base %in% c("nbinom1", "nbinom2", "betabinomial")) return(NULL)
  sign <- if (base == "nbinom1") -1 else 1                    # (nbinom1: variance mu (1 + phi), phi to 0)
  list(est = est[[1]], family = fam, reached = sign * est[[1]] > pm_advice_limits$boundary_est)
}

## vcov(model, full = TRUE) of a glmmTMB fit; with a dispersion parameter at its limit, the other parameters given it.
## The likelihood is flat in it there, so its second derivatives are rounding error, which its inverse carried into the
## SEs of the fixed effects (up to 22% too large in simulated data without overdispersion). Given it, they are those of
## the poisson or binomial fit.
pm_tmb_vcov_full <- function(model) {
  V <- as.matrix(stats::vcov(model, full = TRUE))
  k <- which(startsWith(rownames(V), "disp~"))
  if (!isTRUE(pm_tmb_disp_limit(model)$reached) || length(k) != 1 || !is.finite(V[k, k]) || V[k, k] == 0) return(V)
  out <- V - tcrossprod(V[, k]) / V[k, k]
  out[k, ] <- out[, k] <- 0
  out[k, k] <- V[k, k]
  out
}

## Design matrix of the fixed effects for new data, with one column per
## coefficient (named as in pm_coef()). Kmatrix() passes the model's terms
## (with 'predvars', so poly(), ns() etc. use the fitted basis), contrasts and
## factor levels.
#' @export
pm_basis <- function(model, newdata, ...) UseMethod("pm_basis")
#' @exportS3Method pm_basis default
pm_basis.default <- function(model, newdata, terms = NULL, contrasts = NULL, xlev = NULL, ...) {
  if (is.null(terms)) terms <- stats::delete.response(stats::terms(model))
  m <- tryCatch(stats::model.frame(terms, newdata, na.action = stats::na.pass, xlev = xlev),
                error = function(e) pm_grid_stop(e, terms, newdata, xlev))
  stats::model.matrix(terms, m, contrasts.arg = pm_contrasts_in(contrasts, m))
}
## The stored contrasts of the variables of a model frame: lme keeps those of the random factors too, which
## model.matrix() would ignore with a warning each. NULL when none.
pm_contrasts_in <- function(contrasts, frame) {
  contrasts <- contrasts[names(contrasts) %in% names(frame)]
  if (length(contrasts)) contrasts
}
#' @exportS3Method pm_basis gam
pm_basis.gam <- function(model, newdata, exclude = NULL, lp = pm_gam_lp(model), ...) {
  pm_need("mgcv", "'gam' models")
  newdata <- pm_logicals_back(newdata, model)
  X <- tryCatch(mgcv::predict.gam(model, newdata = newdata, type = "lpmatrix", exclude = exclude),
                error = function(e) pm_grid_stop(e, stats::delete.response(model$terms), newdata, model$xlevels))
  # several linear predictors (gaulss, gammals, twlss, ziplss, ...): lpmatrix has the columns of all of them; the
  # means are those of one (the first, the location, unless mean_type = "lp2", ... chose another: pm_gam_lp()), so
  # the others' columns are 0 (before: added in, silently wrong). lp = NULL: all of them (ziplss overall means)
  lpi <- attr(X, "lpi")
  if (length(lpi) > 1 && !is.null(lp)) X[, setdiff(seq_len(ncol(X)), lpi[[lp]])] <- 0
  X
}

## Is a variable a factor in a model? A logical is one: its two values are two levels, in the means and in the tests.
pm_is_factor <- function(x) is.factor(x) || is.character(x) || is.logical(x)

## The grid holds a logical as a factor; mgcv's predict() takes it only as it was in the fit.
pm_logicals_back <- function(newdata, model) {
  cls <- attr(model$terms, "dataClasses")
  for (v in intersect(names(cls)[cls == "logical"], names(newdata))) {
    if (is.factor(newdata[[v]])) newdata[[v]] <- as.logical(as.character(newdata[[v]]))
  }
  newdata
}

## The linear predictor whose means are given for a gam with several (1 unless predictmeans(mean_type = "lp2",
## ...) set another, pm_gam_set_lp()).
## The parametric (unpenalised) coefficients of a gam, and those mgcv set to 0 because the data do not identify them
## (?mgcv::gam: "parameters that are not identifiable are set to zero"; their variance is 0). Only these columns
## can be aliased: penalised smooth columns are identified by their penalty. For the estimability check of
## Kmatrix() (outside review 2026-12-21: a level aliased with a covariate gave a wrong mean marked estimable).
pm_gam_parametric <- function(model) {
  cn <- names(model$coefficients)
  sm <- unlist(lapply(model$smooth, function(s) seq(s$first.para, s$last.para)))
  cn[setdiff(seq_along(cn), sm)]
}
pm_gam_dropped <- function(model) {
  par <- pm_gam_parametric(model)
  par[diag(as.matrix(model$Vp))[match(par, names(model$coefficients))] == 0 & model$coefficients[par] == 0]
}
## Some coefficients not identified by the data: mgcv's rank below the number of coefficients, or a zeroed one.
pm_gam_rank_deficient <- function(model) {
  isTRUE(model$rank < length(model$coefficients)) || length(pm_gam_dropped(model)) > 0
}

pm_gam_lp <- function(model) {
  lp <- attr(model, "pm_lp")
  if (is.null(lp)) 1L else lp
}

## mean_type = "lp2", "lp3", ...: the number k, checked against the fit (a gam with at least k linear predictors);
## returns the model tagged with it. Other mean_types: the model unchanged. One place for every front end.
pm_gam_set_lp <- function(model, mean_type) {
  if (!is.character(mean_type) || !grepl("^lp[0-9]+$", mean_type)) return(model)
  k <- as.integer(sub("^lp", "", mean_type))
  nlp <- if (inherits(model, "gam") && !is.null(model$family$nlp)) model$family$nlp else 1L
  if (nlp < 2) {
    stop("mean_type = \"", mean_type, "\" is for mgcv gam fits with several linear predictors (gaulss, gammals, ",
         "twlss, ziplss, shash, ...); this model has one.", call. = FALSE)
  }
  if (k < 1 || k > nlp) {
    stop("mean_type = \"", mean_type, "\": the '", model$family$family, "' fit has ", nlp, " linear predictors ",
         "(\"lp1\" to \"lp", nlp, "\").", call. = FALSE)
  }
  attr(model, "pm_lp") <- k
  model
}

## mean_type of the front ends that only pick a linear predictor (contrastmeans(), pm_slopes(), pm_joint()): NULL
## (the first) or "lp<k>"; any other value stops. Returns the model, tagged by pm_gam_set_lp().
pm_lp_arg <- function(model, mean_type, fun) {
  if (is.null(mean_type)) return(model)
  if (!is.character(mean_type) || length(mean_type) != 1 || !grepl("^lp[0-9]+$", mean_type)) {
    stop("In ", fun, "() 'mean_type' only picks a linear predictor of an mgcv gam with several (\"lp2\", \"lp3\", ",
         "...); other mean types are for predictmeans() and covariatemeans().", call. = FALSE)
  }
  pm_gam_set_lp(model, mean_type)
}

## The data the model was fitted to: pm_data() (R/pm-data.R) is the generic;
## Kmatrix() asks it only when the model's class has its own method (an
## adapter for a new class), else it finds the data itself (refgrid.R).
pm_data_has_method <- function(model) {
  any(vapply(class(model), function(cl) !is.null(utils::getS3method("pm_data", cl, optional = TRUE)), logical(1)))
}

## Denominator degrees of freedom for each row of the contrast matrix L, or
## NULL to use the model's single residual df (the default). Kenward-Roger for
## lmer and the nlme rules for lme are handled inside predictmeans.
#' @export
pm_df <- function(model, L, ...) UseMethod("pm_df")
#' @exportS3Method pm_df default
pm_df.default <- function(model, L, ...) NULL

## Inverse link for back-transforming the means, or NULL for none.
#' @export
pm_linkinv <- function(model, ...) UseMethod("pm_linkinv")
#' @exportS3Method pm_linkinv default
pm_linkinv.default <- function(model, ...) {
  fam <- tryCatch(stats::family(model), error = function(e) NULL)
  if (!inherits(fam, "family") || is.null(fam$linkinv) || identical(fam$link, "identity")) return(NULL)
  fam$linkinv
}
#' @exportS3Method pm_linkinv lm
pm_linkinv.lm <- function(model, ...) NULL
#' @exportS3Method pm_linkinv glm
pm_linkinv.glm <- function(model, ...) model$family$linkinv
#' @exportS3Method pm_linkinv glmerMod
pm_linkinv.glmerMod <- function(model, ...) slot(model, "resp")$family$linkinv
#' @exportS3Method pm_linkinv glmmTMB
pm_linkinv.glmmTMB <- function(model, ...) {
  pm_need_tmb()
  if (inherits(model, "pm_tmb_ord")) return(NULL)                                  # (latent means)
  model$modelInfo$family$linkinv
}
## gam with several linear predictors: the inverse link of the first, only where its scale is known and checked
## against predict.gam(type = "response"): twlss and gammals, whose first predictor is the log mean (gammals
## reports an "identity" link for it). ziplss: none (its first predictor is the log Poisson parameter; the mean of
## the response is mean_type = "overall"). Others: none (gaulss, shash: identity).
#' @exportS3Method pm_linkinv gam
pm_linkinv.gam <- function(model, ...) {
  fam <- model$family
  if (!isTRUE(fam$nlp > 1)) return(NextMethod())
  # (other predictors than the first: on their own scale, not back-transformed)
  if (pm_gam_lp(model) == 1L && fam$family %in% c("twlss", "gammals")) exp else NULL
}

## The inverse link when it is not the identity (the means are then
## back-transformed with it), else NULL. With an identity link, e.g. a
## gaussian glm or glmmTMB of log(y), the user's 'trans' is used.
pm_link_trans <- function(model) {
  f <- pm_linkinv(model)
  if (is.null(f)) return(NULL)
  x <- c(-2, -0.5, 0, 0.5, 2)
  y <- tryCatch(suppressWarnings(as.numeric(f(x))), error = function(e) NULL)
  if (isTRUE(all.equal(y, x))) return(NULL)
  fam <- pm_means_family(model)
  pm_link_attr(f, if (is.list(fam)) fam$link)     # (domain and pole of a sqrt or inverse link, R/back-transform.R)
}

## Contrasts used to build the model matrix: the stored ones where the model
## keeps them (no model matrix is rebuilt), else those of model.matrix().
#' @export
pm_contrasts <- function(model, ...) UseMethod("pm_contrasts")
#' @exportS3Method pm_contrasts default
pm_contrasts.default <- function(model, ...) {
  # the stored ones first: model.matrix() of a class without its own method (polr) takes the options("contrasts") of now
  ctr <- tryCatch(model$contrasts, error = function(e) NULL)
  if (!is.list(ctr) || is.null(names(ctr))) {
    ctr <- tryCatch(attr(stats::model.matrix(model), "contrasts"), error = function(e) NULL)
  }
  ctr
}
#' @exportS3Method pm_contrasts lme
pm_contrasts.lme <- function(model, ...) model$contrasts
#' @exportS3Method pm_contrasts gls
pm_contrasts.gls <- function(model, ...) model$contrasts
#' @exportS3Method pm_contrasts lm
pm_contrasts.lm <- function(model, ...) model$contrasts

## The model as fitted by its engine: a semireg() / semireg_tmb() fit holds its
## lme4 or glmmTMB model in $semer; any other model is its own fit.
pm_fit <- function(model) if (inherits(model, "semireg")) model$semer else model

## The model the means functions work on: an aov fit with Error() strata is
## analysed through its carrier (the fixed part as an lm, holding the strata;
## R/aovlist.R); a class predictmeans has no adapter for through emmeans or
## marginaleffects (R/foreign.R); any other model as it is.
pm_means_model <- function(model) {
  pm_check_model(model)
  model <- pm_unsupported_stop(model, means = TRUE)        # gss, SpATS, fields; scam passes (R/foreign.R)
  if (inherits(model, "aovlist")) {
    if (any(vapply(model, inherits, logical(1), "mlm"))) {
      stop("aov fits with Error() strata and several responses, cbind(), are not supported: fit each response on its ",
           "own.", call. = FALSE)
    }
    return(pm_aov_carrier(model))
  }
  if (inherits(model, pm_bayes_classes)) return(pm_bayes_wrap(model))          # (R/bayes-fits.R)
  if (pm_mv_is(model)) return(pm_mv_model(model))          # several responses, VGAM's means (R/multi-response.R)
  pm_foreign(model)
}

## Names of the columns of the fixed-effects design, in its order: the names
## of pm_coef(). (glmmTMB: the columns of its model matrix; with a
## rank-deficient fit, fixef() also lists the dropped columns, as NA;
## pm_K_cols() matches the columns to the coefficients by name.)
pm_coef_names <- function(model, coef_vals = pm_coef(model)) {
  if (inherits(model, "glmmTMB")) return(colnames(stats::model.matrix(model)))
  names(coef_vals)
}

## Residual degrees of freedom of a model class predictmeans has no rule for:
## df.residual() when it gives a positive number, else Inf (normal-based).
pm_residual_df <- function(model) {
  rd <- tryCatch(stats::df.residual(model), error = function(e) NULL)
  if (is.numeric(rd) && length(rd) == 1 && is.finite(rd) && rd > 0) rd else Inf
}
