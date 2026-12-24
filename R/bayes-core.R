## Bayesian fits (dev/review-bayes.md, steps D1-D5): means, pairs and contrasts from posterior draws.
##
## The reference grid and the K matrix do not change: a mean is K beta. The fit gives S draws of beta (an S x p
## matrix, pm_draws()); every quantity is computed per draw and summarised:
##   estimate     the posterior median (invariant under the back-transformation: the median of h(K beta) is
##                h of the median for monotone h; with an even number of draws the median averages the two middle
##                draws, so the two differ in the last digits)
##   posterior.sd the posterior SD (never called std.error: it is not a frequentist SE)
##   conf.low/.high  the equal-tailed credible interval at conf_level (quantiles of the draws, type 7, as
##                bayestestR::eti())
##   pd           the probability of direction, max(P(d > 0), P(d < 0)) (bayestestR::p_direction()); no p-value
## There are no df: the posterior carries the uncertainty of the variance parameters. pm_inference() returns the
## posterior mean and covariance of the draws (exact for the posterior mean and SD of any linear function), so the
## K matrix checks run as for any fit; the tables are made here, in one place (pm_bayes_summary()).
## The decisions of the maintainer's note (section 5): median + equal-tailed interval; pd, no p-value; letters only
## from simultaneous intervals (adj given); brms and rstanarm in Suggests.

#' Posterior Draws of the Coefficients of a Bayesian Fit
#'
#' @description
#' The adapter generic for Bayesian model classes (see \code{\link{pm_coef}}): an S x p matrix of posterior draws of
#' the fixed-effect coefficients, columns named as \code{pm_coef()} names them, or \code{NULL} for a fit that has
#' none. A class whose \code{pm_draws()} gives draws is analysed by the draws in \code{\link{predictmeans}} and the
#' other front ends: posterior medians, posterior SDs, equal-tailed credible intervals and the probability of
#' direction, with no df and no p-values.
#'
#' brms (\code{brmsfit}), rstanarm (\code{stanreg}) and \code{MCMCglmm} fits have their own methods. For another
#' Bayesian class write a \code{pm_draws()} method, with \code{pm_coef()} (the posterior means), \code{pm_vcov()} and
#' \code{pm_basis()}.
#'
#' @section What each function gives:
#' \describe{
#'   \item{\code{predictmeans()}, \code{contrastmeans()}, \code{pm_slopes()}}{Means, pairs, contrasts and slopes from
#'     the
#'     draws; the inverse link (or \code{trans}) of each draw; \code{bias_adjust = TRUE}: the mean over the random
#'     effects of each draw; with \code{adj}, simultaneous bands (Besag et al. 1995) and letters; \code{equivalence}:
#'     the posterior probability within the margins (\code{p.rope}).}
#'   \item{\code{covariatemeans()}}{Curves, and with \code{contr} the difference of two curves, with a simultaneous band
#'     over the covariate for \code{band = "simultaneous"}.}
#'   \item{\code{pm_joint()}, \code{contrastmeans(joint = TRUE)}}{In place of the F test, the posterior region through 0
#'     of several contrasts: \code{d2}, the Mahalanobis distance of 0 from the posterior, and \code{p.contour} =
#'     (b + 1) / (S + 1), b of the S draws at least as far from the posterior mean (Box and Tiao's contour
#'     probability).}
#'   \item{\code{varcomp()}, \code{R2_model()}}{The variance components; Nakagawa's R2 of each draw (gaussian and
#'     binomial families; gaussian MCMCglmm fits).}
#'   \item{\code{pm_check()}, \code{residplot()}, \code{autoplot()}}{Rhat, effective sample sizes and divergent
#'     transitions; trace and density of each coefficient by chain; means, pairs and the posterior of each
#'     (\code{type = "draws"}).}
#'   \item{\code{survmeans()}}{Survival curves and medians of brms survival fits.}
#' }
#' Random intercepts and slopes enter \code{bias_adjust}, \code{R2_model()} and \code{survmeans(marginal = TRUE)} by the
#' variance at a row, z' Sigma z for each draw (z the row's values of the random-effect terms); a random slope whose
#' variable is not a column of the fixed-effect design stops (its value at the means is not known).
#' @section brms families:
#' \describe{
#'   \item{One mean}{gaussian, student, skew_normal, binomial, bernoulli, beta_binomial, poisson, negbinomial,
#'     geometric,
#'     gamma, inverse.gaussian, beta.}
#'   \item{Survival, with \code{cens()}}{\code{weibull()}, \code{exponential()} and \code{lognormal()}: time ratios,
#'     hazard ratios exp(-k d) per draw (Weibull, exponential), and curves and medians of a typical cluster or averaged
#'     over the random effects (\code{marginal = TRUE}). \code{cox()}: hazard ratios per draw (means relative to the
#'     data's average linear predictor, as for \code{coxph()}), and survival curves from its spline baseline hazard (NA
#'     beyond the spline's range).}
#'   \item{Zero-inflated and hurdle}{Zero-inflated poisson, negbinomial, binomial and beta; hurdle poisson, negbinomial,
#'     lognormal and gamma. The mean of the count (or non-zero) part, and with \code{mean_type = "overall"} the overall
#'     mean per draw ((1 - zi) mu; (1 - hu) E(y | y > 0); per trial for \code{zero_inflated_binomial}) at each cell,
#'     averaged over the cells on the response scale, and the pairs as ratios of overall means (pd, bands and letters on
#'     their log). A zi or hu modelled by predictors enters each cell (its variables not in the mean: over their levels,
#'     equally), and \code{bias_adjust = TRUE} integrates over the random effects of mu and of zi / hu (not when the two
#'     are correlated).}
#'   \item{Ordinal}{\code{cumulative()}, \code{sratio()}, \code{cratio()} and \code{acat()} (logit): latent means
#'     x'b - mean(thresholds) (cumulative logit: odds ratios of a higher class), and with \code{mean_type = "prob"} or
#'     \code{"mean_class"} the class probabilities or the mean class per draw, each cell's probabilities averaged over
#'     the cells of the mean (as \code{posterior_epred()} averaged over the other factors, and as for \code{clm} fits).}
#'   \item{Categorical}{Class probabilities as for \code{nnet::multinom} fits: the class a factor of the means,
#'     \code{mean_type = "prob"}, \code{"prob_diff"} or \code{"link"}; random effects at zero, or with
#'     \code{bias_adjust = TRUE} averaged over them for up to 4 classes.}
#'   \item{\code{mixture()}}{The overall mean sum_k theta_k E_k by default; with \code{mean_type = "conditional"} the
#'     mean
#'     of each component, only for ordered components; fixed mixing proportions.}
#' }
#' A modelled \code{sigma} or \code{shape} leaves the means of \code{mu} as they are, but survival curves and hazard
#' ratios need one shape or sigma for all rows.
#' @section MCMCglmm fits:
#' The fit keeps no data: give them (\code{predictmeans(fit, ..., data = d)}) or store them once
#' (\code{fit$data <- d}). Families gaussian, poisson, categorical (two classes) and ordinal; random intercepts and
#' \code{us()} / \code{idh()} structures.
#' \itemize{
#'   \item poisson and categorical: the means are at \code{units} (the additive overdispersion) = 0, a typical
#'     observation; \code{bias_adjust = TRUE} averages over \code{units} and the random effects (the mean).
#'   \item ordinal (the \code{units} variance fixed in the prior): latent means on the standard probit scale; class
#'     probabilities of an observation, on the latent sd sqrt(1 + units), and with \code{bias_adjust = TRUE} also over
#'     the random effects.
#' }
#' @section What is not done:
#' These stop with a message:
#' \itemize{
#'   \item Tests that need a sampling distribution: \code{df_term()}, \code{permmodels()}, \code{permlmer()},
#'     \code{bootmodels()}, \code{permlist}, \code{varcomp(test = TRUE)}, the test of equal curves of
#'     \code{covariatemeans(contr = )}; and \code{CookD()}, \code{se_ranef()}, \code{heritability()},
#'     \code{residvariogram()}, \code{semipred()}.
#'   \item brms: other families than those above (e.g. zero-one-inflated); ordinal models with a modelled disc or
#'     thresholds that are not flexible; multivariate and non-linear formulas; smooths, Gaussian processes, \code{mo()},
#'     \code{me()}, \code{mi()}, category-specific and autocorrelation terms, offsets.
#'   \item rstanarm: models other than \code{stan_glm()}, \code{stan_glmer()}, \code{stan_lmer()}, \code{stan_lm()},
#'     \code{stan_glm.nb()}, \code{stan_glmer.nb()} and \code{stan_aov()}.
#'   \item MCMCglmm: other families, several responses, other random structures.
#'   \item Model checks of the data (posterior predictive checks): use \code{pp_check()} of brms or rstanarm.
#' }
#' @section Accuracy and checks:
#' The summaries are exact for the draws: medians and quantiles of the draws of each quantity (type 7, as
#' \code{bayestestR::eti()}); with an even number of draws the median averages two draws, so the median of a
#' back-transformed quantity and the back-transformation of the median differ in the last digits. Their Monte Carlo
#' error is that of the draws: the advice says when the draws have not converged (Rhat above 1.01, bulk or tail
#' effective sample size below 400) or are too few for the limits (fewer than 1,000).
#'
#' They are checked (the \code{test-bayes} files of
#' \href{https://github.com/dongwenluo/predictmeans/tree/main/tests/testthat}{\code{tests/testthat}}) against
#' \itemize{
#'   \item emmeans' draws, bayestestR, brms' \code{VarCorr()} and \code{posterior_epred()} (overall means of
#'     zero-inflated and hurdle models and class probabilities of ordinal ones, averaged over the other factors) and
#'     \code{integrate()};
#'   \item \code{performance::r2_nakagawa()} of a glmmTMB fit held at each draw's parameter values (gaussian with random
#'     slopes, Bernoulli); for an aggregated binomial response (\code{cbind()}) performance uses another
#'     observation-level variance, where predictmeans uses the latent pi^2/3;
#'   \item for survival, the closed forms per draw, \code{survreg()} within 5\% with flat priors, and SAS's own Bayesian
#'     fits of the same data (LIFEREG and PHREG with a BAYES statement, PROC MCMC with a random institution effect;
#'     \href{https://github.com/dongwenluo/predictmeans/blob/main/dev/sas/survival-bayes.sas}{\code{dev/sas/survival-bayes.sas}}):
#'     time ratios within 0.5\%, hazard ratios within 1.1\%, survival probabilities and medians of the frailty model
#'     within 4.5\% (different samplers and priors). On SAS's own draws predictmeans' survival formulas reproduce SAS's
#'     time ratios, hazard ratios, S(t), marginal S(t) and medians to SAS's printed digits.
#' }
#' @references Besag, J., Green, P., Higdon, D. and Mengersen, K. (1995). Bayesian computation and stochastic
#'   systems. \emph{Statistical Science}, 10, 3-41.
#' @param model A fitted model.
#' @param ... Not used.
#' @return A numeric matrix (draws in rows, coefficients in columns), or \code{NULL}.
#' @seealso \code{\link{predictmeans}}, \code{\link{survmeans}}, \code{\link{pm_coef}} (a new model class)
#' @examples
#' \donttest{
#' if (requireNamespace("rstanarm", quietly = TRUE) && requireNamespace("emmeans", quietly = TRUE)) {
#'   fit <- rstanarm::stan_glm(weight ~ group, data = PlantGrowth, chains = 1, iter = 1000,
#'                             refresh = 0, seed = 1)
#'   dim(pm_draws(fit))
#'   predictmeans(fit, "group", adj = "none")
#' }
#' }
#' @export
pm_draws <- function(model, ...) UseMethod("pm_draws")
#' @rdname pm_draws
#' @export
pm_draws.default <- function(model, ...) NULL
#' @rdname pm_draws
#' @export
pm_draws.pm_foreign <- function(model, ...) attr(model, "pm_foreign")$draws

## TRUE for a fit analysed by its posterior draws
pm_is_bayes <- function(model) !is.null(pm_draws(model))

## The posterior branch of pm_inference(): the posterior mean and covariance of the draws, no df. Options that
## belong to frequentist inference are refused or ignored here, once.
pm_inference_posterior <- function(model, draws, df_method = "auto", vcov = NULL, permlist = NULL) {
  if (!is.null(permlist)) {
    stop("Permutation tests do not apply to a Bayesian fit: its comparisons are summaries of the posterior draws.",
         call. = FALSE)
  }
  if (!is.null(vcov)) warning("'vcov' does not apply to a Bayesian fit (the draws are used); ignored.", call. = FALSE)
  if (!identical(df_method, "auto")) {
    warning("'df_method' does not apply to a Bayesian fit (no df: the draws are used); ignored.", call. = FALSE)
  }
  b <- colMeans(draws)
  mp <- structure(list(coef = b, vcov = stats::cov(draws), df = Inf, estimable = rep(TRUE, length(b))),
                  class = "mymodelparm")
  structure(list(mp = mp, df_type = "posterior", vcov_adj = NULL, vcov_adjust = FALSE, vcov_label = NULL,
                 per_row = FALSE, label = "none (posterior draws)",
                 df = function(L, terms = NULL) rep(Inf, nrow(rbind(L))),
                 ftest = function(...) stop("Joint F tests do not apply to a Bayesian fit; pm_joint() gives the posterior region through 0 instead; compare its means with ",
                                            "predictmeans() or contrastmeans().", call. = FALSE),
                 draws = draws),
            class = "pm_inference")
}

## A function that is not yet available for Bayesian fits stops here, with what to use instead
pm_bayes_refuse <- function(model, what) {
  pm_class_ns(model)                              # (a glmmTMB fit: glmmTMB loaded, R/refgrid.R)
  if (inherits(model, pm_bayes_classes) || pm_is_bayes(model)) {
    stop(what, " is not available for Bayesian fits (", class(model)[1], "); predictmeans() and contrastmeans() ",
         "summarise their posterior draws.", call. = FALSE)
  }
  invisible(NULL)
}

## Draws of the linear functions in the rows of L (S x nrow(L)); rows that are not estimable: NA
pm_bayes_lin <- function(draws, L, estimable = rep(TRUE, nrow(L))) {
  L <- rbind(L)
  out <- draws[, colnames(L), drop = FALSE] %*% t(L)
  out[, !estimable] <- NA_real_
  colnames(out) <- rownames(L)
  out
}

## Posterior summaries of each column of X (S x k): median, SD, equal-tailed interval at 1 - level
pm_bayes_summary <- function(X, level) {
  q <- function(x, p) if (anyNA(x)) NA_real_ else stats::quantile(x, p, names = FALSE)
  data.frame(estimate = apply(X, 2, q, 0.5), posterior.sd = apply(X, 2, stats::sd),
             conf.low = apply(X, 2, q, level / 2), conf.high = apply(X, 2, q, 1 - level / 2), row.names = NULL)
}

## Probability of direction of each column (bayestestR::p_direction(): the share of draws on the side of the median)
pm_bayes_pd <- function(X) apply(X, 2, function(x) if (anyNA(x)) NA_real_ else max(mean(x > 0), mean(x < 0)))
