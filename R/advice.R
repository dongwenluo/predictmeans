## Advice in outputs (rule no. 1, "Explained"): one engine for every function.
## Advice is a data frame (id, level, text) stored as attr(x, "advice");
## printing is one shared block, switched off with
## options(predictmeans.advice = FALSE). Rules are triggered by facts of the
## fit and data only; each id is stable so code and tests can refer to it.

pm_advice_levels <- c("caution", "note")

## One row of advice. 'level': "caution" (the result may mislead as it
## stands) or "note" (a choice the user may want to know about).
pm_advice <- function(id, text, level = c("note", "caution")) {
  level <- match.arg(level)
  stopifnot(is.character(id), length(id) == 1, nzchar(id), is.character(text), length(text) == 1, nzchar(text))
  data.frame(id = id, level = level, text = text, stringsAsFactors = FALSE)
}

## Add rows of advice to an object (rows from pm_advice(); NULL or zero rows
## are ignored). Rows with an id already present replace the old one.
## (the ids of pm_health_advice(), in its order)
pm_health_ids <- c("param_at_boundary", "component_at_boundary", "loglik_na", "vcov_not_usable", "vcov_engine_nan",
                   "vcov_far_covariate",
                   "few_re_levels", "aliased_fixed", "collinear_covariate",
                   "gam_reml_aliased", "optimum_not_reached")

pm_add_advice <- function(x, ...) {
  rows <- Filter(function(r) !is.null(r) && NROW(r) > 0, list(...))
  if (!length(rows)) return(x)
  new <- do.call(rbind, rows)
  old <- attr(x, "advice")
  if (!is.null(old)) new <- rbind(old[!old$id %in% new$id, , drop = FALSE], new)
  # cautions first; within a level the fit's own health first (it explains the rest), then in the order added
  new <- new[order(match(new$level, pm_advice_levels), !new$id %in% pm_health_ids), , drop = FALSE]
  rownames(new) <- NULL
  attr(x, "advice") <- new
  x
}

## The advice of an object: a data frame with columns id, level, text
## (zero rows when there is none).
pm_advice_get <- function(x) {
  a <- attr(x, "advice")
  if (is.null(a)) a <- data.frame(id = character(0), level = character(0), text = character(0),
                                  stringsAsFactors = FALSE)
  a
}

#' Advice on a Result
#'
#' @description
#' Results of predictmeans functions carry short advice when this fit and these data call for a choice or a
#' caution the user may not know about: an unbalanced design, empty cells, a covariate aliased with a factor, a
#' singular fit, an extrapolated mean, few degrees of freedom, many tests, too few permutations, and so on. Advice
#' is printed at the end of the result as an "Advice:" block (\code{!} a caution: the result may mislead as it
#' stands; \code{i} a note: a choice worth knowing). It is never generic, and no test is run that was not asked
#' for. \code{advice()} returns it as a data frame, for code and AI assistants. Report every caution with the
#' result, in plain words and with the remedy its text gives; \code{\link{pm_publish}} puts them under the table.
#'
#' \code{options(predictmeans.advice = FALSE)} stops the printing; the advice is still stored.
#' @param x A result of \code{predictmeans()}, \code{contrastmeans()}, \code{anova()} of an \code{lmer} or
#'   \code{semireg} fit, \code{pm_check()}, \code{permmodels()}, \code{bootmodels()}, \code{R2_model()},
#'   \code{residvariogram()}, \code{heritability()},
#'   \code{varcomp()}, \code{se_ranef()}, \code{pm_fa()}, \code{semireg()}, \code{semipred()}, \code{covariatemeans()},
#'   \code{pm_slopes()},
#'   \code{pm_joint()} or \code{survmeans()}.
#' @return A data frame with columns \code{id} (stable, listed below), \code{level} (\code{"caution"} or
#'   \code{"note"}) and \code{text}; zero rows when there is no advice.
#' @section Advice ids:
#' \tabular{lll}{
#'   \strong{id} \tab \strong{from} \tab \strong{when} \cr
#'   \code{nonestimable_means} \tab predictmeans, covariatemeans \tab some means cannot be estimated (NA) \cr
#'   \code{empty_cells} \tab predictmeans \tab means average over the observed cells only \cr
#'   \code{aliased_covariate} \tab predictmeans \tab a covariate is constant within a factor's levels \cr
#'   \code{large_se} \tab predictmeans \tab a mean's SE is over 3 times the median SE \cr
#'   \code{lsd_varies} \tab predictmeans \tab the average LSD judges some pair differently from its own test \cr
#'   \code{ratio_model_scale} \tab predictmeans \tab \code{average = "response"}: the pairs' ratios are of the model-scale
#'     means and differ from the ratios of the response means shown \cr
#'   \code{bias_adjust} \tab predictmeans, covariatemeans \tab back-transformed means are a typical cluster's or a median, not the mean \cr
#'   \code{contrast_common_cells} \tab contrastmeans, pm_joint \tab contrasts (tests) are estimated on the cells their means share \cr
#'   \code{small_df} \tab predictmeans, contrastmeans \tab degrees of freedom below 5 \cr
#'   \code{overdispersion_trials} \tab predictmeans, contrastmeans \tab inner-outer df count binomial trials and the Pearson test of the fit gives p < 0.2 (caution below 0.05): add an observation-level random effect or count rows \cr
#'   \code{many_tests_unadjusted} \tab predictmeans, contrastmeans \tab 6 or more requested tests with \code{adj = "none"} \cr
#'   \code{correlation_at_bound} \tab every means function, varcomp and heritability, for dwreml fits; se_ranef \tab a correlation stopped at its bound (dwreml: 0.998; lmer: +-1): it counts as known, so tests between the units it links have far too many df, and SEs of random effects do not allow for it \cr
#'   \code{singular_fit} \tab predictmeans, contrastmeans, R2_model, semireg \tab a variance at zero or a correlation at +-1 \cr
#'   \code{mmrm_kr_parametrisation} \tab predictmeans, contrastmeans, covariatemeans, pm_slopes \tab the SEs use mmrm's default \code{vcov = "Kenward-Roger"}, which differs from SAS DDFM=KR; \code{"Kenward-Roger-Linear"} equals it \cr
#'   \code{mmrm_few_subjects} \tab pm_joint, contrastmeans (\code{joint = TRUE}), permmodels (\code{refit = FALSE}) \tab a joint test of differences between visits, or of an interaction with the visits, of an \code{mmrm} fit without Kenward-Roger df (or with the covariance held fixed), an unstructured covariance and few subjects for it: true nulls are rejected too often (simulation: 13-15\% and 19\% at 5\% with 14 subjects and 4 visits); also \code{toep}, \code{toeph}, \code{ad}, \code{adh} with fewer than 20 subjects \cr
#'   \code{scam_constraint} \tab pm_slopes \tab a slope of a scam fit's shape-constrained smooth within 2 SE of 0 (a flat stretch, the edge of the constraint): normal limits covered 74\% for 95\% there in a simulation \cr
#'   \code{sommer_df} \tab predictmeans, contrastmeans, pm_joint, covariatemeans, pm_slopes \tab a sommer fit with a random term not made of factors (z tests), or with containment df under 30 and unbalanced groups (SEs without a Kenward-Roger adjustment) \cr
#'   \code{dwreml_df} \tab predictmeans, contrastmeans, pm_joint, covariatemeans, pm_slopes \tab a dwreml fit tested with residual df or z and unadjusted SEs (asked for, or no Kenward-Roger df could be computed) \cr
#'   \code{across_responses} \tab predictmeans, contrastmeans \tab a fit of several responses (\code{cbind()}) compared between its responses \cr
#'   \code{vglm_normal} \tab predictmeans, contrastmeans, covariatemeans, pm_slopes \tab a \code{vglm} fit of a normal family (\code{uninormal}, \code{binormal}): ML standard deviations and normal limits, at least 3\% narrower than t limits \cr
#'   \code{gee_few_clusters} \tab predictmeans, contrastmeans, covariatemeans, pm_slopes \tab a \code{geeglm} or \code{gee} fit with fewer than 40 clusters: its sandwich SEs are too small (simulation: 11\% of true nulls rejected at 5\% with 10 clusters) \cr
#'   \code{survey_margins_fixed} \tab predictmeans, contrastmeans, pm_joint, covariatemeans, pm_slopes \tab a \code{svyglm} fit with \code{weights = "rows"}, \code{"proportional"}, \code{"cells"} or \code{"outer"} whose data rows could not be checked against the means: the SEs hold the covariate mix or the shares fixed (single means covered 73-83\% in a simulation) \cr
#'   \code{survey_covariates_fixed} \tab predictmeans, contrastmeans, covariatemeans, pm_slopes \tab a \code{svyglm} fit with \code{weights = "proportional"}, \code{"outer"} or \code{"cells"} and covariates held at one value: the means are not population means and their SEs leave out the covariates' sampling error (\code{weights = "rows"} averages over them) \cr
#'   \code{survival_model} \tab predictmeans, contrastmeans, covariatemeans, pm_slopes \tab a Cox model with robust SEs by cluster (marginal hazard ratios of the working-independence model; the sandwich gives their SEs) or a frailty / random effect (conditional ones) \cr
#'   \code{posterior_not_converged} \tab predictmeans, contrastmeans, varcomp (Bayesian fits) \tab the draws of the coefficients have a largest Rhat above 1.01 or a smallest bulk ESS below 400 \cr
#'   \code{posterior_few_draws} \tab predictmeans, contrastmeans, varcomp (Bayesian fits) \tab fewer than 1,000 posterior draws: the interval limits have a large Monte Carlo error \cr
#'   \code{bayes_prob_medians} \tab predictmeans (Bayesian ordinal fits) \tab the posterior medians of a mean's class probabilities sum to more than 0.001 away from 1 \cr
#'   \code{foreign_basis} \tab predictmeans, contrastmeans, covariatemeans, pm_slopes \tab a model class without an adapter in predictmeans, handled through emmeans or marginaleffects (\code{?pm_coef}) \cr
#'   \code{gam_first_predictor} \tab predictmeans, contrastmeans, covariatemeans, pm_slopes \tab a \code{gam} family with several linear predictors (\code{gaulss}, \code{gammals}, \code{twlss}, \code{ziplss}, ...): which predictor the means are of, and their scale \cr
#'   \code{anova_unbalanced_typeI}, \code{_typeII}, \code{_typeIII} \tab anova \tab unbalanced data: what the type tests \cr
#'   \code{anova_nested_in_data} \tab anova \tab a factor nested in another in the data, without the nesting in the model \cr
#'   \code{h2_standard_unbalanced} \tab heritability \tab the standard form with unequal plots per genotype or incomplete blocks \cr
#'   \code{h2_forms_differ} \tab heritability \tab the forms differ by more than 0.1 \cr
#'   \code{h2_above_one} \tab heritability \tab a family heritability above 1 (beyond or within its sampling error) \cr
#'   \code{h2_genotype_zero} \tab heritability \tab the genotypic variance estimated as 0 \cr
#'   \code{h2_genotype_nested} \tab heritability \tab genotypes nested in a fixed factor \cr
#'   \code{anova_empty_cells} \tab anova \tab empty cells: no type tests a main effect over all cells \cr
#'   \code{anova_covariate_zero} \tab anova \tab Type III with a covariate in an interaction (tests at covariate = 0) \cr
#'   \code{check_<name>} \tab pm_check \tab a check worth a look (the note of its row) \cr
#'   \code{variogram_spatial} \tab residvariogram \tab neighbouring plots more alike than the model allows \cr
#'   \code{variogram_neighbours} \tab residvariogram \tab neighbouring plots less alike than the model allows (competition) \cr
#'   \code{variogram_trend} \tab residvariogram \tab the variogram leaves the envelope at longer lags only \cr
#'   \code{variogram_incomplete} \tab residvariogram \tab more than 10\% of the grid positions empty \cr
#'   \code{ordinal_cell_average} \tab predictmeans \tab class probabilities averaged over the cells of other variables \cr
#'   \code{ordinal_mean_class} \tab predictmeans \tab the mean class scores the classes as equally spaced \cr
#'   \code{ordinal_typical_subject} \tab predictmeans \tab clmm class probabilities for a typical subject (random effects at 0), or averaged over subjects with \code{bias_adjust = TRUE} \cr
#'   \code{clmm_link_swapped} \tab predictmeans, contrastmeans, covariatemeans, pm_slopes, pm_joint \tab an \code{ordinal::clmm} fit with \code{cloglog} and \code{loglog} the wrong way round (one random term) \cr
#'   \code{class_separation} \tab predictmeans \tab a class with no observations at some levels (probability at 0, SEs not usable) \cr
#'   \code{class_prob_average} \tab predictmeans \tab class probabilities averaged over other variables on the probability scale \cr
#'   \code{class_prob_near_bound} \tab predictmeans \tab differences of probabilities near 0 or 1 (\code{mean_type = "prob_diff"}) \cr
#'   \code{class_reference} \tab predictmeans \tab multinomial linear predictors depend on the reference class \cr
#'   \code{class_crossing} \tab predictmeans \tab cumulative curves of a non-parallel fit cross: the means that use those points are NA \cr
#'   \code{class_mean_outside} \tab predictmeans \tab limits of a mean class outside 1 to J (Wald limits on the class scale) \cr
#'   \code{few_permutations} \tab permmodels, bootmodels \tab fewer than 999 resamples and a p-value at the floor or near 0.05 \cr
#'   \code{failed_resamples} \tab permmodels, bootmodels \tab 5\% or more of the refits to resampled data failed and were left out: the p-values come from the others (none at all: an error, never p = 1) \cr
#'   \code{r2_latent_scale} \tab R2_model \tab a non-gaussian model: R2 on the link scale \cr
#'   \code{r2_correlated_residuals} \tab R2_model \tab a dwreml fit with correlated residuals, e.g. AR(1) x AR(1): their trend counts as residual, as a random term it would not \cr
#'   \code{r2_plot_error} \tab R2_model \tab a dwreml fit with a random term of \code{units} (one effect per plot): it counts as residual \cr
#'   \code{variance_at_zero} \tab varcomp, se_ranef \tab a variance estimated as zero \cr
#'   \code{few_re_levels} \tab varcomp, se_ranef, and every front end of a mixed model \tab a random effect with fewer than 5 levels \cr
#'   \code{variance_test_boundary} \tab varcomp \tab how to test a variance against zero (\code{test = TRUE}) \cr
#'   \code{ranef_conditional_fixed} \tab se_ranef \tab conditional SEs of a random term that contains a fixed factor \cr
#'   \code{fa_mixed_signs} \tab pm_fa \tab FA1 loadings of both signs: no overall performance over all sites \cr
#'   \code{fa_no_specific} \tab pm_fa \tab an \code{rr()} term without specific variances beside it \cr
#'   \code{fa_specific_zero} \tab pm_fa \tab a specific variance estimated as 0 (100\% explained) \cr
#'   \code{blup_se_unadjusted} \tab pm_fa, se_ranef \tab the uncertainty of the variance parameters could not be computed: SEs and limits too small \cr
#'   \code{fa_other_terms} \tab pm_fa \tab another random term of the genotypes, not in the summary \cr
#'   \code{smooth_linear} \tab semireg \tab a smooth with variance 0 (its unpenalised part only) \cr
#'   \code{random_matrix} \tab predictmeans, covariatemeans, pm_slopes \tab a random term whose covariate is a numeric matrix (a spline or spatial basis given as Z): means hold it at 0; curves and slopes are the fixed part only \cr
#'   \code{smooths_left_out} \tab predictmeans, contrastmeans, pm_joint, covariatemeans, pm_slopes \tab the model is the mixed model inside a \code{semireg()} fit (\code{fit$semer}): its smooths are held at 0, so differences between levels with curves of their own, curves and slopes leave them out (a note when only a common smooth is left out: differences are right); use the fit itself \cr
#'   \code{gam_residual_df} \tab predictmeans, contrastmeans, pm_joint, covariatemeans, pm_slopes \tab a \code{gam()} (\code{bam}, \code{scam}) fit with random effects as \code{s(g, bs = "re")} and \code{df_method = "residual"}: these comparisons rest on few levels of the random effects, so on the residual df they reject too often (a note when only the limits of single means do); the default has the right df \cr
#'   \code{reml_restart} \tab semireg \tab lme4's search first stopped short of the REML (or ML) optimum (some variances at 0, a correlation at +-1, a random slope in very large or small units); searching on reached a higher one, and that fit is used \cr
#'   \code{optimum_not_reached} \tab every front end of an \code{lmer()} fit, varcomp, se_ranef, R2_model, heritability, permmodels, bootmodels, permlmer (and a row of pm_check) \tab \code{lmer()} stopped short of its REML (or ML) optimum, which can happen at a correlation of +-1 or with a random slope in very large or small units or far from 0 (years, dates): both log-likelihoods, and the \code{update()} call that reaches the higher one. Also \code{polr()}, \code{multinom()} and \code{glmmTMB()} fits 0.005 or more below their maximum log-likelihood, mostly with raw years: centre the covariate \cr
#'   \code{vcov_far_covariate} \tab every front end of a \code{glmer()} or \code{glmmTMB()} fit, varcomp, se_ranef \tab a covariate far from 0 (raw years) or in very large or small units makes the engine's SEs unreliable, and they could not be computed again: centre or rescale it and refit \cr
#'   \code{joint_mixture} \tab anova.semireg \tab a joint test of smooth blocks by the binomial mixture with p between 0.05 and its simulated 5\% point (0.2 gaussian, 0.6 otherwise): the mixture is conservative \cr
#'   \code{bias_ratio} \tab predictmeans, covariatemeans, semipred \tab bias_adjust with an SD that differs between means (random slopes): the pairs' ratio is a typical cluster's, not that of the adjusted means \cr
#'   \code{not_converged} \tab semireg and dwreml fits (and predictmeans, semipred of them) \tab the variance parameters of a dwreml fit had not converged (the step left is over 2\% of a standard error); or the semireg fit failed lme4's convergence check, or glmmTMB's Hessian is not positive definite and neither a variance at zero (with a finite covariance) nor a coefficient at the boundary explains it; the remedy fits the engine \cr
#'   \code{pairs_equal_by_model} \tab predictmeans, contrastmeans \tab a difference the model fixes at 0 (equal means by its constraints): no test; the means share a letter \cr
#'   \code{param_at_boundary} \tab every front end of a fit (predictmeans, contrastmeans, covariatemeans, pm_slopes, pm_joint, survmeans, semireg, semipred) \tab fitted values on a log, logit, probit or cloglog link at the boundary: a fitted cell with a link-scale SE over 10, or a coefficient over 10 with a degenerate SE (complete or quasi-separation in glm, glmer, glmmTMB, polr, clm, Cox, betareg, multinom, vglm, gam and semireg fits); names sparse levels (fewer than 5 responses of one kind), a sparse reference level and the smooths of separated levels. Complete separation (no maximum likelihood estimate: the rows whose linear predictor keeps moving when the fit is iterated further; agrees with detectseparation on binomial glm fits): results that use those rows have no SE, limits or p-value and show their limit, -Inf/+Inf on the link scale and the boundary (such as 0 or 1) on the response scale, or NA where its sign is not determined (two separated levels, a slope, a point outside the level's data or, with a polynomial in x, between its data values, a level a zero-inflation part can explain); the sign does not depend on the units of a covariate. Quasi-separation: the Wald numbers are kept with this caution \cr
#'   \code{component_at_boundary} \tab every front end of a fit \tab a zero-inflation part, or the dispersion of a negative binomial or beta-binomial fit, at its bound (a row of its own; a caution when the fit failed, else a note): refit without it and compare, or, when the zero inflation explains a separated level, simplify \code{ziformula} \cr
#'   \code{loglik_na} \tab every front end of a fit \tab the fit's logLik, AIC and BIC are NA: no comparison by AIC or likelihood-ratio test with it \cr
#'   \code{vcov_not_usable} \tab every front end of a fit \tab the covariance used has no finite SE for some estimated coefficients \cr
#'   \code{vcov_engine_nan} \tab semireg, semipred, predictmeans of semireg fits \tab glmmTMB's own SEs are NaN (variances at 0, and any parameters at the boundary) while the covariance predictmeans uses, given the variance estimates, is finite (reliable only for coefficients not at the boundary) \cr
#'   \code{aliased_fixed} \tab every front end of a fit \tab coefficients the fit could not estimate, with the factor pairs confounded in the data \cr
#'   \code{collinear_covariate} \tab every front end of an \pkg{lme4} fit \tab covariates nearly collinear, such as a year and its square: centre the covariate, \pkg{lme4}'s estimates are less accurate \cr
#'   \code{gam_reml_aliased} \tab every front end of a fit \tab a \code{gam()} fitted by REML with empty cells or collinear terms: \pkg{mgcv} counts the coefficients it cannot estimate in the scale, so the smoothing parameters and SEs are slightly off \cr
#'   \code{inference_fallback} \tab semipred \tab the smoothing-parameter correction or Satterthwaite df were not available (what was used instead) \cr
#'   \code{extrapolation} \tab semipred, covariatemeans, pm_slopes \tab predictions beyond the range of the data \cr
#'   \code{extrapolation_cell} \tab semipred, covariatemeans \tab curves beyond the data of their cells: their own factor level, the cells of factors in a term with the covariate that they average over, or for a surface the region of \code{semiboundary()}; at least 10\% of the points more than 10\% of the covariate's range outside \cr
#'   \code{contr_overlap} \tab semipred, covariatemeans \tab the two curves of \code{contr} have data over different covariate ranges (at least 10\% of the points outside both): where both have data (stronger below 20\% overlap) \cr
#'   \code{covariate_confounded} \tab semipred, covariatemeans \tab pairs of levels of a factor of the model whose ranges of the covariate overlap less than 20\% (not when the covariate is constant within levels): how many pairs, and what to do \cr
#'   \code{low_df_contrast} \tab semipred, covariatemeans \tab a difference of curves with fewer than 5 df (usually levels that differ between the groups of a random effect) \cr
#'   \code{pointwise_regions} \tab semipred, covariatemeans \tab regions of difference read from pointwise limits \cr
#'   \code{smooth_other_covariate} \tab semipred \tab a smooth in the prediction does not involve \code{covariate} (adds a constant) \cr
#'   \code{nonestimable_slopes} \tab pm_slopes \tab the covariate is aliased with a factor: slopes NA, their differences kept \cr
#'   \code{slopes_averaged} \tab pm_slopes \tab the slope differs between the levels of a factor averaged over (interaction): the slopes shown are averages over it \cr
#'   \code{slopes_equal_by_model} \tab pm_slopes \tab no covariate x term interaction: the slopes are equal by assumption \cr
#'   \code{slopes_at_value} \tab pm_slopes \tab a curved term or a link: the slopes depend on \code{at}, or are on the link scale (\code{scale = "response"} for the mean) \cr
#' }
#' @seealso \code{\link{pm_check}} (checks of a fit, asked for), \code{\link{predictmeans}}
#' @examples
#' oats <- nlme::Oats
#' oats$nitro <- factor(oats$nitro)
#' fm <- lme4::lmer(log(yield) ~ nitro * Variety + (1 | Block), data = oats)
#' res <- predictmeans(fm, "nitro:Variety", adj = "none")
#' summary(res)
#' advice(res)
#' @export
advice <- function(x) pm_advice_get(x)

## Print the advice of an object as one block (nothing when there is none
## or when options(predictmeans.advice = FALSE)).
pm_print_advice <- function(x, width = 0.95 * getOption("width")) {
  txt <- pm_format_advice(pm_advice_get(x), width)
  if (nzchar(txt)) cat(txt)
  invisible(x)
}

## The printed block of advice rows ("" when none or switched off): the one
## layout used by every print method and by anova headings.
pm_format_advice <- function(a, width = 0.95 * getOption("width")) {
  if (is.null(a) || !nrow(a) || isFALSE(getOption("predictmeans.advice", TRUE))) return("")
  mark <- ifelse(a$level == "caution", "! ", "i ")
  lines <- vapply(seq_len(nrow(a)), function(i) {
    paste(strwrap(a$text[i], width = width, initial = mark[i], exdent = 2), collapse = "\n")
  }, "")
  paste0("\nAdvice:\n", paste(lines, collapse = "\n"), "\n")
}

## ---- Captions of plots (a ggplot carries no advice; the wording lives here) ----
## 'status' of pm_bar_clip(): "cut" and/or "mixed".
pm_plot_cut_text <- function(status) {
  c(if ("cut" %in% status) "intervals cut at 0 (the bars' base); the means table has the full limits",
    if ("mixed" %in% status) paste("intervals not cut at 0 where a panel has bars of both signs: a cut could hide an",
                                   "overlap"))
}

## ---- Rules of predictmeans() and contrastmeans() ----
## Thresholds in one place.
## boundary_se_eta, boundary_est, boundary_se_min: fitted values at the boundary of the parameter space (fit health,
## R/fit-health.R): a fitted cell with a link-scale SE above boundary_se_eta, or a coefficient above boundary_est
## with an SE below boundary_se_min (degenerate);
## sparse_min: fewer non-zero responses than this in a factor level is named as the likely cause; min_re_levels: a
## random-effect grouping factor with fewer levels has a poorly estimated variance (few_re_levels).
## Others: overdisp_note / overdisp_caution (Pearson p of the trials' stratum), min_perm (resamples), joint_mix_hi
## (simulated 5% points of the binomial mixture, gaussian and other fits), h2_forms_diff (heritability forms),
## variogram_missing (share of grid positions), ordinal_sd (a random-effect SD worth naming), class_prob_bound
## (probabilities near 0 or 1), bayes_rhat / bayes_ess / bayes_draws (posterior draws), bayes_prob_sum (how far the
## posterior medians of a mean's class probabilities may sum from 1: more than the rounding of the printed digits).
pm_advice_limits <- list(se_ratio = 3, min_df = 5, many_tests = 6, overlap = 0.2, range_margin = 0.1,
                         range_points = 0.1, boundary_est = 10, boundary_se_eta = 10, boundary_se_min = 1e-5, sparse_min = 5,
                         min_re_levels = 5, overdisp_note = 0.2, overdisp_caution = 0.05, min_perm = 999, failed_resamples = 0.05,
                         joint_mix_hi = c(gaussian = 0.2, other = 0.6), h2_forms_diff = 0.1, variogram_missing = 0.1,
                         ordinal_sd = 0.1, class_prob_bound = 0.05, bayes_rhat = 1.01, bayes_ess = 400,
                         bayes_draws = 1000, bayes_prob_sum = 0.001, gee_clusters = 40, mmrm_level = 0.06, mmrm_subjects = 20)

## ---- Covariate ranges by factor level (curves, contrasts, confounding) ----
## The region of the data of each cell: one covariate, its range; two
## covariates, its outline by semiboundary() (the region of
## semipred(boundary = TRUE)), or the convex hull when the cell is too small
## for an outline, or a box when its points lie on a line.
## 'data': the model's data; 'cells': a factor (one per row of data; NULL: one
## cell); 'covs': one or two covariate names. Returns a list by cell of
## list(kind = "range"/"outline"/"hull"/"box", r = range or polygon).
pm_cell_regions <- function(data, cells, covs) {
  if (is.null(cells)) cells <- factor(rep("all", nrow(data)))
  ok <- stats::complete.cases(data[covs]) & !is.na(cells)
  lapply(split(seq_len(nrow(data))[ok], droplevels(cells[ok])), function(i) {
    X <- as.matrix(data[i, covs, drop = FALSE])
    if (length(covs) == 1) return(list(kind = "range", r = range(X)))
    u <- unique(X)
    # (an outline of a large cell from at most 1000 of its points, spread through them: fast, and the advice
    # only needs where the data are)
    if (nrow(u) > 1000) u <- u[unique(round(seq(1, nrow(u), length.out = 1000))), , drop = FALSE]
    poly <- if (nrow(u) >= 3 && all(apply(u, 2, stats::sd) > 0)) {
      b <- tryCatch(semiboundary(u), error = function(e) NULL)
      if (!is.null(b)) list(kind = "outline", r = as.matrix(b)) else {
        h <- grDevices::chull(u)
        if (length(h) >= 3) list(kind = "hull", r = u[h, , drop = FALSE])
      }
    }
    if (is.null(poly)) list(kind = "box", r = apply(X, 2, range)) else poly
  })
}

## Points (rows of 'pts', the covariate columns) inside a cell's region. A
## range is widened by 'margin' (a share of the covariate's whole range,
## 'span'): the grid of a curve runs over the whole data, so a cell whose
## data stop just short of its end is not beyond its data in any useful sense.
pm_in_region <- function(pts, reg, span = NULL, margin = pm_advice_limits$range_margin) {
  pts <- as.matrix(pts)
  tol <- function(r, k = 1) max(1e-8 * max(abs(r)), if (!is.null(span)) margin * span[k] else 0)
  switch(reg$kind,
    range = pts[, 1] >= reg$r[1] - tol(reg$r) & pts[, 1] <= reg$r[2] + tol(reg$r),
    box = pts[, 1] >= reg$r[1, 1] - tol(reg$r[, 1]) & pts[, 1] <= reg$r[2, 1] + tol(reg$r[, 1]) &
      pts[, 2] >= reg$r[1, 2] - tol(reg$r[, 2], 2) & pts[, 2] <= reg$r[2, 2] + tol(reg$r[, 2], 2),
    pm_points_in_poly(pts, reg$r))
}

## The cell of each row: the factors of 'vars' pasted with ":" (levels as in
## the data); NULL when 'vars' is empty or not all in the data.
pm_cell_factor <- function(df, vars) {
  vars <- intersect(vars, names(df))
  if (!length(vars)) return(NULL)
  if (!all(vapply(df[vars], pm_is_factor, logical(1)))) return(NULL)
  interaction(lapply(df[vars], as.character), sep = ":", drop = TRUE, lex.order = TRUE)
}

## Rule extrapolation_cell: points of a result outside the data of the cells
## they are made of. A curve of 'vars' is the average over the cells of 'vars'
## x the factors averaged over ('avg': other fixed factors of the model); a
## point is beyond the data of a cell when it lies outside that cell's range
## (two covariates: its semiboundary() region), with the margin of
## pm_in_region(). Reported per level of 'vars': the points where some of its
## cells are beyond their data, and the share of cells. With no factor at all
## (a surface over the whole data) the one cell is the data. 'tab': the
## result's table (factor columns + covariates); 'data': the model's data.
## NULL or an advice row.
pm_advice_cell_ranges <- function(tab, vars, covs, data, avg = character(0), region = NULL) {
  if (!is.data.frame(tab) || !all(covs %in% names(tab)) || !all(covs %in% names(data))) return(NULL)
  if (!all(vapply(data[covs], is.numeric, logical(1)))) return(NULL)
  avg <- setdiff(intersect(avg, names(data)), vars)
  if (!length(vars) && !length(avg) && length(covs) == 1) return(NULL)  # (one curve over the data: 'extrapolation')
  full <- c(vars, avg)
  cd <- if (length(full)) pm_cell_factor(data, full) else factor(rep("all", nrow(data)))
  if (is.null(cd)) return(NULL)
  kd <- if (length(vars)) pm_cell_factor(data, vars) else factor(rep("all", nrow(data)))
  kt <- if (length(vars)) pm_cell_factor(tab, vars) else factor(rep("all", nrow(tab)))
  if (is.null(kd) || is.null(kt)) return(NULL)
  reg <- if (is.null(region)) pm_cell_regions(data, if (length(full)) cd, covs) else region(full)
  if (!length(full)) names(reg) <- "all"
  if (length(reg) < 2 && length(full)) return(NULL)
  # the cells of each level of 'vars' (those with data)
  own <- tapply(as.character(cd), kd, function(z) unique(z), simplify = FALSE)
  span <- vapply(covs, function(v) diff(range(data[[v]], na.rm = TRUE)), 0)
  # (points beyond the whole data are said by 'extrapolation'; here only those inside its range or box)
  inside <- pm_in_region(tab[covs], list(kind = if (length(covs) == 1) "range" else "box",
                                         r = vapply(data[covs], range, numeric(2), na.rm = TRUE)))
  pts <- as.matrix(tab[covs])
  share <- rep(0, nrow(tab))
  for (l in levels(kt)) {
    i <- which(kt == l & inside)
    cells <- own[[l]]
    if (!length(i) || !length(cells)) next
    outm <- vapply(cells, function(c) !pm_in_region(pts[i, , drop = FALSE], reg[[c]], span), logical(length(i)))
    share[i] <- rowMeans(matrix(outm, nrow = length(i)))
  }
  n <- as.vector(table(kt)[levels(kt)])
  hit <- vapply(levels(kt), function(l) sum(share[kt == l] > 0), numeric(1))
  # (a level whose data stop a little short of the grid's ends is not flagged: beyond the margin, and for at
  # least range_points of its points)
  bad <- which(hit > 0 & hit >= pm_advice_limits$range_points * n)
  if (!length(bad)) return(NULL)
  if (!length(full)) {
    return(pm_advice("extrapolation_cell", paste0(
      hit[1], " of ", n[1], " points of the surface lie outside the region of the data (the outline semiboundary() ",
      "draws), though inside its range: there the surface is the model's extrapolation. Use boundary = TRUE (or a ",
      "boundary of your own) to leave them out."), "caution"))
  }
  desc <- vapply(bad, function(k) {
    l <- levels(kt)[k]
    if (!length(avg)) {
      r <- reg[[own[[l]][1]]]
      where <- if (r$kind == "range") paste0("data ", format(signif(r$r[1], 4)), " to ", format(signif(r$r[2], 4)))
        else "outside its data region"
      return(paste0(l, ": ", hit[k], " of ", n[k], " points (", where, ")"))
    }
    sh <- share[kt == l & share > 0]
    paste0(l, ": ", hit[k], " of ", n[k], " points, where ", format(round(100 * mean(sh))), "% of its ",
           length(own[[l]]), " cells (up to ", format(round(100 * max(sh))), "%) have no data")
  }, "")
  lab <- if (length(vars)) paste(vars, collapse = ":") else "the curve"
  what <- if (length(covs) == 2) "surfaces" else "curves"
  if (!length(avg)) {
    return(pm_advice("extrapolation_cell", paste0(
      "Some ", what, " go beyond the data of their own ", lab, " level (", paste(utils::head(desc, 4), collapse = "; "),
      if (length(desc) > 4) "; ..." else "", "): there each is the model's extrapolation, and comparisons ",
      "with other levels rest on it. ", if (length(covs) == 2) paste0("A boundary is drawn around all the data, ",
      "not each level's: give each level's own (semiboundary() of its data) or predict at points of its data.") else
        "Restrict 'at' to each level's data."), "caution"))
  }
  pm_advice("extrapolation_cell", paste0(
    "The ", what, " of ", lab, " average over the cells of ", paste(avg, collapse = ":"), ", and some of those cells ",
    "have no data at points of the ", what, " (", paste(utils::head(desc, 4), collapse = "; "),
    if (length(desc) > 4) "; ..." else "", "): there the average includes the model's extrapolation of those ",
    "cells. Compare within each level of ", paste(avg, collapse = ":"), " (a factor of the cells as modelterm, ",
    "with 'at' in its data), or restrict 'at' to where every cell has data."), "caution")
}

## Rule contr_overlap: the two curves of a contrast with data over different
## covariate ranges. 'levs': the two levels; 'vars': the factor(s) of the
## contrast; 'pts': the covariate values of the contrast's points.
pm_advice_contr_overlap <- function(pts, levs, vars, covs, data, region = NULL) {
  if (!length(vars) || length(levs) != 2 || !all(covs %in% names(data))) return(NULL)
  if (!all(vapply(data[covs], is.numeric, logical(1)))) return(NULL)
  cd <- pm_cell_factor(data, vars)
  if (is.null(cd)) return(NULL)
  reg <- (if (is.null(region)) pm_cell_regions(data, cd, covs) else region(vars))[as.character(levs)]
  if (any(vapply(reg, is.null, logical(1)))) return(NULL)
  pts <- as.matrix(pts[, covs, drop = FALSE])
  span <- vapply(covs, function(v) diff(range(data[[v]], na.rm = TRUE)), 0)
  both <- pm_in_region(pts, reg[[1]], span) & pm_in_region(pts, reg[[2]], span)
  if (mean(!both) < pm_advice_limits$range_points) return(NULL)
  lab <- paste(levs, collapse = " and ")
  if (length(covs) == 1) {
    lo <- max(reg[[1]]$r[1], reg[[2]]$r[1])
    hi <- min(reg[[1]]$r[2], reg[[2]]$r[2])
    union <- max(reg[[1]]$r[2], reg[[2]]$r[2]) - min(reg[[1]]$r[1], reg[[2]]$r[1])
    share <- if (union > 0) max(0, hi - lo) / union else 0
    where <- if (hi >= lo) paste0("both have data only from ", format(signif(lo, 4)), " to ", format(signif(hi, 4)))
      else "their data do not overlap"
  } else {
    share <- mean(both)
    where <- paste0("only ", sum(both), " of ", length(both), " points lie inside both data regions")
  }
  strong <- share < pm_advice_limits$overlap
  pm_advice("contr_overlap", paste0(
    "The curves of ", lab, " have data over different ranges of ", paste(covs, collapse = ", "), ": ", where, ". ",
    sum(!both), " of ", length(both), " points of the difference lie outside it, where it is the model's ",
    "extrapolation. ",
    if (strong) paste0("The overlap is small (", format(round(100 * share)), "% of their range): the curves can ",
                       "hardly be compared along ", paste(covs, collapse = ", "), "; the test of equal curves rests ",
                       "mostly on extrapolation. ")
    else "", if (length(covs) == 1 && hi >= lo) paste0("Use at = seq(", format(signif(lo, 4)), ", ",
                                                       format(signif(hi, 4)), ", length.out = 50).") else
      "Restrict 'at' to the points both levels cover."), "caution")
}

## The same for several contrasts of the curves ('W': contrasts x curves): one line that names those with points beyond
## the data of one of their curves.
pm_advice_contrasts_overlap <- function(pts, W, vars, covs, data, region) {
  if (!length(vars) || !all(covs %in% names(data)) || !all(vapply(data[covs], is.numeric, logical(1)))) return(NULL)
  reg <- region(vars)[colnames(W)]
  used <- colSums(abs(W)) > 0
  if (!length(reg) || any(vapply(reg[used], is.null, logical(1)))) return(NULL)
  pts <- as.matrix(pts[, covs, drop = FALSE])
  span <- vapply(covs, function(v) diff(range(data[[v]], na.rm = TRUE)), 0)
  out <- matrix(FALSE, nrow(pts), ncol(W))
  out[, used] <- vapply(reg[used], function(r) !pm_in_region(pts, r, span), logical(nrow(pts)))
  share <- colMeans(out %*% t(W != 0) > 0)                                       # (of each contrast's points)
  bad <- which(share >= pm_advice_limits$range_points)
  if (!length(bad)) return(NULL)
  lab <- rownames(W)[bad]
  short <- if (length(lab) > 6) c(lab[1:6], "...") else lab
  lo <- if (length(covs) == 1) max(vapply(reg[used], function(r) r$r[1], 0))
  hi <- if (length(covs) == 1) min(vapply(reg[used], function(r) r$r[2], 0))
  pm_advice("contr_overlap", paste0(
    length(bad), " of ", nrow(W), " contrast(s) (", paste(short, collapse = "; "),
    ") compare curves that have data over ",
    "different ranges of ", paste(covs, collapse = ", "), ": up to ", round(100*max(share)), "% of their points lie ",
    "outside the data of one of the curves, where the contrast is the model's extrapolation. ",
    if (length(covs) == 1 && hi > lo) paste0("All the curves have data from ", format(signif(lo, 4)), " to ",
                                              format(signif(hi, 4)), ": use at = seq(", format(signif(lo, 4)), ", ",
                                              format(signif(hi, 4)), ", length.out = 50).") else
      "Restrict 'at' to the points all the curves of a contrast cover."), "caution")
}

## Rule covariate_confounded: a factor of the model with pairs of levels
## whose ranges of a covariate also in the model nearly do not overlap
## (overlap below pm_advice_limits$overlap of their joint range). The
## comparison of such a pair, and its curves or slopes, are estimable from the
## overlap only. Levels whose covariate is constant (a covariate of the level,
## aliased with the factor) are left to the advice aliased_covariate.
## 'facs', 'covs': names in 'data' (factors, numeric covariates).
pm_advice_confounded <- function(data, facs, covs) {
  facs <- facs[vapply(facs, function(f) f %in% names(data) && pm_is_factor(data[[f]]),
                      logical(1))]
  covs <- covs[vapply(covs, function(v) v %in% names(data) && is.numeric(data[[v]]), logical(1))]
  hits <- character(0)
  for (f in facs) for (v in covs) {
    g <- factor(data[[f]])
    if (nlevels(g) < 2) next
    r <- tapply(data[[v]], g, function(z) if (all(is.na(z))) c(NA, NA) else range(z, na.rm = TRUE), simplify = FALSE)
    r <- r[!vapply(r, function(z) anyNA(z), logical(1))]
    r <- r[vapply(r, function(z) z[2] > z[1], logical(1))]     # (constant within a level: aliasing, not this rule)
    if (length(r) < 2) next
    pr <- utils::combn(names(r), 2, simplify = FALSE)
    sh <- vapply(pr, function(p) {
      a <- r[[p[1]]]; b <- r[[p[2]]]
      u <- max(a[2], b[2]) - min(a[1], b[1])
      if (u <= 0) 1 else max(0, min(a[2], b[2]) - max(a[1], b[1])) / u
    }, numeric(1))
    low <- which(sh < pm_advice_limits$overlap)
    if (length(low)) {
      low <- low[order(sh[low])]
      lv <- unique(unlist(pr[low]))
      rr <- vapply(utils::head(lv, 6), function(l) paste0(l, " ", format(signif(r[[l]][1], 3)), " to ",
                                                         format(signif(r[[l]][2], 3))), "")
      hits <- c(hits, paste0(f, " and ", v, ": ", length(low), " of ", length(sh), " pairs of levels overlap less ",
                             "than ", format(100 * pm_advice_limits$overlap), "% (", paste(rr, collapse = "; "),
                             if (length(lv) > 6) "; ..." else "", ")"))
    }
  }
  if (!length(hits)) return(NULL)
  pm_advice("covariate_confounded", paste0(
    "Nearly confounded in the data: ", paste(hits, collapse = "; "), ". Those levels cover different ",
    "ranges of the covariate, so their comparison (and their curves or slopes) is estimated only where they overlap ",
    "and elsewhere is extrapolated. If the factor is defined from the covariate (a cut of it), use one of the two; if ",
    "the covariate is an outcome of the factor (measured after it was set), compare the factor's levels without the ",
    "covariate; otherwise compare levels only where their ranges overlap."), "caution")
}

## Rule low_df_contrast: a difference of curves with few df, said with its
## usual cause (the levels compared differ between the groups of a random
## effect, so inner-outer or containment df count the groups) and, when the
## curves of the cells have many more df, both numbers.
pm_advice_low_df <- function(df_pairs, df_curves = NULL) {
  dp <- df_pairs[is.finite(df_pairs)]
  dc <- df_curves[is.finite(df_curves)]
  if (!length(dp) || min(dp) >= pm_advice_limits$min_df) return(NULL)
  more <- length(dc) && stats::median(dc) > 2 * min(dp)
  pm_advice("low_df_contrast", paste0(
    "The difference has ", format(signif(min(dp), 3)), " df", if (more) paste0(" (the curves ",
                                                                          format(signif(stats::median(dc), 3)), ")"),
    ". Usually the levels compared differ between the groups of a random effect (each group has one level): the ",
    "difference is then judged against the variation between groups and its df count them. Intervals are wide; ",
    "more groups per level, not more rows, would narrow them."), "note")
}

## Rules shared by means and contrasts: singular fit, small df, many tests
## without adjustment. 'df': the df of the estimates; 'ntests': number of
## tests reported with p-values (0 when none).
## Inner-outer df that count trials (pm_df_cases(); the default, the
## maintainer's decision of 2026-11-26) assume binomial variation within
## clusters: overdispersion the fit leaves out makes their tests too liberal
## (9.25% at 5% for row SD 0.3, rows 3.5%: dev/sim-df/README.md), and the
## fit's Pearson test has little power. When a df of this result ('df') is
## the trials' stratum: a caution when the Pearson test (pm_check_dispersion())
## gives p < 0.05, a note when p < 0.2 (4 x 6 binomial design, 400 fits each:
## no overdispersion 0.75% / 6%, row SD 0.3 14% / 35%, SD 0.5 55% / 78%; a
## ratio above 1 fired on 21% of correct fits); NULL otherwise. Both say when
## to count rows instead.
pm_advice_overdisp <- function(model, df, df_cases) {
  tdf <- attr(df_cases, "df")
  if (!length(tdf) || !any(abs(df - tdf) < 1e-8, na.rm = TRUE)) return(NULL)
  dp <- tryCatch(pm_check_dispersion(model), error = function(e) NULL)
  if (!identical(dp$kind, "tested") || !isTRUE(dp$p_over < pm_advice_limits$overdisp_note)) return(NULL)
  fix <- paste0("add an observation-level random effect, (1 | obs) with obs = factor(1:nrow(data)) (its df then ",
                "count rows), or count rows: options(predictmeans.inner_outer_count = \"rows\") (conservative).")
  if (isTRUE(dp$p_over < pm_advice_limits$overdisp_caution)) {
    return(pm_advice("overdispersion_trials", paste0(
      "The data vary more than binomially within clusters (Pearson chi-square / df ", format(signif(dp$ratio, 3)),
      ", p ", format.pval(dp$p_over, digits = 2), ") and the df count trials: tests within clusters are too ",
      "liberal. ", toupper(substring(fix, 1, 1)), substring(fix, 2)), "caution"))
  }
  pm_advice("overdispersion_trials", paste0(
    "The df count trials, which assumes binomial variation within clusters; the Pearson chi-square / df is ",
    format(signif(dp$ratio, 3)), " (p ", format.pval(dp$p_over, digits = 2), ": not significant, but the test has ",
    "little power). If the trials of a row are not independent (plants in a pot, animals in a pen), ", fix), "note")
}

## ---- Fit health (R/fit-health.R): the same findings for every class and front end ----

## The advice rows of the fit-health findings 'h' (pm_fit_health()), in this order: param_at_boundary (separation),
## component_at_boundary (zero-inflation or NB size), loglik_na, vcov_not_usable or vcov_engine_nan, few_re_levels,
## aliased_fixed, ..., optimum_not_reached. A list of rows (possibly empty).
pm_health_advice <- function(model, h = pm_fit_health(model)) {
  rows <- list()
  if (is.null(h)) return(rows)
  fmt <- function(x) as.character(signif(x, 3))
  b <- h$boundary
  cond <- if (!is.null(b)) b[b$part == "cond", , drop = FALSE]
  comp <- if (!is.null(b)) b[b$part != "cond", , drop = FALSE]
  failed <- isTRUE(h$engine_nan) || isTRUE(h$loglik_na) || length(h$vcov_bad) > 0
  # 1. separation of the conditional model (a level or cell with no, or almost no, responses of one kind)
  if (NROW(cond)) {
    lab <- paste0(cond$term, " ", fmt(cond$estimate), " (SE ", ifelse(is.finite(cond$se), fmt(cond$se), "NaN"), ")")
    sp <- h$sparse
    kind <- if (is.null(h$kind)) "other" else h$kind
    complete <- !is.null(h$sep_dir)          # (rows where the fit runs to the boundary: pm_health_sep_rows())
    # (class probabilities of ordinal and multinomial fits keep their SEs: pm_separated_rows() is not applied to them)
    fit0 <- if (!is.null(model)) tryCatch(pm_fit(model), error = function(e) model)
    catfit <- kind == "ordinal" || inherits(fit0, c("multinom", "vglm"))
    na_rows <- !is.null(h$sep_dir)          # (complete separation: pm_separated_rows() gives NA, R/fit-health.R)
    cause <- switch(kind,
                    ordinal = "a level with all its responses in the lowest or highest classes",
                    cox = "a level with no events: monotone likelihood",
                    binomial = if (complete) "a level, cell or covariate range with no events or only events" else
                      "a level or cell with few events or few non-events",
                    count = if (complete) "a level or cell with no non-zero responses" else
                      "a level or cell with almost no non-zero responses",
                    "a level or cell whose fitted mean is pushed to the edge of its range")
    remedy <- switch(kind,
                     cox = "Combine or leave out those levels, or use Firth's penalised likelihood (coxphf) or a Bayesian fit.",
                     binomial = "Combine or leave out those levels, or use a penalised (Firth, brglm2) or Bayesian fit (brms).",
                     ordinal = "Combine classes or levels, or use a Bayesian fit (brms).",
                     "Combine or leave out those levels, or use a Bayesian fit (brms).")
    ref <- if (NROW(sp)) sp[sp$ref & sp$k > 0, , drop = FALSE]
    rows$boundary <- pm_advice("param_at_boundary", paste0(
      "Fitted values at the boundary of the parameter space (", cond$link[1], " link; ",
      if (complete) "complete separation" else "quasi-separation", ": ", cause, "): ",
      paste(utils::head(lab, 4), collapse = ", "), if (length(lab) > 4) ", ...", ". ",
      if (catfit) paste0("Their Wald SEs are meaningless: the SEs and p-values of the class probabilities and pairs ",
                         "that use them are not set to NA; read them as not estimable.") else
      if (na_rows) {
        it <- if (length(h$sep_label) > 1) "them" else "it"
        paste0("No finite estimate exists for ", paste(utils::head(h$sep_label, 4), collapse = ", "),
               " (the fit runs to infinity): results that use ", it, " have no SE, limits or p-value, and show their ",
               "limit (-Inf/+Inf; on the response scale the boundary, e.g. 0), or NA where it has no sign. Tests that ",
               "include ", it, " (anova, pm_joint, survival curves) are not valid.")
      } else
        paste0("Their Wald SEs are large and their p-values unreliable (a Wald test loses power as an estimate ",
               "nears the boundary: Hauck-Donner); compare by a likelihood-ratio test of refits."),
      if (NROW(sp <- sp[!paste(sp$factor, sp$level) %in% h$sep_label, , drop = FALSE])) paste0(" Few responses of one kind: ", paste(utils::head(paste0(
        sp$factor, " ", sp$level, " ", sp$k, " ", sp$what, " of ", sp$n), 4), collapse = ", "), "."),
      if (length(h$separated_smooths)) paste0(" The smooth(s) ", paste(h$separated_smooths, collapse = ", "),
        " of the separated level(s) are fitted to no information: their curves have no limits", "."),
      if (NROW(ref)) paste0(" ", ref$factor[1], "'s reference level ", ref$level[1], " is itself sparse (", ref$k[1],
        " ", ref$what[1], " of ", ref$n[1], "): every ", ref$factor[1], " coefficient is a difference from it, so ",
        "large values there reflect it."),
      " ", remedy), "caution")
  }
  # 2. a zero-inflation part or a dispersion at its bound: a row of its own (a caution when it is part of
  # a failed fit, else a note: the means are sound)
  if (NROW(comp)) {
    then <- paste0(if (NROW(cond)) " once the separation above is resolved,",
                   if (isTRUE(h$loglik_na)) " and compare the AIC of the refits (this fit has none)." else
                     " and compare AIC.")
    txt <- c(
      if (any(comp$part == "zi")) paste0(
        "The zero-inflation coefficient(s) ", paste(paste0(comp$term[comp$part == "zi"], " ",
                                                           fmt(comp$estimate[comp$part == "zi"])), collapse = ", "),
        " are at their bound (SE ", ifelse(is.finite(comp$se[comp$part == "zi"][1]), fmt(comp$se[comp$part == "zi"][1]),
                                         "NaN"), if (isTRUE(h$zi_explains)) paste0(
          "): the zero-inflation probability is 1 on the separated rows, so it explains their zeros and their ",
          "conditional means have no limit of one sign (NA). Simplify ziformula") else paste0(
          "): the data give no support for that component. Refit without it (ziformula = ~0)"), then),
      if (any(comp$part == "disp")) paste0(
        pm_disp_limit_text(comp[comp$part == "disp", ][1, ], fmt), then))
    rows$component <- pm_advice("component_at_boundary", paste(txt, collapse = " "), if (failed) "caution" else "note")
  }
  # 3. no likelihood at the estimates
  if (isTRUE(h$loglik_na)) {
    rows$loglik <- pm_advice("loglik_na", paste0(
      "logLik, AIC and BIC of this fit are NA: the likelihood cannot be evaluated at its estimates",
      if (!is.null(b)) " (parameters at the boundary above)", ". No comparison by AIC or likelihood-ratio test is ",
      "possible with this fit", if (!is.null(b)) "; refit after the changes above", "."), "caution")
  }
  # 4. the covariance
  if (length(h$vcov_bad)) {
    rows$vcov <- pm_advice("vcov_not_usable", pm_vcov_bad_text(h$vcov_bad), "caution")
  } else if (isTRUE(h$engine_nan)) {
    rows$engine <- pm_advice("vcov_engine_nan", paste0(
      "glmmTMB's own SEs are NaN: its Hessian, which includes the variance parameters, is not positive definite ",
      "(variances at 0", if (!is.null(b)) " and the parameters at the boundary named above", "). predictmeans uses ",
      "the covariance of the fixed and smooth coefficients given the variance estimates (as lme4 and SAS treat a ",
      "zero variance as known); it is finite", if (NROW(cond)) ", and reliable only for coefficients not named above",
      "."), "note")
  }
  rows$hard <- pm_hard_advice(h$hard)
  if (length(h$few_levels)) rows$few <- pm_advice("few_re_levels", pm_few_levels_text(h$few_levels), "note")
  a <- h$aliased
  # (a dropped interaction column is an empty cell or a nested factor: empty_cells / anova_empty_cells say so; this
  # line is for factors confounded in the data, or other collinear columns)
  if (!is.null(a) && !length(a$pairs) && all(grepl(":", a$terms, fixed = TRUE))) a <- NULL
  if (!is.null(a)) {
    rows$aliased <- pm_advice("aliased_fixed", paste0(
      "Coefficient(s) not estimable (aliased, dropped by the fit): ", paste(utils::head(a$terms, 4), collapse = ", "),
      if (length(a$terms) > 4) ", ...", ". ",
      if (isTRUE(a$pairs_said)) "The factors named in the warning on empty cells are confounded in the data. " else
        if (length(a$pairs)) pm_confounded_text(a$pairs) else
        "Some combinations of the fixed terms are not separated by the data. ",
      "Means and pairs that need them are NA or compared on common cells (column 'over')."), "note")
  }
  if (length(h$collinear)) {
    rows$collinear <- pm_advice("collinear_covariate", paste0(
      paste(utils::head(h$collinear, 3), collapse = ", "), if (length(h$collinear) > 3) ", ...",
      if (length(h$collinear) > 1) " are" else " is", " nearly collinear with the other fixed terms (such as a year ",
      "and its square): lme4's own estimates are less accurate then, above all a variance near 0 and the df that use ",
      "it. Centre the covariate, e.g. I(year - 2000), and refit."), "caution")
  }
  if (!is.null(h$gam_reml)) {
    rows$gam_reml <- pm_advice("gam_reml_aliased", paste0(
      "The design has empty cells or collinear terms, and mgcv's method = \"", h$gam_reml, "\" counts the ",
      "coefficients it cannot estimate: the smoothing parameters and SEs are slightly off (more in small data). ",
      "Refit with one factor for the cells, droplevels(interaction(A, B)), or without the collinear term."), "note")
  }
  rows$short <- pm_short_advice(h$short)
  rows
}

## ---- One wording per fact: the text builders shared by the rules of several front ends ----

## vcov_far_covariate: 'fun' of pm_hard_failed() (R/glmm-vcov.R), or NULL (no row)
pm_hard_advice <- function(fun) if (!is.null(fun)) pm_advice("vcov_far_covariate", pm_hard_text(fun), "caution")

## optimum_not_reached: 'short' of pm_fit_short() (R/glmm-vcov.R), or NULL (no row). 'fit': what the user calls the fit;
## 'args': other arguments of its update() (permlmer() compares ML fits).
pm_short_advice <- function(short, fit = "fit", args = "") {
  if (is.null(short)) return(NULL)
  if (!is.null(short$fun)) {                                  # (pm_ml_short(), R/glmm-vcov.R)
    return(pm_advice("optimum_not_reached", paste0(
      short$fun, "() ", if (is.na(short$gain)) "may have stopped" else "stopped", " short of the maximum likelihood",
      if (!is.na(short$gain)) paste0(": its log-likelihood is about ", signif(short$gain, 2), " below it"),
      ". These results are those of the fit as given; ", if (short$hard) paste0(
        "centre or rescale the covariate that is far from 0 (such as a year) or in very large or small units, e.g. ",
        "I(year - 2000), and refit: the model is the same.") else
        "refit it with more iterations or a stricter tolerance (see 'control' in its help)."), "caution"))
  }
  crit <- if (short$reml) "REML" else "maximum likelihood"
  ll <- function(x) format(round(x, 3), nsmall = 3)
  pm_advice("optimum_not_reached", paste0(
    "lmer() stopped short of the ", crit, " optimum: log-likelihood ", ll(short$fit), ", but ", ll(short$best),
    " is reached by searching on (lme4 can stop too early at a correlation of +-1, or with a random slope in very ",
    "large or small units or far from 0, such as years). These results are those of the fit as given; better ",
    "refit it: update(", fit, ", ", args,
    "start = c(", paste(short$start, collapse = ", "), ")", if (!is.null(short$control)) paste0(", control = ",
      paste(trimws(deparse(short$control, 500L)), collapse = " ")), ")",
    if (isTRUE(short$stay)) " (lme4 then warns of its iteration limit: the start is the optimum, no search needed)",
    "."),
    "caution")
}

## component_at_boundary: the dispersion of a glmmTMB fit at the limit without overdispersion (pm_tmb_disp_limit(),
## R/adapter.R; 'comp': its row, the family in 'term')
pm_disp_limit_text <- function(comp, fmt) {
  fam <- comp$term
  to <- if (fam == "betabinomial") "binomial" else "Poisson"
  paste0(if (grepl("nbinom1", fam)) "The nbinom1 dispersion goes to zero (log dispersion " else
           if (fam == "betabinomial") "The beta-binomial precision goes to infinity (log precision " else
             "The negative binomial size goes to infinity (log size ", fmt(comp$estimate),
         "): there is no overdispersion and the model reduces to a ", to, ". Refit with family = ",
         if (startsWith(fam, "truncated_")) "truncated_", tolower(to))
}

## singular_fit; 'consequence': what the singular fit means for this result
pm_singular_text <- function(consequence = "SEs and df treat it as known") {
  paste0("The fit is singular (a variance estimated as zero or a correlation as +-1): ", consequence,
         ". Consider simplifying the random effects.")
}

## variance_at_zero; 'which': the groups (or NULL); 'consequence': what it means for this result; 'test': varcomp() has
## a test for this class (pm_vc_engine())
pm_zero_var_text <- function(which = NULL, consequence, test = TRUE) {
  paste0("A variance", if (length(which)) paste0(" of ", paste(which, collapse = ", ")), " is estimated as zero (or a ",
         "correlation as +-1): ", consequence, ". ", if (test) "Test it with varcomp(test = TRUE) or simplify" else
           "Consider simplifying", " the random effects.")
}

## nonestimable_means; 'n' rows of 'what' are NA
pm_nonestimable_text <- function(n, what = "mean(s)", extra = NULL) {
  paste0(n, " ", what, " cannot be estimated (NA): the data do not identify them under this model.",
         if (!is.null(extra)) paste0(" ", extra))
}

## The reason of NA means of a gam with a soap-film smooth (bs = "so"): mgcv's basis is NA outside the boundary,
## so a reference point there (e.g. the covariates' means in a horseshoe) gives NA without a word. NULL otherwise.
pm_soap_na_text <- function(model, how = "covariate = c(...)") {
  sm <- if (inherits(model, "gam")) model$smooth
  so <- Filter(function(s) inherits(s, "soap.film"), sm)
  if (!length(so)) return(NULL)
  paste0("A soap-film smooth (", paste(vapply(so, function(s) s$label, ""), collapse = ", "), ") is NA outside its ",
         "boundary: points there (the covariates' means by default) cannot be predicted. Give values inside the ",
         "boundary (", how, ").")
}

## pointwise_regions; 'what': the regions of what
pm_pointwise_text <- function(what = "the curves differ", over = "curve") {
  paste0("The regions where ", what, " come from pointwise limits: over a whole ", over, " some will be by chance. ",
         "band = \"simultaneous\" controls the error over the ", over, ".")
}

## bias_adjust; 'subject': what is back-transformed; 'typical': a typical cluster (else a median); 'sigma': the
## model's random terms cannot be averaged over by the package; 'several': several responses, each with its variance
pm_bias_text <- function(subject, typical, sigma = FALSE, several = FALSE) {
  paste0(subject, " the ", if (typical) "response of a typical cluster (random effects at zero)" else
    paste("median of", if (several) "each" else "the",
          "response for one observation (also the geometric mean for a log)"),
    ", not the mean. If the mean on the original scale is wanted (totals, averages to report), ",
    if (several) "fit each response on its own and ", "use bias_adjust = TRUE",
    if (sigma) " with 'sigma' (its random terms cannot be averaged over by the package)", ".")
}

## extrapolation; 'vars': the covariates; 'consequence': what the model does there
pm_extrapolation_text <- function(vars, what, consequence, remedy) {
  paste0(what, " beyond the range of the data for ", paste(vars, collapse = ", "), ": ", consequence, "; ", remedy, ".")
}

## empty_cells: the means 'aff' (labels) average over the observed cells only
pm_advice_empty_cells <- function(aff) {
  pm_advice("empty_cells", paste0(
    "Some means average over the observed cells only (empty cells): ", paste(utils::head(aff, 5), collapse = ", "),
    if (length(aff) > 5) ", ...", ". They are not comparable with the others as averages; their pairs are ",
    "compared on common cells (column 'over')."), "caution")
}

## contrast_common_cells (contrastmeans, pm_joint, Bayesian contrasts); 'which': the contrasts concerned (optional)
pm_common_cells_advice <- function(which = NULL) {
  pm_advice("contrast_common_cells", paste0(
    "Contrasts or tests with means over empty cells use only the cells their means all have (column 'over'; ",
    "\"none\": no cell in common, NA)", if (length(which)) paste0(": ", paste(utils::head(which, 5), collapse = ", ")),
    "."), "note")
}

## The one wording of few_re_levels (fit health, varcomp(), se_ranef()); 'few': level counts named by group;
## 'extra': what else the reader should know in that result
pm_few_levels_text <- function(few, extra = NULL) {
  paste0("Few levels for ", paste0(names(few), " (", few, ")", collapse = ", "), ": its variance is poorly estimated ",
         "(often as zero)", if (!is.null(extra)) paste0(", ", extra), "; consider it as a fixed effect if its levels ",
         "are of interest.")
}

## The text of vcov_not_usable. (No stop: the means keep their numbers and their SEs are NaN, which says "not
## computable"; a saturated model, for one, has valid means and no residual df.)
pm_vcov_bad_text <- function(terms) {
  paste0("The covariance of the coefficients has no finite SE for ", paste(utils::head(terms, 4), collapse = ", "),
         if (length(terms) > 4) ", ...", " (no residual df, or the fit's Hessian is not positive definite): the SEs, ",
         "limits and tests that use them are NaN. Simplify the model (fewer terms, random part, rare levels), or ",
         "centre covariates with large values (year - 2000), and refit.")
}

## A plot of a result whose fit has a fit-health caution says so in its caption (plots carry no other advice): the
## caption text, or NULL. gaps = TRUE (curves): also points without an estimate (NA), which leave gaps.
pm_advice_plot_caption <- function(x, marks = TRUE, gaps = FALSE) {
  a <- pm_advice_get(x)
  a <- a[a$level == "caution" & a$id %in% c("param_at_boundary", "vcov_not_usable", if (gaps) "nonestimable_means"), ,
         drop = FALSE]
  if (!nrow(a)) return(NULL)
  # (what the plot shows: rows of this result without limits because of separation (NA, not the NaN of an unusable
  # covariance, with an estimate); else wide limits and unreliable Wald p-values)
  # (estimates at their limit -Inf/+Inf, pm_separated_apply(): drawn at the edge as open triangles)
  tabs <- list(x$means, x$pairs, x$slopes)
  nolim <- function(t) is.data.frame(t) && !is.null(t$std.error) && !is.null(t$estimate) &&
    any(is.na(t$std.error) & !is.nan(t$std.error) & (is.finite(t$estimate) | is.infinite(t$estimate)))
  inf <- function(t) is.data.frame(t) && !is.null(t$estimate) && any(is.infinite(t$estimate))
  sep <- any(vapply(tabs, nolim, logical(1)))
  txt <- c(param_at_boundary = if (sep) paste0("complete separation: no limits where no maximum likelihood estimate ",
                                                "exists", if (any(vapply(tabs, inf, logical(1))))
                                                  paste0("; estimates at their limit (on the response scale the boundary, on the link scale ",
                                                         if (marks) "-Inf/+Inf: triangles at the edge)" else "-Inf/+Inf: not drawn)"))
           else "fitted values at the boundary in this fit: limits may be wide, Wald p-values unreliable",
           vcov_not_usable = "the covariance is not usable",
           nonestimable_means = "points without an estimate (NA) leave gaps in the curves")
  paste0("Caution: ", paste(txt[a$id], collapse = "; "), " (advice())")
}

pm_advice_common <- function(model, df, ntests, adj, what = "pairs", df_cases = NULL, singular = TRUE,
                             vcov = "model", component = NA_character_, health = TRUE) {
  lim <- pm_advice_limits
  # (health: TRUE to check the fit here, FALSE not to, or findings already made by pm_fit_health())
  rows <- if (is.list(health)) pm_health_advice(model, health) else if (isTRUE(health)) pm_health_advice(model) else
    list()
  rows$foreign <- pm_advice_foreign(model)
  rows$gam_lp <- pm_advice_gam_lp(model, component, has_mean_type = what %in% c("pairs", "curves"))
  rows$vglm <- pm_advice_vglm_normal(model)                      # (R/multi-response.R)
  rows$mmrm_kr <- pm_advice_mmrm_kr(model, user_vcov = !identical(vcov, "model"))
  rows$clmm_link <- pm_advice_clmm_link(model)                   # (R/ordinal-engines.R)
  rows$sommer <- pm_advice_sommer(model, df, user_vcov = !identical(vcov, "model"))
  rows <- c(rows, pm_advice_dwreml(model, df))
  rows$gee <- pm_advice_gee_clusters(model, user_vcov = !identical(vcov, "model"))
  rows$surv <- pm_advice_survival(model, user_vcov = !identical(vcov, "model"))
  rows$od <- pm_advice_overdisp(model, df, df_cases)
  if (singular && isTRUE(pm_singular(model))) {
    rows$sing <- pm_advice("singular_fit", pm_singular_text(), "caution")
  }
  d <- df[is.finite(df)]
  if (length(d) && min(d) < lim$min_df) {
    rows$df <- pm_advice("small_df", paste0(
      "Few degrees of freedom (", format(signif(min(d), 3)), "): intervals are wide and p-values depend on the ",
      "df method; report it (df_method) and interpret with care."), "note")
  }
  if (ntests >= lim$many_tests && identical(adj, "none")) {
    rows$many <- pm_advice("many_tests_unadjusted", paste0(
      ntests, " ", what, " tested without adjustment: some will be significant by chance. If they are a family, ",
      "use adj = \"holm\" (any design) or \"tukey\"/\"mvt\" (all pairs)."), "note")
  }
  rows
}

## A gam with several linear predictors (gaulss, gammals, twlss, ziplss, ...): what the means are
## (pm_basis.gam(), pm_linkinv.gam(), pm_ziplss_overall()); 'component' the settings' (ziplss "overall").
pm_advice_gam_lp <- function(model, component = NA_character_, has_mean_type = FALSE) {
  if (!inherits(model, "gam") || !isTRUE(model$family$nlp > 1)) return(NULL)
  fam <- model$family$family
  k <- pm_gam_lp(model)
  if (k > 1) {
    lk <- model$family$link[k]
    scale <- if (identical(fam, "multinom")) {
      paste0("the log odds of class ", k, " against class 0")
    } else if (identical(fam, "Multivariate normal")) {
      paste0("the mean of response ", k)
    } else if (identical(fam, "ziplss")) {
      "the complementary log-log of the probability of presence (mgcv names both links 'identity')"
    } else if (is.character(lk) && nzchar(lk)) {
      paste0("on its own scale (link '", lk, "' in mgcv's terms)")
    } else "on its own scale"
    return(pm_advice("gam_first_predictor", paste0(
      "The '", fam, "' family has ", model$family$nlp, " linear predictors: the means are of predictor ", k,
      " (mean_type = \"lp", k, "\"): ", scale, ", not back-transformed; see mgcv's help for ", fam, "()."), "note"))
  }
  # ("lp2", ... is offered by every front end of a gam; "overall" by predictmeans() and covariatemeans() only)
  mt <- function(s) if (has_mean_type) s else ""
  what <- switch(fam,
    twlss = "the first (log mean), back-transformed with exp to the mean of the response; the power and scale predictors are not in them",
    gammals = "the first (log mean), back-transformed with exp to the mean of the response; the scale predictor is not in them",
    ziplss = if (identical(component, "overall")) {
      "the means of the response, p lambda / (1 - exp(-lambda)), from both predictors (as predict(type = \"response\")); 'estimate' is their log, the pairs their ratios"
    } else {
      paste0("the first: the log of the Poisson parameter of the counts given presence, not the mean of the response",
             mt("; mean_type = \"overall\" gives that"))
    },
    multinom = paste0("the first: the log odds of class 1 against class 0, not class probabilities ",
                      "(mean_type = \"lp2\", ... gives the other classes)"),
    "Multivariate normal" = "of the first response only (mean_type = \"lp2\", ... gives the others)",
    paste0("the first (the location) on its own scale; the others (scale, shape) are not in them ",
           "(mean_type = \"lp2\", ... gives them)"))
  pm_advice("gam_first_predictor", paste0("The '", fam, "' family has ", model$family$nlp,
                                          " linear predictors: the means are ", what, "."), "note")
}

## A class handled through emmeans or marginaleffects (R/foreign.R): where the basis and the df come from.
pm_advice_foreign <- function(model) {
  if (!inherits(model, "pm_foreign")) return(NULL)
  fb <- attr(model, "pm_foreign")
  how <- if (fb$source == "emmeans") {
    paste0("emmeans' linear basis", if (!is.null(fb$mode)) paste0(" (mode = \"", fb$mode, "\")"), "; df: ", fb$df_label)
  } else {
    "the derivatives of marginaleffects' link-scale predictions (checked linear); df: the model's residual df, else z"
  }
  pm_advice("foreign_basis", paste0(
    "Class '", fb$class, "' has no adapter in predictmeans: the means and SEs use ", how, ".",
    if (isTRUE(fb$offset)) " The offset is left out (0), as for every class; emmeans adds its mean, so its means differ.",
    if (!is.null(fb$link_unknown)) paste0(" The means are on the '", fb$link_unknown, "' link scale: its inverse is not known, so there is no back-transformation.")),
    "note")
}

## An mmrm fit with mmrm's default Kenward-Roger covariance (vcov = "Kenward-Roger"), when the SEs use it (no user
## 'vcov'): against SAS PROC MIXED (test-mmrm-betareg.R) it differs from DDFM=KR, which "Kenward-Roger-Linear" equals.
pm_advice_mmrm_kr <- function(model, user_vcov = FALSE) {
  if (user_vcov || !inherits(model, "mmrm") || !identical(model$vcov, "Kenward-Roger")) return(NULL)
  pm_advice("mmrm_kr_parametrisation", paste(
    "The SEs use mmrm's default Kenward-Roger covariance, which differs from SAS DDFM=KR; refit with",
    "vcov = \"Kenward-Roger-Linear\" for the standard adjustment."), "note")
}

## Joint tests of mmrm fits with an unstructured covariance and few subjects: the F statistic is Hotelling's T^2 over
## its df, judged without the factor (nu - k + 1)/nu and the df nu - k + 1, nu the between-subject error df and k the
## number of independent contrasts within subjects ('k' of each test: pm_mm_k_term(), pm_mm_k_contrasts(); k = 1, an arm
## effect over the visits, is exact). The level follows: 8.7% for 3 df with 14 subjects, 13.6% with residual df;
## simulated 9.0 and 14.2 (dev/sim-mmrm/joint-methods.R, complete data); the empirical covariance is worse (13.8%), the
## jackknife one holds the level. toep, toeph, ad, adh: 8-11% with 10-14 subjects; cs, csh and ar1 5-7%, no advice.
## 'df2': the denominator df used. 'fixed': the covariance held at the fit (permmodels(refit = FALSE)), as if known.
pm_advice_mmrm_joint <- function(model, q, k, df2 = NULL, fixed = FALSE) {
  if (!inherits(model, "mmrm") || is.null(k)) return(NULL)
  method <- pm_mmrm_method(model)
  emp <- !fixed && identical(model$vcov, "Empirical")
  if (!fixed && (method == "Kenward-Roger" || identical(model$vcov, "Empirical-Jackknife"))) return(NULL)
  use <- which(is.finite(q) & q >= 2)
  if (!length(use)) return(NULL)
  td <- model$tmb_data
  type <- model$formula_parts$cov_type
  N <- td$n_subjects
  if (type == "us") {
    nu <- N - ceiling(length(model$beta_est)/td$n_visits)
    d2 <- if (fixed) rep(Inf, length(q)) else if (method == "Satterthwaite") rep(max(nu, 1), length(q)) else
      rep_len(df2, length(q))
    level <- vapply(use, function(i) {
      if (nu <= k[i]) return(1)
      stats::pf(stats::qf(0.95, k[i], d2[i]) * (nu - k[i] + 1)/nu, k[i], nu - k[i] + 1, lower.tail = FALSE)
    }, 0)
    i <- which.max(level)
    if (!isTRUE(level[i] >= pm_advice_limits$mmrm_level)) return(NULL)
    how <- if (level[i] > 0.5) "far more than 5%" else
      paste0(if (emp) "more than ", "about ", round(100 * level[i]), "%, more with missing visits,")
  } else {
    use <- use[k[use] >= 2]
    if (!length(use) || !type %in% c("toep", "toeph", "ad", "adh") || N >= pm_advice_limits$mmrm_subjects) return(NULL)
    i <- which.max(q[use])
    how <- "8 to 11% (simulation with 10 to 14 subjects)"
  }
  pm_advice("mmrm_few_subjects", paste0(
    if (fixed) "Permutation tests with the covariance held fixed (refit = FALSE)" else
      paste0("Joint tests with ", method, " df", if (emp) " and the empirical covariance"), ", ", N,
    " subjects and this covariance structure (", type, ") reject ", how, " of true null hypotheses at the 5% level ",
    "(terms with ", q[use][i], " df). Use ",
    if (fixed) "refit = TRUE (the default)." else paste0(
      "mmrm(method = \"Kenward-Roger\", vcov = \"Kenward-Roger-Linear\"), or bootmodels() or permmodels()."),
    if (fixed || method == "Satterthwaite") " t tests of single differences are little affected."), "caution")
}

## Random terms whose covariate is a numeric matrix of several columns in a group of one level: a spline or spatial
## basis given as Z, as in lme(random = list(one = pdIdent(~ Z - 1))), lmer or glmmTMB (0 + Z | one), sommer
## vsm(ism(Z)). predictmeans sees the fixed part only, so a curve of x is its linear part, not the smooth: 0.18 and
## -0.41 where the truth was 1 and -1 (dev/review-splines-other-classes.md, P3). A matrix in a group of several
## levels (random regression, (0 + poly(x, 2) | id)) is a subject's deviation from the fixed curve: not flagged.
## Returns the names of those covariates, with attr "groups" their one-level groups (none for semireg fits, whose
## smooths predictmeans reads).
pm_matrix_random <- function(model) {
  none <- structure(character(0), groups = character(0))
  if (inherits(model, "semerMod")) return(none)
  # sommer: each random term's columns of W = [X Z] (fit$partitions); a basis has several columns and values
  # other than 0 and 1 (a factor's block is an indicator), and one variable (a random slope, x by g, has two)
  if (inherits(model, "mmes") && is.list(model$partitions) && !is.null(model$W)) {
    out <- vapply(names(model$partitions), function(nm) {
      r <- model$partitions[[nm]]
      v <- setdiff(all.vars(str2lang(nm)), c("vsm", "ism", "dsm", "usm", "atr", "csm"))
      if (!length(r) || r[1, 2] <= r[1, 1] || length(v) != 1) return(NA_character_)
      B <- model$W[, r[1, 1]:r[1, 2], drop = FALSE]
      x <- if (methods::is(B, "sparseMatrix")) methods::as(B, "CsparseMatrix")@x else as.vector(B)
      if (all(x %in% c(0, 1))) NA_character_ else v
    }, character(1))
    return(structure(unname(out[!is.na(out)]), groups = character(0)))
  }
  # the random terms as (variables, group): lme's reStruct by group; lme4/glmmTMB bars anywhere in the formula
  # (also inside glmmTMB's homdiag(), us(), ...)
  bars <- function(e) {
    if (!is.call(e)) return(list())
    if (identical(e[[1]], as.name("|")) || identical(e[[1]], as.name("||"))) {
      return(list(list(vars = all.vars(e[[2]]), group = paste(deparse(e[[3]]), collapse = ""))))
    }
    do.call(c, lapply(as.list(e)[-1], bars))
  }
  trm <- tryCatch({
    if (inherits(model, c("merMod", "glmmTMB"))) {
      f <- stats::formula(model)
      bars(f[[length(f)]])
    } else if (inherits(model, "lme")) {
      rf <- stats::formula(model$modelStruct$reStruct)
      lapply(names(rf), function(g) list(vars = all.vars(rf[[g]]), group = g))
    } else list()
  }, error = function(e) list())
  ng <- pm_check_re_levels(model)
  one <- vapply(trm, function(t) isTRUE(ng[t$group] == 1), logical(1))
  trm <- trm[one]
  if (!length(trm)) return(none)
  dat <- tryCatch(if (inherits(model, c("merMod", "glmmTMB"))) stats::model.frame(model) else pm_get_data(model),
                  error = function(e) NULL)
  env <- tryCatch(environment(stats::formula(model)), error = function(e) NULL)
  if (!is.environment(env)) env <- globalenv()
  is_mat <- function(v) {
    x <- if (is.data.frame(dat) && v %in% names(dat)) dat[[v]] else
      tryCatch(get(v, envir = env), error = function(e) NULL)
    is.matrix(x) && is.numeric(x) && ncol(x) > 1
  }
  hit <- lapply(trm, function(t) Filter(is_mat, t$vars))
  keep <- lengths(hit) > 0
  if (!any(keep)) return(none)
  structure(unique(unlist(hit[keep])), groups = unique(vapply(trm[keep], `[[`, "", "group")))
}

## smooths_left_out: the mixed model inside a semireg() fit (fit$semer) has its smooths as random effects, so every
## front end holds them at 0 (pm_sr_semer_smooths(), R/semireg-engine.R). 'what': "means", "contrasts", "tests" (of
## 'vars', the
## variables of the term), "curves" or "slopes" (along 'covariate'). A caution where the result leaves out something the
## fit estimated: differences between levels that have curves of their own, curves and slopes along the covariate of a
## smooth. A note for means under a common smooth: their differences are right (contrasts and tests: no advice).
pm_advice_semer <- function(model, what = "means", vars = character(0), covariate = NULL, weights = "equal") {
  sm <- attr(model, "semireg_smooths")$smooths
  if (!length(sm)) return(NULL)
  lab <- function(k) {
    l <- vapply(sm[k], `[[`, "", "label")
    paste0(if (length(l) > 1) "the smooths " else "the smooth ", paste(utils::head(l, 3), collapse = ", "),
           if (length(l) > 3) ", ...", if (length(l) > 1) " are" else " is")
  }
  say <- function(k, text, level) pm_advice("smooths_left_out", paste0(
    "This model is the mixed model inside a semireg() fit (fit$semer): ", lab(k), " left out (held at 0), ", text,
    " Use the semireg() fit itself: ", switch(what, means = "predictmeans(fit, ...)",
                                              contrasts = "contrastmeans(fit, ...)",
                                              tests = "pm_joint(fit, ...)", slopes = "semipred(fit, ..., deriv = 1)",
                                              "semipred(fit, ...)"), "."), level)
  if (what %in% c("curves", "slopes")) {
    along <- vapply(sm, function(s) any(covariate %in% s$x), logical(1))
    if (any(along)) return(say(along, paste0("so these ", what, " are only the fixed (straight-line) part, not the ",
                                             "fitted curves."), "caution"))
    if (what == "slopes") return(NULL)
  }
  # (weights that differ between the levels compared also average the curves of a 'by' factor differently)
  own <- !(is.character(weights) && weights[1] %in% c("equal", "proportional"))
  diff <- vapply(sm, function(s) any(vars %in% s$vars) || (own && s$by), logical(1))
  if (any(diff)) {
    v <- intersect(vars, unlist(lapply(sm[diff], `[[`, "vars")))
    if (!length(v)) v <- vars
    return(say(diff, paste0("so ", switch(what, means = "the means are not on the fitted curves, and ", curves =
      "the curves do not include it, and ", ""), "differences between levels of ", paste(v, collapse = ", "),
      " leave out how the shapes of their curves differ."), "caution"))
  }
  if (what %in% c("contrasts", "tests")) return(NULL)
  say(rep(TRUE, length(sm)), paste0("so the ", what, " are not at the fitted values; differences between them do not ",
                                    "depend on it."), "note")
}

## Contrasts and tests of a predictmeans() result: the result's own cautions on its comparisons that need the model
pm_result_cautions <- function(x) {
  a <- pm_advice_get(x)
  a[a$id %in% c("smooths_left_out", "gam_residual_df") & a$level == "caution", , drop = FALSE]
}

## The advice for those fits: 'kind' "means" (the term held at 0: a note) or "curves"/"slopes" (the fixed part only:
## a caution); 'covariate' the curve's.
pm_advice_matrix_random <- function(model, kind = "means", covariate = NULL) {
  z <- pm_matrix_random(model)
  if (!length(z)) return(NULL)
  lab <- paste0("The random term", if (length(z) > 1) "s " else " ", paste(z, collapse = ", "),
                if (length(z) > 1) " use numeric matrices" else " uses a numeric matrix", " (a spline or spatial basis?)")
  if (kind == "means") {
    return(pm_advice("random_matrix", paste0(lab, ": the means hold ", if (length(z) > 1) "them" else "it",
      " at 0, so they are not the fitted surface at a point; differences between means do not depend on it."), "note"))
  }
  x <- if (length(covariate)) paste0("'", covariate[1], "'") else "the covariate"
  pm_advice("random_matrix", paste0(lab, ": predictmeans sees only the fixed part, so if it is a spline of ", x, " these ",
    kind, " are only the fixed (straight-line) part, not the fitted smooth. Fit the smooth with semireg() or ",
    "mgcv::gam() (s(", sub("^'(.*)'$", "\\1", x), ")) for ", kind, " that include it."), "caution")
}

## A sommer fit (R/adapter-sommer.R): z tests when a random term is not made of factors (no containment df); with
## containment df, SEs without a Kenward-Roger adjustment when the groups of a random term are unbalanced and the
## df are few (under 30), where the unadjusted SEs are too small.
pm_advice_sommer <- function(model, df, user_vcov = FALSE) {
  if (!inherits(model, c("mmes", "mmer"))) return(NULL)
  re <- pm_sommer_random(model)
  if (is.null(re)) {
    return(pm_advice("sommer_df", paste(
      "A random term of the sommer fit is not made of factors (a covariate, a spline): predictmeans has no df for",
      "it, so the tests are z tests, too liberal with few groups. lme4::lmer() or nlme::lme() with the same model",
      "give Kenward-Roger df."), "caution"))
  }
  d <- df[is.finite(df)]
  if (user_vcov || !length(d) || min(d) >= 30) return(NULL)
  dat <- pm_data(model)
  unbal <- any(vapply(re, function(e) {
    n <- table(droplevels(interaction(dat[e$vars], drop = TRUE)))
    length(unique(n)) > 1
  }, logical(1)))
  if (!unbal) return(NULL)
  pm_advice("sommer_df", paste0(
    "The SEs are the sommer fit's, with no Kenward-Roger adjustment for the estimated variances; with unbalanced ",
    "groups and few df (", format(signif(min(d), 3)), ", containment) they can be too small. lme4::lmer() with the ",
    "same model gives Kenward-Roger SEs and df."), "note")
}

## A dwreml fit (R/adapter-dwreml.R): variance parameters that had not converged (the step left is over 2% of a standard
## error; a smaller one moves the SEs by about 1% at most), and tests without the Kenward-Roger adjustment (residual df
## asked for, or z because no df could be computed), unless the model has only sigma^2 to estimate, where the residual
## df are right. 'ask': the argument that gives Kenward-Roger tests.
pm_advice_dwreml <- function(model, df, ask = "df_method = \"auto\"") {      # ('df' NULL: varcomp(), se_ranef(), ...)
  if (!inherits(model, "dwreml")) return(NULL)
  rows <- list()
  if (pm_dw_unfinished(model) > 0.02) {
    rows$dwreml_conv <- pm_advice("not_converged", paste(
      "The likelihood of the dwreml fit had converged, its variance parameters not:",
      if (is.null(df)) "estimates and SEs" else "SEs and df", "can still change.",
      "Refit from where it stopped: fit <- update(fit)."), "caution")
  }
  cor <- names(model$vparameters)[pm_dw_at_bound(model) & model$vparameters.type == "R"]
  cor <- cor[!grepl("!(lambda|omega)", cor)]                          # (weights of relationship matrices: hm(), vw())
  if (length(cor)) {
    rows$dwreml_cor <- pm_advice("correlation_at_bound", paste0(
      "The correlation ", paste0("'", cor, "'", collapse = ", "), " stopped at dwreml's bound (",
      paste(signif(model$vparameters[cor], 3), collapse = ", "), ") and counts as known: ",
      if (is.null(df)) {
        "it has no SE or interval, and the SEs of other results do not allow for it. "
      } else paste("tests between the units it links (e.g. between subjects, for a correlation over time) have far too",
                   "many df. "),
      "Refit with other starting values, or with a random term for the unit and a simpler residual structure."),
      "caution")
  }
  if (!length(pm_dw_free(model)) || !length(df)) return(rows)
  # (infinite df that Kenward-Roger or Satterthwaite computed, sigma2 being given, are right)
  z <- all(is.infinite(df)) && !length(pm_dw_entry(model)$kr)
  if (z || isTRUE(all(df == pm_model_df(model)))) {
    rows$dwreml_df <- pm_advice("dwreml_df", paste0(
      if (z) "z tests" else "Residual df", " and unadjusted SEs: neither allows for the estimated variances and ",
      "correlations, so p-values are too small, most for effects tested between blocks or sites. ",
      ask, " gives Kenward-Roger SEs and df", if (z) " when they can be computed", "."), "caution")
  }
  rows
}

## Slopes of a scam fit's shape-constrained smooth (coefficients exponentiated: fit$p.ident) of the covariate, where a
## slope is within 2 SE of 0, the edge of its constraint (a flat stretch): the normal limits covered 74% (95%
## nominal) next to a flat stretch, against 93-98% elsewhere and 99% for gam (dev/sim-scam/results.md).
pm_advice_scam_constraint <- function(model, covariate, slopes) {
  if (!inherits(model, "scam") || !length(model$p.ident)) return(NULL)
  con <- vapply(model$smooth, function(sm) covariate %in% sm$term && any(model$p.ident[sm$first.para:sm$last.para]),
                logical(1))
  if (!any(con)) return(NULL)
  ok <- slopes$estimable & is.finite(slopes$std.error) & slopes$std.error > 0
  if (!any(abs(slopes$estimate[ok]) < 2 * slopes$std.error[ok])) return(NULL)
  pm_advice("scam_constraint", paste0(
    "A slope of the shape-constrained smooth of ", covariate, " is within 2 SE of 0, the edge of its constraint (a ",
    "flat stretch): there its normal limits cover poorly (74% for 95% in a simulation). Read them as rough, or ",
    "bootstrap the fit."), "caution")
}

## A GEE fit (geepack::geeglm, gee::gee) with few clusters: its sandwich SEs have no small-sample correction and are
## too small; with the residual df or z tests a 5% test rejected 17.0% / 18.2% (6 clusters), 10.8% / 11.5% (10),
## 7.6% / 7.9% (20), 5.7% (40) (dev/sim-cluster-df/results.md). Said below 40 clusters, when the SEs are its own.
pm_advice_gee_clusters <- function(model, user_vcov = FALSE) {
  if (user_vcov || !inherits(model, "gee") || is.null(model$id)) return(NULL)
  G <- length(unique(model$id))
  if (G >= pm_advice_limits$gee_clusters) return(NULL)
  pm_advice("gee_few_clusters", paste0(
    "GEE with ", G, " clusters: its sandwich SEs are too small with fewer than about ", pm_advice_limits$gee_clusters,
    " clusters (in a simulation of normal data with 10 clusters a 5% test rejected 11%). Fit lm()/glm() with ",
    "vcov = ~ cluster (CR1 with clusters - 1 df), or a mixed model."), "caution")
}

## Survival models (R/adapter-survival.R): a Cox model without a frailty (working independence) estimates marginal
## hazard ratios and coxph(cluster = ) gives them robust (sandwich) SEs; the sandwich changes only the SEs
## (outside review 2026-12-10). A frailty or random effect makes the ratios conditional on it.
pm_advice_survival <- function(model, user_vcov = FALSE) {
  if (!inherits(model, c("coxph", "coxme", "survreg"))) return(NULL)
  g <- if (!inherits(model, "survreg")) pm_surv_groups(model)
  if (length(g)) {
    plain <- identical(make.names(g[1]), g[1])          # (a nested coxme term such as inst/ward has no simple call)
    return(pm_advice("survival_model", paste0(
      "Hazard ratios are conditional on the ", paste(g, collapse = " and "), if (length(g) > 1) " effects" else " effect", " (a typical cluster), not ",
      "marginal", if (plain) paste0("; a model without it, coxph(..., cluster = ", g[1], "), gives marginal ones ",
                                   "(working independence) with robust SEs"),
      "."), "note"))
  }
  if (!user_vcov && !is.null(model$naive.var)) {
    cl <- c(deparse(model$call$cluster), pm_surv_special_vars(model, "cluster"))
    cl <- setdiff(cl, "NULL")
    ratio <- if (inherits(model, "survreg")) "time ratios" else "hazard ratios"
    return(pm_advice("survival_model", if (length(cl)) paste0(
      "SEs are robust (sandwich) by ", cl[1], ": the ", ratio, " are marginal (working independence, no frailty); ",
      "the sandwich changes only their SEs (the model-based ones would ignore the clustering).") else paste0(
      "SEs are robust (sandwich) per observation (robust = TRUE without a cluster)."), "note"))
  }
  NULL
}

## average = "response": the means shown average the back-transformed cells, but the pairs' ratios (odds ratios) are
## exp of the model-scale differences. Said only where they differ from the ratios (odds ratios) of the means shown:
## an effect that is not the same in every cell averaged over (outside review 2026-12-21, item 5).
pm_advice_ratio_scale <- function(parts) {
  s <- parts$settings
  m <- parts$means
  p <- parts$pairs
  if (!identical(s$average, "response") || !is.data.frame(p) || is.null(m$response)) return(NULL)
  rcol <- intersect(c("ratio", "odds.ratio"), names(p))[1]
  vars <- intersect(strsplit(s$modelterm, ":", fixed = TRUE)[[1]], names(m))
  if (is.na(rcol) || !length(vars)) return(NULL)
  lab <- do.call(paste, c(lapply(m[vars], as.character), sep = ":"))
  r1 <- m$response[match(p$level1, lab)]
  r2 <- m$response[match(p$level2, lab)]
  odds <- function(x) x / (1 - x)
  shown <- if (rcol == "ratio") r1 / r2 else odds(r1) / odds(r2)
  d <- abs(p[[rcol]] / shown - 1)
  k <- which(is.finite(d) & d > 1e-6)
  if (!length(k)) return(NULL)
  k1 <- k[which.max(d[k])]
  what <- if (rcol == "ratio") "ratios" else "odds ratios"
  pm_advice("ratio_model_scale", paste0(
    "average = \"response\": the ", what, " of the pairs are of the model-scale means (", p$level1[k1], " vs ",
    p$level2[k1], ": ", format(signif(p[[rcol]][k1], 4)), "; of the means shown: ", format(signif(shown[k1], 4)),
    "); for the latter, divide the response means.",
    if (identical(attr(s$equivalence, "scale"), "ratio")) paste0(" The ratio margins test the ", what, " of the pairs.")),
    "note")
}

## Class probabilities of a Bayesian ordinal fit: each is the posterior median of one class's probability, and the
## medians of a mean need not sum to 1 (each draw's probabilities do). Said only when some mean's sum is further from 1
## than pm_advice_limits$bayes_prob_sum (outside review 2026-12-21). 'probs': the probs table (pm_bayes_probs()).
pm_advice_bayes_prob_sum <- function(probs) {
  if (!is.data.frame(probs) || !identical(attr(probs, "what"), "prob") || !"class" %in% names(probs)) return(NULL)
  vars <- names(probs)[seq_len(match("class", names(probs)) - 1L)]
  key <- if (length(vars)) do.call(paste, c(lapply(probs[vars], as.character), sep = ":")) else rep("", nrow(probs))
  s <- tapply(probs$estimate, factor(key, levels = unique(key)), sum)
  s <- s[is.finite(s)]
  if (!length(s) || max(abs(s - 1)) <= pm_advice_limits$bayes_prob_sum) return(NULL)
  r <- format(signif(range(s), 4))
  pm_advice("bayes_prob_medians", paste0(
    "The class probabilities are posterior medians, one class at a time: those of a mean sum to ",
    if (r[1] == r[2]) r[1] else paste(r, collapse = " to "), ", not 1 (the probabilities of each draw sum to 1). Read ",
    "each class with its interval; posterior means, which sum to 1, are the averages of the draws (brms: ",
    "posterior_epred())."), "note")
}

## Advice for a predictmeans() result. 'v': the flat list of the stages
## (pm_flat()); 'parts': pm_tidy_parts(). Returns rows of pm_advice() or NULL.
## Survey fits (R/survey-margins.R): what the SEs of survey-weighted means leave out.
pm_advice_survey <- function(model, s, svy) {
  if (!inherits(model, "svyglm") || identical(s$df_method, "permutation")) return(NULL)
  # covariates at one value under the share weightings: not population means, and "proportional" and "rows" can
  # give the same means with SEs far apart (the Rule 1 review: 6.3 vs 20.6)
  cv <- names(s$covariates)
  share <- isTRUE(s$weights %in% c("proportional", "outer", "cells"))
  covs <- if (share && length(cv)) pm_advice("survey_covariates_fixed", paste0("The means hold ", paste(cv, collapse = ", "), " at one value (the sample mean unless given), not averaged ",
           "over the population: the SEs leave out ", if (length(cv) > 1) "their" else "its", " sampling error. ",
           "weights = \"rows\" averages over the rows (population means, with that error in the SEs)."), "note")
  rbind(pm_advice_survey_shares(s, svy), covs)
}

## (pm_advice_survey(): the shares or covariate mix held fixed)
pm_advice_survey_shares <- function(s, svy) {
  if (identical(s$survey_margins, "covariate mix fixed") && !is.null(svy$why)) {
    return(pm_advice("survey_margins_fixed", paste0(
      "The SEs hold ", pm_svy_what(s$weights), " fixed (", svy$why, "): they leave out its sampling error, ",
      "too small for single means (73-83% coverage in a simulation with weights = \"rows\"); differences of means ",
      "are less affected.", if (!is.null(svy$fix)) paste0(" To include it: ", svy$fix, ".")), "caution"))
  }
  NULL
}

pm_means_advice <- function(v, parts) {
  means <- parts$means
  s <- parts$settings
  model <- v$model
  km <- v$ctr.matrix
  rows <- list()
  rows$survey <- pm_advice_survey(model, s, v$svy)
  rows$bias_ratio <- pm_advice_bias_ratio(parts)
  rows$ratio_scale <- pm_advice_ratio_scale(parts)
  if (any(!means$estimable)) {
    soap <- pm_soap_na_text(model)
    rows$na <- pm_advice("nonestimable_means", if (!is.null(soap)) paste(sum(!means$estimable), "mean(s) are NA.", soap)
      else pm_nonestimable_text(sum(!means$estimable), "mean(s)",
                                "Their estimable differences are kept; see vignette(\"missing-cells\")."), "caution")
  }
  if (!is.null(km$empty_cells) && identical(v$weights, "equal")) {
    rows$empty <- pm_advice_empty_cells(names(which(km$empty_cells$affected)))
  }
  lc <- km$level_covariates
  if (length(lc)) {
    rows$lc <- pm_advice("aliased_covariate", paste0(
      paste(names(lc), collapse = ", "), " is constant within ", paste(unique(vapply(lc, `[[`, "", "factor")),
                                                                       collapse = ", "),
      ": each mean uses each level's own value. For levels without data at every level averaged over, ",
      "weights = \"equal\" extrapolates their regression line, weights = \"cells\" averages the observed cells; ",
      "choose by the question."), "note")
  }
  h <- if ("health" %in% names(v)) v$health else pm_fit_health(model)
  # (a covariate constant within a factor's levels is aliased_covariate's fact: not repeated by aliased_fixed)
  if (length(lc) && !is.null(h$aliased)) {
    h$aliased$terms <- h$aliased$terms[!vapply(strsplit(h$aliased$terms, ":", fixed = TRUE), function(p)
      any(p %in% names(lc)), logical(1))]
    if (!length(h$aliased$terms)) h["aliased"] <- list(NULL)
  }
  # (the confounded pair is already named by the warning on empty cells: not said twice)
  if (!is.null(h$aliased) && length(h$aliased$pairs) && !is.null(km$empty_cells)) h$aliased$pairs_said <- TRUE
  se <- means$std.error[means$estimable]
  # (a coefficient at the boundary explains the large SEs: param_at_boundary says so instead)
  if (length(se) >= 3 && all(is.finite(se)) && !isTRUE(any(h$boundary$part == "cond"))) {
    big <- se > pm_advice_limits$se_ratio * stats::median(se)
    if (any(big)) {
      lab <- pm_advice_labels(means[means$estimable, , drop = FALSE], s$modelterm)[big]
      rows$se <- pm_advice("large_se", paste0(
        "Mean(s) with SE over ", pm_advice_limits$se_ratio, " times the median: ", paste(utils::head(lab, 5),
                                                                                       collapse = ", "),
        if (length(lab) > 5) ", ...", ". Few data or extrapolation (empty cells, covariate far from its data); ",
        "check the counts (n) before comparing them."), "caution")
    }
  }
  bt <- s$back_transform
  # (not for classes that name their own scale, e.g. survival models: R/adapter-survival.R)
  if (!is.null(bt) && !isTRUE(all(is.finite(s$bias_adjust))) && !identical(s$average, "response") &&
      is.null(pm_scale_name(model))) {
    glmm <- grepl("typical cluster", bt$estimate)
    med <- grepl("^median", bt$estimate)
    if (glmm || med) {
      rows$bias <- pm_advice("bias_adjust", pm_bias_text("'response' is", glmm, pm_advice_slopes(model),
                                                         !is.null(s$response_factor)), "note")
    }
  }
  # LSDs that differ between the pairs compared: advice only when the one
  # average LSD (the printed one, the plot's bar) would judge some pair
  # differently from its own test
  lsd <- v$LSD
  pr <- parts$pairs
  if (isTRUE(v$compare) && isFALSE(attr(lsd, "equal")) && is.data.frame(pr) && !is.null(pr$lsd)) {
    own <- pm_pairs_lsd(pr)
    # (a step-wise adj has no LSD of its own: the pairs' LSDs are then unadjusted, and said so)
    test <- if (!isTRUE(attr(own, "adjusted")) && !is.null(v$adj) && !identical(v$adj, "none"))
      "their own unadjusted LSD" else "their own test"
    own <- as.numeric(own)
    keep <- is.finite(pr$estimate) & is.finite(own)
    if (!is.null(pr$by)) keep <- keep & !is.na(pr$by)
    avg <- lsd[["Aveg.LSD"]]
    byr <- pm_pairs_response(pr, s)               # (several responses: the average of each one's LSDs)
    if (!is.null(byr)) avg <- unname(tapply(ifelse(keep, own, NA), byr, mean, na.rm = TRUE)[byr])
    wrong <- sum(keep & ((abs(pr$estimate) > avg) != (abs(pr$estimate) > own)))
    if (wrong > 0) {
      rows$lsd <- pm_advice("lsd_varies", paste0(
        wrong, " of ", sum(keep), " pairs are judged differently by the average LSD than by ", test, " ",
        "(LSDs ", format(signif(min(own[keep]), 3)), " to ", format(signif(max(own[keep]), 3)),
        "): use the p-values or pairs$lsd."), "note")
    }
  }
  pairs <- parts$pairs
  if (isTRUE(v$compare) && !is.null(s$response_factor) && !s$response_factor %in% s$atvar)
    rows$across <- pm_advice_responses(s)                       # (R/multi-response.R)
  if (isTRUE(v$compare) && is.data.frame(pairs)) rows$same <- pm_advice_same(pairs, "pair(s)")
  # only comparisons the user asked for (the pairs table is always there)
  ntests <- if (isTRUE(v$compare) && is.data.frame(pairs) && !is.null(pairs$p.value)) sum(!is.na(pairs$p.value)) else 0
  rows$rmat <- pm_advice_matrix_random(model, "means")
  rows$semer <- pm_advice_semer(model, "means", strsplit(s$modelterm, ":", fixed = TRUE)[[1]], weights = v$weights)
  if (identical(s$vcov, "model") || is.null(v$vcov)) {
    rows$gam_df <- pm_advice_gam_df(model, km$K, pairs = TRUE, used = means$df, method = s$df_method)
  }
  rows <- c(rows, pm_advice_common(model, means$df, ntests, s$adjust, "pairs", s$df_cases, vcov = s$vcov,
                                   component = if (is.null(s$component)) NA_character_ else s$component,
                                   health = if (is.null(h)) FALSE else h))
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## Advice for a contrastmeans() result.
pm_contrast_advice <- function(model, tab, adj, df_cases = NULL, vcov = "model", health = TRUE) {
  rows <- list()
  if (!is.null(tab$over) && any(!is.na(tab$over))) {
    rows$over <- pm_common_cells_advice(tab$contrast[!is.na(tab$over)])
  }
  rows$same <- pm_advice_same(tab, "contrast(s)")
  rows <- c(rows, pm_advice_common(model, tab$df, if (nrow(tab) > 1) sum(!is.na(tab$p.value)) else 0, adj, "contrasts",
                                   df_cases, vcov = vcov, health = health))
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## pairs_equal_by_model: rows of a pairs or contrasts table whose difference the model fixes at 0 (pm_same_by_model())
pm_advice_same <- function(tab, what) {
  k <- sum(tab$estimate == 0 & tab$std.error == 0, na.rm = TRUE)
  if (k == 0) return(NULL)
  pm_advice("pairs_equal_by_model", paste0(
    k, " ", what, " of means that the model sets equal (difference 0, SE 0): there is nothing to test (p-value NA)."),
    "note")
}

## Labels of the rows of a means table (the factor columns of 'modelterm').
pm_advice_labels <- function(means, modelterm) {
  vars <- intersect(strsplit(modelterm, ":")[[1]], names(means))
  do.call(paste, c(lapply(means[vars], as.character), sep = ":"))
}

## bias_adjust with an SD that differs between the means or points (random
## slopes or curves): the pairs' ratio (or odds ratio) is exp of the
## model-scale difference, a typical cluster's ratio, not the ratio of the
## bias-adjusted means (with one SD the factor cancels for a log link).
pm_advice_bias_ratio <- function(x) {
  sd <- x$settings$bias_adjust
  pr <- x$pairs
  kind <- intersect(c("ratio", "odds.ratio"), names(pr))
  if (length(unique(stats::na.omit(sd))) < 2L || !is.data.frame(pr) || !length(kind)) return(NULL)
  pm_advice("bias_ratio", paste0(
    "bias_adjust: the SD averaged over differs between the means (random slopes; settings$bias_adjust), so the ",
    "pairs' ", kind[1], " is that of a typical cluster (exp of the model-scale difference), not the ", kind[1],
    " of the adjusted means. Compare the adjusted means by their difference ('response' columns), or use their ",
    "quotient."), "note")
}

## Does bias_adjust need 'sigma' for this model? Random slopes of lme fits;
## random terms of lme4/glmmTMB fits whose design cannot be rebuilt (glmmTMB's
## ou(), exp(), gau(), mat() on numFactor coordinates) or whose variables are
## not in the fixed part (so not in the reference grid). Other slopes, curves
## and structures (us, diag, ar1, cs, rr) are handled row by row
## (pm_bias_re_terms(), R/response-scale.R).
pm_advice_slopes <- function(model) {
  isTRUE(tryCatch({
    if (inherits(model, "merMod") || inherits(model, "glmmTMB")) {
      re <- tryCatch(pm_bias_re_terms(model), error = function(e) e)
      if (inherits(re, "error")) return(TRUE)
      f <- if (inherits(model, "glmmTMB")) stats::formula(model, component = "cond") else stats::formula(model)
      fixed <- all.vars(pm_nobars(f))
      any(vapply(re$terms, function(t) length(setdiff(t$vars, fixed)) > 0, logical(1)))
    } else if (inherits(model, "lme")) {
      any(vapply(nlme::pdMatrix(model$modelStruct$reStruct), nrow, integer(1)) != 1)
    } else FALSE
  }, error = function(e) FALSE))
}

## ---- Rules of permmodels()/bootmodels(), R2_model() and varcomp() ----

## permmodels()/bootmodels(): too few permutations to resolve the p-values
## that matter. A p-value of k/(nperm + 1) has Monte Carlo SE about
## sqrt(p(1 - p)/nperm); flag when a p-value at or near the floor, or one
## within 2 Monte Carlo SEs of 0.05, is reported.
pm_perm_advice <- function(out, nperm, exact = FALSE, failures = 0) {
  if (is.null(nperm) || !isTRUE(nperm > 0)) return(NULL)
  col <- function(tab) {
    if (is.null(tab)) return(numeric(0))
    j <- grep("Perm_p_value|Boot_p_value", colnames(tab))
    if (!length(j)) numeric(0) else stats::na.omit(as.numeric(as.matrix(tab)[, j[1]]))
  }
  p <- c(col(out$COEFFICENTS), col(out$ANOVA))
  if (!length(p)) return(NULL)
  floor_p <- if (isTRUE(exact)) 1/nperm else 1/(nperm + 1)
  mcse <- sqrt(0.05 * 0.95 / nperm)
  rows <- list()
  at_floor <- any(p <= 2 * floor_p)
  near_cut <- any(abs(p - 0.05) < 2 * mcse)
  if (nperm < pm_advice_limits$min_perm && (at_floor || near_cut)) {
    rows$n <- pm_advice("few_permutations", paste0(
      "Only ", nperm, " resamples: ", if (at_floor) paste0("p-values at the floor (", format(signif(floor_p, 2)),
                                                           ") only say 'as small as can be shown'")
      else "p-values near 0.05 are uncertain", " (Monte Carlo SE about ", format(signif(mcse, 2)),
      " at p = 0.05). Use nperm = 999 or more (4999 for reporting); 'seed' makes it reproducible."), "caution")
  }
  # refits that failed are left out; when failing depends on the data (a fit near a boundary fails on the more
  # extreme resamples) the p-values come from the others only and can be biased (outside review F05)
  if (failures > 0 && failures / (nperm + failures) >= pm_advice_limits$failed_resamples) {
    rows$f <- pm_advice("failed_resamples", paste0(
      failures, " of ", nperm + failures, " refits failed and were left out (", round(100 * failures /
      (nperm + failures)), "%): the p-values come from the others, which can bias them when failing depends on ",
      "the data. Check the model's convergence or simplify its random part or covariance."), "caution")
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## anova.semireg(): joint rows from the binomial mixture with a p-value
## above 0.05 but below the mixture's simulated 5% point. The mixture is
## conservative (dev/sim-semireg-joint.R, null data sets: a mixture p below
## 0.1-0.2 was rejected 4-15% of the time for gaussian fits; Poisson fits,
## whose Laplace ML fits often put the curves at their straight lines, reached
## 5% only near 0.2 (t2) to 0.6 (by-factor curves)).
pm_advice_joint_mixture <- function(sm, gaussian = TRUE) {
  if (is.null(sm) || !nrow(sm)) return(NULL)
  hi <- pm_advice_limits$joint_mix_hi[[if (gaussian) "gaussian" else "other"]]
  near <- grepl("^binomial mixture", sm$test) & !is.na(sm$p.value) & sm$p.value > 0.05 & sm$p.value <= hi
  if (!any(near)) return(NULL)
  pm_advice("joint_mixture", paste0(
    "The joint test", if (sum(near) > 1) "s" else "", " of ", paste(sub(" \\(.*", "", sm$term[near]), collapse = ", "),
    " (p ", paste(format(signif(sm$p.value[near], 2)), collapse = ", "), ") use", if (sum(near) > 1) "" else "s",
    " the binomial mixture, which is conservative (in simulation its 5% point was a p of ",
    if (gaussian) "0.1-0.2 for gaussian fits" else "0.2-0.6 for Poisson fits",
    "). For a p-value near your level use anova(fit, joint_method = \"bootstrap\")."))
}

## R2_model(): what the numbers are and are not. 'notes' of a dwreml fit (pm_r2_parts.dwreml()): 'error', its random
## terms of plot error, 'singular' without those, and 'correlated' residuals.
pm_r2_advice <- function(model, method, notes = NULL) {
  model <- pm_fit(model)
  rows <- list()
  fam <- tryCatch(stats::family(model)$family, error = function(e) "gaussian")
  if (!identical(fam, "gaussian") && !inherits(model, c("lmerMod", "lme", "gls"))) {
    rows$latent <- pm_advice("r2_latent_scale", paste(
      "For a non-gaussian model the R2 is on the link (latent) scale: not comparable with",
      "an lm R2 or across families and links; use it to compare models of the same family."), "note")
  }
  if (if (is.null(notes)) isTRUE(pm_singular(model)) else notes$singular) {
    rows$sing <- pm_advice("singular_fit", pm_singular_text(
      "that random effect gets no share, so the random part of R2 may be understated"), "caution")
  }
  rows$short <- pm_short_advice(pm_fit_short(model))
  rows$conv <- pm_advice_dwreml(model, NULL)$dwreml_conv
  if (length(notes$error)) {
    rows$units <- pm_advice("r2_plot_error", paste0(
      "The random term ", paste0("'", notes$error, "'", collapse = ", "), " has one effect per plot: it is plot error ",
      "(a nugget) and counts as residual, not as explained by the random effects."), "note")
  }
  if (isTRUE(notes$correlated)) {
    rows$trend <- pm_advice("r2_correlated_residuals", paste(
      "The residuals are correlated: the trend or covariance they describe counts as residual. Written as a random",
      "term it would be in the random part, in the same model: compare R2 only between fits that write it alike."),
      "note")
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## varcomp(): estimates at zero (boundary), few levels, tests on the boundary.
pm_varcomp_advice <- function(model, tab, test = FALSE) {
  model <- pm_fit(model)
  rows <- list()
  zero <- isTRUE(pm_singular(model)) || inherits(model, "glmmTMB") &&
    length(tryCatch(pm_ranef_zero_names(model), error = function(e) NULL)) > 0
  if (!zero && is.data.frame(tab) && "vcov" %in% names(tab)) {
    re <- !grepl("^residual|^cor|^var\\.|Residual", rownames(tab))
    zero <- any(tab$vcov[re] == 0, na.rm = TRUE)            # (at its bound: pm_vc_table() sets it to 0)
  }
  if (zero) {
    rows$sing <- pm_advice("variance_at_zero", pm_zero_var_text(consequence = paste(
      "its interval and SE are not reliable, and 'no variation' is not shown"),
      test = !is.null(pm_vc_engine(model))), "caution")
  }
  ng <- pm_check_re_levels(model)
  few <- ng[!is.na(ng) & ng < pm_advice_limits$min_re_levels]
  if (length(few)) {
    rows$few <- pm_advice("few_re_levels", pm_few_levels_text(few, "and its interval wide"), "note")
  }
  if (!test && !is.null(pm_vc_engine(model)) && length(rows)) {
    rows$test <- pm_advice("variance_test_boundary", paste(
      "To test a variance against zero use varcomp(test = TRUE): it uses the boundary (mixture or bootstrap)",
      "reference, not the naive chi-square, which is conservative."), "note")
  }
  rows$short <- pm_short_advice(pm_fit_short(model))
  rows$hard <- pm_hard_advice(pm_hard_failed(model))
  rows <- c(rows, pm_advice_dwreml(model, NULL))
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## ---- Rules of semireg() and semipred() ----

## The variances of the smooth blocks of a semireg fit (named by block;
## NULL when they cannot be read).
pm_sr_block_vars <- function(fit) {
  blocks <- names(fit$refit$smoothZ)
  if (!length(blocks)) return(NULL)
  tryCatch({
    semer <- fit$semer
    if (inherits(semer, "glmmTMB")) {
      v <- glmmTMB::VarCorr(semer)$cond
      stats::setNames(vapply(blocks, function(b) as.matrix(v[[b]])[1, 1], numeric(1)), blocks)
    } else {
      v <- as.data.frame(lme4::VarCorr(semer))
      stats::setNames(v$vcov[match(blocks, v$grp)], blocks)
    }
  }, error = function(e) NULL)
}

## Smooth variances 'var' of 'blocks' estimated at 0 (a straight line): pm_re_zero() or pm_var_zero(), the same in any
## units.
pm_sr_flat <- function(fit, var, blocks = names(var)) {
  at <- function(x) match(blocks, sub("[.][^.]*$", "", names(x)))
  if (methods::is(fit$semer, "lmerMod")) {
    zero <- pm_re_zero(fit$semer)
    return(unname(zero[at(zero)]) %in% TRUE)
  }
  ms <- pm_re_ms(fit$semer)
  k <- at(ms)
  share <- unname(var) * ifelse(is.na(k), 1, ms[k])
  !is.na(var) & pm_var_zero(share, attr(ms, "ref"))
}

## The fit's not_converged line and its fit-health lines (R/fit-health.R), carried into results computed from it
## (predictmeans() and semipred() of a semireg fit): their SEs rest on it. Health is checked again, so fits saved
## before the check get it too.
pm_sr_fit_conv_advice <- function(semireg, h = pm_fit_health(semireg)) {
  a <- pm_advice_get(semireg)
  a <- a[a$id == "not_converged", , drop = FALSE]
  h <- pm_health_advice(semireg, h)
  rows <- c(if (nrow(a)) list(a), unname(h))
  if (length(rows)) do.call(rbind, rows)
}

## The not_converged line of a semireg fit, with the remedy of its engine:
## lme4's gradient check -> another optimizer of the fit's own control
## function; lme4's "nearly unidentifiable" -> rescale covariates; glmmTMB's
## Hessian not positive definite -> none when explained (a variance at zero with
## a finite covariance, or a coefficient at the boundary: pm_semireg_advice()), else another
## optimizer. NULL when the fit passed.
pm_sr_conv_advice <- function(fit, boundary = FALSE) {
  semer <- fit$semer
  if (inherits(semer, "glmmTMB")) {
    if (!isFALSE(semer$sdr$pdHess) || boundary) return(NULL)
    return(pm_advice("not_converged", paste0(
      "glmmTMB's Hessian is not positive definite, so the SEs may be wrong. Refit with control = ",
      "glmmTMB::glmmTMBControl(optimizer = optim, optArgs = list(method = \"BFGS\")) and compare logLik(), ",
      "or simplify the random part."), "caution"))
  }
  msg <- semer@optinfo$conv$lme4$messages
  if (!length(msg)) return(NULL)
  msg <- sub("\\s*See \\?lme4.*$", "", gsub("\\n", " ", msg[1]))
  if (grepl("unidentifiable|[Rr]escale", msg)) {
    todo <- "Centre and scale the covariates (large or very different scales), then refit."
  } else {
    ctl <- fit$refit$control
    glmm <- inherits(ctl, "glmerControl")
    used <- if (is.null(ctl$optimizer)) "" else ctl$optimizer[[length(ctl$optimizer)]]
    alt <- if (identical(used, "bobyqa")) "Nelder_Mead" else "bobyqa"
    todo <- paste0("Refit with another optimizer, e.g. control = lme4::", if (glmm) "glmerControl" else "lmerControl",
                   "(optimizer = \"", alt, "\"), and compare logLik(): if they agree, the fit is at its optimum.")
  }
  pm_advice("not_converged", paste0("lme4's convergence check: ", msg, ". ", todo), "caution")
}

## semireg(): smooths estimated as straight lines, other variances at zero,
## a failed convergence check (lme4's checkConv(), run by the engine; glmmTMB's
## Hessian).
pm_semireg_advice <- function(fit) {
  h <- pm_fit_health(fit)
  rows <- pm_health_advice(fit, h)
  bv <- pm_sr_block_vars(fit)
  flat <- names(bv)[pm_sr_flat(fit, bv)]
  # glmmTMB's Hessian not positive definite: explained (no not_converged line) only when a variance is at 0 and the
  # covariance used is finite, or when a coefficient at the boundary is named (param_at_boundary)
  explained <- (length(flat) > 0 || isTRUE(pm_singular(fit$semer))) && !length(h$vcov_bad) || !is.null(h$boundary)
  conv <- pm_sr_conv_advice(fit, boundary = explained)
  if (!is.null(conv)) rows$conv <- conv
  if (length(flat)) {
    rows$flat <- pm_advice("smooth_linear", paste0(
      "Smooth term(s) ", paste(flat, collapse = ", "), " have variance 0: each is reduced to its unpenalised part ",
      "(a straight line for most bases; nothing for a user basis with null = \"none\"); anova(fit) tests each ",
      "smooth."), "note")
  }
  semer <- fit$semer
  rs <- if (methods::.hasSlot(semer, "semireg_info")) semer@semireg_info$restart
  if (length(rs) == 2) {
    crit <- if (isTRUE(tryCatch(lme4::isREML(semer), error = function(e) TRUE))) "REML" else "likelihood (ML fit)"
    rows$restart <- pm_advice("reml_restart", paste0(
      "lme4's search first stopped short of the ", crit, " optimum (log-likelihood ", format(round(rs[["first"]], 3)),
      "); searching on reached ", format(round(rs[["restart"]], 3)), ", and that fit is used."), "note")
  }
  if (isTRUE(pm_singular(semer)) && !length(flat)) {
    rows$sing <- pm_advice("singular_fit", pm_singular_text(), "caution")
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## semipred(): predictions outside the data, pointwise bands read as regions.
## 'x': the result; 'fit': the semireg fit; 'curve_df': the df of the curves
## (for a difference: those of its two curves).
pm_semipred_advice <- function(x, fit, curve_df = NULL, cells = NULL) {
  s <- x$settings
  rows <- list()
  rows$bias_ratio <- pm_advice_bias_ratio(x)
  if (length(s$fallback)) rows$fallback <- pm_advice("inference_fallback", paste(s$fallback, collapse = " "), "caution")
  tab <- if (!is.null(x$means)) x$means else if (!is.null(x$slopes)) x$slopes else x$pairs
  out_cv <- pm_advice_outside(tab, fit$data, s$covariate)
  if (length(out_cv)) {
    rows$extra <- pm_advice("extrapolation", pm_extrapolation_text(out_cv, "Predictions",
      "a spline there follows its straight-line part only and the band understates the uncertainty",
      "restrict 'at' to the data"), "caution")
  }
  rows <- c(rows, pm_advice_ranges(x, fit$data, fit$semer, cells))
  if (!is.null(x$pairs)) rows$low_df <- pm_advice_low_df(x$pairs$df, curve_df)
  sig <- x$significant
  if (!identical(s$band, "simultaneous") && is.data.frame(sig) && nrow(sig) > 0) {
    rows$band <- pm_advice("pointwise_regions", pm_pointwise_text(
      if (!is.null(x$pairs)) "the curves differ" else "the slope or curvature differs from 0",
      if (is.null(s$contr_weights)) "curve" else "set of contrasts"), "note")
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## Rules of the covariate ranges for a curve result (semipred, covariatemeans,
## pm_slopes): curves beyond their own cell's data, a contrast of curves with
## different ranges, a factor of the model confounded with the covariate.
## 'model': for its fixed factors (pm_fixed_factors()).
pm_advice_ranges <- function(x, data, model, cells = NULL) {
  s <- x$settings
  if (!is.data.frame(data)) return(list())
  covs <- s$covariate
  facs <- pm_fixed_factors(model, data)
  vars <- if (!setequal(s$modelterm, covs)) strsplit(s$modelterm, ":", fixed = TRUE)[[1]] else character(0)
  rows <- list()
  # the factors averaged over whose cells need data along the covariate: those in a term with it
  avg <- setdiff(pm_fixed_factors(model, data, covs), vars)
  # (the regions of the cells, computed once for every rule below)
  regs <- list()
  region <- function(v) {
    k <- paste0("\r", paste(v, collapse = ":"))
    if (is.null(regs[[k]])) {
      cf <- if (length(v)) pm_cell_factor(data, v) else NULL
      regs[[k]] <<- if (length(v) && is.null(cf)) list() else pm_cell_regions(data, cf, covs)
    }
    regs[[k]]
  }
  tab <- if (!is.null(x$means)) x$means else x$slopes
  if (is.data.frame(tab)) {
    rows$cell <- pm_advice_cell_ranges(tab, vars, covs, data, avg, region)
    # a surface with no factor: inside its outline? (not when boundary = TRUE already keeps the points inside)
    if (is.null(rows$cell) && !length(vars) && length(covs) == 2 && !isTRUE(s$boundary)) {
      rows$cell <- pm_advice_cell_ranges(tab, character(0), covs, data, character(0), region)
    }
  }
  if (is.data.frame(x$pairs) && (length(s$contrast) == 2 || !is.null(s$contr_weights)) &&
        all(covs %in% names(x$pairs))) {
    W <- s$contr_weights
    rows$overlap <- if (is.null(W)) pm_advice_contr_overlap(unique(x$pairs[covs]), s$contrast, vars, covs, data,
                                                                       region) else
      pm_advice_contrasts_overlap(unique(x$pairs[covs]), W, vars, covs, data, region)
    # the two curves of the contrast, made of their cells: rows of both levels at the contrast's points ('cells':
    # their factor levels from the grid; otherwise the labels split at ":", when that is unambiguous)
    if (length(avg) && length(vars) >= 1) {
      pt <- unique(x$pairs[covs])
      if (is.null(cells)) {
        parts <- lapply(s$contrast, function(l) strsplit(l, ":", fixed = TRUE)[[1]])
        if (all(lengths(parts) == length(vars))) {
          cells <- do.call(rbind, lapply(parts, function(p) stats::setNames(as.data.frame(as.list(p)), vars)))
        }
      }
      if (!is.null(cells)) {
        tc <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) cbind(cells[rep(i, nrow(pt)), vars, drop = FALSE], pt)))
        rows$cell <- pm_advice_cell_ranges(tc, vars, covs, data, avg, region)
      }
    }
  }
  rows$conf <- pm_advice_confounded(data, facs, covs)
  rows
}

## The factors among the fixed effects of a model (variables of its fixed
## formula that are factors or character in 'data', or made factors in the
## formula: factor(B)). With 'covs': only those in a term with a covariate
## (A:x, s(x, by = A), s(x, A*B) expand to such terms in semireg fits): an
## additive factor (a block) shifts every cell's curve alike, so its cells
## need no data along the covariate.
pm_fixed_factors <- function(model, data, covs = NULL) {
  # (dwreml and sommer fits have no formula() of their fixed effects)
  f <- tryCatch(if (inherits(model, c("dwreml", "mmes", "mmer"))) stats::formula(pm_fixed_terms(model)) else
    pm_nobars(stats::formula(model)), error = function(e) NULL)
  if (is.null(f)) return(character(0))
  tl <- tryCatch(attr(stats::terms(f), "term.labels"), error = function(e) character(0))
  is_fac <- function(z) z %in% names(data) && pm_is_factor(data[[z]])
  # variables of each term, and which are factors there (a column that is a factor, or wrapped in factor())
  term_facs <- lapply(tl, function(t) {
    parts <- strsplit(t, ":", fixed = TRUE)[[1]]
    unlist(lapply(parts, function(p) {
      e <- tryCatch(str2lang(p), error = function(err) NULL)
      v <- if (is.null(e)) character(0) else all.vars(e)
      wrapped <- is.call(e) && as.character(e[[1]])[1] %in% c("factor", "as.factor", "ordered")
      v[v %in% names(data) & (wrapped | vapply(v, is_fac, logical(1)))]
    }))
  })
  if (!is.null(covs)) {
    has_cov <- vapply(tl, function(t) any(covs %in% all.vars(str2lang(t))), logical(1))
    term_facs <- term_facs[has_cov]
  }
  unique(unlist(term_facs))
}

## ---- Rules of covariatemeans() and pm_slopes() ----

## Covariates of 'tab' whose values lie outside the range of 'data'.
pm_advice_outside <- function(tab, data, covs) {
  out <- character(0)
  for (v in intersect(covs, names(tab))) {
    d <- data[[v]]
    if (!is.numeric(d) || !is.numeric(tab[[v]])) next
    r <- range(d, na.rm = TRUE)
    tol <- 1e-8 * max(abs(r))
    if (any(tab[[v]] < r[1] - tol | tab[[v]] > r[2] + tol, na.rm = TRUE)) out <- c(out, v)
  }
  out
}

## covariatemeans(): lines beyond the data, pointwise regions of difference,
## back-transformed lines that are not means, singular fit.
pm_covariatemeans_advice <- function(x, model, curve_df = NULL, health = TRUE, svy = NULL) {
  s <- x$settings
  rows <- list()
  rows$survey <- pm_advice_survey(model, s, svy)
  rows$bias_ratio <- pm_advice_bias_ratio(x)
  tab <- if (!is.null(x$means)) x$means else x$pairs
  dat <- tryCatch(pm_get_data(model), error = function(e) NULL)
  out_cv <- if (is.data.frame(dat) && is.data.frame(tab)) pm_advice_outside(tab, dat, s$covariate) else character(0)
  if (length(out_cv)) {
    rows$extra <- pm_advice("extrapolation", pm_extrapolation_text(out_cv, "Lines",
      "the model's straight line (or polynomial) is assumed there and nothing checks it",
      "restrict the covariate values to the data"), "caution")
  }
  if (is.data.frame(dat)) rows <- c(rows, pm_advice_ranges(x, dat, model))
  if (is.data.frame(x$pairs)) rows$low_df <- pm_advice_low_df(x$pairs$df, curve_df)
  # (NA points of a completely separated level, no limit of one sign there, are explained by param_at_boundary)
  nna <- if (is.data.frame(x$means)) sum(is.na(x$means$estimate)) - sum(attr(x, "sep_na")) else 0
  soap <- pm_soap_na_text(model, "'at', and cov_reduce for the other covariates")
  # (a difference of two curves: its NA points are explained here only for a soap film; separation has its own)
  if (!is.data.frame(x$means) && is.data.frame(x$pairs) && !is.null(soap)) nna <- sum(is.na(x$pairs$estimate))
  if (nna == 0) soap <- NULL
  if (nna > 0) rows$na <- pm_advice("nonestimable_means", if (!is.null(soap))
    paste(nna, "point(s) of the curves are NA.", soap) else pm_nonestimable_text(nna, "point(s) of the curves"), "caution")
  sig <- x$significant
  if (!is.null(x$pairs) && !identical(s$band, "simultaneous") && is.data.frame(sig) && nrow(sig) > 0) {
    rows$band <- pm_advice("pointwise_regions", pm_pointwise_text("the lines differ", "line"), "note")
  }
  bt <- s$back_transform
  if (!is.null(bt) && is.null(pm_scale_name(model)) &&
      (grepl("typical cluster", bt$estimate) || grepl("^median", bt$estimate))) {
    rows$bias <- pm_advice("bias_adjust", pm_bias_text("The back-transformed lines are",
                                                       grepl("typical cluster", bt$estimate), pm_advice_slopes(model),
                                                       !is.null(s$response_factor)),
                           "note")
  }
  s <- x$settings
  rows$rmat <- pm_advice_matrix_random(model, "curves", s$covariate)
  rows$semer <- pm_advice_semer(model, "curves", strsplit(paste(s$modelterm, ""), "[: ]+")[[1]], s$covariate)
  rows <- c(rows, pm_advice_common(model, c(x$means$df, if (is.data.frame(x$pairs)) x$pairs$df), 0, "none", "pairs",
                                   s$df_cases, vcov = if (is.null(s$vcov)) "model" else s$vcov, health = health))
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## pm_slopes(scale = "response"): which mean the slope is of (as the back-transformed means: random effects at zero,
## offset at 0, conditional part of a zero-inflated fit, the median after a transformed response), and the levels
## whose slope is NA outside the back-transformation's domain; "" when none applies
pm_slopes_mean_text <- function(model, s) {
  fit <- pm_fit(model)
  re <- inherits(fit, c("lme", "glmmPQL")) ||
    length(tryCatch(pm_findbars(stats::formula(fit)), error = function(e) NULL)) > 0
  off <- isTRUE(tryCatch({
    o <- if (is.list(fit) && !is.null(fit$offset)) fit$offset else stats::model.offset(stats::model.frame(fit))
    !is.null(o) && any(o != 0)
  }, error = function(e) FALSE))
  zi <- !is.null(pm_zi_component(model))
  med <- !is.null(s$trans_by) && grepl("transformed response", s$trans_by)
  what <- c(if (re) "a typical cluster (random effects at zero)", if (off) "the offset at 0 (a rate per unit of it)",
            if (zi) "the conditional (count) part, mu, not (1 - pi) mu",
            if (med) "the back-transformed model-scale mean (the median; the geometric mean after log), not the mean")
  paste0(if (length(what)) paste0(" They are slopes of the mean of ", paste(what, collapse = "; "), "."),
         if (length(s$outside_domain)) paste0(" NA for ", paste(s$outside_domain, collapse = ", "), ": the model-scale ",
                                              "mean there is outside the values the back-transformation takes."))
}

## pm_slopes(): slopes that are the same by the model's form, the point
## where slopes are compared, the scale, and the common rules.
pm_slopes_advice <- function(x, model, health = TRUE, svy = NULL) {
  s <- x$settings
  rows <- list()
  rows$survey <- pm_advice_survey(model, s, svy)
  rows$scam <- pm_advice_scam_constraint(model, s$covariate, x$slopes)
  vars <- if (is.null(s$modelterm)) character(0) else strsplit(s$modelterm, ":")[[1]]
  # terms containing the covariate, also inside poly(), ns(), I(x^2), ...
  tl <- tryCatch(attr(pm_fixed_terms(model), "term.labels"), error = function(e) character(0))
  has_cov <- vapply(tl, function(t) s$covariate %in% all.vars(str2lang(t)), logical(1))
  terms_cov <- tl[has_cov]
  inter <- vapply(terms_cov, function(t) any(vars %in% all.vars(str2lang(t))), logical(1))
  # curved in the covariate: a function of it other than itself (poly, ns, I(x^2), log) or x:x
  poly <- any(vapply(terms_cov, function(t) any(vapply(strsplit(t, ":")[[1]], function(p) {
    p <- trimws(p)
    s$covariate %in% all.vars(str2lang(p)) && p != s$covariate
  }, logical(1))), logical(1)))
  if (isTRUE(any(!x$slopes$estimable))) {
    rows$na <- pm_advice("nonestimable_slopes", paste0(
      sum(!x$slopes$estimable), " slope(s) cannot be estimated (NA): ", s$covariate, " is aliased with a factor of ",
      "the model (e.g. constant within its levels)",
      if (!is.null(x$pairs) && !identical(s$scale, "response"))
        ", so only differences between slopes are estimable; they are in the pairs",
      if (identical(s$scale, "response")) " (or the level of the mean is not estimable), so none on the response scale",
      "."),
      "caution")
  }
  if (nrow(x$slopes) > 1 && !any(inter)) {
    rows$same <- pm_advice("slopes_equal_by_model", paste0(
      "The model has no ", s$covariate, " x ", s$modelterm, " interaction, so the slopes are equal by assumption; ",
      if (identical(s$scale, "response")) "on the response scale they differ only through the level of the mean. ",
      "Add the interaction to estimate and compare different slopes."), "caution")
  }
  # factors in a term with the covariate that the slopes average over
  mf <- tryCatch(pm_get_data(model), error = function(e) NULL)
  avg <- setdiff(unique(unlist(lapply(terms_cov, function(t) all.vars(str2lang(t))))), c(vars, s$covariate))
  avg <- avg[vapply(avg, function(v) pm_is_factor(mf[[v]]), logical(1))]
  if (length(avg)) {
    rows$avg <- pm_advice("slopes_averaged", paste0(
      "In this model the slope of ", s$covariate, " differs between the levels of ", paste(avg, collapse = " and "),
      " (an interaction): ", if (length(vars)) "each slope" else "this slope", " is an average over them; ",
      "pm_slopes(fit, \"", s$covariate, "\", \"", paste(c(vars, avg), collapse = ":"), "\") gives one per level."), "note")
  }
  # back-transformable (a link or a transformed response): the slope of the mean changes along the covariate
  back <- !is.null(pm_link_trans(model)) || !is.null(pm_response_trans(model))
  resp <- identical(s$scale, "response")
  if (poly || back) {
    rows$at <- pm_advice("slopes_at_value", paste0(
      if (poly || resp) paste0("The slope", if (resp) " of the mean on the response scale", " changes along ",
                               s$covariate, " (", if (poly) "a curved term" else "the back-transformation",
                               "): these are at ", s$covariate, " = ", format(signif(s$at, 4)),
                               "; give 'at' for other values.", if (resp) pm_slopes_mean_text(model, s)) else
        paste0("The slopes are on the link scale (change in the linear predictor per unit of ", s$covariate,
               "); scale = \"response\" gives the change of the mean, which depends on 'at'.")), "note")
  }
  dat <- tryCatch(pm_get_data(model), error = function(e) NULL)
  if (is.data.frame(dat) && is.numeric(dat[[s$covariate]])) {
    r <- range(dat[[s$covariate]], na.rm = TRUE)
    if (any(s$at < r[1] | s$at > r[2])) {
      rows$extra <- pm_advice("extrapolation", pm_extrapolation_text(s$covariate, "'at' is",
        "the slope there is an extrapolation", "give 'at' within the data"), "caution")
    }
  }
  rows$rmat <- pm_advice_matrix_random(model, "slopes", s$covariate)
  rows$semer <- pm_advice_semer(model, "slopes", covariate = s$covariate)
  pairs <- x$pairs
  rows <- c(rows, pm_advice_common(model, x$slopes$df, if (is.data.frame(pairs)) nrow(pairs) else 0, s$adjust,
                                   "pairs of slopes", s$df_cases, vcov = s$vcov,
                                   health = if (is.null(health)) FALSE else health))
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## heritability(): the standard form on unbalanced data, forms that disagree,
## a family heritability above 1, mixed-model forms without SEs.
pm_heritability_advice <- function(x, comp, nboot, model) {
  rows <- c(list(short = pm_short_advice(pm_fit_short(model))), pm_advice_dwreml(model, NULL))
  m <- x$method
  if (comp$s2g <= 0) {
    rows$zero <- pm_advice("h2_genotype_zero", paste(
      "The genotypic variance is estimated as 0 (a boundary fit): every form is 0. The data show no genetic",
      if (inherits(model, "dwreml")) "differences beyond the error." else
        "differences beyond the error; varcomp(test = TRUE) tests it."), "caution")
    return(do.call(rbind, unname(rows)))
  }
  if ("standard" %in% m && (isTRUE(comp$unequal) || isTRUE(comp$incomplete))) {
    rows$unbal <- pm_advice("h2_standard_unbalanced", paste0(
      if (isTRUE(comp$unequal)) "The genotypes have unequal numbers of plots: the standard form uses their harmonic mean" else
        "The blocks are incomplete: the standard form ignores the block adjustment of the genotype means",
      " and is approximate; method = \"cullis\" or \"piepho\" use the precision of each comparison."), "caution")
  }
  if (!is.null(comp$nested_in) && any(m %in% c("cullis", "piepho", "oakey", "reliability", "simulated"))) {
    rows$nested <- pm_advice("h2_genotype_nested", paste0(
      "The genotypes are nested in the fixed factor ", comp$nested_in, ": comparisons across its levels are ",
      "confounded with it. Cullis averages all pairs, Oakey only the comparisons within ", comp$nested_in,
      ", and Piepho is not defined (NA); for selection within ", comp$nested_in, ", fit each level alone."), "caution")
  }
  lm_forms <- x$estimate[m %in% c("standard", "cullis", "piepho", "oakey", "simulated")]
  lm_forms <- lm_forms[is.finite(lm_forms)]
  if (length(lm_forms) > 1 && diff(range(lm_forms)) > pm_advice_limits$h2_forms_diff) {
    rows$differ <- pm_advice("h2_forms_differ", paste(
      "The line-mean forms differ by more than 0.1: the trial is far from balanced; report the Cullis or",
      "Piepho form (Schmidt et al. 2019) and say which."), "caution")
  }
  fam <- x[m == "family", , drop = FALSE]
  if (nrow(fam) && isTRUE(fam$estimate > 1)) {
    rows$above <- if (isTRUE(fam$conf.low > 1)) {
      pm_advice("h2_above_one", paste(
        "The family heritability is above 1 beyond its sampling error: the family variance divided by",
        "'relationship' exceeds the phenotypic variance; check 'relationship' for this material (e.g. 1/3 rather",
        "than 1/4 for open-pollinated progeny) and the model."), "caution")
    } else {
      pm_advice("h2_above_one", paste(
        "The family heritability is above 1, within its sampling error (see the limits): report it with its",
        "limits rather than as 1."), "note")
    }
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}


## Advice of residvariogram() (a residual variogram with its global
## envelope): plots next to each other more alike than the model allows (lag
## 1 below the envelope), a pattern only at longer lags, a grid with many
## positions empty. Only when the user gave a layout and asked for it.
pm_variogram_advice <- function(x) {
  rows <- list()
  test <- attr(x, "test")
  d <- structure(x, class = "data.frame")
  if (is.null(d$trial)) d$trial <- test$trial[1]
  grid <- attr(x, "layout") == "grid"
  p <- if (is.null(test$p.adj)) test$p.value else test$p.adj        # several trials: adjusted (Holm)
  sig <- test$trial[is.finite(p) & p <= 1 - attr(x, "conf_level")]
  where <- function(tr) if (isTRUE(attr(x, "by"))) paste0(" (", paste(tr, collapse = ", "), ")") else ""
  out <- d[d$trial %in% sig & d$outside %in% TRUE, , drop = FALSE]
  # the shortest lag: the grid neighbours, or the first distance class of each direction
  first <- if (grid) out$lag_row + out$lag_col == 1 else
    out$lag == stats::ave(d$lag, d$trial, if (is.null(d$direction)) 0 else d$direction, FUN = min)[
      match(rownames(out), rownames(d))]
  low <- out[first & out$gamma < out$lower, , drop = FALSE]
  high <- out[first & out$gamma > out$upper, , drop = FALSE]
  near <- if (grid) "row, col" else "x, y"
  if (nrow(low)) {
    dirs <- if (grid) unique(ifelse(low$lag_col == 0, "the same column", "the same row")) else NULL
    rows$sp <- pm_advice("variogram_spatial", paste0(
      "Plots next to each other", if (grid) { if (length(dirs) == 2) " in rows and columns" else paste0(" in ", dirs) },
      " are more alike than the model allows (the variogram is below the envelope at the shortest lag",
      where(unique(low$trial)), "): the standard errors of the means ignore it. Fit a spatial covariance (",
      if (grid) paste0("gls() or lme() with corAR1xAR1(form = ~ row + col", if (isTRUE(attr(x, "by"))) " | trial", ")")
      else paste0("gls() or lme() with corExp(form = ~ x + y", if (isTRUE(attr(x, "by"))) " | trial", ")"),
      ") or a smooth surface ", if (grid) "t2(row, col)" else paste0("s(", near, ")"),
      " in semireg(), and check its variogram."), "caution")
  }
  if (nrow(high)) {
    rows$nb <- pm_advice("variogram_neighbours", paste0(
      "Plots next to each other differ more than the model allows (the variogram is above the envelope at the ",
      "shortest lag", where(unique(high$trial)), "): competition between neighbours, or effects that alternate ",
      "between rows or columns. Add the rows and columns to the model, or a covariate for the neighbouring plots."),
      "caution")
  }
  if (nrow(out) && !nrow(low) && !nrow(high)) {
    rows$tr <- pm_advice("variogram_trend", paste0(
      "The variogram leaves the envelope at longer lags only", where(unique(out$trial)), ": a trend or pattern ",
      "across the field. Add the rows and columns, or a smooth surface ", if (grid) "t2(row, col)" else
        paste0("s(", near, ")"), " in semireg(), to the model."),
      "caution")
  }
  gaps <- test$trial[test$missing > pm_advice_limits$variogram_missing]
  if (grid && length(gaps)) {
    rows$gap <- pm_advice("variogram_incomplete", paste0(
      "More than 10% of the row x column positions have no plot", where(gaps), ": some lags have fewer pairs and ",
      "vary more."), "note")
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## Advice of predictmeans(mean_type = "prob" / "mean_class") for ordinal models
## (R/ordinal.R): the class probabilities of each cell are averaged over (or
## fixed at) the other variables of the model (pm_ord_class(), = emmeans);
## and the mean class scores the classes 1, 2, ...
pm_ordinal_advice <- function(model, modelterm, what, pop = FALSE) {
  f <- pm_nobars(stats::formula(model))                       # (clmm: the fixed part only)
  others <- setdiff(all.vars(stats::delete.response(stats::terms(f))), strsplit(modelterm, ":")[[1]])
  rows <- list()
  if (length(others)) {
    rows$avg <- pm_advice("ordinal_cell_average", paste0(
      "The ", if (what == "prob") "class probabilities" else "mean classes", " are averages over the cells of ",
      paste(others, collapse = ", "), " (or at their fixed values). Include ", paste(others, collapse = ", "),
      " in 'modelterm' for each cell."), "note")
  }
  sds <- if (inherits(model, "clmm")) {
    tryCatch(unlist(lapply(ordinal::VarCorr(model), function(v) sqrt(diag(as.matrix(v))))), error = function(e) NULL)
  }
  if (length(sds) && max(sds) >= pm_advice_limits$ordinal_sd) {   # (a random-effect SD near 0: typical = average)
    rows$re <- pm_advice("ordinal_typical_subject", if (pop) paste0(
      "The class probabilities are averages over subjects (random-effect SD ", format(signif(max(sds), 2)),
      " on the latent scale): less extreme than for a typical subject (bias_adjust = FALSE); the comparisons on ",
      "the latent scale (the pairs) are for a subject, not for these averages.") else paste0(
      "The class probabilities are for a typical subject (random effects at 0; random-effect SD ",
      format(signif(max(sds), 2)), " on the latent scale): averaged over subjects they are less extreme",
      if (pm_ord_intercepts_only(model)) " (bias_adjust = TRUE)", ". The comparisons on the latent scale (the ",
      "pairs) hold for every subject."), "note")
  }
  if (what == "mean_class") {
    rows$mc <- pm_advice("ordinal_mean_class", paste(
      "The mean class scores the classes 1, 2, 3, ... as equally spaced; use mean_type = \"prob\" when they are not."),
      "note")
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## Advice of predictmeans() for multinomial and non-parallel fits
## (R/categorical.R): separation (classes absent at some levels: 'sep', the
## means and classes), the averaging over 'others' on the probability scale,
## probability differences near 0 or 1 ('p': the probabilities compared, for
## "prob" and "prob_diff"), and the reference class of multinomial predictors.
pm_cat_advice_rows <- function(what, parts, others, sep, p = NULL, weights = "equal", outside = FALSE, cross = NULL) {
  rows <- list()
  if (length(cross)) {
    rows$cross <- pm_advice("class_crossing", paste0(
      "The fitted cumulative probabilities cross (", cross$where, "): the non-parallel model is not valid there, so ",
      "the means that use it are NA, or left out if they have no data (", paste(utils::head(cross$means, 6), collapse = ", "),
      if (length(cross$means) > 6) ", ...", "). Take the means elsewhere (other covariate values or levels), or make ",
      "the slopes parallel."), "caution")
  }
  if (length(sep)) {
    rows$sep <- pm_advice("class_separation", paste0(
      "No or almost no observations of some classes at some levels (", paste(utils::head(sep, 6), collapse = ", "),
      if (length(sep) > 6) ", ...", "): their probabilities are estimated at about 0 (separation), where the ",
      "standard errors and tests are not usable. Merge rare classes or levels, or leave the factor out."), "caution")
  }
  if (length(others) && what != "link") {
    rows$avg <- pm_advice("class_prob_average", paste0(
      "The ", if (what == "mean_class") "mean classes" else "class probabilities", " average those of each cell ",
      "over ", paste(others, collapse = ", "), " on the probability scale (as emmeans' mode = \"prob\"; ",
      if (identical(weights, "equal")) "equal weights" else paste0("weights = \"", weights, "\""), "), not ",
      "the probabilities at an average linear predictor."), "note")
  }
  if (outside) {
    rows$out <- pm_advice("class_mean_outside", paste0(
      "Some limits of the mean class fall outside 1 to ", length(parts$levels), ": they are Wald limits on the ",
      "class scale (as its pairs); mean_type = \"prob\" gives the class probabilities with limits inside 0-1."),
      "note")
  }
  pb <- pm_advice_limits$class_prob_bound
  if (what == "prob_diff" && length(p) && any(p < pb | p > 1 - pb, na.rm = TRUE)) {
    rows$bound <- pm_advice("class_prob_near_bound", paste(
      "Some probabilities are below 0.05 or above 0.95: differences of probabilities are Wald tests on the",
      "probability scale, less exact there; mean_type = \"prob\" tests on the logit scale (odds ratios) and gives",
      "these differences with better limits (its 'response' columns)."), "note")
  }
  if (what == "link" && identical(parts$family, "multinomial")) {
    rows$ref <- pm_advice("class_reference", paste0(
      "Each predictor is the log odds of a class against the reference class '", parts$reference, "': its means ",
      "and pairs depend on that choice; the class probabilities (mean_type = \"prob\") do not."), "note")
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}
