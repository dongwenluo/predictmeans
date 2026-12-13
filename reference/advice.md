# Advice on a Result

Results of predictmeans functions carry short advice when this fit and
these data call for a choice or a caution the user may not know about:
an unbalanced design, empty cells, a covariate aliased with a factor, a
singular fit, an extrapolated mean, few degrees of freedom, many tests,
too few permutations, and so on. Advice is printed at the end of the
result as an "Advice:" block (`!` a caution: the result may mislead as
it stands; `i` a note: a choice worth knowing). It is never generic, and
no test is run that was not asked for. `advice()` returns it as a data
frame, for code and AI assistants. Report every caution with the result,
in plain words and with the remedy its text gives;
[`pm_publish`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
puts them under the table.

`options(predictmeans.advice = FALSE)` stops the printing; the advice is
still stored.

## Usage

``` r
advice(x)
```

## Arguments

- x:

  A result of
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`anova()`](https://rdrr.io/r/stats/anova.html) of an `lmer` or
  `semireg` fit,
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md),
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md),
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md),
  [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md),
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md),
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md),
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  or
  [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md).

## Value

A data frame with columns `id` (stable, listed below), `level`
(`"caution"` or `"note"`) and `text`; zero rows when there is no advice.

## Advice ids

|  |  |  |
|----|----|----|
| **id** | **from** | **when** |
| `nonestimable_means` | predictmeans, covariatemeans | some means cannot be estimated (NA) |
| `empty_cells` | predictmeans | means average over the observed cells only |
| `aliased_covariate` | predictmeans | a covariate is constant within a factor's levels |
| `large_se` | predictmeans | a mean's SE is over 3 times the median SE |
| `lsd_varies` | predictmeans | the average LSD judges some pair differently from its own test |
| `bias_adjust` | predictmeans, covariatemeans | back-transformed means are a typical cluster's or a median, not the mean |
| `contrast_common_cells` | contrastmeans, pm_joint | contrasts (tests) are estimated on the cells their means share |
| `small_df` | predictmeans, contrastmeans | degrees of freedom below 5 |
| `overdispersion_trials` | predictmeans, contrastmeans | inner-outer df count binomial trials and the Pearson test of the fit gives p \< 0.2 (caution below 0.05): add an observation-level random effect or count rows |
| `many_tests_unadjusted` | predictmeans, contrastmeans | 6 or more requested tests with `adj = "none"` |
| `singular_fit` | predictmeans, contrastmeans, R2_model, semireg | a variance at zero or a correlation at +-1 |
| `mmrm_kr_parametrisation` | predictmeans, contrastmeans, covariatemeans, pm_slopes | the SEs use mmrm's default `vcov = "Kenward-Roger"`, which differs from SAS DDFM=KR; `"Kenward-Roger-Linear"` equals it |
| `survival_model` | predictmeans, contrastmeans, covariatemeans, pm_slopes | a Cox model with robust SEs by cluster (marginal hazard ratios of the working-independence model; the sandwich gives their SEs) or a frailty / random effect (conditional ones) |
| `posterior_not_converged` | predictmeans, contrastmeans, varcomp (Bayesian fits) | the draws of the coefficients have a largest Rhat above 1.01 or a smallest bulk ESS below 400 |
| `posterior_few_draws` | predictmeans, contrastmeans, varcomp (Bayesian fits) | fewer than 1,000 posterior draws: the interval limits have a large Monte Carlo error |
| `foreign_basis` | predictmeans, contrastmeans, covariatemeans, pm_slopes | a model class without an adapter in predictmeans, handled through emmeans or marginaleffects ([`?pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)) |
| `gam_first_predictor` | predictmeans, contrastmeans, covariatemeans, pm_slopes | a `gam` family with several linear predictors (`gaulss`, `gammals`, `twlss`, `ziplss`, ...): which predictor the means are of, and their scale |
| `anova_unbalanced_typeI`, `_typeII`, `_typeIII` | anova | unbalanced data: what the type tests |
| `anova_nested_in_data` | anova | a factor nested in another in the data, without the nesting in the model |
| `h2_standard_unbalanced` | heritability | the standard form with unequal plots per genotype or incomplete blocks |
| `h2_forms_differ` | heritability | the forms differ by more than 0.1 |
| `h2_above_one` | heritability | a family heritability above 1 (beyond or within its sampling error) |
| `h2_genotype_zero` | heritability | the genotypic variance estimated as 0 |
| `h2_genotype_nested` | heritability | genotypes nested in a fixed factor |
| `anova_empty_cells` | anova | empty cells: no type tests a main effect over all cells |
| `anova_covariate_zero` | anova | Type III with a covariate in an interaction (tests at covariate = 0) |
| `check_<name>` | pm_check | a check worth a look (the note of its row) |
| `variogram_spatial` | residvariogram | neighbouring plots more alike than the model allows |
| `variogram_neighbours` | residvariogram | neighbouring plots less alike than the model allows (competition) |
| `variogram_trend` | residvariogram | the variogram leaves the envelope at longer lags only |
| `variogram_incomplete` | residvariogram | more than 10% of the grid positions empty |
| `ordinal_cell_average` | predictmeans | class probabilities averaged over the cells of other variables |
| `ordinal_mean_class` | predictmeans | the mean class scores the classes as equally spaced |
| `ordinal_typical_subject` | predictmeans | clmm class probabilities for a typical subject (random effects at 0), or averaged over subjects with `bias_adjust = TRUE` |
| `class_separation` | predictmeans | a class with no observations at some levels (probability at 0, SEs not usable) |
| `class_prob_average` | predictmeans | class probabilities averaged over other variables on the probability scale |
| `class_prob_near_bound` | predictmeans | differences of probabilities near 0 or 1 (`mean_type = "prob_diff"`) |
| `class_reference` | predictmeans | multinomial linear predictors depend on the reference class |
| `class_crossing` | predictmeans | cumulative curves of a non-parallel fit cross: the means that use those points are NA |
| `class_mean_outside` | predictmeans | limits of a mean class outside 1 to J (Wald limits on the class scale) |
| `few_permutations` | permmodels, bootmodels | fewer than 999 resamples and a p-value at the floor or near 0.05 |
| `failed_resamples` | permmodels, bootmodels | 5% or more of the refits to resampled data failed and were left out: the p-values come from the others (none at all: an error, never p = 1) |
| `r2_latent_scale` | R2_model | a non-gaussian model: R2 on the link scale |
| `variance_at_zero` | varcomp, se_ranef | a variance estimated as zero |
| `few_re_levels` | varcomp, se_ranef, and every front end of a mixed model | a random effect with fewer than 5 levels |
| `variance_test_boundary` | varcomp | how to test a variance against zero (`test = TRUE`) |
| `ranef_conditional_fixed` | se_ranef | conditional SEs of a random term that contains a fixed factor |
| `smooth_linear` | semireg | a smooth with variance 0 (its unpenalised part only) |
| `joint_mixture` | anova.semireg | a joint test of smooth blocks by the binomial mixture with p between 0.05 and its simulated 5% point (0.2 gaussian, 0.6 otherwise): the mixture is conservative |
| `bias_ratio` | predictmeans, covariatemeans, semipred | bias_adjust with an SD that differs between means (random slopes): the pairs' ratio is a typical cluster's, not that of the adjusted means |
| `not_converged` | semireg (and predictmeans, semipred of its fits) | the fit failed lme4's convergence check, or glmmTMB's Hessian is not positive definite and neither a variance at zero (with a finite covariance) nor a coefficient at the boundary explains it; the remedy fits the engine |
| `param_at_boundary` | every front end of a fit (predictmeans, contrastmeans, covariatemeans, pm_slopes, pm_joint, survmeans, semireg, semipred) | fitted values on a log, logit, probit or cloglog link at the boundary: a fitted cell with a link-scale SE over 10, or a coefficient over 10 with a degenerate SE (complete or quasi-separation in glm, glmer, glmmTMB, polr, clm, Cox, betareg, multinom, vglm, gam and semireg fits); names sparse levels (fewer than 5 responses of one kind), a sparse reference level and the smooths of separated levels. Complete separation (no maximum likelihood estimate: the rows whose linear predictor keeps moving when the fit is iterated further; agrees with detectseparation on binomial glm fits): results that use those rows have no SE, limits or p-value and show their limit, -Inf/+Inf on the link scale and the boundary (such as 0 or 1) on the response scale, or NA where its sign is not determined (two separated levels, a slope, a point outside the level's data or, with a polynomial in x, between its data values, a level a zero-inflation part can explain); the sign does not depend on the units of a covariate. Quasi-separation: the Wald numbers are kept with this caution |
| `component_at_boundary` | every front end of a fit | a zero-inflation part or a negative binomial size at its bound (a row of its own; a caution when the fit failed, else a note): refit without it and compare, or, when the zero inflation explains a separated level, simplify `ziformula` |
| `loglik_na` | every front end of a fit | the fit's logLik, AIC and BIC are NA: no comparison by AIC or likelihood-ratio test with it |
| `vcov_not_usable` | every front end of a fit | the covariance used has no finite SE for some estimated coefficients |
| `vcov_engine_nan` | semireg, semipred, predictmeans of semireg fits | glmmTMB's own SEs are NaN (variances at 0, and any parameters at the boundary) while the covariance predictmeans uses, given the variance estimates, is finite (reliable only for coefficients not at the boundary) |
| `aliased_fixed` | every front end of a fit | coefficients the fit could not estimate, with the factor pairs confounded in the data |
| `inference_fallback` | semipred | the smoothing-parameter correction or Satterthwaite df were not available (what was used instead) |
| `extrapolation` | semipred, covariatemeans, pm_slopes | predictions beyond the range of the data |
| `extrapolation_cell` | semipred, covariatemeans | curves beyond the data of their cells: their own factor level, the cells of factors in a term with the covariate that they average over, or for a surface the region of [`semiboundary()`](https://dongwenluo.github.io/predictmeans/reference/semiboundary.md); at least 10% of the points more than 10% of the covariate's range outside |
| `contr_overlap` | semipred, covariatemeans | the two curves of `contr` have data over different covariate ranges (at least 10% of the points outside both): where both have data (stronger below 20% overlap) |
| `covariate_confounded` | semipred, covariatemeans | pairs of levels of a factor of the model whose ranges of the covariate overlap less than 20% (not when the covariate is constant within levels): how many pairs, and what to do |
| `low_df_contrast` | semipred, covariatemeans | a difference of curves with fewer than 5 df (usually levels that differ between the groups of a random effect) |
| `pointwise_regions` | semipred, covariatemeans | regions of difference read from pointwise limits |
| `smooth_other_covariate` | semipred | a smooth in the prediction does not involve `covariate` (adds a constant) |
| `nonestimable_slopes` | pm_slopes | the covariate is aliased with a factor: slopes NA, their differences kept |
| `slopes_equal_by_model` | pm_slopes | no covariate x term interaction: the slopes are equal by assumption |
| `slopes_at_value` | pm_slopes | a curved term or a link: the slopes depend on `at`, or are on the link scale (`scale = "response"` for the mean) |

## Examples

``` r
oats <- nlme::Oats
oats$nitro <- factor(oats$nitro)
fm <- lme4::lmer(log(yield) ~ nitro * Variety + (1 | Block), data = oats)
res <- predictmeans(fm, "nitro:Variety", adj = "none")
#> The response is log(yield): the means are also given back-transformed to the original scale (trans = I for the model scale only).
advice(res)
#>                      id level
#> 1           bias_adjust  note
#> 2 many_tests_unadjusted  note
#>                                                                                                                                                                                             text
#> 1 'response' is the median of the original scale (the geometric mean for a log), not the mean. If the mean on the original scale is wanted (totals, averages to report), use bias_adjust = TRUE.
#> 2                                      66 pairs tested without adjustment: some will be significant by chance. If they are a family, use adj = "holm" (any design) or "tukey"/"mvt" (all pairs).
```
