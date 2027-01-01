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
  [`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md),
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
| `ratio_model_scale` | predictmeans | `average = "response"`: the pairs' ratios are of the model-scale means and differ from the ratios of the response means shown |
| `bias_adjust` | predictmeans, covariatemeans | back-transformed means are a typical cluster's or a median, not the mean |
| `contrast_common_cells` | contrastmeans, pm_joint | contrasts (tests) are estimated on the cells their means share |
| `small_df` | predictmeans, contrastmeans | degrees of freedom below 5 |
| `overdispersion_trials` | predictmeans, contrastmeans | inner-outer df count binomial trials and the Pearson test of the fit gives p \< 0.2 (caution below 0.05): add an observation-level random effect or count rows |
| `many_tests_unadjusted` | predictmeans, contrastmeans | 6 or more requested tests with `adj = "none"` |
| `correlation_at_bound` | every means function, varcomp and heritability, for dwreml fits; se_ranef | a correlation stopped at its bound (dwreml: 0.998; lmer: +-1): it counts as known, so tests between the units it links have far too many df, and SEs of random effects do not allow for it |
| `singular_fit` | predictmeans, contrastmeans, R2_model, semireg | a variance at zero or a correlation at +-1 |
| `mmrm_kr_parametrisation` | predictmeans, contrastmeans, covariatemeans, pm_slopes | the SEs use mmrm's default `vcov = "Kenward-Roger"`, which differs from SAS DDFM=KR; `"Kenward-Roger-Linear"` equals it |
| `mmrm_few_subjects` | pm_joint, contrastmeans (`joint = TRUE`), permmodels (`refit = FALSE`) | a joint test of differences between visits, or of an interaction with the visits, of an `mmrm` fit without Kenward-Roger df (or with the covariance held fixed), an unstructured covariance and few subjects for it: true nulls are rejected too often (simulation: 13-15% and 19% at 5% with 14 subjects and 4 visits); also `toep`, `toeph`, `ad`, `adh` with fewer than 20 subjects |
| `scam_constraint` | pm_slopes | a slope of a scam fit's shape-constrained smooth within 2 SE of 0 (a flat stretch, the edge of the constraint): normal limits covered 74% for 95% there in a simulation |
| `sommer_df` | predictmeans, contrastmeans, pm_joint, covariatemeans, pm_slopes | a sommer fit with a random term not made of factors (z tests), or with containment df under 30 and unbalanced groups (SEs without a Kenward-Roger adjustment) |
| `dwreml_df` | predictmeans, contrastmeans, pm_joint, covariatemeans, pm_slopes | a dwreml fit tested with residual df or z and unadjusted SEs (asked for, or no Kenward-Roger df could be computed) |
| `across_responses` | predictmeans, contrastmeans | a fit of several responses ([`cbind()`](https://rdrr.io/r/base/cbind.html)) compared between its responses |
| `vglm_normal` | predictmeans, contrastmeans, covariatemeans, pm_slopes | a `vglm` fit of a normal family (`uninormal`, `binormal`): ML standard deviations and normal limits, at least 3% narrower than t limits |
| `gee_few_clusters` | predictmeans, contrastmeans, covariatemeans, pm_slopes | a `geeglm` or `gee` fit with fewer than 40 clusters: its sandwich SEs are too small (simulation: 11% of true nulls rejected at 5% with 10 clusters) |
| `survey_margins_fixed` | predictmeans, contrastmeans, pm_joint, covariatemeans, pm_slopes | a `svyglm` fit with `weights = "rows"`, `"proportional"`, `"cells"` or `"outer"` whose data rows could not be checked against the means: the SEs hold the covariate mix or the shares fixed (single means covered 73-83% in a simulation) |
| `survey_covariates_fixed` | predictmeans, contrastmeans, covariatemeans, pm_slopes | a `svyglm` fit with `weights = "proportional"`, `"outer"` or `"cells"` and covariates held at one value: the means are not population means and their SEs leave out the covariates' sampling error (`weights = "rows"` averages over them) |
| `survival_model` | predictmeans, contrastmeans, covariatemeans, pm_slopes | a Cox model with robust SEs by cluster (marginal hazard ratios of the working-independence model; the sandwich gives their SEs) or a frailty / random effect (conditional ones) |
| `posterior_not_converged` | predictmeans, contrastmeans, varcomp (Bayesian fits) | the draws of the coefficients have a largest Rhat above 1.01 or a smallest bulk ESS below 400 |
| `posterior_few_draws` | predictmeans, contrastmeans, varcomp (Bayesian fits) | fewer than 1,000 posterior draws: the interval limits have a large Monte Carlo error |
| `bayes_prob_medians` | predictmeans (Bayesian ordinal fits) | the posterior medians of a mean's class probabilities sum to more than 0.001 away from 1 |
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
| `clmm_link_swapped` | predictmeans, contrastmeans, covariatemeans, pm_slopes, pm_joint | an [`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html) fit with `cloglog` and `loglog` the wrong way round (one random term) |
| `class_separation` | predictmeans | a class with no observations at some levels (probability at 0, SEs not usable) |
| `class_prob_average` | predictmeans | class probabilities averaged over other variables on the probability scale |
| `class_prob_near_bound` | predictmeans | differences of probabilities near 0 or 1 (`mean_type = "prob_diff"`) |
| `class_reference` | predictmeans | multinomial linear predictors depend on the reference class |
| `class_crossing` | predictmeans | cumulative curves of a non-parallel fit cross: the means that use those points are NA |
| `class_mean_outside` | predictmeans | limits of a mean class outside 1 to J (Wald limits on the class scale) |
| `few_permutations` | permmodels, bootmodels | fewer than 999 resamples and a p-value at the floor or near 0.05 |
| `failed_resamples` | permmodels, bootmodels | 5% or more of the refits to resampled data failed and were left out: the p-values come from the others (none at all: an error, never p = 1) |
| `r2_latent_scale` | R2_model | a non-gaussian model: R2 on the link scale |
| `r2_correlated_residuals` | R2_model | a dwreml fit with correlated residuals, e.g. AR(1) x AR(1): their trend counts as residual, as a random term it would not |
| `r2_plot_error` | R2_model | a dwreml fit with a random term of `units` (one effect per plot): it counts as residual |
| `variance_at_zero` | varcomp, se_ranef | a variance estimated as zero |
| `few_re_levels` | varcomp, se_ranef, and every front end of a mixed model | a random effect with fewer than 5 levels |
| `variance_test_boundary` | varcomp | how to test a variance against zero (`test = TRUE`) |
| `ranef_conditional_fixed` | se_ranef | conditional SEs of a random term that contains a fixed factor |
| `fa_mixed_signs` | pm_fa | FA1 loadings of both signs: no overall performance over all sites |
| `fa_no_specific` | pm_fa | an `rr()` term without specific variances beside it |
| `fa_specific_zero` | pm_fa | a specific variance estimated as 0 (100% explained) |
| `blup_se_unadjusted` | pm_fa, se_ranef | the uncertainty of the variance parameters could not be computed: SEs and limits too small |
| `fa_other_terms` | pm_fa | another random term of the genotypes, not in the summary |
| `smooth_linear` | semireg | a smooth with variance 0 (its unpenalised part only) |
| `random_matrix` | predictmeans, covariatemeans, pm_slopes | a random term whose covariate is a numeric matrix (a spline or spatial basis given as Z): means hold it at 0; curves and slopes are the fixed part only |
| `smooths_left_out` | predictmeans, contrastmeans, pm_joint, covariatemeans, pm_slopes | the model is the mixed model inside a [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md) fit (`fit$semer`): its smooths are held at 0, so differences between levels with curves of their own, curves and slopes leave them out (a note when only a common smooth is left out: differences are right); use the fit itself |
| `gam_residual_df` | predictmeans, contrastmeans, pm_joint, covariatemeans, pm_slopes | a `gam()` (`bam`, `scam`) fit with random effects as `s(g, bs = "re")` and `df_method = "residual"`: these comparisons rest on few levels of the random effects, so on the residual df they reject too often (a note when only the limits of single means do); the default has the right df |
| `reml_restart` | semireg | lme4's search first stopped short of the REML (or ML) optimum (some variances at 0, a correlation at +-1, a random slope in very large or small units); searching on reached a higher one, and that fit is used |
| `optimum_not_reached` | every front end of an [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) fit, varcomp, se_ranef, R2_model, heritability, permmodels, bootmodels, permlmer (and a row of pm_check) | [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) stopped short of its REML (or ML) optimum, which can happen at a correlation of +-1 or with a random slope in very large or small units or far from 0 (years, dates): both log-likelihoods, and the [`update()`](https://rdrr.io/r/stats/update.html) call that reaches the higher one. Also `polr()`, `multinom()` and `glmmTMB()` fits 0.005 or more below their maximum log-likelihood, mostly with raw years: centre the covariate |
| `vcov_far_covariate` | every front end of a [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) or `glmmTMB()` fit, varcomp, se_ranef | a covariate far from 0 (raw years) or in very large or small units makes the engine's SEs unreliable, and they could not be computed again: centre or rescale it and refit |
| `joint_mixture` | anova.semireg | a joint test of smooth blocks by the binomial mixture with p between 0.05 and its simulated 5% point (0.2 gaussian, 0.6 otherwise): the mixture is conservative |
| `bias_ratio` | predictmeans, covariatemeans, semipred | bias_adjust with an SD that differs between means (random slopes): the pairs' ratio is a typical cluster's, not that of the adjusted means |
| `not_converged` | semireg and dwreml fits (and predictmeans, semipred of them) | the variance parameters of a dwreml fit had not converged (the step left is over 2% of a standard error); or the semireg fit failed lme4's convergence check, or glmmTMB's Hessian is not positive definite and neither a variance at zero (with a finite covariance) nor a coefficient at the boundary explains it; the remedy fits the engine |
| `pairs_equal_by_model` | predictmeans, contrastmeans | a difference the model fixes at 0 (equal means by its constraints): no test; the means share a letter |
| `param_at_boundary` | every front end of a fit (predictmeans, contrastmeans, covariatemeans, pm_slopes, pm_joint, survmeans, semireg, semipred) | fitted values on a log, logit, probit or cloglog link at the boundary: a fitted cell with a link-scale SE over 10, or a coefficient over 10 with a degenerate SE (complete or quasi-separation in glm, glmer, glmmTMB, polr, clm, Cox, betareg, multinom, vglm, gam and semireg fits); names sparse levels (fewer than 5 responses of one kind), a sparse reference level and the smooths of separated levels. Complete separation (no maximum likelihood estimate: the rows whose linear predictor keeps moving when the fit is iterated further; agrees with detectseparation on binomial glm fits): results that use those rows have no SE, limits or p-value and show their limit, -Inf/+Inf on the link scale and the boundary (such as 0 or 1) on the response scale, or NA where its sign is not determined (two separated levels, a slope, a point outside the level's data or, with a polynomial in x, between its data values, a level a zero-inflation part can explain); the sign does not depend on the units of a covariate. Quasi-separation: the Wald numbers are kept with this caution |
| `component_at_boundary` | every front end of a fit | a zero-inflation part, or the dispersion of a negative binomial or beta-binomial fit, at its bound (a row of its own; a caution when the fit failed, else a note): refit without it and compare, or, when the zero inflation explains a separated level, simplify `ziformula` |
| `loglik_na` | every front end of a fit | the fit's logLik, AIC and BIC are NA: no comparison by AIC or likelihood-ratio test with it |
| `vcov_not_usable` | every front end of a fit | the covariance used has no finite SE for some estimated coefficients |
| `vcov_engine_nan` | semireg, semipred, predictmeans of semireg fits | glmmTMB's own SEs are NaN (variances at 0, and any parameters at the boundary) while the covariance predictmeans uses, given the variance estimates, is finite (reliable only for coefficients not at the boundary) |
| `aliased_fixed` | every front end of a fit | coefficients the fit could not estimate, with the factor pairs confounded in the data |
| `collinear_covariate` | every front end of an lme4 fit | covariates nearly collinear, such as a year and its square: centre the covariate, lme4's estimates are less accurate |
| `gam_reml_aliased` | every front end of a fit | a `gam()` fitted by REML with empty cells or collinear terms: mgcv counts the coefficients it cannot estimate in the scale, so the smoothing parameters and SEs are slightly off |
| `inference_fallback` | semipred | the smoothing-parameter correction or Satterthwaite df were not available (what was used instead) |
| `extrapolation` | semipred, covariatemeans, pm_slopes | predictions beyond the range of the data |
| `extrapolation_cell` | semipred, covariatemeans | curves beyond the data of their cells: their own factor level, the cells of factors in a term with the covariate that they average over, or for a surface the region of [`semiboundary()`](https://dongwenluo.github.io/predictmeans/reference/semiboundary.md); at least 10% of the points more than 10% of the covariate's range outside |
| `contr_overlap` | semipred, covariatemeans | the two curves of `contr` have data over different covariate ranges (at least 10% of the points outside both): where both have data (stronger below 20% overlap) |
| `covariate_confounded` | semipred, covariatemeans | pairs of levels of a factor of the model whose ranges of the covariate overlap less than 20% (not when the covariate is constant within levels): how many pairs, and what to do |
| `low_df_contrast` | semipred, covariatemeans | a difference of curves with fewer than 5 df (usually levels that differ between the groups of a random effect) |
| `pointwise_regions` | semipred, covariatemeans | regions of difference read from pointwise limits |
| `smooth_other_covariate` | semipred | a smooth in the prediction does not involve `covariate` (adds a constant) |
| `nonestimable_slopes` | pm_slopes | the covariate is aliased with a factor: slopes NA, their differences kept |
| `slopes_averaged` | pm_slopes | the slope differs between the levels of a factor averaged over (interaction): the slopes shown are averages over it |
| `slopes_equal_by_model` | pm_slopes | no covariate x term interaction: the slopes are equal by assumption |
| `slopes_at_value` | pm_slopes | a curved term or a link: the slopes depend on `at`, or are on the link scale (`scale = "response"` for the mean) |

## See also

[`pm_check`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
(checks of a fit, asked for),
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)

## Examples

``` r
oats <- nlme::Oats
oats$nitro <- factor(oats$nitro)
fm <- lme4::lmer(log(yield) ~ nitro * Variety + (1 | Block), data = oats)
res <- predictmeans(fm, "nitro:Variety", adj = "none")
#> The response is log(yield): the means are also given back-transformed to the original scale (trans = I: no back-transformation).
summary(res)
#> Predicted means for 'nitro:Variety' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> Each mean: for a typical Block (random effects at 0).
#> 
#>  nitro     Variety estimate std.error    df conf.low conf.high response
#>      0 Golden Rain    4.356   0.08721 19.19    4.173     4.538    77.93
#>      0  Marvellous    4.446   0.08721 19.19    4.263     4.628    85.25
#>      0     Victory    4.240   0.08721 19.19    4.058     4.423    69.42
#>    0.2 Golden Rain    4.582   0.08721 19.19    4.399     4.764    97.70
#>    0.2  Marvellous    4.659   0.08721 19.19    4.477     4.841   105.53
#>    0.2     Victory    4.472   0.08721 19.19    4.289     4.654    87.50
#>    0.4 Golden Rain    4.714   0.08721 19.19    4.532     4.897   111.55
#>    0.4  Marvellous    4.761   0.08721 19.19    4.578     4.943   116.83
#>    0.4     Victory    4.687   0.08721 19.19    4.504     4.869   108.49
#>    0.6 Golden Rain    4.815   0.08721 19.19    4.632     4.997   123.31
#>    0.6  Marvellous    4.832   0.08721 19.19    4.650     5.015   125.48
#>    0.6     Victory    4.751   0.08721 19.19    4.568     4.933   115.65
#>  response.std.error response.conf.low response.conf.high group
#>               6.796             64.93              93.52   ab 
#>               7.435             71.03             102.31   a c
#>               6.055             57.85              83.32   b  
#>               8.521             81.41             117.25   cd 
#>               9.204             87.93             126.65   de 
#>               7.631             72.91             105.01   a c
#>               9.729             92.95             133.87   de 
#>              10.189             97.35             140.21   de 
#>               9.461             90.40             130.20   de 
#>              10.754            102.75             147.98   e  
#>              10.944            104.56             150.59   e  
#>              10.086             96.37             138.80   de 
#> 
#> 66 pairwise comparisons; 34 with p < 0.05.
#>                           contrast estimate std.error df  conf.low conf.high
#>       0:Golden Rain - 0:Marvellous -0.08979   0.09233 55 -0.274812  0.095237
#>          0:Golden Rain - 0:Victory  0.11553   0.09233 55 -0.069498  0.300551
#>           0:Marvellous - 0:Victory  0.20531   0.09233 55  0.020289  0.390338
#>    0:Golden Rain - 0.2:Golden Rain -0.22615   0.09233 55 -0.411176 -0.041127
#>     0:Marvellous - 0.2:Golden Rain -0.13636   0.09233 55 -0.321389  0.048660
#>        0:Victory - 0.2:Golden Rain -0.34168   0.09233 55 -0.526702 -0.156653
#>     0:Golden Rain - 0.2:Marvellous -0.30324   0.09233 55 -0.488263 -0.118213
#>      0:Marvellous - 0.2:Marvellous -0.21345   0.09233 55 -0.398475 -0.028426
#>         0:Victory - 0.2:Marvellous -0.41876   0.09233 55 -0.603789 -0.233740
#>   0.2:Golden Rain - 0.2:Marvellous -0.07709   0.09233 55 -0.262111  0.107938
#>        0:Golden Rain - 0.2:Victory -0.11587   0.09233 55 -0.300896  0.069153
#>         0:Marvellous - 0.2:Victory -0.02608   0.09233 55 -0.211108  0.158941
#>            0:Victory - 0.2:Victory -0.23140   0.09233 55 -0.416422 -0.046373
#>      0.2:Golden Rain - 0.2:Victory  0.11028   0.09233 55 -0.074744  0.295305
#>       0.2:Marvellous - 0.2:Victory  0.18737   0.09233 55  0.002342  0.372391
#>    0:Golden Rain - 0.4:Golden Rain -0.35870   0.09233 55 -0.543726 -0.173677
#>     0:Marvellous - 0.4:Golden Rain -0.26891   0.09233 55 -0.453938 -0.083889
#>        0:Victory - 0.4:Golden Rain -0.47423   0.09233 55 -0.659252 -0.289203
#>  0.2:Golden Rain - 0.4:Golden Rain -0.13255   0.09233 55 -0.317574  0.052475
#>   0.2:Marvellous - 0.4:Golden Rain -0.05546   0.09233 55 -0.240488  0.129561
#>      0.2:Victory - 0.4:Golden Rain -0.24283   0.09233 55 -0.427854 -0.057805
#>     0:Golden Rain - 0.4:Marvellous -0.40493   0.09233 55 -0.589954 -0.219905
#>      0:Marvellous - 0.4:Marvellous -0.31514   0.09233 55 -0.500167 -0.130118
#>         0:Victory - 0.4:Marvellous -0.52046   0.09233 55 -0.705481 -0.335432
#>   0.2:Golden Rain - 0.4:Marvellous -0.17878   0.09233 55 -0.363803  0.006246
#>    0.2:Marvellous - 0.4:Marvellous -0.10169   0.09233 55 -0.286716  0.083333
#>       0.2:Victory - 0.4:Marvellous -0.28906   0.09233 55 -0.474083 -0.104034
#>   0.4:Golden Rain - 0.4:Marvellous -0.04623   0.09233 55 -0.231253  0.138796
#>        0:Golden Rain - 0.4:Victory -0.33087   0.09233 55 -0.515891 -0.145842
#>         0:Marvellous - 0.4:Victory -0.24108   0.09233 55 -0.426103 -0.056054
#>            0:Victory - 0.4:Victory -0.44639   0.09233 55 -0.631417 -0.261368
#>      0.2:Golden Rain - 0.4:Victory -0.10471   0.09233 55 -0.289739  0.080310
#>       0.2:Marvellous - 0.4:Victory -0.02763   0.09233 55 -0.212653  0.157396
#>          0.2:Victory - 0.4:Victory -0.21500   0.09233 55 -0.400020 -0.029971
#>      0.4:Golden Rain - 0.4:Victory  0.02783   0.09233 55 -0.157190  0.212859
#>       0.4:Marvellous - 0.4:Victory  0.07406   0.09233 55 -0.110961  0.259088
#>    0:Golden Rain - 0.6:Golden Rain -0.45892   0.09233 55 -0.643944 -0.273895
#>     0:Marvellous - 0.6:Golden Rain -0.36913   0.09233 55 -0.554156 -0.184107
#>        0:Victory - 0.6:Golden Rain -0.57445   0.09233 55 -0.759470 -0.389421
#>  0.2:Golden Rain - 0.6:Golden Rain -0.23277   0.09233 55 -0.417792 -0.047743
#>   0.2:Marvellous - 0.6:Golden Rain -0.15568   0.09233 55 -0.340706  0.029343
#>      0.2:Victory - 0.6:Golden Rain -0.34305   0.09233 55 -0.528073 -0.158024
#>  0.4:Golden Rain - 0.6:Golden Rain -0.10022   0.09233 55 -0.285243  0.084806
#>   0.4:Marvellous - 0.6:Golden Rain -0.05399   0.09233 55 -0.239014  0.131035
#>      0.4:Victory - 0.6:Golden Rain -0.12805   0.09233 55 -0.313077  0.056972
#>     0:Golden Rain - 0.6:Marvellous -0.47641   0.09233 55 -0.661437 -0.291388
#>      0:Marvellous - 0.6:Marvellous -0.38662   0.09233 55 -0.571649 -0.201600
#>         0:Victory - 0.6:Marvellous -0.59194   0.09233 55 -0.776963 -0.406914
#>   0.2:Golden Rain - 0.6:Marvellous -0.25026   0.09233 55 -0.435285 -0.065236
#>    0.2:Marvellous - 0.6:Marvellous -0.17317   0.09233 55 -0.358199  0.011850
#>  statistic   p.value  ratio response
#>    -0.9725    0.3351 0.9141   -7.321
#>     1.2513    0.2161 1.1225    8.502
#>     2.2238   0.03029 1.2279   15.822
#>    -2.4495   0.01752 0.7976  -19.775
#>    -1.4770    0.1454 0.8725  -12.454
#>    -3.7008 0.0004986 0.7106  -28.277
#>    -3.2844  0.001781 0.7384  -27.604
#>    -2.3119   0.02455 0.8078  -20.284
#>    -4.5357   < 1e-04 0.6579  -36.106
#>    -0.8349    0.4074 0.9258   -7.829
#>    -1.2550    0.2148 0.8906   -9.573
#>    -0.2825    0.7786 0.9743   -2.253
#>    -2.5063   0.01519 0.7934  -18.075
#>     1.1945    0.2374 1.1166   10.202
#>     2.0294   0.04727 1.2061   18.031
#>    -3.8852  0.000277 0.6986  -33.623
#>    -2.9127   0.00517 0.7642  -26.302
#>    -5.1365   < 1e-04 0.6224  -42.125
#>    -1.4357    0.1568 0.8759  -13.848
#>    -0.6007    0.5505 0.9460   -6.018
#>    -2.6301   0.01105 0.7844  -24.049
#>    -4.3859   < 1e-04 0.6670  -38.900
#>    -3.4134  0.001211 0.7297  -31.580
#>    -5.6372   < 1e-04 0.5942  -47.402
#>    -1.9364   0.05796 0.8363  -19.126
#>    -1.1014    0.2755 0.9033  -11.296
#>    -3.1309   0.00279 0.7490  -29.327
#>    -0.5007    0.6186 0.9548   -5.278
#>    -3.5837 0.0007189 0.7183  -30.561
#>    -2.6112   0.01161 0.7858  -23.240
#>    -4.8350   < 1e-04 0.6399  -39.063
#>    -1.1342    0.2616 0.9006  -10.786
#>    -0.2993    0.7659 0.9727   -2.956
#>    -2.3287   0.02358 0.8065  -20.987
#>     0.3015    0.7642 1.0282    3.062
#>     0.8022    0.4259 1.0769    8.340
#>    -4.9707   < 1e-04 0.6320  -45.381
#>    -3.9982 0.0001919 0.6913  -38.061
#>    -6.2220   < 1e-04 0.5630  -53.883
#>    -2.5212   0.01462 0.7923  -25.606
#>    -1.6862   0.09742 0.8558  -17.777
#>    -3.7156 0.0004758 0.7096  -35.808
#>    -1.0855    0.2824 0.9046  -11.759
#>    -0.5848    0.5611 0.9474   -6.481
#>    -1.3870     0.171 0.8798  -14.821
#>    -5.1601   < 1e-04 0.6210  -47.557
#>    -4.1876 0.0001027 0.6793  -40.237
#>    -6.4114   < 1e-04 0.5533  -56.059
#>    -2.7106   0.00894 0.7786  -27.782
#>    -1.8757   0.06601 0.8410  -19.953
#> ... 16 more rows: the pairs element (tidy(x, "pairs")) has them all.
#> 
#> SED: 0.09233 (equal for all pairs)
#> LSD (5%): 0.185 (equal for all pairs)
#> p-values: t tests, not adjusted.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> Back-transformed by the inverse of log(yield) (the response in the model formula): 'response' is the median of yield for one observation (also the geometric mean); bias_adjust = TRUE gives the mean.
#> 
#> Advice:
#> i 'response' is the median of the response for one observation (also the
#>   geometric mean for a log), not the mean. If the mean on the original
#>   scale is wanted (totals, averages to report), use bias_adjust = TRUE.
#> i 66 pairs tested without adjustment: some will be significant by chance.
#>   If they are a family, use adj = "holm" (any design) or "tukey"/"mvt" (all
#>   pairs).
advice(res)
#>                      id level
#> 1           bias_adjust  note
#> 2 many_tests_unadjusted  note
#>                                                                                                                                                                                                                text
#> 1 'response' is the median of the response for one observation (also the geometric mean for a log), not the mean. If the mean on the original scale is wanted (totals, averages to report), use bias_adjust = TRUE.
#> 2                                                         66 pairs tested without adjustment: some will be significant by chance. If they are a family, use adj = "holm" (any design) or "tukey"/"mvt" (all pairs).
```
