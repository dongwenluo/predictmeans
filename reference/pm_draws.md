# Posterior Draws of the Coefficients of a Bayesian Fit

The adapter generic for Bayesian model classes (see
[`pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)):
an S x p matrix of posterior draws of the fixed-effect coefficients,
columns named as
[`pm_coef()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
names them, or `NULL` for a fit that has none. A class whose
`pm_draws()` gives draws is analysed by the draws in
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
and the other front ends: posterior medians, posterior SDs, equal-tailed
credible intervals and the probability of direction, with no df and no
p-values.

brms (`brmsfit`), rstanarm (`stanreg`) and `MCMCglmm` fits have their
own methods. For another Bayesian class write a `pm_draws()` method,
with
[`pm_coef()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
(the posterior means),
[`pm_vcov()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
and
[`pm_basis()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md).

## Usage

``` r
pm_draws(model, ...)

# Default S3 method
pm_draws(model, ...)

# S3 method for class 'pm_foreign'
pm_draws(model, ...)

# S3 method for class 'pm_bayesfit'
pm_draws(model, ...)

# S3 method for class 'brmsfit'
pm_draws(model, ...)

# S3 method for class 'stanreg'
pm_draws(model, ...)

# S3 method for class 'MCMCglmm'
pm_draws(model, ...)
```

## Arguments

- model:

  A fitted model.

- ...:

  Not used.

## Value

A numeric matrix (draws in rows, coefficients in columns), or `NULL`.

## What each function gives

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md):

  Means, pairs, contrasts and slopes from the draws; the inverse link
  (or `trans`) of each draw; `bias_adjust = TRUE`: the mean over the
  random effects of each draw; with `adj`, simultaneous bands (Besag et
  al. 1995) and letters; `equivalence`: the posterior probability within
  the margins (`p.rope`).

- [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md):

  Curves, and with `contr` the difference of two curves, with a
  simultaneous band over the covariate for `band = "simultaneous"`.

- [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
  `contrastmeans(joint = TRUE)`:

  In place of the F test, the posterior region through 0 of several
  contrasts: `d2`, the Mahalanobis distance of 0 from the posterior, and
  `p.contour` = (b + 1) / (S + 1), b of the S draws at least as far from
  the posterior mean (Box and Tiao's contour probability).

- [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md):

  The variance components; Nakagawa's R2 of each draw (gaussian and
  binomial families; gaussian MCMCglmm fits).

- [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md),
  [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md),
  `autoplot()`:

  Rhat, effective sample sizes and divergent transitions; trace and
  density of each coefficient by chain; means, pairs and the posterior
  of each (`type = "draws"`).

- [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md):

  Survival curves and medians of brms survival fits.

Random intercepts and slopes enter `bias_adjust`,
[`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
and `survmeans(marginal = TRUE)` by the variance at a row, z' Sigma z
for each draw (z the row's values of the random-effect terms); a random
slope whose variable is not a column of the fixed-effect design stops
(its value at the means is not known).

## brms families

- One mean:

  gaussian, student, skew_normal, binomial, bernoulli, beta_binomial,
  poisson, negbinomial, geometric, gamma, inverse.gaussian, beta.

- Survival, with `cens()`:

  `weibull()`, `exponential()` and `lognormal()`: time ratios, hazard
  ratios exp(-k d) per draw (Weibull, exponential), and curves and
  medians of a typical cluster or averaged over the random effects
  (`marginal = TRUE`). `cox()`: hazard ratios per draw (means relative
  to the data's average linear predictor, as for `coxph()`), and
  survival curves from its spline baseline hazard (NA beyond the
  spline's range).

- Zero-inflated and hurdle:

  Zero-inflated poisson, negbinomial, binomial and beta; hurdle poisson,
  negbinomial, lognormal and gamma. The mean of the count (or non-zero)
  part, and with `mean_type = "overall"` the overall mean per draw ((1 -
  zi) mu; (1 - hu) E(y \| y \> 0); per trial for
  `zero_inflated_binomial`) at each cell, averaged over the cells on the
  response scale, and the pairs as ratios of overall means (pd, bands
  and letters on their log). A zi or hu modelled by predictors enters
  each cell (its variables not in the mean: over their levels, equally),
  and `bias_adjust = TRUE` integrates over the random effects of mu and
  of zi / hu (not when the two are correlated).

- Ordinal:

  `cumulative()`, `sratio()`, `cratio()` and `acat()` (logit): latent
  means x'b - mean(thresholds) (cumulative logit: odds ratios of a
  higher class), and with `mean_type = "prob"` or `"mean_class"` the
  class probabilities or the mean class per draw, each cell's
  probabilities averaged over the cells of the mean (as
  `posterior_epred()` averaged over the other factors, and as for `clm`
  fits).

- Categorical:

  Class probabilities as for
  [`nnet::multinom`](https://rdrr.io/pkg/nnet/man/multinom.html) fits:
  the class a factor of the means, `mean_type = "prob"`, `"prob_diff"`
  or `"link"`; random effects at zero, or with `bias_adjust = TRUE`
  averaged over them for up to 4 classes.

- `mixture()`:

  The overall mean sum_k theta_k E_k by default; with
  `mean_type = "conditional"` the mean of each component, only for
  ordered components; fixed mixing proportions.

A modelled `sigma` or `shape` leaves the means of `mu` as they are, but
survival curves and hazard ratios need one shape or sigma for all rows.

## MCMCglmm fits

The fit keeps no data: give them (`predictmeans(fit, ..., data = d)`) or
store them once (`fit$data <- d`). Families gaussian, poisson,
categorical (two classes) and ordinal; random intercepts and `us()` /
`idh()` structures.

- poisson and categorical: the means are at `units` (the additive
  overdispersion) = 0, a typical observation; `bias_adjust = TRUE`
  averages over `units` and the random effects (the mean).

- ordinal (the `units` variance fixed in the prior): latent means on the
  standard probit scale; class probabilities of an observation, on the
  latent sd sqrt(1 + units), and with `bias_adjust = TRUE` also over the
  random effects.

## What is not done

These stop with a message:

- Tests that need a sampling distribution:
  [`df_term()`](https://dongwenluo.github.io/predictmeans/reference/df_term.md),
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md),
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
  `permlist`, `varcomp(test = TRUE)`, the test of equal curves of
  `covariatemeans(contr = )`; and
  [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md),
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md),
  [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md),
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md),
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md).

- brms: other families than those above (e.g. zero-one-inflated);
  ordinal models with a modelled disc or thresholds that are not
  flexible; multivariate and non-linear formulas; smooths, Gaussian
  processes, `mo()`, `me()`, `mi()`, category-specific and
  autocorrelation terms, offsets.

- rstanarm: models other than `stan_glm()`, `stan_glmer()`,
  `stan_lmer()`, `stan_lm()`, `stan_glm.nb()`, `stan_glmer.nb()` and
  `stan_aov()`.

- MCMCglmm: other families, several responses, other random structures.

- Model checks of the data (posterior predictive checks): use
  `pp_check()` of brms or rstanarm.

## Accuracy and checks

The summaries are exact for the draws: medians and quantiles of the
draws of each quantity (type 7, as
[`bayestestR::eti()`](https://easystats.github.io/bayestestR/reference/eti.html));
with an even number of draws the median averages two draws, so the
median of a back-transformed quantity and the back-transformation of the
median differ in the last digits. Their Monte Carlo error is that of the
draws: the advice says when the draws have not converged (Rhat above
1.01, bulk or tail effective sample size below 400) or are too few for
the limits (fewer than 1,000).

They are checked (the `test-bayes` files of
[`tests/testthat`](https://github.com/dongwenluo/predictmeans/tree/main/tests/testthat))
against

- emmeans' draws, bayestestR, brms'
  [`VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html) and
  `posterior_epred()` (overall means of zero-inflated and hurdle models
  and class probabilities of ordinal ones, averaged over the other
  factors) and [`integrate()`](https://rdrr.io/r/stats/integrate.html);

- [`performance::r2_nakagawa()`](https://easystats.github.io/performance/reference/r2_nakagawa.html)
  of a glmmTMB fit held at each draw's parameter values (gaussian with
  random slopes, Bernoulli); for an aggregated binomial response
  ([`cbind()`](https://rdrr.io/r/base/cbind.html)) performance uses
  another observation-level variance, where predictmeans uses the latent
  pi^2/3;

- for survival, the closed forms per draw, `survreg()` within 5% with
  flat priors, and SAS's own Bayesian fits of the same data (LIFEREG and
  PHREG with a BAYES statement, PROC MCMC with a random institution
  effect;
  [`dev/sas/survival-bayes.sas`](https://github.com/dongwenluo/predictmeans/blob/main/dev/sas/survival-bayes.sas)):
  time ratios within 0.5%, hazard ratios within 1.1%, survival
  probabilities and medians of the frailty model within 4.5% (different
  samplers and priors). On SAS's own draws predictmeans' survival
  formulas reproduce SAS's time ratios, hazard ratios, S(t), marginal
  S(t) and medians to SAS's printed digits.

## References

Besag, J., Green, P., Higdon, D. and Mengersen, K. (1995). Bayesian
computation and stochastic systems. *Statistical Science*, 10, 3-41.

## See also

[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
[`survmeans`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md),
[`pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
(a new model class)

## Examples

``` r
# \donttest{
if (requireNamespace("rstanarm", quietly = TRUE) && requireNamespace("emmeans", quietly = TRUE)) {
  fit <- rstanarm::stan_glm(weight ~ group, data = PlantGrowth, chains = 1, iter = 1000,
                            refresh = 0, seed = 1)
  dim(pm_draws(fit))
  predictmeans(fit, "group", adj = "none")
}
#> Posterior summaries of the means of 'group' (stanreg model, 500 draws)
#> Estimate: posterior median; limits: 95% equal-tailed credible interval; no df
#> 
#>  group estimate posterior.sd conf.low conf.high  n
#>   ctrl    5.018       0.2048    4.634     5.433 10
#>   trt1    4.657       0.2253    4.195     5.072 10
#>   trt2    5.513       0.2186    5.098     5.959 10
#> 
#> Pairwise differences (pd: probability of direction):
#>     contrast level1 level2 estimate posterior.sd conf.low conf.high    pd
#>  ctrl - trt1   ctrl   trt1   0.3658       0.2950  -0.2202   0.91610 0.900
#>  ctrl - trt2   ctrl   trt2  -0.4770       0.3168  -1.2040   0.09079 0.950
#>  trt1 - trt2   trt1   trt2  -0.8591       0.3084  -1.5050  -0.31450 0.996
#> 
#> Advice:
#> ! The draws of the coefficients may not have converged (largest Rhat 1.009,
#>   smallest bulk or tail ESS 127; aim for Rhat <= 1.01 and ESS >= 400): run
#>   longer or more chains before using these summaries.
#> i Only 500 posterior draws: the interval limits (tail quantiles) have a
#>   large Monte Carlo error; use at least 1,000 (e.g. 4 chains of 500 kept
#>   draws).
# }
```
