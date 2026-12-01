# Posterior draws of the coefficients of a Bayesian fit

The adapter generic for Bayesian model classes (see
[`pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)):
an S x p matrix of posterior draws of the fixed-effect coefficients,
columns named as
[`pm_coef()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
names them, or `NULL` for a fit that has none. A class whose
`pm_draws()` gives draws is analysed by the draws in
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
and
[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md):
posterior medians, posterior SDs, equal-tailed credible intervals and
the probability of direction, with no df and no p-values.

`brmsfit` (brms) and `stanreg` (rstanarm) fits have their own methods:
the draws of the coefficients of the mean, named as the columns of its
design. For another Bayesian class write a `pm_draws()` method, with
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
```

## Arguments

- model:

  A fitted model.

- ...:

  Not used.

## Value

A numeric matrix (draws in rows, coefficients in columns), or `NULL`.

## What is done for Bayesian fits

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  (curves, and with `contr` the difference of two curves, with a
  simultaneous band over the covariate for `band = "simultaneous"`) and
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md):
  means, pairs, contrasts, curves and slopes from the draws; the inverse
  link (or `trans`) of each draw; `bias_adjust = TRUE`: the mean over
  the random effects of each draw; with `adj`, simultaneous bands (Besag
  et al. 1995) and letters; `equivalence`: the posterior probability
  within the margins (`p.rope`).

- [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md):
  the variance components;
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md):
  Nakagawa's R2 of each draw;
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md):
  Rhat, effective sample sizes, divergent transitions;
  [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md):
  trace and density of each coefficient by chain; `autoplot()`: means,
  pairs and the posterior of each (`type = "draws"`).

- brms `weibull()`, `exponential()` and `lognormal()` with `cens()`:
  time ratios, hazard ratios exp(-k d) per draw (Weibull, exponential),
  and
  [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)
  curves and medians, of a typical cluster or averaged over the random
  effects (`marginal = TRUE`).

## What is not done (it stops with a message)

- [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
  [`df_term()`](https://dongwenluo.github.io/predictmeans/reference/df_term.md),
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md),
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
  [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md),
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md),
  [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md),
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md),
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md),
  joint F tests (`contrastmeans(joint = TRUE)`, the test of equal curves
  of `covariatemeans(contr = )`), `varcomp(test = TRUE)`, `permlist`.

- brms: families other than gaussian, student, skew_normal, binomial,
  bernoulli, beta_binomial, poisson, negbinomial, geometric, gamma,
  inverse.gaussian, beta, lognormal, weibull and exponential (so no
  zero-inflated, hurdle, ordinal, categorical, mixture or `cox()`
  models); multivariate and non-linear formulas; smooths, Gaussian
  processes, `mo()`, `me()`, `mi()`, category-specific and
  autocorrelation terms, offsets. A modelled `sigma` or `shape` leaves
  the means of `mu` as they are, but survival curves and hazard ratios
  need one shape or sigma for all rows.

- rstanarm: models other than `stan_glm()`, `stan_glmer()`,
  `stan_lmer()`, `stan_lm()`, `stan_glm.nb()`, `stan_glmer.nb()` and
  `stan_aov()`.

- `bias_adjust`,
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  and `survmeans(marginal = TRUE)` with random slopes (random intercepts
  only);
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  for families other than gaussian and binomial.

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
the limits (fewer than 1,000). Checked against emmeans' draws,
bayestestR, brms'
[`VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html) and
[`integrate()`](https://rdrr.io/r/stats/integrate.html)
(`tests/testthat/test-bayes.R`). Two results have no outside reference:
Nakagawa's R2 of each draw (checked by hand from the draws, and against
[`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
of `lmer` within 5% with weak priors) and the survival quantities of
brms fits (checked against their closed forms per draw, against
[`integrate()`](https://rdrr.io/r/stats/integrate.html) for the marginal
curves, and against `survreg()` within 5% with flat priors); a check
against SAS PROC PHREG / LIFEREG with a BAYES statement would be an
outside reference.

## References

Besag, J., Green, P., Higdon, D. and Mengersen, K. (1995). Bayesian
computation and stochastic systems. *Statistical Science*, 10, 3-41.

## Examples

``` r
# \donttest{
if (requireNamespace("rstanarm", quietly = TRUE) && requireNamespace("emmeans", quietly = TRUE)) {
  fit <- rstanarm::stan_glm(weight ~ group, data = PlantGrowth, chains = 1, iter = 1000, refresh = 0,
                            seed = 1)
  dim(pm_draws(fit))
  predictmeans(fit, "group", pairwise = TRUE)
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
#>  level1 level2 estimate posterior.sd conf.low conf.high    pd
#>    ctrl   trt1   0.3658       0.2950  -0.2202   0.91610 0.900
#>    ctrl   trt2  -0.4770       0.3168  -1.2040   0.09079 0.950
#>    trt1   trt2  -0.8591       0.3084  -1.5050  -0.31450 0.996
#> Means sharing a letter: the simultaneous band of their difference holds 0.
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
