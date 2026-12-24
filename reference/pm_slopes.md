# Slopes of a Covariate by Group

The slope (rate of change) of the fitted response in a numeric covariate
within each level of a model term, with standard errors, degrees of
freedom, confidence limits and tests, and pairwise comparisons of the
slopes, as
[`emmeans::emtrends()`](https://rvlenth.github.io/emmeans/reference/emtrends.html)
and SAS `ESTIMATE` statements on slope terms.

## Usage

``` r
pm_slopes(model, covariate, modelterm = NULL, at = NULL, conf_level = 0.95, adj = "none",
          df_method = c("auto", "Kenward-Roger", "Satterthwaite", "containment",
            "between-within", "KR-expected", "KR-average", "inner-outer", "residual"),
          vcov_adjust = TRUE,
          weights = c("equal", "proportional", "outer", "cells", "flat", "rows"),
          vcov = NULL, mean_type = NULL, scale = c("link", "response"), ...)
```

## Arguments

- model:

  A fitted model, as for
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).
  Not a
  [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit: the slope of a smooth changes along the covariate;
  `semipred(fit, modelterm, covariate, deriv = 1)` gives it with bands.

- covariate:

  Name (in "quotes") of the numeric covariate.

- modelterm:

  Name (in "quotes") of the factor term whose levels get a slope each,
  e.g. `"Variety"`. `NULL` (the default): one slope, averaged over the
  factors of the model with `weights`.

- at:

  The one value of the covariate where the slopes are taken (matters
  when the covariate enters the model non-linearly or with
  `scale = "response"`); the default is its mean.

- conf_level:

  Confidence level of the limits, the default is 0.95 (`level = 0.05`
  before 2.0).

- adj:

  Adjustment of the p-values of the pairwise comparisons of slopes, as
  in
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).

- df_method, vcov_adjust, weights, vcov:

  As in
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  (a number in `df_method` is a fixed df).

- mean_type:

  For an mgcv gam with several linear predictors: `"lp2"`, ... gives the
  slopes of that predictor (as in
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md));
  `NULL` (the default) the first.

- scale:

  `"link"` (the default): slopes of the linear predictor (of the
  transformed response); `"response"`: slopes of the back-transformed
  mean, see Details.

- ...:

  Not used: `level` (before 2.0) stops with its 2.0 spelling. Bayesian
  fits (`brmsfit`, `stanreg`, `MCMCglmm`; see
  [`pm_draws`](https://dongwenluo.github.io/predictmeans/reference/pm_draws.md)):
  the slopes and their differences are summarised from the posterior
  draws (posterior median, posterior SD, equal-tailed interval,
  probability of direction; with `adj`, simultaneous bands);
  `df_method`, `vcov` and `vcov_adjust` do not apply.

## Value

An object of class `"pm_slopes"`, a list in the layout of
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
([`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) return
its tables, `what = "slopes"` or `"pairs"`):

- slopes:

  one row per level of `modelterm` (one row without it): the factor
  columns, `estimate` (the slope), `std.error`, `df`, `conf.low`,
  `conf.high`, `statistic` (t) and `p.value` (of slope = 0).

- pairs:

  one row per pair of levels: `level1`, `level2`, `estimate` (slope of
  `level1` minus slope of `level2`), `std.error`, `df`, `statistic`,
  `p.value`, `p.adj`, `conf.low`, `conf.high` and, with the adjustments
  that have them (tukey, bonferroni, sidak, scheffe, mvt),
  `adj.conf.low`, `adj.conf.high`: simultaneous limits that leave out 0
  exactly when `p.adj` is below `1 - conf_level`.

- settings:

  `modelterm`, `covariate`, `at`, `scale`, `trans_by` (the
  back-transformation with `scale = "response"`), `response` (the
  response, its link or transformation), `outside_domain` (levels whose
  slope is NA for that reason), `level`, `adjust`, `df_method`,
  `df_cases`, `vcov_adjust`, `vcov`, `source`, `mean_type`, `covariates`
  (the other covariates and their fixed values), `model_class`,
  `version`; for `svyglm` fits `weights` and `survey_margins` (what the
  SEs include: see
  [`Kmatrix`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)).

## Details

By default (`scale = "link"`) the slopes are on the scale of the linear
predictor. They come from the reference grid of
[`Kmatrix`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md):
the change in the K matrix between `at - h` and `at + h`, divided by
`2h` with `h` = 0.0001 times the standard deviation of the covariate.
This is exact when the covariate enters the model linearly (also through
interactions) and a central difference for
[`poly()`](https://rdrr.io/r/stats/poly.html), splines and smooths,
whose slope depends on `at`. Standard errors and degrees of freedom
follow
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md):
for models fitted by REML (`lmer`, `lme`, `gls`) Kenward-Roger (with the
adjusted covariance when `vcov_adjust = TRUE`); with one df per term
(containment, between-within, nlme's df) the smallest df of the terms
with the covariate; otherwise the residual df.

With `scale = "response"` the slopes are of the mean on the response
scale, h(eta) with h the inverse link or the inverse of a transformed
response (as
[`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)):
h'(eta) times the link-scale slope at `at`, with delta-method standard
errors (gradient h'(eta) L + h”(eta) s K) and the same df; e.g. for a
Poisson fit the change in the expected count per unit of the covariate.
The df are those of the link-scale slopes (as for back-transformed
means). Other factors are averaged on the link scale first (eta), as the
means of
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md):
with no other factor this equals
`emmeans::emtrends(regrid = "response")`; with one, emmeans averages the
response-scale slopes instead. As the back-transformed means: random
effects at zero (a typical cluster), an offset at 0, the conditional
part of a zero-inflated fit, and no bias adjustment (after `log(y)` the
slope of the geometric mean); the advice says which applies. They depend
on `at`. A slope whose mean level cannot be estimated, is separated or
lies outside the back-transformation's domain (eta \< 0 for `sqrt(y)`)
is NA, and so are its pairs; with no covariate x term interaction there
are no pairs, as on the link scale. With a back-transformation the
tables have a column `scale` = `"response"`.

## See also

[`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
[`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)

## Author

Dongwen Luo, Siva Ganesh, John Koolaard and James Curran

## Examples

``` r
  library(predictmeans)
  Oats <- as.data.frame(nlme::Oats)
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
  sl <- pm_slopes(fm, "nitro", "Variety", adj = "tukey")
  sl
#> Slopes of ‘nitro’ at 0.3 (95% limits; Kenward-Roger df) 
#> 
#>      Variety estimate std.error df conf.low conf.high statistic   p.value
#>  Golden Rain    75.33     11.86 51    51.53     99.14     6.353 5.726e-08
#>   Marvellous    64.58     11.86 51    40.78     88.39     5.446 1.490e-06
#>      Victory    81.08     11.86 51    57.28    104.89     6.838 9.828e-09
#>  estimable
#>       TRUE
#>       TRUE
#>       TRUE
#> 
#> Pairwise differences of slopes (p.adj: tukey)
#> 
#>                  contrast      level1     level2 estimate std.error df conf.low
#>  Golden Rain - Marvellous Golden Rain Marvellous    10.75     16.77 51   -22.92
#>     Golden Rain - Victory Golden Rain    Victory    -5.75     16.77 51   -39.42
#>      Marvellous - Victory  Marvellous    Victory   -16.50     16.77 51   -50.17
#>  conf.high adj.conf.low adj.conf.high statistic p.value  p.adj
#>      44.42       -29.73         51.23    0.6410  0.5244 0.7982
#>      27.92       -46.23         34.73   -0.3429  0.7331 0.9373
#>      17.17       -56.98         23.98   -0.9839  0.3298 0.5903
  as.data.frame(sl, what = "pairs")
#>                   contrast      level1     level2 estimate std.error       df
#> 1 Golden Rain - Marvellous Golden Rain Marvellous    10.75  16.77051 50.99999
#> 2    Golden Rain - Victory Golden Rain    Victory    -5.75  16.77051 50.99999
#> 3     Marvellous - Victory  Marvellous    Victory   -16.50  16.77051 50.99999
#>   conf.low conf.high adj.conf.low adj.conf.high  statistic   p.value     p.adj
#> 1 -22.9182   44.4182    -29.73367      51.23367  0.6410061 0.5243889 0.7982489
#> 2 -39.4182   27.9182    -46.23367      34.73367 -0.3428637 0.7331102 0.9373365
#> 3 -50.1682   17.1682    -56.98367      23.98367 -0.9838699 0.3298242 0.5903123
  pm_slopes(fm, "nitro")            # the slope averaged over the varieties
#> Slope of ‘nitro’ at 0.3 (95% limits; Kenward-Roger df) 
#> 
#>  estimate std.error df conf.low conf.high statistic   p.value estimable
#>     73.67     6.847 51    59.92     87.41     10.76 1.002e-14      TRUE
#> 
#> Advice:
#> i In this model the slope of nitro differs between the levels of Variety
#>   (an interaction): this slope is an average over them; pm_slopes(fit,
#>   "nitro", "Variety") gives one per level.
  # counts per unit of the covariate from a Poisson fit
  set.seed(1)
  d <- data.frame(g = factor(rep(c("A", "B"), each = 30)), x = runif(60, 10, 30))
  d$y <- rpois(60, exp(0.5 + c(0.06, 0.1)[d$g] * d$x))
  pm_slopes(glm(y ~ g * x, poisson, d), "x", "g", at = 20, scale = "response")
#> Slopes of ‘x’ at 20 (response scale, by the inverse link; 95% limits; asymptotic (z) df) 
#> 
#>  g estimate std.error  df conf.low conf.high statistic   p.value estimable
#>  A   0.2782   0.06999 Inf    0.141    0.4153     3.975 7.053e-05      TRUE
#>  B   1.3958   0.12289 Inf    1.155    1.6366    11.358 6.802e-30      TRUE
#>     scale
#>  response
#>  response
#> 
#> Pairwise differences of slopes (p.adj: none)
#> 
#>  contrast level1 level2 estimate std.error  df conf.low conf.high statistic
#>     A - B      A      B   -1.118    0.1414 Inf   -1.395   -0.8404    -7.902
#>    p.value     p.adj    scale
#>  2.736e-15 2.736e-15 response
#> 
#> Advice:
#> i The slope of the mean on the response scale changes along x (the
#>   back-transformation): these are at x = 20; give 'at' for other values.
```
