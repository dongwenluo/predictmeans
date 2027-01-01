# Parametric Bootstrap Tests

Parametric bootstrap p-values for the terms and coefficients of a model.
Responses are simulated from the model fitted without its fixed effects
(only an intercept, any offset, and the same random effects and
covariance structure: the global null hypothesis), the full model is
refitted to each, and a p-value is (b + 1)/(B + 1), b of the B simulated
statistics being at least as large as the observed one. Results are the
same for any `ncore`. Useful for GLMs and GLMMs and small samples, where
Wald or F tests can be poor.

## Usage

``` r
bootmodels(model, nsim = 999, type = c("I", "II", "III", "1", "2", "3"), seed = NULL,
           ncore = 1, ...)
```

## Arguments

- model:

  A model fitted by `lm`, `aov` (without `Error()`), `glm` (a family
  with a distribution: gaussian, binomial, Poisson, Gamma; also
  [`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html)), `gls`,
  `lme`,
  [`mmrm::mmrm`](https://openpharma.github.io/mmrm/latest-tag/reference/mmrm.html),
  `lmer`, `glmer`, `glmmTMB` or
  [`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html) (random
  intercepts, one row per observation; Type II Wald chi-square; its
  `permlist` gives bootstrap p-values of the latent pairs in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)).
  Responses of `lme`, `gls` and `mmrm` models are simulated from the
  null model's covariance of the data (random effects, correlation and
  variance structures); the tests of an `mmrm` fit use its model-based
  covariance, also for a Kenward-Roger or empirical one, and the
  optimiser of the fit.
  [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and
  [`semireg_tmb`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits: the null model keeps the smooths, whose random coefficients are
  drawn anew.

- nsim:

  Number of simulated data sets, the default is 999.

- type:

  The type of ANOVA table (as in
  [`permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)):
  Type I gives sequential F statistics (for a `glm` with a known
  dispersion, the deviance; `glmmTMB` has none and uses Type II), Types
  II and III Wald chi-square statistics (`lm`: F; `glm`: likelihood
  ratio).

- seed:

  Optional random number seed, for reproducible results; the user's
  random number stream is left as it was.

- ncore:

  Number of cores for refitting, the default is 1.

- ...:

  Not used: `prt` (before 2.0) stops with its 2.0 spelling;
  [`print()`](https://rdrr.io/r/base/print.html) of the result shows the
  tables.

## Value

Invisibly, a list with `permlist` (the coefficients and covariance
matrices of the refits), `COEFFICENTS` and `ANOVA` (the model's tables
with a `Boot_p_value` column), and `dist` (the bootstrapped statistics
of each test, drawn by `autoplot()`,
[`autoplot_perm`](https://dongwenluo.github.io/predictmeans/reference/autoplot_perm.md)).
Attribute `"resampling"` is `"parametric bootstrap"`; advice (e.g. on
too few samples) in `attr(, "advice")`
([`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)).

## Details

The result has the same form as that of
[`permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md):
its `permlist` can be given to
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
or
[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
(argument `permlist`) for bootstrap p-values of pairwise comparisons or
contrasts (`p.method` `"bootstrap"` in the `pairs` table).

In a simulation study (500 data sets per case, 5% level;
[`dev/sim-boot.R`](https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-boot.R))
the bootstrap corrected the liberal Wald chi-square test of a whole-plot
factor in a split plot with 6 blocks (10% to 6-7%, as Kenward-Roger) and
kept the level in Poisson and binomial GLMMs, also when other terms had
effects. Like the likelihood-ratio test it relies on the model: with
overdispersed counts fitted as Poisson it rejected 37% of true null
hypotheses, where
[`permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
(Freedman-Lane on the working scale) gave 7%.

## See also

[`permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
[`varcomp`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
(`test_method = "bootstrap"`),
[`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)

## Author

Dongwen Luo, Siva Ganesh, John Koolaard and James Curran

## Examples

``` r
  library(predictmeans)
  Oats$nitro <- factor(Oats$nitro)
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
  # \donttest{
  bt <- bootmodels(fm, nsim = 99, seed = 1)   # use 999 or more in practice
  predictmeans(fm, "nitro", permlist = bt)$pairs
#>    contrast level1 level2   estimate std.error df  conf.low   conf.high
#> 1   0 - 0.2      0    0.2 -19.500000  4.435752 NA -29.32363  -9.6763684
#> 2   0 - 0.4      0    0.4 -34.833333  4.435752 NA -43.98726 -25.6794071
#> 3 0.2 - 0.4    0.2    0.4 -15.333333  4.435752 NA -23.69685  -6.9698138
#> 4   0 - 0.6      0    0.6 -44.000000  4.435752 NA -53.65647 -34.3435297
#> 5 0.2 - 0.6    0.2    0.6 -24.500000  4.435752 NA -32.96683 -16.0331673
#> 6 0.4 - 0.6    0.4    0.6  -9.166667  4.435752 NA -18.51942   0.1860877
#>   statistic p.value p.adj      lsd  p.method
#> 1 -4.396098    0.01  0.01 9.823632 bootstrap
#> 2 -7.852859    0.01  0.01 9.153926 bootstrap
#> 3 -3.456761    0.01  0.01 8.363520 bootstrap
#> 4 -9.919400    0.01  0.01 9.656470 bootstrap
#> 5 -5.523302    0.01  0.01 8.466833 bootstrap
#> 6 -2.066542    0.06  0.06 9.352754 bootstrap
  # }
```
