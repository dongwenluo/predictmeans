# Joint F Tests of Contrasts among Means (Slices)

F tests of sets of contrasts among the predicted means of a model term.
With `by`, the means of the term are compared within each level of the
`by` factor(s): the test of `nitro` within each `Variety`, as SAS
`LSMEANS nitro*Variety / SLICE=Variety` or
`emmeans::joint_tests(model, by = "Variety")`. With `ctrmatrix`, all its
rows are tested together.

## Usage

``` r
pm_joint(model, modelterm, by = NULL, ctrmatrix = NULL,
         df_method = c("auto", "Kenward-Roger", "Satterthwaite", "containment",
           "between-within", "KR-expected", "KR-average", "inner-outer", "residual"),
         weights = c("equal", "proportional", "outer", "cells", "flat", "rows"),
         vcov = NULL, advice = TRUE, mean_type = NULL)
```

## Arguments

- model:

  A fitted model, as for
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).
  Or a
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  result: tested without the model, with the result's settings and the
  same numbers (as for
  [`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)).

- modelterm:

  Name (in "quotes") of the model term whose means are compared, e.g.
  `"nitro:Variety"`.

- by:

  Optional name(s) of factor(s) of `modelterm`: test the differences
  among the means within each of their levels. Without `by` and
  `ctrmatrix`, all differences among the means of `modelterm` are
  tested.

- ctrmatrix:

  Optional contrasts over the means of `modelterm`, tested together: a
  matrix, a list of vectors or the name of a family, e.g. `"poly"` (as
  for
  [`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)).

- df_method:

  For `lmer` models (`"between-within"` also for `lme` and `gls`): the
  denominator df (see Details). A number: that denominator df, with the
  Wald F of the model's covariance (as `df_method = 12` in
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)).

- weights:

  How the means average over other factors, as in
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).

- vcov:

  Optional covariance of the coefficients, as in
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md):
  the F statistic is then the Wald F with this covariance, and the
  denominator df those of the model's own test.

- mean_type:

  For an mgcv gam with several linear predictors: `"lp2"`, ... tests the
  means of that predictor (as in
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md));
  `NULL` (the default) the first.

- advice:

  Attach the advice on the fit and the tests
  ([`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md));
  `FALSE` skips it (used by `contrastmeans(joint = TRUE)`, whose own
  advice covers the fit).

## Value

A data frame (class `"pm_joint"`) with one row per test: the `by` levels
(if any), `df1`, `df2`, `statistic` (the F ratio; `$F.ratio`, its name
before 2.0.3, still reads it) and `p.value`. Attribute `"df_method"`
says how `df2` was found, `"modelterm"` and `"hypothesis"`
(`"equal means"` or `"contrasts"`) what was tested;
[`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md)
reads the cautions on the fit and the tests (printed below the table).

## Details

The F statistic and its denominator degrees of freedom follow the model:

- `lmer`:

  Kenward-Roger (the default for REML fits): the scaled F test of
  Kenward and Roger (1997) with the observed information of the variance
  parameters, as SAS `DDFM=KR`; Satterthwaite (the default for ML fits):
  as `lmerTest::contest(joint = TRUE)`; containment: the Wald F with the
  containment df of `modelterm`.

- KR-expected:

  (`lmer`, `lme`, `gls`) Kenward-Roger with the expected information, as
  [`pbkrtest::KRmodcomp()`](https://rdrr.io/pkg/pbkrtest/man/kr__modcomp.html)
  (see
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)).

- KR-average:

  (`lmer`, `lme`, `gls`) Kenward-Roger with the average information:
  Genstat's REML df (Genstat's F statistic is Kenward-Roger's scaling
  factor times the Wald F of the unadjusted covariance).

- between-within:

  (`lmer`, `lme`, `gls`) the Wald F with the between-within df of
  `modelterm` (SAS `DDFM=BETWITHIN`; see
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)).

- `lme`, `gls` with `df_method = "Satterthwaite"`, `"Kenward-Roger"`,
  `"KR-expected"` or `"KR-average"`:

  as for `lmer` (Satterthwaite df of the F test, lmerTest's rule).

- `lme`, `gls`:

  Kenward-Roger for REML fits and Satterthwaite for ML fits (the
  defaults), as for `lmer`; with `df_method = "containment"` the Wald F
  with nlme's df of `modelterm` (as
  [`anova()`](https://rdrr.io/r/stats/anova.html);
  `"containment (nlme)"`) or the residual df (`gls`).

- `glm` with a known dispersion:

  (Poisson, binomial, negative binomial) the Wald chi-square / df
  (denominator df `Inf`); `df_method = "residual"`: the residual df, as
  predictmeans 1.x.

- [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits:

  the means include the smooths, at the covariates' means (at other
  values: pass the
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  result). Kenward-Roger when the smooths cancel in every difference (a
  smooth common to the levels), else the Wald F with Satterthwaite's
  joint df (gaussian fits) or the inner-outer df (generalized fits).
  [`anova()`](https://rdrr.io/r/stats/anova.html) of the fit tests the
  terms of the model and each smooth instead.

- `gam`, `bam`, `scam` with random effects as smooths:

  the Wald F with Satterthwaite's joint df (lmerTest's rule);
  `df_method = "residual"`: the residual df.

- other models:

  the Wald F with the residual df (normal-based when there is none).

Contrasts that are linear combinations of others are dropped, so `df1`
is the rank of the set. Without `ctrmatrix`, each set is written as each
level against the last (SAS's Type 3 basis): Wald and Kenward-Roger F
tests do not depend on the basis, but the Satterthwaite df of a test
with several df do (Fai and Cornelius 1996), and with this basis they
equal SAS's.
[`emmeans::joint_tests()`](https://rvlenth.github.io/emmeans/reference/joint_tests.html)
gives a slightly different Kenward-Roger test (the unscaled F with its
own df).

## Bayesian fits

For `brmsfit`, `stanreg` and `MCMCglmm` fits (see
[`pm_draws`](https://dongwenluo.github.io/predictmeans/reference/pm_draws.md))
there is no F test: each set of contrasts gets the posterior region
through 0. `d2` is the Mahalanobis distance of 0 from the posterior mean
of the contrasts (in their posterior covariance) and `p.contour` =
(b + 1) / (S + 1), b of the S draws at least as far from the posterior
mean as 0 (Box and Tiao's contour probability; at least 1 / (S + 1)):
small when 0 lies outside most of the posterior. For a normal linear
model with flat priors it is close to the p-value of the F test (`d2`
near `df1` times the F ratio; the posterior of the contrasts is then
multivariate t), and with much data to that of the Wald test; it is not
a frequentist p-value.

## References

Kenward, M. G. and Roger, J. H. (1997), Small sample inference for fixed
effects from restricted maximum likelihood, *Biometrics*, 53, 983-997.

## See also

[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
[`contrast_family`](https://dongwenluo.github.io/predictmeans/reference/contrast_family.md),
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)

## Author

Dongwen Luo, Siva Ganesh, John Koolaard and James Curran

## Examples

``` r
  library(predictmeans)
  Oats$nitro <- factor(Oats$nitro)
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
  # nitrogen within each variety (SAS SLICE)
  pm_joint(fm, "nitro:Variety", by = "Variety")
#>       Variety df1 df2 statistic   p.value
#> 1 Golden Rain   3  45    13.023 2.969e-06
#> 2  Marvellous   3  45     9.953 3.769e-05
#> 3     Victory   3  45    15.316 5.257e-07
  # varieties within each nitrogen level
  pm_joint(fm, "nitro:Variety", by = "nitro")
#>   nitro df1   df2 statistic p.value
#> 1     0   2 30.23    1.2245  0.3081
#> 2   0.2   2 30.23    1.8814  0.1698
#> 3   0.4   2 30.23    0.2156  0.8073
#> 4   0.6   2 30.23    0.4011  0.6731
  # a set of contrasts: linear and quadratic nitrogen trends together
  pm_joint(fm, "nitro", ctrmatrix = contrast_family(Kmatrix(fm, "nitro"), "poly", max_degree = 2))
#>   df1 df2 statistic   p.value
#> 1   2  45     56.52 5.311e-13
```
