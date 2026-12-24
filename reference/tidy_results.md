# Tidy Tables of predictmeans Results

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns any
result of the package as a plain data frame with one vocabulary of
column names, and
[`glance()`](https://generics.r-lib.org/reference/glance.html) (where a
result has one) a one-row summary. `tidy` and `glance` are the generics
of package generics (also used by broom), re-exported by predictmeans.
The printed results and their elements keep their names
([`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md):
`vcov`, `SE`;
[`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md):
`Pr(>|t|)`, `Perm_p_value`; ...); only
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) renames:

|  |  |
|----|----|
| `term` | the row: model term, coefficient, variance component or model (the row names) |
| `estimate`, `std.error` | the value and its standard error (`Estimate`, `SE`, `vcov`, `surv`, `median`, ...) |
| `conf.low`, `conf.high` | limits (`2.5 %`, `lower.CL`, ...) |
| `statistic` | t, z, F or chi-square (`t value`, `F value`, `F`, `Chisq`) |
| `df` | degrees of freedom; `df1`, `df2` for an F test with a denominator df |
| `p.value` | the model's p-value (`Pr(>|t|)`, `Pr(>F)`, `Pr(>Chisq)`) |
| `p.perm`, `p.boot` | permutation and bootstrap p-values (`Perm_p_value`, `Perm-p`, `Boot_p_value`) |
| `sumsq`, `meansq`, `deviance` | sums of squares, mean squares, -2 log likelihood (as broom) |

Means, pairs, contrasts and slopes are described in
[`tidy.predictmeans`](https://dongwenluo.github.io/predictmeans/reference/tidy.predictmeans.md)
(with `scale =`).

## Usage

``` r
# S3 method for class 'pm_varcomp'
tidy(x, ...)
# S3 method for class 'pm_heritability'
tidy(x, ...)
# S3 method for class 'pm_check'
tidy(x, ...)
# S3 method for class 'pm_joint'
tidy(x, ...)
# S3 method for class 'pm_permmodels'
tidy(x, what = c("coefficients", "anova"), ...)
# S3 method for class 'pm_permlmer'
tidy(x, ...)
# S3 method for class 'pm_anova'
tidy(x, ...)
# S3 method for class 'pm_semi_anova'
tidy(x, what = c("fixed", "smooth"), ...)
# S3 method for class 'pm_survmeans'
tidy(x, what = c("curves", "medians"), ...)
# S3 method for class 'pm_r2'
tidy(x, ...)
# S3 method for class 'pm_bayes_r2'
tidy(x, ...)
# S3 method for class 'pm_variogram'
tidy(x, ...)
# S3 method for class 'semireg'
glance(x, ...)
# S3 method for class 'contrastmeans'
glance(x, ...)
# S3 method for class 'pm_curves'
glance(x, ...)
# S3 method for class 'pm_slopes'
glance(x, ...)
```

## Arguments

- x:

  A result of
  [`varcomp`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
  [`heritability`](https://dongwenluo.github.io/predictmeans/reference/heritability.md),
  [`pm_check`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md),
  [`pm_joint`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
  [`permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  or
  [`bootmodels`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
  [`permlmer`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md),
  [`anova()`](https://rdrr.io/r/stats/anova.html) of an lmer or
  [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit,
  [`survmeans`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md),
  [`R2_model`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md),
  [`residvariogram`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md),
  [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
  [`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`semipred`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  or
  [`pm_slopes`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md).

- what:

  Which table of a result with several:
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md):
  `"coefficients"` or `"anova"` (the default: the one the result has,
  coefficients first); [`anova()`](https://rdrr.io/r/stats/anova.html)
  of a semireg fit: `"fixed"` or `"smooth"`;
  [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md):
  `"curves"` or `"medians"`;
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md):
  `"fixed"` (the default, the fixed-effect coefficients) or `"smooths"`.

- ...:

  Not used.

## Value

A data frame without row names (they are in `term`);
[`glance()`](https://generics.r-lib.org/reference/glance.html): one row.
Values are those the result stores:
[`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
and
[`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
store their tables rounded to 4 decimals (a p-value below 0.00005 is 0;
printed `<1e-04`),
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
its table to 4 decimals; the others are unrounded.

## See also

[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
(its tables),
[`tidy.pm_curves`](https://dongwenluo.github.io/predictmeans/reference/tidy.pm_curves.md)
(curves),
[`pm_publish`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
(tables for a paper)

## Examples

``` r
  library(predictmeans)
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
  tidy(varcomp(fm))
#>                        term estimate std.error conf.low conf.high
#> 1 Variety:Block.(Intercept) 106.0618   67.8754  40.9773  657.7703
#> 2         Block.(Intercept) 214.4810  168.8381  70.8628 2575.3156
#> 3                  residual 177.0831   37.3324 121.8272  280.9241
  tidy(anova(fm))
#>            term  statistic df1       df2      p.value
#> 1   (Intercept) 245.137360   1  4.999855 1.932331e-05
#> 2         nitro  37.685704   3 45.000136 2.457563e-12
#> 3       Variety   1.485341   2 10.000010 2.723867e-01
#> 4 nitro:Variety   0.302824   6 45.000136 9.321985e-01
  tidy(R2_model(fm))
#>            term  estimate
#> 1         Total 0.7581491
#> 2         Fixed 0.3718721
#> 3        Random 0.3862770
#> 4 Variety:Block 0.1387331
#> 5         Block 0.2475439
  cm <- contrastmeans(fm, "nitro", ctrmatrix = rbind(c(-1, 1, 0, 0), c(0, -1, 1, 0)))
  glance(cm)
#>   modelterm n.rows     df.method adjust level  vcov vcov.adjust model.class
#> 1     nitro      2 Kenward-Roger   none  0.05 model        TRUE     lmerMod
```
