# Contrasts, joint tests and slopes

[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
gives the means of a model term and all their pairwise comparisons. This
vignette covers the other questions, in this order: other adjustments
for multiple testing, standard families of contrasts (comparisons with a
control, trends) and contrasts written by name, joint tests (slices),
slopes of a covariate, contrasts from
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html), equivalence tests, and
robust standard errors. The results match emmeans, pbkrtest and lmerTest
(Kenward–Roger and Satterthwaite) and SAS `LSMEANS`, `SLICE` and
`ESTIMATE` statements.

We use the oats split plot again: three varieties on whole plots within
six blocks, four nitrogen levels on subplots.

``` r

library(predictmeans)
Oats <- as.data.frame(nlme::Oats)
Oats$N <- factor(Oats$nitro)
fm <- lmer(yield ~ N * Variety + (1 | Block/Variety), data = Oats)
```

## Adjusting for multiple comparisons

`adj` sets how the p-values of the pairwise comparisons are adjusted.
Besides the [`p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
methods (`"holm"`, `"BH"`, `"bonferroni"`, …) and `"tukey"`, there are
`"sidak"`, `"scheffe"` and `"mvt"`. `"mvt"` is the single-step
multivariate t adjustment: it uses the correlations among the
comparisons, so it is exact for any family of contrasts. It is what SAS
`ADJUST=SIMULATE` estimates by simulation; here it is computed by
package mvtnorm.

``` r

p <- sapply(c("none", "tukey", "mvt", "sidak", "scheffe", "holm"), function(a)
  predictmeans(fm, "N", adj = a)$pairs$p.adj)
pm <- predictmeans(fm, "N")
summary(pm)
#> Predicted means for 'N' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> Each mean: averaged over Variety with equal weights.
#> 
#>    N estimate std.error    df conf.low conf.high
#>    0    79.39     7.175 6.792    62.32     96.46
#>  0.2    98.89     7.175 6.792    81.82    115.96
#>  0.4   114.22     7.175 6.792    97.15    131.29
#>  0.6   123.39     7.175 6.792   106.32    140.46
#> 
#> SED: 4.436 (equal for all pairs)
#> LSD (5%): 8.934 (equal for all pairs)
#> No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the 6 pairs.
data.frame(pair = paste(pm$pairs$level1, "-", pm$pairs$level2), signif(p, 3))
#>        pair     none    tukey      mvt    sidak  scheffe     holm
#> 1   0 - 0.2 6.66e-05 3.76e-04 3.66e-04 3.99e-04 1.01e-03 2.00e-04
#> 2   0 - 0.4 5.65e-10 3.36e-09 1.32e-09 3.39e-09 1.55e-08 2.82e-09
#> 3 0.2 - 0.4 1.21e-03 6.39e-03 6.38e-03 7.21e-03 1.34e-02 2.41e-03
#> 4   0 - 0.6 6.70e-13 4.27e-12 1.73e-13 4.02e-12 2.15e-11 4.02e-12
#> 5 0.2 - 0.6 1.58e-06 9.24e-06 5.43e-06 9.50e-06 3.12e-05 6.33e-06
#> 6 0.4 - 0.6 4.46e-02 1.80e-01 1.80e-01 2.39e-01 2.48e-01 4.46e-02
```

For all pairs of means Tukey and `"mvt"` agree, up to the accuracy of
the mvtnorm computation (about 1e-4, which shows only for very small
p-values); `"mvt"` also covers other families, as below. Scheffé
protects every possible contrast and is the most conservative.

The confidence limits that go with the adjusted p-values are in the
columns `adj.conf.low` and `adj.conf.high` (SAS `AdjLower` and
`AdjUpper`): 0 lies outside them exactly when `p.adj` is below the
level. `conf.low` and `conf.high` are the limits of each comparison on
its own. The step-down and false discovery rate methods (`"holm"`,
`"BH"`, …) have no simultaneous limits, so their pairs have no such
columns.
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
and
[`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
give their contrasts in the same columns (`estimate`, `std.error`, `df`,
`conf.low`, `conf.high`, `adj.conf.low`, `adj.conf.high`, `statistic`,
`p.value`, `p.adj`), as below for the comparisons with a control.

``` r

pt <- predictmeans(fm, "N", adj = "tukey")$pairs
pt[c("level1", "level2", "estimate", "conf.low", "conf.high", "adj.conf.low",
     "adj.conf.high", "p.adj")]
#>   level1 level2   estimate  conf.low   conf.high adj.conf.low adj.conf.high
#> 1      0    0.2 -19.500000 -28.43406 -10.5659375    -31.33325     -7.666748
#> 2      0    0.4 -34.833333 -43.76740 -25.8992708    -46.66659    -23.000081
#> 3    0.2    0.4 -15.333333 -24.26740  -6.3992708    -27.16659     -3.500081
#> 4      0    0.6 -44.000000 -52.93406 -35.0659375    -55.83325    -32.166748
#> 5    0.2    0.6 -24.500000 -33.43406 -15.5659375    -36.33325    -12.666748
#> 6    0.4    0.6  -9.166667 -18.10073  -0.2326042    -20.99992      2.666585
#>          p.adj
#> 1 3.764251e-04
#> 2 3.362209e-09
#> 3 6.390152e-03
#> 4 4.265699e-12
#> 5 9.244650e-06
#> 6 1.797189e-01
```

## Families of contrasts

[`contrast_family()`](https://dongwenluo.github.io/predictmeans/reference/contrast_family.md)
builds standard sets of contrasts among the means of a term, with the
same coefficients and names as emmeans: `"pairwise"`, `"revpairwise"`,
`"trt.vs.ctrl"`, `"consec"`, `"poly"`, `"eff"` and `"del.eff"`. The
result goes to
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md).

Each nitrogen level against no nitrogen (Dunnett’s comparisons), with
the exact Dunnett adjustment:

``` r

K <- Kmatrix(fm, "N")
dunnett <- contrast_family(K, "trt.vs.ctrl")
dunnett
#>          0 0.2 0.4 0.6
#> 0.2 - 0 -1   1   0   0
#> 0.4 - 0 -1   0   1   0
#> 0.6 - 0 -1   0   0   1
```

``` r

contrastmeans(fm, "N", ctrmatrix = dunnett, adj = "mvt")
```

| Contrast | Estimate |   SE |   df | Lower 95% | Upper 95% | Adjusted p |
|:---------|---------:|-----:|-----:|----------:|----------:|-----------:|
| 0.2 - 0  |    19.50 | 4.44 | 45.0 |      8.72 |     30.28 |    \<0.001 |
| 0.4 - 0  |    34.83 | 4.44 | 45.0 |     24.05 |     45.62 |    \<0.001 |
| 0.6 - 0  |    44.00 | 4.44 | 45.0 |     33.22 |     54.78 |    \<0.001 |

Degrees of freedom: Kenward-Roger.  
p-values adjusted by ‘mvt’; the limits are simultaneous (they agree with
the adjusted p-values).

Linear and quadratic trends in nitrogen within each variety (`by`), with
integer orthogonal polynomial coefficients (the nitrogen levels are
equally spaced):

``` r

K2 <- Kmatrix(fm, "N:Variety")
trends <- contrast_family(K2, "poly", by = "Variety", max_degree = 2)
contrastmeans(fm, "N:Variety", ctrmatrix = trends)
```

| Contrast               | Estimate |    SE |   df | Lower 95% | Upper 95% |       p |
|:-----------------------|---------:|------:|-----:|----------:|----------:|--------:|
| Golden Rain: linear    |   150.67 | 24.30 | 45.0 |    101.73 |    199.60 | \<0.001 |
| Golden Rain: quadratic |    -8.33 | 10.87 | 45.0 |    -30.22 |     13.55 |   0.447 |
| Marvellous: linear     |   129.17 | 24.30 | 45.0 |     80.23 |    178.10 | \<0.001 |
| Marvellous: quadratic  |   -12.17 | 10.87 | 45.0 |    -34.05 |      9.72 |   0.269 |
| Victory: linear        |   162.17 | 24.30 | 45.0 |    113.23 |    211.10 | \<0.001 |
| Victory: quadratic     |   -10.50 | 10.87 | 45.0 |    -32.38 |     11.38 |   0.339 |

Degrees of freedom: Kenward-Roger.  
Note: 6 contrasts tested without adjustment: some will be significant by
chance. If they are a family, use adj = “holm” (any design) or
“tukey”/“mvt” (all pairs).

In a document the result shows its
[`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
table ([`print()`](https://rdrr.io/r/base/print.html) in the console
gives every column);
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) (or
`$contrasts`) returns it unrounded, with `p.value` unadjusted and
`p.adj` adjusted (with `adj`, within each variety: a `by` family is one
family per level, as emmeans’ `by`). The 1.x table (rounded, with the
adjusted p-value in `Pr(>|t|)`) is still the first element, `[[1]]`. The
advice under the table notes that six contrasts were tested without
adjustment: planned trend contrasts are often reported that way; if they
are a family, give `adj` (e.g. `"holm"`).

Any other contrast is written by the names of the means with
[`specify_contrast()`](https://dongwenluo.github.io/predictmeans/reference/specify_contrast.md);
it refuses names that are not means of the term. The nitrogen effect
(0.6 against 0) in Victory, and how much it differs from the average
effect in the other two varieties:

``` r

cm <- specify_contrast(K2,
  N_effect_Victory = `0.6:Victory` - `0:Victory`,
  N_effect_Victory_vs_others = (`0.6:Victory` - `0:Victory`) -
    ((`0.6:Golden Rain` - `0:Golden Rain`) + (`0.6:Marvellous` - `0:Marvellous`)) / 2)
contrastmeans(fm, "N:Variety", ctrmatrix = cm)
```

| Contrast                   | Estimate |   SE |   df | Lower 95% | Upper 95% |       p |
|:---------------------------|---------:|-----:|-----:|----------:|----------:|--------:|
| N_effect_Victory           |    47.00 | 7.68 | 45.0 |     31.53 |     62.47 | \<0.001 |
| N_effect_Victory_vs_others |     4.50 | 9.41 | 45.0 |    -14.45 |     23.45 |   0.635 |

Degrees of freedom: Kenward-Roger.

## Joint tests and slices

[`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
tests several contrasts at once with an F test. With `by`, it compares
the means of the term within each level of the `by` factor, which is SAS
`LSMEANS N*Variety / SLICE=Variety`:

``` r

pm_joint(fm, "N:Variety", by = "Variety")
```

| Variety     | Num df | Den df |     F |       p |
|:------------|-------:|-------:|------:|--------:|
| Golden Rain |      3 |   45.0 | 13.02 | \<0.001 |
| Marvellous  |      3 |   45.0 |  9.95 | \<0.001 |
| Victory     |      3 |   45.0 | 15.32 | \<0.001 |

Test of equal means of N:Variety within each level of Variety.  
Denominator df: Kenward-Roger.

``` r

pm_joint(fm, "N:Variety", by = "N")
```

| N   | Num df | Den df |    F |     p |
|:----|-------:|-------:|-----:|------:|
| 0   |      2 |   30.2 | 1.22 | 0.308 |
| 0.2 |      2 |   30.2 | 1.88 | 0.170 |
| 0.4 |      2 |   30.2 | 0.22 | 0.807 |
| 0.6 |      2 |   30.2 | 0.40 | 0.673 |

Test of equal means of N:Variety within each level of N.  
Denominator df: Kenward-Roger.

The first table asks whether nitrogen matters within each variety, the
second whether the varieties differ at each nitrogen level. With
`ctrmatrix`, the rows of any contrast matrix are tested together,
e.g. the departure from a straight line (quadratic and cubic terms):

``` r

curv <- contrast_family(K, "poly")[c("quadratic", "cubic"), ]
pm_joint(fm, "N", ctrmatrix = curv)
```

| Term | Num df | Den df |    F |     p |
|:-----|-------:|-------:|-----:|------:|
| N    |      2 |   45.0 | 1.37 | 0.265 |

Joint test of the contrasts given over the means of N.  
Denominator df: Kenward-Roger.

For REML `lmer` fits the test is the Kenward–Roger F test (as
[`pbkrtest::KRmodcomp()`](https://rdrr.io/pkg/pbkrtest/man/kr__modcomp.html));
`df_method = "Satterthwaite"` gives lmerTest’s test, and `"containment"`
the SAS containment df.

`contrastmeans(..., joint = TRUE)` adds the same joint test to the t
tests of the individual contrasts (and, with a `permlist`, a permutation
p-value of the joint F):

``` r

contrastmeans(fm, "N", ctrmatrix = curv, joint = TRUE)$joint
```

| Term | Num df | Den df |    F |     p |
|:-----|-------:|-------:|-----:|------:|
| N    |      2 |   45.0 | 1.37 | 0.265 |

Joint test of the contrasts given over the means of N.  
Denominator df: Kenward-Roger.

## Slopes of a covariate

When nitrogen is used as a number, the question is how fast yield rises
with it in each variety.
[`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
gives the slopes with standard errors, df, confidence limits and tests,
and compares them (as
[`emmeans::emtrends()`](https://rvlenth.github.io/emmeans/reference/emtrends.html)):

``` r

fm2 <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats)
pm_slopes(fm2, "nitro", "Variety", adj = "tukey")
```

| Variety     | Slope |    SE |   df | Lower 95% | Upper 95% |       p |
|:------------|------:|------:|-----:|----------:|----------:|--------:|
| Golden Rain | 75.33 | 11.86 | 51.0 |     51.53 |     99.14 | \<0.001 |
| Marvellous  | 64.58 | 11.86 | 51.0 |     40.78 |     88.39 | \<0.001 |
| Victory     | 81.08 | 11.86 | 51.0 |     57.28 |    104.89 | \<0.001 |

Slopes of yield per unit of nitro, at nitro = 0.3.  
Degrees of freedom: Kenward-Roger.

| Comparison               | Difference |    SE |   df | Lower 95% | Upper 95% | Adjusted p |
|:-------------------------|-----------:|------:|-----:|----------:|----------:|-----------:|
| Golden Rain - Marvellous |      10.75 | 16.77 | 51.0 |    -29.73 |     51.23 |      0.798 |
| Golden Rain - Victory    |      -5.75 | 16.77 | 51.0 |    -46.23 |     34.73 |      0.937 |
| Marvellous - Victory     |     -16.50 | 16.77 | 51.0 |    -56.98 |     23.98 |      0.590 |

Differences between slopes of yield per unit of nitro, at nitro = 0.3.  
Degrees of freedom: Kenward-Roger.  
p-values adjusted by ‘tukey’; the limits are simultaneous (they agree
with the adjusted p-values).

The slopes are in yield per unit of nitrogen. With
[`poly()`](https://rdrr.io/r/stats/poly.html) or spline terms the slope
changes along the covariate; `at` sets where it is taken (the default is
the covariate’s mean).

## Any contrast from `coef()` and `vcov()`

[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) give the means of a
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
result and their covariance matrix (Kenward–Roger adjusted for REML
`lmer` fits), named by the levels. Any contrast can be computed from
them:

``` r

pmv <- predictmeans(fm, "N:Variety")
summary(pmv)
#> Predicted means for 'N:Variety' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>    N     Variety estimate std.error    df conf.low conf.high
#>    0 Golden Rain    80.00     9.107 16.08    60.70      99.3
#>    0  Marvellous    86.67     9.107 16.08    67.37     106.0
#>    0     Victory    71.50     9.107 16.08    52.20      90.8
#>  0.2 Golden Rain    98.50     9.107 16.08    79.20     117.8
#>  0.2  Marvellous   108.50     9.107 16.08    89.20     127.8
#>  0.2     Victory    89.67     9.107 16.08    70.37     109.0
#>  0.4 Golden Rain   114.67     9.107 16.08    95.37     134.0
#>  0.4  Marvellous   117.17     9.107 16.08    97.87     136.5
#>  0.4     Victory   110.83     9.107 16.08    91.54     130.1
#>  0.6 Golden Rain   124.83     9.107 16.08   105.53     144.1
#>  0.6  Marvellous   126.83     9.107 16.08   107.53     146.1
#>  0.6     Victory   118.50     9.107 16.08    99.20     137.8
#> 
#> SED: min 7.683, mean 9.161, max 9.715
#> LSD (5%): min 15.47, mean 18.65, max 19.83
#> No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the 66 pairs.
b <- coef(pmv)
L <- (names(b) == "0.6:Victory") - (names(b) == "0.6:Golden Rain")
c(estimate = sum(L * b), SE = sqrt(drop(L %*% vcov(pmv) %*% L)))
#>  estimate        SE 
#> -6.333333  9.715020
```

They also let other packages test contrasts of the means.
marginaleffects needs the class listed first; `b1`, `b2`, … are the
means in the order of [`coef()`](https://rdrr.io/r/stats/coef.html):

``` r

options(marginaleffects_model_classes = "predictmeans")
i <- match(c("0.6:Victory", "0.6:Golden Rain"), names(b))
marginaleffects::hypotheses(pmv, hypothesis = sprintf("b%d - b%d = 0", i[1], i[2]))
#> 
#>  Hypothesis Estimate Std. Error      z Pr(>|z|)   S 2.5 % 97.5 %
#>   b12-b10=0    -6.33       9.72 -0.652    0.514 1.0 -25.4   12.7
```

marginaleffects uses normal-based tests; the standard error is the same
as above.

## Equivalence tests

To show that two treatments do not differ by more than a margin that
matters in practice, give the margin with `equivalence` (a number `d`
for the region `-d` to `d`, or `c(lower, upper)`). The `pairs` table
then has `p.equiv`, the p-value of two one-sided t tests (TOST): below
the significance level (0.05 by default), the difference lies within the
margin.

``` r

pe <- predictmeans(fm, "N", equivalence = 15)
summary(pe)
#> Predicted means for 'N' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> Each mean: averaged over Variety with equal weights.
#> 
#>    N estimate std.error    df conf.low conf.high
#>    0    79.39     7.175 6.792    62.32     96.46
#>  0.2    98.89     7.175 6.792    81.82    115.96
#>  0.4   114.22     7.175 6.792    97.15    131.29
#>  0.6   123.39     7.175 6.792   106.32    140.46
#> 
#> SED: 4.436 (equal for all pairs)
#> LSD (5%): 8.934 (equal for all pairs)
#> No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the 6 pairs.
#> Equivalence (two one-sided tests, margins -15 to 15): 0 of 6 pairs equivalent at the 5% level (p.equiv).
#>   contrast estimate std.error df conf.low conf.high p.equiv
#>    0 - 0.2  -19.500     4.436 45   -28.43  -10.5659  0.8421
#>    0 - 0.4  -34.833     4.436 45   -43.77  -25.8993       1
#>  0.2 - 0.4  -15.333     4.436 45   -24.27   -6.3993  0.5298
#>    0 - 0.6  -44.000     4.436 45   -52.93  -35.0659       1
#>  0.2 - 0.6  -24.500     4.436 45   -33.43  -15.5659  0.9812
#>  0.4 - 0.6   -9.167     4.436 45   -18.10   -0.2326 0.09757
pe$pairs[, c("level1", "level2", "estimate", "std.error", "p.equiv")]
#>   level1 level2   estimate std.error    p.equiv
#> 1      0    0.2 -19.500000  4.435752 0.84211224
#> 2      0    0.4 -34.833333  4.435752 0.99997388
#> 3    0.2    0.4 -15.333333  4.435752 0.52978457
#> 4      0    0.6 -44.000000  4.435752 0.99999998
#> 5    0.2    0.6 -24.500000  4.435752 0.98116610
#> 6    0.4    0.6  -9.166667  4.435752 0.09757394
```

With a margin of 15, no pair is shown to be equivalent: the closest, 0.4
against 0.6 (difference -9.2), has `p.equiv` = 0.098. A large `p.equiv`
does not show a difference either; that is the job of `p.value`.
`contrastmeans(..., equivalence = )` does the same for contrasts.

## Robust and clustered standard errors

When the error variance differs between groups and the model assumes it
is constant, `vcov = "HC3"` (or `"HC0"` to `"HC2"`) gives
heteroscedasticity-consistent standard errors for `lm`, `aov` and `glm`
models, and `vcov = ~ Block` cluster-robust ones. They work in
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
[`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
and
[`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md);
the df stay the model’s:

``` r

fl <- lm(yield ~ Block + N + Variety, data = Oats)
pmh <- predictmeans(fl, "N", vcov = "HC3")
summary(pmh)
#> Predicted means for 'N' (lm model; df: residual, covariance: HC3)
#> Confidence limits: 95%
#> Each mean: averaged over Block, Variety with equal weights.
#> 
#>    N estimate std.error df conf.low conf.high
#>    0    79.39     3.129 61    73.13     85.65
#>  0.2    98.89     3.724 61    91.44    106.34
#>  0.4   114.22     4.524 61   105.18    123.27
#>  0.6   123.39     4.168 61   115.05    131.72
#> 
#> SED: min 4.865, mean 5.53, max 6.152
#> LSD (5%): min 9.727, mean 11.06, max 12.3
#> No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the 6 pairs.
pmh$pairs[, c("level1", "level2", "estimate", "std.error", "p.value")]
#>   level1 level2   estimate std.error      p.value
#> 1      0    0.2 -19.500000  4.864548 1.688713e-04
#> 2      0    0.4 -34.833333  5.500868 3.207893e-08
#> 3    0.2    0.4 -15.333333  5.859926 1.117925e-02
#> 4      0    0.6 -44.000000  5.212147 7.666905e-12
#> 5    0.2    0.6 -24.500000  5.589782 4.694785e-05
#> 6    0.4    0.6  -9.166667  6.151535 1.413395e-01
pmh$settings$vcov
#> [1] "HC3"
contrastmeans(fl, "N", vcov = ~ Block,
              ctrmatrix = rbind(`0.2 - 0` = c(-1, 1, 0, 0), `0.4 - 0.2` = c(0, -1, 1, 0)))
```

| Contrast  | Estimate |   SE |  df | Lower 95% | Upper 95% |     p |
|:----------|---------:|-----:|----:|----------:|----------:|------:|
| 0.2 - 0   |    19.50 | 4.32 |   5 |      8.40 |     30.60 | 0.006 |
| 0.4 - 0.2 |    15.33 | 2.57 |   5 |      8.72 |     21.94 | 0.002 |

Degrees of freedom: clusters - 1 (6 clusters).

The rows of a contrast matrix name the contrasts in the output (unnamed
rows print as `contrast 1`, `contrast 2`, …). For any model, including
mixed models, `vcov` also takes a covariance matrix of the coefficients
or a function that returns one (e.g. from the clubSandwich package).

## Further reading

- [`vignette("predictmeans", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/predictmeans.md):
  getting started.
- [`vignette("response-scale", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/response-scale.md):
  contrasts of GLMs and GLMMs as ratios and odds ratios.
- [`vignette("resampling", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/resampling.md):
  permutation p-values for pairs and contrasts (`permlist`).
- [`?contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`?specify_contrast`](https://dongwenluo.github.io/predictmeans/reference/specify_contrast.md),
  [`?contrast_family`](https://dongwenluo.github.io/predictmeans/reference/contrast_family.md),
  [`?pm_joint`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
  [`?pm_slopes`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md).
