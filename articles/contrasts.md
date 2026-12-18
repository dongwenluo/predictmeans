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
#> 
#>    N estimate std.error    df conf.low conf.high
#>    0    79.39     7.175 6.792    62.32     96.46
#>  0.2    98.89     7.175 6.792    81.82    115.96
#>  0.4   114.22     7.175 6.792    97.15    131.29
#>  0.6   123.39     7.175 6.792   106.32    140.46
#> 
#> 6 pairwise comparisons; 6 with p < 0.05.
#>   contrast estimate std.error df statistic  p.value conf.low conf.high
#>    0 - 0.2  -19.500     4.436 45    -4.396  < 1e-04   -28.43  -10.5659
#>    0 - 0.4  -34.833     4.436 45    -7.853  < 1e-04   -43.77  -25.8993
#>  0.2 - 0.4  -15.333     4.436 45    -3.457 0.001205   -24.27   -6.3993
#>    0 - 0.6  -44.000     4.436 45    -9.919  < 1e-04   -52.93  -35.0659
#>  0.2 - 0.6  -24.500     4.436 45    -5.523  < 1e-04   -33.43  -15.5659
#>  0.4 - 0.6   -9.167     4.436 45    -2.067  0.04456   -18.10   -0.2326
#> 
#> SED: 4.436 (equal for all pairs)
#> LSD (5%): 8.934 (equal for all pairs)
#> p-values: t tests, not adjusted.
#> Comparison intervals: mean +/- 0.6226 SE (44.6% intervals); means differ at the 5% level when these do not overlap. The 95% confidence limits are not for comparing means.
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
`statistic`, `p.value`, `p.adj`, `conf.low`, `conf.high`,
`adj.conf.low`, `adj.conf.high`), as below for the comparisons with a
control.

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
#> Contrasts of 'N' (95% limits; p.adj: mvt; Kenward-Roger df)
#>  contrast estimate std.error df statistic   p.value     p.adj conf.low
#>   0.2 - 0    19.50     4.436 45     4.396 6.657e-05 2.200e-04    10.57
#>   0.4 - 0    34.83     4.436 45     7.853 5.649e-10 3.368e-09    25.90
#>   0.6 - 0    44.00     4.436 45     9.919 6.697e-13 8.626e-14    35.07
#>  conf.high adj.conf.low adj.conf.high
#>      28.43        8.718         30.28
#>      43.77       24.052         45.62
#>      52.93       33.218         54.78
```

Linear and quadratic trends in nitrogen within each variety (`by`), with
integer orthogonal polynomial coefficients (the nitrogen levels are
equally spaced):

``` r

K2 <- Kmatrix(fm, "N:Variety")
trends <- contrast_family(K2, "poly", by = "Variety", max_degree = 2)
contrastmeans(fm, "N:Variety", ctrmatrix = trends)
#> Contrasts of 'N:Variety' (95% limits; p.adj: none; Kenward-Roger df)
#>                contrast estimate std.error df statistic   p.value     p.adj
#>     Golden Rain: linear  150.667     24.30 45    6.2014 1.568e-07 1.568e-07
#>  Golden Rain: quadratic   -8.333     10.87 45   -0.7670 4.471e-01 4.471e-01
#>      Marvellous: linear  129.167     24.30 45    5.3165 3.186e-06 3.186e-06
#>   Marvellous: quadratic  -12.167     10.87 45   -1.1198 2.688e-01 2.688e-01
#>         Victory: linear  162.167     24.30 45    6.6747 3.099e-08 3.099e-08
#>      Victory: quadratic  -10.500     10.87 45   -0.9664 3.390e-01 3.390e-01
#>  conf.low conf.high
#>    101.73   199.601
#>    -30.22    13.551
#>     80.23   178.101
#>    -34.05     9.717
#>    113.23   211.101
#>    -32.38    11.384
#> 
#> Advice:
#> i 6 contrasts tested without adjustment: some will be significant by
#>   chance. If they are a family, use adj = "holm" (any design) or
#>   "tukey"/"mvt" (all pairs).
```

The result prints its table;
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) (or
`$contrasts`) returns it unrounded, with `p.value` unadjusted and
`p.adj` adjusted. The 1.x table (rounded, with the adjusted p-value in
`Pr(>|t|)`) is still the first element, `[[1]]`. The advice under the
table notes that six contrasts were tested without adjustment: planned
trend contrasts are often reported that way; if they are a family, give
`adj` (e.g. `"holm"`).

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
#> Contrasts of 'N:Variety' (95% limits; p.adj: none; Kenward-Roger df)
#>                    contrast estimate std.error df statistic   p.value     p.adj
#>            N_effect_Victory     47.0     7.683 45    6.1174 2.090e-07 2.090e-07
#>  N_effect_Victory_vs_others      4.5     9.410 45    0.4782 6.348e-01 6.348e-01
#>  conf.low conf.high
#>     31.53     62.47
#>    -14.45     23.45
```

## Joint tests and slices

[`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
tests several contrasts at once with an F test. With `by`, it compares
the means of the term within each level of the `by` factor, which is SAS
`LSMEANS N*Variety / SLICE=Variety`:

``` r

pm_joint(fm, "N:Variety", by = "Variety")
#>       Variety df1 df2 statistic   p.value
#> 1 Golden Rain   3  45    13.023 2.969e-06
#> 2  Marvellous   3  45     9.953 3.769e-05
#> 3     Victory   3  45    15.316 5.257e-07
pm_joint(fm, "N:Variety", by = "N")
#>     N df1   df2 statistic p.value
#> 1   0   2 30.23    1.2245  0.3081
#> 2 0.2   2 30.23    1.8814  0.1698
#> 3 0.4   2 30.23    0.2156  0.8073
#> 4 0.6   2 30.23    0.4011  0.6731
```

The first table asks whether nitrogen matters within each variety, the
second whether the varieties differ at each nitrogen level. With
`ctrmatrix`, the rows of any contrast matrix are tested together,
e.g. the departure from a straight line (quadratic and cubic terms):

``` r

curv <- contrast_family(K, "poly")[c("quadratic", "cubic"), ]
pm_joint(fm, "N", ctrmatrix = curv)
#>   df1 df2 statistic p.value
#> 1   2  45     1.367  0.2653
```

For REML `lmer` fits the test is the Kenward–Roger F test (as
[`pbkrtest::KRmodcomp()`](https://rdrr.io/pkg/pbkrtest/man/kr__modcomp.html));
`df_method = "Satterthwaite"` gives lmerTest’s test, and `"containment"`
the SAS containment df.

`contrastmeans(..., joint = TRUE)` adds the same joint test to the t
tests of the individual contrasts (and, with a `permlist`, a permutation
p-value of the joint F):

``` r

contrastmeans(fm, "N", ctrmatrix = curv, joint = TRUE)$joint
#>   df1 df2 statistic p.value
#> 1   2  45     1.367  0.2653
```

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
#> Slopes of 'nitro' at 0.3 (95% limits; Kenward-Roger df) 
#> 
#>      Variety estimate std.error df statistic   p.value conf.low conf.high
#>  Golden Rain    75.33     11.86 51     6.353 5.726e-08    51.53     99.14
#>   Marvellous    64.58     11.86 51     5.446 1.490e-06    40.78     88.39
#>      Victory    81.08     11.86 51     6.838 9.828e-09    57.28    104.89
#>  estimable
#>       TRUE
#>       TRUE
#>       TRUE
#> 
#> Pairwise differences of slopes (p.adj: tukey)
#> 
#>                  contrast      level1     level2 estimate std.error df
#>  Golden Rain - Marvellous Golden Rain Marvellous    10.75     16.77 51
#>     Golden Rain - Victory Golden Rain    Victory    -5.75     16.77 51
#>      Marvellous - Victory  Marvellous    Victory   -16.50     16.77 51
#>  statistic p.value  p.adj conf.low conf.high adj.conf.low adj.conf.high
#>     0.6410  0.5244 0.7982   -22.92     44.42       -29.73         51.23
#>    -0.3429  0.7331 0.9373   -39.42     27.92       -46.23         34.73
#>    -0.9839  0.3298 0.5903   -50.17     17.17       -56.98         23.98
```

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
#> 66 pairwise comparisons; 35 with p < 0.05.
#>                           contrast estimate std.error    df statistic   p.value
#>       0:Golden Rain - 0:Marvellous   -6.667     9.715 30.23   -0.6862    0.4978
#>          0:Golden Rain - 0:Victory    8.500     9.715 30.23    0.8749    0.3885
#>           0:Marvellous - 0:Victory   15.167     9.715 30.23    1.5612    0.1289
#>    0:Golden Rain - 0.2:Golden Rain  -18.500     7.683 45.00   -2.4079    0.0202
#>     0:Marvellous - 0.2:Golden Rain  -11.833     9.715 30.23   -1.2180    0.2326
#>        0:Victory - 0.2:Golden Rain  -27.000     9.715 30.23   -2.7792  0.009281
#>     0:Golden Rain - 0.2:Marvellous  -28.500     9.715 30.23   -2.9336  0.006339
#>      0:Marvellous - 0.2:Marvellous  -21.833     7.683 45.00   -2.8418  0.006719
#>         0:Victory - 0.2:Marvellous  -37.000     9.715 30.23   -3.8085 0.0006386
#>   0.2:Golden Rain - 0.2:Marvellous  -10.000     9.715 30.23   -1.0293    0.3115
#>        0:Golden Rain - 0.2:Victory   -9.667     9.715 30.23   -0.9950    0.3276
#>         0:Marvellous - 0.2:Victory   -3.000     9.715 30.23   -0.3088    0.7596
#>            0:Victory - 0.2:Victory  -18.167     7.683 45.00   -2.3645   0.02243
#>      0.2:Golden Rain - 0.2:Victory    8.833     9.715 30.23    0.9092    0.3704
#>       0.2:Marvellous - 0.2:Victory   18.833     9.715 30.23    1.9386   0.06194
#>    0:Golden Rain - 0.4:Golden Rain  -34.667     7.683 45.00   -4.5122   < 1e-04
#>     0:Marvellous - 0.4:Golden Rain  -28.000     9.715 30.23   -2.8821  0.007205
#>        0:Victory - 0.4:Golden Rain  -43.167     9.715 30.23   -4.4433   0.00011
#>  0.2:Golden Rain - 0.4:Golden Rain  -16.167     7.683 45.00   -2.1042   0.04098
#>   0.2:Marvellous - 0.4:Golden Rain   -6.167     9.715 30.23   -0.6348    0.5304
#>      0.2:Victory - 0.4:Golden Rain  -25.000     9.715 30.23   -2.5733   0.01522
#>     0:Golden Rain - 0.4:Marvellous  -37.167     9.715 30.23   -3.8257 0.0006094
#>      0:Marvellous - 0.4:Marvellous  -30.500     7.683 45.00   -3.9698 0.0002562
#>         0:Victory - 0.4:Marvellous  -45.667     9.715 30.23   -4.7006   < 1e-04
#>   0.2:Golden Rain - 0.4:Marvellous  -18.667     9.715 30.23   -1.9214   0.06415
#>    0.2:Marvellous - 0.4:Marvellous   -8.667     7.683 45.00   -1.1280    0.2653
#>       0.2:Victory - 0.4:Marvellous  -27.500     9.715 30.23   -2.8307  0.008181
#>   0.4:Golden Rain - 0.4:Marvellous   -2.500     9.715 30.23   -0.2573    0.7987
#>        0:Golden Rain - 0.4:Victory  -30.833     9.715 30.23   -3.1738  0.003446
#>         0:Marvellous - 0.4:Victory  -24.167     9.715 30.23   -2.4876    0.0186
#>            0:Victory - 0.4:Victory  -39.333     7.683 45.00   -5.1196   < 1e-04
#>      0.2:Golden Rain - 0.4:Victory  -12.333     9.715 30.23   -1.2695    0.2139
#>       0.2:Marvellous - 0.4:Victory   -2.333     9.715 30.23   -0.2402    0.8118
#>          0.2:Victory - 0.4:Victory  -21.167     7.683 45.00   -2.7550  0.008441
#>      0.4:Golden Rain - 0.4:Victory    3.833     9.715 30.23    0.3946    0.6959
#>       0.4:Marvellous - 0.4:Victory    6.333     9.715 30.23    0.6519    0.5194
#>    0:Golden Rain - 0.6:Golden Rain  -44.833     7.683 45.00   -5.8354   < 1e-04
#>     0:Marvellous - 0.6:Golden Rain  -38.167     9.715 30.23   -3.9286 0.0004598
#>        0:Victory - 0.6:Golden Rain  -53.333     9.715 30.23   -5.4898   < 1e-04
#>  0.2:Golden Rain - 0.6:Golden Rain  -26.333     7.683 45.00   -3.4275  0.001313
#>   0.2:Marvellous - 0.6:Golden Rain  -16.333     9.715 30.23   -1.6812     0.103
#>      0.2:Victory - 0.6:Golden Rain  -35.167     9.715 30.23   -3.6198  0.001064
#>  0.4:Golden Rain - 0.6:Golden Rain  -10.167     7.683 45.00   -1.3233    0.1924
#>   0.4:Marvellous - 0.6:Golden Rain   -7.667     9.715 30.23   -0.7892    0.4362
#>      0.4:Victory - 0.6:Golden Rain  -14.000     9.715 30.23   -1.4411    0.1598
#>     0:Golden Rain - 0.6:Marvellous  -46.833     9.715 30.23   -4.8207   < 1e-04
#>      0:Marvellous - 0.6:Marvellous  -40.167     7.683 45.00   -5.2280   < 1e-04
#>         0:Victory - 0.6:Marvellous  -55.333     9.715 30.23   -5.6956   < 1e-04
#>   0.2:Golden Rain - 0.6:Marvellous  -28.333     9.715 30.23   -2.9164  0.006616
#>    0.2:Marvellous - 0.6:Marvellous  -18.333     7.683 45.00   -2.3862   0.02129
#>  conf.low conf.high
#>   -26.501   13.1677
#>   -11.334   28.3344
#>    -4.668   35.0010
#>   -33.974   -3.0257
#>   -31.668    8.0010
#>   -46.834   -7.1656
#>   -48.334   -8.6656
#>   -37.308   -6.3591
#>   -56.834  -17.1656
#>   -29.834    9.8344
#>   -29.501   10.1677
#>   -22.834   16.8344
#>   -33.641   -2.6924
#>   -11.001   28.6677
#>    -1.001   38.6677
#>   -50.141  -19.1924
#>   -47.834   -8.1656
#>   -63.001  -23.3323
#>   -31.641   -0.6924
#>   -26.001   13.6677
#>   -44.834   -5.1656
#>   -57.001  -17.3323
#>   -45.974  -15.0257
#>   -65.501  -25.8323
#>   -38.501    1.1677
#>   -24.141    6.8076
#>   -47.334   -7.6656
#>   -22.334   17.3344
#>   -50.668  -10.9990
#>   -44.001   -4.3323
#>   -54.808  -23.8591
#>   -32.168    7.5010
#>   -22.168   17.5010
#>   -36.641   -5.6924
#>   -16.001   23.6677
#>   -13.501   26.1677
#>   -60.308  -29.3591
#>   -58.001  -18.3323
#>   -73.168  -33.4990
#>   -41.808  -10.8591
#>   -36.168    3.5010
#>   -55.001  -15.3323
#>   -25.641    5.3076
#>   -27.501   12.1677
#>   -33.834    5.8344
#>   -66.668  -26.9990
#>   -55.641  -24.6924
#>   -75.168  -35.4990
#>   -48.168   -8.4990
#>   -33.808   -2.8591
#> ... 16 more rows: the pairs element (tidy(x, "pairs")) has them all.
#> 
#> SED: min 7.683, mean 9.161, max 9.715
#> LSD (5%): min 15.47, mean 18.65, max 19.83 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Comparison intervals: mean +/- 1.024 SE (67.9% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: 6 of 66 pairs are judged differently by their own test). The 95% confidence limits are not for comparing means.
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
#> 
#>    N estimate std.error    df conf.low conf.high
#>    0    79.39     7.175 6.792    62.32     96.46
#>  0.2    98.89     7.175 6.792    81.82    115.96
#>  0.4   114.22     7.175 6.792    97.15    131.29
#>  0.6   123.39     7.175 6.792   106.32    140.46
#> 
#> 6 pairwise comparisons; 6 with p < 0.05.
#>   contrast estimate std.error df statistic  p.value conf.low conf.high
#>    0 - 0.2  -19.500     4.436 45    -4.396  < 1e-04   -28.43  -10.5659
#>    0 - 0.4  -34.833     4.436 45    -7.853  < 1e-04   -43.77  -25.8993
#>  0.2 - 0.4  -15.333     4.436 45    -3.457 0.001205   -24.27   -6.3993
#>    0 - 0.6  -44.000     4.436 45    -9.919  < 1e-04   -52.93  -35.0659
#>  0.2 - 0.6  -24.500     4.436 45    -5.523  < 1e-04   -33.43  -15.5659
#>  0.4 - 0.6   -9.167     4.436 45    -2.067  0.04456   -18.10   -0.2326
#> 
#> SED: 4.436 (equal for all pairs)
#> LSD (5%): 8.934 (equal for all pairs)
#> p-values: t tests, not adjusted.
#> Comparison intervals: mean +/- 0.6226 SE (44.6% intervals); means differ at the 5% level when these do not overlap. The 95% confidence limits are not for comparing means.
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
#> 
#>    N estimate std.error df conf.low conf.high
#>    0    79.39     3.129 61    73.13     85.65
#>  0.2    98.89     3.724 61    91.44    106.34
#>  0.4   114.22     4.524 61   105.18    123.27
#>  0.6   123.39     4.168 61   115.05    131.72
#> 
#> 6 pairwise comparisons; 5 with p < 0.05.
#>   contrast estimate std.error df statistic   p.value conf.low conf.high
#>    0 - 0.2  -19.500     4.865 61    -4.009 0.0001689   -29.23    -9.773
#>    0 - 0.4  -34.833     5.501 61    -6.332   < 1e-04   -45.83   -23.834
#>  0.2 - 0.4  -15.333     5.860 61    -2.617   0.01118   -27.05    -3.616
#>    0 - 0.6  -44.000     5.212 61    -8.442   < 1e-04   -54.42   -33.578
#>  0.2 - 0.6  -24.500     5.590 61    -4.383   < 1e-04   -35.68   -13.323
#>  0.4 - 0.6   -9.167     6.152 61    -1.490    0.1413   -21.47     3.134
#> 
#> SED: min 4.865, mean 5.53, max 6.152
#> LSD (5%): min 9.727, mean 11.06, max 12.3 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Comparison intervals: mean +/- 1.423 SE (84% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: approximate, but every pair here agrees with its test). The 95% confidence limits are not for comparing means.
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
#> Contrasts of 'N' (95% limits; p.adj: none; residual df)
#>   contrast estimate std.error df statistic   p.value     p.adj conf.low
#>    0.2 - 0    19.50     4.316 61     4.518 2.924e-05 2.924e-05    10.87
#>  0.4 - 0.2    15.33     2.572 61     5.963 1.350e-07 1.350e-07    10.19
#>  conf.high
#>      28.13
#>      20.48
#> Standard errors from the covariance given by 'vcov' (CR1, clusters: Block).
```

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
