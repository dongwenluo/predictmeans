# Predicted Means and Pairwise Comparisons as Data Frames

Return the `means` or `pairs` table of a
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
result ([`glance()`](https://generics.r-lib.org/reference/glance.html):
one row describing it). The tables have fixed column names (see the
Value section of
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md))
and unrounded values, which makes them easy to use in further analysis,
reports, Shiny apps or AI tools.
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) is the
generic from package generics (also used by broom);
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) needs no
other package. [`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) return the means (on the
model scale, as in the `estimate` column) and their covariance matrix
(Kenward-Roger adjusted when the means are), named by the mean labels.
With them,
[`multcomp::glht()`](https://rdrr.io/pkg/multcomp/man/glht.html) or
[`marginaleffects::hypotheses()`](https://rdrr.io/pkg/marginaleffects/man/hypotheses.html)
can test any contrast of the means, e.g.
`hypotheses(pm, hypothesis = "n2 - n0 = 0")` (normal-based). Recent
versions of marginaleffects need the class listed first:
`options(marginaleffects_model_classes = "predictmeans")`.

## Usage

``` r
# S3 method for class 'predictmeans'
tidy(x, what = c("means", "pairs"), scale = c("model", "response"), ...)

# S3 method for class 'predictmeans'
glance(x, ...)

# S3 method for class 'predictmeans'
as.data.frame(x, row.names = NULL, optional = FALSE,
              what = c("means", "pairs"), ...)

# S3 method for class 'predictmeans'
coef(object, ...)

# S3 method for class 'predictmeans'
vcov(object, ...)
```

## Arguments

- x:

  A result of
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).

- object:

  A result of
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).

- what:

  Which table: `"means"` (the default) or `"pairs"`.

- scale:

  `"model"` (the default): the table as stored, `estimate` on the model
  (link) scale with the back-transformed columns beside it.
  `"response"`: the same rows with the back-transformed values in the
  standard columns (`estimate`, `std.error`, `conf.low`, `conf.high`,
  `adj.conf.*`) and a `scale` column saying which: `"response"` for
  means, the ratio for pairs (`"ratio"`, `"odds ratio"`,
  `"hazard ratio"`, `"time ratio"`; else `"response"`). The model-scale
  estimate, SE and limits are left out; `df`, `statistic` and the
  p-values stay (a monotone back-transformation tests the same
  hypothesis). It stops when the table has one scale. The same argument
  works in [`tidy()`](https://generics.r-lib.org/reference/tidy.html) of
  [`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`semipred`](https://dongwenluo.github.io/predictmeans/reference/semipred.md),
  [`pm_slopes`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  (which only checks the scale the slopes were made on) and Bayesian
  results; joint tests are returned as they are.

- row.names:

  Optional row names for the result.

- optional:

  Not used.

- ...:

  Not used.

## Value

A data frame; for [`coef()`](https://rdrr.io/r/stats/coef.html) a named
vector and for [`vcov()`](https://rdrr.io/r/stats/vcov.html) a matrix.
[`glance()`](https://generics.r-lib.org/reference/glance.html) gives one
row: `modelterm`, `n.means`, `n.pairs`, `nobs` (observations in the
cells), `df.method`, `adjust`, `level`, `vcov`, `vcov.adjust`,
`sed.min`, `sed.mean`, `sed.max` (standard errors of the differences),
`lsd.mean`, `nperm` and `model.class`.

## See also

[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
[`autoplot.predictmeans`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md),
[`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)

## Author

Dongwen Luo, Siva Ganesh, John Koolaard and James Curran

## Examples

``` r
  library(predictmeans)
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
  pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
  summary(pm)
#> Predicted means for 'nitro:Variety' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>      Variety nitro estimate std.error    df conf.low conf.high group
#>  Golden Rain     0    80.00     9.107 16.08    60.70      99.3   a  
#>  Golden Rain   0.2    98.50     9.107 16.08    79.20     117.8   ab 
#>  Golden Rain   0.4   114.67     9.107 16.08    95.37     134.0    bc
#>  Golden Rain   0.6   124.83     9.107 16.08   105.53     144.1     c
#>   Marvellous     0    86.67     9.107 16.08    67.37     106.0   a  
#>   Marvellous   0.2   108.50     9.107 16.08    89.20     127.8    b 
#>   Marvellous   0.4   117.17     9.107 16.08    97.87     136.5    b 
#>   Marvellous   0.6   126.83     9.107 16.08   107.53     146.1    b 
#>      Victory     0    71.50     9.107 16.08    52.20      90.8   a  
#>      Victory   0.2    89.67     9.107 16.08    70.37     109.0   a  
#>      Victory   0.4   110.83     9.107 16.08    91.54     130.1    b 
#>      Victory   0.6   118.50     9.107 16.08    99.20     137.8    b 
#> 
#> 18 pairwise comparisons within each level of Variety; 10 with adjusted p < 0.05.
#>           by  contrast estimate std.error df statistic   p.value    p.adj
#>  Golden Rain   0 - 0.2  -18.500     7.683 45   -2.4079    0.0202  0.09004
#>  Golden Rain   0 - 0.4  -34.667     7.683 45   -4.5122   < 1e-04  0.00026
#>  Golden Rain   0 - 0.6  -44.833     7.683 45   -5.8354   < 1e-04  < 1e-04
#>  Golden Rain 0.2 - 0.4  -16.167     7.683 45   -2.1042   0.04098   0.1673
#>  Golden Rain 0.2 - 0.6  -26.333     7.683 45   -3.4275  0.001313 0.006939
#>  Golden Rain 0.4 - 0.6  -10.167     7.683 45   -1.3233    0.1924   0.5533
#>   Marvellous   0 - 0.2  -21.833     7.683 45   -2.8418  0.006719  0.03281
#>   Marvellous   0 - 0.4  -30.500     7.683 45   -3.9698 0.0002562 0.001416
#>   Marvellous   0 - 0.6  -40.167     7.683 45   -5.2280   < 1e-04  < 1e-04
#>   Marvellous 0.2 - 0.4   -8.667     7.683 45   -1.1280    0.2653   0.6744
#>   Marvellous 0.2 - 0.6  -18.333     7.683 45   -2.3862   0.02129  0.09436
#>   Marvellous 0.4 - 0.6   -9.667     7.683 45   -1.2582    0.2148   0.5938
#>      Victory   0 - 0.2  -18.167     7.683 45   -2.3645   0.02243  0.09884
#>      Victory   0 - 0.4  -39.333     7.683 45   -5.1196   < 1e-04  < 1e-04
#>      Victory   0 - 0.6  -47.000     7.683 45   -6.1174   < 1e-04  < 1e-04
#>      Victory 0.2 - 0.4  -21.167     7.683 45   -2.7550  0.008441  0.04058
#>      Victory 0.2 - 0.6  -28.833     7.683 45   -3.7529 0.0004985 0.002714
#>      Victory 0.4 - 0.6   -7.667     7.683 45   -0.9979    0.3237   0.7514
#>  adj.conf.low adj.conf.high
#>        -39.00        1.9958
#>        -55.16      -14.1709
#>        -65.33      -24.3375
#>        -36.66        4.3291
#>        -46.83       -5.8375
#>        -30.66       10.3291
#>        -42.33       -1.3375
#>        -51.00      -10.0042
#>        -60.66      -19.6709
#>        -29.16       11.8291
#>        -38.83        2.1625
#>        -30.16       10.8291
#>        -38.66        2.3291
#>        -59.83      -18.8375
#>        -67.50      -26.5042
#>        -41.66       -0.6709
#>        -49.33       -8.3375
#>        -28.16       12.8291
#> 
#> SED: 7.683 (equal for all pairs)
#> LSD (5%, tukey): 20.5 (equal for all pairs)
#> p-values: t tests, adjusted by 'tukey'.
#> Means sharing a letter: no difference detected at the 5% level within each level of Variety (not evidence that they are equal).
#> Comparison intervals: mean +/- 1.125 SE (72.3% intervals); means differ at the 5% level when these do not overlap. The 95% confidence limits are not for comparing means.
  as.data.frame(pm)
#>        Variety nitro  estimate std.error       df  conf.low conf.high
#> 1  Golden Rain     0  80.00000   9.10701 16.08144  60.70194  99.29806
#> 2  Golden Rain   0.2  98.50000   9.10701 16.08144  79.20194 117.79806
#> 3  Golden Rain   0.4 114.66667   9.10701 16.08144  95.36861 133.96472
#> 4  Golden Rain   0.6 124.83333   9.10701 16.08144 105.53528 144.13139
#> 5   Marvellous     0  86.66667   9.10701 16.08144  67.36861 105.96472
#> 6   Marvellous   0.2 108.50000   9.10701 16.08144  89.20194 127.79806
#> 7   Marvellous   0.4 117.16667   9.10701 16.08144  97.86861 136.46472
#> 8   Marvellous   0.6 126.83333   9.10701 16.08144 107.53528 146.13139
#> 9      Victory     0  71.50000   9.10701 16.08144  52.20194  90.79806
#> 10     Victory   0.2  89.66667   9.10701 16.08144  70.36861 108.96472
#> 11     Victory   0.4 110.83333   9.10701 16.08144  91.53528 130.13139
#> 12     Victory   0.6 118.50000   9.10701 16.08144  99.20194 137.79806
#>    comparison.low comparison.high group n estimable
#> 1        69.75210        90.24790     a 6      TRUE
#> 2        88.25210       108.74790    ab 6      TRUE
#> 3       104.41877       124.91456    bc 6      TRUE
#> 4       114.58544       135.08123     c 6      TRUE
#> 5        76.41877        96.91456     a 6      TRUE
#> 6        98.25210       118.74790     b 6      TRUE
#> 7       106.91877       127.41456     b 6      TRUE
#> 8       116.58544       137.08123     b 6      TRUE
#> 9        61.25210        81.74790     a 6      TRUE
#> 10       79.41877        99.91456     a 6      TRUE
#> 11      100.58544       121.08123     b 6      TRUE
#> 12      108.25210       128.74790     b 6      TRUE
  head(as.data.frame(pm, what = "pairs"))
#>            by  contrast          level1          level2  estimate std.error
#> 1 Golden Rain   0 - 0.2   0:Golden Rain 0.2:Golden Rain -18.50000  7.682948
#> 2 Golden Rain   0 - 0.4   0:Golden Rain 0.4:Golden Rain -34.66667  7.682948
#> 3 Golden Rain   0 - 0.6   0:Golden Rain 0.6:Golden Rain -44.83333  7.682948
#> 4 Golden Rain 0.2 - 0.4 0.2:Golden Rain 0.4:Golden Rain -16.16667  7.682948
#> 5 Golden Rain 0.2 - 0.6 0.2:Golden Rain 0.6:Golden Rain -26.33333  7.682948
#> 6 Golden Rain 0.4 - 0.6 0.4:Golden Rain 0.6:Golden Rain -10.16667  7.682948
#>         df statistic      p.value        p.adj  conf.low   conf.high
#> 1 45.00014 -2.407930 2.020357e-02 9.004248e-02 -33.97425  -3.0257499
#> 2 45.00014 -4.512157 4.576126e-05 2.600347e-04 -50.14092 -19.1924165
#> 3 45.00014 -5.835434 5.476774e-07 3.213104e-06 -60.30758 -29.3590832
#> 4 45.00014 -2.104227 4.097729e-02 1.673400e-01 -31.64092  -0.6924165
#> 5 45.00014 -3.427504 1.312508e-03 6.939258e-03 -41.80758 -10.8590832
#> 6 45.00014 -1.323277 1.924277e-01 5.532559e-01 -25.64092   5.3075835
#>   adj.conf.low adj.conf.high      lsd p.method
#> 1    -38.99579      1.995794 15.47425    tukey
#> 2    -55.16246    -14.170873 15.47425    tukey
#> 3    -65.32913    -24.337540 15.47425    tukey
#> 4    -36.66246      4.329127 15.47425    tukey
#> 5    -46.82913     -5.837540 15.47425    tukey
#> 6    -30.66246     10.329127 15.47425    tukey
  glance(pm)
#>       modelterm n.means n.pairs nobs     df.method adjust level  vcov
#> 1 nitro:Variety      12      18   72 Kenward-Roger  tukey  0.05 model
#>   vcov.adjust  sed.min sed.mean  sed.max lsd.mean nperm model.class
#> 1        TRUE 7.682948 7.682948 7.682948 15.47425    NA     lmerMod

  # Any contrast of the means from coef() and vcov(): Victory - Golden Rain at nitro 0.6
  b <- coef(pm)
  L <- (names(b) == "0.6:Victory") - (names(b) == "0.6:Golden Rain")
  c(estimate = sum(L*b), SE = sqrt(drop(L %*% vcov(pm) %*% L)))
#>  estimate        SE 
#> -6.333333  9.715020 
```
