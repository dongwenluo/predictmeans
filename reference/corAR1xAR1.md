# Separable AR1 x AR1 correlation for field trials

A correlation structure for
[`nlme::gls()`](https://rdrr.io/pkg/nlme/man/gls.html) and
[`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html): the correlation
of two plots is \\\phi_r^{\|dr\|}\phi_c^{\|dc\|}\\, with \\dr\\ and
\\dc\\ their distances in rows and columns (Gilmour, Cullis and Verbyla
1997), as Genstat's `VSTRUCTURE AR,AR` and ASReml's `ar1(row):ar1(col)`.

## Usage

``` r
corAR1xAR1(
  value = c(0.5, 0.5),
  form = ~row + col,
  nugget = FALSE,
  fixed = FALSE,
  by_group = FALSE
)
```

## Arguments

- value:

  Starting values of \\\phi_r\\ and \\\phi_c\\ (in (-1, 1)), and of the
  nugget share (in (0, 1)) when `nugget = TRUE`.

- form:

  `~ row + col` or `~ row + col | group`: integer row and column
  positions of the plots over the whole field (one AR1 x AR1 per group,
  the same \\\phi\\).

- nugget:

  An independent plot error besides the AR1 x AR1 part: the correlation
  is \\(1 - n)\phi_r^{\|dr\|}\phi_c^{\|dc\|}\\ off the diagonal, n the
  share of the plot variance.

- fixed:

  Keep the starting values (not estimated)?

- by_group:

  With `form = ~ row + col | trial`: a \\\phi_r\\, \\\phi_c\\ (and
  nugget share) for each group, as fitting each trial alone, while the
  fixed effects stay shared. For a residual variance of each trial add
  `weights = varIdent(form = ~ 1 | trial)`. `value` gives the starting
  values of every group.

## Value

An object of class `c("corAR1xAR1", "corStruct")` for the `correlation`
argument; `coef(fit$modelStruct$corStruct, unconstrained = FALSE)` gives
\\\phi_r\\, \\\phi_c\\ (and the nugget share).

## Details

The row and column are integer positions over the whole field, so plots
missing from the grid need nothing: the correlation of the plots present
is the sub-matrix. In [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html)
the structure covers all plots (or each group). In
[`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) a correlation acts only
within the groups of the innermost random effect: with
`random = ~ 1 | rep` the AR1 x AR1 would be within each replicate. For
replicate (block) effects plus an AR1 x AR1 over the whole field, as
Genstat and ASReml fit it, put the random effects in one group:
`lme(y ~ variety, random = list(all = pdIdent(~ rep - 1)), correlation = corAR1xAR1(form = ~ row + col | all))`
with `all = factor(1)`.

With `nugget = TRUE` the plot variance is split into an AR1 x AR1 part
and an independent part, the nugget share \\n\\; Genstat's `units` term
with the AR1 x AR1 term scaled by a ratio \\g\\ is the same model with
\\n = 1/(1 + g)\\ (with AR1 x AR1 as the residual and units as a random
term, \\n = g/(1 + g)\\). Each likelihood uses a dense matrix of the
plots of a group: a fit takes about a second for 150 plots, 10 s for 600
and minutes for 2000 (above 1000 plots in a group a message points to
the smooth trend).

A smooth field trend is the other common spatial model:
`semireg(y ~ variety + t2(row, col) + (1 | rowf) + (1 | colf), data = d)`,
a smooth surface over the field as SpATS fits, often as good as AR1 x
AR1 in practice (on Slate Hall the AR1 x AR1 means are the more precise:
average SED 0.598, 0.617 with a nugget, against 0.679, all Kenward-Roger
adjusted).
[`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
shows whether a fit leaves spatial correlation.

Checked against Genstat (REML Guide's Slate Hall trial): \\\phi\\ and
the variances to Genstat's printed digits; the 25 variety means and all
300 SEDs of each model within 5e-6 (tested to 1e-5); the Wald statistic;
the d.d.f. of the variety test with `df_method = "KR-average"`.
Kenward-Roger and Satterthwaite leave out variance components (and a
nugget) estimated at 0.

With `by_group = TRUE` the parameters are named by group (`phi_row.T1`,
...). Fitting `yield ~ trial / variety` with
`weights = varIdent(form = ~ 1 | trial)` and a \\\phi\\ pair per trial
gives the estimates and log-likelihood of separate fits of each trial
(checked in the tests).

Normalized residuals
([`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md),
[`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md))
are whitened with the plots of each group in row and column order, so
they do not depend on the order of the data.

## References

Gilmour, A. R., Cullis, B. R. and Verbyla, A. P. (1997). Accounting for
natural and extraneous variation in the analysis of field experiments.
*Journal of Agricultural, Biological, and Environmental Statistics*, 2,
269-293. [doi:10.2307/1400446](https://doi.org/10.2307/1400446)

## See also

[`residvariogram`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md),
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)

## Examples

``` r
# \donttest{
d <- read.csv(system.file("extdata", "slatehall.csv", package = "predictmeans"))
d$variety <- factor(d$variety)
fit <- nlme::gls(yield ~ variety, data = d,
                 correlation = corAR1xAR1(form = ~ fieldrow + fieldcolumn))
coef(fit$modelStruct$corStruct, unconstrained = FALSE)    # Genstat: 0.4586, 0.6838
#>   phi_row   phi_col 
#> 0.4586104 0.6837671 
pm <- predictmeans(fit, "variety")
summary(pm)
#> Predicted means for 'variety' (gls model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>  variety estimate std.error    df conf.low conf.high
#>        1    12.58    0.6524 37.60    11.26     13.90
#>        2    15.01    0.6560 37.82    13.69     16.34
#>        3    14.05    0.6525 36.64    12.73     15.37
#>        4    14.13    0.6553 37.63    12.80     15.45
#>        5    15.14    0.6627 38.19    13.80     16.49
#>        6    15.53    0.6471 36.39    14.22     16.85
#>        7    13.79    0.6474 36.59    12.48     15.10
#>        8    14.76    0.6507 36.52    13.44     16.08
#>        9    12.75    0.6488 35.99    11.44     14.07
#>       10    12.13    0.6459 36.10    10.82     13.44
#>       11    13.43    0.6513 36.49    12.10     14.75
#>       12    14.55    0.6476 36.11    13.24     15.87
#>       13    16.58    0.6382 34.95    15.29     17.88
#>       14    12.98    0.6591 37.69    11.65     14.32
#>       15    14.56    0.6461 35.78    13.24     15.87
#>       16    12.97    0.6506 37.61    11.65     14.29
#>       17    14.99    0.6371 35.18    13.70     16.29
#>       18    15.12    0.6439 35.86    13.81     16.43
#>       19    16.54    0.6495 36.27    15.22     17.86
#>       20    16.74    0.6457 36.34    15.43     18.05
#>       21    15.18    0.6533 37.44    13.85     16.50
#>       22    16.05    0.6499 36.38    14.73     17.37
#>       23    13.11    0.6465 36.48    11.80     14.43
#>       24    15.87    0.6534 36.85    14.54     17.19
#>       25    15.92    0.6415 35.44    14.62     17.22
#> 
#> 300 pairwise comparisons; 169 with p < 0.05.
#>  contrast estimate std.error    df statistic   p.value conf.low conf.high
#>     1 - 2 -2.43461    0.6237 91.84   -3.9033 0.0001808 -3.67342  -1.19581
#>     1 - 3 -1.47007    0.6203 87.47   -2.3699   0.01999 -2.70287  -0.23726
#>     2 - 3  0.96455    0.6313 89.45    1.5279    0.1301 -0.28974   2.21883
#>     1 - 4 -1.54588    0.6251 87.16   -2.4729   0.01534 -2.78837  -0.30339
#>     2 - 4  0.88873    0.5984 88.24    1.4851    0.1411 -0.30048   2.07795
#>     3 - 4 -0.07581    0.6233 92.44   -0.1216    0.9034 -1.31362   1.16199
#>     1 - 5 -2.56500    0.6333 89.78   -4.0503 0.0001084 -3.82317  -1.30682
#>     2 - 5 -0.13039    0.6384 91.48   -0.2042    0.8386 -1.39842   1.13765
#>     3 - 5 -1.09493    0.6105 92.07   -1.7934   0.07619 -2.30747   0.11760
#>     4 - 5 -1.01912    0.6029 87.72   -1.6905   0.09448 -2.21722   0.17898
#>     1 - 6 -2.95481    0.6192 84.73   -4.7717   < 1e-04 -4.18608  -1.72355
#>     2 - 6 -0.52020    0.6103 88.64   -0.8524    0.3963 -1.73288   0.69248
#>     3 - 6 -1.48475    0.6168 84.28   -2.4073   0.01825 -2.71120  -0.25830
#>     4 - 6 -1.40893    0.6150 84.99   -2.2911   0.02443 -2.63166  -0.18621
#>     5 - 6 -0.38982    0.6266 87.56   -0.6222    0.5355 -1.63504   0.85541
#>     1 - 7 -1.21026    0.6329 86.09   -1.9123   0.05917 -2.46841   0.04788
#>     2 - 7  1.22435    0.6096 83.15    2.0085   0.04784  0.01194   2.43676
#>     3 - 7  0.25980    0.5720 80.72    0.4542    0.6509 -0.87836   1.39796
#>     4 - 7  0.33562    0.5688 77.74    0.5900    0.5569 -0.79688   1.46812
#>     5 - 7  1.35474    0.5854 81.83    2.3142   0.02317  0.19014   2.51933
#>     6 - 7  1.74455    0.5674 79.19    3.0744  0.002893  0.61513   2.87397
#>     1 - 8 -2.17911    0.5931 79.93   -3.6743   0.00043 -3.35938  -0.99883
#>     2 - 8  0.25551    0.6039 88.14    0.4231    0.6733 -0.94461   1.45562
#>     3 - 8 -0.70904    0.6059 82.44   -1.1701    0.2453 -1.91436   0.49628
#>     4 - 8 -0.63323    0.6431 91.75   -0.9847    0.3274 -1.91045   0.64399
#>     5 - 8  0.38589    0.6512 94.40    0.5926    0.5549 -0.90707   1.67885
#>     6 - 8  0.77571    0.5822 77.45    1.3323    0.1867 -0.38354   1.93495
#>     7 - 8 -0.96884    0.6155 84.41   -1.5742    0.1192 -2.19266   0.25497
#>     1 - 9 -0.17493    0.5692 79.71   -0.3073    0.7594 -1.30779   0.95793
#>     2 - 9  2.25969    0.6205 90.13    3.6418 0.0004516  1.02702   3.49236
#>     3 - 9  1.29514    0.6197 89.40    2.0900   0.03946  0.06390   2.52638
#>     4 - 9  1.37095    0.5984 84.07    2.2910   0.02446  0.18098   2.56092
#>     5 - 9  2.39007    0.6080 88.82    3.9308 0.0001673  1.18187   3.59827
#>     6 - 9  2.77989    0.5989 83.14    4.6418   < 1e-04  1.58877   3.97100
#>     7 - 9  1.03534    0.5764 81.58    1.7961   0.07618 -0.11146   2.18213
#>     8 - 9  2.00418    0.5991 86.74    3.3452  0.001216  0.81332   3.19504
#>    1 - 10  0.44988    0.5621 76.52    0.8004     0.426 -0.66951   1.56926
#>    2 - 10  2.88449    0.5896 83.91    4.8922   < 1e-04  1.71198   4.05700
#>    3 - 10  1.91994    0.5997 84.11    3.2017  0.001929  0.72746   3.11242
#>    4 - 10  1.99575    0.5971 84.34    3.3422  0.001241  0.80837   3.18314
#>    5 - 10  3.01487    0.6119 83.68    4.9274   < 1e-04  1.79806   4.23168
#>    6 - 10  3.40469    0.5801 75.91    5.8690   < 1e-04  2.24928   4.56010
#>    7 - 10  1.66014    0.5852 75.62    2.8367  0.005847  0.49444   2.82584
#>    8 - 10  2.62898    0.5619 81.04    4.6789   < 1e-04  1.51103   3.74693
#>    9 - 10  0.62480    0.6190 86.11    1.0093    0.3156 -0.60576   1.85536
#>    1 - 11 -0.84521    0.6315 88.72   -1.3383    0.1842 -2.10012   0.40970
#>    2 - 11  1.58940    0.6075 89.38    2.6163   0.01044  0.38239   2.79642
#>    3 - 11  0.62486    0.6127 85.39    1.0199    0.3107 -0.59323   1.84294
#>    4 - 11  0.70067    0.6226 87.53    1.1255    0.2635 -0.53662   1.93796
#>    5 - 11  1.71979    0.6419 91.57    2.6793  0.008748  0.44486   2.99471
#> ... 250 more rows: the pairs element (tidy(x, "pairs")) has them all.
#> 
#> SED: min 0.5312, mean 0.5977, max 0.6512
#> LSD (5%): min 1.06, mean 1.189, max 1.293 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Comparison intervals: mean +/- 0.9153 SE (63.4% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: 1 of 300 pairs are judged differently by their own test). The 95% confidence limits are not for comparing means.
head(pm$means)
#>   variety estimate std.error       df conf.low conf.high comparison.low
#> 1       1 12.57981 0.6523784 37.60168 11.25868  13.90094       11.98265
#> 2       2 15.01442 0.6560279 37.82468 13.68616  16.34268       14.41393
#> 3       3 14.04987 0.6524791 36.63780 12.72738  15.37236       13.45263
#> 4       4 14.12569 0.6553375 37.62565 12.79859  15.45278       13.52582
#> 5       5 15.14481 0.6626651 38.18907 13.80353  16.48608       14.53824
#> 6       6 15.53462 0.6471393 36.38773 14.22265  16.84660       14.94226
#>   comparison.high n estimable
#> 1        13.17696 6      TRUE
#> 2        15.61492 6      TRUE
#> 3        14.64712 6      TRUE
#> 4        14.72555 6      TRUE
#> 5        15.75138 6      TRUE
#> 6        16.12698 6      TRUE
residvariogram(fit, row = "fieldrow", col = "fieldcolumn", data = d, nsim = 19)   # a few seconds

#> Sample variogram of normalized residuals on the row x column grid
#> Semivariance relative to the residual variance: about 1 without spatial pattern.
#> Global envelope test (95%, 19 simulations from the model): p = 0.2
#> 
#> Lags along rows and columns (all 47 lags: as.data.frame(x); the surface: autoplot(x, type = "surface")):
#>  lag_row lag_col n_pairs  gamma  lower upper outside
#>        1       0     135 0.9438 0.8083 1.053   FALSE
#>        2       0     120 0.8962 0.7532 1.264   FALSE
#>        3       0     105 0.8869 0.6916 1.324   FALSE
#>        4       0      90 0.8795 0.5441 1.443   FALSE
#>        5       0      75 0.9672 0.7000 1.214   FALSE
#>        0       1     140 0.9752 0.8059 1.031   FALSE
#>        0       2     130 0.9343 0.7436 1.245   FALSE
#>        0       3     120 1.0445 0.7645 1.237   FALSE
#>        0       4     110 0.9162 0.8236 1.206   FALSE
#>        0       5     100 1.0750 0.7271 1.313   FALSE
#>        0       6      90 1.0507 0.6738 1.318   FALSE
#>        0       7      80 1.1464 0.6598 1.337   FALSE
# }
```
