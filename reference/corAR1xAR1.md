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
#> SED: min 0.5312, mean 0.5977, max 0.6512
#> LSD (5%): min 1.06, mean 1.189, max 1.293
#> No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the 300 pairs.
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
