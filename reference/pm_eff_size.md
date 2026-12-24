# Standardised Differences (Effect Sizes) with an Explicit SD

Divides each difference of a
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
or
[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
result by an SD that you choose, with a standard error and limits that
include the uncertainty of that SD, as
[`emmeans::eff_size()`](https://rvlenth.github.io/emmeans/reference/eff_size.html).

## Usage

``` r
pm_eff_size(x, sigma, edf, conf_level = 0.95)
```

## Arguments

- x:

  a
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  result (its `pairs`) or a
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  result (its `contrasts`).

- sigma:

  the SD, one positive number.

- edf:

  the degrees of freedom of `sigma` (positive; `Inf` for a known SD).

- conf_level:

  confidence level of the limits.

## Value

A data frame of class `pm_eff_size`: the key columns of the differences,
`effect.size`, `std.error`, `df`, `conf.low`, `conf.high`; `sigma` and
`edf` as attributes.

## Details

The effect size is d = estimate / `sigma`, on the scale of the
differences (the model or link scale; a log-transformed response gives
differences of logs). Its standard error is the delta-method one of
[`emmeans::eff_size()`](https://rvlenth.github.io/emmeans/reference/eff_size.html):
\\\sqrt{(SE/\sigma)^2 + d^2 / (2\\edf)}\\, where \\1/(2\\edf)\\ is the
variance of \\\log \hat\sigma\\ on `edf` degrees of freedom
(`edf = Inf`: the SD taken as known). The limits are pointwise, d
\\\pm\\ t(df) SE with the df of each difference
([`emmeans::eff_size()`](https://rvlenth.github.io/emmeans/reference/eff_size.html)
uses the df of the means after regridding: 6.8 instead of 45 for the
subplot factor of a split plot; the effect sizes and SEs agree). No
p-values: test the differences themselves.

Which SD is a choice, not a default, so it must be given: for `lm(fm)`
`sigma(fm)` on `df.residual(fm)` df; for a mixed model the SD of the
population the effect is judged against, e.g. the total
`sqrt(sum(as.data.frame(VarCorr(fm))$vcov))` or the residual one, with
an approximate `edf` (e.g. the number of units minus the fixed effects).
For a binomial (logit) model, `sigma = pi / sqrt(3)` gives the
latent-scale d of Chinn (2000).

## References

Chinn, S. (2000). A simple method for converting an odds ratio to effect
size for use in meta-analysis. *Statistics in Medicine* 19, 3127-3131.

## See also

[`emmeans::eff_size()`](https://rvlenth.github.io/emmeans/reference/eff_size.html)

## Examples

``` r
fm <- lm(breaks ~ wool * tension, data = warpbreaks)
pm <- predictmeans(fm, "tension", adj = "tukey")
pm_eff_size(pm, sigma = sigma(fm), edf = df.residual(fm))
#> Differences / sigma = 10.94 (edf = 48); 95% limits, pointwise.
#>   contrast level1 level2 effect.size std.error df conf.low conf.high
#> 1    L - M      L      M      0.9141    0.3461 48   0.2181     1.610
#> 2    L - H      L      H      1.3457    0.3605 48   0.6208     2.071
#> 3    M - H      M      H      0.4316    0.3362 48  -0.2444     1.108
```
