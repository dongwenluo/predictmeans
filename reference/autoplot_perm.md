# Plots of Permutation and Bootstrap Tests

`autoplot()` draws, for each test of a
[`permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
[`bootmodels`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
or
[`permlmer`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
result, the histogram of the permuted (or bootstrapped) statistic with
its observed value as a dashed line; the panel title gives the test and
its p-value from the result's table.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the same
and prints it. Nothing is resampled again: the statistics are those the
result kept.

## Usage

``` r
# S3 method for class 'pm_permmodels'
autoplot(object, which = "terms", bins = 30, ...)

# S3 method for class 'pm_permlmer'
autoplot(object, which = "all", bins = 30, ...)

# S3 method for class 'pm_permmodels'
plot(x, ...)

# S3 method for class 'pm_permlmer'
plot(x, ...)
```

## Arguments

- object:

  A result of
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  or
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md).

- which:

  `"terms"` (the default: the tests of the ANOVA table),
  `"coefficients"` (\|t\| of each coefficient), `"all"`, or the names of
  the tests to draw.

- bins:

  Number of bins of each histogram.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html):
  arguments of `autoplot()`. In `autoplot()` an argument the method does
  not take stops (a misspelled one names the closest, e.g. `typr` for
  `type`).

- x:

  A result, for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

A `ggplot` object
([`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns it
invisibly).

## Details

The p-value is the share of resampled statistics at least as large as
the observed one, (b + 1)/(B + 1) (see
[`permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)):
the area of the histogram to the right of the line. Results made before
predictmeans 2.0.2 with the raw scheme, by
[`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
or
[`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
did not keep their statistics and cannot be drawn.

## See also

[`permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
[`bootmodels`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
[`permlmer`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md),
[`permstats`](https://dongwenluo.github.io/predictmeans/reference/permstats.md)

## Examples

``` r
library(predictmeans)
Oats$nitro <- factor(Oats$nitro)
fm <- lm(yield ~ Block + nitro*Variety, data = Oats)
pr <- permmodels(fm, nperm = 199, seed = 1)
ggplot2::autoplot(pr)
```
