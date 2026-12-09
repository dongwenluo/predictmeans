# Forest Plots of Contrasts and Variance Components

`autoplot()` draws the contrasts of
[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
or the variance components of
[`varcomp`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
as a forest plot: one row per estimate with its confidence limits and a
dashed reference line (0, or 1 for ratios).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the same
and prints it. Nothing is computed: the numbers are those of the
result's table. For a figure in a paper add
[`pm_figure`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md).

## Usage

``` r
# S3 method for class 'contrastmeans'
autoplot(object, scale = c("auto", "model"), ...)

# S3 method for class 'pm_varcomp'
autoplot(object, ...)

# S3 method for class 'contrastmeans'
plot(x, ...)

# S3 method for class 'pm_varcomp'
plot(x, ...)
```

## Arguments

- object:

  A result of
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  or
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md).

- scale:

  For contrasts: `"auto"` (the default) draws ratios (of means, odds,
  ...) on a log axis when the result has them (log or logit link), else
  the differences; `"model"` the contrasts on the model scale.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html):
  arguments of `autoplot()`. Otherwise not used.

- x:

  A result, for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

A `ggplot` object
([`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns it
invisibly).

## Details

Contrasts: a filled point marks an adjusted p-value (`p.adj`) below the
level of the result; the limits are simultaneous when the result has
them (`adj.conf.low`, `adj.conf.high`), else not adjusted, as in
[`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md).
Variance components: points without limits when the result has none
(`ci = FALSE`); covariances are drawn with the variances, on the same
(variance) scale.

## See also

[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
[`varcomp`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
[`pm_figure`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)

## Examples

``` r
library(predictmeans)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
ctr <- rbind("0.2 - 0" = c(-1, 1, 0, 0), "0.4 - 0" = c(-1, 0, 1, 0), "0.6 - 0" = c(-1, 0, 0, 1))
cm <- contrastmeans(fm, "nitro", ctrmatrix = ctr, adj = "holm")
ggplot2::autoplot(cm)

ggplot2::autoplot(varcomp(fm))
```
