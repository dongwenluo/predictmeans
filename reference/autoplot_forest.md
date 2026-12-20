# Forest Plots of Contrasts, Slopes, Random Effects and Variance Components

`autoplot()` draws the contrasts of
[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
the slopes of
[`pm_slopes`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
(or their pairwise differences), the random effects of
[`se_ranef`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
(a caterpillar plot) or the variance components of
[`varcomp`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
as a forest plot: one row per estimate with its limits and a dashed
reference line (0, or 1 for ratios).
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

# S3 method for class 'pm_slopes'
autoplot(object, what = c("slopes", "pairs"), ...)

# S3 method for class 'pm_ranef'
autoplot(object, ...)

# S3 method for class 'pm_slopes'
plot(x, ...)

# S3 method for class 'pm_ranef'
plot(x, ...)
```

## Arguments

- object:

  A result of
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md),
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  or
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md).

- scale:

  For contrasts: `"auto"` (the default) draws ratios (of means, odds,
  ...) on a log axis when the result has them (log or logit link), else
  the differences; `"model"` the contrasts on the model scale.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html):
  arguments of `autoplot()`. In `autoplot()` an argument the method does
  not take stops (a misspelled one names the closest, e.g. `typr` for
  `type`).

- x:

  A result, for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- what:

  For slopes: `"slopes"` (the default) or `"pairs"`, their pairwise
  differences.

## Value

A `ggplot` object
([`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns it
invisibly).

## Details

Contrasts: a filled point marks an adjusted p-value (`p.adj`) below the
level of the result; the limits are simultaneous when the result has
them (`adj.conf.low`, `adj.conf.high`), else not adjusted, as in
[`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md).
Slopes are on the model (link) scale, at the covariate value of the
result (`settings$at`); filled points as for contrasts. Random effects:
one panel per grouping factor and term, the levels sorted by their
estimate, with the limits of the result (prediction or conditional, see
[`se_ranef`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md));
row labels are left out above 60 levels in a panel. Variance components:
points without limits when the result has none (`ci = FALSE`);
covariances are drawn with the variances, on the same (variance) scale.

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

ggplot2::autoplot(se_ranef(fm))

Oats$n <- as.numeric(as.character(Oats$nitro))
fs <- lmer(yield ~ n*Variety + (1|Block/Variety), data = Oats)
ggplot2::autoplot(pm_slopes(fs, "n", "Variety", adj = "tukey"), what = "pairs")
```
