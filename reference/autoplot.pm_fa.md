# Plots of a Factor Analytic Summary

`autoplot()` draws a result of
[`pm_fa`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md):
the biplot of genotypes and sites, the genetic variance explained at
each site, overall performance against stability, or overall performance
with its limits.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the same
and prints it. For a figure in a paper add
[`pm_figure`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md).

## Usage

``` r
# S3 method for class 'pm_fa'
autoplot(
  object,
  type = c("biplot", "pve", "stability", "performance"),
  factors = c(1, 2),
  top = 10,
  ...
)

# S3 method for class 'pm_fa'
plot(x, ...)
```

## Arguments

- object, x:

  A result of
  [`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md).

- type:

  `"biplot"`

  :   (the default with two or more factors) genotype scores as points,
      site loadings as arrows, all multiplied by one number to fit. The
      effect of a genotype at a site from these two factors is
      proportional to the projection of its point on the arrow; sites
      with a small angle between them rank genotypes alike.

  `"pve"`

  :   (the default with one factor) the percentage of the genetic
      variance of each site that the factors explain, with the total;
      dashed: all sites together.

  `"stability"`

  :   overall performance (OP) against RMSD: the best and most stable
      genotypes are at the bottom right; dotted: the median RMSD. Two or
      more factors.

  `"performance"`

  :   OP of the `top` genotypes with its limits.

- factors:

  The two factors of the biplot.

- top:

  Number of genotypes, those of the highest OP, to mark and name
  (`"performance"`: to draw; `Inf` for all).

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html):
  arguments of `autoplot()`. In `autoplot()` an argument the method does
  not take stops.

## Value

A `ggplot` object
([`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns it
invisibly).

## See also

[`pm_fa`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md),
[`pm_figure`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)

## Examples

``` r
## see pm_fa()
```
