# Plot a Residual Variogram

`autoplot()` of
[`residvariogram`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md):
the semivariance against the lag with the global envelope shaded and the
lags outside it marked in red. Grid layouts: `type = "edges"` (default)
the lags along a column and along a row; `"surface"` every row x column
lag as tiles.

## Usage

``` r
# S3 method for class 'pm_variogram'
autoplot(object, type = c("edges", "surface"), ...)

# S3 method for class 'pm_variogram'
plot(x, ...)
```

## Arguments

- object:

  A result of
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md).

- type:

  `"edges"` or `"surface"` (grid layouts only).

- ...:

  Not used: an argument the method does not take stops (a misspelled one
  names the closest, e.g. `typr` for `type`).

- x:

  A result of
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md),
  for [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

A `ggplot` object;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it and
returns it invisibly.

## See also

[`residvariogram`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
