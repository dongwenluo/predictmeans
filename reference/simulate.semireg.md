# Simulate Responses from a `semireg` Fit

New data sets from a fitted
[`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
or
[`semireg_tmb`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
model, for checks of a fit (posterior predictive checks, simulated
residuals) and simulation studies.

## Usage

``` r
# S3 method for class 'semireg'
simulate(object, nsim = 1, seed = NULL, smooths = c("estimated", "new"), ...)
```

## Arguments

- object:

  A `semireg` or `semireg_tmb` fit.

- nsim:

  Number of simulated responses.

- seed:

  A seed for the random numbers, or `NULL` (the present state). The
  state is restored afterwards.

- smooths:

  `"estimated"` (default): the curves are the fitted ones in every data
  set, and the design's random effects (blocks, plots, random curves
  `(s(x) | g)`) and the observations are drawn anew. `"new"`: the
  smooths' random coefficients are drawn anew too: another curve in each
  data set, with the same smoothness.

- ...:

  Not used.

## Value

A data frame with a column for each simulated response (`sim_1`, ...), a
row for each observation used in the fit; for a binomial response given
as [`cbind()`](https://rdrr.io/r/base/cbind.html), each column is such a
matrix. The response is as in the model formula (`log(y)` on the log
scale).

## Note

Use this method, not `simulate(object$semer)`: for a non-gaussian
`semireg` fit lme4 would rebuild the design of the smooths from their
labels and draw from another model.

## See also

[`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
[`bootmodels`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)

## Examples

``` r
d <- data.frame(x = rep(1:12, 8), g = gl(8, 12))
set.seed(1)
d$y <- sin(d$x/2) + rnorm(8, 0, 0.4)[d$g] + rnorm(96, 0, 0.3)
fit <- semireg(y ~ s(x, k = 6) + (1 | g), data = d)
ys <- simulate(fit, nsim = 20, seed = 2)
# the standard deviation of the data beside that of simulated data
c(data = sd(d$y), simulated = range(sapply(ys, sd)))
#>       data simulated1 simulated2 
#>  0.8573215  0.8049260  0.9985110 
```
