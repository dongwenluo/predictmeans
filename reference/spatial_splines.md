# Spatial P-Spline Bases: LVIS and Cubic Tensor P-Splines

Smooth bases for
[`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
formulas, written `s(x, bs = "lvis")` or
`s(col, row, bs = "pspline2d")`: the spline models of field-trial
spatial analysis.

## Details

- `bs = "lvis"`:

  Linear variance with interaction splines (Piepho, Boer and Williams
  2022; Genstat's LVIS): linear B-splines and first differences.
  Unpenalised part: the constant only; write `col + row` or `col * row`
  in the formula for a fixed trend. Two coordinates: three components
  (column smooth, row smooth, their product-penalty interaction).

- `bs = "pspline2d"`:

  Cubic B-splines and second differences (P-splines). Unpenalised part
  `1, x` (one coordinate) or `1, col, row, col:row` (two), added by
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md).
  Two coordinates: five components (two marginal smooths, each smooth
  times the other coordinate's line, and the smooth-by-smooth
  interaction).

Options, in `xt = list(...)`:

- `grid`:

  The planned grid: an equally spaced vector (one coordinate) or a list
  named by the coordinates, e.g. `list(col = 1:15, row = 1:10)`. Give it
  when whole rows or columns have no data, so knots keep the field's
  spacing. Default: the distinct values of the data (equally spaced), or
  their range with `nseg`.

- `nseg`:

  Equal intervals per coordinate (default: one per grid step; fewer
  gives a smaller basis).

- `penalty`:

  `"unconstrained"` (default): one variance per component;
  `"semiconstrained"` (pspline2d surfaces): each marginal smooth shares
  its variance with its linear interaction; `"isotropic"`: one variance
  for all components.

- `interaction`:

  pspline2d surfaces: `"product"` (default; the tensor product of the
  whitened marginal bases, as Genstat's TENSORSPLINE) or `"sum"` (each
  tensor column scaled by the sum of its marginal penalty eigenvalues,
  as SpATS's PSANOVA).

- `center`:

  pspline2d surfaces: `TRUE` (default) multiplies the marginal smooths
  by the coordinates centred at the grid's midpoint, so the fit does not
  depend on where the coordinates start; `FALSE` uses the coordinates as
  they are, as Genstat's TENSORSPLINE (with `ORTHOGONALIZATION=none`;
  its default orthogonalised basis gave the same SEDs to 1e-6), whose
  fit changes when the grid is numbered from another origin.

The knots, eigenvectors and coordinate origins are stored with the fit
and used for prediction; prediction outside the grid's range stops. The
bases are not orthogonalised against their fixed part, and components
that share a variance keep their relative scales. `k`, `m`, `fx = TRUE`,
`id` and random curves `(s(...) | g)` are not available; factors go in
`by`. Blocks with more columns than observations (a full grid with
missing plots) are fitted by
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md);
[`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
stops for them (use a smaller `nseg`). In `s()` of
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), `bam()`,
`gamm()`, gamm4 or brms the constant column is dropped, so
`gam(method = "REML")` and gamm4 fit the same model as
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
(REML to 1e-6). `gamm()` and `bam()` can stop well below the REML
optimum of these many-variance bases (2-D `lvis`: 0.56 in log-likelihood
with `gamm()`); use `gam()` or gamm4.

Checked on a 15 x 10 trial with 3 missing plots against Genstat 24 runs
with the same bases (LVIS with three variances and with one, cubic with
the sum interaction): REML to 1e-8, treatment means, SEs and the surface
to about 1e-6
([`tests/testthat/test-genstat-grid.R`](https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-genstat-grid.R)).
The product interaction with `center = FALSE` is Genstat's TENSORSPLINE:
its REML likelihood at Genstat's estimates equals Genstat's to 0.005,
and the SEDs at the optimum agree to 3e-4 (Genstat 24.2); the default
centred form differs from it only in the origin of the linear-by-smooth
terms.

## References

Piepho, H.-P., Boer, M. P. and Williams, E. R. (2022). Two-dimensional
P-spline smoothing for spatial analysis of plant breeding trials.
*Biometrical Journal*, 64(5), 835–857.
[doi:10.1002/bimj.202100212](https://doi.org/10.1002/bimj.202100212)

Rodriguez-Alvarez, M. X., Boer, M. P., van Eeuwijk, F. A. and Eilers, P.
H. C. (2018). Correcting for spatial heterogeneity in plant breeding
experiments with P-splines. *Spatial Statistics*, 23, 52–71.
[doi:10.1016/j.spasta.2017.10.003](https://doi.org/10.1016/j.spasta.2017.10.003)

## See also

[`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
[`semipred`](https://dongwenluo.github.io/predictmeans/reference/semipred.md),
[`residvariogram`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)

## Examples

``` r
# \donttest{
set.seed(1)
d <- expand.grid(col = 1:12, row = 1:8)
d$trt <- factor(sample(rep(1:8, 12)))
d$y <- sin(d$col/3) + cos(d$row/2) + as.numeric(d$trt)/4 + rnorm(nrow(d), sd = 0.3)
d$y[c(5, 40)] <- NA
grid <- list(col = 1:12, row = 1:8)
fl <- semireg(y ~ trt + col * row + s(col, row, bs = "lvis", xt = list(grid = grid)), data = d)
fp <- semireg(y ~ trt + s(col, row, bs = "pspline2d", xt = list(grid = grid, nseg = c(6, 4))),
              data = d)
predictmeans(fl, "trt", covariate = c(col = 6, row = 4))$means
#>   trt  estimate std.error df  conf.low conf.high estimable
#> 1   1 0.7385359 0.1471654 83 0.4458298  1.031242      TRUE
#> 2   2 0.8596933 0.1413945 83 0.5784654  1.140921      TRUE
#> 3   3 1.2304270 0.1504074 83 0.9312727  1.529581      TRUE
#> 4   4 1.4153864 0.1446223 83 1.1277384  1.703034      TRUE
#> 5   5 1.6285875 0.1418555 83 1.3464425  1.910732      TRUE
#> 6   6 1.8653839 0.1500425 83 1.5669555  2.163812      TRUE
#> 7   7 2.2944732 0.1477344 83 2.0006354  2.588311      TRUE
#> 8   8 2.5591803 0.1304839 83 2.2996532  2.818707      TRUE
# }
```
