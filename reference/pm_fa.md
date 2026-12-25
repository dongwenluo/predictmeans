# Factor Analytic Summary of a Genotype by Environment Model

For a `dwreml` fit with a factor analytic term, `rr(Site, k):Geno`,
usually with the specific variances `diag(Site):Geno` beside it: the
loadings of the sites, how much of the genetic variance at each site the
factors explain, the genetic correlations between sites, the overall
performance and stability of every genotype, and its total effect at
every site, with standard errors. `autoplot()` draws the biplot, the
variance explained and performance against stability
([`autoplot.pm_fa`](https://dongwenluo.github.io/predictmeans/reference/autoplot.pm_fa.md)).

The effect of genotype \\j\\ at site \\i\\ is \\g\_{ij} = \sum_r
\lambda\_{ir} f\_{jr} + \delta\_{ij}\\: common factors \\f\\ with
variance 1 and a specific effect with variance \\\psi_i\\. The genetic
covariance of the sites is \\\Lambda\Lambda' + \Psi\\.

## Usage

``` r
pm_fa(
  model,
  term = NULL,
  predict = FALSE,
  conf_level = 0.95,
  vcov_adjust = TRUE
)

# S3 method for class 'pm_fa'
print(x, n = 10, digits = getOption("predictmeans.digits", 4), ...)

# S3 method for class 'pm_fa'
tidy(
  x,
  what = c("genotypes", "effects", "sites", "factors", "correlation"),
  ...
)
```

## Arguments

- model:

  A `dwreml` fit with a random term `rr(Site, k):Geno`.

- term:

  The `rr()` term, e.g. `"rr(Site, 2):Geno"`; needed only when the fit
  has several.

- predict:

  Add the predicted value of each genotype at each site to `effects`:
  the site's mean when `Site` is a fixed factor, else the overall mean,
  plus the effect?

- conf_level:

  Confidence level of the limits.

- vcov_adjust:

  Allow for the estimated variance parameters in the SEs and limits?
  `FALSE`: taken as known.

- x:

  A `pm_fa` result.

- n:

  Genotypes printed, those of the highest OP.

- digits:

  Digits printed.

- ...:

  Not used.

- what:

  The table of
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html).

## Value

A list of class `pm_fa`:

- `genotypes`:

  a row per genotype: `estimate` (OP), `std.error`, `df` (with
  `vcov_adjust`), `conf.low`, `conf.high`, `rmsd`, the scores `FA1`, ...
  and `sites`, the number of sites with data of it

- `sites`:

  a row per site: the loadings `FA1`, ..., `specific` and `variance`
  (specific and whole genetic variance), `percent.FA1`, ... and
  `percent` (of the genetic variance explained)

- `factors`:

  `percent` and `cumulative` percentage explained by each factor, over
  the sites

- `effects`:

  a row per site and genotype: `estimate`, the total effect (factors and
  specific), `std.error`, `df`, limits, `common`, its part from the
  factors, and `n`, the plots of the genotype there (0: predicted from
  the other sites); with `predict = TRUE` also `prediction` with its SE,
  df and limits

- `covariance`, `correlation`:

  of the genotype effects between sites

- `settings`:

  the terms, factors, `conf_level` and `vcov_adjust`: `FALSE` also when
  the uncertainty of the parameters could not be computed (parameters
  tied by `vcm`), which the advice says

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives one of
the first four tables, or the correlations as a table with a row per
pair of sites.

## Details

**Rotation.** Loadings and scores of a fit are arbitrary up to a
rotation. They are shown on their principal axes (singular value
decomposition of \\\Lambda\\): FA1 explains the most, FA2 the most of
what is left, and each factor has the sign that makes the sum of its
loadings positive. The effects by site, the total percentage explained
and the genetic correlations do not depend on the rotation; those of
single factors, OP and RMSD do.

**Variance explained.** At site \\i\\ by factor \\r\\: \\100
\lambda\_{ir}^2/(\sum_r \lambda\_{ir}^2 + \psi_i)\\. Overall: the same
ratio of the sums over the sites, so sites with more genetic variance
count for more.

**Overall performance and stability** (Smith and Cullis 2018). OP is the
mean FA1 loading times the genotype's FA1 score: its expected effect at
a site of average FA1 loading. RMSD is the root mean square, over the
sites, of the part of its effects that comes from the other factors:
small for a genotype whose effects follow FA1. With one factor it is not
defined (`NA`). OP is an overall performance only when the FA1 loadings
of all sites have the same sign; the result says when they have not.

**Standard errors** are prediction-error SEs, \\\sqrt{Var(\hat u -
u)}\\, that allow for the estimated variance parameters, the loadings
too: to the prediction-error variance of the mixed model equations is
added twice the variance that the estimated parameters bring into the
prediction (Kackar and Harville 1984; Prasad and Rao 1990; the
first-order Kenward-Roger rule, as for the means of these fits). Limits
are t limits with Satterthwaite df. `vcov_adjust = FALSE` takes the
parameters as known, as ASReml-R does, with normal limits: quicker, but
too short. Coverage of the 95% limits in simulated trials
(`dev/dwreml-probe/sim-fa.R`):

|  |  |  |  |  |
|----|----|----|----|----|
|  | effects | parameters known | OP | parameters known |
| 6 sites, 30 genotypes, 2 replicates | 95 | 91 | 95 | 91 |
| 12 sites, 60 genotypes, 2 replicates | 95 | 92 | 95 | 93 |
| 5 sites, 15 genotypes, 2 replicates | 95 | 88 | 95 | 93 |
| 8 sites, 40 genotypes, 1 replicate | 96 | 86 | 94 | 91 |
| 6 sites, 30 genotypes, 2 replicates, two factors | 95 | 92 | 95 | 85 |

Variances estimated as 0 are taken as known. The fit is evaluated four
times per variance parameter, once per fit; a message gives the time
when it is long. Percentages and correlations are given without SEs;
[`varcomp`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
has those of the variances and covariances of the `rr()` term.

**Which terms.** The specific term is found by its factors and need not
be named: `diag(Site):Geno`, `Site:Geno` (one variance) or
`at(Site):Geno`, for `rr(Site, k):vm(Geno, K)` with the same
`vm(Geno, K)`. Variances and correlations are then those of unrelated
genotypes, as in
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md).
Other random terms of the genotypes (`Geno`, `ide(Geno)`) are left out,
and named in the advice.

**Fitting two or more factors.** dwreml 1.0.95 often stops with "Average
information matrix is singular" when the residual has no variance
parameter of its own (the default `~ units`). Give it one:
`residual = ~ idv(units)`, `~ dsum(~ units | Site)` or
`ar1v(Row):ar1(Col)` within sites.

## References

Kackar, R. N. and Harville, D. A. (1984). Approximations for standard
errors of estimators of fixed and random effects in mixed linear models.
*Journal of the American Statistical Association*, 79, 853-862.

Prasad, N. G. N. and Rao, J. N. K. (1990). The estimation of the mean
squared error of small-area estimators. *Journal of the American
Statistical Association*, 85, 163-171.

Smith, A. B. and Cullis, B. R. (2018). Plant breeding selection tools
built on factor analytic mixed models for multi-environment trial data.
*Euphytica*, 214, 143.

## See also

[`autoplot.pm_fa`](https://dongwenluo.github.io/predictmeans/reference/autoplot.pm_fa.md),
[`varcomp`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
[`se_ranef`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md),
[`heritability`](https://dongwenluo.github.io/predictmeans/reference/heritability.md)

## Examples

``` r
if (FALSE) { # \dontrun{
## dwreml is not on CRAN; six counties, 64 maize hybrids, 3 replicates (Besag and Higdon 1999)
library(dwreml)
data(besag.met, package = "agridat")
d <- transform(besag.met, Row = factor(row), Col = factor(col))
d <- d[order(d$county, d$Row, d$Col), ]
fit <- dwreml(yield ~ county * rep, random = ~ rr(county, 2):gen + diag(county):gen,
              residual = ~ dsum(~ ar1v(Row):ar1(Col) | county),
              na.action = na.method(y = "include"), data = d)
fit <- update(fit)                         # until the parameters have converged
fa <- pm_fa(fit)
fa
head(fa$effects)
ggplot2::autoplot(fa)                      # biplot; also "pve", "stability", "performance"
ggplot2::autoplot(fa, "pve")
} # }
```
