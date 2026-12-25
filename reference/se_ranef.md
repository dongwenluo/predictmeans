# Standard Errors of the Predicted Random Effects

The predicted random effects (BLUPs, conditional modes) of a mixed model
with their standard errors and limits, and optionally the predicted
value of each level (fixed part plus random effect).

Two standard errors are available:

- `type = "prediction"`:

  (the default) the prediction error SE, \\\sqrt{Var(\hat u - u)}\\,
  from the inverse of the mixed model equations (Henderson's
  \\C\_{22}\\; SAS PROC MIXED `RANDOM / SOLUTION`, "Std Err Pred"). It
  includes the uncertainty of the estimated fixed effects, which matters
  most for a term that contains a fixed factor (e.g. `Block:Variety`
  with `Variety` fixed). For REML fits of `lmer`, `lme`, `dwreml` and
  gaussian
  [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  it also allows for the estimated variance parameters, see below.

- `type = "conditional"`:

  the conditional SE, \\\sqrt{Var(u \mid y)}\\ with the fixed effects
  treated as known: lme4's `ranef(condVar = TRUE)`, the numbers of
  `se_ranef()` in predictmeans 1.x. It is smaller.

In `glmmTMB` fits `"conditional"` is `ranef(condVar = TRUE)` of glmmTMB,
which is TMB's `sdreport()` and includes the uncertainty of the fixed
effects *and* of the variance parameters (so it can exceed
`"prediction"`, which inverts the \\(\beta, b)\\ block of TMB's joint
precision, variance parameters known). Correlated terms, nested and
crossed terms, glmmTMB structures (`us`, `cs`, `ar1`, ...) and `lme`
correlation and variance structures are all covered, as the SEs come
from the joint covariance of all random effects. For GLMMs, all values
are on the link scale.

With `predict = TRUE`, each level gets its predicted value: for a random
term with no fixed factor in it (`Block`), the overall mean (the fixed
factors averaged with equal weights, as
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md);
covariates at their means) plus \\\hat u\\; for a term that contains
fixed factors (`Block:Variety`, `Variety` fixed), the predicted mean of
that fixed level plus \\\hat u\\. Its SE is from the joint covariance of
\\(\hat\beta, \hat u - u)\\, \\L C L'\\ with \\L = \[k', e_i\]\\
(`"prediction"` always). Only intercept rows get a prediction (random
slopes and the spline coefficients of `semireg` smooths: `NA`). For
GLMMs the response scale is added by the inverse link (SE by the delta
method).

## Usage

``` r
se_ranef(
  object,
  rand_term = NULL,
  type = c("prediction", "conditional"),
  predict = FALSE,
  conf_level = 0.95,
  vcov_adjust = TRUE
)

# S3 method for class 'pm_ranef'
print(x, n = 10, digits = getOption("predictmeans.digits", 4), ...)
```

## Arguments

- object:

  An `lmer`, `glmer`, `glmmTMB` (conditional model), `lme`,
  [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  or `dwreml` fit.

- rand_term:

  Optional name of one grouping factor, e.g. `"Block"` or
  `"Variety:Block"` (`lme`: the level name, e.g. `"Variety"` for
  `~ 1 | Block/Variety`; `dwreml`: the term as the result shows it).

- type:

  `"prediction"` (default) or `"conditional"` (1.x); see Description.

- predict:

  Add the predicted value of each level (see Description)?

- conf_level:

  Confidence level of the limits.

- vcov_adjust:

  `TRUE` (the default): SEs and limits of `type = "prediction"` allow
  for the estimated variance parameters, where that is possible;
  `FALSE`: they are taken as known. See the section on them.

- x:

  A `pm_ranef` result.

- n:

  Rows printed per group.

- digits:

  Digits printed.

- ...:

  Not used.

## Value

A data frame of class `pm_ranef`: `group`, `level`, `term`, `estimate`
(the BLUP), `std.error`, `df` (when the SEs allow for the variance
parameters), `conf.low`, `conf.high` (t limits with `df`, else normal
limits \\\hat u \pm z\\SE\\: for `"prediction"` a prediction interval of
\\u\\); with `predict = TRUE` also `prediction`, `prediction.std.error`,
`prediction.conf.low`, `prediction.conf.high`, and for GLMMs `response`,
`response.std.error`, `response.conf.low`, `response.conf.high`.
`attr(, "settings")` records `type`, `conf_level`, `limits`,
`vcov_adjust`, `model_class`, `scale` and `conditional` (what the
conditional SE is for this class).
[`as.list()`](https://rdrr.io/r/base/list.html) gives the 1.x result:
one matrix of SEs (levels x terms) per group, or that matrix only when
`rand_term` was given.

## The estimated variance parameters

The SEs of mixed model equations take the variance parameters as known.
They are estimated, often from few levels, so limits from these SEs are
too short: in simulated trials the 95% limits covered 86 to 89% with 4
or 6 blocks, 82 to 85% with random slopes of 10 subjects, 92% with 30
genotypes and 94% with 100.

For REML fits of `lmer`, `lme`, `dwreml` and gaussian `semireg` (lme4)
the default, `vcov_adjust = TRUE`, adds twice the variance that the
estimated parameters give the predictions (Kackar and Harville, 1984;
Prasad and Rao, 1990: the first-order Kenward-Roger rule, as for the
means of
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md))
and uses t limits with Satterthwaite df (columns `df` and
`prediction.df`). In the same trials these covered 95 to 98%, not
counting trials whose variance was estimated as zero (up to 11% of
them): their limits are 0 to 0. A variance barely above zero gives very
wide limits. The effects themselves do not change. The added variance is
that at the observed data, so it is larger for extreme effects, whose
shrinkage matters most; SAS PROC MIXED with `DDFM=KR` adds its average
over data sets and has smaller df, so its SEs and limits differ by
level.

`vcov_adjust = FALSE` takes the parameters as known, with normal limits:
SAS PROC MIXED "Std Err Pred" without `DDFM=KR`, and ASReml-R. So do all
other fits: ML fits (an advice line says so), GLMMs and `glmmTMB`. A
variance estimated as zero gives effects and SEs of 0 either way.

## dwreml fits

Every variance structure is covered, as the covariance of all effects
comes from dwreml's own mixed model equations at the fitted parameters.
A level is named by the factors of its term, `"S1:g1"` in
`us(Site):Geno`.

- `vm(Geno, K)`: every genotype of `K` has a row, also one without data.

- `rr(Site, k):Geno`: the rows are the genotype effects by site that the
  factors imply (loadings times scores), not the scores. A term
  `diag(Site):Geno` beside it has its own rows: the total effect is
  their sum.

- `at(Site, "S1"):Geno` with `predict = TRUE`: the predicted values are
  those at that site.

- A variance at its lower bound counts as 0: its effects and SEs are 0,
  as for `lmer` (dwreml keeps a variance of about 1e-6 there).

The SEs that allow for the variance parameters need two evaluations of
the fit per parameter, once per fit.

## References

Henderson, C. R. (1975). Best linear unbiased estimation and prediction
under a selection model. *Biometrics*, 31, 423-447.

Kackar, R. N. and Harville, D. A. (1984). Approximations for standard
errors of estimators of fixed and random effects in mixed linear models.
*Journal of the American Statistical Association*, 79, 853-862.

Prasad, N. G. N. and Rao, J. N. K. (1990). The estimation of the mean
squared error of small-area estimators. *Journal of the American
Statistical Association*, 85, 163-171.

## See also

[`varcomp`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
[`residplot`](https://dongwenluo.github.io/predictmeans/reference/residplot.md),
[`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)

## Author

Dongwen Luo, Siva Ganesh, John Koolaard and James Curran

## Examples

``` r
library(predictmeans)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
se_ranef(fm, "Block")
#> Predicted random effects (BLUPs), prediction error SE that allows for the estimated variance parameters; 95% t prediction intervals of u (Satterthwaite df)
#> 
#> Block (6 levels)
#>  level        term estimate std.error     df conf.low conf.high
#>     VI (Intercept)   -6.260     8.495  9.106  -25.443    12.923
#>      V (Intercept)  -10.583     8.771 10.349  -30.037     8.871
#>    III (Intercept)   -6.530     8.508  9.163  -25.725    12.665
#>     IV (Intercept)   -4.706     8.429  8.826  -23.831    14.419
#>     II (Intercept)    2.657     8.370  8.582  -16.419    21.733
#>      I (Intercept)   25.422    10.580 21.906    3.475    47.368
se_ranef(fm, "Block", vcov_adjust = FALSE)      # variances taken as known
#> Predicted random effects (BLUPs), prediction error SE, variance parameters taken as known; 95% normal prediction intervals of u
#> 
#> Block (6 levels)
#>  level        term estimate std.error conf.low conf.high
#>     VI (Intercept)   -6.260     8.342  -22.611    10.091
#>      V (Intercept)  -10.583     8.342  -26.934     5.768
#>    III (Intercept)   -6.530     8.342  -22.881     9.821
#>     IV (Intercept)   -4.706     8.342  -21.057    11.645
#>     II (Intercept)    2.657     8.342  -13.694    19.008
#>      I (Intercept)   25.422     8.342    9.071    41.773
se_ranef(fm, "Block", type = "conditional")     # 1.x numbers
#> Predicted random effects (BLUPs), conditional SE; 95% normal intervals from the conditional SE
#> 
#> Block (6 levels)
#>  level        term estimate std.error conf.low conf.high
#>     VI (Intercept)   -6.260     6.373  -18.751     6.232
#>      V (Intercept)  -10.583     6.373  -23.075     1.909
#>    III (Intercept)   -6.530     6.373  -19.022     5.962
#>     IV (Intercept)   -4.706     6.373  -17.198     7.786
#>     II (Intercept)    2.657     6.373   -9.835    15.149
#>      I (Intercept)   25.422     6.373   12.930    37.913
se_ranef(fm, "Variety:Block", predict = TRUE)   # cell values
#> Predicted random effects (BLUPs), prediction error SE that allows for the estimated variance parameters; 95% t prediction intervals of u (Satterthwaite df)
#> 
#> Variety:Block (18 levels)
#>            level        term estimate std.error     df conf.low conf.high
#>   Golden Rain:VI (Intercept)   -5.637     8.154 11.061  -23.571    12.297
#>    Golden Rain:V (Intercept)    1.117     7.979 10.142  -16.627    18.861
#>  Golden Rain:III (Intercept)   -7.916     8.374 12.307  -26.111    10.279
#>   Golden Rain:IV (Intercept)    5.789     7.914  9.817  -11.889    23.468
#>   Golden Rain:II (Intercept)    4.299     7.936  9.929  -13.402    21.999
#>    Golden Rain:I (Intercept)    2.348     9.240 18.243  -17.046    21.743
#>    Marvellous:VI (Intercept)    3.858     7.859  9.549  -13.767    21.482
#>     Marvellous:V (Intercept)   -9.848     8.843 15.305  -28.664     8.968
#>   Marvellous:III (Intercept)   10.751     8.242 11.546   -7.285    28.786
#>    Marvellous:IV (Intercept)   -7.116     8.212 11.379  -25.116    10.885
#>  prediction prediction.std.error prediction.df prediction.conf.low
#>       98.86                9.588         15.36               78.47
#>      105.62                9.440         14.44               85.43
#>       96.58                9.776         16.61               75.92
#>      110.29                9.385         14.10               90.17
#>      108.80                9.404         14.22               88.66
#>      106.85               10.528         22.33               85.03
#>      113.65                9.339         13.83               93.60
#>       99.94               10.181         19.53               78.67
#>      120.54                9.663         15.85              100.04
#>      102.68                9.637         15.68               82.21
#>  prediction.conf.high
#>                 119.3
#>                 125.8
#>                 117.2
#>                 130.4
#>                 128.9
#>                 128.7
#>                 133.7
#>                 121.2
#>                 141.0
#>                 123.1
#> ... 8 more rows: as.data.frame(x) gives the table.
as.list(se_ranef(fm, type = "conditional"))     # 1.x list of matrices
#> $`Variety:Block`
#>                 (Intercept)
#> Golden Rain:VI     7.173039
#> Golden Rain:V      7.173039
#> Golden Rain:III    7.173039
#> Golden Rain:IV     7.173039
#> Golden Rain:II     7.173039
#> Golden Rain:I      7.173039
#> Marvellous:VI      7.173039
#> Marvellous:V       7.173039
#> Marvellous:III     7.173039
#> Marvellous:IV      7.173039
#> Marvellous:II      7.173039
#> Marvellous:I       7.173039
#> Victory:VI         7.173039
#> Victory:V          7.173039
#> Victory:III        7.173039
#> Victory:IV         7.173039
#> Victory:II         7.173039
#> Victory:I          7.173039
#> 
#> $Block
#>     (Intercept)
#> VI     6.373413
#> V      6.373413
#> III    6.373413
#> IV     6.373413
#> II     6.373413
#> I      6.373413
#> 
```
