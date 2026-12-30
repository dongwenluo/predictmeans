# Predicted Curves and Surfaces of a Semiparametric Model

Predicted curves (or surfaces) of a semiparametric model along a
covariate, with pointwise or simultaneous bands; their slopes (`deriv`),
or the difference between two or more curves (`contr`). The result holds
the tables in the layout of
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
(see
[`tidy.pm_curves`](https://dongwenluo.github.io/predictmeans/reference/tidy.pm_curves.md))
and the plot, which
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns.

## Usage

``` r
semipred(model, modelterm=NULL, covariate, sm_term=NULL, contr=NULL, at=NULL,
         boundary=NULL, conf_level=0.95, trans=NULL, contr_scale=c("model", "response"),
         band=c("pointwise", "simultaneous"),
         unconditional=getOption("predictmeans.semi_unconditional"), deriv=0,
         plot_args=list(), mean_type=c("conditional", "overall"),
         bias_adjust=FALSE, sigma=NULL, plot=getOption("predictmeans.plot", FALSE), ...)
```

## Arguments

- model:

  A fit of
  [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  or
  [`semireg_tmb`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  (`semireg` before 2.0).

- modelterm:

  Name (in "quotes") of the factor term whose curves are predicted, as
  in the model formula, e.g. "A" or "A:B" (any number of factors: every
  combination is computed; `autoplot(x, group = , panel = )` chooses the
  layout). With `NULL` or the name of the covariate, one curve without
  grouping. Factors that are not in `modelterm`, including `by` factors
  of the smooth terms, are averaged over with equal weights, in both the
  parametric and the smooth parts of the model.

- covariate:

  Name (in "quotes") of the covariate, or two names for a surface, e.g.
  `c("x1", "x2")`.

- sm_term:

  The smooths used in the prediction; the default `NULL` uses all of
  them. `print(model)` (or `tidy(model)`) lists the smooths of the fit
  with the values to use here. Each entry may be a term as written in
  the formula (`"s(pressure, by = QB)"`, all its pieces), a smooth as
  labelled (`"s(pressure):QB200"`, column `smooth`), a covariate
  (`"pressure"`: every smooth of it, column `covariate`) or a
  random-effect term (`"s_pressure_QB200"`, column `term`). Smooths of
  other covariates enter the curves as a constant; the advice
  `smooth_other_covariate` says when the prediction includes such
  smooths. Smooths written alike (two user bases on the same covariates,
  or `s(x) + s(x, k = 5)`) are labelled with a tag: the name of the
  basis function (`"s(u,v)[b1]"`, term `s_u_v_b1`), else their order
  (`"s(x)[2]"`); a term as written then picks its own basis, and an
  ambiguous one stops with the labels. `settings$sm_term` records the
  blocks used, `settings$sm_left_out` the blocks left out (noted by
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)).

- contr:

  The difference of two curves: two levels of `modelterm` (numbers or
  names, e.g. `c(4, 1)` or `c("d", "a")`), the first minus the second.
  Or several contrasts of the curves at once: `"pairwise"` (all pairs)
  or another family of
  [`contrast_family`](https://dongwenluo.github.io/predictmeans/reference/contrast_family.md)
  (`"trt.vs.ctrl"`, `"consec"`, `"poly"`, ...), or weights that sum to 0
  (a named vector, a named list, or a matrix with a row per contrast and
  a column per curve, as `ctrmatrix` of
  [`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)),
  e.g. `list("c vs a, b" = c(a = -0.5, b = -0.5, c = 1))`. For a term of
  several factors (`"A:B"`) the curves are its cells, in the order of
  the table of curves (the first factor slowest: `a:u, a:v, b:u, b:v`)
  or by name (`"Lamb:Resistant"`); any two can be compared, and the stop
  for a wrong value lists them. A factor of the cells
  (`interaction(A, B)`) in `s(x, C)` is a different model from
  `s(x, A*B)`, whose curves and, above all, SEs can differ
  ([`vignette("smooth")`](https://dongwenluo.github.io/predictmeans/articles/smooth.md)).
  See ‘Comparing two curves’ and ‘Several contrasts of curves’.

- at:

  The values of `covariate` to predict at (`covariateV` before 2.0): a
  numeric vector (one covariate), or a matrix or data frame with one
  column per covariate (two covariates, e.g. a surface), each row one
  prediction point. Named columns are matched to `covariate` by name; an
  unnamed matrix is taken in the order of `covariate`.

- boundary:

  For two covariates (a surface): the region to predict in. Points
  outside are left out before anything is computed: the tables, the
  bands, their df, the test of equal surfaces (`contr`) and `pred_df`
  all use the points inside. A matrix or data frame of two columns (the
  covariates in the order of `covariate`), the vertices of a polygon, or
  of several rings separated by a row of `NA` (a point is inside when it
  is inside an odd number of them: separate pieces and holes), such as
  [`semiboundary()`](https://dongwenluo.github.io/predictmeans/reference/semiboundary.md)
  returns; or `TRUE` for
  [`semiboundary()`](https://dongwenluo.github.io/predictmeans/reference/semiboundary.md)
  of the model's data (the region the data cover, following their
  shape). `NULL` (default): the whole grid.

- conf_level:

  Confidence level of the two-sided limits, default 0.95 (`level = 0.05`
  before 2.0; before 2.0 the limits used `qnorm(1 - level)`, i.e. 90%).
  For gaussian fits the limits are t limits with Satterthwaite df at
  each point (column `df`); for generalized fits t limits with the df of
  the design's strata (inner-outer, as for GLMMs), normal limits when
  the model has no random term besides the smooths.

- trans:

  A function that back-transforms the curves, e.g. `trans = exp`.
  Without it the curves are back-transformed by the inverse link of a
  generalized fit, or by the inverse of a response transformed in the
  formula (`log(y)`, `sqrt(y)`, `log(y + 1)`, ...), as in
  [`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  (one rule for both; usually not needed); `trans = I`: no
  back-transformation.

- bias_adjust, sigma:

  For back-transformed curves, as in
  [`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md):
  by default a curve is the back-transformed fitted value (the median
  for a transformed response, a typical cluster for a GLMM);
  `bias_adjust = TRUE` gives the mean of the response, over the residual
  variance (transformed response) and the random effects other than the
  smooths (the smooths' random effects are the curves themselves), at
  each point: random intercepts, slopes and random curves `(s(x) | g)`
  add \\z'\Sigma z\\ for the point's random-effect design \\z\\; or
  `sigma^2`.

- mean_type:

  Only for `glmmTMB` fits with zero inflation (`ziformula`; ignored,
  with a message, for other models): `"conditional"` (default), curves
  of the means of the count part, \\\mu\\; `"overall"`, curves of the
  overall means \\(1 - \pi)\mu\\ (\\\pi\\ the probability of an extra
  zero), their bands \\\exp(\log m \mp crit\\SE)\\ with the SE of \\\log
  m\\ from the joint covariance of the count and zero-inflation
  coefficients (delta method), and with `contr` the ratio and the
  difference of the overall means. Log-link count families only.

- plot_args:

  Superseded by the arguments of
  [`autoplot.pm_curves`](https://dongwenluo.github.io/predictmeans/reference/autoplot.pm_curves.md),
  kept for 1.x scripts (before 2.0 arguments of their own; given so they
  stop with this spelling). A named list: `trellis` (`TRUE`, default:
  one panel per level), `scales` (`"fixed"`, default, `"free"`,
  `"free_x"`, `"free_y"`: the axes of the panels), `plotord` (the order
  of the two factors of a two-way term, e.g. `c(2, 1)`; giving it draws
  the plot), `ci` (draw the bands, `TRUE`), `point` (draw the data,
  `TRUE`), `jitterv` (jitter of the points, 0), `threeD` (a 3-D surface
  with plotly, `FALSE`); and colours and sizes, any of: `line` and
  `band` (one curve; dark and light blue), `diff_line` and `diff_band`
  (a difference of two curves, `contr`; dark and light green), `ref`
  (the dashed reference line at 0, or 1 for ratios, and the marks under
  a difference where its band leaves out the reference; red), `alpha`
  (of the bands, 0.35), `linewidth` (1), `points`, `point_alpha`,
  `point_size` (the data: grey, 0.6, 1.3), `palette` (curves by group:
  eight colours that colour-blind readers can tell apart; ggplot2's own
  beyond eight groups), `surface_points` (the data on surfaces: red).
  Bands are drawn first and their lines on top. For example
  `plot_args = list(line = "black", band = "grey70")`; the plot is a
  ggplot, so anything else can be added to it.

- plot:

  Draw the plot now? The default is `FALSE` (since 2.0; 1.x drew it):
  the plot is in the result
  ([`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  returns it). `plot = TRUE`, or `options(predictmeans.plot = TRUE)` for
  a whole session, draws it; so does `plot_args = list(plotord = )`.

- ...:

  Not used: arguments removed in 2.0 (`semireg`, `covariateV`, `level`,
  `prt`, `simultaneous`, the plot settings) stop with their 2.0 spelling
  (see
  [`vignette("migrating")`](https://dongwenluo.github.io/predictmeans/articles/migrating.md)).

- band:

  `"pointwise"` (the default) or `"simultaneous"`: simultaneous
  confidence bands over the whole curve(s) instead of pointwise limits;
  the critical value is the `1 - level` quantile of the largest
  standardised deviation over the predicted points, from 10000 draws of
  the estimates' distribution (Ruppert, Wand and Carroll, 2003); for
  gaussian fits a multivariate t with the df of each point. The band is
  simultaneous over the predicted points (the grid or `at`, jointly over
  all curves; with `contr` over the points of the difference, or of all
  the contrasts), not over the continuum between them: a finer grid
  gives a slightly wider band. `settings$band_points` holds the number
  of points. The same argument as in
  [`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  where lines of a parametric model use Scheffe's critical value instead
  (over the whole line); for smooths that would be far too wide.

- unconditional:

  If `TRUE`, the covariance of the coefficients includes the uncertainty
  of the smoothing parameters (the variances of the smooth terms): the
  first-order correction \\J V\_\theta J'\\ is added (mgcv's
  `unconditional = TRUE` also adds a second-order term, so its SEs can
  be slightly larger), \\J\\ the derivative of the estimated
  coefficients in the variance parameters and \\V\_\theta\\ the
  covariance of their estimates (from the Hessian of the deviance; for
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits TMB's joint precision of all parameters). The default (`NULL`) is
  `TRUE` for generalized models and `FALSE` for gaussian ones: in a
  simulation of the difference between two curves
  ([`dev/sim-curve-difference.R`](https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-curve-difference.R),
  150 data sets, nominal 0.95) the bands without it covered 0.93
  pointwise and 0.89-0.91 over the whole curve for Poisson and binary
  data, and 0.955-0.957 and 0.94-0.95 with it; for gaussian data 0.97
  without it (0.98 with it).
  `options(predictmeans.semi_unconditional = TRUE)` (or `FALSE`) sets it
  for `semipred()` and
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  on `semireg` fits.

- deriv:

  `0` (the default): the curves; `1`: their slopes, `2`: their
  curvatures (first and second derivatives along `covariate`, one
  covariate), with bands as for the curves, and with `contr` the
  difference of the slopes (curvatures) of two curves. See ‘Slopes and
  curvature’.

- contr_scale:

  With `contr` and a generalized model: `"model"` (the default) plots
  the difference on the link scale, shown as its exponential: the ratio
  (log link) or the odds ratio (logit link) of the two curves, on a log
  axis with the reference line at 1 (the log-scale difference, `diff`,
  `LL` and `UL`, is in `pred_df`); `"response"` the difference of the
  back-transformed curves with its profile band. See ‘Comparing two
  lines’ in
  [`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md):
  the test is on the model scale.

## Value

An object of class `c("semipred", "pm_curves")`, a list.
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) return
its table,
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
the plot, and [`print()`](https://rdrr.io/r/base/print.html) shows a
summary (see
[`tidy.pm_curves`](https://dongwenluo.github.io/predictmeans/reference/tidy.pm_curves.md));
notes in `attr(, "advice")`
([`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)).

- means:

  The curves: the factor columns of `modelterm`, the covariate(s),
  `estimate`, `std.error`, `df`, `conf.low`, `conf.high` on the model
  scale (pointwise limits), with a simultaneous band `adj.conf.low`,
  `adj.conf.high`; for generalized fits and with `trans` also
  `response`, `response.std.error`, `response.conf.low`,
  `response.conf.high` (and `response.adj.conf.*`). `NULL` with `contr`
  or `deriv`.

- slopes:

  With `deriv = 1` (`2`): the slopes (curvatures) in the same columns,
  with `statistic`, `p.value` and, with a simultaneous band, `p.adj`.

- pairs:

  With `contr`: the difference of the two curves (or every contrast, one
  below the other), as `covariatemeans()$pairs`; with a simultaneous
  band `p.adj` is the share of the simulated maxima at least as large
  (below 0.05 exactly where the band leaves out zero; the smallest value
  is 1/10000).

- settings:

  The options: `df_method`, `band`, `deriv`, `unconditional`,
  `back_transform`, ...; with `contr`, `test`: whether the curves differ
  anywhere along the covariate, the max-\|t\| test (`statistic` the
  largest \|t\| over the `points`, `p.value` the share of simulated
  maxima at least as large, from the covariance of the fixed and smooth
  coefficients: the smallest level at which the simultaneous band leaves
  out zero somewhere). A Wald F test of the smooth coefficients is not
  used: they are shrunken, and the statistic would not have an F
  distribution. In a simulation of equal curves (200 data sets) it
  rejected 3.0% at the 5% level. Several contrasts: a data frame with a
  row for each, also with `p.adj` (see ‘Several contrasts of curves’),
  and their weights in `contr_weights`.

- significant:

  With `contr` or `deriv`: the ranges of the covariate where the band
  asked for leaves out zero (with a column `contrast` for several
  contrasts).

- plt:

  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  of the result with `plot_args`: a ggplot (one plotly widget for
  `threeD`); drawn only when `plot = TRUE`.

- pred_df:

  The 1.x table: a data.frame with the predicted values, their limits
  `LL` and `UL` (the band asked for), `SE` and `df`; for generalized
  fits the means and limits are on the response scale (limits
  `h(eta -+ crit SE)`), `SE` on the link scale and `SE_mu` on the
  response scale (delta method), `df` when the limits are t; with
  `contr` the columns described in ‘Comparing two curves’ (several
  contrasts: the table `pairs`).

## Slopes and curvature

With `deriv = 1` (`2`) each row of the prediction design is replaced by
its first (second) derivative along the covariate, by central
differences of the whole design (the fixed part and every smooth basis,
on the same grid), so the slopes are those of the fitted curves for any
basis; for the O'Sullivan basis (`bs = "os"`, 1.x
[`smZ()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md))
they equal the exact derivatives of the basis (`ZOSull(drv = )`), to
1e-8. Standard errors, df and pointwise or simultaneous bands are
computed as for the curves; generalized models give the slopes of the
linear predictor (link scale). `pred_df` holds the slopes in the column
of the response, with `includes0` and `significant`; the ranges of the
covariate where the band lies above or below zero (the curve rises or
falls) are printed with the result and kept in
`attr(pred_df, "significant")`. A covariate scaled by
`semireg(nscale = TRUE)` is differentiated in its own units. The table
`slopes` of the result has the slopes with `statistic` and `p.value` of
slope = 0 (and `p.adj` with a simultaneous band), and `significant` the
ranges. In a simulation
([`dev/sim-semipred-deriv.R`](https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-semipred-deriv.R);
\\y = \sin(x/1.5)\\ plus noise, 150 points, 500 data sets) the bands
covered the true slope 0.97 pointwise and over the whole range with the
default 6 knots, 0.99-1.00 with 15; the curvature 0.98-1.00.

## Degrees of freedom and bands

*Gaussian fits* (both engines). A point of a curve, or of a difference
of curves, is a combination of fixed and smooth (random) coefficients.
Its df are Satterthwaite's for that combination (as
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
on the fit and SAS for estimates that involve random effects), counting
the variance components of the design (blocks, plots, ...) and the
residual; the smoothing parameters are held at their estimates (their
uncertainty is what `unconditional` adds), and components estimated at
zero are left out. So the df are the residual df when there is no other
random term, and few where a design stratum dominates (curves of
treatments applied to whole plots). Pointwise limits use
`qt(1 - level/2, df)` at each point. Simultaneous bands use a
multivariate t: the simulated deviations are divided by variance
estimates that move together over the points (each point with its own
df), the points are put on one scale by their t probabilities, and each
point gets the t quantile of its df at the simulated `1 - level`
quantile (with one df for all points: the exact multivariate t).

In a simulation
([`dev/sim-semipred-df.R`](https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-semipred-df.R);
split plot, 6 blocks, 3 treatments on whole plots, curves over 11 times;
500 data sets per setting) normal limits of a treatment's curve covered
0.91 pointwise and 0.92 over the whole curve, these t limits (about 8-11
df) 0.94-0.95 and 0.96-0.97; for differences of curves (15-31 df) normal
0.94-0.96, t 0.96-0.97. With curves by group and no design strata both
covered 0.95-0.98.

*Generalized fits* (both engines) take the df that
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
gives GLMMs: the inner-outer df of the stratum of the design's random
effects in which the fixed coefficients of a point vary (a curve of a
treatment applied to whole plots: the whole-plot df), the smooth blocks
left out (they are not strata of the design); with no random term
besides the smooths, normal limits (as for a `glm` with a known
dispersion). In a simulation
([`dev/sim-semireg-glmm-df.R`](https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-semireg-glmm-df.R);
Poisson counts in the split plot above, 1000 data sets per setting)
normal limits rejected 5.8-9.2% of true equalities of two treatments at
a time and covered a treatment's curve 0.91-0.93, the t limits (10 df)
3.1-5.9% and 0.955-0.970; bands of differences covered 0.92-0.96
(normal) and 0.95-0.996 (t).

## Comparing two curves

With `contr` the difference between two curves is computed as in
[`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
from the contrast of the two curves and the covariance of the fixed and
smooth coefficients; it is in the table `pairs` in the layout of
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).
The ranges of the covariate where the curves differ are printed with the
result and kept in `significant` and `attr(pred_df, "significant")`;
with `band = "simultaneous"` they hold for the whole curve, and the
curves differ somewhere at level `1 - conf_level` when there is such a
range. A joint F test, as
[`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
gives, is not given: Wald tests of penalised smooth coefficients are not
reliable.

When a curve averages over an empty cell (a rank-deficient fit), the two
curves are compared on the cells both levels have, as the pairs of
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md);
the column `over` names them. The curve of an empty cell itself is `NA`.

The 1.x table `pred_df` has, for a linear model, the difference (in the
column of the response), `LL`, `UL`, `SE_contr` and the indicators
`includes0` (the limits include zero) and `significant`. For a
generalized model it has the columns of `covariatemeans(contr = )`:
`diff`, `ses`, `LL`, `UL` and `includes0` on the link scale; the `ratio`
or `odds.ratio` with its limits and `..includes1`; `response.diff`,
`response.ses`, `response.LL`, `response.UL` and `response.includes0` on
the response scale; and `significant` (the link scale). `SE_contr` is
also there, always equal to `ses` (the standard error of the difference
on the model scale; it keeps the name that linear models and 1.x scripts
use). Before 2.0 the band of a generalized model's difference used the
standard error of the link-scale difference multiplied by a weight
evaluated at the difference of the means, which is not a standard error
of any difference.

## Several contrasts of curves

`contr = "pairwise"`, another family or a set of weights gives one table
`pairs` with the rows of every contrast (column `contrast`), each with
the numbers of its own two-curve call. What is joint is the
multiplicity: with `band = "simultaneous"` the band (`adj.conf.*`) and
`p.adj` hold over all points of all contrasts at once. `settings$test`
has a row per contrast: the largest \\\|t\|\\ along the covariate;
`p.value`, the test of this contrast alone (is it 0 along the whole
curve?); and `p.adj`, adjusted for the number of contrasts by the same
simulation (below `1 - conf_level` exactly when the simultaneous band
leaves out 0 somewhere along that contrast). With `"pairwise"` the
smallest `p.adj` tests that all the curves are equal. In simulated split
plots with four equal curves that test at 5% was wrong in 4.6% (4
blocks) and 4.0% (8 blocks) of gaussian data sets and in 1.4% of Poisson
ones, against 17, 16 and 7% without the adjustment for pairs ([the
script](https://github.com/dongwenluo/predictmeans/tree/main/dev/sim-semipred-contrasts)).
The pointwise limits and their ranges are not adjusted.

Contrasts of three or more curves on the response scale are those of the
back-transformed curves, with the profile limits of
[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md).
With empty cells each contrast is taken on the cells its curves all
have; a pair without a common cell is left out with a message. Pairs of
one factor's curves within the levels of another:
`contr = contrast_family(predictmeans(model, "A:B"), "pairwise", by = "B")`.

## Zero inflation

For a `glmmTMB` fit with zero inflation (`ziformula`) the means are by
default those of the conditional (count) part, not the overall mean;
`mean_type = "overall"` gives the overall means and their ratios. A
message says so. See the section *Zero inflation* of
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).

## References

Ruppert, D., Wand, M. P. and Carroll, R. J. (2003), *Semiparametric
Regression*, Cambridge University Press.

## See also

[`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
[`tidy.pm_curves`](https://dongwenluo.github.io/predictmeans/reference/tidy.pm_curves.md),
[`semiboundary`](https://dongwenluo.github.io/predictmeans/reference/semiboundary.md),
[`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
[`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)

## Author

Dongwen Luo, Siva Ganesh, John Koolaard and James Curran

## Examples

``` r
library(predictmeans)
data(Dialyzer, package = "nlme")
library(ggplot2)
ggplot(Dialyzer, aes(x = pressure, y = rate, col = QB)) +
  geom_line() +
  facet_wrap(vars(Subject))


# a curve per blood flow rate, a random intercept and slope per dialyzer
fm <- semireg(rate ~ s(pressure, by = QB, bs = "os", k = 4) + (pressure | Subject),
              data = Dialyzer)
residplot(fm$semer, group = "QB")

anova(fm)   # fixed effects (Kenward-Roger) and a test of each smooth term
#> Analysis of Deviance Table (Type III Wald F tests with Kenward-Roger df)
#> 
#> Response: rate
#>                 F Df Df.res   Pr(>F)    
#> (Intercept) 212.0  1  19.13 8.34e-12 ***
#> QB            7.5  1  19.13    0.013 *  
#> QB:pressure 850.4  2  19.13  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Advice:
#> ! A numeric covariate is in an interaction: Type III tests of the other
#>   terms are at covariate = 0; centre the covariate if 0 is not a meaningful
#>   value.
#> 
#> Smooth terms: likelihood ratio tests of variance = 0 (the curve is its straight-line part);
#> reference: exact restricted LRT for the only random effect of a gaussian fit, otherwise 0.5 chi2(0) + 0.5 chi2(1)
#> rows 'jointly': a set of blocks (all blocks of a smooth by default) tested at once; reference in column test
#>                               term variance logLik logLik.without   LRT p.value
#>                   s_pressure_QB200    28.92 -355.6         -476.4 241.5  <2e-16
#>                   s_pressure_QB300    24.53 -355.6         -468.3 225.3  <2e-16
#>  s(pressure):QB (2 blocks jointly)       NA -355.6         -505.2 299.2  <2e-16
#>                            test
#>       0.5 chi2(0) + 0.5 chi2(1)
#>       0.5 chi2(0) + 0.5 chi2(1)
#>  binomial mixture of chi2(0..2)

# the curves with pointwise bands (t limits with Satterthwaite df), then simultaneous ones
out <- semipred(fm, "QB", "pressure")
out
#> Curves of 'QB' along pressure
#> 95% limits; Satterthwaite (fixed + smooth coefficients) df
#>   QB pressure estimate std.error    df conf.low conf.high
#>  200    0.235    2.720    1.0383 40.53   0.6225     4.818
#>  200    0.240    3.030    1.0224 38.63   0.9612     5.098
#>  200    0.245    3.340    1.0080 36.95   1.2971     5.382
#>  200    0.250    3.650    0.9950 35.47   1.6306     5.669
#>  200    0.255    3.960    0.9833 34.17   1.9617     5.957
#>  200    0.260    4.270    0.9727 33.02   2.2906     6.248
#>  200    0.280    5.508    0.9396 29.68   3.5886     7.428
#>  200    0.285    5.818    0.9332 29.08   3.9093     7.726
#>  200    0.290    6.127    0.9274 28.55   4.2287     8.025
#>  200    0.292    6.253    0.9252 28.35   4.3587     8.147
#> ... 220 more rows: as.data.frame(x) gives the table.
#> autoplot(x) draws the plot (layouts: ?autoplot.pm_curves).
autoplot(out)

# \donttest{
autoplot(semipred(fm, "QB", "pressure", band = "simultaneous"), panel = character(0))

# the smooths of one term only, as written in the formula
semipred(fm, "QB", "pressure", sm_term = "s(pressure, by = QB)")$settings$sm_term
#> [1] "s_pressure_QB200" "s_pressure_QB300"
# at given pressures
semipred(fm, "QB", "pressure", at = c(0.5, 1, 1.5, 2))
#> Curves of 'QB' along pressure
#> 95% limits; Satterthwaite (fixed + smooth coefficients) df
#>   QB pressure estimate std.error    df conf.low conf.high
#>  200      0.5    18.28    0.9328 34.54    16.38     20.17
#>  200      1.0    36.30    0.9245 36.55    34.43     38.18
#>  200      1.5    44.34    0.9639 29.54    42.37     46.31
#>  200      2.0    46.06    1.1326 28.62    43.74     48.38
#>  300      0.5    18.14    0.9227 33.11    16.27     20.02
#>  300      1.0    38.81    0.9263 36.80    36.94     40.69
#>  300      1.5    50.58    0.9626 29.39    48.61     52.55
#>  300      2.0    56.64    1.1303 28.41    54.32     58.95
#> autoplot(x) draws the plot (layouts: ?autoplot.pm_curves).

# the difference of the two curves, and where they differ
dif <- semipred(fm, "QB", "pressure", contr = c("300", "200"), band = "simultaneous")
dif$significant
#>       from   to direction
#> 1 1.204694 3.03         >
head(as.data.frame(dif))
#>    contrast level1 level2 pressure   estimate std.error       df  conf.low
#> 1 300 - 200    300    200    0.235 -1.0449973  1.527443 45.91655 -4.119731
#> 2 300 - 200    300    200    0.240 -1.0299242  1.501740 43.66024 -4.057147
#> 3 300 - 200    300    200    0.245 -1.0147976  1.478053 41.61944 -3.998438
#> 4 300 - 200    300    200    0.250 -0.9996155  1.456237 39.77727 -3.943294
#> 5 300 - 200    300    200    0.255 -0.9843764  1.436149 38.11665 -3.891416
#> 6 300 - 200    300    200    0.260 -0.9690786  1.417654 36.62088 -3.842522
#>   conf.high adj.conf.low adj.conf.high  statistic   p.value     p.adj
#> 1  2.029737    -5.277573      3.187578 -0.6841481 0.4973202 0.9817089
#> 2  1.997298    -5.201054      3.141205 -0.6858208 0.4964519 0.9815429
#> 3  1.968843    -5.129783      3.100188 -0.6865771 0.4961570 0.9815201
#> 4  1.944063    -5.063319      3.064088 -0.6864373 0.4964196 0.9815404
#> 5  1.922663    -5.001241      3.032488 -0.6854277 0.4972218 0.9816986
#> 6  1.904364    -4.943150      3.004992 -0.6835793 0.4985435 0.9820854

# slopes of the curves, and where they differ from zero over the whole range
slp <- semipred(fm, "QB", "pressure", deriv = 1, band = "simultaneous")
slp$significant
#>   level  from       to direction
#> 1   200 0.235 1.661020       > 0
#> 2   300 0.235 2.060306       > 0

# a surface: copper grade over the plane and a smooth in depth (data(copper))
data(copper)
fcu <- semireg(log(grade) ~ s(zcoord, bs = "os") + s(xcoord, ycoord, bs = "ztps", k = 6),
               data = copper)
autoplot(semipred(fcu, covariate = "zcoord", trans = exp))

autoplot(semipred(fcu, covariate = c("xcoord", "ycoord"), trans = exp))


# a binary response: the probability scale, and the odds ratio of two curves
set.seed(4)
db <- expand.grid(x = seq(0, 1, length = 25), g = factor(c("a", "b")), cl = factor(1:12))
db$y <- rbinom(nrow(db), 1, plogis(-1 + 2*sin(pi*db$x) + 0.8*(db$g == "b")*db$x +
                                     rnorm(12, 0, 0.5)[db$cl]))
fbin <- semireg(y ~ s(x, by = g, bs = "os", k = 6) + (1 | cl), family = binomial, data = db)
autoplot(semipred(fbin, "g", "x"))

head(as.data.frame(semipred(fbin, "g", "x", contr = c("b", "a"))))
#>   contrast level1 level2          x    estimate std.error  df   conf.low
#> 1    b - a      b      a 0.00000000 -0.45522370 0.6497924 585 -1.7314338
#> 2    b - a      b      a 0.02040816 -0.33493361 0.5511473 585 -1.4174021
#> 3    b - a      b      a 0.04081633 -0.22140971 0.4721966 585 -1.1488167
#> 4    b - a      b      a 0.04166667 -0.21684683 0.4693437 585 -1.1386507
#> 5    b - a      b      a 0.06122449 -0.11603674 0.4138060 585 -0.9287631
#> 6    b - a      b      a 0.08163265 -0.02019946 0.3767867 585 -0.7602188
#>   conf.high   statistic   p.value     response response.std.error
#> 1 0.8209864 -0.70056789 0.4838513 -0.085618624         0.11998816
#> 2 0.7475349 -0.60770248 0.5436206 -0.068759092         0.11204131
#> 3 0.7059973 -0.46889309 0.6393207 -0.048832360         0.10372462
#> 4 0.7049570 -0.46202143 0.6442377 -0.047951943         0.10338741
#> 5 0.6966896 -0.28041338 0.7792595 -0.027041681         0.09632574
#> 6 0.7198199 -0.05360981 0.9572643 -0.004892153         0.09124611
#>   response.conf.low response.conf.high odds.ratio odds.ratio.std.error
#> 1        -0.3209743          0.1676740  0.6343061            0.4121673
#> 2        -0.2865162          0.1603783  0.7153856            0.3942829
#> 3        -0.2500145          0.1586233  0.8013883            0.3784128
#> 4        -0.2484800          0.1586773  0.8050533            0.3778467
#> 5        -0.2140015          0.1629417  0.8904425            0.3684705
#> 6        -0.1821914          0.1735933  0.9800032            0.3692521
#>   odds.ratio.conf.low odds.ratio.conf.high
#> 1           0.1770304             2.272741
#> 2           0.2423428             2.111788
#> 3           0.3170117             2.025866
#> 4           0.3202509             2.023760
#> 5           0.3950420             2.007097
#> 6           0.4675641             2.054063

# several curves: all pairs in one band and one table of tests, or your own contrasts
set.seed(4)
d3 <- expand.grid(x = 0:10, g = factor(c("a", "b", "c")), block = factor(1:4))
d3$y <- sin(d3$x/2)*(1 + (d3$g == "c")) + rnorm(4, 0, 0.4)[d3$block] + rnorm(nrow(d3), 0, 0.4)
f3 <- semireg(y ~ s(x, by = g, bs = "os", k = 6) + (1 | block), data = d3)
p3 <- semipred(f3, "g", "x", contr = "pairwise", band = "simultaneous")
p3
#> 3 contrast(s) of the curves of 'g' along x
#> 95% limits; adj.conf.*: 95% simultaneous band; Satterthwaite (fixed + smooth coefficients) df
#> Curves equal along x? max |t| over the points of each contrast (simulated); p.adj: over all the contrasts; ranges: simultaneous band
#>  contrast max |t| p.value p.adj  x where not 0                              
#>  a - b    2.495   0.1528  0.3521 -                                          
#>  a - c    5.664   0.0001  0.0001 1.000 to 5.102 (< 0); 7.551 to 10.000 (> 0)
#>  b - c    7.472   0.0001  0.0001 1.000 to 5.102 (< 0); 6.939 to 10.000 (> 0)
#> 
#>  contrast      x estimate std.error  df conf.low conf.high adj.conf.low
#>     a - b 0.0000   0.1709    0.2371 123  -0.2983    0.6401      -0.6168
#>     a - b 0.2041   0.1328    0.2064 123  -0.2758    0.5414      -0.5531
#>     a - b 0.4082   0.0920    0.1881 123  -0.2803    0.4643      -0.5329
#>  adj.conf.high statistic p.value p.adj
#>         0.9586    0.7209  0.4723     1
#>         0.8187    0.6433  0.5212     1
#>         0.7169    0.4892  0.6256     1
#> ... 174 more rows: as.data.frame(x) gives the table.
#> autoplot(x) draws the plot (layouts: ?autoplot.pm_curves).
#> 
#> Advice:
#> i Few levels for block (4): its variance is poorly estimated (often as
#>   zero); consider it as a fixed effect if its levels are of interest.
autoplot(p3)

semipred(f3, "g", "x", contr = list("c vs a, b" = c(a = -0.5, b = -0.5, c = 1)))
#> 1 contrast(s) of the curves of 'g' along x
#> 95% limits; Satterthwaite (fixed + smooth coefficients) df
#> Curves equal along x? max |t| over the points of each contrast (simulated); p.adj: over all the contrasts; ranges: pointwise limits
#>  contrast  max |t| p.value p.adj x where not 0                                
#>  c vs a, b 6.953   1e-04   1e-04 0.4082 to 5.714 (> 0); 6.7347 to 10.000 (< 0)
#> 
#>   contrast      x estimate std.error  df conf.low conf.high statistic p.value
#>  c vs a, b 0.0000   0.1706    0.2109 123 -0.24684    0.5881     0.809 0.42006
#>  c vs a, b 0.2041   0.2652    0.1828 123 -0.09661    0.6269     1.451 0.14937
#>  c vs a, b 0.4082   0.3672    0.1690 123  0.03262    0.7019     2.172 0.03174
#> ... 56 more rows: as.data.frame(x) gives the table.
#> autoplot(x) draws the plot (layouts: ?autoplot.pm_curves).
#> 
#> Advice:
#> i Few levels for block (4): its variance is poorly estimated (often as
#>   zero); consider it as a fixed effect if its levels are of interest.
#> i The regions where the curves differ come from pointwise limits: over a
#>   whole set of contrasts some will be by chance. band = "simultaneous"
#>   controls the error over the set of contrasts.

# curves by two factors with an empty cell (no data for a:v): its curve is NA, the curves
# of A average the cells each level has, and contr compares A on the cells both have
set.seed(2061)
d2 <- data.frame(x = runif(480, -2, 2), A = gl(2, 240, labels = c("a", "b")),
                 B = factor(sample(c("u", "v"), 480, TRUE)), id = gl(24, 20))
d2$y <- rpois(480, exp(1 + 0.6*sin(1.5*d2$x)*(d2$A == "b") + 0.4*d2$x*(d2$B == "v") +
                         rnorm(24, 0, 0.2)[d2$id]))
d2 <- subset(d2, !(A == "a" & B == "v"))
f2 <- semireg(y ~ s(x, A*B, bs = "os", k = 6) + (1 | id), family = poisson, data = d2)
#> fixed-effect model matrix is rank deficient so dropping 2 columns / coefficients
autoplot(semipred(f2, "A:B", "x"))

dA <- semipred(f2, "A", "x", contr = c("a", "b"))
#> Warning: No data for A:B a:v. The mean of A = a averages only its observed cells; its pairs use the cells both means have (column 'over'). See vignette("missing-cells").
autoplot(dA)                                          # the ratio, on a log axis

# two cells of A:B (positions in the table of curves, or labels), here b:u against b:v
semipred(f2, "A:B", "x", contr = c("b:u", "b:v"))$settings$contrast
#> [1] "b:u" "b:v"
autoplot(semipred(f2, "A", "x", contr = c("a", "b"), contr_scale = "response"))
#> Warning: No data for A:B a:v. The mean of A = a averages only its observed cells; its pairs use the cells both means have (column 'over'). See vignette("missing-cells").

# }
```
