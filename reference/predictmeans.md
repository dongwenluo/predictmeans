# Predicted Means, Pairwise Comparisons and LSDs

Predicted means, their standard errors (SE), standard errors of
differences (SED) and least significant differences (LSD) for `aov`,
`lm`, `glm`, `gls`, `lme`, `lmer`, `glmer`, `glmmTMB`, `gam` and
`semireg` fits (also ordinal, categorical, survival, `mmrm`, `betareg`,
`scam`, sommer, dwreml and Bayesian fits, and other classes through
emmeans), with pairwise comparisons, letters and permutation tests.
Plots are drawn from the result with
[`autoplot.predictmeans`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md),
report tables with
[`pm_publish`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md);
[`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)
reads the cautions made for this fit and data.

## Usage

``` r
predictmeans(model, modelterm, data=NULL, adj=NULL, atvar=NULL,
  conf_level=0.95, covariate=NULL, meandecr=NULL, letter_ci=FALSE, trans = I,
  permlist=NULL,
  ncore=1, cov_reduce=mean, exclude=NULL, vcov_adjust=TRUE,
  weights=c("equal", "proportional", "outer", "cells", "flat", "rows"),
  df_method=c("auto", "Kenward-Roger", "Satterthwaite", "containment",
    "between-within", "KR-expected", "KR-average", "inner-outer", "residual"),
  vcov=NULL,
  equivalence=NULL, equivalence_scale=c("comparison", "response", "ratio"),
  bias_adjust=FALSE, sigma=NULL, average=c("link", "response"),
  mean_type=c("conditional", "overall", "prob", "mean_class", "prob_diff", "link"),
  pairwise=NULL, ...)
```

## Arguments

- model:

  A fitted model: `lm`, `aov` (also with `Error()`), `glm`, `gls`,
  `lme`, `lmer`, `glmer`, `glmmTMB`,
  [`mgcv::gam`](https://rdrr.io/pkg/mgcv/man/gam.html),
  [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md);
  for ordinal and multinomial responses
  [`MASS::polr`](https://rdrr.io/pkg/MASS/man/polr.html),
  [`ordinal::clm`](https://rdrr.io/pkg/ordinal/man/clm.html),
  [`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html),
  [`VGAM::vglm`](https://rdrr.io/pkg/VGAM/man/vglm.html) and
  [`nnet::multinom`](https://rdrr.io/pkg/nnet/man/multinom.html). Other
  classes: see
  [`pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md);
  Bayesian fits:
  [`pm_draws`](https://dongwenluo.github.io/predictmeans/reference/pm_draws.md).
  `aov` fits with `Error()` and `semireg` fits have rules of their own,
  in the section *Models with strata or smooths*. Fits of several
  responses (`lm(cbind(y1, y2) ~ ...)`, `vglm`): the section *Several
  responses*.

- modelterm:

  Name (in "quotes") for indicating which factor term's predicted mean
  to be calculated: factors of the model joined by ":", e.g. "A" or
  "A:B". A combination of factors that is not a term of the model can be
  asked for too (e.g. "A:B" for `y ~ A + B`): its means are the sums of
  the factors' effects that the model implies (a note says so), which
  gives a table of predictions for every combination, also those without
  data. Covariates are set with `covariate`.

- data:

  The data used to fit the model; needed in some cases, e.g. when a
  variable is transformed in the model formula. Without it the data are
  read again from the model's call or the formula's environment and
  checked against the fit (every term, e.g. `log(x)`, `factor(b)`,
  `poly(x, 2)`): if they changed after the fit, the call stops; refit,
  or give the fit's data here.

- atvar:

  Factor(s) of `modelterm` within whose levels the pairs are compared
  (one or two names, or `"A:B"`); each level is a family for `adj`, and
  the LSDs are those of the pairs within it.

- adj:

  Pairwise comparisons and the method for adjusting their p-values:
  "none", "tukey", "holm", "hochberg", "hommel", "bonferroni", "BH",
  "BY", "fdr", "sidak", "scheffe", "mvt", or with `permlist` "westfall"
  (upper or lower case). `NULL` (the default): no comparisons;
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) then give the SED
  and LSD, no tests. See the section *Pairwise comparisons*.

- conf_level:

  The confidence level of the confidence limits; the tests, LSDs and
  letters are at the significance level `1 - conf_level`. The default is
  0.95 (`level = 0.05` before 2.0).

- covariate:

  The values of covariates at which the means are predicted: a named
  list or vector, e.g. `list(x = 2, z = 0.3)` (covariates not named are
  at their means), or an unnamed numerical vector with one value for
  each covariate of the model, in their order. The default values are
  the means of the covariates (see `cov_reduce`). For means along the
  values of a covariate use
  [`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md).

- meandecr:

  Logical: order the letters of `mean_table` by decreasing (`TRUE`) or
  increasing (`FALSE`) means. The default `NULL` keeps the order of the
  factor levels.

- letter_ci:

  A logical variable to indicate printed letters for multiple
  comparisons by whether or not the comparison intervals of the means
  overlap (the default is FALSE). The comparison intervals are mean
  \\\pm c\\SE\\ with \\c = t \times SED/(SE_1 + SE_2)\\, averaged over
  the pairs compared, so that two means differ at `1 - conf_level` when
  their intervals do not overlap: 83.4% intervals for independent means
  with equal SEs and a 5% test, wider when the SEs differ, narrower when
  the means are correlated as in most mixed models (Goldstein and Healy,
  1995; Maghsoodloo and Huang, 2010; Afshartous and Preston, 2010). They
  are shown as LL and UL in `mean_table`, labelled with their level, and
  the note under the table says how many pairs are judged differently by
  their own tests when the SEDs differ. The comparisons are at the
  significance level `1 - conf_level` (default 0.05), `adj` is "none",
  and with `atvar` the letters compare the means within each `atvar`
  group. (Before 2.0 the intervals were 83.4% confidence intervals
  whatever the design, and `level` set their level, 0.166 by default.)
  The comparison intervals are in every result: columns `comparison.low`
  and `comparison.high` of `means`, and
  `autoplot(interval = "comparison")`.

- trans:

  Usually not needed: the back-transformation is found from the model,
  and a message names it. Give a function for a transformation
  predictmeans cannot see (`trans = function(x) 10^x` for a response
  transformed before fitting), or `trans = I` for no
  back-transformation. See the section *Back-transformed means*.

- ...:

  Not used: arguments removed in 2.0 (e.g. `level`, `Df`, `plot`,
  `plot_args`, `plottitle` as an argument of its own) stop with their
  2.0 spelling (see
  [`vignette("migrating")`](https://dongwenluo.github.io/predictmeans/articles/migrating.md));
  other names are an error.

- permlist:

  A list from
  [`permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md):
  the pairs are then tested by permutation, with p-value \\(b + 1)/(B +
  1)\\ (\\b\\ of the \\B\\ permuted statistics at least as extreme as
  the observed one), and `df_method` is not used. With the result of
  `permmodels(method = "freedman-lane")` (`lm` and `aov` models), each
  pair is tested by Freedman-Lane permutations of the model in which
  that pair's means are equal. With a `permlist`, `vcov_adjust` is not
  used: the observed t statistics are compared with those of the
  permuted refits, which use the unadjusted covariance. The confidence
  limits of each mean are the model's t limits at `conf_level` (the
  permutation tests are of the comparisons; before 2.0, mean +/- 2 SE).

- ncore:

  Number of cores for parallel computing when `permlist != NULL`, the
  default value is 1 (before predictmeans 2.0: 3). Results are the same
  for any `ncore`.

- cov_reduce:

  How covariates that are not varied are handled when building the
  predicted means: a function such as `mean` (the default) or `median`,
  or `"average"` to average the predictions over the observed covariate
  values (e.g. means adjusted for a spatial smooth in a `gam`). See
  [`Kmatrix`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md).

- exclude:

  For `gam` models: smooth terms to leave out of the predictions. The
  default excludes random-effect smooths. See
  [`Kmatrix`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md).

- vcov_adjust:

  For models fitted by REML (`lmer`, `lme`, `gls`) with Kenward-Roger
  df: if `TRUE` (the default), standard errors use the Kenward-Roger
  adjusted covariance matrix of the fixed effects, as SAS `DDFM=KR` and
  emmeans do, to go with the Kenward-Roger degrees of freedom. `FALSE`
  uses the unadjusted covariance and reproduces results of predictmeans
  1.x. For gaussian `semireg` fits it applies to the pairs (fixed-effect
  contrasts). It has no effect for other models.

- weights:

  How the cells of the factors that are not in `modelterm` are weighted
  when averaging over them: `"equal"` (the default), `"proportional"`,
  `"outer"`, `"cells"`, `"flat"`, `"rows"`, or your own weights. See the
  section *Averaging over the other factors*.

- df_method:

  Denominator degrees of freedom: a method, or one number (a fixed df,
  `Df` before 2.0), e.g. `df_method = 10`. `"auto"` (the default) takes
  the most reliable method for the model class. See the section *Degrees
  of freedom*.

- vcov:

  Optional covariance of the coefficients to use instead of the model's.
  For `lm`, `aov` and `glm` models: `"HC0"`, `"HC1"`, `"HC2"` or `"HC3"`
  (heteroscedasticity-consistent, as
  [`sandwich::vcovHC()`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)),
  or a one-sided formula naming a cluster variable of the data, e.g.
  `~ Block` (cluster-robust CR1, as
  [`sandwich::vcovCL()`](https://zeileis.codeberg.page/sandwich/reference/vcovCL.html),
  with t tests on the number of clusters minus one df: with the residual
  df a 5% test rejected 12.9% of true nulls with 6 clusters and 8.8%
  with 10, with clusters - 1 df 6.9% and 5.8%; `df_method = "residual"`
  keeps the residual df). For any model: a covariance matrix of the
  coefficients, or a function that returns one from the model (for mixed
  models e.g. from the clubSandwich package). Otherwise the degrees of
  freedom stay those of the model (the residual df; for `lmer`
  Kenward-Roger or Satterthwaite df computed from the model), and
  `vcov_adjust` is not used. With a `permlist`, `vcov` is not used (for
  robust permutation tests see `permmodels(robust = TRUE)`). The default
  `NULL` uses the model's covariance; for `gam` fits of non-gaussian
  families it is `vcov(fit, unconditional = TRUE)`, corrected for the
  estimated smoothing parameters (the rule of
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md);
  curves under-covered without it in simulations of binary data).
  `options(predictmeans.semi_unconditional = TRUE)` or `FALSE` sets it
  for every family; `vcov = vcov(fit)` gives mgcv's default covariance.

- equivalence:

  Optional equivalence margins for equivalence tests (two one-sided t
  tests, TOST) of the differences: a positive number \\d\\ (equivalence
  region \\-d\\ to \\d\\) or `c(lower, upper)`, on the scale of the
  comparisons (the link scale for GLMs: e.g. log ratios). The TOST
  p-value is the larger of the two one-sided p-values; below
  `1 - conf_level`, the difference lies within the margins (as emmeans'
  `test(..., side = "equivalence")`). Not adjusted for multiplicity;
  with a `permlist` it is t-based (normal-based in `contrastmeans`).
  `c(-d, Inf)` gives a non-inferiority test (one one-sided t test of H0:
  difference \\\le -d\\; the `p.equiv` column is its p-value) and
  `c(-Inf, d)` a non-superiority test; the printed note says which.

- equivalence_scale:

  The scale of `equivalence`: `"comparison"` (the default) the scale of
  the comparisons (the link scale of a GLM: log ratios, log odds
  ratios); `"ratio"` ratios for log, logit and Cox models
  (`c(0.8, 1.25)`, or `1.25` for 0.8 to 1.25; `c(0.8, Inf)`
  non-inferiority), tested as their logs, the note naming the ratio
  (odds ratio, hazard ratio); `"response"` differences of the
  back-transformed means (e.g. a risk difference within
  `c(-0.05, 0.05)`), tested by the `response` limits of the pairs:
  `p.equiv` is below \\\alpha\\ exactly when the \\1 - 2\alpha\\ limits
  lie within the margins. Not with a `permlist` or for Bayesian or
  class-probability fits.

- bias_adjust:

  Adjust the back-transformed means (non-identity link or `trans`) to be
  means on the response scale: `TRUE` gives \\E\\h(\eta + u)\\, \\u \sim
  N(0, \sigma^2)\\, the mean over the random effects (and, for a
  transformed response of a linear model, the residual error), computed
  by Gauss-Hermite quadrature, checked by a second rule and by adaptive
  integration where they differ (a wide \\\sigma\\): \\\exp(\eta +
  \sigma^2/2)\\ for a log, \\\eta^2 + \sigma^2\\ for a square root, a
  probability for a logit or probit. Where the mean does not exist it
  stops: the back-transformation has a pole (a reciprocal, however far
  from \\\eta\\) or leaves its domain within 38 SDs. `"taylor"` gives
  the second-order approximation \\h(\eta) + \sigma^2 h''(\eta)/2\\
  (emmeans' `bias.adjust`), which is too low for a log when \\\sigma\\
  is large and off for a logit. The response-scale SEs follow by the
  delta method, with \\\sigma^2\\ taken as known. `FALSE` (the default):
  the back-transformed mean is that of a unit with all random effects
  zero, or the median for a transformed response. For `clmm` fits with
  `mean_type = "prob"` or `"mean_class"`, `TRUE` gives the class
  probabilities averaged over the random intercepts (population average;
  SEs include the random-effect variances; random slopes stop); the
  latent means and pairs are not changed.

- sigma:

  With `bias_adjust = TRUE`: the SD to adjust for. The default is the
  square root of the summed random-intercept variances (`glmer`,
  `glmmTMB`, `lme`), plus the residual variance for a transformed
  response of a linear (mixed) model. Random slopes of `glmer` and
  `glmmTMB` fits add \\z'\Sigma z\\ for the mean's random-effect design
  \\z\\ (e.g. \\(1, \bar x)\\ for `(1 + x | g)`), so the SD can differ
  between means (the settings then hold one per mean); so do glmmTMB's
  `us()`, [`diag()`](https://rdrr.io/r/base/diag.html), `ar1()`, `cs()`
  and `rr()` terms. Give `sigma` for random slopes of `lme` fits,
  glmmTMB's `ou()`, [`exp()`](https://rdrr.io/r/base/Log.html), `gau()`
  and `mat()` terms, a slope variable that is not in the fixed part (not
  in the reference grid), or to choose the components to average over.

- average:

  How means average over the other factors when they are
  back-transformed: `"link"` (the default; average on the link scale,
  then back-transform) or `"response"` (back-transform each cell of the
  reference grid, then average with the same weights, as emmeans'
  `regrid()`: the mean of the response, e.g. a mean count). Both change
  only the `response` columns of `means`; the printed tables and the
  `pairs` stay on the link scale. With `"response"`, cells that cannot
  be estimated (combinations that do not occur when factors are
  confounded in the data) are left out of the average, with a warning,
  as on the link scale.

- mean_type:

  Which mean, for models that have more than one: `"conditional"` (the
  default) or `"overall"` for zero-inflated and hurdle models (section
  *Zero inflation*); `"prob"`, `"mean_class"`, `"prob_diff"` or `"link"`
  for ordinal and multinomial models (section *Class probabilities*);
  `"lp2"`, `"lp3"`, ... for `gam` fits with several linear predictors:
  the means of that predictor (e.g. the standard deviation of `gaulss`
  on mgcv's "logb" scale, the presence predictor of `ziplss`) on its own
  scale, not back-transformed (also in
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)).
  For other models the argument is ignored.

- pairwise:

  Deprecated: `adj` asks for the comparisons. `TRUE` is `adj = "none"`
  when no `adj` is given; `FALSE` hides the p-value matrices and letters
  of comparisons asked for by `atvar` or `permlist`. Gives a message
  once per session.

## Value

An object of class `c("predictmeans", "pdmlist")`.
[`print()`](https://rdrr.io/r/base/print.html) shows the `means` table
with a footer (number of pairs, SED, LSD, adjustment),
[`summary()`](https://rdrr.io/r/base/summary.html) adds the `pairs`
table. Plots come from
[`autoplot()`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md),
paper tables from
[`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md),
notes for this fit from
[`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md),
plain data frames from
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).

The tables to work with, not rounded, with fixed column names (the keys
first, then the model-scale statistics, then each back-transformed
block, then the letters and bookkeeping):

- `means`:

  One row per predicted mean:

  - the factor (and covariate) columns; `over` only when some mean
    averages over empty cells: the cells it averages, e.g.
    `"N 0, 0.2, 0.4"` (NA for the means over all their cells);

  - `estimate`, `std.error`, `df`, `conf.low`, `conf.high`: the mean and
    its confidence limits (not for comparing means);

  - `comparison.low`, `comparison.high`: comparison intervals (when the
    pairs are tabulated): two means differ at `1 - conf_level`, with the
    adjustment of `adj` when it has a critical value, when these do not
    overlap; see `letter_ci`. NA for a mean over empty cells whose pairs
    are not the differences of the shown means (compared on common
    cells, or not estimable);

  - `response`, `response.std.error` (delta method, as emmeans with
    `type = "response"`), `response.conf.low`, `response.conf.high`:
    when the means are back-transformed; the limits are the
    back-transformed limits of the model scale (with
    `average = "response"`: of the average put on that scale, with the
    average's own df, `response.df`, where they differ from `df`), so
    they stay inside the range of the response;

  - `group`: the letters, when comparisons are made (lowercase;
    `options(predictmeans.letters = "upper")` gives A, B, C as before
    2.0.1; named `.group` when a factor of `modelterm` is itself named
    `group`). Means that share a letter were not found to differ at the
    level used; that is not evidence that they are equal (an equivalence
    test, `equivalence`, asks that), and the letters say nothing about
    how large a difference is or how well it is known:
    `autoplot(x, type = "pairs")` shows each difference with its limits;

  - `n`: the number of observations; `estimable`.

- `pairs`:

  One row per pairwise comparison (`NULL` with one mean, or with more
  than 100 means when no comparison was asked for):

  - `by`: the level of `atvar`, when given (only the pairs within a
    level, the families, are listed); `contrast` (`"A:L - B:L"`; within
    a level of `atvar` without its factors, `"A - B"`), `level1`,
    `level2`;

  - `estimate` (mean of `level1` minus mean of `level2`), `std.error`,
    `df`, `conf.low`, `conf.high`: limits of each difference at
    `conf_level`, not adjusted;

  - `adj.conf.low`, `adj.conf.high`: simultaneous limits within each
    family, which exclude 0 exactly when `p.adj` is below
    `1 - conf_level`, as SAS `AdjLower` and `AdjUpper` and emmeans; for
    `adj` "tukey", "bonferroni", "sidak", "scheffe" and "mvt" (the
    step-down and false discovery rate methods have none);

  - `statistic` (t), `p.value`, `p.adj` (adjusted by `adj` within the
    family), `p.equiv` (with `equivalence`: the TOST p-value), `lsd`
    (the half-width of the unadjusted limits), `p.method`;

  - `ratio` (a log link or `trans = exp`: of the back-transformed means,
    `exp(estimate)`), `odds.ratio` (logit link), `hazard.ratio` (Cox
    models) or `time.ratio` (survreg), each with `.std.error` (delta
    method, as emmeans), `.conf.low`, `.conf.high` and, with
    simultaneous limits, `.adj.conf.low`, `.adj.conf.high`
    ([`exp()`](https://rdrr.io/r/base/Log.html) of the model-scale
    limits);

  - `response`: the difference of the back-transformed means shown
    (`level1 - level2`: of probabilities, counts, ...; with
    `bias_adjust` or `average = "response"` of those means),
    `response.std.error` (delta method), `response.conf.low`,
    `response.conf.high` (and `response.adj.conf.*`): profile limits,
    the smallest and largest difference over the confidence region of
    the two means on the model scale. They leave out 0 exactly when the
    model-scale test is significant, except with `average = "response"`
    (averages of back-transformed cells are another quantity), where the
    difference has df of its own (`response.df`; the smallest df of the
    two means and their difference where the delta-method SE says little
    about the limits: under a tenth of their width), or where the
    back-transformation rises and falls over the region (some `trans`,
    `bias_adjust = "taylor"` with a large variance). Estimate \\\pm\\ t
    SE, as emmeans' `regrid()` gives, does not and misses too often on
    one side (see
    [`vignette("response-scale")`](https://dongwenluo.github.io/predictmeans/articles/response-scale.md)).
    NA for pairs compared on their common cells (`over`), and for a mean
    whose interval holds the pole of 1/y.

  With `permlist` the limits are permutation-t limits (estimate +- c SE,
  c the critical value of the permutation test), the adjusted limits use
  the permutation distribution of the family's largest \|t\| ("tukey",
  "mvt", "westfall") or each pair's at level/m ("bonferroni", "sidak"),
  and `response` has no limits (the quantiles are of the model-scale t).

- `settings`:

  A list of the options used and how the numbers were made: the model
  term, level, adjustment method, `compare` (comparisons asked for:
  `adj`, `atvar`, `permlist`, `letter_ci` or `equivalence`),
  `letter_ci`, `atvar`, degrees-of-freedom method, `vcov_adjust`, `vcov`
  (`"model"`, `"HC3"`, ...), `source` (where the basis comes from:
  `"model"`, or `"emmeans"` / `"marginaleffects"` for a class without an
  adapter, see
  [`pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)),
  `singular` (a singular lmer or glmer fit; advice `singular_fit` says
  so too), number of permutations, covariate values, model class and
  package version; `comparison`, the comparison intervals: the
  multiplier `mult` of the SE, its confidence level, the number of pairs
  and how many of them are judged differently by their own tests, from
  the means shown (`disagree`; 0 and `exact = TRUE` when all SEDs are
  equal), and `left_out`, the means over empty cells that have none.

The tables of predictmeans 1.x, rounded, for scripts that read them
(`print(x, legacy = TRUE)` prints them):

- `` `Predicted Means` ``, `` `Standard Error of Means` ``,
  `` `Standard Error of Differences` ``:

  Tables of the means, their SEs, and the SEDs (maximum, minimum and
  average, or the one SED).

- `LSD`:

  Least significant differences (maximum, minimum and average) over the
  pairs compared: each pair's SED times its own critical value, which
  goes with `adj` and the pair's df (`pairs$lsd`, or the half-width of
  the adjusted limits); attribute `"Degree of freedom"` the pairs' df (a
  range when they differ, Kenward-Roger or Satterthwaite; without a
  pairs table, more than 100 means and no comparison asked for, t at the
  mean df of the pairs); `"Note"` says when they are adjusted, or why
  not; `"For the Same Level of Factor"` the same over the pairs that
  share a level of each factor, and with `atvar`
  `"Within levels of atvar"` instead, by level (with the SEDs). For
  several responses, compared within each, the overall SED and LSD are
  `NA`: they would pool units; read the table by level.

- `` `Pairwise p-value` ``:

  Only when comparisons are asked for: a matrix with t values above the
  diagonal and p-values (adjusted by `adj`) below it; with `atvar` one
  matrix per level of `atvar`, named by the level.

- `mean_table`:

  The means with SE, df and confidence limits (and letters when pairs
  are compared); for back-transformed means also the response-scale
  means and limits.

- `p_valueMatrix`:

  Only when comparisons are asked for: the p-value matrix of the
  letters.

## Note

A factor made in the formula, `y ~ factor(dose)`, is named as it is
written, `"factor(dose)"`, or by its variable, `"dose"`. A column made
before the fit (`d$fdose <- factor(d$dose)`) gives shorter labels.

## Pairwise comparisons

A method in `adj` compares the pairs and shows the p-value matrices (t
values above the diagonal) and the letter groups. `atvar`, `permlist`
and `letter_ci` also ask for comparisons, unadjusted unless `adj` is
given.

*Methods.* "sidak", "scheffe" (rank of the family: number of means - 1)
and "mvt" (single-step multivariate t, the exact counterpart of SAS
`ADJUST=SIMULATE`; needs package mvtnorm) are as in emmeans. Adjusted
p-values use each pair's own df (as SAS `ADJDFE=ROW`; SAS's default
`ADJDFE=SOURCE` uses the df of the term's F test instead, which differs
when the pairs' df differ). Confidence limits that agree with the
adjusted p-values are in the columns `adj.conf.low` and `adj.conf.high`
of `pairs`.

*With `permlist`*, "tukey" and "mvt" give the single-step max-\|t\|
adjustment of the permutation p-values (the permutation version of
Tukey's test: each pair's \|t\| is compared with the largest \|t\| of
the family in each permuted data set), and "westfall" the step-down
max-\|t\| of Westfall and Young (1993), which is uniformly more
powerful; both use the correlation between the comparisons. "westfall"
needs `permlist`; "scheffe" is not available with it.

*LSDs.* The printed LSDs go with the p-values: the SED times the
critical value of the method, for the same family of pairs (all pairs,
or the pairs within a level of `atvar`): *t* for "none", the studentized
range divided by \\\sqrt{2}\\ for "tukey" (the HSD), *t* at the adjusted
level for "bonferroni" and "sidak", and the Scheffe and multivariate *t*
values. So a difference is beyond its LSD exactly when its adjusted
p-value is below `1 - conf_level`. The step-wise methods ("holm",
"hochberg", "hommel", "BH", "BY", "fdr") have no critical value for all
pairs: their LSDs are not adjusted and a note with the LSDs says so.
(Before 2.0 only "bonferroni" adjusted the LSDs, with all the pairs as
family also with `atvar`.)

*Many means.* The `pairs` table (every difference, SE, df, p-value,
adjusted p-value and limits) is made whenever comparisons are asked for,
and otherwise for up to 100 means. With more means (e.g. several hundred
lines of a breeding trial) and no comparison asked for, the means, their
SEs and the SED and LSD summaries (maximum, minimum, average) are
computed from the covariance of the means, without a row per pair (300
means: about a second), and `pairs` is `NULL`. No letter groups are made
for more than 100 means; `options(predictmeans.max_means = )` changes
the limit of 100.

## Averaging over the other factors

A mean of `modelterm` averages the cells of the other factors of the
model with these weights (the definitions of emmeans; computed by
[`Kmatrix`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)):

|  |  |
|----|----|
| `"equal"` | equal weights (the default) |
| `"proportional"` | the frequencies of those cells in the data, the same for every mean, as SAS `LSMEANS / OM` |
| `"outer"` | products of each factor's own frequencies |
| `"cells"` | each mean weights the cells by their own frequencies |
| `"flat"` | equal weights over the non-empty cells |
| `"rows"` | the average over the data rows, each with its own other factors and covariates (G-computation) |
| your own | a named numeric vector over the levels of one factor averaged over, e.g. `c(L = 2, M = 1, H = 1)`, or a data frame of factor columns and a numeric `weight` |

The frequencies are cases (trials, the case weights of class responses,
or the survey weights of a `svyglm` fit) where a row holds several, else
rows; see
[`Kmatrix`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)
and `settings$weights_by`.

*Empty cells* are combinations of interacting factors without data (not
those absent by design, as for nested factors). With `"equal"`, a mean
that averages over them is the average of its observed cells (as
predictmeans 1.x, and ASReml and Genstat with `PRESENT`), with a warning
naming those means. Two such means average over different cells, so
their difference would also carry the effects of the other factors; a
pair with such a mean is therefore compared on the cells both means have
(column `over` of `pairs`; NA, `over = "none"`, when they have none).
Only factors whose effects the two means share are matched: with
`Sample_date/Farm` in the model, two dates are not matched on farms
(each date has its own farm effects), but two treatments at one date
are. In simulations comparing the averages rejected 8-78% of true null
hypotheses at the 5% level when the other factor had an effect, the
common cells 4-6%.
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
and
[`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
do the same. A cell is a combination of the factors of one interaction
term: factors that do not interact do not make cells together, and a
combination of them without data is estimated by the (additive) model.

*Confounded factors* are two factors that share no term and do not occur
in all combinations: a factor nested in another only in the data, a
spray volume used with one droplet size, each pasture on one farm. They
have no mean over all their combinations; the means then average over
the combinations that exist, with a warning that names the two factors.
Three ways say what is wanted: the nesting in the formula (`G/T`) or the
model without the factor that adds nothing give the same means (equal
weights over the combinations that exist); `weights = "cells"` weights
the combinations by their numbers of observations. See
[`vignette("missing-cells", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/missing-cells.md).

## Degrees of freedom

The default and the other choices of `df_method` for each model class
(another choice is ignored, with a warning):

|  |  |  |
|----|----|----|
| **Model** | **`"auto"`** | **Also available** |
| `lmer`, `lme`, `gls`; REML | `"Kenward-Roger"` | `"KR-expected"`, `"KR-average"`, `"Satterthwaite"`, `"containment"`, `"between-within"` |
| `lmer`, `lme`, `gls`; ML | `"Satterthwaite"` | `"containment"`, `"between-within"` |
| `glmer`, `glmmTMB`, `clmm` | `"inner-outer"` | `"residual"` (not `clmm`); `glmer`: `"containment"`, `"between-within"` |
| `glm`: Poisson, binomial, negative binomial | z tests, `"asymptotic (z)"` | `"residual"` |
| `lm`, `aov`, other `glm`, `gam` | `"residual"` |  |
| `gam`, `bam`, `scam` with random effects (`s(g, bs = "re")`, `"fs"`) | `"Satterthwaite"` | `"residual"` |
| dwreml | `"Kenward-Roger"` | `"KR-average"`, `"Satterthwaite"`, `"residual"` |

`"inner-outer"` is also available for `lmer` and `lme`, `"residual"` for
`gls`. An `aov` with `Error()` has the df of its strata, a
[`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
fit chooses its own (no `df_method`), and so do other classes (see
[`pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)).

- Kenward-Roger:

  With adjusted standard errors (`vcov_adjust`), for any correlation and
  variance structure of `lme` and `gls`. It uses the observed
  information of the variance parameters, as SAS PROC MIXED `DDFM=KR`,
  and stays valid with missing values, where the expected information
  (`"KR-expected"`, as pbkrtest and emmeans) is not: in simulations F
  tests of repeated measures with missing values rejected 6% of true
  hypotheses at the 5% level with the observed information and 8.5% with
  the expected. The two agree in balanced designs. For `gls` fits with
  an unstructured covariance the residual df rejected 16% (24% with
  missing values), Kenward-Roger 4-6%. `"KR-average"` uses the average
  information of the REML iterations of Genstat and ASReml (Gilmour,
  Thompson and Cullis 1995) and gives Genstat's REML df; Genstat's SEDs
  are the unadjusted ones (`vcov_adjust = FALSE`).

- Satterthwaite:

  The covariance of the variance parameters is from the Hessian of the
  REML (or ML) log-likelihood, as SAS and lmerTest. Its F tests are
  liberal when the covariance has several parameters. For ML `lme` and
  `gls` fits predictmeans before 2.0 used nlme's or the residual df
  (`"containment"`): in simulations of ML `gls` fits with an
  unstructured covariance the residual df rejected 6.9% (t) and
  9.3-11.7% (F) of true null hypotheses, Satterthwaite 5.5% and
  6.3-8.8%; fit by REML for Kenward-Roger, which held 5%.

  `gam` fits with random effects: the variances are those of the random
  effects (with their expected REML information), as `"KR-expected"` of
  the same `lmer` model; the smoothing parameters of the other smooths
  are held at their estimates, as in
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
  and for counts and binary data the working weights are taken as known.
  In simulated split plots with 4 blocks the residual df rejected
  9.5-10% of true null hypotheses about whole plots, these df 4.4-5.7%.
  Not for the `gam` part of `gamm()` and `gamm4()`, which does not hold
  the random effects: residual df.

- containment:

  The SAS `DDFM=CONTAIN` df: the smallest rank contribution to \\\[X
  Z\]\\ of the random effects that contain `modelterm`, or the residual
  df when none does; all means and comparisons of the term share that
  df. For `lme` it is nlme's df and for `gls` the residual df, as
  predictmeans 1.x. The unadjusted covariance is used unless
  `vcov_adjust = TRUE` is given.

- between-within:

  The SAS `DDFM=BETWITHIN` df. The subject is the coarsest random-effect
  grouping (`lmer`, `lme`) or the grouping of the correlation structure
  (`gls`); an effect constant within subjects gets the between-subject
  df, and the others the df of their subject-by-effect interaction (for
  example Block x Variety in a split plot); with an unstructured
  covariance (`gls` with `corSymm`) and no random effects every effect
  gets the between-subject df, as in SAS. The unadjusted covariance is
  used unless `vcov_adjust = TRUE` is given.

- inner-outer:

  The df of the level of the random effects at which each effect varies,
  nlme's rule (Pinheiro and Bates 2000), computed from the design and
  extended to crossed random effects; a contrast gets the smallest df of
  the coefficients it uses, and the means of a term the df of the term.
  In simulations of GLMMs it rejected 6-8% of true hypotheses for
  effects that vary between clusters, where the residual df
  (predictmeans 1.x) rejected 8-15%;
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  is the check with few clusters.

  Within clusters the cases count: the trials of aggregated binomial
  data and the case weights of `clmm` (`settings$df_cases`), so
  aggregated data and one row per case get the same df (counting rows
  rejected 0-2.6% in simulations, counting trials 3.7-4.3%). Trials
  assume binomial variation within clusters: with overdispersion the
  model leaves out they were too liberal (9.25%, rows 3.5%). Count rows
  (`options(predictmeans.inner_outer_count = "rows")`, conservative; as
  SAS GLIMMIX DDFM=CONTAIN) or add an observation-level random effect
  (`(1 | obs)`, whose df count rows) when the trials of a row are not
  independent (plants in a pot, animals in a pen) or the fit's Pearson
  test suggests overdispersion; the advice `overdispersion_trials` says
  so for the fit (p \< 0.2).

- asymptotic (z):

  `glm` models with a known dispersion, as emmeans and SAS GLIMMIX. The
  t tests with the residual df of predictmeans 1.x (`"residual"`) were
  conservative in simulations (0.3-4.5% of true null hypotheses rejected
  at the 5% level, z tests 3.6-5.7%).

The Kenward-Roger, Satterthwaite, containment and between-within df are
checked against SAS PROC MIXED.

## Models with strata or smooths

*`aov` with `Error()`* is analysed by strata, as Genstat's ANOVA: each
comparison uses the mean squares of the strata it draws on, with
Satterthwaite's df across strata (`settings$df_method`
`"multistratum"`); standard errors of single means include the block
stratum. With missing values in an orthogonal design (rows whose
response is `NA`, or a few combinations of the design factors absent)
they are estimated as Genstat's ANOVA does (the residual sum of squares
of the lowest stratum made smallest; the residual df reduced) and the
completed design is analysed by strata, with exact standard errors
(Genstat's are those of the complete design); a message says that REML
([`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) with the `Error()`
terms as random effects) uses the information in all strata and is the
better analysis when plots are missing.

*`semireg` fits*: the means include the smooth terms (as
[`semipred`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)),
at the covariates' means or at the values of `covariate` (a named
vector, e.g. `c(construction.date = 1980)`); the result holds only the
`means`, `pairs` and `settings` tables, with any `adj`. `weights`,
`average`, `equivalence_scale` and, for zero-inflated
[`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
fits, `mean_type = "overall"` work as for other models (overall means:
not over empty cells).

- Gaussian fits: t tests with Satterthwaite df for the combination of
  fixed and smooth coefficients (the means include the smooths' random
  effects; SAS gives such df to estimates that involve random effects),
  from the design's variance components and the residual with the
  smoothing parameters held at their estimates (as
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)).

- Pairs that are contrasts of the fixed effects only (the smooths
  cancel) get the Kenward-Roger adjusted SEs and df of the REML mixed
  model, as an `lmer` fit, each such pair whatever the others
  (`vcov_adjust = FALSE`: unadjusted, Satterthwaite;
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) of the result is the
  means' unadjusted covariance;
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  differences of curves, which use the smooths, keep Satterthwaite).

- Generalized fits: the inner-outer df of the design's strata (the GLMM
  default; normal-based without random terms besides the smooths).

- [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  and
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  take the fit or this result: the same rules for any contrast and for
  the joint test.

- A number in `df_method` sets the df of all means and pairs, and
  `equivalence` adds TOST p-values; `vcov`, `permlist`, `exclude`,
  `data`, other `mean_type` and `df_method` values stop with a message
  (they do not apply).

## Back-transformed means

*Which function.* For a response transformed in the model formula
(`log(y)`, `log(y + c)`, `log10(y)`, `log2(y)`, `log1p(y)`, `sqrt(y)`,
`y^p`, `1/y`, `qlogis(y)`, `asin(sqrt(y))`,
[`pm_boxcox`](https://dongwenluo.github.io/predictmeans/reference/pm_boxcox.md)`(y, lambda)`,
`pm_yeojohnson(y, lambda)`) it is the exact inverse, constant included
(`log(y + 2)`: `exp(x) - 2`); for a model with a link (`glm`, `glmer`,
`glmmTMB`) the inverse link. The means then come on both scales:
`estimate` (model scale) and `response` (original scale). A given
`trans` replaces the one found: with a message for a link (before 2.0 it
was silently replaced by the inverse link), with a warning when it is
not the inverse of the formula's transformation (`trans = exp` for
`log(y + 2)`).

*What `response` is.* For a GLM the mean; for a GLMM the response of a
typical cluster (random effects at zero); for a transformed response the
median of the response for one observation (a monotone transformation
keeps the median of the normal model scale; for `log(y)` also the
geometric mean). `bias_adjust = TRUE` gives the mean in the last two
cases. For means averaged over other factors this holds for each cell:
the cells are averaged on the model scale, then back-transformed
(`average = "response"` averages the back-transformed cells).
`settings$back_transform` and
[`summary()`](https://rdrr.io/r/base/summary.html) say which it is.

*Limits* on the response scale are the back-transformed model-scale
limits, clipped to the values the response can take (`sqrt(y)`, a sqrt
link: not below 0); they are NA when the interval lies wholly outside
those values or contains the pole of `1/y`, and `response.std.error` is
NA for a mean outside them. Odd powers (`y^3`, `y^-1` = `1/y`) allow
negative `y`.

## Several responses

`lm` and `aov` fits of `cbind(y1, y2, ...)`, and
[`VGAM::vglm`](https://rdrr.io/pkg/VGAM/man/vglm.html) fits of families
whose fitted mean is a parameter with a linear predictor of its own
(`poissonff`, `binomialff`, `negbinomial`, `uninormal`, `binormal`,
`betaff`, `gamma2`, ...; one or several responses). The responses become
the levels of a factor `trait` of the means. The same holds for dwreml
fits of responses stacked in one column with a factor `trait` in the
fixed terms
(`y ~ trait + trait:A, random = ~ us(trait):Block, residual = ~ id(plot):us(trait)`;
[`cbind()`](https://rdrr.io/r/base/cbind.html) does not work in dwreml
1.0.95).

For a `modelterm` without `trait` (`"A"`) the means are given, and the
pairs, letters, contrasts and joint tests made, for each response;
nothing is averaged over responses. `"trait:A"` compares the responses
too, with their estimated covariance: useful when they are in the same
unit (years, sites or methods).

For `lm` the tests are exact t tests with the residual df for one
response and for the same contrast between two of them (as
`lm(y1 - y2 ~ ...)`), with Satterthwaite df otherwise.
[`pm_joint`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
of one contrast over several responses is Hotelling's \\T^2\\ (exact);
for several contrasts over several responses use the multivariate tests
of `anova(fit)`. `vglm` fits have z tests, dwreml fits their
Kenward-Roger df for every comparison. The other functions
([`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md),
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
[`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
...) take `lm` fits of one response and no `vglm` fits; those that
handle dwreml fits also take stacked responses, except
[`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md).

## Class probabilities

*One latent scale*: cumulative link models
([`MASS::polr`](https://rdrr.io/pkg/MASS/man/polr.html),
[`ordinal::clm`](https://rdrr.io/pkg/ordinal/man/clm.html),
[`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html) with the
random effects at 0, a typical subject), `glmmTMB` with its `ordinal()`
family (as `clmm`) and
[`VGAM::vglm`](https://rdrr.io/pkg/VGAM/man/vglm.html) with
`cumulative`, `propodds`, `acat`, `cratio` or `sratio` and
`parallel = TRUE`. The means are on the latent scale, \\x'\beta\\ minus
the mean cut point (emmeans' `mode = "latent"`). A difference (logit
link) is the log odds ratio of a higher class, \\\log\[P(Y \> j)/P(Y \le
j)\]\\, the same at every cut point \\j\\; for acat the differences are
adjacent-category log odds ratios, for cratio and sratio
continuation-ratio ones, always oriented so that a positive difference
means higher classes. All tests are on this scale (z tests). `"prob"`
adds `probs`, the probability of each class at each mean, and
`"mean_class"` the expected class \\\sum_j j P(Y = j)\\ (classes taken
as equally spaced), each with delta-method SEs and limits (on the logit
scale, so they stay within 0 to 1 and 1 to J). For a mean over other
factors, the probabilities of each cell are averaged over the cells with
the means' weights (as emmeans' `mode = "prob"` and `"mean.class"`); the
latent means themselves are averaged on the latent scale. `trans`,
`sigma` and `vcov` are not available for these models; `bias_adjust`
only for `clmm` class probabilities (population averages) and `permlist`
only for `clmm`, from
[`bootmodels`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
(bootstrap p-values of the latent pairs). vglm SEs use VGAM's expected
information, clm's the observed one, so they differ slightly for the
same model. With one random term
[`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html) can fit
`link = "cloglog"` as `"loglog"` and the other way round (seen in
ordinal 2026.7.26): the results are those of the link it fitted, and the
advice `clmm_link_swapped` says so.

*One linear predictor per class*:
[`nnet::multinom`](https://rdrr.io/pkg/nnet/man/multinom.html),
[`VGAM::vglm`](https://rdrr.io/pkg/VGAM/man/vglm.html) with
`multinomial`, ordinal vglm families whose slopes are not parallel
(`parallel = FALSE`, or partly) and
[`ordinal::clm`](https://rdrr.io/pkg/ordinal/man/clm.html) with nominal
or scale effects (`nominal = `, `scale = `). Each mean is a vector: the
class (or predictor) becomes a factor of the means, named after the
response (`"predictor"` for `"link"`), and the pairs are within each
class (an `atvar`; pairs of two classes are left out).

- `"prob"` (their default):

  The probability of each class on the logit scale, back-transformed in
  `response` with limits inside 0 to 1; pairs are log odds ratios of
  that class against all the others (as a binomial glm: with two classes
  the results are the same; not the baseline-category odds ratios of the
  model's coefficients). For the differences of the probabilities see
  the pairs' `response` columns (profile limits).

- `"prob_diff"`:

  Probabilities and their differences on the probability scale (as
  emmeans' `mode = "prob"`; for two means the differences sum to 0 over
  the classes), with Wald tests and limits.

- `"link"`:

  The model's linear predictors (for multinomial fits, log odds against
  the reference class); not with scale effects, whose predictors are not
  linear in the coefficients.

- `"mean_class"`:

  Ordinal families only: \\\sum_j j P(Y = j)\\.

Probabilities are averaged over the other factors of the model on the
probability scale (as emmeans), SEs by the delta method, z tests. Other
functions
([`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
[`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
[`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md),
...) stop for these fits.

## Zero inflation

For a `glmmTMB` fit with zero inflation (`ziformula`) the means are by
default those of the conditional (count) part, \\\mu\\, as `emmeans` and
`predict(type = "conditional")` give, not the overall mean \\(1 -
\pi)\mu\\ (\\\pi\\ the probability of an extra zero); ratios are of
these means, and equal the ratios of overall means only when \\\pi\\ is
the same. A message says so and `settings$component` is `"conditional"`.
The two can order treatments differently when \\\pi\\ differs between
them.

`mean_type = "overall"` gives the overall means, with SEs from the joint
covariance of the conditional and zero-inflation coefficients (delta
method), averaged over the cells of the grid as `average = "response"`
does; `estimate` is their log and the pairs are their ratios. Equal to
glmmTMB's `predict(type = "response")` and to emmeans with
`component = "response"`. For log-link count families (poisson, nbinom1,
nbinom2, ...).

Also for `mgcv::gam(family = ziplss())` (a hurdle Poisson): `"overall"`
is the mean of the response \\p\lambda/(1 - e^{-\lambda})\\ from both
linear predictors, as `predict(type = "response")`, with delta-method
SEs; `"conditional"` the first predictor (the log Poisson parameter).
For `twlss` and `gammals` fits the means are always of the response (exp
of the first predictor).

## Covariates aliased with a factor

A covariate that takes one value within each level of a factor (a site
mean, a block-level measurement) is aliased with that factor: in
`lm(ht ~ site + sitemean * seedlot)` the coefficient of `sitemean` is
NA. A mean over sites is then estimable only if each site keeps its own
value of the covariate; at a single value, such as the overall mean, the
"means" depend on the coding of the factors (which level is the
reference) and are not estimates. predictmeans finds such covariates and
uses each level's own value, with a message. predictmeans 1.x, and
Genstat `PREDICT` after the covariate is dropped as aliased, used the
overall mean; SAS `LSMEANS` reports such means as non-estimable. For a
seedlot measured at every site the equal-weight mean is then its raw
mean; for one with missing sites, `weights = "equal"` extrapolates its
regression line to the missing sites and `weights = "cells"` averages
over the sites it was measured at. See
[`DataExam5.2`](https://dongwenluo.github.io/predictmeans/reference/DataExam5.2.md).

## References

Hothorn, T., Bretz, F. and Westfall, P. (2008), *Simultaneous inference
in general parametric models*, Biometrical Journal, 50(3), 346–363.

Venzon, D. J. and Moolgavkar, S. H. (1988), *A method for computing
profile-likelihood-based confidence intervals*, Applied Statistics,
37(1), 87-94.

Gilmour, A. R., Thompson, R. and Cullis, B. R. (1995), *Average
information REML: an efficient algorithm for variance parameter
estimation in linear mixed models*, Biometrics, 51(4), 1440-1450.

Welham, S., Cullis, B., Gogel, B., Gilmour, A., & Thompson, R. (2004),
*Prediction in linear mixed models*, Australian and New Zealand Journal
of Statistics, 46(3), 325-347.

Cave, V. (2022), *Confidence tricks: the 83.4% confidence interval for
comparing means*, VSNi blog,
<https://vsni.co.uk/confidence-tricks-the-83-4-confidence-interval-for-comparing-means/>.

Maghsoodloo, S. and Huang, C.-Y. (2010), *Comparing the overlapping of
two independent confidence intervals with a single confidence interval
for two normal population parameters*, Journal of Statistical Planning
and Inference, 140(11), 3295-3305.

Goldstein, H. and Healy, M. J. R. (1995), *The graphical presentation of
a collection of means*, Journal of the Royal Statistical Society A,
158(1), 175-177.

Austin, P. C. and Hux, J. E. (2002), *A brief note on overlapping
confidence intervals*, Journal of Vascular Surgery, 36(1), 194-195.

Afshartous, D. and Preston, R. A. (2010), *Confidence intervals for
dependent data: equating non-overlap with statistical significance*,
Computational Statistics and Data Analysis, 54(10), 2296-2305.

## See also

[`autoplot.predictmeans`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md),
[`tidy.predictmeans`](https://dongwenluo.github.io/predictmeans/reference/tidy.predictmeans.md),
[`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md),
[`pm_check`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md),
[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
[`pm_joint`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
[`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)

## Author

Dongwen Luo, Siva Ganesh, John Koolaard and James Curran

## Examples

``` r
  library(predictmeans)
  Oats$nitro <- factor(Oats$nitro)
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data=Oats)
  ## The results as tables (columns described under Value)
  pm <- predictmeans(fm, "nitro")
  summary(pm)
#> Predicted means for 'nitro' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> Each mean: averaged over Variety with equal weights.
#> 
#>  nitro estimate std.error    df conf.low conf.high
#>      0    79.39     7.175 6.792    62.32     96.46
#>    0.2    98.89     7.175 6.792    81.82    115.96
#>    0.4   114.22     7.175 6.792    97.15    131.29
#>    0.6   123.39     7.175 6.792   106.32    140.46
#> 
#> SED: 4.436 (equal for all pairs)
#> LSD (5%): 8.934 (equal for all pairs)
#> No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the 6 pairs.
  pm$means
#>   nitro  estimate std.error       df  conf.low conf.high comparison.low
#> 1     0  79.38889  7.174754 6.791824  62.31730  96.46047       74.92186
#> 2   0.2  98.88889  7.174754 6.791824  81.81730 115.96047       94.42186
#> 3   0.4 114.22222  7.174754 6.791824  97.15064 131.29381      109.75519
#> 4   0.6 123.38889  7.174754 6.791824 106.31730 140.46047      118.92186
#>   comparison.high  n estimable
#> 1        83.85592 18      TRUE
#> 2       103.35592 18      TRUE
#> 3       118.68925 18      TRUE
#> 4       127.85592 18      TRUE
  pm$pairs
#>    contrast level1 level2   estimate std.error       df  conf.low   conf.high
#> 1   0 - 0.2      0    0.2 -19.500000  4.435752 45.00014 -28.43406 -10.5659375
#> 2   0 - 0.4      0    0.4 -34.833333  4.435752 45.00014 -43.76740 -25.8992708
#> 3 0.2 - 0.4    0.2    0.4 -15.333333  4.435752 45.00014 -24.26740  -6.3992708
#> 4   0 - 0.6      0    0.6 -44.000000  4.435752 45.00014 -52.93406 -35.0659375
#> 5 0.2 - 0.6    0.2    0.6 -24.500000  4.435752 45.00014 -33.43406 -15.5659375
#> 6 0.4 - 0.6    0.4    0.6  -9.166667  4.435752 45.00014 -18.10073  -0.2326042
#>   statistic      p.value        p.adj      lsd p.method
#> 1 -4.396098 6.656699e-05 6.656699e-05 8.934062        t
#> 2 -7.852859 5.648849e-10 5.648849e-10 8.934062        t
#> 3 -3.456761 1.205045e-03 1.205045e-03 8.934062        t
#> 4 -9.919400 6.696622e-13 6.696622e-13 8.934062        t
#> 5 -5.523302 1.583303e-06 1.583303e-06 8.934062        t
#> 6 -2.066542 4.456070e-02 4.456070e-02 8.934062        t
  pm$settings
#> $modelterm
#> [1] "nitro"
#> 
#> $level
#> [1] 0.05
#> 
#> $adjust
#> [1] "none"
#> 
#> $compare
#> [1] FALSE
#> 
#> $letter_ci
#> [1] FALSE
#> 
#> $atvar
#> NULL
#> 
#> $df_method
#> [1] "Kenward-Roger"
#> 
#> $df_cases
#> [1] NA
#> 
#> $vcov_adjust
#> [1] TRUE
#> 
#> $vcov
#> [1] "model"
#> 
#> $source
#> [1] "model"
#> 
#> $equivalence
#> NULL
#> 
#> $comparison
#> $comparison$mult
#> [1] 0.6226041
#> 
#> $comparison$conf_level
#> [1] 0.4461306
#> 
#> $comparison$level
#> [1] 0.05
#> 
#> $comparison$adjust
#> [1] "none"
#> 
#> $comparison$adjusted
#> [1] FALSE
#> 
#> $comparison$pairs
#> [1] 6
#> 
#> $comparison$disagree
#> [1] 0
#> 
#> $comparison$exact
#> [1] TRUE
#> 
#> $comparison$range
#> [1] 0.6226041 0.6226041
#> 
#> $comparison$left_out
#> character(0)
#> 
#> 
#> $back_transform
#> NULL
#> 
#> $response
#> $response$expr
#> [1] "yield"
#> 
#> $response$name
#> [1] "yield"
#> 
#> $response$scale
#> [1] "identity"
#> 
#> $response$link
#> NULL
#> 
#> $response$family
#> [1] "gaussian"
#> 
#> $response$back
#> [1] NA
#> 
#> 
#> $bias_adjust
#> [1] NA
#> 
#> $singular
#> [1] FALSE
#> 
#> $average
#> [1] "link"
#> 
#> $weights
#> [1] "equal"
#> 
#> $weights_by
#> [1] NA
#> 
#> $cov_reduce
#> [1] "mean"
#> 
#> $nperm
#> [1] NA
#> 
#> $covariates
#> NULL
#> 
#> $component
#> [1] NA
#> 
#> $model_class
#> [1] "lmerMod"
#> 
#> $version
#> [1] "2.0.2.9000"
#> 
#> $estimand
#> [1] "Each mean: averaged over Variety with equal weights."
#> 
  ## Means within each variety, Tukey-adjusted pairs; plots from the result
  predictout <- predictmeans(fm, "nitro:Variety", atvar="Variety", adj="tukey")
  summary(predictout)
#> Predicted means for 'nitro:Variety' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>      Variety nitro estimate std.error    df conf.low conf.high group
#>  Golden Rain     0    80.00     9.107 16.08    60.70      99.3   a  
#>  Golden Rain   0.2    98.50     9.107 16.08    79.20     117.8   ab 
#>  Golden Rain   0.4   114.67     9.107 16.08    95.37     134.0    bc
#>  Golden Rain   0.6   124.83     9.107 16.08   105.53     144.1     c
#>   Marvellous     0    86.67     9.107 16.08    67.37     106.0   a  
#>   Marvellous   0.2   108.50     9.107 16.08    89.20     127.8    b 
#>   Marvellous   0.4   117.17     9.107 16.08    97.87     136.5    b 
#>   Marvellous   0.6   126.83     9.107 16.08   107.53     146.1    b 
#>      Victory     0    71.50     9.107 16.08    52.20      90.8   a  
#>      Victory   0.2    89.67     9.107 16.08    70.37     109.0   a  
#>      Victory   0.4   110.83     9.107 16.08    91.54     130.1    b 
#>      Victory   0.6   118.50     9.107 16.08    99.20     137.8    b 
#> 
#> 18 pairwise comparisons within each level of Variety; 10 with adjusted p < 0.05.
#>           by  contrast estimate std.error df adj.conf.low adj.conf.high
#>  Golden Rain   0 - 0.2  -18.500     7.683 45       -39.00        1.9958
#>  Golden Rain   0 - 0.4  -34.667     7.683 45       -55.16      -14.1709
#>  Golden Rain   0 - 0.6  -44.833     7.683 45       -65.33      -24.3375
#>  Golden Rain 0.2 - 0.4  -16.167     7.683 45       -36.66        4.3291
#>  Golden Rain 0.2 - 0.6  -26.333     7.683 45       -46.83       -5.8375
#>  Golden Rain 0.4 - 0.6  -10.167     7.683 45       -30.66       10.3291
#>   Marvellous   0 - 0.2  -21.833     7.683 45       -42.33       -1.3375
#>   Marvellous   0 - 0.4  -30.500     7.683 45       -51.00      -10.0042
#>   Marvellous   0 - 0.6  -40.167     7.683 45       -60.66      -19.6709
#>   Marvellous 0.2 - 0.4   -8.667     7.683 45       -29.16       11.8291
#>   Marvellous 0.2 - 0.6  -18.333     7.683 45       -38.83        2.1625
#>   Marvellous 0.4 - 0.6   -9.667     7.683 45       -30.16       10.8291
#>      Victory   0 - 0.2  -18.167     7.683 45       -38.66        2.3291
#>      Victory   0 - 0.4  -39.333     7.683 45       -59.83      -18.8375
#>      Victory   0 - 0.6  -47.000     7.683 45       -67.50      -26.5042
#>      Victory 0.2 - 0.4  -21.167     7.683 45       -41.66       -0.6709
#>      Victory 0.2 - 0.6  -28.833     7.683 45       -49.33       -8.3375
#>      Victory 0.4 - 0.6   -7.667     7.683 45       -28.16       12.8291
#>  statistic   p.value    p.adj
#>    -2.4079    0.0202  0.09004
#>    -4.5122   < 1e-04  0.00026
#>    -5.8354   < 1e-04  < 1e-04
#>    -2.1042   0.04098   0.1673
#>    -3.4275  0.001313 0.006939
#>    -1.3233    0.1924   0.5533
#>    -2.8418  0.006719  0.03281
#>    -3.9698 0.0002562 0.001416
#>    -5.2280   < 1e-04  < 1e-04
#>    -1.1280    0.2653   0.6744
#>    -2.3862   0.02129  0.09436
#>    -1.2582    0.2148   0.5938
#>    -2.3645   0.02243  0.09884
#>    -5.1196   < 1e-04  < 1e-04
#>    -6.1174   < 1e-04  < 1e-04
#>    -2.7550  0.008441  0.04058
#>    -3.7529 0.0004985 0.002714
#>    -0.9979    0.3237   0.7514
#> 
#> SED: 7.683 (equal for all pairs)
#> LSD (5%, tukey): 20.5 (equal for all pairs)
#> p-values: t tests, adjusted by 'tukey'.
#> Means sharing a letter: no difference detected at the 5% level within each level of Variety (not evidence that they are equal).
  names(predictout)
#>  [1] "Predicted Means"                                         
#>  [2] "Standard Error of Means"                                 
#>  [3] "Standard Error of Differences"                           
#>  [4] "LSD"                                                     
#>  [5] "Pairwise comparison p-value (adjusted by 'tukey' method)"
#>  [6] "Golden Rain"                                             
#>  [7] "Marvellous"                                              
#>  [8] "Victory"                                                 
#>  [9] "mean_table"                                              
#> [10] "p_valueMatrix"                                           
#> [11] "means"                                                   
#> [12] "pairs"                                                   
#> [13] "settings"                                                
  ggplot2::autoplot(predictout)                   # means, one LSD bar per variety

  ggplot2::autoplot(predictout, type = "bar")

  ## lme fits work the same way
  fl <- lme(yield ~ nitro*Variety, random=~1|Block/Variety, data=Oats)
  predictmeans(fl, "nitro", adj="BH")$pairs
#>    contrast level1 level2   estimate std.error       df  conf.low   conf.high
#> 1   0 - 0.2      0    0.2 -19.500000  4.435758 44.99995 -28.43407 -10.5659250
#> 2   0 - 0.4      0    0.4 -34.833333  4.435758 44.99995 -43.76741 -25.8992584
#> 3 0.2 - 0.4    0.2    0.4 -15.333333  4.435758 44.99995 -24.26741  -6.3992584
#> 4   0 - 0.6      0    0.6 -44.000000  4.435758 44.99995 -52.93407 -35.0659250
#> 5 0.2 - 0.6    0.2    0.6 -24.500000  4.435758 44.99995 -33.43407 -15.5659250
#> 6 0.4 - 0.6    0.4    0.6  -9.166667  4.435758 44.99995 -18.10074  -0.2325917
#>   statistic      p.value        p.adj      lsd p.method
#> 1 -4.396092 6.656859e-05 9.985289e-05 8.934075        t
#> 2 -7.852848 5.649197e-10 1.694759e-09 8.934075        t
#> 3 -3.456756 1.205064e-03 1.446077e-03 8.934075        t
#> 4 -9.919388 6.697195e-13 4.018317e-12 8.934075        t
#> 5 -5.523295 1.583360e-06 3.166719e-06 8.934075        t
#> 6 -2.066539 4.456099e-02 4.456099e-02 8.934075        t
```
