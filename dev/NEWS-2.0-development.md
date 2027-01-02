# predictmeans 2.0.0 development log

## In short

predictmeans 2.0 keeps the 1.x functions and printed output, and changes
defaults where simulations or the literature showed a more reliable method.
Plots are drawn from results with `autoplot()` or `plot()`, and
lmerTest is no longer needed (`anova()` of `lmer` fits has F tests with
Kenward-Roger df from the package's own code).
Results checked against SAS PROC MIXED, Genstat and emmeans are in the tests.

* **`covariatemeans()` and `semipred()` plots come from `autoplot()`**
  (`?autoplot.pm_curves`, new `R/autoplot-curves.R`), built from the result
  tables and the data rows kept in `attr(x, "plot_data")`: `type = "lines"`,
  `"surface"`, `"3d"` (one plotly widget, a scene per level, instead of a list),
  `"difference"`; `group`/`panel` for any number of factors (two panel factors:
  a grid); `scale`, `data`, `jitter`, `interval`, `title`, `style`. The 1.x look is
  kept. `plot = TRUE` prints it, `$plt` holds it, and `plot_args` (superseded)
  maps to these arguments. Numbers unchanged (tables compared with tolerance 0).
  The curve and surface plots map `y` (and `z`) in each layer, not for the
  whole plot, so layers with other data can be added (e.g.
  `+ geom_rug(data = mydata)`, which only has the covariate).
* `covariatemeans()$pltdf` is now `$pred_df`, as in `semipred()`; `x$pltdf` and
  `x[["pltdf"]]` still give it (a message once per session). With `as_is = TRUE`
  `pred_df` no longer has the helper columns `min_value`, `max_value`.
* `semipred(sm_term = )` accepts a term as written (`"s(pressure, by = QB)"`),
  a smooth as labelled (`"s(pressure):QB200"`) or a covariate (`"pressure"`)
  besides block names; an unknown name lists the choices. New advice
  `smooth_other_covariate` when a smooth in the prediction does not involve
  `covariate` (it adds a constant). `settings$sm_term` records the blocks.
* Fixed: `covariatemeans()` with four or more factors (no plot was possible,
  the call stopped); `plotord` check (`unique()` in `if`); `as_is` rows chosen by
  position, not by row name; two covariates need a matrix `at` (clear error).
  `semipred()` with three or more factors drew no plot; the 2-D `contr` flag of a
  generalized fit now also checks `deriv == 0` (as the 1-D one). The joint F test of `covariatemeans(contr = )` is not added to
  `semipred()`: Wald tests of penalised smooth coefficients are not reliable
  (as `?semipred` says).
* Tests: `R2_model()` reproduces Table 2 of Piepho (2023) (normal, Poisson with
  `over_disp = TRUE`, binary) to the published two decimals (`test-r2-model.R`).
* `semipred(contr = )` reports whether the two curves differ anywhere along the
  covariate: a max-|t| test (`settings$test`, printed and in the plot subtitle),
  simulated from the covariance of the fixed and smooth coefficients; its p-value
  is the smallest level at which the simultaneous band leaves out zero. A Wald F
  test of the shrunken smooth coefficients is not used (it would not have an F
  distribution). In 200 simulated data sets with equal curves it rejected 3.0%
  at the 5% level.
* `semipred()` back-transforms its curves with the same rule as
  `covariatemeans()`: `trans`, else the inverse link, else the inverse of a
  response transformed in the formula (`log(y)` now gives curves on the y scale;
  before it stayed on the log scale unless `trans` was given). New arguments
  `bias_adjust` and `sigma` give the mean of the response; the smooths' own
  random effects are not counted as variation to average over. Results of
  existing calls are unchanged (checked at tolerance 0).
* `CookD()` draws its plot with ggplot2, as `residplot()`; the distances it
  returns are unchanged.
* `autoplot()` of `covariatemeans()` / `semipred()` results uses the plot
  settings of the call (`plot_args`, kept in `attr(x, "plot_args")`) as its
  defaults: `trellis = FALSE` and `ci = FALSE` were ignored. One legend for the
  curves, bands and data, complete and in the data's level order (with many
  groups the colours repeated and the keys were split over two legends);
  distinct hues past 8 groups, a compact legend past 12, no legend when each
  panel is one group; axis labels that would overlap are dropped.
* `semireg()` / `semireg_tmb()` fits print a short account: the formula as
  written, a table of the smooth terms (smooth, random-effect term, covariate,
  basis, basis dimension, smoothing variance, straight line or not) with how to
  pass them to `semipred(sm_term = )`, the fixed effects, the other variance
  components and advice. `summary()` adds the summary of the mixed model
  (`$model`); `tidy(fit)` gives the smooth table, `tidy(fit, "fixed")` the fixed
  effects. `coef()`, `fixef()`, `vcov()`, `fitted()`, `residuals()`, `logLik()`,
  `AIC()`, `nobs()`, `family()`, `VarCorr()`, `ranef()` and `formula()` work on the
  fit. The fit keeps its `call`.
* Difference plots of `covariatemeans()` and `semipred()` (`contr`, `deriv`)
  again mark where the band leaves out 0 (or 1): on the log axis of ratio and
  odds-ratio plots the marks were dropped (y = -Inf). They are now a rug along
  the x axis.
* `residplot()`: `gam` fits show fitted vs observed as the fourth plot instead
  of Cook's distances (only approximate for a penalized fit).
* `residplot()`: the fitted-vs-observed plot takes the response from `pm_data()`
  (rows used in the fit) and labels its axis with the response as modelled
  (`log(yield + 1)`, `Observed proportion of incidence`) instead of "Observed
  values"; a two-level factor response of glmmTMB now gets the calibration plot
  (was "response not available"); points are labelled with their row of the data for every model class (before, lme, gam and glmmTMB count models renumbered the rows when rows with missing values were dropped).
* `permmodels()` says when it does not use the `test_statistic` asked for
  (`method = "raw"`: gls/lme use Chisq, Type I uses F, glm LR/Wald/F;
  Freedman-Lane permutes F or t). Before, it was replaced silently.
* **Documentation reviewed** (2026-11-23): help pages, vignettes, README and
  DESCRIPTION checked against the 2.0 API (snake_case arguments, `autoplot()`,
  `pairwise`); each page states its defaults, df method and scale, links to
  `advice()`; `?predictmeans-package`, README and `vignette("predictmeans")`
  say what the package aims for and which tests check it against SAS, Genstat,
  pbkrtest, nlme and emmeans; `vignette("sas")` lists every reference run.
* **Degrees of freedom** are chosen by the model in one place (`df_method =
  "auto"`): Kenward-Roger with adjusted SEs for REML `lmer`, `lme` and `gls`
  (observed information, as SAS `DDFM=KR`); Satterthwaite for ML fits; the df
  of the grouping level for GLMMs; z tests for Poisson, binomial and negative
  binomial `glm`. Options: `"Satterthwaite"`, `"containment"`,
  `"between-within"`, `"KR-expected"` (pbkrtest, emmeans), `"KR-average"`
  (Genstat), `"residual"` (1.x). `vcov_adjust = FALSE` gives 1.x SEs.
* **Stable result tables**: `means`, `pairs` and `settings` with fixed column
  names (`tidy()`, `as.data.frame()`, `autoplot()`), including adjusted
  confidence limits that agree with the adjusted p-values.
* **Empty cells**: means keep the 1.x average of the observed cells, with a
  warning naming them; their comparisons use the cells both means have.
* **`aov()` with `Error()`** is analysed by strata, as Genstat (missing
  values estimated as Genstat's ANOVA does), not refitted as `lmer`.
* **Type III tests** do not depend on the model's contrasts (as SAS Type 3).
* **Permutation tests**: Freedman-Lane by default, also for mixed models,
  GLMs and GLMMs; permutation confidence limits, Tukey and Westfall-Young
  adjustments, robust (HC3) statistics.
* **Model checking**: `pm_check()` and a ggplot2 `residplot()` for every
  model class (`vignette("checking")`).
* More adjustments (`"sidak"`, `"scheffe"`, `"mvt"`), contrast families,
  joint tests, slopes, equivalence tests, robust covariances (`vcov =`),
  response-scale means with bias adjustment, and an adapter for new model
  classes (`?pm_coef`).

## Changes that affect results or scripts

* **`se_ranef()` rewritten** (2026-11-23): a data frame (class `pm_ranef`; `group`, `level`, `term`,
  `estimate` (BLUP), `std.error`, `conf.low`, `conf.high`) with `print()`, `tidy()`, `as.data.frame()`; `as.list()`
  gives the 1.x list of SE matrices. New default `type = "prediction"`: the prediction error SE
  sqrt(Var(u_hat - u)) from the inverse of the mixed model equations (SAS "Std Err Pred"), larger than 1.x's
  (Oats `(1|Block/Variety)`: Block 8.34 vs 6.37, Block:Variety 7.78 vs 7.17); `type = "conditional"` gives the 1.x
  numbers (lme4 condVar). Now also `lme` (any correlation/variance structure) and `semireg` fits; gls/lm/aov stop
  clearly. `predict = TRUE` adds fixed part + BLUP with its SE (and the response scale for GLMMs). One joint
  covariance for all classes: `pm_ranef_cov()` (`R/ranef-cov.R`). Advice `variance_at_zero`, `few_re_levels`,
  new `ranef_conditional_fixed`. Tests `test-se-ranef.R`; SAS run to do: `dev/sas/se-ranef.sas`.

* **`lsd_varies` advice only when it matters** (2026-11-23): it now appears only
  when the average LSD (the printed one and the plot's bar) would judge at least
  one pair differently from that pair's own test, and says how many ("2 of 66
  pairs ..."); unequal LSDs alone no longer trigger it.

* **Results keep the observations, not the model** (2026-11-23): for
  `autoplot(data = TRUE)` a result keeps `attr(x, "plot_data")`, the factors of
  `modelterm` and the response (`.y`, and `.y_orig` when it is transformed), not
  the fitted model as before. A saved result is about the size of the means
  plus the data (Oats lmer: 5 kB, was 97 kB with the model; the model is
  92 kB). Without it, `autoplot(x, data = df)` takes the data.

* **Argument names are snake_case** (2026-11-23, step 6 of the predictmeans()
  review): `conf.level` is `conf_level` (predictmeans, contrastmeans,
  covariatemeans, pm_slopes, semipred, permstats, PMplot, varcomp),
  `letterCI` is `letter_ci`, `as.is` is `as_is` (covariatemeans),
  `test.statistic` is `test_statistic` (permmodels), `max.degree` is
  `max_degree` (contrast_family, which now checks its arguments) and
  `drop.unused.levels` is `drop_unused_levels` (semireg). The dotted names stop
  with the new spelling and the value given. Result columns keep the broom
  names (`conf.low`, `std.error`, `p.value`); arguments passed on to other
  packages keep theirs (`na.action`, `REML`).
* Fixed in this review: the back-transformed columns of `mean_table` (joined
  by level since step 1) failed when the back-transformed table lacks a factor
  column (a GLMM with a treatment constant within clusters); and a `gam` fitted
  inside a function found a data set of the same name in the global
  environment (mgcv records the global environment), so `pm_data()` and
  `CookD()` read the wrong rows.

* **`pairwise` only sets what is printed; one LSD only when all are equal**
  (2026-11-23, step 5 of the predictmeans() review). Comparisons are asked
  for by `adj`, `atvar`, `permlist`, `letterCI` or `pairwise = TRUE`; then the
  `pairs` table is made and adjusted whatever the number of means.
  `pairwise` now defaults to `NULL`: the p-value matrices and letters are
  printed when comparisons are asked for (as before); `pairwise = FALSE` hides
  them without changing any result (before, `adj` or `atvar` turned it back
  on). The 1.x "Pairwise LSDs" matrix is no longer printed (each pair's LSD is
  `pairs$lsd`; the LSD summary goes with the p-values). The LSD summary has
  attribute `"equal"`: when all LSDs compared are equal, `summary()` prints one
  value "(equal for all pairs)"; when they differ, the note of `LSD` says no
  single LSD tests every pair, `summary()` prints the range, and new advice
  `lsd_varies` (only when comparisons were asked for) says to use each pair's
  p-value or LSD. Tests: `test-pairwise.R`; snapshot `tidy` accepted.
* **`autoplot(scales = "free_y")`** (2026-11-23): each panel its own y range,
  with its LSD bar from its own lowest point; the caption says to read each bar
  within its panel. `"fixed"` (default) keeps one bar position for all panels.

* **`predictmeans()` draws no plots: `plot` and `plot_args` removed**
  (2026-11-23, step 4 of the predictmeans() review). Plots come from the
  result: `autoplot(pm)` or `plot(pm)` (`type = "means"`, `"bar"`, `"ci"`,
  `"pvalue"`). `plot = TRUE`, `plot = c(...)`, `plot_args` and the 1.x names
  (`mplot`, `plotord`, `plottitle`, `basesz`, ...) stop with the `autoplot()`
  call that replaces them; `plot = FALSE` is still accepted (it asked for
  nothing), and `options(predictmeans.plot)` no longer affects
  `predictmeans()` (it still does `covariatemeans()` and `semipred()`). The
  result has no `predictmeansPlot` and `predictmeansBarPlot` slots;
  `p_valueMatrix` stays (data, read by `PMplot()`). `pm_make_plots()` (about
  370 lines) is removed; `pm_plot_args()` moved to `R/plot-style.R` for
  `covariatemeans()` and `semipred()`. Vignettes (`predictmeans`,
  `migrating`, the overview and tree-improvement articles) use `autoplot()`.
  Tests: `test-plot-args.R`, `test-stages.R` and others updated.

* **`autoplot()` draws every plot of predictmeans(); `plot()` method**
  (2026-11-22, step 3 of the predictmeans() review). Types: `"means"` (points
  and lines, `lines = FALSE` for dots), `"bar"`, `"ci"` (each mean with its
  confidence limits, horizontally: the 1.x "back" plot, on the response scale
  when the means are back-transformed) and `"pvalue"`. `interval = "lsd"` (the
  new default) draws one average LSD bar beside the means of each panel, as
  1.x `lsd_bar`; it is the LSD that goes with the p-values (adjusted with
  `adj`), and with `atvar` each panel is a level of `atvar` with the LSD of
  the pairs compared within it (two `atvar` factors: a grid). The caption gives
  the range when the LSDs differ. `interval = "sed"` draws the average SED;
  `"ci"`, `"comparison"` and `"none"` as before. The half-LSD bars on each mean
  are gone: with equal SEDs they said what one bar says, and they looked like
  confidence limits. `data = TRUE` adds the observations (from `pm_data()`) on
  the scale shown, e.g. `log(y + 1)` on the model scale and `y` on the response
  scale (not on a link scale); `x`, `group`, `panel` place the factors
  (replacing 1.x `plotord`); `scale = "model"/"response"`. `type = "response"`
  is now `type = "ci"` (or `scale = "response"`), with an error saying so.
  `plot(pm)` prints `autoplot(pm)`. Results keep the model as attribute
  `"model"` for `data = TRUE`. The look is that of predictmeans 1.x: the
  LSD/SED bar is blue, labelled, at the lower left of each panel, half a
  category step left of the first level, at the same place in every panel:
  from the lowest point of the plot (the lowest mean, limit or observation;
  0 for bars); one group's means are red points
  joined by black lines, groups have coloured lines with line types; bar
  charts are light blue (groups: shades of blue) with axis lines and no grid,
  legend on top; the "ci" plot has red means and limits and the observations
  as open blue points. Tests: `test-autoplot.R`, helper `pm_layer()`.

* **`pm_data()`: the data of a fit with the response on both scales; plot
  labels and titles say what the means are** (2026-11-22, step 2 of the
  predictmeans() review). `pm_data(model, data, trans)` returns the rows used
  in the fit (subset, missing values) for every class predictmeans handles
  (lm, aov, aovlist, glm, gls, lme, lmer, glmer, glmmTMB, gam, semireg), with
  `.y` (the response as modelled, e.g. `log(y + 1)`; a proportion for
  `cbind()`), `.y_orig` (the original scale: the data's `y`, or the inverse of
  a transformation given as `trans`) and `.weights`, and attribute
  `"response"` (expression, variable, scale, link, what back-transforms the
  means). It stays the adapter generic for new classes (`?pm_coef`); the
  default method used to return NULL. Results have `settings$response`, and
  `autoplot()` labels axes and titles from it (`pm_scale_label()`):
  `log(y + 1)` on the model scale, "Median of y" back-transformed (the mean
  with `bias_adjust`), "Probability of y" for a logit link, "Mean of y,
  typical cluster" for a GLMM, `trans(ly)` for a user's `trans`;
  "back-transformed" appears only when the means are. Before, every plot
  said "Predicted mean" / "Back-transformed mean". Tests: `test-pm-data.R`.

* **`atvar`: checked, two factors, LSDs of the pairs compared, atvar order**
  (2026-11-22, step 1 of the predictmeans() review). `atvar` is checked at
  once: a name not in `modelterm`, or one naming every factor, is an error;
  `"A:B"` works as `c("A", "B")`; `""`/`"NULL"` mean none (the old check
  failed for two names). With `atvar` the printed LSDs (max, min, average)
  are now those of the pairs within its levels, each with its own critical
  value (its df; with `adj` its family's), not of all pairs with the largest
  critical value; attribute `"Within levels of atvar"` of `LSD` gives them per
  level (pairs, SED range, critical value, LSD range). `means`, `coef()`,
  `vcov()` and `pairs` are ordered atvar first (pairs across levels last), as
  `mean_table` was; `meandecr` now sorts within each level of `atvar`. Fixed:
  `mean_table` sorted only by the first `atvar` factor with two of them
  (`eval(parse())` of a vector), and its back-transformed columns were joined
  by row position, so a reordered table had them on the wrong rows. Tests:
  `test-atvar.R`.

* **Advice in outputs: one engine** (2026-11-22, step 1 of the plan "rule
  no. 1, Explained"): `R/advice.R` stores short advice triggered by the fit
  and data as `attr(x, "advice")` (columns id, level, text) and prints it as
  one "Advice:" block; `options(predictmeans.advice = FALSE)` turns printing
  off. No function uses it yet (`test-advice.R`).
* **anova() and pm_check() advice on the engine** (step 2): the advice of
  `anova()` (lmer, semireg) is stored as `attr(, "advice")` with stable ids
  (`anova_unbalanced_typeI`/`II`/`III`, `anova_empty_cells`,
  `anova_covariate_zero`) and printed as an "Advice:" block (`!` caution,
  `i` note) instead of "Note:" lines; `options(predictmeans.advice = FALSE)`
  hides it, `advice = FALSE` drops it. `pm_check()` stores the notes of the
  rows worth a look as advice (`check_<name>`), kept by `summary()`; its
  printout is unchanged.
* **Advice from predictmeans() and contrastmeans()** (step 3): stored as
  `attr(, "advice")` and printed at the end of `print()` and `summary()`
  (`R/advice.R`, thresholds in `pm_advice_limits`). Rules, each triggered
  by the fit and data only: `nonestimable_means`, `empty_cells`,
  `aliased_covariate`, `large_se` (SE over 3 times the median),
  `bias_adjust` (back-transformed means that are a typical cluster's or a
  median, not the mean; mentions 'sigma' when there are random slopes),
  `singular_fit`, `small_df` (df < 5), `many_tests_unadjusted` (6 or more
  requested pairs/contrasts with `adj = "none"`); for contrasts also
  `contrast_common_cells`. `Kmatrix()` returns `level_covariates`.
* **Advice from permmodels()/bootmodels(), R2_model() and varcomp()**
  (step 4): `few_permutations` (fewer than 999 resamples and a p-value at
  the floor or within 2 Monte Carlo SEs of 0.05); `r2_latent_scale`
  (non-gaussian R2 is on the link scale) and `singular_fit` for
  `R2_model()`; `variance_at_zero`, `few_re_levels` (fewer than 5 levels)
  and `variance_test_boundary` (points to `varcomp(test = TRUE)`, lmer,
  glmer and glmmTMB) for `varcomp()`. A `varcomp()` table with advice has
  class `pm_varcomp` so that it prints.
* **Advice from semireg() and semipred()** (step 5): `smooth_linear` (a
  smooth estimated as a straight line, variance 0) and `singular_fit` for
  `semireg()` and `semireg_tmb()` fits, printed by `print()`;
  `extrapolation` (predictions outside the range of the data) and
  `pointwise_regions` (regions of difference read from pointwise limits;
  `band = "simultaneous"` controls the error over the curve) for
  `semipred()`, printed by `print()`.
* **New `advice()` and help page `?advice`** (step 6): `advice(x)` returns
  the advice of a result as a data frame (id, level, text); `?advice` lists
  every id, the functions that give it and when. A test checks that every
  id in the code is on the page.
* **Advice from covariatemeans() and pm_slopes()**: `extrapolation` (lines
  or `at` beyond the data), `pointwise_regions` (`contr` without a
  simultaneous band) and `bias_adjust` for `covariatemeans()`;
  `slopes_equal_by_model` (no covariate x term interaction),
  `slopes_at_value` (curved term or link: slopes depend on `at`),
  `extrapolation`, and the shared `small_df` / `many_tests_unadjusted` /
  `singular_fit` for `pm_slopes()`, printed by `print()`
  (`test-advice-lines.R`).

* **No partial-match warnings from mgcv** (2026-11-22): with
  `options(warnPartialMatchDollar = TRUE)`, `semireg()` with `t2()` and
  `R2_model()` on `gam` fits warned from inside mgcv (`er$value`, `ed$val`).
  `t2()` bases are built with the option off; `R2_model()` takes a gam's
  scale from `model$sig2` (equal to `summary()$dispersion`). Results unchanged.

* **Covariates constant within a factor's levels** (2026-11-22): in a fit
  such as `lm(ht ~ site + sitemean * seedlot)`, where `sitemean` is one value
  per site and so aliased with `site`, every mean from `predictmeans()` was
  `NA` (the covariate was set at its overall mean, which no site has). Each
  grid row now takes its own level's value, with a message; the means equal
  the averages of the fitted values over the cells averaged over. (Version
  1.1.1 set the aliased coefficient to 0, so its means for such fits depended
  on the reference level of the factor and were not estimates.) Checked
  against Williams et al., *Experimental Design and Analysis for Tree
  Improvement*, Table 5.7 (`test-level-covariate.R`). New data set
  `DataExam5.2` (the book's Table 5.2) and a section "Covariates aliased with
  a factor" in `?predictmeans`.

* **Printed `permmodels()` / `bootmodels()` tables** (2026-11-21): model
  p-values below 1e-4 print as `<1e-04` instead of `0` (the stored tables
  still hold the rounded numbers), and the notes give the smallest attainable
  permutation p-value, 1/(nperm + 1) (1/nperm with `exact = TRUE`), so a
  permutation p-value at that floor beside a model p-value near 0 is not read
  as disagreement.
* **`semipred()` / `predictmeans()` on `semireg` fits with `unconditional =
  TRUE`** (2026-11-21): the smoothing-parameter correction is computed once
  per fit and kept in `fit$cache` (`pm_sr_uncond_cached()`), not on every
  call. Fits made before this change have no cache and compute it each time,
  as before. Results are unchanged.
* **`permmodels()` on `lme` fits** no longer warns "partial match of
  'reStruc' to 'reStruct'" (`R/build-variance-matrices.R`).
* **`varcomp(test_method = "bootstrap", ncore = )`** (2026-11-21): on Windows
  the parametric bootstrap ran on one core whatever `ncore` was; it now uses a
  socket cluster, started once for all batches (`pm_perm_mapper()`,
  `R/perm-engine.R`), about twice as fast with 4 cores in a 199-draw example.
  The early-stopping checks are made at the same draws for any `ncore` (a
  fixed batch of 40; before, 10 x `ncore`), so with the per-draw seeds the
  p-values are now identical for every `ncore` and platform (before they
  could differ when the bootstrap stopped early).
* **`permlmer()` with different fixed effects** (2026-11-21): the permuted
  statistic was `logLik(REML = FALSE)` of the REML fits (the ML likelihood at
  the REML estimates), while the table printed the ML likelihood ratio of
  `anova()` (refitted by ML): two statistics (66.43 against 66.33 in the Oats
  example). Both models are now refitted by ML once before permuting, so the
  null model that generates the permuted data, every refit and the observed
  statistic are ML, and the permuted statistic is the printed `Chisq`. Tests
  of random effects (same fixed effects) stay REML.
* **Kenward-Roger with an information matrix that is not positive definite**
  (2026-11-21). The observed (default) and average information of the
  variance parameters need not be positive definite away from a clear
  maximum. For `lmer` fits such a matrix was inverted anyway (only near
  singularity was checked, not the sign); for `lme`/`gls` the observed one
  silently dropped those directions and the average one was inverted as it
  was. Now `pm_kr_info_check()` (`R/kr.R`) checks the eigenvalues for both
  model classes and, when one is not positive, the expected information is
  used with a message; `attr(, "information")` of the adjusted covariance
  says which was used. Fits with a positive definite information are
  unchanged.
* **`bias_adjust = TRUE` for `aov()` with `Error()`** (2026-11-21):
  `predictmeans()` used the residual variance of the fixed-effects `lm` as
  sigma^2, while `covariatemeans()` used the sum of the stratum variance
  components (rounded to 4 decimals). Both now use the unrounded sum of the
  stratum components (equal on balanced data; 0.0442 against 0.0427 in an
  unbalanced Oats example). The check of `bias_adjust` and the choice of
  sigma^2 are made in one place, `pm_bias_setup()` (`R/response-scale.R`).
* **`semireg_tmb()` refits with prior weights or an offset** (2026-11-21):
  the refits behind `anova()` (likelihood ratio tests of the smooths) and
  `varcomp(test = TRUE)` left out `weights` and `offset`, so a weighted fit
  was compared with an unweighted null model. They are now kept (as for
  `semireg()`); a refit with nothing dropped reproduces the fit's
  log-likelihood. Also: Type III Wald tests of a model with an `offset()`
  term failed for glmmTMB fits ("object not found"); the offset is now left
  out of the rebuilt design (`pm_type3_map()`), as it is part of no hypothesis.
* **`predictmeans(trans = )` for models with a link** (2026-11-21): a given
  `trans` was silently replaced by the inverse link. It is now used, with a
  message, and `trans = I` keeps the link scale, as in `covariatemeans()`;
  `settings$back_transform` says the means are the user's `trans` of the
  link-scale mean. Without `trans` nothing changes.
* **O'Sullivan smooths (`s(x, bs = "os")`)** (2026-11-21): `ZOSull()` returned
  a vector for one value of x, so a one-point prediction grid failed; and
  predictions outside the basis range (the data range widened by 1%) silently
  fell back to the linear part of the curve, because the B-splines are 0
  there. One value now gives a one-row matrix; values outside the range stop
  with the range and how to widen it (`xt = list(range = )`). The instability
  check of `ZOSull()` is a `warning()`, not `print()`.
* **Kenward-Roger for `lmer` fits with prior weights or an offset** (fixed
  2026-11-21). The adjusted covariance and df ignored the weights (residual
  covariance taken as sigma^2 I, not sigma^2 W^-1: adjusted SEs smaller than
  unadjusted ones and negative df were possible), and the observed and average
  information left the offset out of the residuals. Now equal to `lme()` with
  `varFixed(~ 1/w)` for weights, and to the fit of `y - offset` for offsets
  (`tests/testthat/test-kr.R`). pbkrtest and lmerTest also ignore lmer
  weights, so they are not the reference there.
* **`semipred()` standard errors of Gamma and inverse-Gaussian `semireg()`
  fits** (lme4 engine; fixed 2026-11-21) were too small by a factor sigma: the
  working weights already hold 1/sigma^2 and `semipred()` multiplied by
  sigma^2 again. `CovMat` is now relative to sigma^2 as for the other families
  (fixed-effect block times sigma^2 equals lme4's `(RX'RX)^-1`); binomial and
  Poisson fits are unchanged.
* **A failed Kenward-Roger adjustment is no longer silent** (2026-11-21).
  Before, `df_method = "auto"` (or `"Kenward-Roger"`) on an `lmer` fit where
  the adjustment failed kept the Kenward-Roger label with unadjusted SEs. Now a
  message gives the reason, and Satterthwaite df with unadjusted SEs are used.
  A Kenward-Roger df that is not positive and finite stops with a clear
  message instead of giving a test with a negative or infinite df.
* **`permlmer()` and `permmodels(method = "raw")` with weighted `lmer` fits**
  (2026-11-21). `permlmer()` decorrelated the residuals as if V = Z Lambda
  Lambda' Z' + I, ignoring the prior weights (the residual part is
  diag(1/w)), so the permuted residuals were not exchangeable; it also left
  the offset out of the fitted values. `permmodels(method = "raw")` refitted
  the model to its formula's variables and stopped ("object 'w' not found").
  Both now whiten with V = Z Lambda Lambda' Z' + diag(1/w) (`pm_mer_resvar()`,
  `R/whiten.R`), keep the offset in the fitted values, and permute through
  `refit()`, which keeps weights, offset and the rows used.
* **Confidence limits of the means with a `permlist`** (2026-11-21) were
  mean +/- 2 SE, labelled 95% whatever `conf.level` was. The permutation tests
  are of comparisons; the limits of each mean are now the model's t limits at
  `conf.level` with the model's df (the same limits as without a `permlist`),
  in `means`, the printed table and the back-transformed limits. `df` stays
  NA in the tables. `summary()` says which limits these are.

  even with random permutations, so p = 0 was possible. It now applies only
  when `perms` holds distinct permutations (the user's complete enumeration);
  otherwise it is ignored with a warning and p = (b + 1)/(B + 1).

* **Arguments removed or renamed in 2.0 (steps 2a, 2b: `predictmeans()`,
  `contrastmeans()`, `pm_slopes()`, `Kmatrix()`, `df_term()`,
  `covariatemeans()`).** A 1.1.1
  spelling stops with the 2.0 one, e.g. `'level' was removed in predictmeans
  2.0: use conf.level = 0.95.` (`R/defunct.R`); abbreviated 1.x names too.
  - `level` (a significance level) -> `conf.level = 1 - level` (default 0.95).
  - `Df` -> `df_method = <number>`.
  - `which.plots`, `mplot`, `barplot`, `pplot`, `bkplot` -> `plot = c("mean",
    "bar", "pval", "back")`; plot settings as arguments of their own
    (`plottitle`, `plotord`, `lsd_bar`, ...) -> `plot_args = list(...)`;
    `prtplt`, `newwd` and `plot_args$responsen` removed.
  - `prtnum`, `ndecimal` removed: nothing is printed during the call; the
    `means`/`pairs` tables are unrounded.
  - `transOff` -> the offset inside `trans` (`trans = function(x) exp(x) - 1`);
    the pairs then have no `ratio` columns (with an offset they were ratios of
    y + 1, labelled as ratios of y). `count` removed (Poisson and negative
    binomial means are detected).
  - `Kmatrix(covariateV =)` -> `at =`; `df_term(type =)` -> `df_method =`.
  - `covariatemeans()`: `level`, `Df`, `covariateV` (-> `at`), `transOff`
    as above; `trellis`, `plotord`, `mtitle`, `ci`, `point`, `jitterv` ->
    `plot_args = list(...)`; `responsen`, `newwd` removed (the response
    variable is read from the formula). `as.is` stays (each line over its
    group's observed range). 15 calls of `dev/snapshot-covariatemeans.R`
    written both ways give identical results, except `transOff` (as above).
  - `semipred()` (step 3a): the first argument is `model` (was `semireg`);
    `covariateV` -> `at`; `level` -> `conf.level`; `simultaneous = TRUE` ->
    `band = "simultaneous"`; `prt` -> `plot`; `trellis`, `scales`, `plotord`,
    `ci`, `point`, `jitterv`, `threeD` -> `plot_args = list(...)` (with the
    colours). 13 calls of `dev/snapshot-semipred.R` written both ways give
    identical results.
  - `semireg()`, `semireg_tmb()` (step 3b; both kept: their options differ by
    engine): `prt` and `predict_info` removed (nothing is printed during the
    fit; the prediction information is always kept). `ngbinomial` removed: it
    took theta from a Poisson fit, which is not the maximum-likelihood fit
    (on a test data set log-likelihood -1133.60 against -1132.98, theta 3.31
    against 2.80, true 3; means 1%, SEs 4% apart); use
    `semireg_tmb(family = glmmTMB::nbinom2)`. Six fits and their curves
    (`dev/snapshot-semipred.R`) are identical (tolerance 0).
  - `smZ()` and `smoothZ` removed (step 3c): smooths are written in the formula
    (`smZ(x)` is `s(x, bs = "os")`, `smZ(cbind(x, z), type = "Ztps")` is
    `s(x, z, bs = "ztps", k = 6)`, ...). `vignette("migrating")` shows each
    1.1.1 form beside its formula form, and the 1.1.1 models of the overview
    article beside their 2.0 code; `dev/check-smz-migration.R` fitted them both
    ways on the last build with `smZ()`: the same REML log-likelihoods and
    curves (to 1e-5). Where they differ 2.0 is right: knots given in the data's
    units were placed on the centred covariate in 1.x (`ncenter = TRUE`); the
    1.1.1 article's formulas for a curve per group left out the group slopes,
    which the formula form adds. `ncenter`, `nscale`, `resp_scale` removed: the
    variables are used as they are (curves unchanged; the coefficients of other
    numeric covariates are no longer centred). `fit$knots_lst`, `range_lst`,
    `type_lst`, `smoothZ_call` removed. splines2 and lmeSplines are no longer
    suggested.
  - Permutation functions (step 4): `permlmer(lmer0, lmer1)` ->
    `permlmer(model0, model1)`; `permglmer()`, `permglmmTMB()` (the same
    function) and `permanova.lmer()` (use `permmodels(model, type = )`,
    Freedman-Lane, other permutation p-values) removed; `permmodels()` and
    `bootmodels()` lose `prt` (their results are class `"pm_permmodels"` and
    print their tables; one print method for the five places that printed them)
    and `permmodels()` loses `fo` (a formula held in a variable is detected);
    `permstats(level =)` -> `conf.level`. 12 calls of `dev/snapshot-perm.R`
    written both ways give identical results.
  - Plots, diagnostics and small functions (step 5): `residplot(level =)` ->
    `re_level` (the random-effect term), `newwd`, `ask` removed;
    `CookD(idn =)` -> `id`, `newwd` removed; `PMplot(level =)` ->
    `conf.level`, `margin`, `legendx`, `newwd` removed; `varcomp(level =)` ->
    `conf.level` (the same value: it was a confidence level). `R2_glmm()`
    removed: `R2_model()` gives the same values as numbers. `ci_mcp()` removed:
    letters from overlapping confidence intervals do not answer the pairwise
    tests; `predictmeans(letterCI = TRUE)` gives letters from comparison
    intervals (its engine is now internal). The overview article's 83.4%
    letters along the dose became letters at a dose from `letterCI`. 12 calls
    of `dev/snapshot-diag.R` written both ways give identical results.
  - The migration guide in full (step 6): `vignette("migrating")` shows the
    1.1.1 and 2.0 code side by side for every changed call (means, covariates
    and curves, permutation tests, diagnostics, smooth models), one table of
    every changed argument and function, the defaults and the numbers that
    change. `dev/check-migrating.R` runs each 2.0 line and checks that each
    1.1.1 line stops with the 2.0 spelling.
  - Release checks (step 7): the migration guide also lists the packages
    `library(predictmeans)` no longer attaches (glmmTMB, lmerTest);
    `cran-comments.md` describes the removed functions and changed
    dependencies.
  - `print()` of a `semireg()` or `semireg_tmb()` fit shows the fitted model
    (as 1.x printed it during the fit with `prt = TRUE`) and the random-effect
    term of each smooth; it printed the whole list, data and matrices
    included. `summary()` gives the summary of the fitted model.
* James Curran (University of Auckland) is an author of the package (he was
  listed as a contributor).
* `permmodels()` keeps to one core for any model whose formula is not
  written in the call: R-devel's `lm()` records more than the name of a
  formula held in a variable, which the check missed. Help pages: package
  anchors for the glmmTMB links, the workflow figure sized in pixels.
* A glmmTMB fit whose design is rank deficient (aliased columns, e.g. from
  combinations of factor levels without data) stopped every means function
  with "logical subscript too long": glmmTMB drops the aliased columns from
  its model matrix but lists them in `fixef()` as NA. The coefficients are
  now matched to the model matrix (`mymodelparm()`); the means equal those
  of the lmer ML fit of the same model.
* The columns of a K matrix are matched to the model's coefficients by name
  in one place (`pm_K_cols()`, `R/mymodelparm.R`, used by `predictmeans()`,
  `contrastmeans()`, `covariatemeans()`, `pm_joint()` and `pm_slopes()`),
  not by position: a class that lists its coefficients in another order, or
  lists aliased ones its design leaves out (glmmTMB), gives the right means;
  names that do not match stop with a message naming the coefficients
  (`Kmatrix()` says the same, with both causes: empty factor levels, or a
  new class whose `pm_coef()` and `pm_basis()` names differ). Replaces the
  glmmTMB-only fix above. `covariatemeans(mean_type = "overall")` used
  `mp$coef[mp$estimable]`, wrong when coefficients are aliased. Test: a
  made-up class with reversed, partly aliased coefficients equals `lm()`;
  mismatched names stop (`test-model-classes.R`). All 107 results of
  `dev/snapshot-*.R` identical to main at tolerance 0.
* Checks on an older stack (R 4.3.3, lme4 1.1-35, ggplot2 3.4.4, glmmTMB
  1.1.8) after merging the local Copilot work (2026-11-24) found two faults
  and two version-dependent tolerances:
  - `autoplot()` with `data = TRUE` and a grouping factor used
    `position_jitterdodge()` with only `group`, which ggplot2 < 3.5 refuses;
    the points now also map `fill` (open circles draw no fill;
    `show.legend = FALSE`, so no extra legend).
  - lme4 1.1-35 `refit()` drops a fit's NA rows again from the new response
    unless it carries an "na.action" attribute, so every permutation,
    bootstrap and variance-component refit of an `lmer`/`glmer` fit with
    missing values failed ("permutation can't produce useful data!"). All
    such refits now go through `pm_mer_refit()` (`R/utils-refit.R`), which
    sets the attribute. Test: `test-permlmer.R`.
  - Tolerances: Piepho's Table 2 binomial GLMM to 0.01 (as the Poisson
    one); `se_ranef(type = "conditional")` against lme4's glmer `condVar`
    to 1e-4 (1e-6 with lme4 2.1-0, 3e-5 with 1.1-35).
* CRAN pre-tests of the 2.0.0 submission (2026-11-24): "Rd files without
  \usage: anova.lmerMod.Rd, anova.semireg.Rd, se_ranef.Rd" (r-devel Debian).
  Their roxygen blocks were detached (`@name x` + `NULL`); now on the
  functions, so roxygen writes `\usage` (`\method{anova}{lmerMod}` etc.).
* CRAN pre-test "Overall checktime 21 min > 10 min" (r-devel-windows; tests
  13 min). Tests timed as CRAN runs them (`NOT_CRAN` unset): 430 s here, 4
  tests took 166 s. The 114 tests over 0.5 s now start with
  `skip_on_cran()` (they still run on GitHub, locally and with `NOT_CRAN`):
  CRAN-mode tests 58 s, 0 failures. Every exported function is still
  called by a test CRAN runs (checked by tracing all exports); two quick
  tests added for the four that were not (`semireg_tmb()`, the removed
  `permanova.lmer()`/`permglmer()`/`permglmmTMB()` stubs).
* Vignettes `resampling` (31 s) and `smooth` (28 s), 74% of the vignette
  build time, are precomputed (maintainer's choice, 2026-11-24): sources in
  `vignettes/*.Rmd.orig`, knitted by `dev/precompute-vignettes.R` into the
  `.Rmd` with results and 16 figures (696 KB; the HTML size is unchanged,
  960 KB). Their build now takes 2.6 s. Rule in CLAUDE.md and AGENTS.md.
* `se_ranef` help: with `\usage` (above), R CMD check warned "Documented
  arguments not in \usage: x, n, digits, ..." (the print method's);
  `print.pm_ranef` now shares the page (`@rdname`), with its usage line.
* Part A1 of the post-2.0 plan (2026-11-24): the S3 generic `mymodelparm()`
  and its seven class methods are one function, `pm_model_parm()`
  (`R/mymodelparm.R`), reading coefficients and covariance only through
  `pm_coef()`/`pm_vcov()`; the df rules moved unchanged into
  `pm_model_df()` (a generic in A4). Removed: the `[["cond"]]` indexing that
  worked for glmmTMB only through a special method, and a dead branch for a
  class "parm". New `pm_coef.lm()` (lm, glm, aov: `$coefficients`, aliased
  as NA) replaces the aov special case in `pm_model_info()` (`R/refgrid.R`).
  Snapshots: all 107 results identical to main at tolerance 0.
* Part A2 (2026-11-24): two helpers in `R/adapter.R`. `pm_fit(model)` (a
  semireg fit's lme4/glmmTMB model, else the model) replaces 14 copies of the
  semireg unwrap (R2, advice, residplot, pm_check, varcomp, se_ranef, ranef
  covariance, pm_data, zero inflation); `pm_means_model(model)` (the carrier
  of an aov fit with Error(), else the model) replaces the block in 6 front
  ends (predictmeans, contrastmeans, covariatemeans, Kmatrix, pm_joint,
  pm_slopes). Snapshots identical to main; 17 related test files pass.
* Part A3 (2026-11-24): `pm_ranef_cov()` (`R/ranef-cov.R`; methods merMod,
  glmmTMB, lme, semireg, aovlist and default refusals) and `pm_r2_parts()`
  (`R/r2-classes.R`; aovlist, gam, glm, lm, mlm refusal, lme, gls, default)
  are internal S3 generics instead of class ladders; the workers became the
  methods. Snapshots identical to main; `R2_model()` and `se_ranef()` on 12
  fits of every class identical to main, refusals included.
* Part A4 (2026-11-24): the df rules. `pm_df_method()` (`R/inference.R`)
  keeps the rules for every class (inner-outer, residual) and hands the rest
  to the internal generic `pm_df_rule()` (methods glm, glmerMod, glmmTMB,
  lme, gls, lmerMod, default; NextMethod() where the old code fell through);
  the model's df (`pm_model_df()`, `R/mymodelparm.R`) is a generic too.
  Checks: snapshots identical to main; 108 cases (12 classes x 9 df_method
  values) give the same df, adjustment and the same 58 warnings and
  messages as main; 18 df-related test files pass (SAS, Genstat, tree
  examples included). S3 dispatch on lme4's S4 fits follows their S4 classes
  (semerMod reaches the lmerMod method).
* Part A5 (2026-11-24): refit ladders as internal S3 generics, one method per
  class: `pm_perm_raw()` (permmodels(method = "raw"): lm, lme/gls, lmerMod;
  the default now stops with a clear message instead of "object 'one' not
  found"), `pm_boot_fit()` (bootmodels: merMod, lme/gls, lm/glmmTMB),
  `pm_fl_design()` (Freedman-Lane: lm, glm/glmerMod/glmmTMB, lmerMod,
  lme/gls) and `pm_lmm_parts()` (lmerMod, nlme). The refits themselves go
  through `pm_mer_refit()` and `pm_refit()` (`R/utils-refit.R`). Checks:
  snapshots identical; permmodels() raw and Freedman-Lane and bootmodels()
  on 8 classes (24 cases) identical to main with fixed seeds, refusals
  included; 15 permutation/bootstrap test files pass.
* Part A6 (2026-11-24): diagnostics. New `R/diag-adapter.R` with internal
  generics `pm_std_resid()`, `pm_ranef_list()`, `pm_re_levels()`,
  `pm_fixed_terms()` and `pm_fit_warnings()`, used by `residplot()` and
  `pm_check()` (their class branches 27 -> 16 and 27 -> 13; the rest decide
  what a plot shows, not how to read a fit); `CookD()`'s class set-up is
  `pm_cookd_setup()`. Checks: snapshots identical; residplot(), pm_check()
  and CookD() on 11 classes (33 cases) identical to main, refusals included;
  diagnostic tests pass.
* Part A7 (2026-11-24): wrap-up. Class branches outside methods: 340 on
  main -> 252 (90 internal S3 methods; the largest left: residplot 19,
  permmodels 18, anova 16, pm_check 16, varcomp 15; most decide what to show
  or test, not how to read a fit). A made-up class with only `coef`, `vcov`,
  `terms` was run through every front end: means, pairs, `Kmatrix()` work;
  `residplot()`/`pm_check()` stopped with "attempt to set an attribute on
  NULL" and now stop with a message naming `fitted()`/`residuals()`
  (`pm_resid_data()`); with those two methods they work. The other functions
  stop with the list of classes they handle. Contract written in `?pm_coef`
  (section "What a new class gets"); test in `test-adapter.R`. The internal
  generics stay internal until Part B (new classes) has used them.
  - Checked: 52 calls of `dev/snapshot-predictmeans.R` written both ways give
    identical results (tolerance 0), except `trans = exp, transOff = 1`
    (above; `response.std.error` within 4e-10, from a numerical derivative).

* **`anova()` with empty cells.** Type III tests of `lmer`, `lm` and other
  fits (and `permmodels(type = "III")`) stopped with "there are aliased
  coefficients in the model" when a cell had no data. Each term is now
  tested on the cells with data (`pm_type3_map_cells()`): an interaction by
  its contrasts that use no empty cell (one df fewer per empty cell; for
  `lm` its sum of squares equals the comparison of the models with and
  without it), a main effect whose means average over empty cells on the
  cells its means share, the test of `pm_joint()`; the heading says so and
  the intercept is not tested. With no empty cell the hypotheses are the
  sum-to-zero ones (equal F and df). `glm` Type III likelihood ratio tests
  need a complete design and say so (`test.statistic = "Wald"` works).
  Checked against a SAS run (`dev/sas/pm-reference-emptycells.sas`,
  2026-11-18: PROC GLM contrasts, equal to SAS Type IV here, and PROC MIXED
  KR and Satterthwaite agree to the printed digits) and Genstat's REML Wald
  test of the interaction (run of 2026-11-14).
* **Means over empty cells: nothing read off them contradicts their tests.**
  Their pairs are compared on the cells both means have, so the difference
  of the shown means is not the difference tested. Before, `letterCI = TRUE`
  read letters from comparison intervals around these means and could call
  two means different when their test did not (oats with Victory's N = 0.6
  plots lost: Marvellous "A", Victory "B", p = 0.07), while
  `settings$comparison$disagree` reported 0 because it judged overlap from
  the pair estimates instead of the means shown. Now: column `over` of
  `means` names the cells such a mean averages (the factors with levels
  missing, e.g. `"N 0, 0.2, 0.4"`); when one of its pairs is not the
  difference of the shown means (compared on common cells, or NA) it has no
  comparison interval (`comparison.low`/`high` NA,
  `settings$comparison$left_out`), `letterCI` takes the letters from the
  p-values (with a message), the LSD note says to compare its pairs, not the
  differences of the means, with the LSD, and `autoplot()` draws no
  comparison or half-LSD bar for it; every mean over empty cells is an
  open point. One rule decides this (`pm_misread_means()`). `disagree`
  counts from the means shown. Means and pairs are unchanged; in the
  snapshot of 52 calls only the four with empty cells or confounded
  factors change (confounded factors: only `over` is added, their pairs
  being the differences of the means).
* **One layout for the comparison tables.** `contrastmeans()` returns class
  `"contrastmeans"`: the 1.x elements keep their places (`[[1]]` the
  rounded table with the adjusted p-value in `Pr(>|t|)`, `$K`, the joint
  test), followed by `contrasts` (unrounded: `contrast`, `estimate`,
  `std.error`, `df`, `statistic`, `p.value` unadjusted, `p.adj`,
  `p.equiv`, `conf.low`, `conf.high`, `adj.conf.low`, `adj.conf.high`
  instead of `adj.lower.CL`/`adj.upper.CL`, `p.method`, and `ratio` or
  `odds.ratio` on a log or logit scale when each contrast's weights sum to
  zero), `joint` (unrounded) and `settings`; it prints that table, and
  `tidy()`/`as.data.frame()` return it. `pm_slopes()`: the column `slope`
  is now `estimate` (columns in the order of `predictmeans()$pairs`); its
  `pairs` gain `conf.low`, `conf.high` and, with tukey, bonferroni, sidak,
  scheffe or mvt, `adj.conf.low`/`adj.conf.high`; `settings`, `tidy()` and
  `as.data.frame()` are added. The pairs of `predictmeans()` on `semireg`
  fits gain `conf.low`, `conf.high`, `lsd`, `adj.conf.*` and ratios or odds
  ratios, as for other models. F tests use the names of `pm_joint()`
  (`df1`, `df2`, `F.ratio`, `p.value`), also in
  `covariatemeans()$settings$test`.
* **`semipred()` returns a classed result and draws its plot only when
  asked** (`plot = TRUE`, `options(predictmeans.plot = TRUE)`, `plotord`,
  or `prt = TRUE`, the 1.x name; `prt = FALSE` still never draws). The
  result (class `c("semipred", "pm_curves")`) has the layout of
  `covariatemeans()` and `predictmeans()`: `means` (curves or surfaces),
  `slopes` (`deriv = 1, 2`, with the t test of slope = 0) or `pairs`
  (`contr`), with `estimate`, `std.error`, `df`, pointwise `conf.low`/
  `conf.high` and, with `band = "simultaneous"`, the simulated band in
  `adj.conf.low`/`adj.conf.high` with adjusted p-values `p.adj` (the
  share of the simulated maxima at least as large, so `p.adj < 0.05`
  exactly where the band leaves out zero); `response` columns for
  generalized fits and `trans`; `settings` (df method, band, `deriv`,
  `unconditional`, `boundary`, back-transformation); `significant`.
  `tidy()`, `as.data.frame()`, `autoplot()` and `print()` work on it. The
  1.x `pred_df` and `plt` are unchanged. The ranges where curves or slopes
  differ are printed with the result instead of as messages.
* **`covariatemeans()` returns a classed result and draws its plot only
  when asked** (`plot = TRUE`, `options(predictmeans.plot = TRUE)`,
  `plotord` or `newwd = TRUE`), as `predictmeans()`. The result (class
  `c("covariatemeans", "pm_curves")`) prints a short summary and holds
  the tables in the layout of `predictmeans()`: `means` (the curves:
  factor columns, the covariate under its own name, `estimate`,
  `std.error`, `df`, `conf.low`, `conf.high`, and `response` columns when
  back-transformed) and, with `contr`, `pairs` (`level1`, `level2`, the
  covariate, `estimate`, `std.error`, `df`, `statistic`, `p.value`,
  pointwise `conf.low`/`conf.high`; with `band = "simultaneous"` the
  Scheffé `p.adj` and `adj.conf.low`/`adj.conf.high`, which agree; ratio
  or odds-ratio and response-scale columns), plus `settings` (with the
  joint test in `settings$test`). `tidy()`, `as.data.frame()` and
  `autoplot()` return them. The 1.x fields `plt`, `pltdf`, `test` and
  `significant` are unchanged; the summary of the difference (the joint
  test and where the curves differ) is printed with the result instead of
  as messages. Scripts that relied on the plot appearing need
  `plot = TRUE` or `autoplot()`. (Before, `plot = FALSE` was taken as
  `plotord = FALSE` by partial matching.)
* **`semipred()` bands of gaussian `semireg()` / `semireg_tmb()` fits are t
  limits with Satterthwaite df** at each point (new column `df`), as
  `predictmeans()` on the fit; simultaneous bands use a multivariate t with
  each point's df; differences of curves (`contr`) their own df.
  Generalized fits keep normal limits. In a split-plot design with curves
  over time (`dev/sim-semipred-df.R`, 500 data sets per setting) the normal
  band of a treatment's curve covered 0.91 (pointwise) and 0.92 (whole
  curve) at the 95% level; with t (8-11 df) 0.94-0.95 and 0.96-0.97.
  Differences of curves: normal 0.94-0.96, t 0.96-0.97. Curves without
  design strata: 0.95-0.98 either way (the df are then the residual df).
* **Generalized `semireg()` / `semireg_tmb()` fits get the df of the
  design's strata** in `predictmeans()` and `semipred()`, the inner-outer
  df that GLMMs get (the smooth blocks are not strata), instead of z tests;
  without random terms besides the smooths they stay z (as `glm` with a
  known dispersion). Poisson counts in a split-plot design with curves over
  time (`dev/sim-semireg-glmm-df.R`, 1000 data sets per setting): z tests of
  two treatments at a time rejected 5.8-9.2% of true equalities and normal
  bands covered a treatment's curve 0.91-0.93; with t on the 10 whole-plot
  df 3.1-5.9% and 0.955-0.970. `settings$df_method` says
  `"inner-outer (design strata; smooths within)"`. The rule for a row (the
  smallest df of the coefficients it uses; means: the df of their term) is
  now one function for every model (`pm_io_row_df()`).
* **The Satterthwaite df of `semireg()` fits hold the smoothing parameters
  at their estimates** (`predictmeans()` and `semipred()`): they count the
  design's variance components and the residual. With the smoothing
  variances free, a point where one of them dominates got 2 df (a
  WarsawApts fit: 1.85-369 df along the curves, now 401, the residual df);
  their uncertainty is what `unconditional = TRUE` adds. In the split-plot
  designs the df hardly change (the level of `predictmeans()`'s tests stays
  4.6%). The glmmTMB engine holds the same quantity (the ratio of each
  smoothing variance to the residual variance), so both engines agree.
* **Kenward-Roger df with a variance component estimated as zero** (a
  singular fit): the component is left out of the adjustment, as in SAS
  PROC MIXED. Its near-singular information gave nonsense df before (in a
  `semireg()` fit whose deviation curves had variance 0: 0.54 and 0.04 df
  for the factor terms; now 33 and 114, those of the model without the
  component). Fits without a zero variance are unchanged.
* **`semireg()` uses the optimizer `nloptwrap`** (lme4's default for `lmer`)
  instead of `bobyqa`: the same optimum (log-likelihoods equal to 4e-6 on
  the golden examples and on binomial and Poisson fits) 1.3-4 times faster
  (growth curves of 2257 rows: 53 s -> 18 s; `lme` takes 31 s). Estimates
  move by optimizer tolerance only. `control = lmerControl(optimizer =
  "bobyqa")` gives the 1.x optimizer.
* **`semipred()` and `predictmeans()` on generalized `semireg()` /
  `semireg_tmb()` fits include the uncertainty of the smoothing parameters**
  (`unconditional`, as mgcv's): the first-order correction J V_theta J' is
  added to the covariance of the coefficients (lme4: J from the deviance
  function, V_theta from its Hessian; glmmTMB: TMB's joint precision of all
  parameters). In a simulation of the difference between two curves
  (`dev/sim-curve-difference.R`) the bands of Poisson and binary models
  covered 0.93 pointwise and 0.89-0.91 over the whole curve without it,
  0.955-0.957 and 0.94-0.95 with it. Gaussian bands already covered 0.97, so
  they stay conditional by default. `unconditional = TRUE`/`FALSE` (or
  `options(predictmeans.semi_unconditional =)`) chooses. The corrected SEs are
  within 1% of mgcv's `unconditional = TRUE` (which adds a second-order term).
  The prediction design of the `smoothZ` form now takes coefficients, columns
  and covariance rows in one order (that of the fit's blocks).
* **`semireg()` gaussian fits: `anova()` df and `varcomp()` SEs were
  wrong.** lmerTest's Satterthwaite df and `varcomp()` used the deviance
  function of the placeholder model (plain random intercepts where the spline
  design goes), not of the fitted one. Now they equal the same model fitted
  by `nlme::lme()` (Warsaw apartments: 150 df instead of 1871 for the linear
  term; SE of the smoothing variance 1.45 instead of 7.7, with a sensible
  upper limit instead of 5e45). Fitted values, coefficients and `semipred()`
  results are unchanged.
* **`semireg_tmb()` with families whose `sigma()` is not a residual SD
  (negative binomial: theta; beta: phi): `semipred()` standard errors were
  scaled by it.** The covariance now uses the information weights of the
  working model (`pm_working_tmb()`), so negative binomial SEs from
  `semireg_tmb()` agree with those of `semireg(ngbinomial = TRUE)`; with
  nearly Poisson data (large theta) they were up to 10^6 times too large.
  Poisson and binomial fits are unchanged.
* `semireg()` and `semireg_tmb()` share one fitting engine
  (`R/semireg-engine.R`):
  - The model structure is built without fitting (`lme4::lFormula()`,
    `glFormula()`, `glmmTMB(doFit = FALSE)`) and fitted once; before, a full
    preliminary fit was made first. 13 example fits: 19 s -> 14 s.
  - The data are no longer written into the caller's workspace, and `data`
    can be an expression (`data = subset(d, x > 0)`).
  - `cbind(successes, failures)` responses work (the second column was
    centred as a covariate: "Response is constant").
  - A smooth whose variance is estimated as zero (a straight line) no longer
    stops the fit ("Matrix seems negative semi-definite"): the covariance of
    the coefficients is computed without inverting Lambda (the same matrix
    otherwise), and those coefficients get zero covariance.
  - Weighted gaussian fits use their prior weights in that covariance.
* `covariatemeans(contr = c(1, 3))` gives the difference between two levels
  of the term along the covariate with its confidence band (as `semipred()`
  does): the two lines differ where the band leaves out zero, which the
  overlap of the lines' own bands does not show. The band comes from the
  contrast of the two lines.
  - The test is on the model scale, and that is what is plotted
    (`contr_scale = "model"`, the default): the difference, shown as the
    ratio for a log link or log response and as the odds ratio for a logit
    link (exact; a log axis with a line at 1).
  - `contr_scale = "response"` plots the difference of the back-transformed
    lines with a delta-method band (gradient h'(eta_a) K_a - h'(eta_b) K_b):
    the size of the difference in the units of the response, not a second
    test; the values where the lines differ on the model scale are marked.
    Both scales equal emmeans for GLMs and GLMMs (`pairs()` and `regrid()`).
    In a simulation with a Poisson GLMM the delta band covered the true
    difference in 94% of data sets; the difference of the two lines' limits
    in 100% (far too wide).
  - `band = "simultaneous"` gives Scheffe limits that hold for all covariate
    values together (rank 2 for straight lines: the Working-Hotelling band),
    for saying over which range the lines differ; `"pointwise"` (default) is
    for one value chosen beforehand.
  - The result has `test`, the joint F test that the two lines are the same,
    and `significant`, the ranges of the covariate where the band leaves out
    zero; both are printed. The table has an indicator column for each set
    of limits: `includes0`, `ratio.includes1` or `odds.ratio.includes1`,
    and `response.includes0`. `?covariatemeans`, section "Comparing two
    lines", and `vignette("response-scale")` give the reasoning.
* `covariatemeans(bias_adjust = TRUE)` (also `"taylor"`, and `sigma`), as in
  `predictmeans()` and with the same code: the back-transformed lines are
  the mean of the response, not its median (a transformed response) or the
  typical cluster (a GLMM). Exact: the factor exp(sigma^2/2) for a log, +
  sigma^2 for a square root. The default is unchanged. With `contr` the
  response-scale difference is that of the adjusted lines; ratios and tests
  do not change.
* `semipred(contr = )` uses the same calculation as
  `covariatemeans(contr = )` (one function, `pm_diff_table()`).
  - Linear models: the same numbers as before; `pred_df` also has
    `includes0` and `significant`.
  - Generalized models: **the band was wrong** (the standard error of the
    link-scale difference times a weight evaluated at the difference of the
    means). Now the link-scale difference with its limits, the ratio (log
    link) or odds ratio (logit link), and the response-scale difference by
    the delta method, each with its indicator column. The plot is the ratio
    or odds ratio; `contr_scale = "response"` plots the response-scale
    difference.
  - The ranges of the covariate where the curves differ are printed and
    kept in `attr(pred_df, "significant")`; with `simultaneous = TRUE` they
    hold for the whole curve.
* `bootmodels()` takes `lm`, `aov`, `glm` (gaussian, binomial, Poisson,
  Gamma, `MASS::glm.nb`), `gls`, `lme` and `glmmTMB` models as well as
  `lmer` and `glmer`. Responses are simulated from the model without its
  fixed effects (intercept, offsets, the same random effects and
  covariance structure); `lme` and `gls` responses from the null model's
  covariance of the data (tested: the simulated covariance is the fitted
  one). For `lm` the bootstrap p-values approach the exact F tests (tested
  with 999 samples). `glmmTMB` has no sequential tests: Type II is used, with
  a message. Quasi families, `gam` and `aov` with `Error()` are refused with
  a message that says what to use instead.
* `CookD()` takes `lm`, `aov`, `glm`, `glmer`, `glmmTMB` and `gam` models as
  well as `lme`, `lmer` and `gls`. `lm` and `aov` use the exact closed form
  (`stats::cooks.distance()`); other models are refitted for each deletion
  (exact also for `glm`, where `cooks.distance()` is a one-step
  approximation; for a `gam` p is the effective df, as mgcv). A deletion that
  leaves a coefficient without data gives NA. `aov` with `Error()` is refused
  with a message.
* New test `test-model-classes.R`: every main function on 13 model classes
  (lm, aov, aov with `Error()`, Poisson and binomial glm, gls, lme, lmer,
  Poisson and binomial glmer, Poisson and negative binomial glmmTMB, gam);
  each works or refuses the class with a message. It found that
  `pm_slopes()` and `CookD()` could not find the data of a `gam` fitted
  inside a function (mgcv records the global environment): fixed for every
  function that refits or rereads the data.
* `semipred()` means of generalized models: the limits are the
  back-transformed limits of the link scale, h(eta -+ c SE), as in
  `predictmeans()` and `covariatemeans()` (always inside the range of the
  response, not symmetric), and `SE_mu` is the delta-method SE |h'(eta)| SE.
  Before, the limits were mean -+ c SE_mu, clipped to [0, 1] for binomial,
  with a weight that is |h'(eta)| only for canonical links. `semipred()` on
  a `semireg()` fit now gives the same means, SEs and limits as
  `predictmeans()` on it.
* `semipred(band = "simultaneous")`, the argument of `covariatemeans()`;
  `simultaneous = TRUE` still works. The difference of two surfaces (two
  covariates, `contr`) uses the same calculation as one covariate.
* `R2_model(method = "nakagawa")` for `lme` models (equal to `lmer`; with a
  variance function the observation-level variance is the mean residual
  variance).
* **`semireg()` with a 0/1 response: standard errors were 15-25% too
  small.** The covariance of the fixed and smooth coefficients used the
  constant 3/pi^2 (logit; the latent variance that `R2_glmm()` uses for
  variance shares) instead of the working weights of the fit. It now uses
  the working weights for every family, and its fixed-effect block equals
  `vcov(model, use.hessian = FALSE)` for gaussian, Poisson and binary fits
  (tested). `semipred()` bands and `predictmeans()` on such fits are wider.
  A simulation (`dev/sim-curve-difference.R`) gives the coverage of the
  band of a difference of two curves: 0.96 pointwise and 0.96 simultaneous
  for a linear model; 0.92-0.94 pointwise and 0.87-0.88 simultaneous for
  Poisson and binary models (the covariance is conditional on the
  estimated smoothing parameters).
* `covariatemeans()` takes `aov` models with `Error()` that have a covariate
  (e.g. a baseline covariate per subject in repeated measures): analysed by
  strata, equal to the mixed model in balanced data (it failed before).
* **Fewer arguments in `predictmeans()`: `plot_args`.** The eleven plot
  settings (`plottitle`, `plotxlab`, `plotylab`, `plotord`, `lineplot`,
  `lsd_bar`, `responsen`, `jitterv`, `basesz`, `prtplt`, `newwd`) are one
  argument, `plot_args = list(plottitle = "Yield", basesz = 14)`. Scripts
  that give them by name as before (`plottitle = "Yield"`) keep working, also
  abbreviated. `mplot`, `barplot`, `pplot` and `bkplot` (deprecated for
  `which.plots`) are no longer arguments but still work, with the same
  warning. An argument name that does not exist is now an error. Only calls
  that passed arguments after `Df` by position need a change: `lsd_bar` was
  the eighth argument, where `level` is now.
* Inside `predictmeans()` the stages are ordinary functions with named
  results (`pm_setup()`, `pm_estimate()`, `pm_compare()`, `pm_tables()`)
  instead of code evaluated in the call's environment; the snapshot of 52
  calls is identical.

* **Back-transformation.**
  * *A transformed response in the formula is back-transformed by default*,
    as a link is: `log(y)`, `log(y + c)`, `log10(y)`, `log2(y)`, `log1p(y)`,
    `sqrt(y)`, `y^p`, `1/y`, `qlogis(y)`, `asin(sqrt(y))` and the new
    `pm_boxcox(y, lambda)` and `pm_yeojohnson(y, lambda)` (Box-Cox and
    Yeo-Johnson, to use in a formula). `predictmeans()` and
    `covariatemeans()` say so in a message; `trans = I` keeps the model scale
    only, and a `trans` that is given is used as before. For `log(y)` the
    pairs also have the ratios.
  * *What the back-transformed mean is* is now stated
    (`settings$back_transform`, `summary()`): for a GLM the mean; for a GLMM
    the response of a typical cluster (random effects at zero); for a
    transformed response the median of the original scale (the geometric
    mean for a log).
  * *`bias_adjust = TRUE` gives the mean exactly*: E h(eta + u) by
    Gauss-Hermite quadrature, which is exp(eta + sigma^2/2) for a log and
    eta^2 + sigma^2 for a square root. Before, it was the second-order
    formula h + sigma^2 h''/2 (as emmeans), which is too low for a log when
    sigma is large and was off by up to 0.018 for a logit with sigma = 1.2
    (0.389 against the true 0.371). `bias_adjust = "taylor"` keeps that
    formula.
  * `covariatemeans()` with a log link or `trans = exp`: the line is the
    back-transformed fitted value. 1.x drew exp(fitted + SE/2), adding half
    the standard error of the fitted value, which is not a bias adjustment
    and made the line depend on its own precision.
  * `pm_check()` reports the Box-Cox power the residuals of an `lm` fit
    favour, with its 95% interval, and names the usual transformation within
    it; it points to a generalized linear model for counts and proportions.

* **Comparison intervals: overlap that answers the tests.** Confidence
  limits of means are not for comparing means: with random blocks (oats) two
  means with p < 0.001 have overlapping 95% limits, and the limits that just
  touch at p = 0.05 are 49% limits, not the 83.4% of the rule for
  independent means. Every result now has comparison intervals, mean +- c SE
  with c = crit x SED/(SE1 + SE2) averaged over the pairs compared (all
  pairs, or those within a level of `atvar`; crit is t, or the critical
  value of `adj` when it has one): two means differ at `level` when their
  intervals do not overlap. This is exact when the SEDs are equal (balanced
  designs); otherwise the number of pairs judged differently by their own
  tests is reported. For independent means with equal SEs c is t/sqrt(2)
  (83.4% for a 5% test), with SE ratio K it is t sqrt(1 + K^2)/(1 + K), as
  in Maghsoodloo and Huang (2010). They are in `means` (`comparison.low`,
  `comparison.high`), `settings$comparison`, `summary()` and
  `autoplot(interval = "comparison")`.
* **`letterCI = TRUE` reads its letters from the comparison intervals**,
  which the mean table shows as LL and UL with their level, and `level` is
  the significance level of the comparisons (default 0.05), as everywhere
  else. Before, the intervals were 83.4% confidence intervals whatever the
  design (`level` set their level, 0.166 by default), which finds too few
  differences when the means are correlated. A script with `letterCI = TRUE,
  level = 0.166` now compares at the 16.6% level: drop `level`.
* `autoplot(interval = "lsd")` and the LSD line of `summary()` use the LSDs
  that go with the adjusted p-values.
* **Long plot titles are broken into lines** in every plot of the package
  (the mean, bar and back-transformed plots of `predictmeans()`, `PMplot()`,
  `autoplot()`, `covariatemeans()`, `semipred()`, `residplot()`), also a
  title given by the user (`plottitle`, `mtitle`); line breaks in it are
  kept. The line length follows the font size;
  `options(predictmeans.title_width = )` sets a number of characters.

* **The printed LSDs go with the adjusted p-values.** `predictmeans()` printed
  the unadjusted LSD (t x SED) with every adjustment except Bonferroni, so
  with `adj = "tukey"` a difference could be larger than the LSD and have an
  adjusted p-value above 0.05 (oats, nitrogen: LSD 10.65, but 14.08 is the
  value that matches the Tukey p-values). Now the LSD is the SED times the
  critical value of the method: t (`"none"`), the studentized range over
  sqrt(2) (`"tukey"`, the HSD), t at the adjusted level (`"bonferroni"`,
  `"sidak"`), and the Scheffe and multivariate t values (`"scheffe"`,
  `"mvt"`), so a difference is beyond its LSD exactly when its adjusted
  p-value is below the level. The family is that of the p-values: with
  `atvar`, the pairs within a level (Bonferroni used all pairs: oats,
  `atvar = "Variety"`: 32.8, now 25.2). The step-wise methods (`"holm"`,
  `"hochberg"`, `"hommel"`, `"BH"`, `"BY"`) have no critical value for all
  pairs: their LSDs stay unadjusted, and a note printed with the LSDs says
  so. The LSD bar of the mean plot follows. `adj = "none"` is unchanged.

* **`Kmatrix()` reviewed** (the 52-call snapshot of `predictmeans()` is
  unchanged; 549 of 592 `Kmatrix()` cases are identical, the others are the
  changes below).
  * *Covariate values by name.* `covariate = list(x = c(-1, 0, 1), z = 0.3)`:
    several values give rows, one value fixes the covariate, the others stay
    at their means; a data frame gives joint points. Before, the names of
    `covariate = c(z = 0.2, x = 0.5)` and of a `covariateV` list were ignored
    (values went by position, without a warning) and one value was recycled
    to every covariate; unnamed values must now be one per covariate.
  * *Any combination of variables.* `modelterm` need not be a term of the
    model: `"A:B"` for `y ~ A + B`, and a covariate may be in it (`"A:x"`).
    `predictmeans()` accepts combinations of factors that are not a term
    (with a note: such means are sums of the factors' effects), shows a
    combination without data when its mean can be estimated, and uses the
    smallest df of the terms of its factors where df go by term. The
    factors of a term in another order (`"Variety:nitro"`) now give the
    means in that order instead of an error.
  * *Faster for factors that do not interact.* Each group of variables that
    share a model term is averaged on its own grid: `y ~ Line + Block + Site
    + Year` with 300, 90, 4 and 3 levels took 3.6 s (324,000 grid rows) and
    takes 0.14 s; `cov_reduce = "average"` with 200,000 observations 20 s ->
    1.1 s. The model matrix of the data is no longer built to read the
    coefficient names. `refgrid = TRUE` returns the grid of all combinations
    (`$refgrid` is otherwise `NULL` unless it was needed).
  * *Empty cells are those of each interaction term.* Before, the cells were
    the combinations of all factors that interact with anything, so in
    `y ~ date/farm + date*trt` a date-farm-treatment combination without data
    made the mean of that date and treatment an average over its observed
    farms (with a warning), though farm and treatment do not interact and the
    mean over all farms can be estimated. Now it is that mean. The same for a
    factor that interacts only with a covariate. The exception "every cell
    has 0 or 1 observation" is gone: unreplicated interacting factors with an
    empty cell get the average of the observed cells and the warning, as
    replicated ones.
  * *Nested factors* declared in the formula (`G/T`) are also left out of
    the averages with `weights = "proportional"` and `"outer"` (gave NA).
    Nesting that is only in the data (`y ~ G + T`): see "Confounded
    factors" below.
  * *Confounded factors.* Two factors that do not interact in the model and
    do not occur in all combinations (a factor nested in another only in the
    data, `y ~ G + T`; a spray volume used with one droplet size; each
    pasture type on one farm at a date) have no mean over all their
    combinations. The means now average over the combinations that exist,
    with a warning that names the two factors and the ways to say it in the
    model: write the nesting (`G/T`) or leave out the factor that adds
    nothing (the same means, equal weights), or `weights = "cells"` (the
    combinations weighted by their numbers of observations). The pair is
    found by trying, pairs among the factors averaged over first. Without
    this the per-term cells above turned such means into NA (the
    maintainer's pasture trial: 9 of 12 date x forest means and 60 of 66
    pairs); 1.x gave the same averages without saying why. Means and pairs
    that still cannot be estimated (no common cell) are NA.
    `vignette("missing-cells")` has the examples and the table of the three
    ways.
  * `Kmatrix()` accepts `aov` models with `Error()`; an `aov` fit with
    aliased coefficients gets the estimability check; clearer errors for
    unknown variables and covariates. New adapter generic `pm_contrasts()`
    (a new model class needs `coef()`, `vcov()` and `terms()` only).

* **Several hundred means** (e.g. the lines of a breeding trial). With more
  than 100 means and no comparison asked for, `predictmeans()` gives the
  means, their SEs and the SED and LSD summaries (maximum, minimum, average;
  within the levels of each factor for a term with several factors) from the
  covariance of the means, without a row for every pair, and `pairs` is
  `NULL` (a message says so; `summary()` prints the SED and LSD ranges). 200
  lines in an `lmer` model took 47 s and now take 0.7 s with the same
  results; 300 lines (44,850 pairs) take about a second. `pairwise = TRUE`
  (or `adj`) still compares every pair (200 lines: 5 s). Letter groups are
  not made for more than 100 means: they cannot be read and the letter
  algorithm takes minutes. `options(predictmeans.max_means = )` changes the
  limit. Up to 100 means nothing changes.

* **`PMplot()` is drawn with ggplot2** and returns the plot: a square level
  plot of the lower triangle, like a correlation plot, with the legend in
  the empty corner. New: `values = TRUE` prints the p-values on the tiles,
  `basesz` sets the font size, a list of matrices (`atvar`) is drawn as
  blocks down the diagonal with lines between them, and a matrix with as few
  as two levels is plotted. `margin` is no longer used. Inside a function or
  a loop wrap the call in `print()`. `autoplot(type = "pvalue")` draws the
  same plot (before: tiles of unequal sides, one panel per `atvar` level) and
  gains `values`.

* Faster with many pairs: the SEDs no longer build the covariance matrix of
  all pairs (96 means, 4,560 pairs: 1.4 s -> 0.2 s), and Tukey-adjusted limits
  compute one quantile for each distinct df (60 means: 1.8 s -> 0.2 s).

* **`varcomp()` for every model class**, with one rule for SEs and
  intervals. New: `lm`, `aov` and `glm` (the error term: residual variance,
  dispersion, negative binomial theta), `aov` with `Error()` (analysis of
  variance estimates of the stratum variances, also with missing values),
  `gls` (correlation and variance-function parameters), `gam` (any mgcv
  version: `gam.vcomp()` returns a list since mgcv 1.9-3) and `semireg`
  fits; `glmer` with several grouping factors (failed) and with `nAGQ = 0`;
  `lme` with correlation and variance structures (failed, e.g. AR(1)); lmeInfo
  is no longer used. SEs are from the observed information (as SAS PROC
  MIXED) by the delta method; `information = "average"` gives Genstat's s.e.
  (equal to the printed digits in 17 of 17 values) and `"expected"` the
  expected information. Checked against real runs (2026-11-14): SAS's
  standard errors and limits for 10 designs (missing plots, random slope,
  AR(1), unstructured repeated measures with the covariances' SEs, a
  component at zero, crossed factors) and Genstat's s.e. for 5 (a negative
  component equals the `aov` estimate), all to the printed digits; SAS's
  limits for covariances and correlations are Wald on the natural scale,
  predictmeans' on the Fisher z scale. Intervals of variances are Satterthwaite's
  chi-square intervals with nu = 2 (estimate/SE)^2 (SAS's `COVTEST CL`; the
  exact interval for an `lm` residual variance); before, `lmer` had lme4's
  profile intervals, which for a REML fit are those of the ML fit, and `lme`
  nlme's. A variance at zero has no SE. One naming for every class
  (`group.term`, `group.term1.term2`, `cor.`, `var.`, `residual`); glmmTMB
  `ar1`, `cs` and `toep` terms give their variance and correlation instead of
  every element. Much faster for `lmer`: 1,200 rows 7.6 s -> 0.06 s; 6,000
  rows over 20 minutes -> 0.2 s.

* **`predictmeans()` no longer draws plots unless asked** (`plot = FALSE` is
  the default). Drawing took most of the time of a call (0.22 s against
  0.03 s for the oats example) and put graphics pages into scripts, reports,
  Shiny apps and loops. The result holds the same tables, and `autoplot()`
  draws from it. `plot = TRUE`, or `options(predictmeans.plot = TRUE)` for a
  session, draws the 1.x plots; `plot = c("mean", "bar")` chooses them.
* **lmerTest is no longer needed**: it moved from Depends to Suggests (used
  only in the tests, to compare against). predictmeans' own df and tests
  never used it. `anova()` of an `lmer` fit now gives F tests with df by the
  package's own code (see "New features"); `summary()` with t tests and
  `ranova()` need `library(lmerTest)`. Gaussian `semireg()` fits are class
  `semerMod` (an `lmerMod`), not lmerTest's: `anova(fit)` tests their fixed
  effects and smooth terms (replacing `lmerTest::ranova(fit$semer)`).
* **Adjusted confidence limits of the pairs.** With `adj` "tukey",
  "bonferroni", "sidak", "scheffe" or "mvt", `pairs` has the columns
  `adj.conf.low` and `adj.conf.high`: simultaneous limits within each family
  (each level of `atvar`) that exclude 0 exactly when `p.adj` is below
  `level`, as SAS `AdjLower`/`AdjUpper` and emmeans' `confint()` (Tukey with
  each pair's own df, as SAS `ADJDFE=ROW`; equal to SAS's Tukey-Kramer limits
  in `test-sas-adjust.R`). The step-down and false discovery rate methods
  (holm, hochberg, hommel, BH, BY) have no simultaneous limits and no such
  columns. With a `permlist`, "tukey", "mvt" and "westfall" use the
  permutation distribution of the family's largest |t|. `conf.low`,
  `conf.high` and `lsd` are now always the limits of each comparison on its
  own: with `adj = "bonferroni"` they were Bonferroni limits over all pairs
  (not per family), and with a `permlist` and a max-|t| adjustment they were
  the simultaneous limits now in `adj.conf.*`. The printed LSD is unchanged.
  `contrastmeans()` gives the same limits as `adj.lower.CL` and
  `adj.upper.CL` ("bonferroni", "sidak", "scheffe" with the rank of
  `ctrmatrix`, "mvt"; with a `permlist` also "westfall"), equal to emmeans'
  `confint()`; its `lower.CL` and `upper.CL` are per contrast, also with a
  `permlist` and a max-|t| adjustment.
* `permmodels()` for lmer models prints its tables (coefficients with
  Satterthwaite df and p-values; the type I ANOVA) from predictmeans' own
  Satterthwaite code instead of converting the fit to an lmerTest object.
  The numbers are lmerTest's: the type I hypotheses now use lmerTest's
  unit-diagonal rows, on which its Satterthwaite df of several rows depend
  (unbalanced data: 0.03-0.04 df closer to lmerTest's in `permstats()`).
* Review of the week's additions, with edge cases (model classes, odd
  designs):
  * `aov()` with `Error()` and missing values: rows left out by `subset =`
    were taken as missing values to estimate (13 instead of 1 in a test);
    they no longer are. The estimation no longer forms n x n matrices: 2,000
    plots took 11 s, now 0.2 s; results identical. A check that observed
    plots are in the fixed part of the model never ran; it does now.
  * The empty-cell warning named the means with covariate values when the
    grid had a covariate (`pm_slopes()`, `covariatemeans()`: "b2:0.1494...",
    many times over); it names the factor levels, once. `pm_slopes()` gives
    it once instead of twice.
  * `residplot()`: with fewer than 7 distinct fitted values (a model with
    factors only) the trend line joins the mean residual at each fitted
    value instead of a loess smooth, which warned. `pm_check()`: no warning
    from the equal-variance test when the deviations are equal within every
    level.
* **One computation of the pairs.** The `pairs` table, the printed p-value
  matrices and the letter groups now read one table of pair statistics, and
  `predictmeans()`, `contrastmeans()`, `pm_slopes()` and the means of
  `semireg` fits use one set of adjustment functions (`R/p-adjust.R`). The
  printed output is unchanged except where the two computations disagreed:
  * With a `permlist` and `level` other than 0.05, the letters among all
    means used 0.05 (the letters within `atvar` levels and their note used
    `level`). Both now use `level`, and `settings$level` is `level`.
  * With means that cannot be estimated (confounded factors), Tukey's k
    within an `atvar` level counted them in `pairs$p.adj` but not in the
    printed matrices; both now count the means that take part in the
    estimable comparisons. Scheffe's rank is the rank of those comparisons
    (as emmeans), and the adjusted limits use the same sizes as `p.adj`.
* Fixed: `predictmeans()` with `level` given (and `letterCI = FALSE`)
  stopped with "object 'slevel' not found" when making pairwise comparisons,
  as in 1.1.1.
* `permmodels(type = "III")` computes the map from the model's coefficients
  to the sum-to-zero hypotheses once instead of in every refit: `lm` with 999
  raw permutations 1.9 s (3.3 s before, 2.3 s before the contrast-free Type
  III tests); results identical.

* **`aov()` with `Error()` and missing values: estimated as Genstat's ANOVA.**
  In an orthogonal design with some plots missing (rows with an `NA`
  response, or a few combinations of the design factors absent), the missing
  values are estimated so that the residual sum of squares of the lowest
  stratum is smallest (the next stratum up for what that leaves open, e.g. a
  whole plot), the residual df are reduced, and the completed design is
  analysed by strata. Means, stratum mean squares and the missing value equal
  Genstat's (oats with one sub-plot missing: 113.0; Victory x 0.6 120.7; the
  strata combined in 2.0-dev gave 121.8), Yates' formula for randomized
  blocks is reproduced, and the SEDs are exact (Genstat's are those of the
  complete design, "not adjusted for missing values"; they agree for the
  comparisons the missing plot does not touch). A message recommends REML,
  which uses the information in all strata. Designs that cannot be completed
  to an orthogonal one keep the combination of the strata, with a message.

* **`residplot()` is rewritten with ggplot2 and works for every model class
  predictmeans handles**: `lm`, `aov` (also with `Error()`), `glm`, `gls`,
  `lme`, `lmer`, `glmer`, `glmmTMB`, `gam`, `semireg` fits and other classes with
  `fitted()` and `residuals()` methods. Four plots: residuals vs fitted (with
  a loess smooth), normal Q-Q of the residuals, then by model the random
  effects' Q-Q plot, the autocorrelation of the normalized residuals (`gls`)
  or scale-location, and Cook's distances (`lm`, `aov`, `glm`) or fitted vs
  observed (a calibration plot for a 0/1 response). Poisson, binomial and
  negative binomial models use randomized quantile residuals (Dunn and Smyth
  1996), normal when the model is right. The axis labels of the 1.x plots of
  mixed models were wrong (swapped in the Q-Q plot; raw residuals called
  standardized). `interactive = TRUE` shows the plots with plotly (hover for
  each point's row); `plot = FALSE` returns the ggplot objects to change or
  combine. `id` now labels the most extreme points (3 by default) instead of
  asking for clicks.

* **Type III tests no longer depend on the model's contrasts** (`permmodels(type
  = "III")` and its tables). They are the tests of sum-to-zero contrasts, as SAS
  Type 3, computed from the model's own coefficients without refitting. Before,
  as `car::Anova()`, a model fitted with R's default treatment contrasts had
  each main effect tested at the first level of the other factors. Oats with a
  whole plot missing: Variety F 1.28 on 8.26 df and Nitro 37.92, as SAS (were
  1.17 on 22.1 and 12.41). Interactions, and models fitted with sum-to-zero
  contrasts, are unchanged.

* Comparisons of means over empty cells match only the factors whose effects
  the two means share: with `Sample_date/Farm` in the model, two dates are no
  longer matched on farms (each date has its own farm effects), which gave NA
  for pairs that are estimable; two treatments at one date still are. Found
  on the maintainer's pasture data (Sample_date:ExForest: 0 NA pairs, was 11).
* Fixed: `predictmeans()` stopped ("missing value where TRUE/FALSE needed")
  when some pairs cannot be estimated (confounded factors, e.g. a spray volume
  used only with fine droplets) and the df vary by pair (Kenward-Roger,
  Satterthwaite, inner-outer). Those pairs are NA, with NA df; the others are
  given. The same error stopped predictmeans 1.1.1.

* **`glm` models with a known dispersion (Poisson, binomial, negative
  binomial) use z tests** (normal; chi-square for joint tests), as emmeans and
  SAS GLIMMIX; they used t with the residual df, as for `lm`, which is
  conservative: in simulations (`dev/sim-df-glm/`) it rejected 0.3–4.5% of
  true null hypotheses at the 5% level (F tests 0.3–3.0%), z tests 3.6–5.7%.
  `df_method = "residual"` gives the 1.x t tests; `settings$df_method` is
  `"asymptotic (z)"`. Quasi families and Gaussian/Gamma `glm` keep the
  residual df (their dispersion is estimated).

* The Kenward-Roger F tests in the `permmodels()` tables of `lmer` models
  (`test.statistic = "F"`) use the observed information, as `pm_joint()` and
  the rest of the package; they used the expected one, as `car::Anova()`.
  The two agree for balanced data.

* **ML fits of `lme` and `gls` get Satterthwaite df** (from the ML
  log-likelihood), as ML `lmer` fits; they used nlme's df or the residual df,
  which are still `df_method = "containment"`. In simulations of ML `gls`
  fits (`dev/sim-df-ml/`), unstructured covariance: t tests 5.5% (residual df
  6.9%), F tests 6.3–8.8% (9.3–11.7%); AR(1) the same either way. Kenward-Roger
  asked for an ML fit gives Satterthwaite with a warning, as for `lmer`. An ML
  `lme` fit now gives the same df as the ML `lmer` fit (lmerTest).

* **Means over empty cells are compared on the cells both means have.** With
  `weights = "equal"`, a mean that averages over cells without data keeps the
  1.x rule (the average of its observed cells), but two such means average
  over different cells, so their difference also carried the effects of the
  other factors: in simulations (`dev/review-defaults.md`,
  `dev/sim-empty-cells.R`) it rejected 8–78% of true null hypotheses when the
  other factor had an effect. Now a pair with such a mean is compared on the
  cells both means have (4–6% in the same simulations), and the new column
  `over` of `pairs` says which (`"none"`: no cell in common, the pair is NA).
  Example: oats with Victory lost at N = 0.6: 0.6 − 0 is 42.5 (Golden Rain and
  Marvellous) instead of 46.4, and 0.6 vs 0.4 has p = 0.08 instead of 0.03.
  `contrastmeans()` and `pm_joint()` (column `over`) do the same; means,
  and pairs of means without empty cells, are unchanged. The warning now
  names the empty cells and the means concerned, and is no longer given
  where no mean averages over an empty cell (e.g. for the cell means
  themselves).

* New `df_method = "KR-average"` (in `predictmeans()`, `contrastmeans()`,
  `pm_joint()`, `pm_slopes()`, `covariatemeans()` and `df_term()`, for
  `lmer`, `lme` and `gls`): Kenward-Roger with the average information of
  the variance parameters, y'P G_i P G_j P y / 2 (Gilmour, Thompson and
  Cullis 1995), the matrix of Genstat's REML iterations. It gives Genstat's
  REML df (oats with a whole plot missing: Variety 8.75, Genstat 8.7; AR(1)
  with missing values: Group x Time 25.76, Genstat 25.8). Genstat's SEDs
  are the unadjusted ones (`vcov_adjust = FALSE`). The default stays
  Kenward-Roger with the observed information.

* `pm_joint()` without `ctrmatrix` writes each set of contrasts as each
  level against the last (SAS's Type 3 basis). Wald and Kenward-Roger F
  tests are unchanged; the Satterthwaite df of a test with several df depend
  on the basis (Fai and Cornelius 1996) and now equal SAS's (AR(1) repeated
  measures: 26.1 df for Time, was 25.5). New tests against a SAS run with
  AR(1) and missing values: predictmeans' Kenward-Roger equals SAS
  `DDFM=KR(FIRSTORDER)` everywhere and has the df of `KR` and `KR2`;
  Satterthwaite and between-within agree everywhere.

* **`aov()` models with `Error()` strata are analysed by strata**, as
  Genstat's ANOVA does, in `predictmeans()`, `contrastmeans()`, `pm_joint()`
  and `pm_slopes()` (new `R/aovlist.R`). They were refitted as `lmer`
  models, which changed the analysis: when a stratum variance is negative by
  ANOVA, REML fixes it at zero and the treatments were compared with the
  wrong error (tree-improvement Exam 3.1, diameter: SED 1.5 on 75 df, where
  the plot stratum gives 1.074 on 4 df, as Genstat). Now each comparison
  uses the mean squares of the strata it draws on, with Satterthwaite's df
  across strata (Genstat's rule: split plot, 0.583 on 14.69 df); the F tests
  are the stratum F tests; `settings$df_method` is `"multistratum"`.
  Standard errors of single means include the block stratum (Genstat's
  e.s.e., which leaves it out, is the SED divided by sqrt(2)). `residplot()`
  shows the residuals of the lowest stratum (`proj()`). To get the 1.x
  numbers fit the mixed model yourself, e.g.
  `lmer(y ~ trt + (1 | block/plot))`.

* New tests from the examples of *Experimental Design and Analysis for Tree
  Improvement*, against Genstat and SAS runs: nested treatments (Genstat's
  means, which average over the treatments that exist; SAS and emmeans
  weight by the nesting), a split plot (Genstat's SEDs, and its 14.69 df for
  comparisons across strata, equal to predictmeans' Kenward-Roger df), an
  incomplete site-by-seedlot table (SAS LS-means), families as random
  effects (SAS PROC MIXED), trees within plots (Genstat, by strata),
  inoculation on whole replicates crossed with provenances within countries
  (Genstat, by strata: 2, 116 and 31.61-117.16 df) and a clone trial with
  standards and random rows, columns and clones (SAS `DDFM=KR`: means, SEs,
  df and F tests).
* The warning "Missing treatments' combination appeared" is no longer given
  for combinations absent by design (a factor nested in another, such as
  provenances within countries); the means are the same. It is still given
  for combinations missing from the data.

* **GLMMs (`glmer`, `glmmTMB`) get the df of the grouping level at which
  each effect varies** (`df_method = "inner-outer"`, the new default), in
  place of the residual df (n minus parameters). This is nlme's rule
  (Pinheiro and Bates 2000), computed from the design (`R/df-innerouter.R`;
  equal to nlme's `fixDF` for nested random effects) and extended to
  crossed random effects: a treatment applied to whole clusters gets the
  number of clusters minus the treatments, an effect within clusters the
  residual stratum's df. A contrast gets the smallest df of the coefficients
  it uses; the means of a term share the term's df. In simulations
  (`dev/sim-df/README.md`) the residual df rejected 8-15% of true hypotheses
  for between-cluster effects, inner-outer 6-8% (nested and crossed); the
  rest is the Wald standard error with few clusters, for which
  `bootmodels()` is the check. `df_method = "residual"` gives the previous
  df. `"containment"` and `"between-within"` now work for `glmer` too, and
  `"inner-outer"` for `lmer` and `lme`.

* **Kenward-Roger df and adjusted SEs are the default for `lme` and `gls`
  models fitted by REML** (as for `lmer`), in `predictmeans()`,
  `contrastmeans()`, `pm_joint()`, `pm_slopes()` and `covariatemeans()`.
  They were nlme's df (`lme`) and the residual df (`gls`), which in
  simulations rejected 16% of true hypotheses in F tests of unstructured
  repeated measures and 24-27% with 10% of values missing; Kenward-Roger
  4-6% (`dev/sim-df/README.md`). `df_method = "containment"` gives the
  previous df (and, by default, the unadjusted covariance), so 1.x results.
  ML fits keep nlme's or the residual df (with a message); a covariance
  structure that cannot be rebuilt falls back to them with a message.
* `covariatemeans()` gains `df_method` and `vcov_adjust` and follows the same
  defaults: Kenward-Roger df for each point of the curves and adjusted SEs
  for REML fits. It used the unadjusted covariance and, for `lmer`, one df
  per term; `vcov_adjust = FALSE` (and `df_method = "containment"` for
  `lme`, `gls`) give its previous results.

* **Kenward-Roger uses the observed information of the variance parameters**
  (as SAS PROC MIXED `DDFM=KR`), for `lmer` (the default for REML fits),
  `lme` and `gls`. It stays valid with missing values, where the expected
  information (pbkrtest, emmeans) is not (Kenward and Molenberghs 1998). In
  simulations (`dev/sim-df/README.md`) it was never worse, and with
  unstructured repeated measures and 10% of values missing its F tests
  rejected 6% of true hypotheses at the 5% level where the expected
  information rejected 8.5%. Balanced designs give the same results as
  before; with missing values the df and SEs change a little (split plot with
  a whole plot missing: 8.35 df, was 9.25). `df_method = "KR-expected"` gives
  the previous results (and pbkrtest's, emmeans'). The option `"KR-SAS"` of
  the development version is gone: it is now `"Kenward-Roger"`. The tables of
  `permmodels()` keep pbkrtest's version, as `car::Anova()`.

* **One set of inference rules for `predictmeans()`, `contrastmeans()`,
  `pm_joint()`, `pm_slopes()` and `covariatemeans()`** (new internal
  `pm_inference()`, `R/inference.R`): which covariance of the coefficients is
  used, which denominator df, and how they are reported, decided in one
  place. The 39-call `predictmeans()` snapshot and the 33 permutation calls
  are unchanged apart from `settings$vcov_adjust`. Where the functions used
  to disagree they now follow the rule `predictmeans()` used:
  * `lme` models with nlme's df: `contrastmeans()` and `pm_joint()` used the
    smallest df of the term and its marginal terms (and printed a note); they
    now use the term's df, as `predictmeans()` and nlme's `anova()` do. One df
    per term is liberal for some comparisons (e.g. varieties within a nitrogen
    level of a split plot) and conservative for others; Satterthwaite or
    Kenward-Roger df (`df_method =`) give each contrast its own df.
  * `contrastmeans()` on an `lmer` model with a single fixed term gave every
    contrast the term's average df; each contrast now has its own
    Kenward-Roger or Satterthwaite df.
  * `pm_slopes()` with `df_method = "containment"`: the df of the terms with
    the covariate (the smallest), as with `"between-within"`; it used the
    factor's df.
  * The legacy p-value matrix of `predictmeans()` (`pairwise = TRUE`) used
    the mean df of the pairs for `lme`/`gls` with Satterthwaite or
    Kenward-Roger df; it now uses each pair's df, as the `pairs` table (and
    the letters) do.
  * `settings$vcov_adjust` is `TRUE` only when the Kenward-Roger adjusted
    covariance was used (it was `TRUE` for `lm`, `glm` and ML fits too).
  * `pm_joint()` reports nlme's df as `"containment (nlme)"` (was `"nlme"`),
    as `settings$df_method` does; its result has plain row names.

* **`ncore = 1` by default** in `permmodels()`, `permlmer()` (and
  `permglmer()`, `permglmmTMB()`), `permanova.lmer()` and `predictmeans()`
  (it was 3; `bootmodels()` already used 1). Results are the same; scripts
  that relied on three cores for speed should set `ncore`. CRAN and many
  shared machines allow at most 2 cores.

* **`permmodels()` uses Freedman-Lane permutations by default**
  (`method = "auto"`, which chooses the more robust scheme for the model
  class; at present Freedman-Lane for every class). Each term, coefficient
  or pair is then tested with the model without it, so the other terms keep
  their effects; permuting the response (1.x) tests the global null. In a
  simulation study (study 1b, `dev/sim-study/`), with a covariate in the
  model, permuting a GLM's response rejected only 0.6-1.9% of true null
  hypotheses at the 5% level (little power), Freedman-Lane 4.2-6.1%; for
  linear mixed models Freedman-Lane with refits kept 3.6-5.4% in every
  case, and pairs of means 5.2%. The result has no `permlist` of refits but
  can still be given to `predictmeans()` and `contrastmeans()`
  (`permlist = `). Use `method = "raw"` for the 1.x scheme and results.

* **Permutation tests of mixed models decorrelate residuals with the
  symmetric square root of their covariance** instead of the Cholesky
  factor: `permmodels()` for `lme`, `gls` and `lmer` models and
  `permlmer()` (so `permanova.lmer()`). The Cholesky factor depends on the
  order of the data (it treats the first unit of each block differently), so
  results changed when the data were sorted differently, and tests of terms
  that vary within blocks rejected too often: in simulations 6-8% of true
  null hypotheses at the 5% level, increasing with the number of blocks;
  5.2-5.3% with the symmetric root (`dev/permutation-plan.md`, §3.3).
  Permutation p-values of these functions therefore differ from earlier
  versions. The root is computed from q x q matrices (q random effects),
  without forming any n x n matrix, so it is also much faster with crossed
  random effects: 0.11 s instead of 3.9 s for n = 3000, and 21 s for
  n = 20000, where the Cholesky factor took over 30 minutes and 2.9 GB.
  Confirmed with the package functions (1000 data sets each): `permlmer()`
  split plot 5.9%, crossed design 5.4% (6.4% before); `permmodels()` with no
  fixed effects 4.8% (`lmer`, 6.2-7.1% before) and 5.9% (`lme`).

* With a `permlist`, `predictmeans()` and `contrastmeans()` no longer use
  the Kenward-Roger adjusted covariance (`vcov_adjust`): the permutation
  p-value compares the observed t statistic with those of the permuted
  refits, which use the unadjusted covariance, so the observed one must use
  it too. Before, unbalanced REML `lmer` fits compared an adjusted observed
  t (slightly smaller) with unadjusted permuted ones, so p-values were
  slightly too large; balanced designs are unchanged. `vcov_adjust = TRUE`
  given explicitly with a `permlist` gives a warning.

* **Kenward-Roger adjusted standard errors are now the default** for `lmer`
  models fitted by REML, in `predictmeans()` and `contrastmeans()`
  (`vcov_adjust = TRUE`). This matches SAS `DDFM=KR` and emmeans. Standard
  errors, confidence limits, SEDs, LSDs and p-values can differ slightly
  from predictmeans 1.x (e.g. 7.896 instead of 7.887 for an unbalanced Oats
  example); balanced designs barely change. Use `vcov_adjust = FALSE` to
  reproduce 1.x results.
* **glmmTMB is no longer attached** by `library(predictmeans)`; it moved
  from Depends to Imports. Scripts that fit models with `glmmTMB()` need
  `library(glmmTMB)`. lme4 and nlme are still attached (lmerTest: see
  above).
* `permmodels()` gives the same tables (including Satterthwaite df and
  p-values) whether an lmer model was fitted with `lme4::lmer()` or
  `lmerTest::lmer()`.
* `glmer` Poisson models now give back-transformed means as counts (whole
  numbers, never below zero), as `glm` and `glmmTMB` Poisson models already
  did.
* `semipred()` limits are now two-sided at the stated level: the default
  `level = 0.05` gives 95% limits. Earlier versions used `qnorm(1 - level)`,
  i.e. 90% limits with the default; `level = 0.1` gives those limits.
* `predictmeans(letterCI = TRUE)` now works with `atvar`: the CI-overlap
  letters compare the means within each `atvar` group (as in predictmeans
  1.1.2). Before, `atvar` was dropped and the letters compared all means.
  The note under the mean table now says the letters come from the overlap
  of, e.g., 83.4% CIs, and gives the approximate test level (about 0.05),
  instead of "significant level '0.166'". `level` keeps its meaning (it sets
  the CIs). With two `atvar` factors the note is one line
  ("at each level of A:B") instead of two.


## New features

* **Faster `R2_model(method = "nakagawa")`** for `lmer`/`glmer`/`glmmTMB`:
  the random-effect variance is computed with sparse matrices (the model's
  Z stays sparse; G = I (x) vcov as a sparse Kronecker product). 10,000
  observations with 2,000 subjects and random slopes: 136 s -> 0.02 s; same
  values (all.equal at 1e-12). Internal products `A diag(v) A'` are now
  column scalings (`varcomp()`, simultaneous intervals, nlme observed
  information); results unchanged to 3e-15. Standard errors of means and
  curves are `rowSums((K V) * K)` (no m x m product); the permutation and
  robust tests take (X'X)^-1 from the QR they already have (`pm_xtx_inv()`).
  The Wald statistic (L b)' (L V L')^-1 (L b) is computed in one place,
  `pm_wald_quad()`, by all tests (Type II/III tables, F tests,
  Kenward-Roger, permutations), without forming an inverse. For `lme` fits
  whose residual groups are not nested in the random-effect groups, the
  permutation tests build the covariance sparse and work on its independent
  blocks instead of one dense n x n matrix; unused block-matrix helpers
  removed. The covariance square roots of the permutation tests are set up
  in one place (`pm_mer_whiten()`, `pm_mer_perm_parts()`, `pm_nlme_whiten()`)
  for `permmodels()`, `permlmer()` and the Freedman-Lane tests.

* **`PMplot()` and `autoplot(type = "pvalue")`**: the legend now always lists
  every p-value band in order, each with its colour (a band with no tiles had
  been shown without a key, so keys and colours no longer lined up). With
  `atvar` each level is its own square panel titled by the level (before: one
  large grid, mostly empty, with level labels repeated on the axes and no
  name for the groups); `p_valueMatrix` of `predictmeans()` is named by the
  levels of `atvar`. The legend is anchored at its top-right corner inside a
  single matrix of 6 or more rows, else placed to the right, so it no longer
  runs off the plot or covers tiles.

* **Type of tests, one rule everywhere**: `anova()` of `lmer` and `semireg`
  fits, `permmodels()` and `bootmodels()` take `type` as `"I"`, `"II"`,
  `"III"` or `1`, `2`, `3` (any case); other values stop with a clear
  message. `anova()` of a `semireg` fit now has Type I tests (Satterthwaite F
  for gaussian fits, sequential Wald chi-square otherwise).
* **Advice on the type of tests**: with unbalanced data or empty cells,
  `anova()` of `lmer` and `semireg` fits adds a short note on what Types I, II
  and III test and when to use each (and to centre a covariate that is in an
  interaction for Type III); `advice = FALSE` turns it off. `?anova.lmerMod`
  has a new section "Which type of test".
* **`pm_check()`**: printed by section (Fit, Residuals, Variance,
  Distribution, Design, Terms) with a status per row (`!`, `i`, `OK`) and a
  summary line; `summary()` keeps the rows worth a look. New checks:
  dispersion in both directions for Poisson, binomial with trials and negative
  binomial `glm`/`glmer`/`glmmTMB` fits (the row is now "Dispersion (Pearson
  chi-square / df)"; for 0/1 responses and families with an estimated
  dispersion an information row), excess zeros (simulated, fixed seed),
  separation in binomial models, balance of cells, collinearity
  (GVIF^(1/(2 df))), random effects with fewer than 5 levels, and spread of the
  residuals against the fitted values. The result has new columns `section`
  and `status`.

* **`Caschool`**: the California test score data (420 school districts,
  1998-1999; Stock and Watson; as in package Ecdat), the data of the overview
  article's example with several smooth terms, now in the package
  (`data(Caschool)`). Its 1.1.1 and 2.0 models give the same fit
  (`dev/check-smz-migration.R`).

* `semipred()` on generalized fits: the table of the curves has the SE on
  the link scale (`SE`, from which the limits h(eta -+ crit SE) come) next
  to the delta-method SE of the means (`SE_mu`); before, only `SE_mu` was
  given. The bands of generalized fits and of their differences were
  checked against independent calculations (`dev/semireg-golden/
  check-bands-glmm.R`: M. P. Wand's binary example, a Poisson split plot)
  and the gaussian contrast band against Wand's growth-curve script
  (`check-bands.R`): equal to rounding error given the variance
  parameters.

* **Clearer colours in `semipred()` plots, set in one place, and
  `semipred(plot_args = )` to change them.** Each band is drawn first and
  its line on top in a darker shade of the same hue (1.x drew the band over
  the line, which dimmed it): one curve and its slopes in blue, the
  difference of two curves (`contr`) in green as in 1.x, the reference line
  at 0 (1 for ratios) dashed red. Under a difference, and under one slope,
  red bars mark the stretches where the band leaves out the reference.
  Curves by group take a palette that colour-blind readers can tell apart
  (Okabe and Ito; ggplot2's own beyond eight groups); the data are grey and
  half transparent. `plot_args` holds any of `line`, `band`, `diff_line`,
  `diff_band`, `ref`, `alpha`, `linewidth`, `points`, `point_alpha`,
  `point_size`, `palette`, `surface_points`. The difference plots of
  `covariatemeans(contr = )` use the same colours. `ci = FALSE` now also
  leaves out the band of a single curve.

* **`semiboundary()`: the region covered by two-dimensional data** (such as
  longitude and latitude), for `semipred(boundary = )`; and
  `semipred(boundary = TRUE)` uses it on the model's data. The region is
  the closing of the data with a distance d (every place within d of a
  point, shrunk back by d less a small margin), so it follows concave
  shapes, fills small gaps and keeps large empty areas as holes and
  distant clusters as separate pieces; d = 2 x the 95th percentile of the
  nearest-neighbour distances, so it follows the density of the data
  (`mult`, `d` to change it). `scale` puts the covariates on comparable
  scales: `"lonlat"` (longitude shrunk by the cosine of the latitude; found
  from the column names), `"same"` (map coordinates in one unit), `"sd"`
  (two different variables). Holes smaller than the area of 20 data points
  (`min_hole`) are filled. The outline is traced on a grid that gets finer
  with the density of the data: 0.1 s for 150 points, 4 s for 10,000, 9 s
  for 50,000. The help page has three examples with graphs (the scallop
  survey against its original boundary, copper drill holes with three
  values of `mult`, random points with a hole and a separate piece),
  surfaces drawn inside the boundary, and a section of suggestions. With twice the median
  spacing, uniform random designs of 50-1000 points gave 4 pieces and 12
  spurious holes on average; with the 95th percentile one piece and no
  holes, every point inside. On the `scallop` survey it covers 85% of the
  area of the boundary drawn with the original analysis (`scallopBdry`).
  `boundary` may now hold several rings separated by `NA` rows (separate
  pieces and holes); one polygon works as before. Only base R
  (`grDevices::contourLines()`), no new dependency.

* **Tensor products in `semireg()` and `semireg_tmb()`: `t2(x1, x2)`**
  (Wood, Scheipl and Faraway 2013), a surface for covariates on different
  scales, each penalty a random effect with its own variance, the fixed
  terms `x1 + x2 + x1:x2` added, `by = f` for a surface per level; with
  `semipred()`, `predictmeans()`, `anova()` and `varcomp()` as for other
  smooths. It is set up without mgcv's sum-to-zero constraint on the whole
  product, which leaves part of the penalised space in the unpenalised one
  (so the fixed part would not be those terms, and with a random intercept
  the population surface shifted by 0.04 on a test surface); the fit equals
  `gam()` with that basis and its penalties, and `gam()`'s own `t2()`
  without other random effects (tested). `te()` is fitted as `t2()` with a
  message (its overlapping penalties cannot be random effects); `ti()` is
  refused with a message.

* **`smZ()` and `smoothZ` are superseded** (maintainer's decision of
  2026-11-17): they keep working, so that 1.x code runs, but get no new
  features; `?smZ` has the table of their formula equivalents. Every help
  page, vignette and article now writes smooths in the formula, with more
  examples of the semi-parametric system: curves in a mixed model, a
  split-plot design with curves over time, crossed factors (`s(x, f1*f2)`),
  an additive model with a varying coefficient, a basis of your own, binary
  responses, subject-specific curves, counts with zero inflation, AR(1)
  residuals, surfaces (`?semireg`, `?semireg_tmb`, `?semipred`, section
  "More situations" of `vignette("smooth")`). The migration table said
  `smZ(cbind(x1, x2), type = "Ztps")` is `s(x1, x2, bs = "ztps")`: the
  defaults differ (6 and 10 knots per axis), it is `bs = "ztps", k = 6`.
* **New data sets: the data of M. P. Wand's semiparametric regression
  examples** (the maintainer's golden examples): `growthIndiana`
  (subject-specific growth curves, black-white contrast curve), `SBMDfem`
  (bone density by ethnic group, additive mixed model), `ozoneCalif`
  (additive model), `scallop` with `scallopKnots` and `scallopBdry`
  (thin-plate surface inside a boundary), `wageTUnion` (penalised spline
  logistic regression) and `copperKnots` (for `copper`), each with its
  analysis in the formula syntax; `semireg()` reproduces the original
  `lme()` fits (`tests/testthat/test-semireg-golden.R`).

* **`s(x, bs = "user", xt = list(basis = f))`: a basis of your own in the
  formula of `semireg()` / `semireg_tmb()`**, the formula form of a matrix
  in `smoothZ`: `f(x)` (or `f(x1, x2)`) returns a matrix with a row per
  value, its columns get iid random coefficients with one variance, and the
  constant and the covariate are the fixed part, added to the formula
  (`xt$null = "constant"` or `"none"` for less). Prediction evaluates `f` on
  the grid, so `semipred()` (also `deriv`), `predictmeans()`, `by`,
  `s(x, f)` and random curves work. The function is checked before the fit,
  which stops with what is wrong and how to put it right when it fails on
  the data, does not return a numeric matrix with a row per value (also for
  a single value, as at prediction), gives NA or infinite values, gives
  other values on a second call, gives other rows for the same values on
  part of the data (knots or a range taken from the data: prediction would
  use other ones), or has dependent columns or columns in the fixed part; a
  warning when it fails just beyond the ends of the data. With the
  O'Sullivan or Ztps basis it reproduces the `bs = "os"` / `"ztps"` fits
  exactly (tested, both engines).

* **`semipred(deriv = 1)` and `deriv = 2`: slopes and curvatures of the
  fitted curves** along the covariate, with pointwise or simultaneous bands
  and the same df as the curves; with `contr` the difference of two slopes.
  The ranges where a slope is above or below zero (the curve rises or
  falls) are printed and kept in `attr(pred_df, "significant")`. Central
  differences of the whole prediction design, so any basis works; for the
  O'Sullivan basis (`bs = "os"`, `smZ()`) they equal the exact derivatives
  of `ZOSull(drv = )` to 1e-8 (tested). Generalized models: link scale.
  The bands covered the true slope and curvature 0.97-1.00 at the 95% level
  (`dev/sim-semipred-deriv.R`). This replaces `smZ(drv = )` for formula
  smooths.

* **`anova()` of `lmer` fits with df and p-values, without lmerTest**: Type
  III F tests with Kenward-Roger df by default (as SAS `DDFM=KR`),
  `ddf = "Satterthwaite"` (lmerTest's numbers), `type = "II"` or `"I"`
  (sequential, lmerTest's), `ddf = "lme4"` for lme4's own table.
  `anova(m1, m2)` is lme4's likelihood ratio comparison, unchanged. Also for
  gaussian `semireg()` fits (`anova(fit$semer)`). With lmerTest attached as
  well there is no conflict: `lmerTest::lmer()` fits keep lmerTest's
  `anova()` and `summary()`, `lme4::lmer()` fits get this method, and
  `lmerTest::ranova(fit$semer)` still refits a `semireg()` fit with its
  smooth bases (tested).
* **`anova()` of `semireg()` / `semireg_tmb()` fits**: the fixed effects
  (Kenward-Roger F for gaussian, Wald chi-square for generalized fits) and,
  for each smooth term, the likelihood ratio test of its variance being zero
  (refit without it; p-value halved for the boundary, Self and Liang 1987;
  `lmerTest::ranova()` used the full chi-square). For `s(x, f)` the
  deviation block tests whether the levels' curves have the same shape.
* **Formula smooths: each smooth block is scaled as a random intercept**
  before the fit (the same model; only the reported variance of a smooth
  block is on another scale). lme4 then starts near the optimum: an
  `s(x, by = f, id = 1)` fit had stopped at a worse local optimum, and fits
  are faster (growth curves of 2257 rows: 8 s; `lme` takes 31 s).
* **`vignette("smooth")`** is written with the smooths in the formula, with
  a table of the forms, a section on what predictmeans adds (means with
  Satterthwaite df, tests of smooth variances, rate ratios between count
  curves, subject-specific curves) and a table for moving from the
  `smoothZ = list(smZ())` form, which still runs.
* **`varcomp(model, test = TRUE)`: a test of each variance component** for
  `lmer`, `glmer`, `glmmTMB` and `semireg()`/`semireg_tmb()` fits: columns
  `LRT` and `p.value`, each row's hypothesis and reference distribution
  printed below the table. Each row is tested by refitting the model one
  would fit without it: a term dropped, `(1 + x | g)` reduced to `(1 | g)`
  for the slope, covariances set to 0 (`||`, glmmTMB `diag()`), the
  correlation of `ar1()`/`ou()`/`cs()` set to 0 (`homdiag()`). The
  likelihood ratios equal SAS PROC MIXED and Genstat REML runs; the
  boundary mixtures (0.5 chi2(0) + 0.5 chi2(1) for a variance, 0.5
  chi2(k-1) + 0.5 chi2(k) for a slope) equal SAS PROC GLIMMIX `COVTEST`.
  When the tested variance is the only random effect of a gaussian REML fit
  the exact null distribution of the restricted likelihood ratio
  (Crainiceanu and Ruppert 2004) is used: there the mixture was
  conservative (2-3% at the 5% level, the exact test 4.3%); with other
  random effects the "exact" distribution was too liberal (7%) and the
  mixture is used (5.0%) (`dev/sim-vc-test.R`). Rows where the reference
  may be inaccurate (fewer than 6 levels; binary data with fewer than 5
  observations per level) are named in a warning with how to check them.
  `anova()` of a `semireg()` fit uses the same tests for its smooth terms
  (before: always the halved chi-square). `test_method = "bootstrap"`
  gives a parametric bootstrap of each likelihood ratio (responses
  simulated from the model without the component, both models refitted;
  `nboot`, `ncore`), with sequential stopping (a clearly non-significant
  test stops after 20 simulated statistics reach the observed one) and one
  seed per draw (the same p-values with any number of cores); the warning
  points to it. In a simulation of seven designs (`dev/sim-vc-defaults.R`)
  the default was never liberal (0-4.5% at the 5% level); for GLMMs it was
  conservative (binary, clusters of 4: 0.5%; Poisson 4%; negative binomial
  0%), where the bootstrap was nearer 5% (1.5-6%) and added 5-7 points of
  power. For `s(x, f1*f2)` deviation curves every reference was conservative
  (0%), with full power for a real difference in shape. `?varcomp` and
  `vignette("resampling")` say which to use: the default for gaussian models
  and a first look; the bootstrap for GLMMs, small data, flagged rows and
  p-values near the cut-off.
* **`semireg_tmb()` gaussian fits are REML, as documented.** The default
  `REML = TRUE` never reached glmmTMB (the call passed only the arguments
  given), so since 1.x gaussian `semireg_tmb()` fits were maximum
  likelihood, with variance components biased downwards. They are now REML
  and equal `semireg()` (lme4) on the same model. Other families keep
  maximum likelihood (Laplace), as `glmer`, unless `REML = TRUE` is given.
* **`predictmeans()` on gaussian `semireg_tmb()` fits: Satterthwaite df**,
  as for `semireg()`, also with glmmTMB covariance structures such as AR(1)
  residuals (`ar1(tf + 0 | id)`, `dispformula = ~0`). The df equal those of
  the lme4 engine on the same model (to 1e-4). In a repeated-measures
  simulation with AR(1) residuals and no treatment effect, t tests rejected
  5.0% at the 5% level (df 18-49), z tests 5.5% (`dev/sim-semireg-tmb-df.R`). In both
  engines, variance components estimated at zero are left out of the
  Satterthwaite df, as in Kenward-Roger (a log-SD far out on a flat
  likelihood had given df below 1).
* **`predictmeans()` on gaussian `semireg()` fits: t tests with
  Satterthwaite df** instead of normal-based tests. The means at a
  covariate value include the smooths' random coefficients, so the df are
  those of the combination of fixed and smooth coefficients: the prediction
  error variance as a function of the variance parameters (as SAS
  `DDFM=SATTERTHWAITE` for estimates with random effects;
  `pm_sr_satt_ddf()`). In a split-plot design with curves over time the
  treatment means at a time get about 9 df and their differences about 17,
  not infinity. With no treatment effect these t tests rejected 4.6% at the
  5% level, z tests 5.2-6.8% (`dev/sim-semireg-df.R`). For fixed effects
  alone the df equal lmer's Satterthwaite df. Generalized fits keep
  normal-based tests. `anova()`'s tests of the smooth variances are
  conservative: 1-3% rejections at the 5% level with no difference in
  shape (`dev/sim-semireg-lrt.R`).
* **Random curves `(s(x) | g)` in `semireg()`**: the group-specific curve
  model of Durban et al. (2005) and Harezlak, Ruppert and Wand (2018, section
  9.2): `(x | g)` (correlated intercept and slope per subject) plus a spline
  deviation per subject, one variance for all subjects, e.g.
  `height ~ s(age, bs = "os", k = 20) + (s(age, k = 10) | id)`. The curves
  are random effects, so `semipred()` and `predictmeans()` give population
  curves without them; `anova()` tests whether they are needed.
  `s(x, bs = "os", xt = list(knots = , range = ))` and
  `s(x1, x2, bs = "ztps", xt = list(knots = ))` set knots and range.
* **Golden examples** (the maintainer's lme scripts of penalised splines;
  data in `system.file("extdata", "semireg", package = "predictmeans")`):
  additive models, an additive mixed model, thin-plate surfaces with given
  knots, group-specific curves with a black-white contrast curve (as HRW's
  `maleGrowthIndiananlme`). `semireg()` with formula smooths gives the same
  REML log-likelihood and fitted values (to 2e-5 SD) as `nlme::lme`, and
  equals `gam(method = "REML")` where the script used `gamm()` (whose `lme`
  fit stopped short of the REML optimum) or `gam()`
  (`tests/testthat/test-semireg-golden.R`, `dev/semireg-golden/`).
* **`semireg_tmb()` with glmmTMB covariance structures** (`ar1()`, `ou()`,
  `cs()`, `toep()`, `diag()`, `exp()`, ...) next to formula smooths: the
  formula was rebuilt from `findbars()`, which keeps only the bar inside
  such a term, so `ar1(tf + 0 | id)` was fitted as an unstructured
  covariance without a message (78 parameters instead of 2 for 12 times).
  The terms are now kept as written, also in `anova()`'s refits and in
  `bootmodels()`' null model for glmmTMB fits. The covariance of the
  coefficients is computed with the matrix scaled to unit diagonal, so AR1
  residuals with `dispformula = ~0` (or a nugget variance near 0) no longer
  fail as "computationally singular". `semireg()` (lme4, which has no such
  structures) refuses them with a message.
* `semireg_tmb(family = nbinom1)` (a glmmTMB family named without glmmTMB
  attached) failed with "object 'nbinom1' not found" after the engine
  change; the family is found in glmmTMB again, as in 1.x.
* Formula smooths whose covariate has fewer distinct values than basis
  columns (e.g. a depth measured every 5 m), and factor smooths (`bs = "fs"`)
  with subjects of few observations, failed with "singular matrix"; the map
  from the basis to the random effects is now `smooth2random()`'s own
  transformation, exact in these cases.
* **Smooths in the formula of `semireg()` and `semireg_tmb()`**, as for
  `mgcv::gam`, next to fixed and lme4 random terms:
  `semireg(y ~ A + s(x, by = A) + (1 | Block), data = d)`. Each smooth is set
  up by mgcv and split, as in gamm4, into fixed terms and blocks of random
  effects. The fixed terms are added automatically (`x` for `s(x)`,
  `f + f:x` for `s(x, by = f)`, `z + z:x` for a numeric `by`), so they cannot
  be forgotten; terms already written are not doubled.
  - Types: any one-penalty mgcv basis (`tp`, `cr`, `ps`, shrinkage `cs`/`ts`),
    `by` factors (`id =` for one shared variance) and numeric `by`, factor
    smooths `bs = "fs"`, isotropic `s(x1, x2)`.
  - Factor terms inside `s()` give an ANOVA-like split of the curves:
    `s(x, f)` is a common curve plus a deviation curve per level of `f` (one
    variance for the deviations); `s(x, f1*f2)` adds deviation curves for
    `f1`, `f2` and `f1:f2`, a variance each, so `varcomp()` shows which factor
    terms change the shape of the curves; `s(x, f1:f2)` uses the cells;
    `s(x1, x2, f)` does the same for surfaces. Fixed terms `x + f1*f2 + f1:x
    + f2:x + f1:f2:x` are added. `s(x, f)` equals the same model written for
    `lme` with `pdIdent` blocks (Harezlak, Ruppert and Wand).
  - The package's own bases as `bs = "os"` (O'Sullivan, `k` interior knots)
    and `bs = "ztps"`: the same fits as `smZ()` in `smoothZ`.
  - Fits equal `gam(method = "REML")` (fitted values within 3e-5 in 11
    cases), and `semipred()` / `predictmeans()` give `predict.gam()`'s curves,
    means, SEs and curve differences (to 1e-5).
  - Tensor products (`te()`, `t2()`) are not available yet: mgcv's `t2()`
    design could not be split reliably (`dev/review-semireg.md`).
  - mgcv moves from Suggests to Imports.
* New vignette "Checking the model" (`vignette("checking")`): `pm_check()`
  and `residplot()` on a split plot and on overdispersed counts (Poisson, then
  negative binomial), with what the checks do and do not decide. The main
  vignette has a table of the default df by model class (Kenward-Roger for
  REML fits, Satterthwaite for ML fits, inner-outer for GLMMs, z tests for
  Poisson/binomial/negative binomial `glm`, residual df otherwise, strata for
  `aov` with `Error()`), with `"KR-expected"` and `"KR-average"` among the
  options. `dev/benchmarks.R` also times permutation tests and means over
  empty cells.

* New tests against Genstat 23.1 REML (`test-genstat-reference.R`; runs by
  the maintainer, output files in `dev/genstat/`): six analyses of the oats
  split plot with missing plots, an empty cell and scattered missing sub-plots,
  and AR(1) repeated measures with missing values. Variance components,
  predicted means, SEDs (`vcov_adjust = FALSE`), Wald statistics and 17 of 18
  denominator df (`df_method = "KR-average"`) agree; Genstat's F is
  Kenward-Roger's scaling factor times Wald / df. Genstat's means over the
  combinations present equal predictmeans' means over empty cells.

* `pm_check(model)`: a table of checks of a fitted model with a plain note on
  each, for any model predictmeans handles: the fit (singular, convergence),
  outliers (beyond 3, flagged when improbable for normal residuals),
  influence (Cook's distance), normality of the residuals and of each
  random-effect term, equal variances across the levels of each factor
  (Brown-Forsythe), overdispersion of Poisson and binomial models,
  interactions (Type III tests), whether a factor with numeric levels follows
  a straight line (curvature contrasts with the actual spacing, by
  `pm_joint()`), and aliased coefficients. The checks inform; they do not
  simplify the model. `plot = TRUE` also draws `residplot()`.

## Stable result tables

* `predictmeans()` results gain three slots with fixed names and unrounded
  values. `tidy()` (generics/broom) and `as.data.frame()` return them:
  * `means`: one row per mean, with `estimate`, `std.error`, `df`,
    `conf.low`, `conf.high`, back-transformed `response` columns, `group`
    letters, `n` and `estimable`;
  * `pairs`: one row per comparison, with `level1`, `level2`, `by` (for
    `atvar`), `estimate`, `std.error`, `df`, `statistic`, `p.value`,
    `p.adj`, `lsd` and `p.method`;
  * `settings`.
  They are checked against emmeans in the tests. The legacy slots and the
  printed output are unchanged, and the result has class
  `c("predictmeans", "pdmlist")`.
* `coef()` and `vcov()` on a `predictmeans()` result give the means (model
  scale) and their covariance matrix, Kenward-Roger adjusted when the means
  are (equal to emmeans' `vcov()`). Any contrast of the means can then be
  tested with `multcomp::glht()` or `marginaleffects::hypotheses()`, e.g.
  `hypotheses(pm, hypothesis = "pairwise")` (marginaleffects is in
  Suggests; predictmeans registers its `get_coef`/`set_coef`/`get_vcov`
  methods; recent marginaleffects versions also need
  `options(marginaleffects_model_classes = "predictmeans")`).

* `covariatemeans()` and `semipred()` results have the same layout:
  `means`, `slopes` (`semipred(deriv = )`), `pairs` (with `contr`) and
  `settings`, with `tidy()`, `as.data.frame()`, `autoplot()` and `print()`
  methods (`?tidy.pm_curves`). In all of them `conf.low`/`conf.high` are
  pointwise and a simultaneous band is in `adj.conf.low`/`adj.conf.high`,
  as the adjusted limits of `predictmeans()$pairs`; a simultaneous
  `covariatemeans(contr = )` band also gives the response-scale
  `response.adj.conf.*`.

## Plots and summaries from the result tables

* `autoplot()` for `predictmeans()` results gives ggplot objects that work
  in Shiny, reports and `plotly::ggplotly()`:
  * `type = "means"`, with confidence limits, half-LSD bars or no bars;
  * `type = "pvalue"`, a heatmap of the adjusted pairwise p-values in the
    colour bands of `PMplot()`, one panel per `atvar` level;
  * `type = "response"`, the back-transformed means.
* `summary()` prints the means with a footer stating the model and df
  method, the SED and LSD ranges, the p-value method and adjustment, what the
  letters mean, and the covariate values used.
* Both read only the `means` and `pairs` tables: they compute nothing new,
  open no graphics device and print nothing unless printed.

## Supporting new model classes

* `Kmatrix()`, `predictmeans()`, `contrastmeans()` and `covariatemeans()`
  now get what they need from a model through six exported generics:
  * `pm_coef()`, `pm_vcov()`: estimates and their covariance;
  * `pm_basis()`: design matrix for new data;
  * `pm_data()`: the fitting data;
  * `pm_df()`: df for each contrast;
  * `pm_linkinv()`: inverse link.

  The defaults work for any class with the usual `coef`, `vcov`, `terms`,
  `df.residual` and `family` methods. Supporting another class means writing
  methods for these generics only (see `?pm_coef`), and model classes
  predictmeans doesn't know are no longer rejected. Built-in classes behave
  exactly as before.
* Ordered factors keep their contrasts in the reference grid even when a
  model class stores no contrasts.

## Named contrasts

* New `specify_contrast()` writes contrasts with level names instead of
  counted columns, e.g.
  `specify_contrast(Kmatrix(fm, "A:B"), a = (`x:b1` + `y:b1`)/2 - `z:b1`)`.
  The result goes straight into `contrastmeans(ctrmatrix = )`. It checks
  that the weights sum to zero (unless `.zero_sum = FALSE`) and that no
  missing or non-estimable mean is used.
* `contrastmeans()`:
  * accepts a contrast matrix whose columns are named by level, in any order
    and for a subset of levels;
  * keeps the contrast names in its result;
  * gains `weights`.

## New options

* `permmodels(method = "freedman-lane")` for `lm` and `aov` models: each
  term (and coefficient) is tested by permuting the residuals of the model
  without it and adding them back to that model's fitted values (Freedman
  and Lane 1983). Use it when a covariate with extreme values is related to
  the tested term: in a simulation study (`dev/sim-freedman-lane.md`)
  permuting the response then rejected 6-7% of true null hypotheses at the
  5% level, Freedman-Lane 4-5%; in other designs the two agreed. The
  statistics come from QR projections of blocks of permuted responses, with
  no refits (4999 permutations of a 1000-row model with 16 tests take about
  11 seconds on one core). Weights and offsets are allowed. `permlist` is
  `NULL`; instead the result has a component `perm` (what is needed to test
  any comparison with the same permutations), and the whole result can be
  given to `predictmeans()` and `contrastmeans()` (argument `permlist`):
  each pair or contrast is then tested by Freedman-Lane permutations of the
  model in which that comparison is zero, so its p-value does not depend on
  the other means. The default, `method = "raw"`, is unchanged. For mixed models with such a covariate
  the help page recommends the Kenward-Roger or Satterthwaite F test: the
  raw scheme was slightly liberal there (6.3%), the F test kept 5%.

* **`permmodels(method = "freedman-lane")` for mixed models, GLMs and
  GLMMs** (`lmer`, `lme`, `gls`, `glm`, `glmer`, `glmmTMB`). Linear mixed
  models: the model without the tested term is fitted, its decorrelated
  residuals permuted and added back, and the model refitted to each
  permuted data set (one set of refits per term; pairs and contrasts get
  one set for their family); the statistics are the model's Wald t and F
  (unadjusted covariance). `refit = FALSE` fixes the covariance of the data
  at the fit instead (decorrelated least squares, no refits, much faster,
  but liberal when the variance parameters rest on few units: for the
  whole-plot factor of a split plot 8.6%, 7.2%, 6.0% and 5.6% with 6, 12,
  24 and 48 blocks, against 5.0%, 6.2%, 5.4% and 4.6% with refits; 6.2% for
  whole-plot pairs with 6 blocks). The help of `permmodels()` says when
  `refit = FALSE` is enough (error df of the tested terms above about 100). GLMs: the V-fixed version on
  the working (link) scale, with the dispersion estimated from the working
  residuals; GLMMs: the working linear mixed model, refitted to each
  permuted working response (or V fixed with `refit = FALSE`). Terms (types I, II, III), coefficients, and pairs and
  contrasts in `predictmeans()`/`contrastmeans()` all use the same
  permutations. `glmer` and `glmmTMB` models can now be given to
  `permmodels()` (Freedman-Lane only).

* **Confidence limits of pairs and contrasts**, also by permutation. The
  `pairs` table of `predictmeans()` gains `conf.low` and `conf.high` (limits
  of each difference at `level`), and `contrastmeans()` tables gain
  `lower.CL` and `upper.CL` (new argument `level`). With a `permlist` they
  are permutation-t limits: estimate +- c SE with c the critical value of
  the permutation test (the k-th largest permuted |t|, k = floor(level
  (nperm + 1))), from the same permutations; with a max-|t| adjustment
  (`adj = "tukey"`, `"mvt"`, `"westfall"`) c comes from the largest |t| of
  the family, so the limits are simultaneous (a permutation version of
  Tukey's intervals). The `lsd` column with a `permlist` is now this
  permutation LSD (it was 2 SED), and so are the ratio limits for log and
  logit models.

* `contrastmeans(joint = TRUE)` also tests all the contrasts together: the
  F test of `pm_joint()` (Kenward-Roger or Satterthwaite df for `lmer`,
  nlme's df for `lme`, the residual df otherwise; contrasts that are linear
  combinations of others are dropped), and with a `permlist` a permutation
  p-value of the joint Wald F from the same permutations. The result gains
  a third component, `Joint F test of the contrasts`.

* `permmodels(robust = TRUE)` for `lm`, `aov` and `glm` models whose error
  variances are unequal while the model assumes them equal:
  heteroscedasticity-robust statistics (HC3 sandwich t and Wald F;
  DiCiccio and Romano 2017), with the signs of the reduced model's residuals
  flipped at random instead of permuted (a wild bootstrap), so each residual
  keeps its own variance. In a simulation with group SDs 3, 1, 1 the usual
  and permutation F tests rejected about 20% of true null hypotheses at the
  5% level; robust permutations 6-9%, sign flips less (see
  `dev/sim-perm-robust.R`). Type II F values equal
  `car::Anova(white.adjust = "hc3")`. Pairs and contrasts from the result
  use the robust t, and their confidence limits use robust standard errors.
  The `perm` component of `permmodels()` results now prints a one-line
  summary instead of its contents.

* New `permstats()`: from the permutations kept by `permmodels()`
  (Freedman-Lane), for each term and coefficient a standardised effect size
  (observed statistic against the mean and SD of the permuted ones) and a
  check of the parametric test: its p-value and `param.size`, the proportion
  of permuted data sets (no effect of the term) in which it rejects at
  `level` (residual, Satterthwaite or nlme df; Wald chi-square for GLMMs).

* New `permcombine()`: nonparametric combination of permutation tests made
  with the same permutations, e.g. one model fitted to several responses on
  the same units (same `seed`, `nperm`): for each term, a combined p-value
  (Fisher or Tippett) and min-p adjusted p-values over the responses, with
  their correlation kept.

* New argument `vcov` in `predictmeans()`, `contrastmeans()`,
  `pm_slopes()` and `pm_joint()`: another covariance of the coefficients
  for the standard errors, tests and limits. For `lm`, `aov` and `glm`,
  `vcov = "HC0"` to `"HC3"` (heteroscedasticity-consistent; equal to
  `car::hccm()` and to `sandwich::vcovHC()`) or `vcov = ~ cluster`
  (cluster-robust CR1, as `sandwich::vcovCL()`), with no new dependency;
  for any model a covariance matrix or a function of the model (for mixed
  models e.g. from clubSandwich). The df stay the model's. Means, pairs and
  slopes equal emmeans with the same covariance (`vcov. =`). The `settings`
  table records it (`vcov`). With a `permlist` it is not used (see
  `permmodels(robust = TRUE)`).

* Singular `lmer`/`glmer` fits (a variance component estimated as zero, or
  a correlation as +-1) are noted by `predictmeans()` and `contrastmeans()`
  (SAS's "G matrix not positive definite") and recorded in
  `settings$singular`. Adjusted p-values use each pair's own df, as SAS
  `ADJDFE=ROW` (now tested and documented).

* `glance()` (generics/broom) of a `predictmeans()` result: one row with
  the term, numbers of means and pairs, df method, adjustment, covariance,
  SED range and mean LSD. `options(predictmeans.plot = FALSE)` turns the
  plots off by default (scripts, reports, pipelines). The examples of
  `?predictmeans` start from the `means`, `pairs` and `settings` tables.

* SAS validation: the tests compare every variance component, LS-mean,
  difference and Type 3 test of 16 SAS PROC MIXED runs (split plot,
  sub-plot or whole plot missing, unstructured repeated measures; containment,
  between-within, Satterthwaite and Kenward-Roger df) with predictmeans
  (`tests/testthat/test-sas-reference.R`).

* `df_method = "between-within"` (SAS `DDFM=BETWITHIN`) in
  `predictmeans()`, `contrastmeans()`, `pm_joint()`, `pm_slopes()` and
  `df_term()`, for `lmer`, `lme` and `gls` models: effects constant within
  subjects get the between-subject df, the others the df of their
  subject-by-effect interaction; with an unstructured covariance
  (`gls` with `corSymm`) every effect gets the between-subject df. Equal to
  SAS PROC MIXED on the split plot (Variety 10, Nitro 15, Variety x Nitro 30,
  29 with a plot missing) and the unstructured repeated measures (10). As
  for containment, the unadjusted covariance is used unless
  `vcov_adjust = TRUE`. `pm_slopes()` with containment df now also uses the
  unadjusted covariance by default, as `predictmeans()` does.

* Kenward-Roger with the observed information of the variance parameters,
  as SAS PROC MIXED `DDFM=KR` (computed in closed form); since 2026-11-13
  this is `df_method = "Kenward-Roger"` and the expected information
  (pbkrtest, emmeans) is `"KR-expected"` (see the first entry). Same results
  in balanced designs; with one plot missing in the split plot of the SAS
  reference run the observed information reproduces SAS's df and SEs (e.g.
  9.79 and 31.3, where the expected gives 9.87 and 31.46). With `"between-within"`, `"containment"` and
  `"Satterthwaite"`, every df of that SAS run now agrees with SAS.

* `df_method = "Satterthwaite"` for `lme` and `gls` models, with any
  correlation and variance structure, in `predictmeans()`,
  `contrastmeans()`, `pm_joint()` and `pm_slopes()`: the covariance of the
  data is rebuilt from the fit (checked against `vcov()`), and the
  Satterthwaite df use the Hessian of the REML log-likelihood, as SAS does.
  For the unstructured repeated measures of the SAS reference run, the df
  are 10 to 10.2 as SAS gives, where the residual df (the default for
  `gls`) are 30. `"Kenward-Roger"` and `"KR-expected"` give Kenward-Roger df,
  F tests and adjusted standard errors for these models too (numerical
  derivatives of the data covariance; the second-derivative term is left
  out, so the result does not depend on nlme's parameterisation and equals
  SAS DDFM=KR for variance components and unstructured covariances): the
  SAS run's KR F tests (Time 1616.03 with 9 df) are reproduced, and `lme`
  equals `lmer`'s Kenward-Roger. The default for `lme` and `gls` is
  unchanged.

* Equivalence tests: `predictmeans(equivalence = d)` (or
  `c(lower, upper)`) adds `p.equiv` to the `pairs` table, the TOST p-value
  (two one-sided t tests; below `level`, the difference lies within the
  margins), equal to emmeans' `test(..., side = "equivalence")`;
  `contrastmeans(equivalence =)` adds it to the contrast table. The margins
  are on the scale of the comparisons and are recorded in `settings`.

* Back-transformed means for GLMMs and transformed responses:
  `predictmeans(bias_adjust = TRUE)` gives h(eta) + sigma^2 h''(eta)/2,
  the mean over the population of random effects (default sigma: the SD of
  the random intercepts, plus the residual SD for a transformed response),
  and `average = "response"` back-transforms the cells of the reference
  grid before averaging them (the mean of the response, e.g. a mean count),
  both with delta-method SEs; equal to emmeans' `bias.adjust` and
  `regrid()`. They change only the `response` columns of `means`; the
  settings record them (`bias_adjust`, `average`).

* **Permutation Tukey and Westfall-Young adjustments.** With a `permlist`,
  `predictmeans()` and `contrastmeans()` take `adj = "tukey"` (or `"mvt"`):
  each comparison's |t| is compared with the largest |t| of its family in
  each permuted data set (single-step max-|t|, the permutation version of
  Tukey's test), and the new `adj = "westfall"`: the same step down
  (Westfall and Young 1993), uniformly more powerful. Families are all the
  pairs, or the pairs within each `atvar` level, or the rows of a contrast
  matrix. They use the correlation between the comparisons, so they are
  more powerful than Holm or Bonferroni. For the nitrogen pairs of the Oats
  example the permutation Tukey p-values agree with Tukey's to within 0.005.
  Before, these adjustments were not available with a `permlist`, and
  `contrastmeans()` ignored `adj` when given a `permlist`; now it applies it.

* **`permlmer()` tests GLMMs** (`glmer` or `glmmTMB` models; also as
  `permglmer()` and `permglmmTMB()`), random effects and fixed effects. By
  default counts and binomial data with several trials are permuted on the
  working (link) scale: the H0 model is linearised (working response and
  variances, the covariance of the data also having the random effects,
  as in `R2_glmm()`), the decorrelated working residuals are permuted, and
  the statistic is the likelihood-ratio statistic of weighted linear mixed
  models of the working responses. 0/1 responses use randomised quantile
  residuals mapped back to 0/1 and GLMM refits (`method = "quantile"`). In
  the simulation study (`dev/sim-study/`) the working scale kept the 5%
  level for counts and binomial data with trials (4.6-5.9%) and was much
  more robust than the usual likelihood-ratio test with overdispersed counts
  (9.8% against 63%); for 0/1 responses with rare events it failed (36%),
  and the quantile method kept the level (5.6-6.2%). glmmTMB families:
  poisson, binomial, nbinom1, nbinom2, Gamma, gaussian, beta (no zero
  inflation or dispersion model).

* `permanova.lmer()` also tests the terms of `glmer` models (each term by
  `permlmer()` on the working scale), and builds the reduced models where
  the model was fitted (it used `update()`, which looks for the data in the
  wrong place when the model was fitted inside a function).

* `permmodels()` and `permlmer()` (so `permanova.lmer()`) take a matrix of
  permutations, `perms`, e.g. from `permindex()`: permutations within
  blocks or of whole plots, for tests that permute only as the design
  allows (randomisation tests). With `method = "freedman-lane"` the same
  permutations are used for pairs and contrasts in `predictmeans()`.

* New `bootmodels()`: parametric bootstrap p-values for the terms and
  coefficients of `lmer` and `glmer` models, simulating from the model
  without its fixed effects (global null) and refitting. Its result can be
  passed to `predictmeans()` and `contrastmeans()` as `permlist`, giving
  bootstrap p-values for pairwise comparisons and contrasts (`p.method`
  `"bootstrap"` in the `pairs` table).

* `semipred(simultaneous = TRUE)` gives simultaneous confidence bands over
  the whole curve(s), and over difference curves with `contr` (Ruppert,
  Wand and Carroll): the critical value is the quantile of the largest
  standardised deviation from 10,000 draws, with a fixed seed so results
  repeat (the user's random numbers are left alone).

* `predictmeans()` accepts `semireg()` fits: the means of a factor term
  include the smooth terms (fixed part plus the smooth's random effects,
  as `semipred()`), at the covariates' means or at named `covariate`
  values, with pairwise comparisons (normal-based, any `adj`), letters,
  and `coef()`/`vcov()`. The result holds the `means`, `pairs` and
  `settings` tables. `semipred()`'s design step is now an internal
  function shared by both (its output is unchanged).

* New `R2_model()`: R-squared of a mixed model as numbers (class
  `"pm_r2"`, printed as percentages). `method = "piepho"` (default) gives
  the values of `R2_glmm()` as proportions; `method = "nakagawa"` gives
  Nakagawa and Schielzeth's marginal and conditional R-squared, with
  random slopes as Johnson (2014), for gaussian and binomial models
  (sleepstudy: 0.279 and 0.799, as `performance::r2_nakagawa()`).
  `R2_glmm()` is unchanged.

* New `pm_slopes()`: the slope of a numeric covariate within each level of
  a factor term, with SEs, df, confidence limits and tests, and pairwise
  comparisons of the slopes (any `adj`). Equal to emmeans' `emtrends()`
  (Kenward-Roger for `lmer`); for `poly()` or splines the slope is taken
  at `at` (default: the covariate's mean) by a central difference.

* Response scale: when the means are back-transformed (non-identity link
  or `trans`), the `means` table has `response.std.error` (delta method,
  equal to emmeans with `type = "response"`). For a log link or
  `trans = exp`, the `pairs` table has the ratio of the means with its
  confidence limits (`ratio`, `ratio.conf.low`, `ratio.conf.high`); for a
  logit link, the odds ratio (`odds.ratio`, ...). The limits use the same
  df as the differences.

* New `pm_joint()`: F tests of sets of contrasts among the means of a term.
  With `by`, the means are compared within each level of the `by`
  factor(s), as SAS `SLICE` (e.g. nitrogen within each variety); with
  `ctrmatrix`, any set of contrasts is tested together. For `lmer`: the
  Kenward-Roger F test equal to `pbkrtest::KRmodcomp()`, or Satterthwaite
  equal to `lmerTest::contest(joint = TRUE)`, or containment df; nlme df
  for `lme`; residual df otherwise.

* New `contrast_family()` builds the standard families of contrasts among
  the means of a term for `contrastmeans()`: `"pairwise"`,
  `"revpairwise"`, `"trt.vs.ctrl"` (Dunnett; exact with `adj = "mvt"`),
  `"consec"`, `"poly"` (integer orthogonal polynomials), `"eff"` and
  `"del.eff"`, optionally within each level of `by` factors. Coefficients
  and names are emmeans'; results through `contrastmeans()` equal
  emmeans' `contrast()`.

* New `adj` methods in `predictmeans()` and `contrastmeans()`: `"sidak"`,
  `"scheffe"` and `"mvt"`, as in emmeans (equal to emmeans' p-values for
  sidak and scheffe; within 1e-3 for mvt). `"mvt"` is the single-step
  multivariate t adjustment, the exact counterpart of SAS
  `ADJUST=SIMULATE`; it needs mvtnorm (Suggests), uses a fixed seed so
  results repeat, and leaves the user's random numbers as they were. The
  Scheffe rank is the number of means - 1 for pairs (within each `atvar`
  group) and the rank of `ctrmatrix` in `contrastmeans()`. With `permlist`
  only `"sidak"` of the three is allowed.

* `Kmatrix()`, `predictmeans()` and `covariatemeans()` gain
  `weights = c("equal", "proportional", "outer", "cells", "flat")`, which
  sets how the cells of the factors not in `modelterm` are weighted.
  `"proportional"` uses the observed frequencies, the same for every mean,
  like SAS `LSMEANS / OM`. The definitions are emmeans', and the results
  match emmeans. The default `"equal"` is unchanged.

* `predictmeans(vcov_adjust = TRUE)` and `contrastmeans(vcov_adjust = TRUE)`:
  for `lmer` models fitted by REML, standard errors use the Kenward-Roger
  adjusted covariance (as SAS `DDFM=KR` and emmeans do) to go with the
  Kenward-Roger df. The default keeps the earlier, unadjusted standard errors.
* `predictmeans()` and `covariatemeans()` pass `cov_reduce` and `exclude` on
  to `Kmatrix()`. For example, `cov_reduce = "average"` gives `gam` means
  adjusted for a spatial smooth.

## Bug fixes

* Simultaneous bands of `semipred()` with t limits: the critical value
  took each point's chi-square by the Wilson-Hilferty approximation, which
  made it up to 0.8% too large at small df (df 8, against
  `mvtnorm::qmvt()`); it now uses the exact quantile transform. Checked
  against mvtnorm for df Inf, 30 and 8 (`dev/check-sim-crit.R`: within the
  Monte Carlo error, about 0.3% with the default 10,000 draws). The
  smoothing-parameter correction (`unconditional = TRUE`) was checked
  against mgcv's (`dev/check-uncond-mgcv.R`: SEs equal to 0.1% gaussian,
  0.5% Poisson), and the bands of `covariatemeans()` against emmeans
  (`dev/check-covariatemeans-bands.R`).

* **`semireg_tmb()` fits with zero inflation: bands and SEs were too
  narrow.** The covariance of the fixed and smooth coefficients used the
  working weights of the count part alone, which treat every zero as a
  count: SEs of the fixed effects were 5-22% too small (an example with 30%
  extra zeros), and so were the bands of `semipred()` and the SEs of
  `predictmeans()` on the fit. For zero-inflated fits the covariance is now
  the inverse of the block of TMB's joint precision for those coefficients
  (given the variance and zero-inflation parameters), the exact one; for
  other fits the two were already equal.

* **glmmTMB fits with zero inflation: the means were those of the
  conditional (count) part, mu, without saying so.** `predictmeans()`,
  `covariatemeans()` and `semipred()` (also on `semireg_tmb()` fits) give
  mu, as emmeans and `predict(type = "conditional")` do, not the overall
  mean (1 - pi) mu; the two can order treatments differently when the
  probability of an extra zero differs (a Poisson example: conditional
  means 4.80 and 5.94, overall means 4.00 and 3.83). A message now says
  which, `settings$component` is `"conditional"`, and the help pages have a
  section "Zero inflation (glmmTMB)". `predictmeans(mean_type =
  "overall")` gives the overall means (1 - pi) mu, with SEs from the joint
  covariance of the conditional and zero-inflation coefficients, averaged
  over the cells of the grid, and their ratios in `pairs`; equal to
  glmmTMB's `predict(type = "response")` and to emmeans with `component =
  "response"` (means and SEs). `mean_type = "conditional"` stays the
  default (the maintainer's decision of 2026-11-17); for models without
  zero inflation the argument has no effect. `covariatemeans()` and
  `semipred()` (also on `semireg_tmb()` fits) take `mean_type` too: curves
  of overall means with bands exp(log m -+ crit SE), and with `contr` their
  ratios and differences; equal to glmmTMB's `predict(type = "response")`
  and to emmeans with `component = "response"` (curves, SEs, differences
  and their SEs).

* `semipred()` and `predictmeans()` on `semireg()` fits stopped with "Can't
  find the variable(s) ..." when a random curve `(s(x, ...) | g)` or a
  `t2()` term had an object of the session in its arguments, such as
  `xt = list(range = rg)` or `k = kk`: those names were taken for data
  columns. Only the covariates, `by` and the group are now (as for `s()`
  already).

* **Gaussian `semireg()` fits moved a little each time their df or
  variance components were computed.** lme4 maps the fitted model's theta
  into the deviance function that the fit keeps; the Satterthwaite df
  (`predictmeans()` on the fit, `anova()`), `varcomp()` and `unconditional
  = TRUE` evaluate that function at nearby points and then reset it to the
  model's theta, which by then was the last of those points. Each call
  moved the variance parameters by about 1-3% (Block's theta 1.66 -> 1.60
  -> 1.56 in a split-plot example) and with them `vcov()` of the fit, so
  the second `predictmeans()` call gave other df than the first. The fit
  now keeps its own copy of theta and the deviance function is reset from
  copies made before it is evaluated; repeated calls give the same results
  (tested). The first call on a fit was right before too.
* Refits inside `permmodels()`, `permlmer()` and the other functions that
  refit a model failed for models fitted inside a function with the formula
  or family given as a variable (e.g. `fit <- function(f, d) lmer(f, data =
  d)`): the variable was looked up where the model was fitted, and not
  found (or, for `family`, the function `family()` was found). The refits
  now use the model's formula and family objects. Also, raw permutations of
  `lmer` models took the variable names from the call (`lmer(f, ...)` gave
  a column `f`).

* `permmodels()` for `lmer` models, type I: the observed table was
  lmerTest's type III table (its `anova()` default) while the permuted
  statistics were sequential F statistics from lme4, so in unbalanced data
  the p-values compared different statistics (e.g. F 3.64 against 3.99 for
  the same data). Now the table is lmerTest's type I table and the permuted
  refits compute the same type I F (Wald tests of the same hypotheses).
  Balanced data are unchanged.

* `R2_glmm()` (and `R2_model()`) for `glmmTMB` models with families
  `nbinom1`, `nbinom2` and `beta` used the wrong observation-level variance
  (it multiplied by `sigma()^2`, which for these families is not a
  variance), and ignored offsets in all families. For example, a Poisson
  model with an offset gave 67% with glmmTMB and 82% with glmer; now both
  give 82%. A beta model gave 0.08%, now 37%. The variances are those of
  the new working-scale code, checked against `simulate()`.

* `permindex()` returns indices for the rows of the data as given. Before,
  with `block` or `group` it sorted the data first and returned indices
  for the sorted copy, which were wrong unless the data were already sorted
  by block and group (as in its examples). For sorted data and the same
  `seed` the permutations are unchanged. Also: duplicated permutations are
  found with a separator between indices (`1, 12` and `11, 2` were taken
  as the same), whole groups of unequal size can no longer change places
  (that mixed rows of different groups; now an error), and `seed` leaves
  the user's random number stream as it was.

* `permmodels()` for `glm`, `lm` and `aov` models permutes all the variables
  of the response together: `cbind(R, F)` (successes, failures) permuted only
  `F`, so the totals changed; a transformed response such as `log(y)` failed
  even with `data`. `cbind(R, N - R)` was already right and gives the same
  results. When the response's variables are not in the data (e.g. a model
  of `log(y)` without `data`), the error now says so, and a model with
  several responses gets a clear error.

* `permlmer()` (and so `permanova.lmer()`): when the tested variance is
  estimated at 0, the likelihood-ratio statistic is 0 up to optimizer noise
  (e.g. 3e-14). Permuted statistics of 0 then counted as smaller than the
  observed one, giving a small p-value instead of 1. Statistics are now
  rounded to 4 decimals before they are compared. In a simulation study
  (`dev/sim-study/`) this affected 0.1-0.8% of data sets under the null.

* `predictmeans()` and `covariatemeans()` ignored `trans` for `glm` and
  `glmmTMB` models with an identity link: a gaussian `glmmTMB(log(y) ~ ...)`
  with `trans = exp` showed no back-transformed means. `trans` is now used
  whenever the link is the identity; models with another link still use its
  inverse.
* In the back-transformed plots of `predictmeans()` and `covariatemeans()`,
  the data points were not shifted by `transOff` when the response was
  transformed before modelling (e.g. a column holding `log(y + 1)`, with
  `transOff = 1`), so they sat `transOff` above the means.
* `R2_glmm()`:
  * for `glmmTMB` models with correlated random effects, e.g.
    `(Days | Subject)`, the random-effect variance was wrong (84.32% instead
    of the 78.71% that `lmer` gives for `sleepstudy`) and the slope was
    missing from the breakdown. glmmTMB puts correlations on its own scale,
    so the covariance is now built from `VarCorr()`;
  * the breakdown by term split a correlated term's columns into two
    halves instead of by component (`lmer` too). Each component (intercept,
    slope) now gets its own share; the covariance between them is only in
    the random-effect total. Models without correlated terms are unchanged;
  * failed for `glmmTMB` models with random effects in the zero-inflation
    part, or with coefficients dropped as aliased;
  * `over_disp = TRUE` finds the observation-level random effect wherever
    it is in the formula (glmmTMB keeps the formula's order).
* `varcomp()` for `glmer` models:
  * the SEs of the variances were wrong: converting from SDs used the
    derivative 0.5/sqrt(sd) instead of 0.5/sd (0.2845 instead of 0.2280 for
    the `cbpp` example; glmmTMB gives 0.2294), and covariances ignored their
    dependence on the two SDs. `vcov_glmerMod(ranpar = "var")` now applies
    the delta method with the full Jacobian;
  * failed for models with more than one variance parameter, e.g.
    `(Days | Subject)` ("invalid 'row.names' length").
* The `letterCI` help says when CI overlap matches the pairwise tests and
  when it finds fewer or more differences, with a reference (Maghsoodloo and
  Huang, 2010; from the 1.1.2 help).
* Clearer messages for two common mistakes (ideas from James Curran's
  `isValidTerm()` and `adj` check on the `master` branch):
  * a `modelterm` with its factors in another order or letter case:
    `'Variety:nitro' is not a term of the model. Did you mean
    'nitro:Variety'?`; otherwise the message lists the model's terms;
  * a misspelled `adj` lists the valid choices (before, `p.adjust()` gave an
    error that did not mention `"tukey"`). `adj` may be given in any letter
    case, e.g. `"Tukey"` or `"bh"`, in `predictmeans()` and
    `contrastmeans()`. The `contrastmeans()` help no longer lists `"tukey"`,
    which it never supported.
* `residplot()`:
  * failed for `glmmTMB` models with coefficients dropped as aliased;
  * in the "random effects vs fitted" panel of `glmer` and `glmmTMB`
    models with a correlated term, e.g. `(Days | Subject)`, the random
    effects were matched to the wrong columns of Z (`ranef()` lists them by
    component, Z by level).
* `ci_mcp()` stopped when a lower and upper limit were equal (a mean with
  SE 0).
* The internal `model.matrix()` method for `lme` models accepts `data =`.
* `varcomp()` for `glmmTMB` models gave wrong confidence limits (the upper
  limit could be below the estimate), read correlation parameters as log
  standard deviations, and had no residual variance. It now gives the same
  table as for `lmer`: the variances and covariances of each term
  (zero-inflation terms prefixed `zi.`), the residual variance of gaussian
  models, delta-method SEs (equal to the `lmer` ones for `sleepstudy`), and
  Wald CIs on the log scale for variances and the Fisher z scale for
  correlations. `ci = FALSE` now works for these models.
* `semireg_tmb()` with `predict_info = TRUE`: the random-effect covariance
  was wrong for correlated terms (same cause as in `R2_glmm()`). A singular
  covariance is detected without computing all eigenvalues, and a system
  that is not positive definite falls back to `nearPD()` instead of failing.
* `contrastmeans()` failed with "non-conformable arguments" for every model
  with a missing treatment combination, even for contrasts that do not
  involve it. It now works, and stops with a clear message only when a
  contrast uses a mean that cannot be estimated.
* Tukey-adjusted p-values within `atvar` levels used the number of pairs
  instead of the number of means. With 4 means per level, Tukey was computed
  for 6 means, so p-values were too large (0.350 instead of 0.197 in the Oats
  example). For `lmer` models they also used one averaged df instead of each
  pair's df. Both now match emmeans.
* `predictmeans()` failed for every `lmer` model with a missing treatment
  combination ("replacement has 12 rows, data has 11").
* `predictmeans()` failed for `lmer` models fitted by ML (`REML = FALSE`).
  Satterthwaite df are now used for such fits, with a message; `df_term()`
  falls back to Satterthwaite with a warning instead of stopping.
* `permmodels()` and `CookD()` refitted `lme`/`gls` models by re-evaluating
  the model call from inside the package. Data fitted inside a function were
  not found, and a data set with the same name elsewhere on the search path
  could be used silently. For example, a local `Oats` with `nitro` as a factor
  was replaced by `nlme::Oats`, so the permutation tests were for a different
  model. Refits now use the model's own data and check that they reproduce
  its coefficients.
* `Kmatrix()`, `predictmeans()`, `permmodels()` and `CookD()` now find the
  data of `gls` models fitted inside a function; `nlme::getData()` does not.
* `CookD()` failed for every `lmer` model: it refitted with ML and then asked
  for Kenward-Roger df, which needs REML. It now works and agrees with `lme`.
* `permmodels()` failed for `gls` models without a correlation structure.
* `R2_glmm()`:
  * for `glmmTMB` models it now finds data that are not in the global
    environment;
  * `over_disp = TRUE` gives a clear message when the model has no
    observation-level random effect.
* `predictmeans()`:
  * passing two or more of the deprecated `mplot`, `barplot`, `pplot`,
    `bkplot` arguments gave an error instead of a deprecation warning;
  * `trans = NULL` gave an error.
* `contrastmeans()` with `permlist` counted permuted statistics strictly
  greater than the observed one. It now counts "greater or equal" (after
  rounding), as `predictmeans()` does, so both give the same permutation
  p-value for the same contrast.
* `predictmeans()`, `contrastmeans()` and `permmodels()` no longer leave
  `options(scipen = 6)` set after they return; printed results look the same.
* `contrastmeans()` without `ctrmatrix` only opens the contrast editor in an
  interactive session.
* `semipred()` failed ("replacement has 0 rows") on `semireg()` fits whose
  data had a numeric variable not in the prediction grid, such as a numeric
  grouping id in `(1 | idnum)`, because it tried to undo the centring for
  it in the grid too.

## Speed

* Kenward-Roger and Satterthwaite df of `gls` and `lme` fits (the default
  for these models) and `varcomp()` of them: the observed information is
  computed from its formula instead of numerical second derivatives of the
  log-likelihood (numDeriv's Hessian, 1 + 4k(k + 1) likelihood evaluations
  for k variance parameters), and the derivative of the coefficients'
  covariance exactly. Only the pieces of the covariance (`corMatrix()`,
  `varWeights()`, `pdMatrix()`) are differenced. Same df (to 1e-7) on 11
  gls/lme models with every kind of structure, REML and ML; an unstructured
  `gls` with 6 times, 2000 observations and 21 variance parameters: 13.5 s
  -> 2.7 s; small models 3-10 times faster.

* The Satterthwaite df of the curves of `semireg()` fits (`semipred()`,
  `predictmeans()`): central differences instead of Richardson
  extrapolation, and only the block of the inverse mixed-model matrix that
  the curves use (the fixed and smooth coefficients, not the subjects'
  random effects), and the Hessian of the variance parameters computed
  once per fit (cached). On the growth curves of 2257 rows with 130
  subject curves: the difference of two curves with a simultaneous band
  46 s -> 6 s, slopes 23 s -> 3 s. `semipred(contr = )` no longer computes
  the df of the curves it does not report.

* Satterthwaite and Kenward-Roger df for `lme` and `gls` models build the
  covariance of the data as a sparse matrix, block diagonal by subject, so the
  time grows about linearly with the data: an unstructured `gls` with 2000
  observations takes 3 s (was about 70 s), an `lme` random-intercept model
  with 8000 observations under 1 s. Results are unchanged (to 1e-9, the
  accuracy of the numerical derivatives).

* Satterthwaite df (used for `lmer` models fitted by ML, and by
  `df_term(type = "Satterthwaite")`) are computed for all contrasts at once
  from ingredients computed once per model. They equal lmerTest's values,
  about 25x faster for many contrasts (780 pairs: 0.8 s -> 0.03 s), and no
  longer convert the model to lmerTest's class.

* Kenward-Roger computations no longer form or invert the n x n covariance
  of the data. They use the model's low-rank structure (Woodbury identity),
  with the same results as pbkrtest. n = 3,000 takes under 0.05 s instead of
  21.5 s; n = 20,000 takes 0.3 s (previously out of reach).

* Kenward-Roger df are computed for all contrasts at once (identical to
  `pbkrtest::Lb_ddf()` row by row), and the adjusted covariance is computed
  once per `predictmeans()` call instead of once per model term, for the
  means, and again for the pairs. `predictmeans()` on `lmer` models is about
  10-50x faster: Oats split-plot 0.96 s -> 0.09 s; 40 means with 780 pairwise
  comparisons 5.3 s -> 0.1 s.
* `permmodels()` no longer computes Kenward-Roger df for every permutation
  refit (the df were discarded). About 10x faster for `lmer` models
  (99 permutations of the Oats split-plot: 21.8 s -> 2.2 s), with identical
  permutation p-values.
* `permmodels()` and `permlmer()` use a sparse Cholesky factor and
  triangular solves instead of a dense n x n inverse.
* Letter groups (`multcompLetters()`, used for all letters) are much faster
  for many means, with identical letters (checked on 375 random cases):
  100 means 4.1 s -> 0.3 s; 200 means 103 s -> 2.1 s. The "absorb" step now
  only checks the letter columns that changed.
* `permmodels()` on `lmer` models takes the t values of each refit from the
  covariance matrix it already has, instead of calling `summary()`, which
  computed it again: about 15-20% faster (300 permutations of the Oats
  split-plot, type III: 4.3 s -> 3.5 s), with identical results. The nine
  copies of the per-refit code are now one internal function.
* `R2_glmm()` computes its traces without n x n matrices. For n = 4,000 it
  goes from 4.4 s and 529 MB to 0.01 s with identical results; n = 100,000
  now takes 0.02 s.

## Non-estimable means

* Means that cannot be estimated (they depend on aliased coefficients) are
  now NA in every table, with a message naming them; their pairwise
  differences are still shown when estimable. Before, a number that
  depended on the arbitrary choice of aliased coefficient was printed.
  Means over missing cells keep the 1.x rule (average of the observed
  cells, with the "Missing treatments' combination" warning).

## Containment df

* New argument `df_method` in `predictmeans()` and `contrastmeans()` (and
  `type = "containment"` in `df_term()`) for lmer models: `"auto"` (the
  default, unchanged: Kenward-Roger for REML fits, Satterthwaite for ML fits),
  `"Kenward-Roger"`, `"Satterthwaite"` or `"containment"`. Containment gives
  the SAS `DDFM=CONTAIN` df (the smallest rank contribution to [X Z] of the
  random effects containing the term, else the residual df), with the
  unadjusted covariance unless `vcov_adjust = TRUE` is given. For the oats
  split plot this is 10 for Variety and 45 for Nitro and Variety:Nitro; with
  a whole plot missing, 9 and 42. The ranks use M'M, so a split plot with
  n = 6000 and 750 whole plots takes about 3 s.

## Bug fixes found by the refactor

* `predictmeans()` with both `permlist` and `atvar` failed with "undefined
  columns selected". It now gives permutation p-values within each `atvar`
  level.
* Factor levels containing `":"` (e.g. `"Golden:Rain"`) broke the legacy
  pairwise tables: `atvar` failed and the within-factor SEDs and LSDs were
  computed from misread labels (B4). Level labels are now taken from the
  label table, never split from row names.
* A user-supplied `Df` for an lmer model gave NA p-values for all pairs but
  the first ("missing value where TRUE/FALSE needed" when letters were
  computed). The given `Df` is now used for every pair.

## Documentation

* A package logo (`man/figures/logo.png`: the README, the website and the
  package help page) and a workflow chart from the fitted model to the report
  (`man/figures/workflow.png`: the README, `?predictmeans-package` and
  `vignette("predictmeans")`).

* Letter groups, overall and within `atvar` groups, now come from one
  function (`pm_letter_groups()`) that handles unavailable p-values
  (missing levels or non-estimable differences) the same way everywhere.
  Fixes repeated errors in the letters with missing p-values, and an
  error in the mean/SE tables when non-estimable means meet empty cells.

* Pairwise differences are now checked for estimability, not only the
  means: with confounded factors (e.g. one volume used only with fine
  droplets) a difference that depends on a dropped coefficient is NA
  instead of being computed with that coefficient taken as 0. Letters are
  given to the means whose comparisons can be estimated, and the message
  for non-estimable means suggests `weights = "cells"`. Fixes an error
  ("missing value where TRUE/FALSE needed") in the letters.

* `lmerTest::ranova()` on a gaussian `semireg()` fit failed ("object
  'grp_geo' not found"), and its refits would have treated the remaining
  smooth terms as ordinary random intercepts. Gaussian `semireg()` fits now
  have class `semerLmerTest`, whose `update()` refits through `semireg()`
  with the same smooth bases. `smoothZ` may also be a list given by name.
* New data set `copper` (used in the overview article).

* The deprecated plot arguments (`mplot`, `barplot`/`bar`, `pplot`,
  `bkplot`) turned off every plot not given, so `bar = TRUE` gave a NULL
  mean plot. Plots not given now keep their `which.plots` setting, and the
  deprecation warning shows the equivalent `which.plots` call.

* Fixed (regression in this development version): with nested treatments
  and one observation per block cell (e.g. `treat/contcomp` with
  `repl`), means were averaged over structurally empty cells and were
  wrong. Empty cells are now judged on the factors that interact only.
* `atvar` with several factors failed ("Names required") when a group of
  `atvar` levels had only one or no observed level of the other factors,
  or ("replacement has 8 rows, data has 12") when a group had one level.
* Within-`atvar` comparisons: adjusted p-values could be assigned to the
  wrong group or pair when the groups were not in row order (for example
  two `atvar` factors, or empty groups). This came from 1.x. P-values and
  letters are now matched to groups and levels by name.

* The examples of `permmodels()`, `permlmer()`, `permanova.lmer()`,
  `semireg()`, `semireg_tmb()` and `semipred()`, and the `lmer` example of
  `residplot()`, run again (they were commented out). Permutation examples
  use 99 permutations on one core; slow parts are in `\donttest{}`, and
  examples with HRW data run only when HRW is installed. The `semireg_tmb()`
  example no longer passes `resp_scale`, which only `semireg()` has; the
  `sleepstudy` plot uses ggplot2 instead of latticeExtra.
* For AI assistants and scripted use, `inst/llms-context.md` describes the
  result tables (every column of `means`, `pairs` and `settings`), the
  defaults and common recipes (a test checks that it lists every column).
  The README, which pkgdown turns into the site's home page and `llms.txt`,
  now describes the package, its main functions and its vignettes.
* New vignette "Missing cells and non-estimable means": an empty cell in
  the oats split plot (the 1.x averaging rule and its warning, comparisons
  within the observed cells) and confounded factors in a spray trial (NA
  means with estimable differences, `weights = "cells"`, and writing the
  nesting into the model).
* New vignette "Smooth curves in mixed models": `semireg()` and
  `semipred()` on `nlme::Dialyzer`, `ranova()` of the smooth terms,
  pointwise and simultaneous bands, a difference curve, and `predictmeans()`
  on the fit. `semipred()`'s plot title says when the band is simultaneous.
* New vignette "Permutation and bootstrap tests": `permmodels()` and its
  use as `permlist` in `predictmeans()` and `contrastmeans()`, `permlmer()`
  for a random slope, `permanova.lmer()`, and `bootmodels()` for a binomial
  GLMM, with advice on which to use.
* New vignette "Link and response scale": binomial and Poisson GLMs and
  GLMMs and a log-transformed response (`trans = exp`), with response-scale
  means and SEs, odds ratios and ratios, what a back-transformed GLMM mean
  means, and Piepho's vs Nakagawa's R² (`R2_model()`).
* New vignette "Contrasts, joint tests and slopes": the `adj` methods
  (including `"mvt"`), `contrast_family()` (Dunnett, trends), `pm_joint()`
  (slices), `pm_slopes()` and `coef()`/`vcov()` with marginaleffects, on the
  oats split plot. The getting-started and migrating vignettes link to it.
* Three vignettes: "Getting started with predictmeans", "Adjusted R² for
  generalized linear mixed models" and "Migrating from predictmeans 1.x".
* A pkgdown website (built by GitHub Actions and published to GitHub
  Pages), with two longer worked-example articles: an overview of the
  package and experimental design and analysis for tree improvement.
* `semireg_tmb()` works with glmmTMB >= 1.1.12, which no longer stores
  `Lambdat`, `Lind` and `lower` (they are rebuilt when missing).
* `R2_glmm()` failed for gaussian glmmTMB fits (including `semireg_tmb()`)
  with glmmTMB >= 1.1.12, whose dispersion parameter is named `betadisp`;
  the fixed effects now come from `fixef(model)$cond`.
* New data sets `Body_length` and `Poisson_ind` (used in the R² vignette).

## Internal

* `R/defunct.R`: one table of the arguments and functions removed in 2.0 with their 2.0 spelling; `pm_defunct()` stops a call that names one (with the value given, e.g. `level = 0.05` -> `conf.level = 0.95`), `pm_defunct_fun()` is the body of a removed function. A test checks that no removed name can be partially matched to a remaining argument.
* `dev/review-options.md`: inventory of every argument of 1.1.1 and 2.0 (keep, rename, merge, remove) for the clean-up of the options before 2.0.
* Shorter empty-cell messages: the confounding warning (about 450
  characters) now names the two factors and the three ways to state the
  structure in one sentence; the empty-cell warning, the message on
  non-estimable means and the `anova()` heading point to
  `vignette("missing-cells")` / `?anova.lmerMod` for the explanation.
* One helper (`pm_result_table()`, `R/tidy.R`) gives the tables of every
  classed result to `tidy()` and `as.data.frame()` (`predictmeans`,
  `covariatemeans`/`semipred`, `pm_slopes`, `contrastmeans`); the error
  for a missing table reads "There is no 'pairs' table in this result".
  `contrastmeans()` builds its table once and reads the 1.x table from it
  (identical at tolerance 0 in 9 cases: permutations, equivalence, robust
  `vcov`, user `Df`, empty cells).
* The package's own numerical derivatives are in one file (`R/deriv.R`)
  with one rule: central differences with the step c max(|x|, scale),
  c = 1e-5 for first derivatives, 1e-4 for second and 1e-3 for third (the
  usual balance of truncation and rounding error), the scale saying what x
  is (1 for unconstrained variance parameters, 0.01 for lme4's theta, a
  covariate's spread with no location). Five copies with their own steps
  used it before (`semireg()` df, the covariance pieces of gls/lme,
  back-transformations, `pm_slopes()`, `semipred(deriv = )`).
  `semipred(deriv = )` and the second differences keep their steps; the
  first derivatives that stepped 1e-4 now step 1e-5 (more accurate):
  results move by at most 1e-9 relative (the 52 calls of
  `dev/snapshot-predictmeans.R` equal to 1e-12; the df of `semipred()`
  bands 3e-10). The derivative of a
  back-transformation (`trans`) for the response-scale SEs is the same
  function as for the bias adjustment and response-scale averaging (it was
  numDeriv's in one place, central differences in the other; the SEs
  moved by 1e-11). numDeriv
  stays where a derivative is computed once per model (lmer Satterthwaite
  df, equal to lmerTest's; Hessians of lme4 variance parameters;
  `varcomp()`'s delta method).

* `smZ()`: the code that puts back rows with a missing covariate (7
  copies) and splits a basis by the levels of `by` (4 copies) is one helper
  each (`pm_smz_na()`, `pm_smz_by()`); the results of 114 argument
  combinations (every type, `by`, `group`, missing values, knots) are
  identical to before.

* The permutation and bootstrap tests share one engine (`R/perm-engine.R`):
  permutation indices, refits (in parallel if asked), failure counts and
  p-values from statistics rounded before they are compared. `permmodels()`,
  `permlmer()` (so `permanova.lmer()`), `bootmodels()` and the permutation
  p-values of pairs and contrasts in `predictmeans()` and `contrastmeans()`
  use it. Results are unchanged (checked with `dev/snapshot-perm.R` on 33
  calls and `dev/snapshot-predictmeans.R`), with three small differences:
  with `seed`, the user's random number stream is left as it was (as
  `bootmodels()` already did); refits that fail with an error are left out
  and counted instead of stopping the function, the count shown in the note
  under the tables and in attribute `"failures"`; `bootmodels()` also uses
  several cores on Windows.

* The confidence-interval plot uses `geom_errorbar(orientation = "y")`
  instead of `geom_errorbarh()`, which ggplot2 4.0 deprecates; the plot is
  unchanged.

* `1:length(x)`, `1:nrow(x)` and `1:ncol(x)` are now `seq_along(x)` /
  `seq_len()` throughout (idea from James Curran's code in 1.1.2); results
  are unchanged, and empty inputs no longer loop over `c(1, 0)`.

* Help pages are now written with roxygen2: each page's source is the
  block above its function (data sets in `R/data.R`, the package page in
  `R/predictmeans-package.R`), and `man/` is generated with
  `roxygen2::roxygenise(roclets = "rd")`. NAMESPACE is still maintained by
  hand. The rendered pages are unchanged.

* `predictmeans()` is split into stages (setup, estimate, compare, mean table,
  back-transform, plots, assemble). All statistics are computed before any
  plotting, so `plot = FALSE` skips all graphics work. The work of each
  stage is done by functions that take their inputs as arguments and return
  their results, so they can be tested and changed one at a time. Results
  are unchanged.

## Packaging

* James Curran is credited as a contributor (DESCRIPTION now uses `Authors@R`).
* `which.plots` is documented. DESCRIPTION no longer carries CRAN-generated
  fields, and `NeedsCompilation` is "no".
* Each pull request is timed against its base branch on the same runner
  (`.github/workflows/benchmarks.yaml`, `dev/benchmarks-ci.R`): it fails when
  a key timing (means and comparisons of a 1,200-row lmer, empty cells,
  Satterthwaite df, contrasts, aov with missing values, permutation tests,
  residual plots) is more than 1.5 times slower and at least 0.1 s slower.
* GitHub Actions R CMD check on Linux, macOS and Windows, with `--as-cran`,
  and one job that runs the tests as CRAN does (without `NOT_CRAN`: 140 s).
  Release preparation (no release yet): `cran-comments.md` (draft), and a
  reverse dependency check run by hand (`.github/workflows/revdep-check.yaml`,
  `dev/revdep-check.R`: each CRAN package that uses predictmeans checked with
  the CRAN version and with this one).

## Kmatrix() and semipred()

* `Kmatrix()` now builds predicted means from a reference grid evaluated with
  the model's own basis information. It handles covariates that:
  * enter through transformations: `poly()`, `ns()`, `bs()`, `log()`,
    `scale()`, `I()`;
  * appear only inside interactions (`A:x` without `x`, `x:z`);
  * are mgcv smooth terms (`s()`, `te()`, `s(x, by = A)`).
  These cases previously stopped with "subscript out of bounds" or
  "object not found".
* `Kmatrix()` and `predictmeans()` now support `mgcv::gam()`/`bam()` models,
  using the lpmatrix of the smooths. Random-effect smooths (`bs = "re"`,
  `bs = "fs"`) are excluded by default (`exclude` argument).
* New `Kmatrix()` argument `cov_reduce`: fix covariates with any summary
  function (default `mean`, e.g. `median`), or use `"average"` to average the
  predictions over the observed covariate values.
* `Kmatrix()` now also handles:
  * character and logical predictors;
  * `factor(x)` terms in the formula (`modelterm` may be `"x"` or
    `"factor(x)"`);
  * models fitted without a `data` argument;
  * a transformed response together with `data =`.
* `Kmatrix()` returns the reference grid (`refgrid`) and flags non-estimable
  rows in `attr(K, "estimable")`.
* A matrix `covariateV` for several covariates is now used as a set of joint
  prediction points, as documented; previously it was ignored.
* `semipred()` uses `Kmatrix()` on the `semireg` object directly, without
  refitting an auxiliary `lm()`. The smooth basis is averaged over the same
  reference grid as the fixed part. As a result, factors not in `modelterm`,
  including `by` factors of the smooths, are averaged correctly instead of
  causing an error.
* The covariate summary printed by `prtnum = TRUE` now goes through
  `message()`, so it can be suppressed.
* Kmatrix() is faster on large data (about 4-15x on a 20,000-row, 360-cell
  model).
* New tests check that results for every case supported by 1.1.1 are
  unchanged, and compare the new cases with emmeans and mgcv.

## Fewer dependencies

* `pbkrtest` moved from Imports to Suggests. Kenward-Roger adjusted
  covariances, df and F tests are computed by a port of pbkrtest's
  `vcovAdj()` and `KRmodcomp()` that gives the same results in the tests.
  pbkrtest alone brought 11 tidyverse packages (dplyr, broom, tidyr, ...).
  Installing predictmeans now pulls in 56 packages (112 for 1.1.1).

* `car` moved from Imports to Suggests. `permmodels()` computes its Type II
  and III tests itself: lm F; glm LR, Wald and F; lme and gls Wald
  chi-square; lmer Wald chi-square and Kenward-Roger F. They are ported from
  car and equal `car::Anova()` in the tests. Installing predictmeans now
  pulls in 68 packages (112 for 1.1.1).
* `permmodels()` with `type = "II"` now also works for `lm` models with
  aliased coefficients. 1.1.1 stopped with an error from `car::Anova()`.

* `plyr` is no longer used.
* `HRW`, `lmeInfo`, `lmeSplines`, `plotly` and `splines2` moved from Imports
  to Suggests. They are only needed for, respectively:
  * HRW: example data;
  * lmeInfo: `varcomp()` on `lme` models;
  * lmeSplines: `smZ(type = "smspline")`;
  * plotly: `semipred(threeD = TRUE)`;
  * splines2: the splines2 spline types in `smZ()`.
  A clear message asks for the package when such a feature is used.
  Installing predictmeans now pulls in 76 packages instead of 112. This also
  avoids current HRW's requirement of R >= 4.5.
* `HRW::pointsInPoly()` is replaced by an internal copy. It also closes open
  polygons correctly; HRW's version adds a spurious vertex when the last
  vertex does not repeat the first.
* anova() of lmer fits (2026-11-25), from the maintainer's question on the
  tree-improvement article (Exam 8.2, `fm8.7`): (1) the article's model
  `(1 | contcompv:clone)` added one random "clone" for all 20 standard plots
  (clone "0"), confounded with `contcompf` (F 4.8 on 43 df); now
  `(0 + dummy(contcompf, "1") | clone)` = Genstat's contcompv.clone. (2)
  `anova(type = "I")` ignored `ddf` (always Satterthwaite): now
  `pm_lmer_type1()` with Kenward-Roger by default. SAS run
  (`dev/sas/type1-exam8.2.sas`, output PDF): SAS builds Type 1 hypotheses from
  X'X, as lmerTest, and ours equals it with KR (2.05/26.5, 1.48/19.3,
  73.36/255, 16.86/207) and Satterthwaite (1.49, 74.49, 17.25). Genstat's
  "sequentially adding terms" uses X'V^-1X (Wald 8.20, 7.99, 72.66, 51.75,
  reproduced exactly) with KR-average d.d.f.; kept as a documented
  difference: X'X hypotheses depend on the design only, KR assumes a fixed
  hypothesis. (3) Type III: a nested term (factors without a lower-order term,
  `pm_type3_nested_C()`) is tested within the outer levels (3 df, = SAS
  16.86/207); it had 0 df. (4) `pm_design_balance()`: "empty" only for cells
  of interaction terms not absent by design (nested pairs). Test in
  `test-tree-examples.R`.
* Article tree-improvement (2026-11-25): no lmerTest (anova() is
  predictmeans' KR table); introduction and the book (Williams, Matheson and
  Harwood 2002), eda4treeR and Kenward-Roger in the references; p-values of
  the hand-made tables used the F density `df()`, now `pf(lower.tail =
  FALSE)` (5 tables); Example 8.1 by strata with `Error(repl)` (= Genstat,
  the reference test) instead of an lmer refit with a plot term equal to the
  residual (lme4 checks switched off); the seedlot "regression coefficients"
  of Examples 5.1/5.2 were slope differences from the first seedlot (NA for
  it), now slopes scaled to average 1 (= Table 5.7 for the complete table);
  notes for the saturated site x seedlot models. Rendered here without errors.
  Found: `pm_slopes()` gives 0 with SE 0 for a slope that is not estimable
  (sitemean aliased with site) - to fix.
* `pm_slopes()` (2026-11-25): estimability check, the one Kmatrix() uses
  (projection of K(at+h) - K(at-h) on the design's null space,
  `pm_slope_null_proj()`, `pm_estimable_rows()`); non-estimable slopes and
  pairs NA; advice id `nonestimable_slopes`; column `estimable`. Example 5.1
  (`ht ~ site + sitemean*seedlot`) gave the first seedlot 0 with SE 0; pairs
  = coefficient differences. Test in `test-pm-slopes.R`.
* anova() Type I option (2026-11-25, maintainer's request): `type1_basis =
  "fitted"` (`pm_type1_L_fitted()`: rows of chol(vcov^-1) per term, the
  sequential GLS parts) and `ddf = "KR-average"` (Wald/q from the unadjusted
  covariance, KR df from the average information; also for Types II/III in
  `pm_anova_wald()`). Exam 8.2: Genstat's sequential Wald 8.20 7.99 72.66
  51.75 and d.d.f. 26.6 254.0 208.2, and its drop-term table (= Type II,
  column 7.77 on 19.7), reproduced; Genstat prints the drop-term d.d.f. for
  column in its sequential table (19.7; the sequential hypothesis gives
  19.4). Defaults unchanged (= SAS). Test in `test-tree-examples.R`.
* Genstat run of `dev/genstat/type1-exam8.2.gen` (2026-11-25, CADJUST=none;
  the first run centred contcompv, a different model): sequential Wald of
  both orders = `type1_basis = "fitted"` (8.20 7.99 72.66 51.75; 70.34 8.20
  10.32 51.75); dropping = Type II; Genstat prints each term's Type II
  KR-average d.d.f. in every table and order (contcompf 254.0 also when
  first, where its sequential hypothesis gives 254.6). Kept: each test with
  the d.d.f. of its own hypothesis; documented in ?anova.lmerMod. The test
  now reads from this output, not the table pasted in chat.
* Rule no. 1 review of PR #43 (rule1-reviewer agent, 2026-11-25), 10
  findings, fixed: (1) estimability depended on the covariate's units -
  `pm_null_space()` on X with unit-length columns and `pm_estimable_rows()`
  in scaled units, used by Kmatrix(), pm_empty_cells(), the pairs of
  predictmeans() and pm_slopes() (scale 1e-3..1e6 same answer); (2) Type III
  of a factor nested in another only in the data: within it, = G/T
  (`pm_type3_nested_C()` with data nesting), advice `anova_nested_in_data`
  (Type II of G there is not well defined; said so); (3) ML lmer: anova()
  uses Satterthwaite with a message (`pm_anova_ddf()`); (4) balance over the
  combinations that can exist; (5) "agree for the first and last term" ->
  the last term; (6) article: joint regression lines instead of
  covariatemeans() for an aliased covariate (covariatemeans() itself: next
  step); (7) pm_slopes(): no pairs when slopes are equal by the model;
  (8) pm_lmer_tables() uses pm_lmer_type1() (one Type I table);
  permmodels() keeps Satterthwaite (decision of 2026-11-14);
  get_contrasts_type1() left (used by df rules; identical hypotheses);
  (9) Types II/III through pm_try_vcov_kr(); (10) NEWS and article wording.
  Snapshots (5 scripts) identical to main at tolerance 0.
* covariatemeans() estimability (2026-11-25, finding 6 of the review): the
  rows of Kmatrix() carry `estimable`; covariatemeans() ignored it. Now: no
  estimable point -> stop naming the cause and contr = / pm_slopes(); some
  points -> NA (advice `nonestimable_means`, now also for covariatemeans).
  `contr =` differences stay (= coefficient differences, test). Found two
  silent cases in our own tests: test-autoplot-curves.R used
  `site + sitemean*seedlot`, and an Oats model whose factors C, D (by row
  position) were functions of nitro (curves estimable only at mean nitro);
  both tests now use models whose curves exist. Snapshots of
  covariatemeans() and semipred() identical to main.
* heritability(), step 1 (2026-11-25; maintainer's decisions H1-H6 in
  dev/review-heritability.md): `R/heritability.R` for lmer. Pieces from one
  place each: components (VarCorr; SE of the standard form by the delta
  method on pm_lmer_varpar(), as varcomp()), the prediction error covariance
  of the genotype BLUPs (pm_ranef_cov()), vBLUE from the fixed-genotype refit
  (Kmatrix() means, unadjusted covariance). Checks: balanced - standard =
  Cullis = Piepho = Oakey (1e-6; inti::H2cal 0.837 for standard and Piepho);
  unbalanced - Cullis = Henderson's equations by hand (1e-8), Piepho =
  emmeans unadjusted (inti 0.797 uses emmeans's KR covariance, ours 0.7982 =
  Piepho and Möhring's unadjusted), Oakey = mean of the non-zero eigenvalues
  of I - C/s2g (one exactly zero, the genotype mean with the intercept) =
  Cullis for independent genotypes; several environments - the standard form
  by hand. inti's Cullis (0.823 balanced) is an approximation (2 x mean
  conditional variance, covariances ignored). Next: bootstrap SE for the
  mixed-model forms, family and repeatability forms, advice, more classes.
* heritability(), step 2 (2026-11-25): `"family"` ((s2f/rho) / (s2f + terms
  with the family + residual); design terms such as blocks left out of the
  single-plant variance; = by hand 1e-10) and `"repeatability"`; SEs of the
  component forms by the delta method on pm_lmer_varpar() (family SE = 4 x
  repeatability SE for rho = 1/4, checked), logit limits; parametric
  bootstrap for Cullis/Piepho/Oakey (`nboot`, seeds per draw, identical for
  ncore 1 and 2, percentile limits; 50 draws 4.8 s); vBLUE refit takes the
  response as a column (also transformed responses and bootstrap draws);
  advice ids h2_standard_unbalanced, h2_forms_differ, h2_above_one, h2_no_se.
* heritability(), references (2026-11-25): Piepho and Möhring (2007, PDF
  from the maintainer) Example 1, the John and Williams (1995) oats alpha
  design (tests/testthat/_data/john-alpha.csv, from agridat::john.alpha):
  Piepho 0.803 and Cullis 0.809 as published, 0.780 without blocks; the paper's
  Eq. 19 uses REML BLUE variances without KR (= ours; heritable/inti 0.797
  use emmeans's KR covariance). heritable 0.1.0 (CRAN; Suggests) = ours for
  standard, Cullis and Oakey (1e-6). Advice h2_standard_unbalanced now also for
  incomplete blocks (standard 0.840 there). P&M's main proposal, simulated
  response to selection on BLUPs and r2(g, g-hat) (their Eqs. 15-17), is a
  possible later method.
* heritability(), Schmidt et al. (2019, Genetics 212: 991-1008, PDF from the
  maintainer): Piepho form now with the variance components fixed at those of
  the random-genotype fit by default (`pm_h2_vblue_fixed()`: Woodbury form,
  sparse, no refit; 0.808 as Schmidt et al. Example 2), `piepho = "refit"` the
  2007 way (0.803, P&M Example 1); new `"reliability"` (mean r2, Eq. 44) and
  `"simulated"` (P&M Eqs. 15-17 / Schmidt Eq. 41; eigen decomposition of the
  singular Omega, batches of 2000 draws). Every value of Schmidt et al.
  Figure 1 for Examples 1 and 2 reproduced (0.58/0.556/0.578; 0.84, 0.809,
  0.808, 0.809, 0.775, 0.804). Bootstrap draws seeded per draw (also inside,
  for the simulated form): identical for ncore 1 and 2. Two AI summaries of
  the papers sent by the maintainer were checked against the PDFs; errors
  listed in the conversation (Oakey under kinship is low, not high; no
  synthetic simulation studies; P&M Example 3 used a pedigree).
* heritability() and the article (2026-11-25): `within_variance`, `within_n`
  for plot means (single-plant variance s2f + terms + (s2e - s2w/n) + s2w);
  Example 6.2 of the book (tests/testthat/_data/tree/ex6.2.csv): single-tree
  h2 0.1933 (PNG, page 104) and 0.2638 (all provenances, page 107) = the book's
  calculation (eda4treeR's code), s2f 0.2584 and 0.3514; new article section
  "6.2 Example 6.2" (single tree, family means, all provenances). Genstat run
  1 of dev/genstat/heritability.gen: components and the BLUE variance (2.212,
  refit) agree; A1 to rerun (METHOD=Fisher for SEDs of BLUPs; VHERITABILITY
  without PRINT=*).
* Genstat run 2 of heritability.gen (2026-11-25): average variance of
  differences of the BLUPs 1.760 (ours 1.75987) and VHERITABILITY's
  generalized heritability 0.7988 (= our Cullis and Oakey, 0.79879). With run
  1 every number of the script agrees; tests added.
* Rule no. 1 review of heritability() (rule1-reviewer, 2026-11-25), 13
  findings fixed: refit keeps weights and offset and evaluates covariates in
  the call's data (= weighted emmeans 1e-6); n_env/n_rep stop with several
  G x E terms, n_rep alone used; family limits on the logit of h2 x rho, so
  within (0, 1/rho); h2_above_one a caution only when the lower limit is above
  1, else a note; incomplete rule also for fixed block terms and only on the
  user's variables (no semireg smooth groups); zero genotypic variance gives 0
  with advice (bootstrap draws count as 0, not dropped); genotypes nested in a
  fixed factor: Piepho NA, advice h2_genotype_nested, help corrected (Oakey =
  Cullis only when the intercept is the one confounded effect); aliased vs
  coded genotype columns told apart (no-intercept models); genotype as an
  interaction and with a slope term found; C (PEV) only for the forms that use
  it; Monte Carlo SE of the simulated form printed; generic h2_no_se removed;
  subsets print as tables; plan row O16 complete.


* residvariogram() (2026-11-25; decisions V1-V6 in dev/review-variogram.md,
  maintainer: positions must count over the whole field, not within blocks):
  `R/variogram.R`. Grid lags by shifting the residual matrix (both diagonals,
  pair counts found once), default lags up to half the field; distance classes
  [k, k+1) x step with directions (+-segment/2, angles mod 180) and haversine
  km; Matheron or Cressie-Hawkins. Residuals of residplot(), scaled per trial.
  Envelope: global scaled MAD envelope (Myllymaki et al. 2017; centre and
  spread from all B + 1 curves) from data simulated from the fitted model:
  lm/aov exactly (D (I - H) z), other classes simulate + refit through
  pm_boot_fit(); permuting residuals was rejected: 15% false alarms at 5% in a
  blocked trial (block residuals sum to 0). Simulation (12 x 10 field, 4
  blocks): size 5.75% (lm, 400 trials), 4.5% (lmer, 200); power at AR1 phi 0.5
  57-58%. Advice variogram_spatial, variogram_trend, variogram_incomplete
  (`pm_variogram_advice()`, R/advice.R); pm_check(row, col, coords, by) adds
  the row. Checks: Genstat Example 8.3.1 (Brooms Barn, 48 entries; data from
  the maintainer in tests/testthat/_data/variogram), brute force over all
  pairs (grid, robust), haversine, lm simulation = refits; test-variogram.R.
* residvariogram(), Rule no. 1 review (2026-11-25, 13 findings): advice by
  where the outside lags are (new variogram_neighbours when lag 1 is above
  the envelope; trend only when every outside lag is longer); several trials:
  Holm over trials (`pm_adjust_trials()`, R/p-adjust.R) for the advice and
  pm_check(), which shows status i when no envelope; clear stops for no lag
  with min_pairs pairs, max_lag < 1, nsim too small for conf_level, zero
  weights; na.exclude fits work (`pm_vario_used()`, leverages from the QR);
  directions with no pairs dropped; antimeridian in lonlat directions;
  "no envelope" message gives the reason (pm_boot_parts(null = FALSE) simulates
  from the model itself: no extra refit, helpers not copied; its messages no
  longer name bootmodels()); pm_check(data =); help says simulations; source
  line on the Genstat reference file. Not changed: plot = TRUE default (as
  residplot()). Open: a Genstat run of the row x column variogram (Slate
  Hall) as an outside reference for the grid case.
* residvariogram(), outside reference for the grid (2026-11-25): Genstat run of
  dev/genstat/variogram-slatehall.gen on Slate Hall (data from the maintainer):
  AR1 x AR1 components as the REML Guide (3.876, 0.4586, 0.6838; deviance
  249.35); FVARIOGRAM grid form (signed row lag, so the two diagonals apart)
  pooled by pairs equals the grid variogram for both residual sets: 47 lags,
  counts exact, gamma to 6e-9; lm residuals = Genstat's to 3e-9. The RCB fit
  gets variogram_spatial, as the guide's conclusion (fit AR1 x AR1).
* B1, ordinal models (2026-11-25; D1-D6 of dev/review-classes.md agreed):
  `R/ordinal.R`. polr and clm (location effects; nominal/scale stop in
  pm_setup()): coefficients ((Intercept) = -mean(theta), b) and their
  covariance by the linear map of (b, alpha) (clm thresholds through tJac),
  so the model's design gives the latent means of emmeans' mode "latent";
  pm_linkinv NULL; pm_df_rule z (as fixed-dispersion GLMs). mean_type =
  "prob" / "mean_class": `pm_ord_class()` with delta SEs (probability limits
  on the logit scale), averaged over other factors on the latent scale (D2;
  emmeans averages probabilities: same for the cells). Summary prints the
  scale line and the class table; pm_response_info() scale "latent".
  test-ordinal.R: emmeans to 1e-6 (latent means, SEs, pairs, probabilities,
  mean class; polr logit, clm logit, clm probit equidistant), D2 by hand.
* B1 Rule no. 1 review (2026-11-25, 13 findings, all fixed): probs matched
  to the means by label (atvar re-sorted them: values on the wrong rows);
  aliased clm coefficients NA in pm_coef, left out of vcov (empty cells
  crashed); wording: a latent difference is the log odds ratio of a higher
  class (P(Y > j)), checked against predict.polr; trans, bias_adjust, sigma,
  vcov, permlist stop for polr/clm; polr without Hess stops (no silent
  refits); Aranda-Ordaz / log-gamma links stop (estimated lambda); mean-class
  limits on the logit of (m - 1)/(J - 1); autoplot(data = TRUE) message for
  latent means; advice ordinal_latent_average, ordinal_mean_class; critical
  value from pm_ci_crit(); tests: atvar, aliased, sign, Hess, loglog vs
  predict.polr (emmeans differs there), slow ones skip_on_cran().
* B2, clmm (2026-11-25): one class list `pm_ord_classes` (R/ordinal.R) for
  every check; clmm uses the clm adapter (beta, alpha, tJac; vcov block
  without ST), random effects at 0 (D4), z (D3); summary says "random effects
  at 0 (a typical subject)", advice ordinal_typical_subject; the latent-average
  advice ignores random terms (pm_nobars). se_ranef() message for classes
  not covered no longer says the model has no random effects. emmeans to
  1e-6 (latent means, SEs, pairs, probabilities). Open: population-average
  probabilities (bias_adjust, D4) and a df simulation (D3).
* B2 Rule no. 1 review (2026-11-25, 9 findings, all fixed): clmm df: the
  inner-outer df of GLMMs (pm_io_parts() clmm branch: fixed design with its
  contrasts, gfList); simulation through predictmeans (3 classes, cluster SD
  1, between-cluster treatment): 3.7% (6 clusters, df 4), 7.3% (10, df 8),
  7.75% (20, df 18) vs z 11.4% / 9.8% (reviewer's run); fallback and
  df_method = "residual" give z with a warning; pm_contrasts.clmm (sum
  contrasts failed); pm_ord_check() shared by pm_setup() and pm_cov_back()
  (covariatemeans() let trans/bias_adjust through); summary: "within a
  subject (random effects at 0)" in the differences clause, "z tests" when
  every df is infinite (also glm, polr, clm); clmm nominal = message; advice
  ordinal_typical_subject gives the random-effect SD, silent below 0.1;
  tests: random slope, crossed, symmetric thresholds, sum contrasts, a
  between-cluster treatment (df 4), stops.
* B3a, vglm (2026-11-25; E1-E6 of dev/review-vglm.md agreed): ordinal
  families cumulative, propodds, acat, cratio, sratio with parallel = TRUE
  (all slope constraints a column of 1s; else a stop naming B3b).
  pm_ord_parts_vglm(): coefficients (Intercept):j as alpha, slopes b, sign s
  found from the fit (a larger eta raises the mean class), latent mean
  s (x'b + mean(alpha)) = clm's for cumulative; probabilities by the family's
  linkinv, gradients by pm_fd_jac(); pm_contrasts.vglm (S4 slot); summary
  names the family's scale (pm_ord_scale_text()); residplot()/pm_check()
  stop for every ordinal class (S4 `$` error before). Checks: = clm (same
  model) to 1e-4 for means, pairs, probabilities; SEs within 2% (vglm uses
  the expected information, clm the observed); acat/cratio/sratio cell
  probabilities = predict() to 1e-8, SEs = numDeriv delta method on vglm's
  vcov to 1e-5; sign for every family. VGAM added to Suggests.
* B3a Rule no. 1 review (2026-11-25, 10 findings, all fixed): intercept
  constraints used (J = the intercept constraint matrix; equidistant cut
  points gave wrong means; now = clm(threshold = "equidistant")); VGAM smart
  terms (sm.*) stop (NaN or wrong means: not rebuilt on the grid);
  probability gradients by finite differences in eta (step scaled to eta)
  and the chain rule [x 1', J] (the coefficient step gave SEs wrong by up to
  360% for covariates near 5e5; now = analytic to 1e-6 at x ~ 5000) and 10x
  fewer linkinv calls; acat(reverse = TRUE) linkinv with two rows; the sign
  found at the average linear predictor of the data (the cut points alone can
  be far from the data); link unnamed and given in clm's convention (a
  cumulative cloglog with reverse = TRUE is clm's loglog); labels from
  pm_ord_vglm_info() without the covariance; help text for acat/cratio/sratio
  and the expected information; NEWS: other vglm families now stop; tests at
  1e-6 with vglm.control(epsilon = 1e-12), exact SEs K V K', reverse for all
  families, probit, loglog, equidistant, large covariate, sm.* and poissonff.
* Ordinal models against SAS (dev/sas/ordinal.sas, run 2026-11-26):
  test-ordinal-sas.R. clm = PROC LOGISTIC Newton, vglm = Fisher scoring (the
  vglm/clm SE difference is expected vs observed information), probabilities
  to 4e-7, probit/cloglog/adjacent-category, clmm = GLIMMIX Laplace. clmm df:
  the residual stratum now subtracts the J - 2 extra cut points (57 for wine,
  = GLIMMIX; was 60); between-cluster terms keep the inner-outer df (GLIMMIX
  containment 53 vs predictmeans 4, chosen by the simulation).
* B3b, multinomial and non-parallel fits (2026-11-26; E2 of
  dev/review-vglm.md, with the maintainer's choice of scale: logit by
  default, probability differences on request). R/categorical.R:
  nnet::multinom, vglm multinomial() and ordinal vglm families with
  non-parallel slopes (pm_cat_is()). pm_cat_parts(): eta(x) = H (theta *
  x[col]) for any constraint matrices; probabilities by softmax (multinom)
  or the family's linkinv, Jacobian analytic or by pm_fd_jac(). predictmeans()
  works on a carrier (class pm_catfit: the design columns for Kmatrix()'s
  grid and weights) and pm_cat_est() replaces the estimates by the stacked
  means (mean x class, as the zero-inflation overall means): K = I, the
  means as coefficients, covariance D V D'; the class is a factor of the
  means and an atvar (pm_cat_opt()), pairs across classes are dropped (tidy)
  and the SEDs are those within a class. mean_type: "prob" (logit,
  back-transformed as a binomial glm: family.pm_catfit), "prob_diff",
  "link", "mean_class" (ordinal only). Probabilities averaged over the grid
  on the probability scale (as emmeans). z df whatever df_method. Stops:
  Kmatrix(), contrastmeans(), covariatemeans(), residplot() (pm_cat_stop(),
  pm_coef.multinom), mean_type conditional/overall, mean_class for
  multinomial, trans/bias_adjust/sigma/vcov/permlist, decay > 0, empty
  cells. Advice: class_separation (logit SE > 5 at a mean),
  class_prob_average, class_prob_near_bound, class_reference. Summary scale
  line (pm_cat_scale_text()); autoplot(data = TRUE) says the data are classes.
  Checks (test-categorical.R): multinom = emmeans to 1e-8 (probabilities,
  SEs, logit pairs via regrid, probability pairs); link means = K B by hand;
  vglm multinomial = multinom to 1e-5; two classes = binomial glm to 1e-5;
  non-parallel cumulative: probabilities and predictors = predict(), SEs =
  numerical delta method (1e-6) and predict(se.fit = TRUE) (1e-8); count-matrix
  response = factor response. nnet added to Suggests.
* B3b Rule no. 1 review (2026-11-26, 14 findings, all fixed or answered):
  aliased multinom designs (nnet keeps arbitrary coefficients, vcov() a
  g-inverse: two fits with the same logLik gave P = 0.39 and 0.53) now stop
  naming the aliased columns; autoplot(type = "pvalue") on class means
  (labels with the class); settings$average "response" and the fit's family,
  average = "response" no longer crashes; no "not a term: differences the
  same" message for probabilities (true for "link" only); multinom vcov()
  (its Hessian rebuilt from the data) computed once; SED/LSD "same level"
  tables keep only the class column (others were across classes);
  class_prob_average names the factors averaged and the weights, silent when
  only covariates are held; the crossing stop gives the right value and the
  grid point by name, and the separation check on averaged design rows no
  longer stops "link"; slow stop tests skip_on_cran(); one option check
  (pm_class_opt_stop()) and one smart-term stop (pm_vglm_smart_stop()) for
  ordinal and categorical fits; probabilities and their derivatives on the
  whole grid at once (2M linkinv calls instead of 2M per row; multinom
  analytic); new advice class_mean_outside for mean-class limits outside
  1..J; tests added: aliasing, settings, p-value plot, advice, a covariate
  and proportional weights = emmeans, user atvar with Tukey, multinomial
  refLevel 2 partly parallel, cratio, sratio (= predict(), numerical delta
  method). Open: with frequency weights (weights = Freq) "proportional"
  counts rows (as every predictmeans model), emmeans the weights.
* After B3b (2026-11-26, the maintainer's decisions): (1) means over grid
  points where non-parallel cumulative curves cross are NA (Kn estimable
  FALSE and a null projection, so their pairs are NA), caution
  class_crossing, the generic nonestimable_means line removed; the call
  stops only when every mean is affected. (2) pm_freq_weights()
  (R/Kmatrix.R): the weights schemes count the prior weights for fits whose
  weights are case or trial counts (multinom, vglm, polr, clm, clmm, binomial
  glm, glmer), rows otherwise (lm/lme/gls weights are precisions);
  settings$weights_by. Checks: aggregated housing = one row per household for
  multinom, clm, polr, vglm, binomial glm (<= 1e-8); multinom = emmeans
  proportional to 1e-16 (test-categorical.R).
* Review of the two follow-ups (13 findings): the case-count rule is now
  by response (pm_freq_w() generic: glm and gam binomial/quasibinomial,
  glmer via @resp$weights (unpadded under na.exclude), glmmTMB cbind trials,
  multinom, vglm, polr/clm/clmm with the frame rebuilt from the call when
  model = FALSE); docs: covariates still from rows, n counts rows; summary
  counts non-estimable pairs and gives SEDs without them; the class factor
  is renamed (e.g. y_class) when it would collide with table or plot columns;
  grid labels unpadded; predictmeans(semireg, weights != "equal") stops (was
  ignored) and semireg settings have weights_by; inner-outer df below 1
  (aggregated binomial rows) are unavailable (message, fallback) instead of
  NaN limits. Open: inner-outer df for aggregated binomial GLMMs count rows,
  not trials.
* Article vignettes/articles/ordinal.Rmd (2026-11-26): clm and clmm on wine,
  multinom and non-parallel vglm on housing (prob, prob_diff, mean class),
  cautions and references; in the pkgdown "Worked examples" menu.
* corAR1xAR1() (2026-11-26; R/cor-ar1xar1.R, dev/review-ar1ar1.md D1-D7):
  nlme corStruct (Initialize, corMatrix with both branches, corFactor, coef,
  coef<-), atanh/logit parameters, nugget share, groups, missing plots by
  coordinates. Checks (test-cor-ar1xar1.R, Genstat run
  genstat-results-2026-11-26-ar1ar1-slatehall.txt; reference data in
  _data/ar1xar1/): one row = corAR1 (1e-10); model A phi 0.4586/0.6838,
  sigma^2 3.876; model B phi 0.6827/0.8438, units 0.486, ratio 9.420;
  deviance A - B 7.00; 25 means and 300 SEDs of A and B (vcov_adjust = FALSE)
  to 1e-6; KR-average d.d.f. 79.99/75.67 (Genstat 80.0/75.7); lme with
  replicates in one group reaches the boundary = gls A; variogram of the fit
  within its envelope. residvariogram() advice names corAR1xAR1 and t2().
  inst/extdata/slatehall.csv for the example.
* corAR1xAR1 Rule no. 1 review (10 findings, fixed): two plots at one
  position stop (several trials without '| trial': with a nugget it fitted a
  wrong model silently) and the variogram advice adds '| trial' when split by
  trial; coef<- registered (rawNamespace S3method(nlme::"coef<-")); the factor
  cached (was computed twice per likelihood); transformations in form stop;
  help: agreement stated as measured (means and SEDs within 5e-6, phi to the
  printed digits), times (1 s for 150 plots, 10 s for 600; message above 1000),
  row order of normalized residuals. Existing nlme df code: Kenward-Roger and
  Satterthwaite leave out parameters at a boundary (pm_nlme_keep(): covariance
  derivative below 1e-4 of the residual one; lme with replicates at 0 had KR
  mean df 17.8 against 79.9, a nugget at 0 failed), a failed KR falls back to
  Satterthwaite (was the residual df), pm_get_data() drops na.exclude rows
  (KR failed). Tests: tier (i) fixed at Genstat's phi, two trials, boundary
  df lme = gls, nugget at 0, na.exclude, registration, simulated field.
  variogram_trend wording t2(row, col). KR/Satterthwaite/SAS/Genstat
  reference tests unchanged.
* Normalized residuals of nlme fits (2026-11-26): nlme's
  residuals(type = "normalized") are misplaced for gls and lme with a grouped
  correlation when the data are not sorted by the groups (gls corAR1(~ t | rep)
  on field-sorted Slate Hall: up to 2.2 from the hand computation; lme: 1.7).
  pm_nlme_normalized() (R/diag-adapter.R) whitens group by group with
  corMatrix(), mapped by group name; corAR1xAR1 in row-column order (residuals
  independent of row order to 1e-8). Used by residplot(), pm_check(),
  residvariogram(). Checked against nlme on group-sorted data (gls corAR1,
  corExp, lme corAR1) to 2e-15; test-cor-ar1xar1.R.
* Inner-outer df of aggregated binomial GLMMs (2026-11-26, the maintainer's
  decision after simulations): the residual stratum counts cases, not rows
  (pm_io_cases(), R/df-innerouter.R: the sum of pm_freq_w() when it is whole
  numbers; binomial trials of glmer/glmmTMB, case weights of clmm), so
  cbind(r, m - r), r/m with weights = m and one row per trial give the same
  df (test). Evidence: dev/sim-df-io-trials.R, t test of a within-block
  contrast, 1000 data sets per design: rows (SAS GLIMMIX events/trials)
  rejected 0-2.6% at 5%, trials 3.7-4.3% (z 3.8-5.3%); the maintainer's
  outside simulation (56,000 data sets) agrees (0.85% vs 4.0% at 12 rows).
  options(predictmeans.inner_outer_count = "rows") gives SAS's df. An
  observation-level random effect makes the rows a stratum, so effects
  within clusters then get the row df (38 in test-inner-outer.R) by the
  same rule. test-inner-outer.R: within-cluster df 38 -> 470.
* Inner-outer cases, Rule no. 1 review (9 findings, all addressed): overdispersion
  that the fit leaves out makes trial-counted df too liberal (simulation: 9.25%
  at 5%, rows 3.5%; with (1 | obs) the treatment gets the row df, 2.25%): new
  advice overdispersion_trials (trials counted and the fit's Pearson test,
  pm_check_dispersion(), rejects at 5%) in predictmeans() and contrastmeans();
  rows with no trials are left out (an empty cluster no longer counts as a
  level: = one row per trial); binomial weights that are not whole numbers
  are summed as the "proportional" weights do (one rule, was: rows); counts
  that cannot be matched to the rows give a warning (was silent);
  settings$df_cases ("rows", "trials", "case weights", NA) and the semireg df
  label say what was counted; the claim "rows = SAS" removed until a run
  (dev/sas/glimmix-trials.sas); the outside simulation cited as reported, not
  as a reference; the script checks its df against pm_inner_outer_df() and has
  the overdispersed designs; tests for glmmTMB (cbind, proportion + weights),
  clmm case weights (= one row per case), lmer and Poisson weights (rows),
  zero trials, non-integer weights, settings, advice. Intercept df: still the
  largest stratum (nlme's rule; means of terms use their term's df).
* clm with nominal or scale effects (2026-11-26, B4 G1, dev/review-b4.md):
  pm_cat_is() takes them to the class-probability path (R/categorical.R).
  pm_clm_cat_parts(): theta in coef() order (alpha by nominal column, beta,
  zeta; matched by position: clm names a variable in two formulas alike),
  H from tJac (flexible, equidistant, symmetric cut points) and -1 for beta,
  design columns location / "nominal:" / "scale:" from clm's own terms,
  contrasts and xlevels (pm_basis.pm_catfit()); scale effects through
  pt$scale: eta / exp(s'zeta) with d eta / d zeta = -eta s. pm_cat_eval()
  now forms the Jacobian per predictor (d eta_m / d theta), used for all
  classes. mean_type "link" refused with scale effects; aliased fits stop;
  link with an estimated lambda stops (pm_clm_link_check(), shared with
  pm_ord_parts()). Checks: probabilities and SEs = predict.clm(type = "prob",
  se.fit = TRUE) to 1e-8 (nominal, scale, both with probit, equidistant);
  nominal = vglm(cumulative(parallel = FALSE ~ z)) to 1e-5 (SEs within 2%:
  vglm's expected information); averages over a scale factor = numDeriv
  delta method to 1e-6; crossing curves NA / stop as for vglm.
* Second review of the inner-outer cases and G1 (10 findings): (1) the
  overdispersion advice has little power (conditional Pearson of glmer:
  fires in 15% of the row-SD-0.3 data sets): left as a decision for the
  maintainer (rows or trials by default); (2) binomial weights that are not
  whole numbers are not trials: rows again (sampling weights of a 0/1
  response had shrunk the df); (3) pm_check_dispersion() takes the trials
  from pm_freq_w() (glmmTMB proportion + weights was called binary); (4)
  settings$df_cases in contrastmeans(), covariatemeans(), pm_slopes() and
  semireg means (pm_df_cases()), the advice there too (semireg means now
  carry pm_advice_common()); (5) the advice only when a df of the result is
  the trials' stratum (attr "df" of df_cases); (6) with an observation-level
  random effect the label is "rows" (no coefficient in the trials' stratum);
  (7) no false "not a term" note for factors of clm's nominal/scale formulas;
  (8) clm(model = FALSE) case weights rebuilt from all three formulas; (9)
  numbers in comments; (10) predict.clm() agreement stated for logit,
  probit, cloglog, loglog (cauchit: ordinal's fitted values differ by 3e-6).
* clmm population-average class probabilities (2026-11-26, B4 G2):
  bias_adjust = TRUE with mean_type "prob"/"mean_class" (pm_setup(): ord_pop;
  pm_ord_pop(), pm_gh_rule() in R/ordinal.R): E F(theta - x'b - s U) by a
  40-node Gauss-Hermite rule, s^2 the sum of the random-intercept variances;
  delta-method SEs over (b, alpha, random-effect parameters of vcov()), whose
  scale (log SD for one intercept fitted the default way, SD otherwise) is
  read from optRes$par; SDs at 0 (dropped from vcov() by ordinal) fixed;
  random slopes stop. Checks: integrate() to 1e-10 (6e-14 seen), probit
  closed form to 1e-12, numDeriv delta method to 1e-8, both vcov() routes
  give the same SEs (to 4e-6, the fits' agreement). Advice
  ordinal_typical_subject says which the probabilities are.
* corAR1xAR1(by_group = TRUE) (2026-11-26, B4 G4): parameters stacked by group
  (2 or 3 each, named phi_row.T1, ...), replicated from 'value' in
  Initialize (groups required); corMatrix() takes each group's parameters by
  name (pm_ar1x_par(object, g)). Check (test-cor-ar1xar1.R): Slate Hall and
  a noisier copy as two trials, unsorted, trial / variety + varIdent: phi of
  the separate fits (to 1e-5), logLik = sum of theirs, SEDs and KR df of the
  trial-1 pairs = the separate fit's (1e-6 seen).
* Third review (G2 and fixes, 13 findings): (1) random terms other than an
  intercept stop for population averages (pm_ord_intercepts_only(): a
  scalar (0 + x | g) has a 1 x 1 ST too and was taken as an intercept); (3)
  the population-average integral by integrate() split at z/s
  (pm_ord_pop_int(); the 40-node Gauss-Hermite rule was off by up to 5e-3
  at SD 5, cloglog; now 1e-14 against integrate(rel.tol = 1e-13) for all
  links at SD 0.5-5, derivatives too); (2, 4) semireg means keep df_cases
  and give only the trials advice (pm_advice_overdisp(); no singular-fit
  line for smooths at a straight line), print their advice and df label;
  (5) covariatemeans() checks it; (6) df_cases NA for a user's df or
  permutation df; (7) pm_counts(): one whole-number rule for the df and
  pm_check_dispersion(); (8) settings$bias_adjust is the SD averaged over;
  (9) help and article; (10) the advice suggests bias_adjust only for
  random intercepts; (11) 'sigma' with population averages stops with its
  own message; (12) intercept df with rows when no coefficient counts
  cases; (13) vcov() read once less (pm_ord_pop() returns it).
* clmm tests with few clusters (2026-11-26, B4 G3): bootmodels()
  (pm_boot_fit.clmm(): the null fit's cut points and random intercepts, u
  per level, the class from F(theta_j - u); refit with the response
  replaced; Type II Wald; pm_coef_table() latent coefficients) and
  permmodels() (pm_perm_raw.clmm(): method "raw", perms required and moving
  whole clusters; p-values only for terms constant within clusters; note
  with the distinct allocations). predictmeans() takes the bootstrap
  permlist for clmm latent pairs. pm_ord_vcov(): a clmm whose SD is 0 on the
  log-SD route has a zero Hessian row and vcov() fails (13% of null
  bootstrap refits on wine); the covariance of the other parameters is then
  the inverse of their Hessian block (the SD known).
* Fourth review (G3 and the G2 fixes, 15 findings): (1) population-average
  integral over |u| <= 12, split at z/s only when inside (a small SD lost
  the mass: 0/1 with SE 0); tested against the probit closed form at SD
  0.002-5; (2) clmm refits that did not converge (optRes$convergence, a
  gradient above 1e-2) are failures, left out (pm_clmm_ok()); (3, 8, 4, 5)
  the whole-cluster permutation redesigned: the cluster-level variables
  of the tested terms are relabelled among the clusters of the coarsest
  random effect that holds them (perms not used; case weights stop) -
  exact for those terms whatever the within-cluster effects and cluster
  sizes; when the distinct allocations (multinomial count over the
  clusters' patterns) are at most nperm all are enumerated (exact
  p-values; = 70 hand refits in the test); the note gives the count and
  the floor (2/n with two equal groups); (6) predictmeans() takes only a
  bootstrap permlist for clmm; (7) a clmm SD at 0 is a singular fit
  (pm_singular()), so the advice says it is treated as known; (9) docs
  say the bootstrap is under the global null; (10) docs and NEWS; (11)
  message when test_statistic is replaced, "z" in the coefficient note;
  (12) clmm rows without NA (pm_clmm_rows()); (13) references in tests:
  clm() for the SD-0 fallback, the exact enumeration by hand, the probit
  closed form; (14) s from pm_ord_class() (not recomputed); (15) semireg
  means keep small_df and the other common advice, without singular_fit.
* Fifth review (G3 redesign, 12 findings): (1) relabelling all cluster-level
  variables at once also permuted fixed blocks (an RCBD was given 720
  allocations instead of 8): redesigned as pm_perm_clmm() (R/perm-clmm.R),
  one variable at a time (main-effect terms of a variable constant within
  the clusters of the finest random effect that holds it), relabelled
  within strata = the other variables constant within those clusters and
  the coarser random effects they are nested in; null hypothesis: no effect
  of the variable at all (said in the note); (2) refits that do not
  converge count as at least as extreme (conservative), with a note,
  instead of being dropped from an "exact" enumeration; the floor note of
  permmodels() no longer subtracts failures twice (all classes); (3) the
  population-average integral uses a 60-node Gauss-Hermite rule for SD <=
  0.5 (integrate() stopped with "roundoff error" at tiny SDs; the rule is
  within 2e-13 of integrate() and of the series at SD 1e-7), integrate()
  above; (4) equal group sizes: one allocation per relabelling of the
  levels (weight k!), so mirror ties are not broken by optimiser noise and
  the work is divided by k!; near-ties (relative 1e-6) count as at least as
  large for random allocations; (5) one floor statement per note; (6)
  pm_clmm_ok() uses the gradient only (ucminf codes success 1 or 2); the
  observed fit is checked too; (7) without 'seed' the user's stream is
  used; (8) 'data' must hold the fit's rows; (9) 'exact' and 'perms' are
  not used for clmm, with a message; (10) a bootstrap permlist given as
  b$permlist is accepted; (11) semireg means count their pairs for the
  many-tests advice; (12) plan O16.
* Inner-outer count: the maintainer's decision (2026-11-26): trials by
  default, with advice on when to count rows. overdispersion_trials has two
  levels: a caution when the fit's Pearson test rejects, a note when its
  ratio is above 1 without rejecting (the test has little power: it found
  15% of the row-SD-0.3 data sets); both say to add (1 | obs) or count rows
  (options(predictmeans.inner_outer_count = "rows"), conservative), e.g.
  when the trials of a row are not independent (plants in a pot).
* Sixth review (pm_perm_clmm, 10 findings): (1) the unit is the coarsest
  random effect within which the variable is constant (a farm-level
  treatment under (1 | farm/plot) was not tested); (2) only factors form
  strata, numeric covariates stay with their clusters (a baseline covariate
  blocked the treatment's test); (3) the relabelling reduction also for
  two-valued variables (numeric 0/1 = factor: same p-value, tested), and
  ties within a relative 1e-4 through pm_perm_p(rel_tol =) (one rule);
  (4) robust = TRUE stops for clmm; (5) a coefficient's Perm_p_value only
  when it alone is a tested term not in an interaction; (6) the few-resamples
  advice for random allocations; (7) semireg means: ntests 0 again (their
  pairs are always built); (8) enumeration when the classes (count / k!) are
  at most nperm; the observed allocation is not refitted; (9) docs: the
  "resampling" attribute, perms refused, integral comment, the failure note;
  (10) tests: nested farm/plot, baseline covariate, numeric 0/1, random
  allocations reproducible.
* G3 simulation (dev/sim-clmm-few/README.md): 300 data sets each; size at 5%
  with 6/8/12 clusters: inner-outer t 3.4/4.4/5.4%, z 10.5/10.8/8.7%,
  bootstrap 4.7/5.1/3.7%, cluster permutation 0/3.4/2.7% (valid but coarse);
  power at 8 clusters (effect 1.5): 34/47/31/11%.
* semireg means (2026-11-26, maintainer's decision): pairs that are fixed-
  effect contrasts get the Kenward-Roger adjusted SEs and df of the REML
  mixed model (pm_sr_kr(), R/semireg-means.R; = predictmeans($semer) exactly;
  Slate Hall mean SED 0.679, unadjusted 0.6675); means keep Satterthwaite
  (they use the smooth's random coefficients, where KR is not defined);
  vcov_adjust passed through (FALSE: unadjusted); settings$vcov_adjust says
  which. summary() of semireg means: the means table carries 'estimable'.
  corAR1xAR1 help: SEDs 0.617 vs 0.679 (both KR). CLAUDE.md: review effort
  by kind of change; check the pkgdown index before and after each PR.
* semireg KR evidence (dev/sim-semireg-kr/): coverage of 95% pair limits,
  KR 94.9% / 94.9%, unadjusted 94.5% / 94.2% (Slate Hall with t2() trend, 200
  sets; 4 groups x 6 blocks with s(x), 500 sets): the KR default stays.
* Seventh review (13 findings): factor(block) strata from the model frame and
  the basis on all rows (pm_perm_clmm()); KR per pair (pm_sr_kr() moved to
  R/semireg-engine.R; rows with NA or smooth coefficients keep Satterthwaite;
  a KR df failure falls back with a message); summary() header "(pairs of
  fixed effects)" and settings$vcov for semireg means; trials note at
  Pearson p < 0.2 (null 6%, ratio > 1 had 21%); "9.25%" instead of "9-12%";
  AR1 SEDs 0.598 / 0.617 with nugget; few-resamples advice only for random
  allocations; enumeration capped at 2e5 allocations; KR test with a fitted
  curve and pbkrtest::vcovAdj() as outside reference; CLAUDE.md effort note.
  Open (HANDOVER step 0): by= smooth Satterthwaite bug, sim README wording,
  contrastmeans df label for semireg.
* HANDOVER step 0 items: (1) the "by = smooth" error was predictmeans() of
  fit$semer: an empty contrast matrix (a term without coefficients) reached
  pm_satt_ddf() / pm_kr_ddf() (now 0 rows in, 0 out; older bug); the test's
  data had empty g:h cells, which showed that semireg means of cells without
  data were NaN silently (on main too): now NA, estimable FALSE, pairs NA,
  with a message; per-pair KR checked on the by = g design; (2)
  dev/sim-clmm-few/README.md wording (statistic, sets used, no power claim at
  12 clusters); (3) contrastmeans() of semireg fits stops with a pointer
  (it gave unadjusted SEs with df Inf labelled "residual").
* Review of the step-0 fixes (6 findings): semireg pairs with a cell without
  data are NA before the families, the adjustment and the letters (Bonferroni
  had counted 22 pairs for 6), not counted for KR, and their means have df NA;
  adj = "mvt" takes the correlation of the unadjusted pair covariance (the
  partly KR-replaced block could be indefinite); an lmer term without
  estimable coefficients has df NA (was NaN in the LSD table), and
  pm_compare_df() uses a term df only when finite; the summary header says KR
  once (in the df label); tests for these, the factor(bnum) stratum, the
  0-row df and a firmer seed for the note test (p 0.08).
* Articles overview and tree-improvement (2026-11-29, the maintainer's edits):
  pm_check() tables instead of the formal tests, interval = "comparison" in
  bar plots, plot options, covariatemeans() joint regression lines in
  examples 5.1 and 5.2 (text updated to say so), lmerTest dropped from the
  overview. Both render.

* 2026-11-29: SAS GLIMMIX run (`dev/sas/glimmix-trials.sas`): events/trials df count rows
  (DDFM=CONTAIN 38 = `inner_outer_count = "rows"`; BETWITHIN 6 for every term); reference test in
  `test-inner-outer.R`. Tree-improvement article, example 5.2: Table 5.9 is the book's joint
  regression of the incomplete table (Digby 1979: y = a_j + b_j s_i by least squares on observed cells,
  site values estimated); the article now fits it (means and deviations SS 586390 as the book; slopes
  differ only by the book's scaling, about 2.6%); the maintainer's `# check` notes and commented
  `geom_abline` code removed.
* 2026-11-29: semireg clean-up before the semireg work, output unchanged (`dev/snapshot-semireg.R`, new:
  9 fits, methods, anova, varcomp, predictmeans incl. tukey/atvar/mvt, 13 semipred calls; old = new at
  tolerance 0; `dev/snapshot-semipred.R` likewise): `semipred()` in stages (`pm_sp_setup()`,
  `pm_sp_design()`, `pm_sp_curves()`, `pm_sp_curve_table()`/`pm_sp_contrast()`, `pm_sp_result()`);
  `pm_semireg_means()` in steps (`pm_srm_design()`, `pm_srm_df()`, `pm_srm_means()`, `pm_srm_pairs()`);
  the gaussian / default-unconditional rule in one place, `pm_sr_gaussian()`.
* 2026-11-29 (review-semireg-2 step A): smooths with the same mgcv label get a tag
  (`pm_sm_unique_labels()`: basis function name, else order) and block names unique against the data and
  earlier blocks (`pm_sm_build()`); 3 user bases on (u, v) = gam() REML (logLik 3e-5, fitted 1e-4); sm_term
  resolves written terms by their basis name, stops when ambiguous; smooth table shows each block's label
  (t2 blocks "t2(x,z)"); advice `smooth_linear` reworded (variance 0 = unpenalised part; nothing for
  null = "none"). Test: `test-semireg-user.R`.
* 2026-11-29: spatial grid regression kit added (maintainer's upload): `test-genstat-grid.R`,
  `helper-genstat-grid.R`, `test-numeric-tolerance.R`, `helper-numeric-tolerance.R`, fixture
  `genstat-grid-v1.rds` (LVIS 3/1 variances, PSANOVA via user bases; R and Genstat 24.20 references).
  211 checks pass after step A; 0.3 s in CRAN mode. testthat >= 3.2.0 (local_mocked_bindings).
* 2026-11-29 (review-semireg-2 step J): user bases may have dependent columns or more columns than
  observations. Changes:
  - `pm_user_basis_check()`: no rank stop; the null-space check only when the basis leaves room for the
    fixed part on the data.
  - Placeholder factors keep all q levels (`pm_sr_setup()`).
  - Wide blocks: lme4's nlev/nRE checks off for `lFormula()`, `mkReTrms(drop.unused.levels = FALSE)`, and
    the model's own grouping factors still checked (`pm_sr_check_nlev()`).
  - `semireg_tmb()` stops for wide blocks.
  - Grid-lookup bases: no warning at the fit (`pm_ends_ok`); `semipred(deriv)` stops with the reason.

  Reference: the unreduced LVIS (3 and 1 variances) and PSANOVA bases of the kit give the REML and the Genstat
  24 means and SEs of the reduced fits (1e-6). So the outside projection + SVD was an exact
  reparameterisation, and semireg now fits SpATS's own matrices. Genstat output in
  `dev/genstat/spatial-grid-2026-11-29/`. Tests: `test-genstat-grid.R`, `test-semireg-user.R`.
* 2026-11-29 (review-semireg-2 step B): `pm_bias_funs()` exact branch via `pm_normal_mean()`
  (`R/back-transform.R`). It tries Gauss-Hermite 31 and 61 first, then `integrate()` where they differ, and
  stops when the mean does not exist; the silent Taylor fallback is removed. Logit, probit, log and cloglog
  equal integrate() to 1e-14 for SDs 0.3-20. The reported binomial case (sigma = 5: -0.36) is now 0.56.
  Snapshots of predictmeans, covariatemeans, semipred and semireg are unchanged. Tests: `test-back-transform.R`.
* 2026-11-29 (review-semireg-2 step C1): `pm_sr_setup()` chooses the rows once. It takes weights and offset
  vectors into the data, applies `subset`, then takes complete cases. The builder calls get the rows' columns
  and no subset (`st$rows`, used by `semireg()` and `semireg_tmb()`). The fits equal those on prefiltered data
  (lmer with weights, glmer with offset, glmmTMB with an outside offset and NA). Snapshots unchanged.
  Test: `test-semireg-engine.R`. Noted, not changed: `update.semerMod()` refits without the weights (as before).
* 2026-11-29 (review-semireg-2 step O): `bs = "lvis"` and `bs = "pspline2d"` (`R/semireg-spatial.R`, help
  `?spatial_splines`). Adapted from the constructor in the maintainer's upload (an outside AI's kit; names
  chosen by the maintainer, no aliases). They are an mgcv smooth class with disjoint diagonal penalties and their
  own `smooth2random()` (exact `trans.A`). Engine fix found with it: `pm_sm_map()` uses the exact map
  (`trans.A`, or `trans.U`/`trans.D`) before solving on the data's rows, and solves only when the basis has
  full column rank there. Before, a wide basis got a map that fitted the data rows but was wrong at missing
  plots (LVIS surface 29 vs 8.5). The smooth table reads each block's own smooth and names lvis/pspline2d.
  Tests (`test-genstat-grid.R`): the three Genstat models via the built-in bases (REML 1e-8; means, SEs,
  surface 1e-6), product vs sum covariance, prediction outside the grid, 1-D pspline2d.
* 2026-11-29 (review-semireg-2 step C2): `pm_sm_fixed_terms()` tries the constant alone first (the model's
  intercept; with `by` the by-factor alone). A user basis with null = "constant" gets no slope, and 1-D lvis
  gets none either; os and other bases are unchanged (snapshots identical). Test: `test-semireg-user.R`.
* 2026-11-29 (review-semireg-2 step D): `pm_sp_at()` (`R/semipred.R`) matches named columns of `at` to the
  covariates, accepts a data frame, and stops on missing, extra or repeated names; an unnamed matrix is taken
  positionally. Snapshots unchanged. Test: `test-semipred.R`.
* 2026-11-29 (review-semireg-2 step E): `pm_sp_design()` drops the points outside `boundary` before the bands,
  df, the max-|t| test and the tables; the filters in `pm_sp_curve_table()` and `pm_sp_contrast()` are removed.
  A call with a boundary now equals the call with `at` = the points inside (test and pairs). Snapshots unchanged.
  Test: `test-semipred.R`. Block 1 (A, B, C1, C2, D, E, with J and O) complete.
* 2026-11-29 (Rule no. 1 review of review-semireg-2 block 1, 14 findings): wide blocks in one helper
  `pm_sr_wide()`; `pm_sr_check_nlev()` also applies lme4's nRE check to the model's own terms;
  `pm_sr_check_wide()` stops for a block with Z Z' proportional to diag(1/w) (two probe vectors), as lmer for
  `(1 | plot)`; `pm_normal_mean()` scans f on z in [-38, 38] (non-finite values, poles found by optimize() at local
  peaks and sign changes of |f|) and integrates over the range with mass, split at its peak (exp with SD 12 exact;
  before: numbers for 1/x at 2 and 5 SDs, and a false stop for exp from SD 6); `pm_sm_xt_name()` reads `xt = b1`
  and `xt = list(basis = b1)`; `pm_semi_deriv()` one-sided three-point differences at the ends of a pspline2d grid,
  stops for lvis; `xt$penalty = "semiconstrained"` stops outside 2-D pspline2d; lvis/pspline2d blocks named by
  component, smooth table gives each component's columns; `subset` by negative index or row name (stops on rows
  named twice or not in the data); `pm_sm_check_repeated()` stops for two non-user smooths of the same covariates
  and `by` (mgcv's warning muffled); `pm_sp_at()` stops for a several-column matrix with one covariate. NEWS no
  longer claims a Genstat check of the product pspline2d.
* 2026-11-29 (Genstat 24.2 TENSORSPLINE run, `dev/genstat/pspline2d-product.gen`): same margins (B U S^-1), knots,
  penalty and product as `pspline2d`, but raw coordinates in the linear-by-smooth terms (semireg centred them at
  the grid midpoint). `xt$center = FALSE` gives Genstat's model: REML at Genstat's estimates 296.596 (printed
  296.60), semireg's optimum 296.586, SEDs to 3e-4; the default stays centred (shift-invariant, tested).
* 2026-11-29 (review-semireg-2 F1): `pm_sr_fit_lme4()` computes derivatives (lme4's rule, `calc.derivs`) and runs
  `lme4::checkConv()` with the control's `checkConv` (singular check off: semireg's own advice), stored by
  `mkMerMod(lme4conv =)`; advice id `not_converged` (`pm_semireg_advice()`, via `pm_fit_warnings()`). GLMMs
  default to `lmerControl(optimizer = "bobyqa")` when `control` is missing (nloptwrap failed the check on 2 of 4
  test GLMMs, bobyqa on none, similar time). Snapshots: only the GLMM fits move (means 1e-4 relative). Vignette
  `smooth` re-precomputed (also picks up lme4 2.1.0 changes in its gaussian parts: same with and without F1).
* 2026-11-29 (review-semireg-2 F2): `pm_sr_formula()` (`R/semireg-engine.R`) keeps the formula's environment
  (a character formula, or one without, gets the caller's) in `semireg()` and `semireg_tmb()`; before,
  `environment(formula) <- parent.frame()`. Snapshots unchanged. Test: `test-semireg-user.R`.
* 2026-11-29 (review-semireg-2 F3): `pm_sr_devfun()` (`R/semireg-engine.R`): the stored deviance function of a
  `semerMod` while it evaluates, else one rebuilt by `lme4::mkLmerDevfun()` from the fit's frame (weights,
  offset), X, Zt, Lambdat, theta, kept in the fit's cache; used by `pm_lmer_varpar()` (also for its cached
  result) and `pm_sr_uncond()`. GLMM fits already rebuild from R data (`devfun0`). After `saveRDS()`/`readRDS()`:
  varcomp, unconditional semipred and predictmeans equal the original at tolerance 0. Snapshots unchanged. Test:
  `test-semireg-engine.R`.
* 2026-11-29 (review-semireg-2 G): `pm_semi_design()` returns `unc = c(requested, used)` (used only when
  `pm_sr_uncond_cached()` gave the correction); `semipred()` settings `unconditional` and `vcov` follow `used`;
  `pm_sr_ddf()` (gaussian) marks Satterthwaite failures (NA rows; label "normal at k of n rows", attr
  `df_fallback`); `pm_sp_fallback()` puts both in `settings$fallback`, read by `pm_semipred_advice()` (id
  `inference_fallback`). Snapshots unchanged. Test: `test-semipred.R` (mocked Satterthwaite failure).
* 2026-11-29 (review-semireg-2 H): the nine semireg simulation scripts in `dev/` run on the 2.0 API (removed
  arguments replaced, 2.0 tables, `pm_vc_test(method = "auto")`), report failed data sets instead of hiding them,
  and were smoke-tested with two replications each (`dev/sim-semireg-smoke.md`).
* 2026-11-29 (found in review-semireg-2 C1): `update.semerMod()` (`R/semireg.R`) refits through `pm_sr_refit()`
  with the fit's weights, offset and control (before: its own refit without them, logLik -48.2 vs -25.9 on the
  test data) and expands `.` by `update.formula()`. Snapshots unchanged. Test: `test-semireg-engine.R` (vs direct
  weighted fits and `lmer()`).
* 2026-11-29 (the maintainer's outside spline kit, reviewed: its 26 tests run against `lvis`/`pspline2d`):
  `pm_sm_fixed_terms()` tests the span per column relative to its size (the absolute floor dropped x:w for
  coordinates of order 1e-5); `pm_sm_build()` stops for a covariate with one value, a block zero on the data or of
  one column (before: lme4's "grouping factors must have > 1 sampled level"); the fixed-part stop names
  coordinates far from 0; `pm_psp_construct()` penalties as `Matrix::Diagonal()`. New tests (`test-genstat-grid.R`):
  off-grid SEs and estimates of a wide basis equal universal kriging to 1e-8; units; the stops. Snapshots
  unchanged. Not taken: the kit's stops for ordered-factor `by` (mgcv's convention kept) and lvis random curves.
* 2026-11-29 (block 2 Rule no. 1 review, finding 1): `pm_sr_refit()` (`R/semireg-anova.R`) drops the formula's
  `offset()` terms when `refit$offset` is stored, since that is the whole offset (lme4's `resp$offset`, TMB's
  `data.tmb$offset`: call plus formula); before, a fit with `offset(o)` in the formula was refitted with the
  offset twice (`anova()` smooth LRT 163 on the review data; `update()` logLik -116.6 vs -39.0).
  `semireg_tmb()` now stores TMB's whole offset also without `offset =`. One helper `pm_drop_offset()`
  (`R/working.R`, also used by `pm_working_formula()`; keeps parentheses, handles `- 1`). Snapshots unchanged.
  Test: `test-semireg-engine.R` (nothing dropped = the fit, gaussian and poisson, formula and call offsets; null
  model = `lmer()`; lm branch; `update()`).
* 2026-11-29 (block 2 review, finding 2): `update.semerMod()` stops when the new formula changes the response,
  fixed terms, intercept or offsets (`pm_sr_fixed_key()`, `R/semireg.R`; before, `~ . - z` returned the unchanged
  model once `.` was expanded) and when no random term would be left (was an lm list). Test:
  `test-semireg-engine.R`.
* 2026-11-29 (block 2 review, findings 3 and 8): GLMM default control `glmerControl(optimizer = "bobyqa")` (same
  optimizer in both stages, glmer's `check.conv.nparmax` 20); derivatives and `checkConv()` gated on theta + beta
  as `glmer()` (before: gated on theta, so with lmerControl's limit 10 the derivatives were computed and the
  check returned NULL for e.g. a 4-level `s(x, by = f)` binomial); `glmerControl()` taken: one optimizer per
  stage, its PIRLS settings (`mkGlmerDevfun(control =)`), `restart_edge`/`boundary.tol` in stage 2 (before: any
  glmerControl() stopped with "'length = 2' in coercion to 'logical(1)'"); `control` not from lme4's control
  functions, or glmerControl() for a gaussian fit, stops plainly. Snapshots unchanged. Test:
  `test-semireg-engine.R`.
* 2026-11-29 (block 2 review, findings 4 and 9): `pm_sr_conv_advice()` (`R/advice.R`) words `not_converged` per
  engine: lme4 gradient -> the other optimizer in the fit's own control function (`lmerControl`/`glmerControl`);
  lme4 "nearly unidentifiable"/"Rescale" -> centre and scale covariates; glmmTMB Hessian not positive definite ->
  no line when a variance is at zero (`smooth_linear`/`singular_fit` say it), else `glmmTMBControl(optimizer =
  optim, optArgs = list(method = "BFGS"))`. The repeated "check (convergence: ..." wording is gone. Snapshots
  unchanged. Test: `test-semireg-engine.R`.
* 2026-11-29 (block 2 review, finding 5): lvis/pspline2d penalties sparse only while semireg builds its smooths
  (`pm_psp_state$sparse`, set by `pm_sm_build()`), dense otherwise, so a plain `mgcv::gam(..., bs = "pspline2d")`
  fits again (it failed with "argument 1 is not a vector" after the sparse change; REML 17.26 / 24.51 as before).
  Snapshots unchanged. Test: `test-genstat-grid.R`.
* 2026-11-29 (block 2 review, finding 7): when the smoothing-parameter correction is not available, `semipred()`
  says why it was wanted (`pm_sp_unc_why()`: "unconditional = TRUE" when asked, "the default for generalized fits"
  otherwise; `unc` gains `asked`) and says it once, in settings and the `inference_fallback` advice: the message of
  `pm_sr_uncond()` is dropped. Snapshots unchanged. Test: `test-semipred.R`.
* 2026-11-29 (block 2 review, finding 6, answered): GLMM default optimizer stays bobyqa (the maintainer's choice:
  nloptwrap stopped short without a flag on the review's data, 2e-4 in logLik). The reviewer's 4-level binomial
  took 3.5 s with bobyqa vs 0.9 s; on the timing data now in `dev/benchmarks-ci.R` and `dev/benchmarks.R`
  (`semireg_gaussian`, `semireg_binomial`: s(x, by = f), 200 rows) bobyqa takes 0.25 s and nloptwrap 0.58 s
  (6.7e-6 lower logLik), so CI now watches the GLMM fit time.
* 2026-11-29 (review-semireg-2 block 3, I): `predict.semireg()` (`R/semireg-methods.R`): `type = "link"`,
  `"response"` (inverse link, delta-method SEs; zero-inflated glmmTMB stops), `"lpmatrix"` (`[X, Z]` with attrs
  `coef`, `offset`); `se.fit`, `unconditional`, `sm_term`; formula offsets from `newdata`. Fixed part through
  `pm_grid_basis()` (Kmatrix's basis), smooths through `pm_sm_predict()`; covariance of (beta, u) in one helper
  `pm_sr_coef_cov()` / `pm_sr_cov_idx()` (`R/semipred.R`), now also used by `pm_semi_design()`. Not offered:
  `type = "terms"` (a smooth's unpenalised part is in the fixed part, so per-term splits need arbitrary choices;
  `semipred(sm_term =)` gives a smooth's curve) and conditional predictions with other random effects (`fitted()`).
  Checks: equal to `semipred()` to 1e-10 (gaussian lme4 and TMB, poisson with the correction), to
  `mgcv::predict.gam(exclude = "s(g)")` to 1e-4 (REML optimum; 7e-6 observed). Snapshots unchanged. Test:
  `test-semipred.R`.
* 2026-11-29 (review-semireg-2 block 3, L): row-wise mixing variance for `bias_adjust` (`R/response-scale.R`):
  `pm_bias_re_terms()` gives the random-intercept total and, for slopes (any left-hand side whose model matrix
  matches the term's columns; lme4's "g.1" names handled) and semireg random curves (basis `PredictMat() %*% A`,
  Sigma = s2 I), each term's Sigma and design function; `pm_bias_rows()` (z-bar' Sigma z-bar of the K rows, z-bar
  averaged over the reference grid with its weights), `pm_bias_grid()` (grid rows, `average = "response"`),
  `pm_bias_needs_grid()` (Kmatrix builds the grid only then). `pm_bias_funs()` takes the variance per element
  (`h(x, v)`); `pm_cov_back(rg =, rows =)` binds it to the curve rows and returns `hv`, `dv`, `v` for differences
  (`pm_diff_table(va =, vb =)`); semipred passes the rows kept inside `boundary`. Settings: one SD, or one per mean.
  lme slopes and covariance structures still need `sigma` (`pm_advice_slopes()` now says so only then). Checks:
  log closed form exp(eta + z' Sigma z/2) to 1e-15 (predictmeans, covariatemeans, contr, glmmTMB, two terms of
  one group), logit vs `integrate()` 3e-16, Monte Carlo of the fit 7e-4 (2e5 draws), semireg random curves vs
  lme4's Z Lambda Lambda' Z' 2e-15. Snapshots (predictmeans, covariatemeans, semireg, semipred) unchanged. Tests:
  `test-bias-adjust.R`, `test-back-transform.R`.
* 2026-11-29 (review-semireg-2 block 3, M and N, with three points from an outside AI's view of `predict()`):
  `?semipred`: `unconditional` is the first-order correction J V_theta J' (mgcv adds a second-order term);
  `band = "simultaneous"` is simultaneous over the predicted points (jointly over all curves; with `contr` over the
  difference's points), not the continuum; `pm_sim_crit(draws = TRUE)` returns `n` (points with a positive SE),
  stored as `settings$band_points` (simultaneous only). `?predict.semireg` says how it differs from `semipred()`
  (one value per row vs grid means), and the zero-inflated stop says "count part" (not "conditional", which reads
  as conditional on random effects). Test: `predict()` averaged over semipred's grid (factor averaged, covariate at
  its mean) = semipred's means to 1e-10; band points 15 (3 curves x 5) and 5 (contr). Snapshots: only the new
  `band_points` setting differs. Deferred: predictions with a group's fitted random effects (`re_form`-like;
  needs new-level and term rules; cross-validation within observed groups), noted in `dev/review-semireg-2.md`.
* 2026-11-29 (block 3 Rule no. 1 review, 12 findings): (1) random-slope designs rebuilt from the frame's
  `predvars` (`pm_bias_lhs()`, `R/response-scale.R`: each frame variable as its column for matching, as its
  predvars for new rows), so `scale(x)`, `poly(x, 2)`, `ns(x)` slopes use the fit's centring, coefficients and
  knots (before: NaN for scale() on one grid row, poly 10% off); = hand values to 1e-10. (2) `predict.semireg(type =
  "response")`: the link decides, not the family (gaussian log of semireg_tmb() gave link values); = semipred.
  (3) `predictmeans()` of semireg fits: `trans`, `bias_adjust`, `sigma` passed to `pm_semireg_means()` through
  `pm_cov_back()` (as semipred), `average = "response"` stops (before: all ignored silently, older than the
  block). (4) advice `bias_ratio` (`pm_advice_bias_ratio()`; predictmeans, covariatemeans, semipred, semireg means)
  when the SD differs between means: the pairs' ratio is a typical cluster's; help of covariatemeans corrected.
  (5) `average = "response"` with slopes: `settings$bias_adjust` NA (each grid cell its own SD). (6) help and
  comments: glmmTMB us/diag/ar1/cs/rr are computed; sigma needed for lme slopes, ou/exp/gau/mat and slope
  variables not in the fixed part; `pm_advice_slopes()` checks that too (terms carry `vars`). (7) `predict()`: NA
  in a smooth covariate gives NA (smooths on complete rows). (8) help/stop no longer cite the defunct
  `predict_info`. (9) curves record the SD (`pm_cov_back()$sd` -> `settings$bias_adjust`). (12) the prediction
  design is sparse (`lpmatrix` a sparse Matrix; `as.numeric()` of its product). Answered, not changed: (10)
  poisson/Gamma conditional SEs 3-4.5% below `mgcv::gam(REML)`: predict = semipred to 1e-15, the gap is the
  fit (Laplace ML of lme4/TMB vs gam's PQL-REML), not the prediction; (11) `pm_bias_re_terms()` runs 2-3 times
  per call (0.001 s each): left. Also: `dev/snapshot-semipred.R` translated calls only when `semipred()` had
  `conf.level` (renamed `conf_level` on 2026-11-23), so 15 of its 16 calls recorded errors since then (the
  semireg snapshot's semipred calls kept checking); fixed, and the pre-block build vs now are equal apart from
  the new settings (`bias_adjust`, `band_points`). Snapshots predictmeans, covariatemeans, semireg, semipred:
  equal at tolerance 0 apart from those fields. Tests: `test-bias-adjust.R`, `test-semipred.R`.
* 2026-11-29 (block 4 of review-semireg-2): design note `dev/review-semireg-bases.md`. J was done in block 1;
  O is covered by lvis/pspline2d and `id`; K is open. Checks: a rank-deficient user basis = `gam()` with the same
  basis to 2e-4, and a dependent column changes the penalty (fitted values move by 0.002). Bug found: the fixed-part
  check names "the constant" for a slope column of a rank-deficient basis (compares with ncol(B), not rank(B)).
  Proposed: finish J (message, help line, gam reference test), K (requested term recorded), O multi-block user
  basis only on a use; not proposed: null space as a function, derivative functions.
* 2026-11-29 (review-semireg-bases step 1, J finished): `pm_user_basis_check()` compares `rank(cbind(1, B))` with
  `rank(B) + 1` (not `ncol(B) + 1`), so with dependent columns a slope column is named as such, with the remedy
  `null = "constant"` (before: "the constant", `null = "none"`). `?semireg`: a dependent column changes the penalty
  (covariance sigma^2 Z Z'). Reference test: a rank-deficient user basis = `mgcv::gam()` with the same basis (fitted
  values and sigma^2 to 1e-3), and differs from the basis without the column. Snapshots unchanged. Tests:
  `test-semireg-user.R`.
* 2026-11-29 (review-semireg-bases step 2, K): `pm_sm_parse()` keeps the tensor term as written (names of
  `sp$tensors`); `pm_sm_build()` puts it on each t2 smooth (`pm_requested`); `pm_sr_smooth_table()` adds a
  `requested` column only when a term was fitted as another (te -> t2), and `print()` says "te(x, z, k = 4) was
  fitted as t2(x,z) (penalties as random effects)". Tables of other fits unchanged (no column), so snapshots
  equal. Test: `test-semireg-tensor.R`. Step 3 (multi-block user basis) not done (maintainer: no use); the items
  "not proposed" stay out.
* 2026-11-29 (block 4 Rule no. 1 review, 7 findings, no wrong numbers): the smooth table keeps one layout; terms
  fitted as another are in `attr(tidy(fit), "requested")` (requested, fitted call with k/bs/by), printed one
  line per term (`pm_fitted` on the smooth); span message "a linear function of x[, z]; the constant is not";
  `?semireg` defines sigma_s^2 B B', says a basis with as many columns as observations is not checked against
  the fixed part (confounded; null = "none"), and documents the attribute; the gam reference (which shares the
  package's constructor) gets a direct profile-REML fit as a second reference at 1e-6; design note wording.
  Snapshots unchanged. Tests: `test-semireg-user.R`, `test-semireg-tensor.R`.
* 2026-11-29 (review-semireg-2 block 5): design note `dev/review-semireg-joint.md`. Joint rows in `anova.semireg()`
  for smooths of several blocks (and `joint =` sets), null distribution chosen by simulation among binomial
  chi-bar-square weights, parametric bootstrap and information-based weights. Speed: on a 20 x 25 pspline2d fit
  the Satterthwaite df took 4.3 of semipred's 4.6 s (numerical Hessian over the variance parameters), the
  covariance solves 0.5 s; proposed: the analytic observed information already in `pm_vcov_kr()`, checked against
  the numerical Hessian first.
* 2026-11-29 (review-semireg-joint step 1): `anova.semireg(joint = TRUE, joint_method = c("mixture", "bootstrap"),
  nboot, ncore)`: `pm_sr_joint_sets()` (one set per smooth of several blocks: t2, lvis/pspline2d components, the
  levels of a by-factor smooth; or a named list) and `pm_sr_joint_tests()` (`R/semireg-anova.R`): LRT against
  `pm_sr_refit(drop = set)`, p from binomial(k, 1/2) weights of chi2(0..k) or the parametric bootstrap
  (`pm_vc_boot()` with the set's refit). The statistic equals a direct refit without the set (1e-6). Single-block
  rows unchanged; the semireg snapshot's printed anova gains the joint rows and a header clause. Information-based
  weights (the note's third option) only if step 2's simulation needs them. The smooth vignette needs
  re-precomputing at the end of the block. Tests: `test-semireg-engine.R`, `test-semireg-tensor.R`.
* 2026-11-29 (review-semireg-joint step 3): exact Hessian of the REML deviance and Jacobian of cov(beta) in
  (theta, sigma) for lmer REML fits whose random terms have one variance each (`pm_lmer_varpar_exact()`,
  `R/varpar-exact.R`): every term from A = Z'PZ and b = Z'Py of lme4's own system [X, Z Lambda] (valid at a
  variance 0), residual terms from PVP = P, the chain rule with the gradient term; used by `pm_lmer_varpar()`
  (Satterthwaite, varcomp(), heritability(), the smoothing-parameter correction) and `pm_satt_parts()`; other fits
  keep numDeriv. Equal to numDeriv to 1e-11 (interior) and 1e-6 (variances at 0, where numDeriv is less accurate).
  On the 20 x 25 pspline2d fit: 3.7 s -> 0.09 s. Snapshots: predictmeans and covariatemeans equal at tolerance 0,
  semireg and semipred within 1e-6 (Satterthwaite df, correction). Test: `test-varpar-exact.R`.
* 2026-11-29 (review-semireg-joint step 2): size and power of the joint tests (`dev/sim-semireg-joint.R`; t2,
  s(x, by = f), pspline2d; gaussian and Poisson; 500 data sets). Binomial mixture, null rejection at 0.05: 0.026,
  0.022, 0.016 (gaussian), 0.014, 0.004, 0.006 (Poisson; the LRT is 0 in 48-92% of the Poisson data sets: Laplace
  ML puts the curves at their straight lines, as gam(method = "ML")); power 1.00, 0.85, 0.64 (gaussian), 1.00,
  0.93, 0.24 (Poisson). Parametric bootstrap (nboot 99) on 100 data sets of t2 and by: size 0.04-0.07, power
  1.00 and 0.92 where the mixture had 1.00 and 0.87 on the same sets. A mixture p below 0.1-0.2 had a null rate
  near 0.05 for gaussian fits. Decision: the mixture stays the default (valid, fast, small power loss), the
  bootstrap on request; information-based weights not added (they would not remove the Poisson shrinkage). New
  advice `joint_mixture` when a mixture joint p is in (0.05, 0.2] (`pm_advice_joint_mixture()`, `R/advice.R`).
  Test: `test-semireg-engine.R`.
* 2026-11-30: tree-improvement article, example 5.2: Table 5.9 by the steps of the book's Genstat program (Table
  C5.4, supplied by the maintainer): additive-model site effects as start, centred each cycle, `seedlot +
  seedlot.xbeta` then `site.xalfa + seedlot`, stop at a slope change below 0.001; slopes as fitted, site means
  s_i + mean(a_j). Genstat's iteration log (99.844933, 0.137336, 0.016859, 0.002328, 0.000272), all 37 slopes and
  the 6 site means agree; three seedlot means are exactly x.5, rounded the other way by Genstat (shown to one decimal).
  The earlier version scaled the slopes to average 1 (2.6% below the book's).
* 2026-11-30 (block 5 Rule no. 1 review): (1) `anova()` of fits with random curves stopped by default (their
  blocks have no smooth map): such blocks are their own set (`pm_sr_joint_sets()`); by-factor levels containing
  ":" keep their joint row (exact suffix removed). (2) The exact Hessian formed dense (p+q)^2 inverses: now
  sparse solves (Henderson's system by `Matrix::Cholesky()`, F from the q x p solve), and used only when lme4's
  factor L is at least 5% filled or q <= 200, never above q = 5000 (`pm_varpar_exact_limits`): one grouping
  factor with 2000 levels keeps numDeriv (0.04 s; the exact path 1.9 s), 1000 crossed levels 0.6 s against
  1.8 s, the 20 x 25 pspline2d 0.09 s against 3.7 s. (3) Residuals from `resp$mu` (na.exclude gave recycling
  warnings). (4) The advice range is set from the simulated 5% points (gaussian 0.1-0.2, Poisson 0.2-0.6;
  `pm_advice_joint_mixture(gaussian =)`); the simulation script stores each data set's p-values. (5) The joint
  reference is a kind (`"drop_set"`) of `pm_vc_pvalues()`, the one place for variance-test references. (7) No
  deviance function is built on the exact path (`pm_lmer_varpar()`, `pm_satt_parts()`). (8) The joint header
  line is printed only with joint rows. (9) Failed refits say so in the test column; a reduced model that cannot
  be simulated is noted (`pm_vc_boot()`). (10) One bootstrap call for all sets. (11) `smooth` help; (12) the
  exact path checks that Lambda is diagonal with theta per block. Benchmarks: `dev/benchmarks.R` "variance-parameter
  derivatives". Tests: `test-varpar-exact.R` (fill rule, na.exclude), `test-semireg-engine.R` (random curves,
  ':' levels, advice by family).
  Benchmarks (`dev/benchmarks.R`, before block 5 -> now): semipred() on the 20 x 25 pspline2d fit 71.1 -> 4.4 s;
  varcomp() 1000 crossed levels 1.00 -> 0.20 s, 2000 levels of one factor 0.07 -> 0.055 s (numDeriv kept);
  Satterthwaite df n = 1200 0.059 -> 0.017 s; the rest unchanged. Snapshots against the step-3 build:
  predictmeans and covariatemeans equal at tolerance 0, semipred and semireg within 1e-6 (only the anova header
  text differs).
* 2026-11-30: `semireg_tmb()` with a `propto()` term (spline + AR1 x AR1 with supplied correlations, the example
  the maintainer passed on): `pm_sr_satt_ddf_tmb()` gave Inf df because `vcov(full = TRUE)` lists all n(n+1)/2
  mapped entries of the supplied matrix (11360 rows for 150 plots) and `blockNumTheta` counts them too. Now the
  variance parameters' block comes from TMB's `cov.fixed` (equal to `vcov(full = TRUE)`'s block on ordinary fits,
  tested to 1e-8), and `pm_tmb_ntheta()` counts one theta for `propto()` and none for `equalto()` (also the
  `npar` of variance tests, `R/vc-test.R`). Test: `test-semireg-covstruct.R` (finite df, invariant to the scale
  of C). Spatial article, section 4: the Slate Hall layout with a simulated response (trend + AR1 x AR1 +
  nugget): blocks, AR1 x AR1 + nugget, pspline2d trend, pspline2d + AR1 x AR1 by `propto()` with the gls phi;
  over 100 trials (`dev/sim-spatial-models.R`) errors 0.46 / 0.32 / 0.36 / 0.32, SEDs matching (coverage
  0.955 / 0.945 / 0.947 / 0.936; the propto fit's SEDs are conditional on the supplied phi). On the real yields
  the spline + AR1 x AR1 fit has three spline variances near zero and a non-positive-definite Hessian (said in
  the article).
* 2026-11-30 (review of 255b32d, 7 findings, and the maintainer's requests): (1) the df of a `propto()` fit come
  from the free variance parameters (smooth blocks held at their ratios); an indefinite block of them now gives
  NA (label, advice); the fit's `not_converged` line is carried into `predictmeans()`/`semipred()`
  (`pm_sr_fit_conv_advice()`). (2) Reference test: `propto()` df = lmerTest's on an lmer with Z L (L = chol(C)'),
  within 2%. (3) One helper `pm_tmb_psi_vcov()` for the variance parameters and their covariance (df code and
  `pm_tmb_varcomp()`); `varcomp()` of propto fits works (row "<group>.scale" = exp(theta), VarCorr = exp(theta) C),
  equalto terms have no row. (4) Variance tests: a propto term one row, kind "drop" (0.5 chi2(0) + 0.5 chi2(1)),
  no few-levels note; equalto none. (5) Base `chol()` before `pm_chol_lower()`. (6) The reference scale of the
  boundary rule uses terms with estimated variances only. (7) Article: Monte Carlo SEs and the share of
  non-positive-definite propto fits (5 of 99). Found on the way: `varcomp(fit$semer, test = TRUE)` of a
  `semireg_tmb()` fit refitted from its doFit = FALSE call (another model): it stops with a pointer.
  `lme` with `pdBlocked` (Kenward-Roger, se_ranef): `formula(reStruct)` joins the blocks into ~ a + b - 1, whose
  model matrix has 59 columns for 60 effects; the design is now built per block (`pm_nlme_re_design()`), and
  `pm_basis.default()` passes only the fixed part's contrasts. Test: `test-satt-nlme.R` (= lmer KR). `plot()` for
  pm_curves results (`test-autoplot-curves.R`). Spatial article: section 3 after Williams (VSNi blog, 2026-11-04):
  blocking first (replicates fixed, rows and columns within replicates random), then AR1 x AR1, SpATS, LVIS,
  thin-plate, with and without blocks, AIC on a common fixed part (variety [+ rep] + row * col; REML likelihoods
  comparable), the best model's surface by plot() and autoplot(type = "3d"). Genstat program
  `dev/genstat/spatial-slatehall.gen` (VCOMPONENTS/TENSORSPLINE as earlier runs; V2DSPLINE/VAROWCOLUMN to check).
* 2026-11-30: Genstat 24 run of `dev/genstat/spatial-slatehall.gen` (after three syntax fixes: quotes in a
  caption, VAROWCOLUMNDESIGN's name, V2DSPLINE's options DIFFORDER/DEGREE/BASIS from its KB page, VDISPLAY's
  PRINT). Against predictmeans, REML deviance and mean SED of the 300 variety differences (unadjusted): equal to
  0.01 and 1e-4 for the blocks (with and without), AR1 x AR1 + nugget without blocks, SpATS (`center = FALSE`,
  TENSORSPLINE 14 x 9) and LVIS (V2DSPLINE DIFFORDER=1, DEGREE=1) with and without blocks. AR1 x AR1 with blocks:
  460.98 against 460.76 (Genstat's replicates.fieldcolumn variance -0.062; lme bounds it at 0). Thin-plate:
  different bases (mgcv rank 30, Genstat's full THINPLATE). VAROWCOLUMNDESIGN (AR1 structures, no surfaces) chose
  AR1 x AR1 + measurement error and dropped replicates. Test `test-genstat-spatial.R`; the article's Checks table.
* 2026-11-30 (CI, PR #59): `test-semireg-user.R` checked that a user basis with a dependent column changes the fit
  by a fixed threshold (fitted values > 1e-3 apart); on macOS the gap was 0.00079 (here 0.00219). Now each fit is
  checked against its own direct REML fit (1e-6) and the two direct fits must differ (exact, 0.00219), so the
  test no longer depends on where an optimiser stops.
* 2026-11-30 (review-classes-2, Step A): A1 (one coefficient reader) and A4 (`pm_df_rule()`) were already done. A-a:
  `pm_varcomp_fit()`'s class ladder (12 branches) is now the internal generic `pm_vc_by_class()` with one method per
  class; `?varcomp` and the shared checks (profile intervals, information) are unchanged. Snapshots diag and semireg
  identical at tolerance 0; tests varcomp, vc-test, model-classes pass.
* 2026-11-30 (Step A-b): `pm_r2_piepho()`'s class branches (9) moved into the internal generic
  `pm_r2_mixed_parts()` (methods merMod and glmmTMB; X, beta, covB, Z, random terms, Lambda, residual weights, and
  glmmTMB's working variance); the R2 arithmetic is unchanged. Snapshot diag identical at tolerance 0; R2_model() of
  glmmTMB Poisson, nbinom2, 0/1 binomial, weighted gaussian and glmer Poisson identical at tolerance 0.
* 2026-11-30 (Step A-c): `permmodels()`'s class rules as two internal generics: `pm_perm_statistic()` (the statistic
  of the raw scheme: glm LR/Wald/F, gls/lme Chisq) and `pm_perm_raw_check()` (aovlist refused; glmer/glmmTMB need
  Freedman-Lane), the aovlist message once instead of twice. Snapshot perm identical at tolerance 0; permutation
  tests pass.
* 2026-11-30 (Step A-d): `pm_resid_data()` is an internal generic (methods: polr, clm, clmm, multinom, vglm refuse
  class responses; aovlist by strata; default), and the residual type and x axis come from `pm_resid_kind()`
  (glm, glmerMod, glmmTMB, lme/gls, default). Snapshot diag identical at tolerance 0; residplot, pm_check,
  model-classes, ordinal and categorical tests pass.
* 2026-11-30 (Step A-e): `pm_coef_table()` (boot-parts) and the parametric bootstrap parts of the variance tests
  (`pm_vc_boot_parts_fit()`: merMod, glmmTMB, pm_lm_reml, glm; `pm_vc_boot_parts()` only unwraps semireg fits) are
  internal generics. Snapshots perm and semireg identical at tolerance 0; vc-test (bootstrap), bootmodels, permutation,
  semireg-engine and model-classes tests pass.
* 2026-11-30 (Step A7): the internal generics that hold class code are listed in the header of `R/adapter.R`;
  `?pm_coef` ("What a new class gets") points to them. Step A ends: `inherits()` calls 323 -> 290, the remaining
  ladders 3-6 branches each. No change in output (six snapshots identical at tolerance 0 through A-a to A-e).
* 2026-11-30 (Step A Rule no. 1 review, 6 findings, all fixed): (1) `R2_model()` (piepho) of 0/1 binomial
  lmer/glmer/glmmTMB fits with a link without a fixed latent variance (cauchit, log): the binary weight was NULL, so
  the residual variance 0 and R2 100% (pre-existing); now the working variance, as `pm_r2_resvar()` did for glm
  (cauchit glmer: 100% -> 8.6%). (2) One rule `pm_r2_latent_var()` (pi^2/3, 1, pi^2/6 or NULL) for piepho (mixed and
  other classes) and nakagawa. (3) `?pm_coef` says the class generics are internal and that anova(), pm_check() and
  some option checks still decide by class; the map in R/adapter.R adds `pm_freq_w()` and lists those. (4)
  `pm_perm_check(model, method)`: aovlist refused for both schemes, glmer/glmmTMB for raw only (no caller guard);
  the default "why" text is NULL. (5) `test-class-refusals.R`: the moved refusals and the cauchit R2. (6) One
  `pm_quiet()` for the 11 local copies. Snapshots perm, diag, semireg identical at tolerance 0.
* 2026-11-30 (Step B): classes without an adapter through emmeans or marginaleffects (`R/foreign.R`).
  `pm_means_model()` passes every model through `pm_foreign()`; the source is chosen once (`pm_fb_source()`):
  native (`pm_native_classes`, or the user's own `pm_*` methods), emmeans (an `emm_basis` method found as emmeans
  finds it), default (`coef()`/`vcov()` agree in size; as before), marginaleffects. The wrapped model keeps its
  class with "pm_foreign" appended and the parts in `attr(, "pm_foreign")`. Level 2: `emm_basis()` rows for
  predictmeans' grid (xlev of the fit), coefficients, covariance, per-row df (`pm_df()`; zero rows Inf), link from
  `misc$tran`, scale name `misc$inv.lbl` (coxph "hazard"); betareg `mode = "link"`; a basis whose columns or
  coefficients change with the grid (response-scale pseudo bases) or with posterior draws stops. Level 3: exact
  Jacobian of `get_predict(type = "link")` by central differences, refused unless the second differences vanish and
  the predictions equal X b (no offset). df label from `pm_df()`'s attribute (`pm_inference()`: "emmeans" or
  "asymptotic (z)"); `settings$source`; advice `foreign_basis`. Checked against emmeans to 1e-6 (betareg link and
  response scale, rq, survreg, coxph, mmrm incl. Satterthwaite df of means and pairs); level 3 = level 2 to 1e-13
  on betareg and rq. Before: betareg, rq, survreg stopped; mmrm ran with normal df (Inf) instead of mmrm's.
  `test-foreign.R`; the made-up class of `test-model-classes.R` had a `vcov()` that failed (5 names for 6 rows),
  fixed. Not linked to the fallback: `predictmeans(lm(y ~ factor(x)), "factor(x)")` stops ("undefined columns",
  `pm_estimate()` tables), open.
* 2026-11-30 (Step B Rule no. 1 review, 15 findings):
  - (1) emmeans' df functions get the estimable columns only, as emmeans calls them (mmrm with an empty cell stopped);
  - (2) the joint F df from the class's own rule for several rows when it has one (mmrm: `df_md()`, through
    `pm_df(joint = TRUE)` in `pm_inference()`), else the smallest;
  - (3) offsets are left out (0) as for every class, and the advice says so;
  - (4, 11) back-transformed values of a foreign class are named by emmeans' scale or "inverse link of the linear
    predictor", relative to the baseline without an intercept, never mean/median (so no bias_adjust advice);
  - (5) `bias_adjust` without `sigma` stops for these classes, and a non-finite variance stops anywhere;
  - (6) an unknown link name falls back to `insight::link_inverse()`, else the advice gives the link scale;
  - (7) `df_method = "residual"` replaces a `pm_df()` method;
  - (8) the df label says how the df are made ("Satterthwaite (mmrm, through emmeans)", "emmeans (one df for all
    rows)", "emmeans (per row)", "asymptotic (z)");
  - (9) a basis with more rows than the grid (`rqs`) stops;
  - (10) an S4 class takes the default methods when they work, else stops;
  - (12) docs: section title, Bayesian classes named, offsets;
  - (13) `settings$source` in contrastmeans, covariatemeans/semipred (`pm_curve_settings()`), pm_slopes and semireg
    means; `?advice` row lists pm_slopes;
  - (14) emmeans errors are wrapped in one message;
  - (15) the mmrm test is skipped on CRAN.

  `test-foreign.R` gains cases (1), (2), (3), (4), (5), (7) and (9). The six snapshots are identical without
  `settings$source`.
* 2026-11-30 (Step B article): `vignettes/articles/other-classes.Rmd` (pkgdown only): how the source is chosen;
  betareg (= emmeans, response scale, plot); mmrm (within-visit pairs with Satterthwaite df, joint test with
  `df_md()`, Kenward-Roger fit); survreg/coxph labels; refusals (rqs); own adapter. Rendered with the branch build
  without chunk errors; listed in `_pkgdown.yml`.
* 2026-11-30 (Step C): native adapters for mmrm and betareg (`R/adapter-mmrm-betareg.R`), both on
  `pm_native_classes`.
  - mmrm: coefficients (`complete = TRUE`), `vcov()` (mmrm's adjusted one for Kenward-Roger), contrasts of
    `x_matrix`; `pm_df.mmrm()`: `df_1d()` per row, `df_md()` for joint tests with its F (`pm_inference()` takes
    `attr(, "stat")`); `pm_df_rule.mmrm()` warns on another df method. Label "Satterthwaite (mmrm)",
    "Kenward-Roger (mmrm, vcov = "...")".
  - SAS PROC MIXED (`proc-mixed-reference.csv.gz` runs 12/16, `proc-mixed-ar1.csv.gz`): Satterthwaite 77/77
    (UN) and 118/118 (AR(1), 5 missing); `vcov = "Kenward-Roger-Linear"` = DDFM=KR (UN) and KR(FIRSTORDER) (AR(1)),
    all values. mmrm's default KR covariance differs (UN mean SE 0.678 vs SAS 0.690, below the unadjusted):
    advice `mmrm_kr_parametrisation`.
  - betareg: mean model, its link, z (`pm_df_rule.betareg()`); with `| temp` = emmeans to 1e-13. glm.nb = emmeans
    (crossed model; nested models differ by the documented weighting rule).
  - `pm_df()` methods now apply for any `df_method` but "residual" (so a fit's own method named explicitly is kept).
  - `pm_foreign(m, source)` forced on a native class prepends "pm_foreign" (fallback checks in `test-foreign.R`).
  - Article renamed "Other model classes: mmrm, betareg, emmeans and marginaleffects" (rq as the emmeans example).
  - `test-mmrm-betareg.R`.
* 2026-11-30 (Step C Rule no. 1 review, 7 findings, all fixed):
  - (1) mmrm with `df_method = "residual"` gave z tests labelled "residual" (mmrm has no `df.residual()`); now the
    fit's own df (`pm_df_rule.mmrm()` returns `own = TRUE`, used by `pm_inference()`);
  - (2) `bias_adjust` on link-scale models without random effects (glm, betareg) stops, since the inverse link
    already is the mean (before: `sigma` applied and labelled "bias adjusted");
  - (3) advice `mmrm_kr_parametrisation` only when mmrm's covariance gives the SEs (not with a user `vcov`;
    `pm_advice_common(vcov = )`);
  - (4) `pm_df_rule.mmrm()` compares methods case-insensitively; methods mmrm does not offer say "not available";
  - (5) the advice text is one line;
  - (6) test file named right in comments;
  - (7) the fallback is not forced on S4 classes.

  Tests in `test-mmrm-betareg.R`, `test-foreign.R`.
* 2026-11-30 (spatial article review):
  - `residvariogram()` draws its plot, so the article's extra `autoplot()` calls drew each variogram twice; now one
    call each, with `autoplot(v)` / `type = "surface"` named in the text.
  - Section 4 and `dev/sim-spatial-models.R` simulate with phi_row 0.84, phi_col 0.9 (maintainer). 100 trials,
    all fitted:
    - blocks 0.364 / 0.378 / 0.959;
    - AR1 x AR1 0.186 / 0.184 / 0.946;
    - pspline2d 0.198 / 0.196 / 0.946;
    - pspline2d + AR1 x AR1 (propto) 0.188 / 0.182 / 0.941, 96 positive-definite Hessians.
  - The first run lost 4 data sets to a bug: `pm_sr_satt_ddf_tmb()` failed in `eigen()` when glmmTMB's covariance
    had NaN (Hessian not positive definite); now NA df (z, labelled), test in `test-semireg-covstruct.R`. The
    script guards each `predictmeans()` and counts fits with limits.
  - Wording of sections 1-4 made more logical: a roadmap; fitted phi quoted; block SED 1.08 as in the table. Every
    quoted number was checked against a render.
* 2026-11-30 (Step C2, survival models): native adapters `R/adapter-survival.R`.
  - coxph: design without intercept and without strata/frailty/cluster/tt terms (`pm_fixed_terms.coxph()`, now used
    by `pm_model_info()`); vcov the robust one with `cluster =`.
  - coxme: fixef/vcov; its `model.frame()` has no rows, so `pm_recover_data()` ignores an empty frame.
  - survreg: vcov without Log(scale); exp back-transformation for log-time distributions.
  - All three: z tests (`pm_df_rule_z()`); `pm_scale_name()` names the back-transformed scale (and the fallback's
    label now goes through it); advice `survival_model` (robust: population-averaged; frailty/coxme: conditional);
    no bias_adjust advice, and bias_adjust stops with the scale's name.
  - SAS PHREG/LIFEREG run 2026-11-30 (`dev/sas/survival-results-2026-11-30.pdf`): every printed digit equal for
    Efron, Breslow, strata, robust, Weibull, log-normal and exponential (contrasts with ecog 3, one patient: within
    1.5e-4 relative, SAS stops at GCONV 1e-8 on a flat likelihood); gamma frailty equal at SAS's variance,
    log-normal frailty estimates equal and SEs within 0.1% (REML-based in SAS; frailty variances themselves differ
    by engine).
  - `test-survival.R`; coxme in Suggests. `test-foreign.R` forces the fallback on survreg/coxph.
  - Plots planned (P1-P4 in `dev/review-classes-2.md`).
* 2026-11-30 (Step C2 plots, P1-P4):
  - P1 `autoplot(type = "pairs")` (`pm_pairs_plot()`, `R/autoplot.R`): forest plot of the pairs table, simultaneous
    limits when adjusted, ratios on a log axis; `pm_ratio_kind()` adds `hazard.ratio` (coxph, coxme) and
    `time.ratio` (survreg) columns. Hazard ratios equal SAS (0 vs 1 0.664, 0 vs 2 0.401).
  - P2 `survmeans()` (`R/survmeans.R`): S(t) per level at a stated covariate pattern (other factors from `at`,
    default first level with a message; covariates at means): coxph through `survfit()`, survreg analytic with
    the delta method; medians with limits. Checked: survreg medians and SEs = `predict(type = "quantile")` to 1e-13,
    S(t) = `psurvreg()`, delta SE = numerical gradient to 1e-11, Cox medians = `survfit()`. No averaging over other
    factors (curve covariances are not available, so the limits would be approximate). `autoplot()` with panels
    for a second factor.
  - P3 `R/diag-survival.R`: residplot of coxph (deviance residuals vs lp; scaled Schoenfeld vs time per
    coefficient) and survreg (deviance; Cox-Snell plot, residuals = -log S checked against `psurvreg()`);
    `pm_check()` of survival fits: outliers, PH tests = `cox.zph()` table, Distribution info for survreg; the
    normal-model checks are no longer run on them (before: Shapiro-Wilk on Cox residuals).
  - P4 article: hazard-ratio forest plot, survival curves and medians, PH check.
  - Tests in `test-survival.R` (74 expectations).
* 2026-11-30 (Step C2, Rule no. 1 review, 14 findings fixed):
  - Cox means were relative to "covariates at 0, first levels", so they changed with the coding of the factors.
    The design is now centred at the column means of the fit's design over the data (`pm_surv_centre()`; coxph
    stores 0 for 0/1 columns in `$means`, so the model matrix is used; coxme keeps the true means). Means equal for
    treatment, relevelled and sum coding (`test-survival.R`); hazard ratios unchanged (SAS checks still pass).
  - Terms with coefficients outside the fixed design (`tt()`, `pspline()`, `ridge()`, interactions with `strata()`,
    `frailty(sparse = FALSE)`) stop naming them (`pm_surv_supported()`); `frailty.gaussian()`/`frailty.t()` are
    taken as frailties (`pm_surv_frailty_rows()`); strata/frailty/cluster variables from one helper
    (`pm_surv_special_vars()`).
  - `survmeans()`: stratified Cox models give one curve per row with its stratum's baseline (= `survfit()`), values
    past the last follow-up time are NA (were carried forward), unknown names in `at` stop, stratified survreg
    (a scale per stratum) stops; help on the default times corrected.
  - Labels: survival axes and titles name the quantity (`pm_surv_axis()`); `trans = exp` on coxph gives
    `hazard.ratio` columns; gaussian/logistic survreg have no survival-time name and no ratios.
  - Advice: robust SEs without a cluster, `cluster()` in the formula, robust survreg; no invalid `cluster =` code
    for nested coxme terms.
  - Diagnostics: rows dropped by `na.exclude` left out, Cox-Snell Nelson-Aalen weighted and skipped for a scale per
    stratum, Schoenfeld panels per term for frailty fits.
  - `autoplot(type = "pairs")`: limits taken after the `atvar` filter; more than 100 pairs stop.
  - Shared helpers: `pm_check_row()`, `pm_check_finish()`, `pm_id_count()`; `pm_df_rule.betareg()` calls
    `pm_df_rule_z()`.
  - Regression from the C2 work: `pm_recover_data()` used the survival fixed terms for every class, dropping the
    `predvars` of `poly()`; only survival fits use them now (test in `test-adapter.R`).
* 2026-12-01 (Step D, conformance matrix): `tests/testthat/helper-conformance.R` defines 27 classes (the 13 of
  before plus glm.nb, semireg, polr, clm, clmm, multinom, vglm, mmrm, betareg, coxph, coxph with frailty, coxme,
  survreg, rq), 15 functions and the refusals with their messages; `test-model-classes.R` runs the matrix (572
  expectations) and compares means, SEs, differences with emmeans for 21 classes (1e-6; mixed 2%; Cox pairs only).
  Table for the other-classes article from `dev/conformance-matrix.R`. Fixed: `pm_get_data()` of S4 fits whose
  `model.frame()` fails (VGAM without VGAM attached; `pm_s4_na_action()`), `covariatemeans()` of coxme (empty model
  frame), `permmodels()` of an unsupported class names the classes it handles (`pm_perm_auto_method()`).
* 2026-12-01 (Bayesian fits, dev/review-bayes.md D1-D6; the maintainer asked for all steps and plots; decisions of
  section 5 taken as proposed): `R/bayes.R`. brmsfit and stanreg are wrapped by `pm_bayes_wrap()` (fixed part of
  the mean, data, coefficient draws named as the design, link; stanreg inherits lm/lmerMod and never reaches their
  code); `pm_inference()` has a posterior branch (`pm_inference_posterior()`: posterior mean and covariance, no df);
  `predictmeans()` and `contrastmeans()` build their tables from the draws (`pm_bayes_means()`,
  `pm_bayes_contrasts()`): median, posterior.sd, equal-tailed limits, pd; back-transformation per draw;
  `bias_adjust` per draw (`pm_bayes_popmean()`: Gauss-Hermite 31/61, `pm_normal_mean()` where they differ);
  simultaneous bands (`pm_bayes_band()`, Besag et al. 1995) and letters only with `adj`; `p.rope` with
  `equivalence`; empty cells compared on common cells (`pm_common_rows()`); `autoplot()` types means, pairs, draws.
  D4: `varcomp()` (names as frequentist) and Nakagawa `R2_model()` per draw. D5: `pm_check()` (Rhat, bulk/tail ESS,
  divergences), `residplot()` (trace, density by chain), advice ids posterior_not_converged and
  posterior_few_draws, `pm_draws()` exported, article `bayesian`, stanreg in the class matrix. D6: brms weibull,
  lognormal, exponential: time ratios, hazard ratios exp(-k d) per draw, `survmeans()` per draw (conditional or
  `marginal = TRUE`). Other front ends stop (`pm_bayes_refuse()`). References: emmeans' draws (1e-12), bayestestR
  eti/p_direction/rope (exact), integrate() per draw, brms VarCorr(), survreg() and lm() as checks of sense
  (`test-bayes.R`; fixtures `tests/testthat/_data/brms-*.rds` from `dev/bayes/make-test-fits.R`).
* 2026-12-01 (the maintainer: an article for survival analysis, in the style of the spatial article):
  `vignettes/articles/survival.Rmd`, the lung study from data to checks, results, plots and random effects (frailty,
  coxme, brms), with a Checks table against the SAS run of 2026-11-30 (largest differences per run; values from
  `dev/sas/survival-results-2026-11-30.pdf`, tested in `test-survival.R`). The survival section of the
  other-classes article is shortened to a pointer.
* 2026-12-01 (Rule no. 1 review of Step D and the Bayesian block, 15 findings, all fixed; `test-bayes.R` has a case
  for each):
  - rstanarm nested random effects (`g2:g1`) were split at the first colon, so `bias_adjust` and R2 used one variance
    of two, and `varcomp()` named them as covariances: one parser of the random-effect draws, `pm_bayes_re()`, groups
    matched by name; names equal `varcomp()` of glmer.
  - rstanarm fits used every data row (also rows with a missing response or outside `subset`): the rows of the fit.
  - `scale()`, `poly()`, `ns()` were recomputed on the grid: terms with the fit's `predvars` (rstanarm: from all
    rows, as lm; brms: the rows used); R2 builds its design from the data rows.
  - Weibull pair plots showed time ratios labelled "hazard ratio": the plotted ratio names the axis.
  - brms families whose mu is not the mean (zero-inflated, hurdle, shifted, cox, ...) were not refused: allow-list
    `pm_bayes_brms_families`; non-linear formulas (`btnl`), modelled distributional parameters (their coefficients
    left out of the mean), `0 + Intercept` give clear stops.
  - A transformed response (`log(y) ~`) was not seen: the response is kept in the formula, so it is detected and
    back-transformed, labelled as the median of the original scale.
  - Log-normal was always survival: survival only with `cens()`; `bias_adjust` gives exp(mu + sigma^2/2 + ...)
    per draw for log-normal and the mean over the random effects for Weibull/exponential; ratios only on the exp
    scale (`pm_bayes_ratio_kind()`).
  - `pm_bayes_popmean()` took 23 s for wide random effects: Gauss-Hermite 31/61, then the trapezoid rule in z
    (steps 0.02/0.01, exponential convergence), vectorised; 1.3 s, exact to 1e-15.
  - `?pm_draws` example used an internal function: `pm_draws.brmsfit()`, `pm_draws.stanreg()`.
  - `permlmer()` and `df_term()` refuse Bayesian fits clearly; advice on R2 and survmeans results; tail ESS in the
    advice; parameters read by name (`pm_bayes_par()`), not every random effect; S(t) written once.
  - R CMD check: the aovlist message of `permmodels()` restored (Step D's refusal came first), `stats::nobs`,
    `what` documented.
* 2026-12-01 (the maintainer: document the limits that remain): `?pm_draws` gains the sections "What is done for
  Bayesian fits", "What is not done" and "Accuracy and checks" (no outside reference for Nakagawa's R2 per draw
  and the brms survival quantities; a SAS BAYES run would be one); `?R2_model`, `?varcomp` and `?survmeans` say what
  they do for Bayesian fits; Limits sections in the bayesian and survival articles; open items in
  dev/review-bayes.md section 5. While documenting, `survmeans(marginal = TRUE)` moved from a fixed 61-node
  Gauss-Hermite rule (no accuracy check, poor for wide random effects) to the checked quadrature of
  `pm_bayes_popmean()`, which now takes functions of the cell (each draw's shape and log time).
* 2026-12-01 (next open item of the Bayesian note): `covariatemeans()` and `pm_slopes()` of Bayesian fits
  (`pm_bayes_curves()`, `pm_bayes_curve_diff()`, `pm_bayes_slopes()`): each point, difference and slope from the
  draws; simultaneous Besag band over the covariate with `band = "simultaneous"`; back-transformation per draw
  (`pm_bayes_trans_opt()`, the rule of pm_setup()); equal to emmeans' and emtrends' draws (`test-bayes.R`).
  The curve-difference plot accepts a table without SEs and df; curve titles say "credible interval"; axis labels
  name the quantity whose posterior median is shown.
* 2026-12-01 (the maintainer: the four open items of the Bayesian note):
  - E1: `pm_joint()` and `contrastmeans(joint = TRUE)` of Bayesian fits give the posterior region through 0
    (`pm_bayes_joint()`: d2, the Mahalanobis distance of 0, and p.contour, Box and Tiao's contour probability); by
    hand, and near the F test with a flat prior and n = 600.
  - E2: brms `cox()` (hazard ratios; design centred as coxph), `cumulative()` (latent means, odds ratios of a higher
    class; `mean_type = "prob"` / `"mean_class"` per draw, also averaged over the random effects with bias_adjust),
    zero-inflated (poisson, negbinomial, binomial, beta) and hurdle (poisson, negbinomial, lognormal, gamma) families
    (conditional means of mu; `mean_type = "overall"` per draw, ratios of overall means). Overall means and class
    probabilities equal brms' `posterior_epred()`; cox() hazard ratios near coxph(). Fixtures
    `tests/testthat/_data/brms-{zero_inflated,hurdle,cox,cumulative}.rds`.
  - E3: random slopes in bias_adjust, R2 (Johnson 2014) and marginal survival curves: `pm_bayes_zvar()`, z' Sigma z
    per draw and row; checked by hand (exp(eta + s2/2)) and against lmer's R2 with slopes.
  - E4: Nakagawa's R2 per draw equals `performance::r2_nakagawa()` of glmmTMB held at the draw (gaussian with random
    slopes, Bernoulli; an aggregated binomial differs by definition: performance's observation-level variance against
    the latent pi^2/3). Survival: `dev/sas/survival-bayes.sas` (LIFEREG and PHREG BAYES, PROC MCMC Weibull frailty,
    SAS-computed summaries of the same draws) written, to be run by the maintainer (run on 2026-12-01: see the
    E4 entries below).
* 2026-12-01 (E6-E9): brms `sratio()`, `cratio()`, `acat()` (logit) class probabilities per draw (= posterior_epred
  exactly); overall means with zi / hu modelled by predictors (`pm_bayes_zi_part()`: the part's linear predictor at the
  means' grid cells, averaged with W; its variables not in the mean averaged over their levels equally; = hand
  computation); survival curves of brms `cox()` fits (`pm_bayes_cox_base()`: I-spline of brms' baseline basis times
  the sbhaz draws; the construction reproduces brms' log_lik() to 2e-15; near survfit(); NA beyond the boundary knot;
  medians with draws beyond reported with their share, column `beyond`); MCMCglmm through its Sol draws (data given or
  stored, gaussian/poisson/categorical, random intercepts, units variance in bias_adjust; = emmeans' draws).
* 2026-12-01 (E5, Rule no. 1 review of E1-E4, 15 findings): overall means of zero-inflated / hurdle fits are now
  computed at every cell of the reference grid with the family's inverse link (was exp / plogis whatever the link)
  and averaged over the cells with the means' weights on the response scale (was: the link-scale mean put through the
  formula), so they equal brms' posterior_epred() averaged over the other factors (new fixtures brms-zip-softplus.rds,
  softplus link, and brms-hurdle-nb.rds, both y ~ A + B + (1 | g); to 1e-10); a modelled zi / hu is averaged as a
  probability over the variables the mean lacks. Ordinal latent means are x'b - mean(thresholds), as clm and emmeans
  (differences unchanged; probabilities from x'b). p.contour = (b + 1) / (S + 1) with its smallest value printed; the
  test against lm's F p-value is within 3 Monte Carlo SEs. Random effects of distributional parameters (sigma, zi)
  are left out of the mean's variance (kept in varcomp()); cox() random slopes use the uncentred variable. Clear stops:
  modelled disc (checked before the draws are read), modelled shape / sigma of a hurdle negbinomial / lognormal with
  mean_type = "overall", grouped thresholds; class labels from the factor's levels or 1..K. Labels: overall pairs
  (estimate: linear predictor of mu; ratio: overall means), conditional zi / hu means with bias_adjust, "(random
  effects at zero)" only with random effects; settings$bias_adjust. tidy(what = "probs"), tidy(what = "joint");
  contrastmeans(joint =) documented for Bayesian fits. One check for missing random effects (pm_bayes_zvar(need =)).
  dev/sas/survival-bayes.sas: percentiles by PROC UNIVARIATE (PROC MEANS has no 2.5 / 97.5), notes on the percentile
  definition (SAS default = R type 2) and the intercept (SAS log scale vs brms log mean), header and comment fixed.
  The maintainer's re-run of dev/sas/pm-reference-ar1.sas (15 CSV files) equals the stored reference exactly.
* 2026-12-01 (Rule no. 1 review of E5-E9, 12 findings): overall means of zero-inflated / hurdle fits: the pairs are
  the log ratios of the overall means (was: differences of the mu part, so pd, bands and letters judged mu next to
  overall means; autoplot drew exp of the mu difference as "ratio"), on the cells both means have when cells are
  empty (pm_bayes_overall_pairs(), from the comparison weights pm_common_rows()$W, new in R/empty-cells.R);
  bias_adjust integrates the random effects of zi / hu as well (pm_bayes_re(part =); stop when mu and zi effects are
  correlated); new fixture brms-zi-re.rds (= hand integration; a/c ratio on the common cell = by hand). MCMCglmm:
  categorical fits (stored as "multinomial") accepted with two classes (= emmeans' draws), means at units = 0
  labelled as not the mean, pm_draws.MCMCglmm(), grouping factors with a dot. Fixture brms-zip-sqrt.rds replaced by
  brms-zip-softplus.rds (the sqrt link left the sign of each cell's eta unidentified: Rhat 1.8; the test now checks
  Rhat). cox(): log_lik() reference test (censored rows, 1e-10); NA below the spline's lower boundary. Class
  probabilities labelled "at each mean's latent predictor (factors not in the mean averaged on the latent scale, as
  for clm)" (maintainer's question: average the probabilities over the cells instead?). zero_inflated_binomial
  overall means labelled per trial. E4: the maintainer's SAS run of dev/sas/survival-bayes.sas (LIFEREG, PHREG, MCMC
  with BAYES) agrees with predictmeans on the brms fits: log time ratios within 0.005, hazard ratios within 1.1%,
  frailty-model S(t), marginal S(t) and medians within 4.5% (PROC MCMC intercept ESS 14); test-bayes.R.
* 2026-12-01 (the maintainer: class probabilities averaged over the cells): `mean_type = "prob"` and `"mean_class"`
  of polr, clm, clmm and parallel vglm fits (`pm_ord_class()`, `R/ordinal.R`) and of brms ordinal fits
  (`pm_bayes_probs()`) average each reference-grid cell's probabilities (and their gradients) with the means' weights,
  replacing D2's average of the latent predictor; = emmeans' mode = "prob" / "mean.class" over contact (estimates and
  SEs to 1e-6, polr/clm/clm-probit) and = posterior_epred() averaged over contact; clmm population averages per cell
  (= integrate()). The latent means are unchanged. Kmatrix builds the grid for these mean types.
* 2026-12-01 (handover; the maintainer moves to another AI): HANDOVER.md rewritten for the state at a9e014b
  (branch, commits not yet in a PR, open steps in order, the Bayesian block's map, lessons); AGENTS.md made
  assistant-neutral (the Rule no. 1 review checklist `.claude/agents/rule1-reviewer.md` followed by hand).
* 2026-12-02 (Rule 1 review of a9e014b): advice `ordinal_latent_average` still said the probabilities were at the
  latent means, not cell averages; replaced by `ordinal_cell_average` ("averages over the cells of ..."), `?advice`
  table and tests updated. New reference test: vglm cumulative(parallel = TRUE) probabilities and mean class over
  contact = emmeans mode = "prob" / "mean.class" of the same clm model (estimates 1e-6, SEs 2%: expected vs
  observed information). Bayesian empty-cell case (finding 3) left open: no fixture.
* 2026-12-02: `coef<-.corAR1xAR1` (`R/cor-ar1xar1.R`) gets `@exportS3Method NULL` beside its `@rawNamespace`
  registration, which silences roxygen's "needs @export" warning; NAMESPACE unchanged (roxygen's
  `@exportS3Method nlme::coef<-` writes an unparsable line for a replacement generic).
* 2026-12-02 (R CMD check NOTEs): the internal adapter methods `pm_coef`, `pm_vcov`, `pm_basis`, `pm_contrasts`,
  `pm_linkinv` for `pm_catfit` and `multinom` (`R/categorical.R`) are registered (`@exportS3Method`): their
  generics are exported, so check reported them as unregistered methods. Dispatch is unchanged (the generics live
  in the same namespace); test-categorical.R and test-ordinal.R pass. Example and usage lines of `corAR1xAR1`,
  `pm_check`, `pm_draws`, `spatial_splines` and `survmeans` wrapped under 100 / 90 characters.
* 2026-12-02 (examples against current arguments): every help-page example, vignette and article parsed and each
  predictmeans call checked against the function's arguments and `pm_defunct_table`. Only `predictmeans(plot =
  FALSE)` was stale (accepted, does nothing): removed from `?DataExam5.2`, `?pm_boxcox` and the tree-improvement
  article. The 1.x calls in `vignettes/migrating.Rmd` stay (they show the stop, inside try()).
* 2026-12-02 (review finding 3 closed): brms cumulative logit fixture with an empty cell
  (`_data/brms-cumulative-empty.rds`, wine without warm:yes; identified coefficients Rhat <= 1.003, the empty-cell
  interaction 1.26 as expected). `pm_bayes_probs()` averages the observed cells with the 1.x warning; class
  probabilities and mean class of temp = posterior_epred() averaged over the same cells, to 1e-10 (test-bayes.R).
  Fitted on Windows with backend cmdstanr (chosen in make-test-fits.R when CMDSTAN is set; rstan otherwise).
* 2026-12-02 (E4 part a, SAS same draws): the maintainer's CSVs of `dev/sas/survival-bayes.sas` (PROC MCMC and PHREG
  BAYES draws, DATA-step summaries). predictmeans' own survival formulas (`pm_bayes_surv_s()`, the closed-form
  median, `pm_bayes_popmean()` for the marginal S(t), hazard ratios exp(-k d)) applied to SAS's draws, mapped to the
  brms parametrisation (E = b0 + lgamma(1 + sigma) + x'b, k = 1/sigma), reproduce all 17 SAS summaries (2.5%, 50%,
  97.5%, quantile type 2 = PCTLDEF=5) within 8e-4 relative (sd_inst 2.5e-3: OUTPOST rounding), and PHREG's
  HAZARDRATIO medians and limits to the printed 4 decimals. Draws in `tests/testthat/_data/sas/`; test in
  test-bayes.R. No adapter class added: pm_draws() on these draws worked in a prototype, but the test checks the
  formulas directly.
* 2026-12-02 (block F, dev/review-bayes-2.md; the maintainer agreed F1-F3, F4 several responses and F5 mixtures stay
  limits): F1 brms categorical(): class probabilities per draw (softmax at each cell, averaged over the cells of the
  mean), the multinom layout (class a factor of the means, pairs within a class; mean_type "prob" with log odds
  ratios, "prob_diff", "link"); = posterior_epred() averaged over Cont to 1e-10, within 1% of nnet::multinom (flat
  priors); fixture brms-categorical.rds (housing). F2 MCMCglmm us() and idh(): pm_bayes_re() reads "a:b.g" and "a.g";
  varcomp() rows as lme4's, z' Sigma z exact against the VCV by hand. F3 MCMCglmm ordinal: a cumulative probit with
  tau_1 = 0 and latent sd sqrt(1 + units) (the probabilities of an observation; the maintainer's decision), = the
  formula of predict.MCMCglmm (checked to 0 against predict(marginal = ~ judge)); bias_adjust adds the random-effect
  variance.
* 2026-12-02 (Rule 1 review of block F, 7 findings): (1) contrastmeans(), pm_joint(), pm_slopes(), covariatemeans()
  of a brms categorical fit used the first class predictor only: now stop (pm_bayes_cat_refuse()); (2) MCMCglmm
  corg()/corgh()/ante*() structures were read as us(): now stop, naming the function; (3) MCMCglmm ordinal latent
  means and pairs were in units of sqrt(1 + units): divided per draw (standard probit scale; within MC error of
  clm(link = "probit")), label says so; a fit whose 'units' is not fixed stops (not identified); (4) outside
  references added: predict.MCMCglmm(marginal = ) (to 1e-10), clm probit (10%), lme4 VarCorr (35%, skewed variance
  medians); (5) the stop for a factor in us(f):g names the coding difference; (6) brms categorical with random
  effects: untested, documented as "random effects at zero" only (no bias_adjust); (7) ?pm_draws wording for the
  ordinal probabilities with bias_adjust.
* 2026-12-02 (block F follow-up, the maintainer's request): brms categorical() with random effects. The class
  predictors' random effects enter pm_bayes_re() as parts (sd_g__muc2_...); bias_adjust = TRUE averages each cell's
  softmax over the normal random-effect vector of the draw (covariance z' Sigma z across predictors, so correlated
  terms are included) by a product Gauss-Hermite rule (21 and 31 points per predictor must agree to 1e-6; up to 4
  classes; vectorised over draws and nodes, about 5 s for 2,000 draws, 6 cells). Checked: typical cluster =
  posterior_epred(re_formula = NA) to 1e-10; the quadrature = nested integrate() for one draw to 1e-8; population
  means within 1% of brms' simulation of 400 new groups. Fixture brms-categorical-re.rds (simulated, 3 classes,
  (1 | g)).
* 2026-12-02 (F5, the maintainer's decision; F4 several MCMCglmm responses stays a documented limit): brms
  mixture(). pm_bayes_wrap() reads the components (mu1, mu2, ...: same formula, their families, links and sigma /
  shape / phi), the mixing proportions theta (fixed) and whether the components are ordered (brms order = "mu").
  pm_bayes_mix_means(): mean_type = "overall" (default) the overall mean sum_k theta_k E_k per draw at each cell,
  averaged over the cells (label-free); "conditional" the mean of each component (component a factor of the means,
  its theta beside it), only for ordered components, else a stop (labels can switch). Other front ends stop.
  Checked: = posterior_epred() to 1e-10; component means = the draws of b_mu1/b_mu2; near the simulated truth.
  Fixture brms-mixture.rds (two gaussian components).
* 2026-12-02 (Rule 1 review of F5, 9 findings): (1) pm_draws() of a mixture labels its draws as the first
  component's; (2, 3, 7) R2_model(), varcomp(), pm_check(), residplot() of a mixture stop clearly
  (pm_bayes_cat_refuse()); (4) binomial components with trials() stop; (5) only a lognormal component's sigma is
  read, a modelled one stops; (6) a mixture with random effects: fixture brms-mixture-re.rds, typical cluster =
  posterior_epred(re_formula = NA) to 1e-10; (8) the label says brms orders the intercepts; (9) every component cell
  against posterior_epred(dpar = "mu1"/"mu2") to 1e-10.
* 2026-12-02 (docs, examples in one place): vignette R2_glmm cut to a short start linking to article R2-GLMM (its
  Examples 1, 2 and 4 were copies); article overview cut from 1177 to ~410 lines: a table of where each task is
  shown, keeping only ATP (repeated measures) and Drug (GLM with covariate); its semireg Examples 4-8 moved
  unchanged to the new article semireg-examples (pkgdown menu and index). References updated in migrating.Rmd and
  R/data.R. Help pane showed no vignettes: the install had been run without build_vignettes = TRUE (AGENTS.md
  updated). dev/sas/pm-reference-agridat.sas: PROC MIXED KR references for agridat yates.missing, harvey.lsmeans
  and john.alpha, for the coming real-data examples.
* 2026-12-02 (docs, structure): predictmeans.Rmd: Why -> example -> means/tables/plots/df/weights/contrasts ->
  "Covariates and the reference grid" (was "Models with covariates") -> "When to use predictmeans, emmeans or
  marginaleffects" (moved from before the example) -> "Where to go next" (was "More"); the stale line "Bayesian fits
  ..., which predictmeans does not handle" corrected. resampling.Rmd.orig: "Which to use" moved after the setup;
  the two "Testing random effects" sections grouped under one heading (varcomp / permlmer subsections); outputs
  unchanged (re-knit). missing-cells.Rmd: "What counts as a cell" before "An empty cell". smooth.Rmd not re-knit
  (only optimizer-level digits differed).
* 2026-12-02 (docs, real-data examples): SAS run of dev/sas/pm-reference-agridat.sas (results PDF in dev/sas/).
  predictmeans = SAS (REML, DDFM=KR) for agridat yates.missing (9 missing plots, no empty cell; F, means, SEs, KR
  df, pairs), harvey.lsmeans (sire(line) random, covariate at its mean; F, line and damage LS-means, pair df) and
  john.alpha (variance components, F for gen, means, SED mean/min/max 0.2708/0.2618/0.2773 to 1e-5). New
  tests/testthat/test-sas-agridat.R (skip_if_not_installed("agridat")). agridat added to Suggests. Examples:
  missing-cells "Missing plots without an empty cell" (yates.missing), sas "Harvey's LS-means example",
  checking "Incomplete blocks: an alpha lattice" (john.alpha); chunks run only when agridat is installed.
* 2026-12-02 (maintainer: fewer dependencies): agridat removed from Suggests; the three data sets copied into
  data/ as yates_missing (n, p, k stored as factors), harvey_lsmeans and john_alpha, with help pages in R/data.R
  (source and MIT credit to agridat 1.27 / Kevin Wright, original references) and in _pkgdown.yml. Tests and
  vignettes load them with data(); no conditional chunks left.
* 2026-12-02 (docs, duplicates D5/D6/D15): specify_contrast() example moved from predictmeans.Rmd to contrasts.Rmd
  (predictmeans.Rmd keeps a short "Contrasts" paragraph with the link); the brms Weibull survival example removed from
  the bayesian article (it repeated section 6 of the survival article; now a paragraph and an anchor link); the coxph
  example removed from other-classes (link to the survival article); migrating.Rmd permutation section links to
  vignette("resampling"); the survival article links back to the bayesian article. bayesian.Rmd and survival.Rmd not
  re-rendered here (brms fits); the edited lines are prose and links.
* 2026-12-02 (docs, headings): tree-improvement: headings "Example x.y (p. n)" by the book's example numbers (the
  invented section numbers 2.1 ... 8.5 dropped; they skipped and did not match the examples), "continued" and "(p. n)"
  written one way, bold markup removed, tabs "Book Way" / "My Way" -> "As in the book" / "With predictmeans".
  Vague headings: ordinal "Things predictmeans checks" / "Checks" -> "What predictmeans guards against" / "How the
  numbers were checked"; bayesian "Checks of the numbers" / "Limits" -> "How the numbers were checked" / "What is not
  supported"; survival "Checks" / "Limits" -> "Checked against SAS" / "What is not supported"; spatial "Checks" ->
  "Checked against Genstat"; smooth "More situations" / "More" -> "Other model forms" / "Further reading" (.orig and
  knitted .Rmd edited alike, no re-knit); response-scale and contrasts "More" -> "Further reading". No in-page
  anchors pointed at the old headings.
* 2026-12-02 (end of the docs block): devtools::test() 682 tests, 0 failures/errors, 2 skips (Windows; glmmTMB
  Hessian positive definite), 3 expected warnings; R CMD check 0 errors, 0 warnings, 0 notes (18 min);
  dev/build-site.R builds the site. Survival article: brm() failed to compile through rstan on Windows ("invalid
  connection" from sink), so the chunk sets options(brms.backend = "cmdstanr") when cmdstanr is installed; its
  prose figures updated to that run (largest Rhat 1.003; institution variance 0.015, 95% up to 0.11).

## Plot style (2026-12-02; design note `dev/review-plot-style.md`)

* One style list `pm_style_defaults` in `R/plot-style.R` holds every colour, transparency and width; no colour is set
  elsewhere (except the names `pm_curve_style_defaults` keeps for `plot_args`/`style`). `pm_theme()` (theme_bw, light
  major grid, no minor grid, legend on top; `open = TRUE` for bar charts) ends every ggplot. Estimates dark blue
  `#08519C`; group colours Okabe-Ito with black moved to fifth (orange, sky blue and yellow are below 3:1 contrast on
  white); smooths through residuals orange (`trend`); guide lines (0 of residuals, QQ, 1:1) grey40; the reference
  line of no difference dashed red `#CB181D`, linewidth 0.8 (was 0.5) in pairs, differences, variograms and
  Bayesian pairs. Band alpha 0.30; point alpha by `pm_point_alpha(n)` (residplot's rule for n > 200, now shared by
  the survival diagnostics, whose points were ten times lighter).
* Bar charts cut intervals at 0 (`pm_bar_clip()`, maintainer's choice (a)): only in panels whose bars share a sign,
  since across signs a cut can hide an overlap of comparison intervals (1656 of 10000 simulated opposite-sign
  pairs); the cut end has no cap; captions from `pm_plot_cut_text()` (`R/advice.R`). Tables unchanged.
* Base graphics of `permlmer(plot = TRUE)` (`R/permlmer.R`, `R/permglmm.R`) take colours and widths from
  `pm_base_par()` (lwd = linewidth * .pt); the observed-statistic line is now dashed.
* `plot()` methods for `pm_bayesmeans`, `pm_survmeans`, `pm_variogram` and `pm_residplot`; all `plot()` methods go
  through `pm_plot_via_autoplot()`. `test-plot-methods.R` fails if a class gains `autoplot()` without `plot()`.
* Tests: `test-plot-style.R` (clip rule, overlap kept for same-sign bars by simulation, WCAG contrast and
  deutan/protan separation with colorspace), `test-plot-methods.R`. colorspace and vdiffr in Suggests.

## Splines block 1: cov_reduce for semireg means (2026-12-03; plan `.posit/assistant/plans/2026-12-02-0038-plan.md`)

* `predictmeans()` of `semireg()`/`semireg_tmb()` fits ignored `cov_reduce`: the semireg branch called
  `pm_semireg_means()` without it, so covariates were always at their means. Now passed through
  `pm_srm_design()` -> `pm_semi_design()` -> `Kmatrix()`; the smooth basis is averaged over the same reference-grid
  rows (`pm_refgrid_average()`), so fixed and smooth parts use the same rows and weights.
* Check (`test-semireg-cases.R`): `cov_reduce = median` equals `predict(fit, re.form = NA)` at the median;
  `"average"` equals the mean of `predict()` over the data rows (1e-8). Before the fix both returned the mean-x value.
* Source of the finding: an outside review given by the maintainer, checked against `R/predictmeans.R` before the fix.

## Splines block 2: spline bases in the formula (2026-12-03)

* Checked, not changed: `bs()`, `ns()`, splines2 `bSpline()`, `naturalSpline()`, `mSpline()`, `iSpline()` and
  `poly(raw = TRUE)` in lm, lmer and glmmTMB give `predict(re.form = NA)`'s means at a new x and averaged over the
  data (`cov_reduce = "average"`) to 1e-15; `ns()` curves and SEs equal `predict(se.fit = TRUE)`; slopes equal the
  central difference of `predict()` (emtrends differs by about 0.004 through its larger default step, so it is
  not the reference). New `tests/testthat/test-spline-bases.R`.
* Found: a wrapper (`myns <- function(x) ns(x, df = 4)`) has no `makepredictcall()`, so `predvars` cannot keep
  its knots; every grid then gets its own knots (curves off by 0.22 here; `predict.lm()` has the same flaw).
  New `pm_basis_stable_check()` (`R/Kmatrix.R`, called by `pm_grid_basis()`): the basis of the first half of the
  data must equal those rows of the full basis, else stop. Cost about 5 ms per `Kmatrix()`; full suite 694 tests,
  0 failures (no false stops).
* Outside-review claims tested: "every listed basis has makepredictcall" holds for splines/splines2 (tests);
  rms::rcs and lspline not tested (not installed as Suggests), so not claimed.
* Rule added to CLAUDE.md: when to build a spline into predictmeans and when to reuse other packages.
* Rule 1 review (blocks 1-2, uncommitted diff): (1) the wrapper test failed with "object 'myns' not found": a
  wrapper returning an "ns" object fails inside lm() itself (splines' makepredictcall.ns() looks the wrapper up
  by name), not in predictmeans; the test now uses a plain-matrix wrapper and a centring wrapper (both stop with
  the message). (2) an error on half the rows (too few values for the basis) was reported as an unstable basis;
  now no verdict. R CMD check 0/0/0; check_pkgdown() clean.

## Splines block 3: mgcv gam smooth types (2026-12-03)

* Checked, no code change: for `gam()` fits with `s(bs = "tp", "ts", "cr", "cs", "cc", "ps", "cp", "ds", "bs",
  "ad", "gp")`, `s(x, by = g)`, `te()`, `ti()`, `t2()`, 2-d `s(x, z)`, and `s(blk, bs = "re")` /
  `s(x, blk, bs = "fs")` (left out by default), `predictmeans()` means and SEs at new x (and z) and
  `covariatemeans()` curves and SEs equal `predict.gam(se.fit = TRUE, exclude = )` to 1e-15. Binomial: link
  means and SEs equal predict.gam(), response means its inverse link, response SEs p(1 - p) SE (delta method).
  New `tests/testthat/test-gam-smooths.R` (main test `skip_on_cran()`, about 7 s).
* df: gam means use the residual df (`settings$df_method = "residual"`, n minus the total edf, about 223-234
  here); binomial: z (Inf). Unchanged in this block; whether gam means should use another df is an open question for the maintainer.
* Not covered: "so"/"sw"/"sf" (soap film: needs a boundary), "sos" (sphere), "mrf" (needs a neighbourhood
  structure), shape-constrained "sc" (from the outside review, not verified in the installed mgcv); multi-predictor families
  (gaulss, ziplss, multinom) not checked. The review's count of mgcv selectors is not used in docs.

## Splines block 4: more semireg bases, ti() message, df of gam means (2026-12-03)

* `semireg()`/`semireg_tmb()` with `s(bs = "ts")`, `"cc"`, `"cp"` (and `"cr"`, `"ps"`, `"cs"` again): fitted
  values, predictmeans() means and SEs at a new x equal `gam(method = "REML")`/`predict.gam()` to 5e-8 (lme4) and
  5e-8 (TMB); residual sigma equal. The -2 REML log-likelihoods differ for "cr" (3.70) and "ps" (4.18) and
  agree for "ts", "cs", "cc", "cp" (no unpenalised slope). The fits are the same; the cause is likely the REML
  term of the slope moved to the fixed part (lme4 vs mgcv parametrisation), not verified. Tests in
  `test-semireg-formula.R`. No code change.
* `ti()` error reworded: the limit is semireg's independent random-effect blocks (overlapping penalties), not
  random effects in general; names `t2()`, `s(x1, x2)` and `mgcv::gam()` (accepted by predictmeans).
* df of `gam()` means (question from block 3). predictmeans uses the residual df n - sum(edf), the same as
  emmeans (equal in every simulated fit). Simulation (`gam(y ~ g + s(x, bs = "cr", k = 10))`, f = sin(2x),
  sd 0.5, 1000 fits each, Monte Carlo SE about 0.007), coverage of nominal 95% intervals:

  | n | df | mean at x = 1.2: t(residual) | z | pair b - a: t | z |
  |---|---|---|---|---|---|
  | 24 | 17.4 | 0.910 | 0.887 | 0.962 | 0.944 |
  | 45 | 37.6 | 0.954 | 0.948 | 0.942 | 0.937 |
  | 90 | 81.8 | 0.967 | 0.965 | 0.936 | 0.934 |

  The df matter only at small n, where t is closer to 95% than z. The remaining error (0.91 at n = 24, 0.967 at
  n = 90 for the mean at one x) comes from the smooth's bias and its Bayesian covariance (pointwise coverage of
  these intervals is known to vary along x; their average over x is near nominal, Nychka 1988, Marra and Wood
  2012), not from the df. Decision proposed: keep the residual df (= emmeans); no change. Not tested: the
  smoothing-parameter-corrected covariance `vcov(fit, unconditional = TRUE)`.

## Splines block 4b: user basis with its own penalty; gam coverage (2026-12-03)

* `s(x, bs = "user", xt = list(basis = f, penalty = S))`: the basis columns get the penalty lambda b'S b instead
  of iid coefficients. `pm_user_penalty()` (`R/semireg-smooth.R`) checks S (size, finite, symmetric, positive
  semi-definite, at least 2 penalised directions) and scales it; the smooth's `S` is it, `rank` its rank, and
  `null.space.dim` its null space, so `smooth2random()` turns the penalised part into a random-effect block and
  the null space into fixed terms (`pm_sm_fixed_terms()`: the line for second differences, the constant only for
  first differences), as for mgcv's own bases. With a penalty `xt$null` defaults to "none"; any other value
  stops (the null space already is the fixed part). The span check against the fixed part is not run then
  (N empty): a B-spline basis spans the constant, which the penalty's null space shares with the intercept,
  handled by smooth2random()/the fixed-term search as for `s(bs = "ps")`.
* Check (`test-semireg-user-penalty.R`): mgcv's own "ps" B-spline basis (`splineDesign()` on its knots) with
  `crossprod(diff(diag(12), differences = m))`, m = 1, 2, equals `gam(s(x, bs = "ps", k = 12, m = c(2, m)))`
  (REML, with a random block effect): curves and SEs (semipred) to 3e-8, semireg_tmb means to 6e-9, slopes
  (deriv = 1) vs central differences of predict.gam() to 1e-5; m = 1 has no fixed slope. The plan named
  `mgcv::gam(paraPen = )` as reference; in a prototype paraPen with the same basis/penalty (sum-to-zero by a QR
  of the column sums) also matched to 1e-7, but the test uses the simpler "ps" equivalence.
* Fixed on the way (found by the prototype, older than this block): an expression with an empty argument in the
  formula, e.g. `xt = list(basis = function(x) cbind(...)[, -1])`, stopped semireg() with "argument "a" is
  missing" in `pm_special_terms()` (`R/misc.R`); the same walker in `pm_coerced_vars()` (`R/refgrid.R`). Both
  now skip empty arguments (index loop; `for (a in as.list(e))` itself fails on the empty symbol).
* gam coverage (question from block 4): `gam(y ~ g + s(x, bs = "cr", k = 10))`, f = sin(2x), sd 0.5, 1000 fits
  each, 15 x values on (0.1, 2.9), t with residual df. Coverage of nominal 95% (MC SE about 0.007 for single x;
  less for the average over x):

  | n | averaged over x: vcov | unconditional | z | at x = 1.2: vcov | unconditional | SE ratio unc/cond |
  |---|---|---|---|---|---|---|
  | 24 | 0.908 | 0.929 | 0.886 | 0.897 | 0.926 | 1.09 |
  | 45 | 0.948 | 0.958 | 0.941 | 0.951 | 0.964 | 1.05 |
  | 90 | 0.957 | 0.962 | 0.954 | 0.960 | 0.965 | 1.03 |

  Averaged over x the intervals are near nominal from n = 45 (as Nychka's result says); at n = 24 both are low,
  the smoothing-parameter-corrected covariance helps (0.908 -> 0.929) but does not reach 95%. Not adopted as a
  default (one design; at n >= 45 it over-covers slightly). Proposed: keep `vcov(fit)` and the residual df;
  possibly offer `vcov = vcov(fit, unconditional = TRUE)` through the existing `vcov` argument (not checked
  whether predictmeans passes a user vcov for gam).
* Rule 1 review of block 4b (4 findings): (1) a penalty whose null space is beyond the quadratic (4th
  differences, or a non-polynomial null space) stopped with "write it in the formula": the message now names
  xt$penalty and the null spaces allowed (`pm_sm_fixed_terms()`, flag `sm$pm_user_penalised`), and the help says
  so; (2) the penalty was checked twice: now once, its size against the basis after the basis check;
  (3) tests added: 3rd differences (I(x^2) fixed, = gam ps m = c(2, 3)), factor `by` (= gam s(x, by = g, bs =
  "ps")), sparse `Matrix` penalty (= dense), the 4th-difference stop; (4) S stored dense (mgcv's smooth objects
  hold dense S; left as is). The reviewer also matched a two-covariate tensor B-spline with a Kronecker penalty to
  gam(paraPen =) (1.7158 / 0.7427) and ran random curves, id sharing, varcomp(), anova() and deriv with a penalty.

## Splines block 5: vignette (2026-12-03)

* `vignettes/smooth.Rmd.orig`: example of `bs = "user"` with `xt$penalty` (cubic B-splines from `splines` and a
  second-difference penalty; its means and SEs equal `mgcv::gam(paraPen = )` on the same basis to 1e-7, checked
  by hand, not in the vignette), and a section "Which spline, where": the three routes (formula basis / gam /
  semireg), each row as tested in blocks 2-4b, with cautions (wrappers, I-splines are not monotone fits, te()/ti(),
  iid user bases). Re-knit with `dev/precompute-vignettes.R` (figure chunk numbers shift by one). Docs only.

## Splines block 6: covariatemeans(vcov = ) (2026-12-03)

* Checked: `predictmeans(vcov = vcov(fit, unconditional = TRUE))` and `pm_slopes(vcov = )` already used a user
  covariance for gam fits (SEs of means and pairs = X Vu X' from the lpmatrix; `settings$vcov` "user matrix").
  `covariatemeans()` had no `vcov` argument: it went to `...` and stopped with "the condition has length > 1".
  Added `vcov = NULL`, passed to `pm_inference()` (the one place, as `pm_slopes()`); curves, curve SEs and curve
  differences (`contr`) equal the lpmatrix SEs with Vu; an lm check (V x 1.3 -> SE x sqrt(1.3)). Test in
  `test-gam-smooths.R`.

## Splines block 7: default covariance of gam fits (2026-12-03, the maintainer's decision)

* Simulation (`gam(y ~ g + s(x, bs = "cr", k = 10))`, eta = g effect + sin(2x), 1000 fits each, 15 x values,
  z intervals; gaussian rows from block 4b with t):

  | family, n | curve over x: vcov(fit) | unconditional | pair b - a at x = 1.2: vcov(fit) | unconditional | SE ratio |
  |---|---|---|---|---|---|
  | poisson 60 | 0.951 | 0.959 | 0.960 | 0.961 | 1.04 |
  | poisson 150 | 0.957 | 0.961 | 0.946 | 0.946 | 1.02 |
  | poisson 300 | 0.959 | 0.962 | 0.956 | 0.956 | 1.02 |
  | binomial 60 | 0.918 | 0.933 | 0.945 | 0.946 | 1.09 |
  | binomial 150 | 0.894 | 0.913 | 0.943 | 0.946 | 1.09 |
  | binomial 300 | 0.911 | 0.929 | 0.941 | 0.942 | 1.08 |

  Pairs (no smoothing bias): the same. Binomial curves under-cover with both; the correction gives about +0.02.
* Decision (maintainer, from three options): the rule of `semipred()` for semireg: unconditional for
  non-gaussian, plain for gaussian; same option `predictmeans.semi_unconditional`. New `pm_vcov_gam_default()`
  (`R/vcov.R`), called in `pm_inference()` when no `vcov` is given, so predictmeans(), covariatemeans(),
  contrastmeans(), pm_slopes() and pm_joint() all use it; `settings$vcov` "unconditional (smoothing parameters)".
  Fits without `Vc` (no smoothing-parameter covariance from mgcv) keep `vcov(fit)`.
* Checks: SEs = `predict.gam(se.fit = TRUE, unconditional = TRUE)` (binomial test in `test-gam-smooths.R`);
  option FALSE and `vcov = vcov(fit)` give `predict.gam()`'s plain SEs; gaussian unchanged; full suite 702 tests,
  0 failures (no existing reference used a non-gaussian gam).
* Rule 1 review (3 findings, fixed): (1) `stats::family()` has no method for `gamm()$gam`, so every gamm fit
  stopped: now `model$family$family`; (2) `bam()` stores `Vc`, but `predict.bam(unconditional = TRUE)` says the
  correction is not available (SEs differed by 5e-4): bam keeps `vcov(fit)`; (3) several linear predictors
  (gaulss, ...): no reference, and predictmeans' SEs already differed from predict.gam() there (0.040, a separate
  open point): kept on `vcov(fit)` (`fam$nlp > 1`). Tests for all three. The reviewer also matched nb() and tw()
  to predict.gam(unconditional = TRUE) exactly, and found GCV/UBRE and quasi fits (no Vc) labelled "model".
* Open (older than this block): predictmeans() of gaulss fits differs from predict.gam()'s first linear predictor
  (solved in splines block 8).

## Splines block 8: gam fits with several linear predictors (2026-12-03)

* Cause: for families with several linear predictors (gaulss, gammals, gevlss, shash, twlss, ziplss),
  `predict.gam(type = "lpmatrix")` has the columns of all of them (`attr(, "lpi")`), and `pm_basis.gam()` used
  the whole row, so each mean added the scale predictor's value at that row: gaulss mean 0.565 vs
  predict.gam()[, 1] 1.270, SEs 0.164 vs 0.118. A silently wrong answer since gam support began.
* Fix in `pm_basis.gam()` (`R/adapter.R`): the columns of the other predictors are set to 0, so every front end
  gives means of the first (location) predictor on its link scale. New advice `gam_first_predictor`
  (`R/advice.R`, in `?advice`) says so, and that it is not back-transformed when the link is not the identity.
* Checks: gaulss means, SEs, pair SEs and covariatemeans curves equal `predict.gam()[, 1]` and the first block of
  `vcov()` (1e-8); ziplss and twlss means and SEs equal `predict.gam()[, 1]` (exactly). Independent program:
  the parametric location-scale model `gam(list(y ~ f + x, ~ x), gaulss)` vs `glmmTMB(y ~ f + x, dispformula
  = ~ x)` (ML both): means within 2e-5, SEs within 4e-6, and glmmTMB's equal emmeans. Test in
  `test-gam-smooths.R`.
* No SAS/Genstat run needed: this is a fault in assembling the design row; the reference is mgcv's own
  prediction of the first predictor, and glmmTMB/emmeans as a second program for the same model.
* Not done: means of the scale/shape predictors, response-scale means for these families (e.g. twlss mean,
  ziplss overall mean), multinom/mvn (nlp handled differently; not checked).

## Splines block 9: response-scale means of twlss, gammals and ziplss gam fits (2026-12-03)

* twlss and gammals: the first predictor is the log mean (gammals reports an "identity" link for it, but
  predict(type = "response") is exp of it, checked). New `pm_linkinv.gam()` (`R/adapter.R`) gives exp for them, so
  `response` columns, ratios and delta-method SEs follow the usual back-transformation; twlss response SEs equal
  predict.gam(type = "response", se.fit = TRUE) (1e-8).
* ziplss (a hurdle Poisson): `mean_type = "overall"` gives the mean of the response p lambda / (1 - exp(-lambda)),
  lambda = exp(first predictor), p = 1 - exp(-exp(second)), per grid cell then averaged with the means' weights
  (`pm_ziplss_overall()`, `R/zero-inflation.R`, through `pm_zi_overall_est()`, as glmmTMB's overall means: log
  means, ratios, exp back). Gradient over both predictors' coefficients; covariance mp$vcov (the default of block 7).
  `mean_type = "conditional"` (default) stays the first predictor, with advice saying it is not the response mean.
* References: means = predict(type = "response") (1e-8, also averaged over a second factor); SEs and log-ratio SEs
  = numDeriv delta method on all coefficients (1e-6). mgcv 1.9-5's own response SEs for ziplss are not used: its
  `ziplss()$predict` computes v.e from the first block twice (the variance of the presence predictor is left out),
  so they are smaller (0.253 vs 0.269); posterior simulation of the hurdle mean (20,000 draws) gave 0.270,
  agreeing with ours. Second program: the parametric hurdle model in glmmTMB (truncated_poisson + ziformula):
  means within 3e-4, SEs within 1%.
* Single-link assumptions fixed: `pm_back_deriv()` and `pm_ratio_kind()` (`R/tidy.R`) read `family()$link`, a
  vector for these families (an error); now `pm_means_family()`, the family of the scale the means are on.
* Advice `gam_first_predictor` now says per family what the means are (twlss/gammals: mean of the response;
  ziplss conditional: log Poisson parameter, not the response mean; ziplss overall: response means). Settings
  `component` is "overall"/"conditional" for ziplss.
* Test: twlss needs mgcv attached to fit (its ll calls ldTweedie() unqualified); the test attaches it.
* Not done: gaulss/shash response means (location is the mean for gaulss already, identity link); twlss power
  and scale; covariatemeans() curves of ziplss overall means (says "applies to glmmTMB" and gives the
  conditional curves: closed in splines block 10).

## Splines block 10: ziplss overall curves; means of other linear predictors (2026-12-03)

* `covariatemeans(mean_type = "overall")` for ziplss: before, a message said "overall" was for glmmTMB only and
  the first-predictor curves were given. Now `pm_zi_check()` accepts ziplss, and covariatemeans() builds each
  curve point from `pm_ziplss_overall()` (one grid row each) as a linear predictor in all coefficients (rows J/m
  plus a constant column), back-transformed with exp: curves = predict(type = "response"), SEs and the `contr`
  log ratios and their SEs = numDeriv delta method (1e-6). `settings$component` "overall".
* `mean_type = "lp2"`, `"lp3"`, ... (the maintainer's choice of API over a new argument): means and curves of
  that linear predictor of a gam with several (gaulss sd on the logb scale, ziplss presence, twlss power/scale, ...), on its
  own scale, not back-transformed; `pm_gam_set_lp()` (`R/adapter.R`) tags the model, `pm_basis.gam()` keeps
  that predictor's columns, `pm_linkinv.gam()` and `pm_means_family()` give no back-transformation for k > 1.
  gaulss lp2 means, SEs and curves = predict.gam()[, 2] (1e-8). Stops for k beyond the fit or one-predictor
  models. predictmeans() and covariatemeans() only (contrastmeans, pm_slopes, pm_joint have no mean_type).
* `pm_cov_back()` read `family(model)$link` (a vector here): now `pm_means_family()`.
* Rule 1 review of blocks 8-10 (4 findings): (1) CONFIRMED: the gam_first_predictor note offered
  `mean_type = ...` in contrastmeans() and pm_slopes(), which have no such argument: the pointer is now given only
  for predictmeans() and the curve functions (`has_mean_type`); (2) twlss lp2 SE 64164 on gamSim data: checked,
  equal to predict.gam(se.fit = TRUE)[, 2] (a poorly determined intercept-only power predictor), not a fault;
  (3) user vcov with ziplss overall: used (vcov x 2 -> SE x sqrt(2)); a wrong size stops with the size message;
  (4) ziplss overall SEs already have an outside reference in the tests (numDeriv delta method, 1e-6). The
  reviewer's gammals "7.2039 vs 7.2027" did not reproduce at fixed covariates (exp(eta1) = predict(type =
  "response") exactly; the difference was covariate averaging).
* Single-predictor gam families unchanged by blocks 8-10: predictmeans() means and pairs and covariatemeans()
  curves of binomial, poisson, nb, tw, betar, ocat and cox.ph fits are identical (tolerance 0) to `05ddba4`
  (that commit's code run from `git archive`). multinom and mvn (nlp = 2) changed: they had the same fault as
  gaulss (both predictors added); now = predict.gam()[, 1] (e.g. mvn means 0.21 -> 1.25, the first response's
  mean), and `mean_type = "lp2"` gives the second. Advice text for them says what the first predictor is.
* Final Rule 1 review of the splines branch (`9e7f35d..HEAD`; blocks 4 and 6 had not been reviewed): (1) the
  `mean_type = "lpK"` note printed "link ''" for multinom/mvn: now "the log odds of class k against class 0" /
  "the mean of response k"; (2) `covariatemeans(mean_type = "overall", vcov = )` for glmmTMB silently dropped the
  user's vcov (labelled "user matrix"): now stops, as predictmeans() does (ziplss uses it, unchanged); (3)-(4)
  three new tests over 0.5 s without CRAN mode now start with `skip_on_cran()`. Test for (1)-(2).

## Splines housekeeping (2026-12-03)

* HANDOVER.md: commit table and block 10 line (multinom/mvn, review status). `vignette("smooth")`: a row for gam
  fits with several linear predictors in "Which spline, where", a caution on the gam default covariance, and a
  gaulss example (means = predict.gam()[, 1] and [, 2], checked). Wording: gaulss's second predictor is the sd on
  mgcv's "logb" scale, log(sd - b), not the log sd (mgcv's ?gaulss); corrected in the help, NEWS and this log.

## Website build without Stan packages (2026-12-04)

* The pkgdown job on GitHub compiled all 253 packages from source (no binaries for Ubuntu 26.04 and R 4.6 yet): rstanarm took
  21 minutes and failed once, so a PR check took about an hour. The articles `bayesian` (rstanarm) and `survival` (brms, section 6) are
  now precomputed like the resampling and smooth vignettes: sources `vignettes/articles/*.Rmd.orig`, output by
  `dev/precompute-vignettes.R`, figures in `vignettes/articles/figures/`. The workflow removes brms, rstanarm and rstan from the
  Suggests of the runner copy of DESCRIPTION, so they are not installed there. No user-visible change, no NEWS.md entry.

* `contr_scale` help and ratio plot label (2026-12-06): with `contr`, `"model"` plots exp(difference) (ratio or odds ratio) on a log axis with the line at 1; the help of `covariatemeans()` and `semipred()` says so and points to `diff`, `LL`, `UL` for the log-scale difference, and the y label of `pm_diff_plot()` ends with "log axis". No `contr_scale = "link"`: the log-scale difference is the same picture as the ratio plot. Text only; no change in results.

* `semipred(contr = )` columns `ses` and `SE_contr` (2026-12-06): both are set from `tab$ses` in `R/semipred.R`, so they never differ; the help says so. `SE_contr` is kept for linear models and 1.x scripts (`test-semipred.R`, `test-curves.R`, `test-reference-v1.R` use it). Text only.

* Empty cells in semireg fits (2026-12-07): `pm_sr_beta()` (`R/semireg-engine.R`), the estimated fixed effects in the order of X and CovMat (glmmTMB `fixef()` keeps dropped columns as NA), now used by `pm_sr_cov_idx()`, `pm_semi_design()`, `pm_sr_uncond()`, the zi overall means and `semireg_tmb()` weights; `pm_io_row_df()` gives NA for a non-estimable row. `semipred(contr = )` with a curve over an empty cell compares on common cells (`pm_sp_common_cells()`, from `pm_empty_cells()$compare()`; column `over`). Smooth parser: `by` must be one variable; `(s(x) || g)` stops. Checks (`test-semipred-scenarios.R`): s(x, by = A) gaussian = mgcv REML (fit 1e-4, SE 1e-3), both engines; empty-cell curves = the fit on one factor of the observed cells (both engines, unconditional TRUE/FALSE); contr with s(x, A*B) over B = u = cell difference to 1e-8, as `predictmeans()` of a glm (`over` "B u"); with s(x, A:B) the levels average their observed cells (B has no effect of its own).

* Docs (2026-12-07): smooth vignette table `\|` (shown literally by pandoc inside backticks) replaced by `<code>... &#124; ...</code>`; new section "Curves by two factors, and an empty cell" (by = AB vs s(x, A:B) vs s(x, A*B); empty cell a:v; contr over B = u) and a paragraph on contr plots (ratio on log axis, `diff`/`ses`/`SE_contr`, response scale band vs model-scale marks); same example in `?semipred`; `?semireg` says `by` takes one variable and what an empty cell gives. Vignette regenerated (17 figures), `pkgdown::check_pkgdown()` clean.

* SAS reference for semireg (2026-12-07, to be run; run the same day, next entries): `dev/semireg-sas-export.R` writes `dev/sas/semireg-reference.sas` (PROC MIXED gaussian s(x, by = A); GLIMMIX Laplace Poisson s(x, A*B) with empty cell a:v; data and design columns inline; ESTIMATE rows = semipred() design rows, curves and differences on common cells) and `dev/sas/semireg-reference-predictmeans.csv`. Export checked: Z blocks = smooth bases (4e-16), D column order = block order. Tests once the output is uploaded.

* Rule no. 1 review of b53f510..HEAD (2026-12-07; 7 findings): (1) contr + deriv with an empty cell gave the curve difference as the slope difference (common-cell rows rebuilt from the plain basis): now a clear stop, as for (2) mean_type = "overall" (zi columns; was a dimnames error), boundary and row-wise bias_adjust (5, possible mismatch of bt$v rows), all in `pm_sp_common_cells()`; (3) deriv on a term with an empty cell stopped in `pm_deriv_ranges()` on the NA curve: NA now counts as not significant; (4) the `by` stop rejected one-variable calls (factor(B)): now only `by` with two or more variables stops. Answered: (6) predictmeans() pairs of semireg fits with an empty cell already carry their own common-cell rule (Kmatrix); not changed here; (7) the SAS run is pending (dev/sas/semireg-reference.sas); the test compares with the cell curves of the same fit and with a refit on one factor of the observed cells. Tests added to test-semipred-scenarios.R.

* Advice on covariate ranges (2026-12-07; from the maintainer's Nematode example: BVgroup nearly a cut of FEC1BV): `pm_cell_regions()`, `pm_in_region()`, `pm_cell_factor()`, rules `pm_advice_cell_ranges()` (extrapolation_cell), `pm_advice_contr_overlap()` (contr_overlap), `pm_advice_confounded()` (covariate_confounded), `pm_advice_low_df()` (low_df_contrast), gathered by `pm_advice_ranges()` and used by `pm_semipred_advice()` and `pm_covariatemeans_advice()`; thresholds in `pm_advice_limits` (overlap 0.2, range_margin 0.1, range_points 0.1). Maintainer's decisions: advice only (no change of the grid), 20%, all models, surfaces by semiboundary() per cell (convex hull for small cells, box for points on a line). semipred(contr=) now computes the two curves' df for the advice (`tb$curve_df`). Print: "include 0 (no difference)". Tests `test-advice-ranges.R` (ranges by hand; fires on confounded data, silent on balanced data); `test-advice-lines.R` unchanged; vignette section "A factor and a covariate that carry the same information".

* `dev/build-cran.R` (2026-12-07): builds the CRAN tarball from a git commit (`git archive` streamed through R, so git writes nothing outside the repository), drops `tests/testthat/_data/brms-*.rds`, builds with pkgbuild into `c:/Work 2022/predictmeans-cran` (or `options(pm.out = )`), optional `check` (R CMD check --as-cran, NOT_CRAN=false). Replaces the copy step of `predictmeans-cran/build-tarball.R`. Run on ec1463b: 3.97 MB, same file set as the 2.0.1 CRAN tarball apart from new tests and renumbered vignette figures; check 0 errors, 0 warnings, 1 NOTE (development version number). HANDOVER release steps updated. No package change, no NEWS.md entry.

* extrapolation_cell extended (2026-12-07; from the maintainer's AgeGroup curves averaging over BVgroup): a curve of `vars` is checked against every cell of `vars` x the model's other fixed factors (`avg`); per level the points where some cells lack data and their share; contr checks the two curves' cells too; surfaces without factors: points inside the data box but outside `semiboundary()` of all the data (not with boundary = TRUE); surfaces per level: wording for surfaces, own boundary per level. Checks: counts equal to ranges by hand (test-advice-ranges.R), copper surface count equal to `pm_points_in_poly()` on `semiboundary()` by hand, boundary = TRUE silent, regular field grid silent, WarsawApts flags Wola (data from 1950, curve from 1930). Articles print no semipred results, smooth vignette unchanged.

* Rule no. 1 review of 022d861..HEAD (2026-12-07; 9 findings): (1) every RCBD covariatemeans() got extrapolation_cell (blocks averaged over): the factors averaged over are now only those in a term with the covariate (`pm_fixed_factors(model, data, covs)`); (2) covariate_confounded fired only when every pair of levels was disjoint: now on any pair below 20%, counting pairs, help text says so; (3) a covariate constant within levels fired it: such levels are left out (aliased_covariate); (4) `pm_cell_regions()` 18 s on 1e5 points x 20 cells: outline from at most 1000 points per cell (4.8 s), regions computed once per call (`region()` cache in `pm_advice_ranges()`); (5) copper not found in the test: `data(copper)`; (7) factor() in the formula counted; answered: (6) levels without data are reported by nonestimable/empty-cell advice; (8) curve_df: both sources are the df of the same curves (curves path and the two contrast curves); (9) lmer KR error on the RCBD not from this diff. Tests added to test-advice-ranges.R.

* SAS program (2026-12-07): first run in SAS Studio (9.4): both models converged and gave every ESTIMATE row; PROC EXPORT was refused (no write access), and a `;` inside the header comment ended it. Now full-precision PROC PRINT tables, comment fixed. Awaiting the Results window of the rerun.

* SAS run of dev/sas/semireg-reference.sas (2026-12-07, SAS OnDemand): model 1 (gaussian s(x, by = A), PROC MIXED) equals semipred() to about 5e-6 relative in variances, curves, differences and SEs (`test-semipred-sas.R`, `_data/sas/semireg-gauss-proc-mixed.csv`). Model 2 (Poisson s(x, A*B) with empty cell): not comparable: lme4 has 3 of 5 variances at 0 and SAS 4 of 5 (flat likelihood, G matrix not positive definite, fixed-effect SEs 0), curves differed up to 3% and SEs 25-45%. Program changed to a Poisson s(x, A:B) with all variances well above 0 (seed 1000, 600 rows, `dev/semireg-sas-export.R`); to be run again (run: `ec3a3ec`, it agrees). How to run SAS (SAS OnDemand only, no file output, PROC PRINT, no `;` in comments) written in dev/sas/README.md and CLAUDE.md.

* contr between cells (2026-12-07; maintainer's Nematode call `contr = c(3, 4)` on "AgeGroup:BVgroup"): `pm_sp_setup()` no longer stops for several factors; `pm_sp_contrast()` builds the cell labels by pasting the factors with ":" (as `covariatemeans()` / `pm_cell_factor()`), in the order of the table of curves, resolves positions or labels, stops with the list of cells for a wrong value, and with "cannot be estimated" for an empty cell. `pm_advice_ranges()` takes the contrast's cells apart for several factors. Checks (test-semipred-scenarios.R, both engines): positions = labels; estimate = difference of the two cells' curves (1e-8); equals the fit with one factor of the cells (2%); cells differing in both factors; one-factor contr unchanged; empty cell. Vignette: the combined-factor workaround replaced by `contr = c("L:S", "E:S")` on "A:G".

* Review of 53c3abf (contr between cells; 7 findings): (1) levels containing ":" pasted two cells to one label (internal error): clear stop; (2) the cell-range advice split labels at ":": the cells' factor levels are now passed from the grid (`tb$contr_cells`); (3) the test against a fit with one factor of the cells (2%) was not a reference: s(x, C) is a different model (one variance for all cell deviations); replaced by the same fit computed another way (`predict(type = "lpmatrix")`, L b and sqrt(L V L'), 1e-8 / 1e-6, both engines) and a gaussian `mgcv::gam(method = "REML")` reference for estimates, SEs (1e-4) and the slope of the difference (central difference); (4) empty-cell check on `cv$eta_hat` (any response column name); (5) one-factor contr: positions and labels both resolved against the grid (one rule); (6) tests added; (7) deriv with contr checked against mgcv (it was correct). Vignette: why s(x, C) and s(x, A*B) differ (example: SE of b:u - b:v 25-45% smaller under A*B when the shape changes with A only; AIC 779 vs 790), and "choose the model, then compare its cells".

* SAS run of the changed model 2 (2026-12-07, 3:31 PM, 446 rows): Poisson s(x, A:B) with the empty cell a:v, GLIMMIX Laplace, all variances well above 0. Variances: id 0.100243 (SAS 0.100244), s_x_A_B 0.218501 (0.218507), s_x 0.153973 (0.153948); curve estimates equal to 2e-5 relative, SEs to 1e-3 with the unconditional default (semipred() conditional on the variances is 3-5% smaller: GLIMMIX includes the smoothing-parameter uncertainty); a:u - b:u (the common-cell rule) estimates 1e-3 relative at worst, SEs 3e-4. Marginal A with s(x, A:B): each level averages its own observed cells (a:u - mean(b:u, b:v)), no `over`, as documented. Test added to `test-semipred-sas.R`, values in `_data/sas/semireg-pois-proc-glimmix.csv`.
* 2026-12-07 (fit-health block H0, the maintainer's Nematodirus case and ideas for the advice): `dev/sim-advice-health.R`
  reproduces fits that should not be trusted with simulated data of the same design; findings and plan in
  `dev/review-advice-health.md`. Aliasing is already handled (estimability, NA pairs, common cells, semipred stops);
  the gaps are quasi-separation and parameters at their bound (glm, glmmTMB, semireg: SEs in the thousands or NaN,
  p-values printed as tests), glmmTMB's NaN SEs while predictmeans' conditional covariance is finite (not said), and
  `smooth_linear`'s "The fit is still valid".
* 2026-12-07 (fit-health block H1): `pm_fit_health()` (`R/fit-health.R`): one check per fit through the adapter
  generics (`pm_coef()`, `pm_vcov()`, link, model matrix), with glmmTMB (cond, zi, disp) and semireg (`CovMat`)
  blocks: aliased coefficients (NA, lme4 `col.dropped`) with the confounded factor pairs (`pm_confounded_pairs()`),
  coefficients at the boundary (|b| m > 10 and SE m > 100 or not finite, m = 1 for 0/1 columns, two SDs for a
  covariate: scale-free; limits `boundary_est`, `boundary_se`), sparse levels (< `sparse_min` = 5 non-zero
  responses), SEs not finite (only where coefficients match the covariance's rows), glmmTMB NaN with a finite
  conditional covariance. `pm_health_advice()` (`R/advice.R`) turns them into `param_at_boundary` (caution; a note
  for zi/disp alone), `aliased_fixed` (note; not repeated for `aliased_covariate`), `vcov_not_usable`,
  `vcov_engine_nan`, through `pm_advice_common()` (every front end), `pm_semireg_advice()` and
  `pm_sr_fit_conv_advice()` (semireg means, semipred). The confounded-pair wording is one function,
  `pm_confounded_text()` (`R/empty-cells.R`). `large_se` steps aside when a boundary explains it. The
  `not_converged` suppression now requires an explanation (variance at 0 with a finite covariance, or a boundary
  coefficient); `smooth_linear` no longer says "The fit is still valid". Tests `test-fit-health.R`: the H0 cases
  against the engines' own estimates and SEs, three classes with aliasing, clean fits (also a covariate in tiny
  units), and the 28-class conformance matrix without false alarms (tmb_nb of Poisson counts: a true dispersion
  note).
* 2026-12-07 (fit-health block H2, consequences): a covariance without finite SEs is not a stop, by evidence: a
  saturated lm (0 residual df) has valid means and NaN SEs, and a stop would block them (`test-autoplot.R`'s
  `nitro*Variety*Block` example); the SEs stay NaN ("not computable") with the `vcov_not_usable` caution, whose
  text names both causes (`pm_vcov_bad_text()`). Plots carry a fit-health caution in the caption
  (`pm_advice_plot_caption()`: `param_at_boundary`, `vcov_not_usable`; `autoplot.predictmeans()`,
  `autoplot.pm_curves()` lines and differences). semipred() with a factor aliased in the data (Group nested in
  Collection): each group's curve averages its own collections (finite), contrasts across stop (no common cell),
  advice `aliased_fixed` - as predictmeans(). Tests in `test-fit-health.R`.
* 2026-12-07 (fit-health block H3-H5): degenerate SE as a boundary signature (|b|/SE > `boundary_z` = 1000; polr
  gave SE 3e-8 for an estimate of 19 when a level has all its responses in the top class), ordinal wording; clm
  stops already ("no usable covariance"); survival fits have a log-scale linear predictor (coxph monotone
  likelihood flagged). `few_re_levels` in the fit health (`pm_check_re_levels()`, new `pm_re_levels.clmm()`;
  semireg smooth blocks left out), one wording `pm_few_levels_text()` for varcomp, se_ranef and the front ends,
  limit `min_re_levels`. `aliased_fixed` only for confounded factor pairs or non-interaction collinearity (a dropped
  interaction column is an empty cell or nesting, said by empty_cells). `pm_joint()`: class `pm_joint` (a data
  frame) with print method and advice (`pm_joint_advice()`: common cells through `contrast_common_cells` instead of
  a `message()`, `pm_advice_common()`, Bayesian draws); `survmeans()`: fit-health advice; anova tables: advice
  stored (with fit health) and printed by `print.pm_anova()` at print time, not baked into the heading. No
  standalone `sparse_counts` id: sparse levels are named inside `param_at_boundary`, where they explain something
  (pm_check() keeps its zero-count checks). Tests in `test-fit-health.R`; anova tests read the advice, not the
  heading.
* 2026-12-07 (fit-health block H6, engine clean-up from the audit): the `?advice` id test checks both ways (all ids
  per line with gregexpr, the anova type ids built with paste0, check_<name> as one family) and reads the roxygen
  source, not the generated Rd; thresholds into `pm_advice_limits` (overdisp_note/caution, min_perm,
  joint_mix_hi, h2_forms_diff, variogram_missing, ordinal_sd, class_prob_bound, bayes_rhat/ess/draws); one wording
  per fact through text builders (`pm_singular_text()`, `pm_zero_var_text()`, `pm_nonestimable_text()`,
  `pm_pointwise_text()`, `pm_bias_text()`, `pm_extrapolation_text()`, `pm_few_levels_text()`); semipred's
  out-of-range loop reuses `pm_advice_outside()`; `pm_note_singular()` removed (its message repeated
  `singular_fit`) and contrastmeans' common-cells `message()` removed (column `over` and `contrast_common_cells`
  say it). `test-singular-adjdfe.R` reads the advice.
* 2026-12-07 (fit-health block H7, the earlier work): dev-log entries that said "to be run" now point to where each
  run is reported; `contr_overlap` and `low_df_contrast` tested beyond their default case (the overlap limit read
  from `pm_advice_limits`, silent inside both ranges, the curves' df named only when much larger).
  Environment note (cloud container rebuilt): brms, rstanarm, MCMCglmm, posterior, bayestestR, coda, splines2,
  performance, betareg, mmrm, coxme installed from Posit's Ubuntu binaries; rstanarm needs the system library
  libglpk40 (apt).

* 2026-12-07 (Rule no. 1 review of 0095de1..0aec70e, 15 findings): (1, 2) the boundary rule on raw coefficients
  flagged clean fits (a log-scale intercept of 11.5 for counts near 1e5 with |z| > 1000; Gamma, survreg in seconds,
  gaussian-log; a logistic `A * year` with year uncentred): the rule now judges the link-scale SE of each distinct
  fitted cell (`pm_health_boundary_block()`: SE over `boundary_se_eta` = 10), which does not depend on units, offsets
  or centring, plus a degenerate coefficient SE (below `boundary_se_min` = 1e-5, not the intercept: polr); (3)
  glmmTMB dispersion only for the negative binomial, one-sided (size to infinity); zi SEs from `vcov(full = TRUE)`;
  (4) NA zi coefficients dropped, reported as aliased (`zi: Bb`), `isTRUE(any())`; (5) `anova()` of semireg fits
  checks the semireg fit (no smooth blocks as random factors); (6) p-value and pairs plots carry the caption; (7)
  wording by kind (`pm_health_kind()`: ordinal, Cox monotone likelihood with coxphf, binomial no/only events with
  non-events counted, counts, other) and sparse levels of either kind; (8) links of betareg, multinom (a block per
  category) and vglm (its VLM design); (9) Bayesian contrasts and pm_joint() say `contrast_common_cells` (one
  builder `pm_common_cells_advice()`); (10) vignette `smooth` re-run (advice below the anova table; small numeric
  changes from the rebuilt container's package versions), `resampling` unchanged; (11) `aliased_fixed` points to
  the empty-cell warning instead of repeating the confounded-pair sentence; (12) `pm_joint(advice = FALSE)` from
  `contrastmeans(joint = TRUE)`: fit health once; (13) `large_se` steps aside only for a conditional boundary; (14)
  covariate-aliased terms matched by term parts, not substrings; (15) the Poisson SAS test at 2% (CLAUDE.md's rule
  for mixed models; agreement 1e-3), dead line removed. Reviewer's clean and missed cases added to
  `test-fit-health.R`. Open for the maintainer: the SAS Results text of the semireg runs is not in dev/sas/ (only
  the CSV).
* 2026-12-07 (review finding 15 closed): the maintainer uploaded the Results pages of both semireg SAS runs, filed as
  `dev/sas/semireg-reference-results-2026-12-07.pdf` and `...-update.pdf`; the test CSVs equal them to all printed
  digits (variances at full precision, curves, differences, SEs, df).
* 2026-12-07 (PR #79 CI, ubuntu-latest devel): glmmTMB's own SEs of the sparse semireg_tmb test fit are finite on
  R-devel (NaN with R 4.6.2): the optimizer stops at another point. The test bundled `vcov_engine_nan` with
  `param_at_boundary`; it now requires the quasi-separation finding everywhere and checks `vcov_engine_nan` against
  the engine's own SEs (present if NaN, absent if finite).
* 2026-12-07 (fit-health advice, second round; the maintainer's semireg_tmb Nematodirus output with `nbinom2`,
  `ziformula = ~1`, all engine SEs NaN, logLik NA, Ewe_Resistant 0 non-zero of 72): the boundary row is split.
  `param_at_boundary` covers the conditional model only and says "complete separation" when a listed level has 0
  responses of one kind (else quasi-separation), names the smooths of separated levels (`separated_smooths`, matched
  on the block name), and adds one sentence when a factor's reference level is itself sparse (why
  GroupLamb_Resistant 3.31 with a moderate SE is not flagged: it is a difference from Ewe_Susceptible, 3 of 68). New
  `component_at_boundary` (zi part or NB size; caution when the fit failed: engine SEs NaN, logLik NA or an unusable
  covariance; else a note) with "once the separation above is resolved" and "compare the AIC of the refits (this fit
  has none)" as they apply; new `loglik_na` (logLik from the class's own method only; quasi families and classes
  without logLik excluded); `vcov_engine_nan` names the boundary as a cause and says the finite covariance is reliable
  only for coefficients not named. `vcov_bad` also counts negative variances (simulated seed 1: CovMat with negative
  diagonal, SEs NaN; was silent), and their SE is reported as NaN, not 0. `semipred(contr = )` stops for a level (or a
  cell containing it) with complete separation; the fit's rows come first in semipred's advice. Simulated
  reproduction (`nem_data(3, 72, -1.5)`, Ewe_R set to 0): logLik NA, pdHess FALSE, zi -16.6, SE 9.7e6; rows in the
  order separation, component, logLik, Hessian, smooth. Tests: constructed findings for wording, order and levels
  (no optimizer dependence), the real fit for the robust parts.
* 2026-12-07 (fit health made general; the maintainer asked whether the advice work was semireg-only): the findings
  were already class-neutral; the consequence was not (only `semipred(contr = )` refused a separated level). One rule,
  `pm_boundary_na(se_link, h)` (`R/fit-health.R`): a row whose link-scale SE exceeds `boundary_se_eta` (10), when the
  fit has a conditional boundary finding, gets NA SE, limits and test; estimate kept (the maintainer's choice: NA
  stats, keep the rest). Used by `pm_estimate_means()` (also zi overall means, log scale), `pm_compare_sed()` (pairs;
  permutation p-values and families follow), `contrastmeans()`, `covariatemeans()` curves and `pm_diff_table()`
  (covariatemeans and semipred differences; the F / max-|t| test of the curves is left out when a point is NA),
  semipred curves (deriv = 0 only: the limit is on the link scale, not for slopes) and semireg means and pairs
  (letters skip them). Not applied to class probabilities of ordinal and multinomial fits (`pm_cat_est()` has its
  own separation rule, logit SE over 5, with its advice). Fit health is computed once per call (`opt$health` in
  predictmeans and semipred; passed to the advice). Advice rows of the fit come first within a level
  (`pm_health_ids`, `pm_add_advice()`). `separated_smooths` also for mgcv gam (`by` and `by.level`). The
  `param_at_boundary` text says which results are NA and that other tests (anova, pm_joint, slopes, survival
  curves) are not reliable. Checks: snapshot of 52 reference calls identical (`all.equal(tolerance = 0)`); outside
  reference `detectseparation::detect_infinite_estimates()` 0.4.0 names the same infinite coefficients as
  `param_at_boundary` on three binomial glm cases, none on a clean fit (`dev/sim-advice-health.R`, case 8; it does
  not cover Poisson); other rows equal glm's own Wald values to 1e-6 (`test-fit-health.R`).
* 2026-12-07 (Rule 1 review of f728d53..f17970a, 14 findings, all fixed): (1) the boundary rule only on links whose
  scale does not depend on the units (`pm_health_scale_free()`: log, logit, probit, cloglog, cauchit, loglog and
  polr/VGAM names); survreg's link from its distribution (`survreg.distributions[[dist]]$trans`: gaussian,
  logistic, t, extreme are identity), so a Gamma fit in kg or a gaussian survreg no longer loses its SEs; (2, 3, 5)
  `pm_boundary_na(se, h, L, scale)` judges the rows `L` on the model's own covariance (`h$V_cond`), so a user's
  `vcov` cannot hide a separated level, NAs rows that load on a coefficient with a degenerate SE, and scales by a
  contrast's positive weights (25 (a - b) as a - b); class-probability fits (polr, clm, multinom, vglm) keep their
  SEs and the advice says so instead of promising NA; (4) atvar LSDs leave out pairs without SED; (6) the SED summary
  without a pairs table skips boundary means (same SEDs as with the table); (7) semipred's separation stop matches
  each factor with its own level; (8) the curves print says "No limits at k of n points" and no longer "the limits
  include 0" for them; (9) summary() counts "not estimable" (estimate NA) and "without SE: at the boundary"
  separately; (10) Scheffe in contrastmeans with the rank of the tested contrasts; (11) glmmPQL has no likelihood by
  design: no `loglik_na`, and "refit after the changes above" only after other rows; (12) the reference-level
  sentence only with treatment coding (contr.treatment's first level, contr.SAS's last); (13) simultaneous bands of
  semipred curves and differences over the points that have limits (rows at the boundary set to 0 for
  `pm_sim_crit()`), covariatemeans' Scheffe rank and F test over the rows kept (no test when any is at the boundary);
  (14) the quasi-separation semireg_tmb test checks `param_at_boundary` against the fit's own finding. Tests for each
  in `test-fit-health.R`.

* 2026-12-07 (the maintainer's critique: NA only for complete separation): the SE rule `pm_boundary_na()` (link-scale
  SE > 10 => NA) also hid real uncertainty (quasi-separation, extrapolated curve ends), left gaps in bands and
  depended on the cut and the optimizer. Replaced by a data rule: `pm_health_sep_dir()` (`R/fit-health.R`) keeps, for
  each level with no responses of one kind, the null space of X without that level's rows (SVD of the distinct rows);
  `pm_separated_rows(L, h)` marks the rows with |L D| > 1e-8 max(1, |L|). Used by `pm_estimate_means()`,
  `pm_compare_sed()`, `contrastmeans()`, covariatemeans curves, contr and `pm_diff_table()`, semireg means and pairs,
  semipred curves and contrasts, zi overall means (D mapped to mean space). `h$V_cond`, the contrast scale and the
  degenerate-SE branch removed. `semipred(contr = )` no longer stops (NA rows). Curve plots: ribbons with
  `na.rm = TRUE`; a band wider than three times the range of curves and data is clipped (`coord_cartesian()`), and
  the caption says so; the plot caption names complete separation ("no limits where no maximum likelihood estimate
  exists") or quasi ("wide limits, Wald p-values unreliable"). Advice: complete separation -> NA rows; quasi -> Wald
  kept, Hauck-Donner, likelihood-ratio test of refits. Tests (`test-fit-health.R`): unit tests of
  `pm_separated_rows()` (mean, mean averaged over the level, pair, 25 (a - b), B within c in A + B and A * B);
  quasi-separation SEs = glm's to 1e-6; an extrapolated logistic curve keeps its band; plots without warnings and
  with clipping; semipred contr NA rows. Snapshot of 52 reference calls unchanged.
* 2026-12-07 (maintainer's question: keep the means of count responses as counts? Answer, accepted: no): the 1.x
  rule in `pm_back_transform()` that rounded the back-transformed means and limits of Poisson glm/glmer/glmmTMB fits
  to whole numbers (and `opt$count`) is removed. A mean count is an expected value, not a count (0.33 [0.16, 0.70]
  showed as 0 [0, 1]); with an offset it is a rate; pairs and ratios are never whole numbers; and counts cannot be
  told reliably from scores or integer measurements. No other front end rounded. `test-predictmeans-bugs.R`: the
  legacy `Bk_Mean` equals `means$response` rounded to 4 decimals.
* 2026-12-07 (maintainer: merge `pairwise` into `adj`): `predictmeans(adj = NULL)` is the default (no comparisons
  asked for); any method asks for them and shows them (`pm_setup()`, `R/predictmeans-stages.R`: `adj_given`).
  `pairwise` moved to the end of the formals, deprecated (`pm_note_pairwise_deprecated()`, `R/checks.R`, once per
  session): TRUE = adj "none" when no adj, FALSE hides the matrices; a logical 4th positional argument (1.x
  `pairwise`) is read as `pairwise`. Checked: `adj = "none"`, `pairwise = TRUE` and positional TRUE give identical
  pairs and matrices; snapshot of 52 reference calls identical except the Poisson rounding change. Tests, vignettes
  (`.Rmd.orig` and their generated `.Rmd`: code lines only, same results), examples, messages and
  `inst/llms-context.md` moved to `adj`; `test-pairwise.R` covers the deprecated forms.
* 2026-12-07 (Rule 1 review of 3ec0cd2..d9ac8bc, 9 findings, all fixed): separated rows S found from the data by
  `pm_health_sep_rows()` (`R/fit-health.R`): fixed-step IRLS (`.lm.fit`) of the fixed-effect design on its distinct
  rows (random projection key), binomial logit or Poisson log (offset log(rows) over equal rows), gam with its penalty
  (`pm_health_gam_penalty()`), from the fit's coefficients, 6 + 3 steps; S = rows that keep moving (> 1e-6) or reach
  |eta| = 500; prior weights 0 left out; cox: the rows of levels with no events; failure: NULL (quasi wording).
  `pm_health_sep_dir(cond, S)`: null(X without S) by the SVD of the R of a QR; `pm_health_sep_label()`: levels, cells,
  "k of n rows, along a covariate within <factor> <levels>", "every row". Advice names the label; `separated` keeps
  the k = 0 levels whose rows are all in S (smooth names). zi overall means: NA only when all weight is on separated
  cells (`pm_zi_overall_est()`; `pm_zi_overall()`/`pm_ziplss_overall()` return Xc, W). `pm_slopes()` applies
  `pm_separated_rows()` to slopes and pairs and passes its health to the advice. Plot caption: "complete separation"
  when the result has rows with NA (not NaN) SE and an estimate, else "fitted values at the boundary in this fit".
  Clipping: `pm_clip_band()` (margin = max(plot-wide range of estimates and data, median band width); per panel with
  free y scales; log axis for ratios), also in `pm_diff_plot()`; `pm_clip_caption()`. Reference:
  `dev/separation-reference.R`, `tests/testthat/ref-separation*.csv` (detectseparation 0.4.0, analytic Poisson).
  Tests (`test-fit-health.R`): the reference cases, weights 0, zi overall = refit without the level (2%), pm_slopes,
  free-y clipping. The NB `Group * x` test case is complete separation along x (relabelled).
* 2026-12-07 (Rule 1 review of d9ac8bc..e2ed091, 11 findings, all fixed): `pm_health_sep_rows()` started at the fit's
  coefficients and ran a fixed 6 + 3 steps, so GLMM, zero-inflated, offset and factor-response fits could flag
  "every row". Now `pm_health_sep_irls()`: IRLS of the fixed-effect design on its distinct rows with step-halving on
  the (penalised) deviance, from the fit's fixed coefficients (NA as 0), to a relative deviance change < 1e-8 (at
  most 50 steps), then one more Newton step: S = rows that move > 1e-3 or reach |eta| = 500. The model's offset
  (`pm_health_offset()`: glmmTMB `obj$env$data$offset`, merMod `resp$offset`, `fit$offset`, `model.offset()`; Poisson
  rows summed with offset log(sum(exp(offset))), binomial rows keyed with the offset); factor responses as glm
  (`pm_health_binary()`, also in `pm_health_sparse()`); gam penalty with `full.sp` (linked `id`); a check that fails
  or does not converge, and Cox fits: the rows of levels with no responses of one kind (`pm_health_sep_levels()`).
  Cox: null space of [1, X] (a reference level with no events). Distinct rows by `pm_row_key()` (weights
  sqrt(prime), deterministic; also `pm_health_sep_dir()` and `pm_health_boundary_block()`): no random draws. Labels:
  cells of two factors before more; "every row" says "split by the covariates" only when there are covariates.
  Timing (n = 3e5, p = 61, binomial): `pm_health_sep_rows()` 18.9 s -> 7.9 s, `pm_fit_health()` 25.6 s -> 14 s.
  `adj`: `pm_adj_args()` (`R/checks.R`) used by `pm_setup()` and the semireg path (deprecation message there too);
  `adj = NA` -> "'adj' must be one of"; a character `conf_level` (1.x `adj` in 6th place) says `adj` is now the 4th
  argument; `pairwise = FALSE` with `adj` gets its own wording. Tests: glmer Poisson/binomial and glmmTMB with large
  random effects, ZIP with 95% extra zeros, offsets (term and argument), factor response, gam `id = 1`, Cox
  reference level, the random-number state; zi overall means = refit of `y ~ A + B` without the level (1e-5); the
  `skip_if()` on a missed separation removed. Reviewer's cases (e1-e16) all right; snapshot unchanged.
* 2026-12-07 (maintainer: separated rows show their limit): the estimate of a row that uses separated rows is its
  limit, not where the optimizer stopped. `pm_health_sep_sign()` (t = -1 for rows with no events or zero counts or a
  Cox level without events, +1 for only events), `pm_health_sep_cone()` (N = null(X_notS; gam penalty), constraint
  rows t_i x_i'N; Cox with an intercept column), `pm_separated_limit()`: +Inf when L N is a non-negative combination
  of the constraint rows (Farkas: then L r > 0 in the interior of the cone, where every separated row runs to its
  limit), -Inf when -L N is, NA otherwise; checked by `pm_nnls_resid()` (Lawson-Hanson active set, exact). An
  enumeration of the cone's rays was tried first and dropped: covariate separation gave too many subsets.
  `pm_separated_apply()` (NA SE, limit estimate) replaces the NA-only lines in every front end; semireg means keep
  the finite estimates for their pairs (`g$est_lim`). Response scale exact: `pm_limit_fix()` (family linkinv stops
  at eps; bias-adjusted values take the unadjusted limit) in `R/tidy.R`, `pm_back_transform()`, `pm_cov_back()` and
  `semipred()`. zi overall means: a mean wholly on separated cells is 0 (cone -I). Plots: shapes -Inf/+Inf (6/2,
  `pm_shape_values`), a ratio of 0 at the left edge of the log axis; caption names the limits. Curves print counts
  points at -Inf/+Inf and without an estimate, and says "include 0" only when some point has limits. Reference: the
  signs of detectseparation 0.4.0 (`dev/separation-reference.R`, column `sign` of `ref-separation.csv`) agree
  wherever the limit is determined. Tests: means, pairs, two separated levels, B over A, slope, Poisson ratios, Cox
  reference level, zi overall, plots.

* Rule no. 1 review of 3ec0cd2..f7157f1 (2026-12-08; 12 findings). (1) The NNLS test in raw coordinates gave a sign
  outside a level's data when the covariate was in large units (x * 1e6: -Inf where x gives NA): the cone is now
  whitened by the SVD of its constraint rows (`pm_cone_make()`; a change of units is a linear map, under which
  membership and now the test are unchanged), with exact faces when it is pointed and spans at most 3 dimensions
  (`pm_cone_faces()`: edge rays in 2, `grDevices::chull()` of a cross-section in 3) and a batched Lawson-Hanson test
  otherwise (`pm_cone_member()`, `pm_nnls()`: each answer screens the remaining rows by its active set or its
  separating face). (5) covariatemeans at n = 2e4 with a separated level: 19 s (base 19 s; was 27 s); with
  `A * poly(x, 3)` (4 dimensions, fallback) 5.6 s against 4.9 s at n = 4000. Health is computed once per call (the
  claim of two calls with `contr` did not hold: the contr path returns first). (8) `pm_nnls()` recomputes the
  least-squares solution after shrinking the active set and sets aside a column whose first coefficient is not
  positive (no stale vector, no cycling). (2) `average = "response"` averages each cell at its limit (0 or 1, NA
  without a sign; `pm_response_average(health =)`), no SE for the means that use separated rows. (3) The response
  difference of two curves (`pm_diff_table()`) is that of the curves' limits (0 - 0 = 0 for two levels with no
  events; NA where a curve has no sign), no SE. (4) semireg means at -Inf: response 0, not NA. (6) covariatemeans
  advice counts only non-estimable points as `nonestimable_means` (`attr(x, "sep_na")`). (7) Curve and difference
  plots leave -Inf/+Inf out (`na.rm`), the caption says "not drawn" (`pm_advice_plot_caption(marks = FALSE)`). (9)
  Cox: one constant per stratum and rows never at risk at an event time do not constrain (`pm_health_cox_parts()`);
  the estimability of Cox fits uses the rows at risk with the stratum constants (`pm_surv_null_space()`), so a level
  nested in a stratum or one whose subjects all leave before the first event is NA, not pairs of 0 with SE 0 (was in
  1.x and 2.0 so far). (10) glmmTMB with a zero-inflation design that can reach p0 = 1 on the separated rows alone
  (`ziformula = ~A`): no cone, NA limits (`pm_health_zi_free()`). (11) The advice line is shorter (no "few
  responses" for the levels it names). (12) Tests for each (`test-fit-health.R`, review 4 blocks). Exactness note:
  with a polynomial in x (k >= 3) a point between two data values of a separated level is not in the cone (points
  of the moment curve are extreme rays), so its limit is NA; only at the data values it is -Inf. R CMD check then found `bnd`
  undefined in `pm_srm_pairs()` (semireg means with `adj = "mvt"` stopped; from f7157f1, missed by the review): now
  the separated pairs of `pm_separated_apply()`; test added.

* Rule no. 1 review of f7157f1..834c0c3 (2026-12-08; 8 findings). (1) The units claim did not hold: the rank cut of
  `pm_null_rows()` and of `pm_cone_make()` was relative to the largest column, so x * 1e6 gave a false separation
  direction (levels a and b NA) and x * 1e9 a sign outside c's data. Both now scale columns to unit length first (as
  `pm_null_space()`); scales 1, 1e6 and 1e9 give the same table (test). (2) The generator test (4+ dimensions) was
  quadratic and slower than f7157f1 (126 s at n = 2e4): now a row equal to a generator is inside by lookup, the
  others by `pm_cone_test()` (NNLS on the most aligned generators, columns added while the optimality condition over
  all generators fails, so "outside" is certified by its face), screened by the last 20 faces, and -F only where F is
  not inside a pointed cone: 7.4 s at n = 2e4 (base without limits 3.2 s), 3.3 s at n = 4000 (2.2 s). The old
  single NNLS over 6666 near-parallel generators stalled and called 662 certified-inside points outside. (6) Tolerance
  1e-9 (was 1e-7): with `poly(x, 3)` the curve of a separated level is -Inf exactly at its data values (1333 of 1333
  at n = 4000) and NA between them (points of the moment curve are extreme rays; test against it). (3)
  `pm_separated_apply()` no longer overwrites a non-estimable NA with a limit (Cox: a level unidentified with another
  level without events gave -Inf). (4) `svd(A, nv = ncol(A))`: with fewer constraint rows than directions the free
  directions were dropped (+Inf instead of NA; unit test). (5) Separated rows on which the fitted zero-inflation
  probability is 1 (`ziformula = ~x`) have sign 0 (`pm_health_zi_one()`), so c is NA, and the zero-inflation
  advice says the part explains their zeros. (7) Cox rows with weight 0 are not at risk (`pm_health_keep()`;
  coxph itself refuses weights of 0, so this guards other fits only). (8) Tests: units for all levels and 1e9, the
  number of determined limits in the detectseparation reference (9 of 12), free directions, the moment curve, Cox
  non-estimable with separation, zi through a covariate.

* Agent skill (2026-12-08, maintainer's request "get predictmeans ready for AI skills"):
  `inst/skills/predictmeans/SKILL.md` in the open Agent Skills format (front matter `name`, `description`,
  `license`; body: load `llms-context.md`, workflow, reporting rules, pitfalls). One source of truth: the skill points
  to `inst/llms-context.md` instead of copying it. `llms-context.md` gains a bullet on `advice()` and the separation
  limits. `tests/testthat/test-skill.R`: valid front matter (name = folder, description <= 1024 characters, under
  500 lines), every function the skill names is exported and every advice id it names is in the `?advice` table.
  README: how to install the skill.

* AI evaluation (2026-12-08, `dev/ai-eval/`): 10 analysis tasks with known answers (public or simulated data;
  references from predictmeans, checked against emmeans where it computes the same), run with Claude Code headless
  in three conditions (`none`, `named`: "use predictmeans", `skill`: with the agent skill), scored by script
  (code runs, numbers within tolerance, the cautions the task needs in the report, nothing forbidden) and
  summarised with a binomial GLMM analysed by predictmeans. Design and outside-check questions in
  `dev/ai-eval/README.md`; pilot results in `dev/ai-eval/results/`.

* AI evaluation, harder tasks (2026-12-08): `kr_unbalanced`, `glmm_population`, `zip_overall`, `pseudorep`,
  `curve_diff` (15 tasks). Each has a common wrong method that gives clearly different numbers; the references are
  checked against emmeans (KR df and SEs: predictmeans `"KR-expected"` = emmeans exactly; pseudorep: pasture means)
  or closed forms (exp(eta + s^2/2); (1 - pi) mu). The skill's separation bullet now separates the link scale (no
  finite estimate) from the response scale (the limit, no SE).

* `covariatemeans()` / `pm_slopes()` on `semireg()` fits (2026-12-08; found by the Haiku AI evaluation, task
  curve_diff): both took `fit$semer` through the ordinary path, i.e. the fixed part only, without a word (the G2
  curve of the task at age 0.1 was -2.4 instead of about 10; the slopes one straight line per level, df Inf).
  `covariatemeans()` now hands the call to `semipred()` (`pm_cov_semireg()`, `R/covariatemeans.R`; arguments
  semipred() lacks stop); `pm_slopes()` stops with `semipred(deriv = 1)`, as `contrastmeans()` already did. Test in
  `test-semipred.R`. Check: `predictmeans()` on semireg fits already included the smooths (`pm_semireg_means()`).

* Rule 1 review of 834c0c3..f6878a0 (2026-12-08), 12 findings, all fixed: `pm_joint()` on semireg fits gave an F
  test of the fixed part only (F 464 where the curves barely differ): now stops (`anova(fit)`); `df_term()` names
  semireg; `contrastmeans()` message no longer says "smooths at their covariates' means" (the spline part is 0).
  `pm_cov_semireg()`: the fit evaluated once; `covariatemeans()` arguments refused only when away from their
  defaults; `deriv`, `sm_term`, `boundary`, `unconditional` stop with "call semipred() itself" (they were passed
  silently). Fit health of semireg fits: `vcov_bad` from the whole `CovMat` (diagonal and an eigenvalue below
  -1e-8 of the largest; `pm_health_semireg_vbad()`); the semireg_tmb test asserts a flag and SEs positive or NaN
  (it was vacuous). Skill: empty cells/confounding give averages, factor order free, pairs for <= 100 means with
  adj = NULL. ai-eval: curve_diff `from` within 0.25 years of the gam (5.37) or semireg (5.09) start, `to` not
  scored; separation fails SE 0 too; run.R requires `work=` and refuses a user-level skill. README `dir.create`;
  CI concurrency groups per commit on push.

* Publication figures, step 0 of the pm_publish plan (2026-12-08; the maintainer's review note and answers: plots
  first, then tables; letters superscript by default in tables; one general style with options). `autoplot.predictmeans(letters
  = TRUE)`: the letters of `means$group` (spaces removed), above each mean or its upper drawn limit, dodged as the
  means, below a negative bar; caption from `pm_letters_note()` (one place, for the tables too). The forest drawing
  of the pairs plot moved to `pm_forest()` (`R/autoplot.R`, layers unchanged) and is used by
  `autoplot.contrastmeans()` and `autoplot.pm_varcomp()` (`R/autoplot-forest.R`). `R/publish-figure.R`:
  `pm_publish_style()` (defaults + option + arguments), `theme_publish()`, `pm_figure()` (titles to the legend
  text, text layers at the base size, print size), `pm_save()` (base grDevices; cairo when available; reports size,
  dpi, smallest text pt, the legend text). `varcomp()` always class `pm_varcomp`. Tests: `test-publish-figure.R`
  (letters equal `means$group` per mean; forest data equal the tables; PNG pixel size from its header).

* Publication tables, steps 1-6 of the pm_publish plan (2026-12-08/09; design note `dev/review-publish.md`).
  `pm_publish()` (`R/publish.R`) reads a result into one model: rows (head columns, block, kind), cols (key, label,
  role, scale, span), cells (unrounded value, letters, role), digits by role (2; p 3; df 1, whole df 0), notes (kind,
  text with `{df}`/`{sed}`/`{lsd}` filled at the table's digits by `pm_publish_note_text()`), caption, styling.
  Layouts of predictmeans results: long, wide (2 factors: SE/SED/LSD rows, min/max when unequal), nested (atvar
  blocks in the order given), pairs (adjusted limits when simultaneous). `pm_publish_grid()` (`R/publish-views.R`)
  is the only place numbers become text; the views read it: text (`print`), LaTeX (`R/publish-latex.R`, booktabs,
  threeparttable, rotated outer labels or group rows by `pm_publish_rotate_fits()`), Markdown and `knit_print()`
  (`R/publish-markdown.R`), Word (`as_flextable()`, `R/publish-flextable.R`; flextable and officer in Suggests).
  Verbs (`R/publish-verbs.R`, ideas from gtsummary): `pm_publish_header()`, `_note()`, `_caption()`, `_digits()`,
  `pm_inline()` (a row's text exactly as the table), `pm_publish_merge()` / `_stack()` (each table keeps its digits
  per cell; common notes once). Readers (`R/publish-readers.R`): contrastmeans (z tests: no df column), curves of
  covariatemeans/semipred (points of the curve only, never interpolated; the band named with its number of
  points), anova tables (any; semireg fixed or smooth), varcomp. Tests: `test-publish.R`, `test-publish-views.R`
  (snapshots of lm fits; LaTeX compile test skipped without pdflatex; Word built and saved),
  `test-publish-verbs.R`, `test-publish-readers.R`.

* Rule 1 review of b225e8e..4f55f3e (2026-12-09; 15 findings, all fixed in `4fd74fc`). Curve band labels by method
  (`pm_curve_band_label()`, `R/curves.R`: covariatemeans Scheffe, semipred simulated max-|t| over
  `settings$band_points`, Bayesian Besag); curve differences on the response scale in the pairs table; one LSD rule
  `pm_pairs_lsd()` (`R/p-adjust.R`) for the LSD bar, the printed pairs, `advice()` (the `lsd_varies` range is now
  that of the pairs' LSDs, not of `pm$LSD`, whose single df can differ from the pairs' df) and the tables; df note
  of the means and of the pairs (`{pdf}`); a step-wise method's LSD labelled "not adjusted" with `attr(x$LSD,
  "Note")`; the empty-cell caution only from `advice()`; scale note of pairs and contrasts
  (`pm_publish_scale_note()`); ratio limits from the result (`pm_ratio_col()`, `pm_ratio_label()`,
  `R/pm-data.R`); contrastmeans forest with `adj.conf.*`; `pm_vc_mer_profile()` matches `confint()` rows by name
  (was by position: wrong limits for random slopes; `test-varcomp.R` against `confint()`); letters keep every mean
  for dodging; `pm_figure()` copies the text layers; ASCII dashes before padding; factor level order; anova
  whole-number columns and headings; `table = "probs"`; `pm_publish_cell_roles()` / `_cell_digits()`. Open:
  `pm$LSD` (1.x slot) uses one df for all pairs where the pairs have their own (KR); left as it is.

* `pm$LSD` from the pairs' own df (2026-12-09; maintainer: "should not use one df for all pairs. With
  Kenward-Roger the pairs have their own df, use their own df"): with a pairs table and no permutation,
  `pm_compared_lsd()` (all the pairs, or within the levels of `atvar`) gives each pair's crit_adj (or t at its
  own df) x SED, the numbers `pm_pairs_lsd()` reads; `pm_lsd_from_pairs()` sets Max/Min/Aveg, "For the Same
  Level of Factor" (pairs sharing a level; NA for a factor with no such pair) and "Degree of freedom"
  (`pm_df_range()`: one value, or min and max); `pm_family_lsd()` the per-level table of `atvar`. Without a
  pairs table (large designs) or with a permlist: as before. The LSD matrix of `pm_pairs_overall()` was
  computed and never returned: removed. Oats lmer KR Tukey: Max.LSD 34.33 (was 33.47, one df 45). Tests:
  `test-atvar.R` (none, tukey, holm vs `pm_pairs_lsd()`; lm unchanged); `test-reference-v1.R` takes 1.1.1's
  LSD when the pairs' df differ.

* Letters lowercase and on bar charts only (2026-12-09; maintainer: lowercase "everywhere", "letters on plot only
  applied to bar chart", "merge info as much as you can, e.g. only one average bar"): `pm_letter_set()`
  (`R/misc.R`, option `predictmeans.letters = "lower"/"upper"`) in every `multcompLetters()` call (predictmeans,
  letter_ci, Bayesian letters); `autoplot(letters = TRUE)` stops for types other than "bar" and for intervals
  other than "lsd"/"none" (`pm_letters_check()`); `pm_plot_bars(one = TRUE)`: one bar in the first panel, the mean
  of the LSDs of the pairs the letters compare; `pm_letters_caption()`: one sentence (letters' level, adjustment,
  atvar, scale; the bar's level, adjustment and range); the title drops "with the average LSD". Response scale:
  no bar (LSDs are differences on the model scale), "tests on the model scale". Tests: `test-publish-figure.R`.
  The Stan article `bayesian` still shows uppercase letters until it is precomputed again (no Stan here).

* LSD/SED bar placement (2026-12-09; maintainer: the label "LSD" overlapped the bars): `pm_plot_means()` puts the bar
  0.3 category left of what is drawn at the first category (bars, dodged points, jittered data), label centred above
  it, and widens the left expansion to `1 - xb + 0.45` so the label is not cut in a single-column figure.

* Figures that fit (2026-12-09; maintainer: "1st legend has too much space, 2nd not enough height", letters run
  into each other, "any way can do better?"): `pm_publish_style(legend = "top")` by default and
  `pm_figure_legend_rows()` (keys in as many rows as the width needs); `pm_figure_upright_letters()`: letters wider
  than their bar at the print width read upright from just above the bar, the blank layer gives their height;
  `pm_figure_fit_check()`: widens the left expansion for the LSD label, message when x or strip labels do not fit.
  `autoplot()`: the LSD/SED bar is said in the caption ("vertical bar: the average LSD (5%, tukey) ..."), the
  title stays one line. Estimates at 0.55 em a character, 16 mm of axes. Tests: `test-publish-figure.R`,
  `test-autoplot.R`.

* Figure text by width and other plots (2026-12-09; maintainer: "can adjust font bigger", "consider for other plot
  too", "consider 45 degree for x axis label"): style `base_size = c(single = 9, onehalf = 10, double = 11)`
  (`pm_style_size()`; one number for all widths still works); `theme_publish()` `panel.spacing` 4 mm (curves'
  0.6 | 0.0 touched); `pm_figure_fit_check()` turns x labels wider than their category to 45 degrees (90 when
  the ticks are closer than a line across the slant), message only for cut panel titles. Checked on bars,
  contrast and varcomp forests, curves, p-value tiles and interval plots.

* Legend placement (2026-12-09; maintainer: "keep legend on the right with proper space, bar chart legend on the
  top is fine"): `pm_theme()` legend right with 4 mm spacing, top for bar charts (`open = TRUE`); style legend
  `"auto"` in `pm_figure()` (top for plots with GeomCol/GeomBar, else right, 3 mm); a legend the plot leaves out
  (`legend.position = "none"`, e.g. curves with one group per panel) stays out.

* p-value tiles (2026-12-09; maintainer: "keep this style, except x axis for 45 degree"): `pm_ptile_plot()`
  (`R/PMplot.R`, `PMplot()` and `autoplot(type = "pvalue")`) slants long x labels at 45 degrees; upright only
  above 20 levels a panel, where slanted labels would touch.

* Rule 1 review of 4f55f3e..ae8aec6 (2026-12-09; LSD from the pairs, lowercase letters, letters on bars,
  `pm_figure()` fitting): pm$LSD agreed with the pairs in every case tried (adjustments, atvar, lme, gls, aov
  Error(), glmmTMB, glm, empty cells, nested, separation, multinom). 8 findings, fixed: (1) `pm_publish_style()`
  stops on an unnamed `base_size` vector and fills widths not given from the defaults; (2) `pm_lsd_crit()` no
  longer computes the critical values the pairs table already has (`adjusted =`; mvt: `qmvt` once, not twice);
  (3) precomputed articles: `resampling` unaffected (permutation), `bayesian`/`survival` need Stan (maintainer);
  (4) letters with `scales = "free_y"`: no LSD bar, with a message; (5) `lsd_varies` says "their own unadjusted
  LSD" for step-wise adjustments; (6, 7) the LSD table by factor: with `atvar` (and class probabilities, whose
  pairs are within a class) none, the table by level is `"Within levels of atvar"`; otherwise the SED table's
  factors; (8) letters on the response scale: a message when an LSD bar was asked for. Not changed (heuristics,
  no error): the panel width of `pm_figure_fit_check()` ignores the y labels and a right legend; `coord_flip()`.

* CI of PR #82 (2026-12-09): (1) the snapshot of the text view printed UTF-8 rules on CI and ASCII rules in the
  cloud container (its locale is not UTF-8): the test folds them to ASCII (`pv_ascii()`, fixed strings), one
  snapshot for every locale, checked under C.UTF-8 and the container's locale; (2) macOS without XQuartz:
  `png(type = "cairo")` loads R's X11 module and fails with only a warning, so `pm_save()` wrote no file;
  `pm_open_device()` (`R/publish-figure.R`) now checks that the device opened and falls back to the platform's own
  (quartz, `pdf()`, `postscript()`), else stops with a clear message.

* Basis check (2026-12-09, block B0 of the autoplot/spline plan): `pm_basis_stable_check()` (`R/Kmatrix.R`)
  compared only the first half of the rows; balanced data sorted by replicate have every x value in that half, so
  a centring or quantile-knot wrapper passed and gave wrong means (`y ~ g + myc(x)`, x = rep(c(1:8, 20, 40), 20):
  1.735 at x = 5, right 1.369 = `predict()` of `y ~ g + x`). Now also the half with the smallest values of each
  numeric variable of the model (up to 10 variables); `test-spline-bases.R`.


* autoplot() for more results (2026-12-09, block A): `autoplot.pm_slopes(what = c("slopes", "pairs"))` and
  `autoplot.pm_ranef()` (caterpillar: panels group:term, levels sorted by estimate, `free_x` across terms, no row
  labels above 60 levels) through `pm_forest()` (`R/autoplot-forest.R`). Permutation results (`R/autoplot-perm.R`):
  one histogram per test of the resampled statistic (F or the table's statistic for terms, |t| for coefficients,
  LRT for `permlmer()`), the observed value as the dashed reference line, the table's p in the panel title. Read
  through `pm_perm_dist_of()`: Freedman-Lane `perm$stats`; the raw scheme and `bootmodels()` now keep `$dist`
  (`pm_perm_dist()`; not in `perm$stats`, which `permstats()` reads for Freedman-Lane only); `permlmer()` (lmer and
  GLMM) keeps `attr(, "perm_dist")` and class `c("pm_permlmer", "anova", ...)` (prints as before). Tests
  (`test-autoplot-perm.R`): the observed lines are the table's statistics, the p in the titles the table's, and
  (b + 1)/(B + 1) from the kept statistics gives the table's p. Also: `pm_open_device()` had been placed between
  `pm_save()`'s roxygen tags and its body, so `devtools::document()` exported it instead of `pm_save()` (not yet
  in a release or in the committed NAMESPACE); moved above the block.

* `mean_type = "lp<k>"` in `contrastmeans()`, `pm_slopes()`, `pm_joint()` (2026-12-09, block B1): one helper
  `pm_lp_arg()` (`R/adapter.R`, calls `pm_gam_set_lp()`); any other mean_type stops there. The tag reaches
  `pm_basis.gam()` (other predictors' columns 0) and no back-transformation or ratio for k > 1 (`pm_linkinv.gam()`,
  `pm_means_family()`). Settings (`pm_joint`: attribute) record it. The advice hint "mean_type = \"lp2\" ... gives
  them" now shows for every front end ("overall" only for predictmeans/covariatemeans). Checks
  (`test-gam-smooths.R`, gaulss): contrast and SE = lpmatrix rows of predictor 2 (1e-8), slopes = central
  difference of `predict()[, 2]` (1e-5), joint F = Wald / 2 of predictor 2's f coefficients (1e-8).

* mgcv smooth types (2026-12-09, block B2): "sos" and "mrf" equal `predict.gam()` (means and SEs; mrf averaged
  over the districts with equal weights) - tests only. Soap film ("so"): mgcv's basis is NA outside the boundary.
  (1) `Kmatrix()` marks rows with an NA basis not estimable (they were `estimable = TRUE` with NA means and no
  advice). (2) `pm_average_by_groups()` builds each mean as R0 + sum over groups (A_g - R0) around one reference
  row; that row (the first value of each variable, here v = -1) was outside the boundary and its NA reached every
  mean: when the result has NA rows, `Kmatrix()` now averages on the full grid instead (each row its own).
  (3) Advice `nonestimable_means` names the soap-film smooth and what to give (`pm_soap_na_text()`); covariatemeans
  stops with that reason when no point can be predicted. (4) Curve plots caption the gaps
  (`pm_advice_plot_caption(gaps = TRUE)`). Shape-constrained smooths: mgcv's `gam()` has none (scam: block B3).

* Smoothing classes without an adapter (2026-12-09, block B3; maintainer: stop clearly, no adapters yet):
  `pm_unsupported_stop()` with the table `pm_unsupported_smooths` (`R/foreign.R`): what the class is and what to
  use. Called by `pm_means_model()` (every means front end and `Kmatrix()`) and at the entry of `permmodels()`,
  `bootmodels()`, `varcomp()`, `residplot()` and `pm_check()`. Found by hand (scam 1.2, gss, SpATS, fields):
  `scam` (class c("scam", "glm", "lm")) went down the lm route: `predictmeans()` stopped on missing columns,
  but `permmodels()` and `varcomp()` returned results built from lm parts, and `pm_check()`/`residplot()` failed
  on the qr component; `ssanova`, `SpATS` and `Krig` reached marginaleffects and stopped with "write pm_coef()
  methods" after a warning. Tests: a real scam fit (scam now in Suggests); gss/SpATS/fields by class stand-ins
  (not in Suggests: their real fits were checked by hand as above).

* Spline bases of other packages in lm formulas (2026-12-09, blocks B4/B5): `rms::rcs()`, `lspline::lspline()`,
  `qlspline()`, `elspline()` keep their knots in `predvars` (makepredictcall), so means, SEs and curves equal
  `predict()` (1e-10), also with the data sorted by x (`test-spline-bases.R`). Their predvars call the function
  without `pkg::`, so the formula's environment must have it (as for `predict()` itself). rms's own fits (`ols`,
  `lrm`, `cph`: class "rms") name and code their coefficients themselves (`f=b`, `x'`) and stopped with "no column
  in the design"; now `pm_unsupported_stop()` says to use the same formula in lm()/glm()/coxph(). rms and lspline
  in Suggests (maintainer's decision of 2026-12-09).

* Rule 1 review of ae8aec6..7e24969 (2026-12-09, high effort; no regression in B0's false stops, the Kmatrix
  fallback, the permutation p-values of every scheme, lp2 or the unsupported classes' coverage of the means front
  ends). 11 findings: (1) `CookD()` and `R2_model()` took the lm route for scam (R2 99.85%, Cook's D 6.7e6):
  `pm_unsupported_stop()` now also at the entry of `CookD()`, `R2_model()`, `survmeans()` (4: rms `cph` gave a wrong
  reason), `df_term()` and `residvariogram()`. (2) permlmer on GLMMs permutes the LRT of the working-scale LMMs (or
  of nAGQ = 0 refits), not the table's Chisq: the panel names it (`pm_permlmer_class(stat =)`). (3)
  `pm_bayesslopes` inherits `pm_slopes`: `autoplot.pm_slopes()` now draws it (credible intervals, filled where the
  interval excludes 0; label columns without posterior.sd and pd). (5) clmm cluster randomisation keeps no
  statistics: the message says so instead of "made before 2.0.1.9000". (6) `test-autoplot-perm.R` permmodels test
  skipped on CRAN (0.93 s). (7) `covariatemeans(contr =)` on a soap film with points outside stopped in qr(): those
  points are left out of the joint test and its rank and are NA in the table, with the soap advice
  (`test-gam-smooths.R`: estimate and SE = lpmatrix difference, 1e-8). (8) Basis check cost (Kmatrix 0.063 -> 0.113 s
  at n = 20,000 with 7 covariates): the ordered halves only for variables inside a call (`pm_vars_in_calls()`), and
  2000 rows at most (0.087 s). (9) ziplss lp2: "the complementary log-log of the probability of presence" (mgcv's
  ?ziplss; mgcv calls both links "identity"). (11) The caption counts the finite resamples (failed refits are NA
  columns of Freedman-Lane statsets); sign-flip results are titled "Sign-flip distributions". (10) Answered, not
  changed: in an additive soap model (`y ~ f + g + s(v, w, bs = "so")`) with the reference point outside, the pairs
  of f are algebraically estimable (the soap columns cancel) but NA, as the means: the advice says why and what to
  give, and a point inside gives both; computing differences from NA rows would need an exception in the one
  estimability rule for a case the user fixes with `covariate = c(v =, w =)`. Full suite: one error,
  `test-reference-v1.R` (the new `dist` element and the `pm_permlmer` class), fixed in the test.
* 2026-12-10 (outside review F04, `dev/review-external-2026-12-10.md`): back-transformed limits in one place,
  `pm_back_ci()` (`R/back-transform.R`), used by `R/tidy.R` (both paths), `pm_back_transform()` (legacy table),
  `R/curves.R`, `R/semireg-means.R`, `R/se_ranef.R`. `pm_parse_trans()` returns inverses with `attr(, "domain")`
  (sqrt and powers [0, Inf), asin(sqrt) [0, pi/2], Box-Cox from lambda) and `attr(, "pole")` (1/y, negative
  powers); `pm_cov_back()` keeps them on its h. Limits are clipped to the domain before h (exact image), NA through
  a pole or when the estimate falls outside them (a user's non-monotone trans), with a message. The inverse itself
  is not clipped (sqrt: x^2, integer 1/p: x^q), so the bias-adjusted mean is the model's E(eta + e)^2 =
  eta^2 + sigma^2 (1.3333 in the review's example; clipping inside h gave 1.3292); the estimate is clipped
  (response 0, SE NA below the domain). "Back-transformed?" is `is.function(trans) && !identical(trans, I)` in
  `R/tidy.R` and `pm_final_mean_table(back = )`, no longer a comparison of values. Checks: the review's three
  examples, a 1/y interval through 0, a covariatemeans line, `pm_back_ci()` units (`test-back-transform.R`);
  related files 0 failures; snapshot of the 52 calls identical to a309b50. README: GitHub install with
  `build_vignettes = TRUE, dependencies = TRUE` (the maintainer found no vignettes after `install_github()`).
* 2026-12-10 (outside review F01): `pm_grid_estimable(rg, X)` (`R/Kmatrix.R`; `rg$null_space` now kept with the
  reference grid) tells which grid cells are estimable. Used by `pm_response_average()` (cells not estimable: the
  means with weight on them NA, SE NA), `pm_ord_attach()` (probabilities and mean class NA for a mean not estimable
  or averaging over such a cell) and `pm_zi_overall()` (stops: the overall mean of an unidentified cell is not
  identified). `R/tidy.R`: response columns NA where `estimable` is FALSE. Checks: the review's clm and Poisson
  examples (`test-ordinal.R`, `test-response-scale.R`), `pm_grid_estimable()` unit test; related files 0 failures.
* 2026-12-10 (outside review F05): `pm_perm_p()` NA where no simulated statistic is finite; `pm_perm_maxT()` NA when
  no draw has every statistic; `pm_perm_drop(all_failed = "stop")` stops (`pm_perm_all_failed()`) when every refit
  failed (variogram envelopes keep "keep"); the Freedman-Lane refit loop stops the same way; `perm-clmm.R` keeps the
  positions of draws that failed outside its handler (vapply, not unlist). `pm_permmodels_result(failures = )` sets
  `attr(, "failures")` and the advice `failed_resamples` (5% or more left out, `pm_advice_limits$failed_resamples`).
  Error categories are not kept: the mapper's tryCatch gives NULL and several callers rely on it (heritability,
  vc-test); the stop tells the user to refit once by hand. Tests: `test-perm-engine.R` (the old "no draws: p = 1"
  assertion changed); resampling and advice files 0 failures.
F02 (outside review 2026-12-10): one helper `pm_route_check(route, stop, warn)` (`R/predictmeans.R`) for options a
special route cannot use. semireg route: numeric `df_method` overrides the df of means and pairs (label "user (df)"),
`equivalence` gives `p.equiv` via `pm_tost()` (`R/semireg-means.R`); `vcov`, `permlist`, `exclude`, `data`,
`mean_type`, non-numeric non-auto `df_method` stop; `meandecr`, `letter_ci` warn. Bayesian route: `vcov` and
`df_method` already warned; `average = "response"` now stops unless the means are class probabilities or overall
means (already response averages). Tests: test-semireg-cases.R, test-bayes.R.
F03 (outside review 2026-12-10): `pm_check_refit_data()` (`R/refgrid.R`), called by `pm_recover_data()` when the
data came from the call, the environment or `getData()` (not nlme fits, whose frame is not kept): the raw variables
the model frame holds as they are (not matrix columns) must have its rows and values (factors as character, numbers
to 1e-10), else stop. User `data =` is not checked. Two tests fitted on `d[-sample(nrow(d), 10), ]` re-drew the
rows at each evaluation (test-autoplot.R, test-pairwise.R): now stored first. Tests: test-refit-data.R (lm, lmer).
Block 2 of the outside review 2026-12-10. F06: `test-model-classes.R`, `test-glmmtmb.R` compared `a$means$mean`
(NULL); now `estimate` with `expect_length()` (5 means each: one empty cell). F07: `dev/benchmarks-ci.R` fails on
`new` NA with `base` not NA; `dev/build-cran.R` stops on rcmdcheck errors/warnings; `dev/revdep-check.R` exits 1 when
a reverse dependency's status is worse (OK < NOTE < WARNING < ERROR). F08: `test-many-means.R:81` without `|>`;
R-CMD-check workflow step "Suggested packages and skipped tests". The R floor (Depends R >= 3.6.0 while current
Matrix, mgcv, MASS need R >= 4.4) is the maintainer's decision: asked.
Block 3 of the outside review 2026-12-10. F10: `settings$weights`, `settings$cov_reduce` (`pm_cov_reduce_label()`,
`R/tidy.R`), documented in `inst/llms-context.md`; README. Letters: `pm_letters_note()` and the print of
`R/autoplot.R`, Bayesian print, llms context (snapshots tidy, publish-views updated: only that line). Survival:
`pm_advice_survival()` and the `?advice` row. F11: `?anova.lmerMod` paragraph; fresh-session test in
test-anova-lmer.R (lme4's table has no `Pr(>F)` before `loadNamespace("predictmeans")`, has it with `Df.res` after).
Block 4 (F09) of the outside review 2026-12-10: `pm_srm_pairs()` (`R/semireg-means.R`) takes the pair SEs as
`sqrt(rowSums((CM %*% V) * CM))` and builds `CM V CM'` only for `adj = "mvt"`; `pm_sr_kr()` (`R/semireg-engine.R`)
returns the KR-adjusted SEs (`se`) instead of the pairs x pairs `V` (it was the larger part: 1.1 GB of 1.5 GB at 150
means). The ordinary route already built the pair correlation only for "mvt" (`R/predictmeans-stages.R:766`).
Test in test-semireg-cases.R (SEs = sqrt(diag(C V C')) of `vcov()`; "mvt" same SEs).
R floor (outside review F08, maintainer 2026-12-10): `Depends: R (>= 4.4.0)`. The repository homepage (GitHub About) could not be set from the session (the proxy refuses settings writes): the maintainer sets it to https://dongwenluo.github.io/predictmeans/.
glmmTMB Imports -> Suggests (maintainer 2026-12-10). `@import glmmTMB` removed (`fixef`, `ranef`, `VarCorr`, `getME`,
`refit`, `isGLMM` are lme4's, identical). `pm_need_tmb()` (`R/refgrid.R`) in `pm_coef/pm_vcov/pm_linkinv.glmmTMB()`
loads glmmTMB (and its S3 methods) for fits read with readRDS(); `pm_need()` in `semireg_tmb()`; `pm_tmb_call()`
qualifies `glmmTMB(...)` in calls evaluated again (`R2_model()`, which failed without glmmTMB attached, and
`vc-test.R`); `control = glmmTMB::glmmTMBControl()` defaults; `@examplesIf` for the semireg_tmb and Caschool
examples; 88 `skip_if_not_installed("glmmTMB")` in 28 test files plus test-reference-v1.R. Checks: 52 snapshot calls
identical (after fixing the snapshot script's argument translation, 2dae46d); fresh session with glmmTMB installed but
not attached: predictmeans, contrastmeans, covariatemeans, varcomp, R2_model, residplot, se_ranef, permlmer,
permmodels, pm_check, semipred/predictmeans/anova of a semireg_tmb fit all run, numbers identical; library without
glmmTMB: predictmeans of lm runs, the glmmTMB paths stop with "Package 'glmmTMB' is needed". library(): 60 -> 45
namespaces, 2.5 -> 1.6 s.
## 2026-12-10: Rule 1 review of the outside-review work (a309b50..98474c2): 14 findings, all fixed

1. glmmTMB fit read without glmmTMB loaded: `pm_class_ns()` (`R/refgrid.R`) loads it from the entry checks
   `pm_unsupported_stop()` and `pm_bayes_refuse()`; checked in fresh processes (pm_check, residplot, varcomp, se_ranef,
   permmodels, predictmeans) and by a mocked hook in `test-glmmtmb.R`.
2. F03 for terms: `pm_check_refit_data()` recomputes every frame column from the data with the saved predvars and
   compares (log(x), factor(b), poly, ns all stop now).
3. semireg response limits from the model scale through `pm_back_ci()` with domain and pole.
4. `pm_back_ci()` safe for infinite limits; odd integer powers have no domain (y^-1 = 1/y).
5. GLM links: `pm_link_attr()` gives sqrt / 1/mu^2 / inverse links their domain and pole (`pm_link_trans()`).
6. `pm_response_average()` rescales the weights over the estimable cells (`attr(, "partial")`), warning in tidy.
7. `pm_set_letters()` (`R/tidy.R`): a factor named group is kept; readers treat a factor `group` as no letters.
8. `pm_boxcox_inv()`: integer 1/lambda without pmax (= y^lambda).
9. `pm_mean_table_bias()`: Bk_ columns from $means with bias_adjust / average = "response"; NA limits with
   comparison intervals.
10. `pm_outside()`: no response SE outside the domain in curves and semireg as in tidy; limits wholly outside: NA.
11. `pm_perm_clmm` stops via `pm_perm_all_failed()` when all refits fail.
12. survival article re-run with the new advice wording (prose: marginal).
13-14. semireg route: explicit "conditional" accepted, settings weights/cov_reduce (weights other than equal were
   already refused before the route check). Docs: `?predictmeans` (data, trans, average, group), `?covariatemeans`
   (data), `?permmodels` (NA p, all-fail stop), `inst/llms-context.md`.
- 2026-12-10: `dev/benchmarks-ci.R` used the removed 2.0 arguments `prtnum` and `prt`: 6 of the 11 timed calls
  failed in both builds, so CI timed no predictmeans() or permmodels() call. Fixed; a309b50 vs HEAD: all 11 time,
  predictmeans() about 13% (0.01 s) slower from the refit-data check, nothing over the 1.5x limit.
- 2026-12-10 (PR CI): macOS read `"\\("` in the workflow's Suggests listing step as a bad escape (now `"[(]"`);
  Windows failed the F11 test in `test-anova-lmer.R`: `system2(env = )` and `-e` quoting do not work there, so the
  child R gave no output. The test now writes the code to a file and sets the variable in the parent.
- 2026-12-11 (block A of the 2.0.2 plan, `.posit/assistant/plans/2026-12-10-2352-plan.md`): the agent skill
  restructured after the maintainer's skill-creator guide. SKILL.md: front matter `name` and `description` only
  (`license` dropped; the description carries every trigger), body = workflow, a table of which reference to read,
  rules for reporting, pitfalls (115 lines). `references/`: results (arguments, every column), scales (GLM/GLMM,
  transformations, empty cells, separation), contrasts (contrasts, joint, slopes, anova, varcomp, R2), curves
  (covariatemeans, semireg, semipred, gam), resampling, publishing (pm_publish, pm_inline, pm_figure, pm_save),
  bayesian. The content of `inst/llms-context.md` moved there (one home); llms-context.md is now an index. Every
  snippet run against the source; fixed on the way: the recipes still passed the removed `plot = FALSE`, and the
  `pm_inline()` example of a wide table gave two row labels (a wide table's row is one label). Tests:
  `test-skill.R` checks front matter fields, that every reference is linked and exists, and functions and advice
  ids across all skill files; `test-llms-context.R` checks the columns in `references/results.md` and that the
  index names every reference. `dev/ai-eval/run.R` copies the whole skill folder (it copied SKILL.md only).
- 2026-12-11 (block B, step 1: README.md and NEWS.md). README: the opening lists survival, Bayesian (brms,
  rstanarm, MCMCglmm) fits and tables/figures for a paper; "Why" no longer says emmeans/marginaleffects cover
  Bayesian fits where predictmeans does not (it does, article `bayesian`); the example adds `advice(pm)` and
  `pm_publish(pm)` (run: no advice for Oats; nested table); "Main functions" adds `survmeans()`, `heritability()`,
  `residvariogram()`, `advice()` and the publishing functions; "Documentation" lists all vignettes and articles.
  Installation section unchanged (maintainer). NEWS.md development section: 38 bullets in date order regrouped as
  the 2.0.1 section is (changes that affect results, new features, installation and speed, bug fixes,
  documentation); related bullets merged (data re-read check; response-scale rule; separation; LSD and
  `lsd_varies`; letters and the `group` factor; skill); "Fixes from the review of the outside-review work" split
  into the topics they belong to; dates, maintainer names and review provenance dropped (they are in this log).
  No fact dropped except internal ones (a test without `|>`; "the README says settings is a list").
- 2026-12-11: `dev/ai-eval/run.R` takes `agent=codex` (OpenAI's Codex CLI, `codex exec --json --sandbox
  workspace-write --skip-git-repo-check --ignore-user-config`, prompt on stdin) besides Claude Code. Each Codex run
  folder is `git init`-ed so Codex's search for AGENTS.md and `.agents/skills` stops there; the skill goes to
  `.agents/skills/predictmeans/`; the run stops if a user-level predictmeans skill or `$CODEX_HOME/AGENTS.md`
  exists. The JSON events are summarised into `agent.json` in Claude Code's fields (`num_turns` = completed items;
  `total_cost_usd` from summed tokens and `price_in`/`price_out`, else NA), so score.R and analyse.R are unchanged.
  The summary was checked on a sample event stream; not yet run with Codex (CLI not installed here).
- 2026-12-11: `dev/ai-eval/` runs on Windows. New `proc.R`: `ai_eval_run()` (working folder and environment set
  and restored in R, `system2(timeout =)` for the time limit (124 on time-out, as `timeout`), stdin/stdout/stderr
  files, npm `.cmd` shims through `cmd /s /c` with the whole line quoted once more), `ai_eval_apply()` (forked
  workers on macOS/Linux, one at a time on Windows), `ai_eval_version()`. run.R and score.R use it instead of
  `cd && VAR=... timeout ...` and `mclapply`; the prompt goes to Claude Code on stdin too (no long quoted
  argument); `R CMD INSTALL`, `git -C` and Rscript are called by full path with quoted paths (the repository and
  the temp folder have spaces). Checked on Windows with stand-in `claude.cmd`/`codex.cmd` (env var with spaces,
  stdin, working folder, exit status 3, a 2 s time-out giving 124, the skill copied to `.claude/skills` and
  `.agents/skills`, the Codex summary 1M in at $1 + 0.1M out at $10 = $2, score.R end to end). Found on the way:
  `price` lost its names in `as.numeric()` (fixed).
- 2026-12-11 (block B, step 2: DESCRIPTION and `vignette("predictmeans")`). DESCRIPTION Title "Predicted Means for
  Linear, Mixed and Semiparametric Models"; Description adds LSDs, letters, variance components, ordinal, survival
  and Bayesian models and publication tables/figures ("one-line advice triggered by the data" -> "advice triggered by
  the fit and the data"). Vignette: opening names semireg and the other classes and says what the vignette does;
  "fit with a named data frame" and the model check moved before the means (the check was in the df section);
  `advice(pm)` after `summary(pm)`; what `adj` asks for; `settings` described as a list (it was "three data frames");
  report tables added to "where predictmeans is the better choice"; MCMCglmm in the Bayesian bullet; "Where to go
  next" adds `sas` and the articles. Rendered without errors (to the scratch folder).
- 2026-12-11 (block B, step 3: vignettes `checking` and `contrasts`). Both knitted to the scratch folder; every
  number quoted in the text checked against the output (Block p = 0.031; alpha lattice p = 0.013, SD ratio 18.79,
  p = 0.837, SED 0.262-0.277, mean 0.271, lowest block R2:B1; warpbreaks 6 outliers, dispersion 3.76; nb 1.08,
  interaction p = 0.017; contrasts tables). checking: Bayesian fits named (pm_check: Rhat/ESS/divergences;
  residplot: traces); nb section says what the ratios show (A/B 1.58 [1.16, 2.15] at low tension); "What the
  checks do not do" adds `residvariogram()` (spatial article) and points to `advice()`, `vcov = "HC3"` and the
  response-scale vignette. contrasts: opening lists the sections in order; the advice printed under the trend
  contrasts (6 unadjusted) is explained; equivalence: "below `level`" -> "below the significance level", and the
  result read (no pair equivalent at 15; p.equiv is not a test of difference); the robust example names its contrast
  rows (printed as `contrast 1`, `contrast 2` before) and says rows name the output; further reading adds
  response-scale and resampling.
- 2026-12-11 (block B, step 4: vignettes `response-scale` and `missing-cells`). Knitted; numbers in the text
  checked (missing-cells: 125.8 - 79.4, 42.5, 5 df, and p = 0.03 vs 0.08 recomputed: averages 0.032, common cells
  0.078; response-scale: up to 37 patients per group, R2 76% / 39%). response-scale: told users to use `transOff`
  and pointed `?predictmeans` to `transOff`/`count`, both removed in 2.0 (they stop): now "offset inside `trans`"
  and the help list `trans`, `bias_adjust`, `average`, `mean_type`; adds the clipping/NA rule of response-scale
  limits and `settings$back_transform`; reads the egg ratio (1.66 [1.51, 1.84]) and the body-length ratio (0.977);
  the R2 paragraph adds the link-scale advice; further reading adds smooth and the ordinal article.
  missing-cells: dev-only paths left out of user text (`dev/sas/...`, `tests/...`, `dev/review-defaults.md`: not
  in the installed package) and the internal date "decided 2026-11-16"; checklist adds `advice()` and how to report
  `over` and NA means; a pointer to semipred() empty cells in `vignette("smooth")`.
- 2026-12-11 (block B, step 5: vignettes `resampling` and `smooth`, edited in `.Rmd.orig`). smooth: the band was
  described with `level = 0.05` / `level = 0.1`, removed from `semipred()` in 2.0 (it stops): now `conf_level =
  0.95` / `0.9`; five `dev/sim-*.R` and `tests/...` paths left out of user text (results kept); further reading adds
  missing-cells and names the semireg-examples article. resampling: `bootmodels()` was said to handle lmer and
  glmer only (its check accepts lm, glm, gls, lme, lmer, glmer, glmmTMB, clmm); adds NA p-values, `seed` for any
  `ncore`, `"scheffe"` not with a permlist, the autoplot histograms; `param.size` "at `level`" -> the significance
  level; two dev paths out; references sorted. `Rscript dev/precompute-vignettes.R resampling smooth`: resampling
  output identical (prose diff only, committed); smooth output changed only in optimizer-level digits (e.g. F
  212.0373 -> 212.0341) and all 17 figures were rewritten, so per HANDOVER the committed smooth.Rmd and figures were
  kept and the same prose edits applied to them by hand (prose checked equal to the .Rmd.orig; the regenerated files
  kept outside the repo).
- 2026-12-11 (block B, step 6: vignettes `R2_glmm`, `sas`, `migrating`). Knitted; numbers in the text checked
  (sas: df 9/9/8.35/8.35/9.25 and 8.10; Harvey line means 2.4360, 2.4976, 2.4029 with 6.66, 7.37, 7.13 df).
  R2_glmm: unchanged (short, correct, links the article). sas: nine `dev/` and `tests/` paths, not in the installed
  package, became GitHub links (all nine checked: HTTP 200); the singular-fit row says advice `singular_fit`
  (`predictmeans()` no longer prints a message for it). migrating: the three `dev/` script paths became GitHub
  links; "Defaults that change" adds lowercase letters and R >= 4.4; "New in 2.0" adds advice, report tables and
  figures, and the model classes (ordinal, survival, mmrm, betareg, Bayesian). The 1.x argument names in migrating
  are deliberate (its subject).
- 2026-12-11 (block B, step 7: articles `overview`, `ordinal`, `other-classes`). All knitted (other-classes' one
  error is its `error = TRUE` rq demo). other-classes: "What stops" said Bayesian fits (`brmsfit`, `MCMCglmm`)
  stop and to use emmeans; they have pm_draws methods (brmsfit, stanreg, MCMCglmm; checked with methods()), so the
  line now covers other Bayesian classes only and links the bayesian article; the opening lists the Bayesian
  classes; test/dev paths became GitHub links (checked: HTTP 200). ordinal: the 2.5 difference tied to the printed
  means (0.41 - (-2.09)); test paths -> GitHub link; `pm_publish(pp, table = "probs")` mentioned (run: works).
  overview: the opening adds ordinal, survival, Bayesian, variance components, report tables; "Where each task is
  shown" adds SAS/migrating, ordinal, survival, spatial, tree improvement, Bayesian, other classes and report
  tables (all targets are in _pkgdown.yml); the package reference names all four authors and the new title.
- 2026-12-11 (block B, step 8: articles `R2-GLMM`, `semireg-examples`, `spatial`, `tree-improvement`). All four run
  (tree-improvement's 11 "... used in a situation where it does not exist" errors came from
  `summarytools::dfSummary()` under bare `knitr::knit()`; under `rmarkdown::render()`, as pkgdown builds it: none,
  0.9 min). Numbers quoted in the text found in the output (R2-GLMM: Piepho's 9.13/41.80/50.93, 6.75/4.18/10.93;
  spatial: correlations 0.91/0.94, errors 0.19/0.36, SED 0.605/0.617, Genstat table 0.4586, 0.6838, 79.99, 75.67,
  460.98, 0.5914). spatial: five `dev/` and `tests/` paths became GitHub links (HTTP 200). R2-GLMM: `R2_glmm()`
  "removed in 2.0" said plainly. semireg-examples and tree-improvement: no change needed (no removed arguments,
  no source paths; their wording was revised with the docs block of 2026-12-02).
- 2026-12-11 (block B, step 9: articles `bayesian` and `survival`). Prose edits applied to the `.Rmd.orig` and the
  committed generated `.Rmd` alike, each edit matching once in both (script in the session's scratch folder), no
  re-knit (Stan output unchanged). bayesian: title and the list of classes add MCMCglmm (it has pm_draws methods);
  "What is not supported" said brms has "no categorical or mixture models" and MCMCglmm only gaussian/poisson/binary
  with random intercepts, but `?pm_draws` documents `categorical()` (class probabilities), `mixture()` (overall
  mean) and MCMCglmm ordinal, `us()`/`idh()`: now as `?pm_draws` says; dev/test paths -> GitHub links.
  survival: four dev/test paths -> GitHub links (the SAS program, its output PDF, test-survival.R, test-bayes.R,
  survival-bayes.sas). `_pkgdown.yml` navbar text follows the new title.
- 2026-12-11 (block B, step 10: help pages `?predictmeans` and `?advice`). Edits by exact-string replacement in
  roxygen (script in the session's scratch folder; each matched once), then `devtools::document()`; `checkRd()` clean;
  test-advice and test-skill pass; examples from predictmeans on run. ?predictmeans: title "Predicted Means of a
  Linear Model" -> "Predicted Means, Pairwise Comparisons and LSDs"; the description named \code{link{...}} (a broken
  \link, printed as text) and the classes of 2.0.0 only: now real links, the other classes, pm_publish; two
  dev-source paths dropped (simulation results kept); "Deprecated (2026-12-07)" -> "Deprecated"; the Pairwise
  p-value and p_valueMatrix items said "when the pairs are displayed (see pairwise)": now "when comparisons are
  asked for (see adj)"; settings$singular said "a message says so too" (no message since 2.0.1; checked on a
  singular lmer fit: settings TRUE, advice singular_fit, no message) -> advice; author adds James Curran (as
  DESCRIPTION); the Hothorn and Cave references corrected (title/journal run together; "Vanessa, C." for Cave, V.).
  The @note on factor() in formulas checked still true (lm(y ~ factor(x)) stops). ?advice: adds how to report
  cautions and pm_publish; `x` adds pm_joint() and survmeans() (both checked to return advice).
- 2026-12-11 (block B, step 11: help pages `?contrastmeans`, `?covariatemeans`, `?pm_joint`, `?pm_slopes`). Roxygen
  edits by exact-string replacement, `devtools::document()`, `checkRd()` clean; test-contrast*, test-slope*,
  test-curves, test-pm-joint, test-skill pass. New titles "Tests of Contrasts among Predicted Means" and "Predicted
  Means along a Covariate (Curves)". contrastmeans: description, modelterm, ctrnames, adj rewritten; adj says
  "tukey" is not accepted, use "mvt" (checked equal to Tukey within 7e-5); the confidence-limit columns were named as
  in 1.x (adj.lower.CL/adj.upper.CL): now adj.conf.low/adj.conf.high as returned; equivalence with a permlist is
  normal-based; Hothorn reference corrected; MCMCglmm added to Bayesian mentions. covariatemeans: model/modelterm
  text, modelterm = NULL gives one line (checked). James Curran added as author on all four pages.
- 2026-12-11 (block B, step 12: the remaining help pages). Scan of all roxygen for \code{link{, dev/ and tests/
  paths, dates, removed arguments, "a message says", Bayesian lists, author lists. 22 dev/tests paths in 14 files
  -> \href GitHub links (all HTTP 200), "in the package sources" dropped; the Genstat run date dropped
  (?spatial_splines); James Curran added to the 25 remaining @author entries (as DESCRIPTION). Checked true, kept:
  the "a message says" claims (back-transformed response, aov Error() with missing plots, zero inflation: each
  prints its message), removed arguments named only in "stop with their 2.0 spelling" notes, pp_check() of brms or
  rstanarm only. checkRd clean except the known UTF-8 notes (heritability, residvariogram);
  pkgdown::check_pkgdown() no problems.
- 2026-12-11 (block C1): version 2.0.2 in DESCRIPTION, NEWS heading; "2.0.1.9000" in ?autoplot_perm and its stop
  message (results made before this version kept no statistics) now "2.0.2". O16 gains blocks B and C.
- 2026-12-11 (block C2): Rule 1 review of 3db9db4..HEAD: 3 findings, all Low. Fixed: SKILL.md said 1.x argument
  names stop, but `plot = FALSE` is accepted and ignored (pm_defunct; other plot values stop): wording now says so;
  references/results.md used an undefined `level`: now `settings$level`. Answered: a stray knit tempfile in
  vignettes/articles is git-ignored (not committed; removed locally when no longer held open).
- 2026-12-11 (block C2): full suite 9,220 expectations, 0 failures (2 skips); devtools::check(cran = TRUE) 0 errors,
  0 warnings, 1 NOTE (contrastmeans usage line over 90 characters, from before this batch): signature rewrapped.
- 2026-12-11 (tarball size, 2.0.2): the first 2.0.2 tarball was 5.45 MB (CRAN guideline 5 MB). (1) `workflow.png`
  (0.57 MB) replaced by `workflow.webp` (0.13 MB): README, `?predictmeans-package`, `vignette("predictmeans")` and the
  overview article point to it; `logo.png` stays the 162 KB file. (2) The 17 `vignettes/smooth-unnamed-chunk-*.png`
  (688 KB) re-encoded as 256-colour palette PNGs by magick (`image_quantize(colorspace = "YCbCr", dither = TRUE)`;
  RMSE against the originals 0.003-0.007, compared by eye): 276 KB, no re-knit, the text is unchanged (the default RGB
  quantiser lost the point transparency and was rejected). (3) `genstat-grid-v1.rds` (0.70 MB; dense matrices, xz gives
  nothing) is left out of the CRAN tarball by `dev/build-cran.R`; `pm_grid_fixture()` skips when it is absent (the
  tests using it were already `skip_on_cran()` except two small structure checks, now skipped on CRAN builds).
- 2026-12-11 (clean-up): one copy of each image. `workflow.png` is gone (only `man/figures/workflow.webp` is used); the unused
  `vignettes/articles/figures/logo.png` (byte-identical to `man/figures/logo.png`) removed; the ignored
  `tests/testthat/Rplots.pdf` deleted. All stay in git history.
- 2026-12-11 (R CMD check --as-cran NOTE on the tarball from 1e67383): the Cave (2021) URL had moved (301): now
  https://vsni.co.uk/confidence-tricks-the-83-4-confidence-interval-for-comparing-means/ (200) in ?predictmeans and the
  overview, semireg-examples and tree-improvement articles.
- 2026-12-11 (after submitting 2.0.2; tag `v2.0.2` on `1e67383`, the commit of the submitted tarball): `dev/build-cran.R main`
  built 2.0.1.9000 from a stale local `main` (b53f510) because the merge was fast-forwarded only on `local-dev`: the script
  now fetches and builds from `origin/<branch>` and says when the local branch differs (tested: builds 2.0.2 from
  12a9444, 3.05 MB). The failed `--as-cran` run of that stale build (test-genstat-grid.R, old tree without the fixture
  skip) is not about the submitted tarball. DESCRIPTION 2.0.2.9000, NEWS "development version" heading, HANDOVER.md
  updated.
- 2026-12-11 (cloud): AI evaluation of the restructured skill (`09e7597`: lean `SKILL.md` + references), Claude Code
  2.1.345, `model=haiku`, 15 tasks x 3 conditions x 5 reps = 225 runs, $2.27 (`dev/ai-eval/results/haiku-2026-12-11.*`).
  All checks passed: skill 75/75 (1.00), named 0.97, none 0.93 (2026-12-08, old skill: 1.00, 0.99, 0.97). Failures
  only without the skill: separation (an SE given for the separated level: none 5/5, named 1/5) and poisson_glmm
  named 1/5 (did not say the mean is a typical block's). First a fix: `proc.R` quoted the program twice on Linux and
  macOS (`system2()` quotes it), so no run started there (`c65e0c5`).
- 2026-12-11 (cloud): AI evaluation, steps 1-2. The "harder" tasks of 2026-12-08 name the right quantity in their
  prompts ("over the whole population of blocks", "simultaneous band"), so Haiku passed them without the skill. Five
  plain-wording tasks (`ancova`, `mainplot_se`, `repeated`, `unbalanced`, `overdispersed`): the client's question
  only; references checked against emmeans, a t test of animal means, `glm.nb`. A rubric per task and `grade.R`
  (Haiku, no tools, JSON verdict; `grade` check in score.R). Grader vs script checks on the 225 earlier runs: 216
  agree; the 9 differences were two wrong rubrics (separation accepted SE 0; poisson_glmm refused labelled
  population means), corrected; then 297/300 agree. 300 runs (`results/haiku-graded-2026-12-11.*`, agents $0.69 for
  the new 75, grader $0.32): all checks none 0.88, named 0.95, skill 0.97; new tasks 0.72, 0.88, 0.88. ancova
  discriminates (0, 0.4, 0.8: raw means put in results.json); unbalanced (0.6, 1, 1). overdispersed: skill 0.6 (two
  runs fitted `lm` to the counts; SKILL.md step 1 says nothing on choosing the model for counts), none and named 1.
- 2026-12-11 (cloud): skill edit `f8a07aa` (choose the model before predictmeans; `!` from pm_check() means change
  the model; treatment means are the model's) checked against the old skill: 8 tasks x 20 runs per version, Haiku,
  graded (`results/ab-skill-2026-12-11.md`). Targeted tasks 0.81 -> 0.95 (ancova 12 -> 18, overdispersed 13 -> 19,
  unbalanced 18 -> 20; GLMM odds ratio 4.8, 95% 1.7-14, p = 0.004); three held-out tasks (crossover, bibd,
  germination, written after the edit) 20/20 for both versions, too easy to show a gain. Same cost per run. New
  skill on all 20 tasks: 0.98 (15 earlier tasks 1.00). `run.R skill=` compares SKILL.md versions.
- 2026-12-11 (cloud): harder held-out tasks for the AI evaluation (post_covariate, reused_labels, arithmetic_mean,
  split_split, ratio_unequal, pen_units, unequal_var, censored; references against emmeans, t/Welch tests, survfit,
  closed forms). Pilots with old and new skill: 147 of 148 runs pass (`results/pilot-held-out-2026-12-11.md`):
  Haiku with either skill handles textbook design and distribution traps, so these cannot rank skill versions.
- 2026-12-11 (cloud): `pm_slopes(scale = "response")` (found while writing the AI-evaluation task pm_slope_scale:
  "insects per degree" from a Poisson fit had no predictmeans route). Slope h'(eta) s at `at`, gradient
  h'(eta) L + h''(eta) s K for the delta-method SE (`pm_slope_response()`, `R/pm_slopes.R`); h from `pm_cov_back()`
  (one rule with covariatemeans()); df of the link-scale slopes (as back-transformed means); separated rows NA;
  ordinal/multinomial fits, a gam's later predictors and Bayesian fits stop. Advice `slopes_at_value` now says the
  scale; autoplot axis names it. Tests (`test-pm-slopes.R`): exact mu b and p(1-p) b with exact delta-method SEs
  (1e-6), emtrends(regrid = "response") (5e-3, its forward difference), log(y) lmer (eta recovered, KR df equal),
  identity unchanged, polr stops.
- 2026-12-13 (cloud): Rule 1 review of `c79bb2b..f09d9b8` (12 findings). Fixed in `pm_slopes(scale = "response")`:
  pairs of non-estimable slopes (their value depended on the contrasts) and slopes whose mean level is not
  estimable, separated (through K0, not only L) or outside the back-transformation's domain are NA, with their pairs;
  no pairs without a covariate x term interaction (df were NA); `at` must be one value (any scale: rows were
  unlabelled); tables get a `scale` column; the advice says which mean (typical cluster, offset at 0, zi conditional
  part, median after a transformed response) and the levels outside the domain; emtrends equivalence stated only
  without other factors; h'' from `pm_cov_back()`; settings documented, print names the back-transformation. Skill:
  "not lm on small counts", back-transformed means are medians (bias_adjust or a GLM for arithmetic means).
  Answered: the macOS tolerance in test-semireg-covstruct.R (3d2a99c) is left as the maintainer set it (the platform's
  numerics decide whether Satterthwaite can be computed; cannot be checked here).
- 2026-12-13 (cloud): revised skill from the maintainer (zip: SKILL.md, new references/design.md, curves.md "which
  function" table, scales/contrasts/resampling/results notes, 1.x names removed, llms-context.md row). Checked
  against the package (advice ids, contrast_family "trt.vs.ctrl" with mvt = emmeans' Dunnett, band, bias_adjust
  with sigma from the fit) and merged with today's lines (pm_slopes scale in contrasts.md). Changes on merge:
  covariate form given inline (`covariate = list(x = 40)`) in curves.md and results.md; bias_adjust needs no sigma;
  `method = "raw"` described (response, or fitted values + decorrelated residuals); design.md reports all pairs
  with p.adj (not only those that differ) and says log(y) in the formula is found without trans. test-skill.R
  allows the base/lme4/glmmTMB functions design.md names. The held-out ai-eval tasks (crossover, bibd, germination,
  post_covariate, ... censored) are now named in design.md: they test recall, not transfer; a fresh held-out set is
  needed for that.
- 2026-12-13 (cloud): fresh held-out set for the AI evaluation (`dev/ai-eval/tasks.R`, 7 tasks, designs the
  revised skill does not name, checked with grep): latin_square (rows and columns both blocks), strip_plot (A
  against block:A, B against block:B), exposure_rate (catch per hour: offset), baci (site x period interaction),
  augmented_factorial (control outside a 2 x 2), dose_spacing (slope per mg with unequal spacing), site_variances
  (one variance per site). References from predictmeans, each checked against emmeans, an lmer/lm fit or a closed
  form (exposure_rate: sum of counts / sum of hours; site_variances: t tests per site). Offline scorer check: each
  reference and second right answer passes, each naive answer fails. Not piloted. Found on the way: in a formula
  `stats::offset(log(hours))` is not an offset to R (glm fits it as a covariate); the reference uses `offset()`.
  Also in the local ellmer file (`ev_task_sets$held_out2`).
- 2026-12-13 (cloud): README installation with `pak::pkg_install("dongwenluo/predictmeans", dependencies = TRUE)`
  after `options(pkg.build_vignettes = TRUE)`: pak builds no vignettes from a GitHub source otherwise (pak's
  `?pak_config`). Checked with pak 0.11.2 on a local source tree: 0 vignettes without the option, 10 with it.
- 2026-12-13 (cloud): `?semireg` examples 3-6 (crossed factors, varying coefficient, own basis, tensor surface) moved
  into `\donttest{}`: the maintainer's Windows check timed the examples at 10 s (CRAN's incoming check had not
  flagged them). Examples run on CRAN: 1.7 s here (4.4 s before); all examples with donttest still run (23 s).
- 2026-12-16 (cloud): pm_publish() review fixes A1-A3 (`dev/review-equations.md`). A1: note kind `covariate`
  (`pm_publish_cov_note()`, from `settings$covariates`; 4 significant digits) in tables of means, pairs, contrasts,
  curves and curve differences; `pm_cov_fixed()` (`R/tidy.R`) records the fixed covariates of the reference grid
  in the settings of `contrastmeans()`, `covariatemeans()` (both paths) and `pm_slopes()`. Not yet: `semipred()` and
  Bayesian curves (their settings have no `covariates`). A2: spans "Model scale" / "Ratio" in pair tables with
  ratios. A3: `pm_vc_entries()` keeps labels from group and terms (`pm_vc_group_label()`, zero-inflation groups
  named), other components by name (`pm_vc_labels()`); `pm_vc_table()` stores `attr(, "labels")`; the varcomp
  reader adds LRT/p columns (untested residual blank) and the tests note. Tests in `test-publish-readers.R`.
- 2026-12-16 (cloud): pm_publish() refactor B (`dev/review-equations.md`), output unchanged: `pm_publish_pct()`,
  `pm_publish_sort()`, `pm_publish_rows()`, `pm_publish_est_cols()` replace the code repeated in the long, probs
  and curve readers; `pm_publish_pairs_like(x, p, s, lay, digits, caption)` takes the layout as one list. New
  `dev/snapshot-publish.R` (26 tables: model and text/LaTeX/Markdown/column views): before and after identical
  with tolerance 0. The anova column roles stay a regex (one place already; a name table would only add a list).
- 2026-12-16 (cloud): A5, the maintainer's decision: `pm_publish.anova(intercept = FALSE)` drops the
  `(Intercept)` row (also `pm_publish(anova(semireg), "fixed")`); `anova()` keeps it. Snapshot: only the tables
  of Type III anova changed (anova_lmer, anova_sr_fixed).
- 2026-12-16 (cloud): A4 (`dev/review-equations.md`): `pm_publish()` readers for `pm_slopes` (slopes and pairs
  through `pm_publish_pairs_like()`, type "slopes"; first note names the scale: "Slopes of log(mean of n) per unit
  of x, at x = ..."), `pm_ranef` (blocks by group and term, SE type and limits in the notes, predicted values with
  `predict = TRUE`), `pm_joint` (rows by `by` or the term; Wald tests without a denominator df column; Bayesian
  D2 and p.contour) and `pm_permmodels` (anova/coefficients; the anova reader's body is now
  `pm_publish_numtab()` + `pm_publish_heading()`, shared). New records: `pm_slopes()` `settings$response`;
  `pm_joint()` `attr(, "modelterm")`, `attr(, "hypothesis")`. Snapshot of the 26 earlier tables identical
  (tolerance 0); 7 new tables added to `dev/snapshot-publish.R`. Coefficient tables of fitted models: with
  `pm_equation()` (part C), so pm_publish still computes nothing.
- 2026-12-16 (cloud): C1 of `pm_equation()` (`dev/review-equations.md` part C): `R/equation.R` (generic,
  `pm_eq_parts()` for lm/aov/glm, builders for effects notation, regression notation and fitted equations) and
  `R/equation-views.R` (nodes and one renderer per view: text with Unicode Greek, LaTeX align*, pandoc Markdown,
  knit_print). Indicators [f = b] only where the coding is by indicators (treatment/SAS contrasts or full dummy
  coding); other contrasts named by their columns with a note. Check (`test-equation.R`): the fitted equation
  evaluated from its nodes (`pm_eq_eval()`) equals predict() on the link scale for 8 fits (1e-10).
- 2026-12-16 (cloud): C2 of `pm_equation()`: `R/equation-adapters.R` (parts for lm/aov/glm, merMod, lme, gls,
  aovlist); random terms (Latin letters, intercepts and covariate slopes; `||` terms of one group merged as
  independent; factor slopes stop), nlme varIdent/varPower/varExp/varFixed and corAR1/corCAR1/corCompSymm/corSymm
  (others stop), aov strata as random terms (no fitted form), fitted variance components unrounded from the fit.
  Classes built on lm/glm (gam, rlm, negbin) stop instead of being written as lm. Tests: fixed part = predict at
  level 0 (lmer, glmer, lme, gls), components = VarCorr / coef of the structures (1e-10).

- 2026-12-16 (cloud): C3 of `pm_equation()`: `R/equation-by.R`. `type = "by"`: the functions g_m of the covariates are
  read from the terms (`pm_eq_by_funs()`: powers for poly/I(x^k)/products, scale() affine, other calls of the
  covariate alone kept as they are, several variables or matrix columns: no closed form); Kmatrix rows at points over
  the range (modelterm by:covariate), G A_c = K_c by a column-scaled QR per level, residual check 1e-8 relative on
  K (not K b), else stop; dependent functions dropped by the QR pivot, functions with zero coefficient in every level
  dropped. Coefficients, SEs, df (`inf$df`, the intercept by the `by` term, the rest by the covariate's terms) and
  limits in one helper `pm_eq_coef_rows()`, also used for the coefficient table of `type = "fitted"`
  (`pm_eq_fitted_coefs()`). A level not estimable (Kmatrix rows, separated rows) gives NA and "not estimable".
  `pm_publish.pm_equation()` (`R/publish-readers.R`): a block per level, Coefficient rows. Tests
  `test-equation-by.R` (51): = `lm(y ~ f/x - 1)` and separate fits, `f/(x + I(x^2)) - 1` with g averaged (sum
  contrasts) and z at its mean (estimates and SEs 1e-8), raw = orthogonal poly, a cubic in w = 1000 x, glm poisson
  `f/log(x) - 1`, lmer slopes = `pm_slopes()` (KR SEs and df) and intercepts = `predictmeans(covariate = c(nitro = 0))`,
  aliased slope -> NA, spline stops, max_lines.

- 2026-12-16 (cloud): E2a of `pm_equation()`: glmmTMB (`pm_eq_parts.glmmTMB()`): families gaussian, poisson,
  binomial, Gamma (phi = sigma^2, 1/shape), nbinom1 (phi = sigma(), Var = lambda(1 + phi)), nbinom2 (theta = sigma(),
  Var = lambda + lambda^2/theta), beta (precision phi), tweedie (phi, power xi from family_params(); xi now reserved);
  covariance us/diag/homdiag/cs/homcs (others stop); zero-inflation and dispersion models (fixed terms; random terms
  there stop) as extra linear predictors in regression notation (`pm_eq_extra_lp()`, shared `pm_eq_lp_rhs()`; parts
  fields `lp_zi`, `lp_disp`: `parts$disp` partially matched `dispersion`). By-level equations note that a
  zero-inflated fit's equations are of the count part. Tests `test-equation-e2.R`: conditional, zi and disp
  predictors = `predict(type = "link"/"zprob"/"disp")` (1e-10), theta, Tweedie power, VarCorr variance and
  correlation; ar1 and genpois stop.
- 2026-12-16 (cloud): E2b of `pm_equation()`: `R/equation-categorical.R`; adapters for polr, clm (flexible or
  structured thresholds through `Theta`; nominal/scale effects stop), clmm (random intercepts, rows by complete
  cases) and multinom (factor response). Parts `kind` "ordinal"/"multinom"; the response is no longer listed among
  the factors (`pm_eq_fixed()`). Ordinal: g{P(y <= c)} = theta_c - eta (MASS/ordinal sign), links logit, probit,
  cloglog, loglog, cauchit (new renderers and a `cum` node); fitted: the relation, eta-hat and the thresholds.
  Multinomial: every symbol with the class index c; fitted: one equation per class. Coefficient tables from the
  fit's vcov() (z); polr without Hess: none. `type = "by"` stops for them. Tests: eta = polr$lp, cumulative
  probabilities F(theta_c - eta) = predict() (polr logit, clm probit), clmm fixed part and VarCorr, multinom log
  odds = log(p_c/p_1) of predict(), SEs = vcov().
- 2026-12-16 (cloud): E2c of `pm_equation()`: betareg (precision model as a second linear predictor, an
  intercept-only one as phi), survreg (`pm_eq_surv_dists()`: weibull/exponential/rayleigh log T with EV errors,
  lognormal, loglogistic, gaussian, logistic; sigma W term, fixed scale as a number; Weibull shape 1/sigma; strata,
  cluster, frailty, tt stop) and coxph (log h_0(t) + eta, no intercept; strata etc. stop). `type = "by"` for Cox:
  the constant is relative to the average linear predictor (predictmeans centres Cox K). Tests: betareg mean and
  log precision = predict(), SEs = summary(); survreg eta = predict(type = "lp") (weibull, exponential), sigma =
  scale; coxph eta = predict(type = "lp", reference = "zero"), SEs = summary(); strata stops. coxme not yet.
- 2026-12-16 (cloud): `pm_equation()` for mmrm: `residual$mmrm` (cov_type, visit, subject, group, VarCorr per
  group); the error variance sigma_t^2 (heterogeneous) or sigma^2 replaces the nlme form, one sentence per structure
  (us, toep(h), ar1(h), ad(h), cs(h); spatial stops); fitted: variances per visit and the correlations (all pairs
  for us, one per lag for Toeplitz, adjacent pairs for ante-dependence, one rho for AR(1)/CS), per group. Tests:
  fitted = X b, variances and correlations = VarCorr(), SEs and df = summary() (the fit's own df), sp_exp stops.
- 2026-12-16 (cloud): E3a of `pm_equation()`: mgcv gam/bam (`R/equation-smooth.R`). Parametric part from
  `pterms`/`nsdf`/`assign`; smooths grouped by term (by-factor pieces: f_{j,b}(x) [f = b] in regression notation,
  f_ji in effects notation; numeric by as f_j(x) z; fs as random smooths), basis in words, basis dimension and
  effective df; `bs = "re"` random intercepts as random terms with gam.vcomp()'s variance ((reml.scale or sig2)/sp)
  and the REML scale beside it. Several linear predictors and extended families stop. Fitted coefficient table:
  parametric rows only (= summary()$p.table). `type = "by"`: smooth-only covariates held at their means (note
  "At x0 = ..."); a smooth in the covariate stops (no closed form). `pm_eq_eval(smooth_terms =)` takes
  predict(type = "terms") for the checks. Tests: fitted = predict() (gaussian with re, binomial, bam with fs),
  table = p.table, variances = gam.vcomp(), by intercept = predict() at mean x0, stops.
- 2026-12-16 (cloud): `pm_equation()` for semireg (lme4 and glmmTMB engines): `pm_eq_parts.semireg()` takes the
  parts of `fit$semer`, removes the smooth blocks (`fit$smooths$maps`) from the random terms and writes them as
  f_j (by-factor pieces f_{j,b}) whose basis coefficients are N(0, sigma_fj^2) random effects; the fitted form
  gives sigma-hat_fj^2 (VarCorr) and the note that the smooths are at their predicted values. Coefficient table
  (`pm_eq_sr_coefs()`): `pm_sr_coef_cov()` (the smoothing-parameter correction by its default rule) and
  `pm_sr_ddf()` (Satterthwaite / inner-outer), as semireg's means. Tests: X b + Z_s u + Z_id b = fitted(),
  variance = VarCorr, SEs = vcov(semer), df = pm_sr_ddf().
- 2026-12-16 (cloud): `pm_equation()` for Bayesian fits (`R/equation-bayes.R`): brmsfit, stanreg, MCMCglmm through
  `pm_bayes_wrap()` and `pm_bayes_re()` (one reader). Families gaussian (identity), poisson, binomial/bernoulli
  (brms trials() as Binomial(n, pi)), negative binomial (theta = shape / reciprocal_dispersion), Gamma (phi =
  1/shape); ordinal, categorical, zero-inflated/hurdle, survival, lognormal, modelled dpars and non-gaussian
  MCMCglmm stop. Numbers: posterior medians (predictmeans' Bayesian summary); random variances as medians,
  correlations as the median correlation. Table (`pm_eq_bayes_coefs()`): median, posterior SD, ETI, pd; `type =
  "by"` rows from the draws of A b (`pm_eq_bayes_rows()`), never from posterior means and a covariance;
  `pm_publish()` columns Median, Posterior SD, limits, pd. Note: the priors are not written. Tests: coefficients
  = medians of the draws, Sigma median, ETI limits, by-level intercept = median of the sum of draws, brms
  Binomial(size), survival stops, MCMCglmm units, poisson stops.

* pm_equation() rows (maintainer: "arrange in one line as more as possible"): `pm_eq_render_line()` fills each row
  greedily by width (`pm_eq_fill()`): 76 characters for text, 90 visible characters for LaTeX/Markdown
  (`pm_eq_tex_visible()` drops commands and braces), replacing the fixed four terms per LaTeX row. Two LaTeX
  expectations in `test-equation.R` now one row. Main vignette: subsection "The model as equations" (symbols, `type =
  "by"` of an lmer with KR df through `pm_publish()`).

* Rule 1 review of c79bb2b..411e544 (pm_equation, pm_publish readers, pm_slopes(scale = "response")): 11 findings,
  all fixed. (1) `type = "by"` left smooths out when their covariate is also a fixed term (`f * x + s(x)`, every
  semireg smooth): a covariate of the equation in a smooth stops (`pm_eq_by_stop()`), a semireg fit with smooths
  stops (its penalised part is a random effect, outside K); other gam smooths are held at their means as before.
  (2) glmmTMB Gamma dispersion models are of log(shape) = -log(phi) (checked: constant model disp = -log(sigma^2)):
  written as log(nu) with nu = 1/phi. (3) Offsets and weights given as call arguments: one reader
  `pm_eq_offsets()`/`pm_eq_weights()` for every class (gam, betareg, polr, multinom, survival, rstanarm; brms
  weights()). (4) Rounding: `pm_eq_digits()` raises the significant digits until the rounded equation gives the
  fitted values to digits - 1 significant digits over the data (type "fitted") or the grid of each level ("by"),
  with a note; `pm_publish(eq)` gives each coefficient the decimals of 2 significant digits of its SE (at least
  `digits`) unless `digits` is given. (5) The fit's health advice (`pm_health_advice()`) is stored in the result,
  printed and in `pm_publish()`; separated coefficient rows show their limit with no SE (`pm_separated_apply()`).
  (6) corSymm correlations named by their position pairs (nlme's order (1,2), (1,3), ...). (7) The exactness check
  of `type = "by"` is relative to the size of the terms |G| |A| (poly(year, 2) no longer stops). (8) "the slope of x
  for each level of f" when no common slope is in the model; factors coded by an indicator for every level (no
  intercept) are named so (`pm_eq_full_coding()`); nested A + A:B was already right (B coded by contrasts within
  A). (9) gam `bs = "re"` smooths of several variables stop. (10) Clear stops: MCMCglmm with rcov other than
  ~units, clm thresholds other than flexible, `pm_publish()` of an anova with only the intercept row. (11) One
  helper `pm_wald_cols()` (`R/inference.R`) builds estimate/SE/df/statistic/p/limits for the equation, ordinal
  and pm_slopes tables. R CMD check: `switch(EXPR = nd$f, ..., E = )` (a branch named E matched EXPR partially).
  Tests: `test-equation-review.R`.

* `settings$covariates` for every curve front end: `semipred()` (`pm_sp_result()`, from the design grid
  `ds$des$pred_df`) and Bayesian `covariatemeans()` (`pm_bayes_curves()`, `pm_bayes_curve_diff()`, from the grid
  `pltdf`), through `pm_cov_fixed()` as `covariatemeans()`. `pm_publish()` then names them. Tests: `test-semipred.R`,
  `test-bayes.R` (held value = mean of z).

* `pm_equation()` for coxme (`pm_eq_parts.coxme()`, `R/equation-adapters.R`): log h(t) = log h_0(t) + eta + Z u,
  random intercepts and slopes of grouping factors by name (nested `a/b` stops); coxme's `VarCorr()` holds the
  correlations off the diagonal, converted to covariances (checked: `W[1, 2] = r sqrt(v1 v2)`); coefficient table
  from the coxme adapters (z tests; = fixef and vcov). "Given the random effects, the survival times are
  independent." Tests in `test-equation-e2.R`.

* `pm_equation()` for MCMCglmm poisson and two-class categorical fits (the latent scale): the residual `units` is
  written inside the link, eta + u + epsilon with epsilon ~ N(0, sigma_e^2) (`parts$latent`: posterior median of
  units, `fixed` when the prior fixes it, sd of the draws 0); the fitted form gives sigma-hat_e^2 and the note that
  the equation is a typical observation (epsilon = 0), not the mean over the residual. Ordinal MCMCglmm still stops.
  `type = "by"` of an MCMCglmm fit reads its stored data (`parts$data`), not the call. Tests: `test-equation-e2.R`
  (coefficients and units = medians of the draws, categorical logit/Bernoulli with fixed units, by-table).

* Rule 1 review of a0bfa8f..5502ebb (coxme and MCMCglmm equations, curve covariates), 9 findings, all fixed:
  (1) coxme keeps no contrasts: `pm_coxme_design()` (`R/adapter-survival.R`) rebuilds the fixed design from the data
  (rows complete in the fixed and random variables) and checks its rows (`model$n[2]`), column names and column means
  (`model$means`, 1e-8) against the fit; otherwise a stop that names options("contrasts"). Used by
  `pm_contrasts.coxme()` (so `predictmeans()` too) and `pm_eq_parts.coxme()`. `pm_fixed_terms.coxme()` drops
  strata()/cluster()/tt()/frailty terms through one helper `pm_surv_drop_specials()` shared with coxph, and the
  reference grid uses it (`R/refgrid.R`): coxme with `strata()` failed in `predictmeans()` before ("new level
  sex=1.39"); now its differences equal fixef (test). (2)-(3) Clear stops in `pm_equation()`: coxme strata, no
  fixed effects, a `varlist`, nested or interacting grouping factors (coxme refuses `g:h`). (4) Variances set by
  `vfixed` noted as fixed (`parts$fitted_notes`). (5) "Given the latent residuals, the responses are independent"
  when an MCMCglmm fit has no random effects. (6) MCMCglmm `multinomial2` (cbind lhs) stops with its reason in
  `pm_bayes_wrap()`. (7) pi defined for binary responses (`pm_eq_event()`: "= level 2", "is TRUE", "= 1") and for
  cbind counts ("a success (counted in s)"). (8) `semipred()` records `settings$sm_left_out`; `pm_publish()` notes
  "Smooths left out of the curves ('sm_term'): s_z." (9) coxme covariance test reads the correlation from coxme's
  printed "Corr", not from VarCorr again, and checks positive definiteness. Tests: `test-equation-e2.R`,
  `test-equation.R`, `test-semipred.R`.

* Column order of result tables (maintainer, 2026-12-18; decisions A-E of the output review): `pm_col_order()`
  (`R/tidy.R`) orders every stable table: keys (callers name them: atvar first; columns before the first statistic
  are keys too), model-scale statistics in one fixed order, other statistics (Bayesian pd, ...), each second-scale
  block whole (response, ratio, odds.ratio, hazard.ratio, time.ratio, prediction; value, SE, limits, adjusted
  limits), then group, n, over, estimable, p.method, scale. `pm_pairs_tidy()` adds `contrast` (within an atvar level
  without the atvar factors) and with `atvar` keeps only the pairs within a level (the 12 cross pairs of a 2 x 3
  design had p.value but p.adj NA, and advice `many_tests_unadjusted` counted 15 for 3 tested; the legacy matrices
  read the internal pair table, unchanged). Used by predictmeans (`pm_tidy_parts()`), semireg means (rows now grouped
  by atvar too, with their covariance), Bayesian means, curves, pm_slopes, contrastmeans. `summary.predictmeans()`
  reads the stored order (it put `response.std.error` first). Letters stored trimmed (`pm_set_letters()`);
  `pm_letters_align()` (`R/misc.R`) aligns them when printed. Tests: `test-col-order.R`.

- 2026-12-18 (cloud), output review step 2: ratio columns from one helper `pm_ratio_cols()` (`R/tidy.R`), used by
  predictmeans (`pm_tidy_parts()`), contrastmeans (`pm_contrast_table()`), curves (`pm_diff_pairs()`), semireg means
  and the Bayesian pairs (replaces `pm_bayes_ratio()`): the ratio, `<pre>.std.error` = exp(estimate) x std.error
  (delta method; emmeans' `type = "response"` SE to 1e-10), and exp() of every set of limits, so
  `<pre>.adj.conf.*` now exist (were pointwise only; Tukey limits equal emmeans' to 1e-8). `pm_publish()` reads
  them instead of computing exp() itself. Fixes the label of contrastmeans() on Cox/survreg fits (its own map sent
  every kind but "log" to `odds.ratio`). The maintainer kept the `ratio.` prefix (the plain `conf.*` hold the log
  scale). Tests: `test-response-scale.R`.

- 2026-12-18 (cloud), output review step 3: `tidy(x, scale = "response")` through one helper `pm_tidy_scale()`
  (`R/tidy.R`, called by `pm_result_table()`): the block (`response` for means and contr_scale = "response" curves,
  else the ratio kind) moves into the standard heads, every model-scale estimate column (estimate, std.error,
  posterior.sd, conf.*, adj.conf.*, lsd, comparison.*) and the other second-scale blocks are left out, tests stay,
  `scale` column added; stops on a table with one scale; joint tables unchanged. `tidy.pm_slopes(scale =)` only
  checks `settings$scale`. Default `scale = "model"` returns the stored table (identical). `pm_joint()`: `F.ratio`
  renamed `statistic` (also contrastmeans' joint and the curves' `settings$test`; readers in print, autoplot and
  pm_publish switched to `df1` / `statistic`), with `$.pm_joint` / `[[.pm_joint` reading `F.ratio` as `statistic`.
  The rename map for 1.x tables (`pm_tidy_names()`) moves to the tidy-contract step, where tidy methods of those
  classes use it. Outside check: response means and SEs of `tidy(scale = "response")` equal emmeans'
  `type = "response"` (1e-10). Tests: `test-tidy-scale.R`.

- 2026-12-18 (cloud), output review step 4 (tidy contract): generics to Imports, `tidy`/`glance` re-exported
  (`@importFrom generics` + `@export`; one tiny package, base only). `R/tidy-methods.R`: the one rename table
  `pm_tidy_names()` (1.x/base-R heads -> vocabulary; row names -> `term`; percent limits -> conf.*; a denominator
  df makes `df1`/`df2`), tidy methods for pm_varcomp, pm_heritability, pm_check, pm_joint, pm_permmodels
  (coefficients/anova), pm_permlmer, pm_anova (anova tables of lmer now always carry the class, set in
  `pm_anova_add_advice()`; print unchanged), pm_semi_anova, pm_survmeans (`surv`/`median` -> estimate), pm_r2,
  pm_bayes_r2, pm_variogram; `glance()` for contrastmeans, pm_curves, pm_slopes (`pm_glance_result()`) and semireg
  (nobs, smooths, logLik, AIC, BIC, sigma, engine). `tidy.semireg()` default "fixed". Letters in `.group` when a
  factor is named group (`pm_set_letters()`; readers through `pm_letters_of()`: bar letters, pm_publish). Found by
  the contract test: `permmodels()` and the Freedman-Lane tables blanked NA with "" (character columns, against the
  rule "stored numeric"); now numeric, `pm_perm_print_table()` blanks NA with `format()` (bootmodels' Residuals row
  prints blank; permmodels' F aligned to 4 decimals). Left out of the approved plan: classes for `CookD()` /
  `df_term()` (a class on a numeric vector breaks `all.equal()` with plain numbers; a named vector is one line
  from a data frame). Tests: `test-tidy-contract.R`.


2026-12-18, output review step 5 (print). `print.predictmeans()` (`R/autoplot.R`): the summary view without the
pairs table, a count line ("18 pairwise comparisons within each level of Variety; 10 with adjusted p < 0.05.
summary() lists them."); `legacy = TRUE` or `options(predictmeans.print = "legacy")` calls `print.pdmlist()` (the
1.x list). `print.summary.predictmeans(pairs_table = TRUE)` prints the pairs through `pm_print_pairs()` (by, over,
contrast, estimate, std.error, df, statistic, p.value, p.adj when adjusted, adj.conf.* when present else conf.*,
the ratio; p-values per value with `format.pval(eps = 1e-4)`; 50 rows at most); SED "equal for all pairs" when
equal; "not adjusted" instead of "adjusted by 'none'". `digits = getOption("predictmeans.digits", 4)` (significant)
in every print/summary method: added to print of pm_anova, permmodels (also `pm_perm_print_table(digits =)`),
pm_check (p-values), pm_joint, semireg and its summary, survmeans, varcomp, R2 (was 2 decimals of percent), Bayes
R2 and variogram (were 3); the others now read the option. `knit_print` for predictmeans, contrastmeans, pm_curves,
pm_slopes, pm_joint, pm_ranef, pm_permmodels, pm_varcomp, pm_semi_anova renders `pm_publish(x)`
(`pm_knit_publish()`; a result `pm_publish()` cannot set, e.g. a curve of 59 points without `at`, falls back to the
console view; `options(predictmeans.knit = "print")`). `summary.pm_bayesmeans()` returns the object (its print
lists means and pairs). `pm_publish_means_notes()`: the step-wise LSD note is one short line (the SED line already
says "not adjusted"). Snapshots `tidy.md`, `perm-engine.md` accepted (intended). Docs, at the maintainer's request:
`summary(name)` inserted after each `name <- predictmeans(...)` (help examples, README, vignettes, articles, skill;
skipped where the call takes a part, `predictmeans(...)$pairs`; a bare `name` after the call replaced); the four
precomputed documents re-knitted. Tests: `test-print.R`. Seen in the re-knitted bayesian article: `pm_col_order()` did not know
`posterior.sd` (Bayesian means put it after the limits and `response.posterior.sd` before `response`); now a
statistic after `estimate`, with `.posterior.sd` in each second-scale block.

2026-12-18, Rule 1 review of 0e632ac..eb20b93 (high), 15 findings, all fixed or answered in one commit:
(1) `tidy.pm_slopes()` checked `missing(scale)` after `match.arg()`: `tidy(sr)` of response-scale slopes stopped;
fixed (`asked`). (2) A factor named `group` or `scale` was selected twice by `pm_col_order()` (key and tail): tail
now excludes keys; `pm_tidy_scale()` names its column `.scale` when a factor is named scale. (3) `knit_print` of
results showed one `pm_publish()` table and silently dropped the rest (permmodels coefficients, back-transformed
means, all rows of se_ranef): now opt-in, `options(predictmeans.knit = "publish")`; default the console view.
(4) Step-wise adjustments: print/summary label the LSD "not adjusted" (`pm_publish_lsd_label()`, one label
function) and print `pm_stepwise_note()` (shared with pm_publish); comparison intervals "(not adjusted)". (5) Bayesian
print's letter note via `pm_letters_of()`; letters aligned. (6) `tidy(scale = "response")` of a response-scale
difference drops `statistic` (model-scale estimate/SE); p.value stays the model-scale test. (7) `pm_ratio_col()`
picks the ratio block that has the table's simultaneous limits (Bayesian Weibull: time ratio, as survreg); used by
pm_tidy_scale, pm_publish, summary and the pairs plot. (8) `pm_tidy_scale()` writes the block in place, so unknown
statistics (pd) stay after estimate. (9) Answered: permmodels/bootmodels tables are stored rounded to 4 decimals
(CLAUDE.md decision); `?tidy_results` now says so. (10) The comparison caveat says "the LSDs differ" (with a
permlist the critical values differ, not the SEDs). (11) `summary()` shows `p.adj` only with an adjustment or
permutation p. (12) One list `pm_ratio_prefixes` and `pm_second_scales` (R/pm-data.R, R/tidy.R). (13) Help of
`group`: letters in `.group`. (14) Duplicate `summary(pm)` in the predictmeans() examples removed. (15)
`print.pm_semi_anova()` passes digits; `pm_perm_print_table()` blanks NA in coefficient tables too; answered:
`summary()` of Bayesian means returns the result, so digits go to `print(summary(pm), digits = )`.
Also from R CMD check: the hand-written usage of `print.pm_curves()` shows the option default. Tests: `test-print.R`,
`test-tidy-scale.R`, `test-perm-engine.R`; snapshots `tidy.md`, `perm-engine.md`.
Then, seen in the re-knitted smooth vignette (also at eb20b93): `summary()` of semireg means stopped ("argument is of
length zero"): their `settings$covariates` was the user's named vector; now `pm_cov_fixed()` of the reference grid,
a one-row data frame as every other front end (`pm_publish()` now notes "Means at t = 5."). Test in `test-print.R`.

2026-12-20, output fixes (maintainer's runs after PR #92), step 1: without `adj` the print step's `print()`/`summary()`
reported "N pairwise comparisons; k with p < 0.05", the p-value line and the comparison-interval line: tests nobody
asked for (Rule 1). `pm_setup()`'s `compare` (adj, atvar, permlist, letter_ci) and `letter_ci` are kept in
`settings` (`compare` also TRUE with `equivalence`); with `compare` FALSE the print gives the SED and LSD and "No
comparisons asked for: adj = "none" (or a method) compares the N pairs". `pm$pairs` is still made (LSD summaries,
tidy, plots). Results without the setting print as before. `pm_publish()` and advice reported no tests already.
Test in `test-print.R`; the old digits test now asks `adj = "none"` for its p-value line.

Step 2 (maintainer: "contrast estimate std.error df conf.low conf.high statistic p.value p.adj makes it clear that the
limits are for the estimate"): `pm_col_order()` now puts the limits (conf, adj.conf, comparison) right after `df`,
then statistic, p.value, p.adj, p.equiv, lsd; `pm_wald_cols()` (slope and coefficient-by-level tables) the same;
`pm_print_pairs()` shows the adjusted limits (they go with p.adj) or the pointwise ones after `df`. The means table
already had estimate, std.error, df, limits: both tables now open with the same block. Values unchanged; tests that
name the columns (test-curves, test-result-layout) and the `tidy.md` snapshot updated; docs (predictmeans pairs
Value, pm_slopes, contrasts vignette, skill curves.md). The precomputed vignettes are re-knitted at the end of the
block.

Step 3: the comparison-interval line of `print()`/`summary()` was printed whenever the result had the intervals (every
result with pairs), explaining intervals the table does not show: a generic note (Rule 1). Now only with
`letter_ci = TRUE` (`settings$letter_ci`); `letter_ci` sets adj "none", so the "(not adjusted)" branch went. Tests:
`test-print.R` (new, and the knit test now expects no line), `test-comparison.R` (caveat read from a letter_ci fit),
`test-autoplot.R`; `tidy.md` snapshot.

Step 4: a covariate held at one value (`settings$covariates` with one row) was printed as a constant column and again
in "Covariates fixed at"; `summary.predictmeans()` now leaves the column out of the printed table (the stored
`means` and `tidy()` keep it). Test in `test-print.R`.

Step 5 (maintainer: `autoplot(pa, typr = "pairs")` etc. all drew the means plot): the `...` of every autoplot()
method (11, none uses it) swallowed unknown arguments. `pm_check_dots()` (`R/plot-style.R`), called first in each,
stops with the closest formal by edit distance (`utils::adist`, at most max(2, nchar/3) edits) and the list of the
method's arguments. Partial matching of R (scal -> scale) still works, as R does it before `...`. Docs of `...`
updated; test in `test-autoplot.R` (predictmeans, plot(), covariatemeans, contrastmeans).

Step 6 (maintainer: "why is it always 'the median'; is it true?"): it is true for every monotone transformation (the
model is normal, so symmetric, on its scale, and a monotone map keeps the median), but "the median of the original
scale" did not say of what, and it holds for a cell, not for a mean averaged over other factors on the model scale.
Now `pm_median_label()` (`R/back-transform.R`): "median of <y> for one observation" (+ "also the geometric mean" for
log, log10, log2 of the bare variable); `pm_back_label()` gets `over` (fixed factors averaged over,
`pm_fixed_factors()` minus the term's) and `bias_method` ("taylor": "approximate mean"), and returns `note` (how the
cells are averaged; also for GLM link-scale averaging). The same wording in semipred, the Bayesian label and the
advice text. Checked while doing it: the default bias adjustment is exact (Gauss-Hermite with checks, not the
second-order formula), so "gives the mean" holds for every transformation; only bias_adjust = "taylor" is approximate
(what I told the maintainer earlier, approximate for Box-Cox etc., was wrong and is corrected). Tests in
`test-back-transform.R`; `test-bayes.R` wording.

Step 7 (maintainer: "the inverse is used, constant included... trans = I seems misleading"): `trans` help of
predictmeans rewritten in three paragraphs (usually not needed; what `response` is; limits), covariatemeans and
semipred aligned; message "(trans = I: no back-transformation)". Found while checking: `trans = exp` on a
`log(y + 2)` fit was used silently (5.11 instead of 3.11). `pm_trans_check()` (`R/back-transform.R`, called by
`pm_setup()` and `pm_cov_back()`) compares the given trans with the formula's inverse at the 10/50/90% points of the
fitted values and warns (the given trans is still used). Tests in `test-back-transform.R`.

2026-12-20, Rule 1 review of 9bc75cf..13a88bd (high), 11 findings, fixes in one commit: (1) a given `trans` that
contradicts the formula was still labelled a median: `pm_median_label(model, trans)` now says "given 'trans' of the
model-scale mean (not the inverse of ..., so not a median)"; (2) autoplot comparison subtitle marked "not adjusted"
under step-wise adj (holm, BH); (3) `compare` no longer counts `equivalence`: equivalence alone prints only the TOST
line and `p.equiv`; (4) semireg means without adj: no tests or letters, and `settings$back_transform` added; (5) the
"Over ..." note names fixed factors only (`pm_over_factors()`, gam `s(, bs = "re")` left out); (6) 1/y: "median"
holds only while 1/y keeps one sign (caveat added where the inverse has a pole); (7) migrating.Rmd used a removed
autoplot argument; (8) `pm_trans_check()` clamps the check points to the inverse's domain (no false warning for a
clipped sqrt inverse) and reads brmsfit fitted values; (9) semipred labelled from the semer fit; (10) Bayesian means
check `trans` too; (11) plural wording. Not changed: the advice line repeats the median sentence of the print note;
advice is stored for code and AI and can be switched off (`options(predictmeans.advice = FALSE)`). Tests in
`test-back-transform.R`, `test-print.R`; related files pass.

2026-12-20, R Markdown tables, steps 1-2: `pm_knit_tables()` (`R/publish-markdown.R`) lists the tables of print() for
the knit view: permmodels/bootmodels ANOVA + coefficients, pm_slopes slopes + pairs, anova(<semireg>) fixed + smooth,
one table otherwise; advice moved under the last table (once). `pm_publish.predictmeans(layout = "auto")` is long
when the means are back-transformed (the wide grid dropped the response columns without a word); explicit wide adds a
note. The back-transformation note of the long table carries `back_transform$note` ("Over block: ..."), and the
bias_adjust advice is not repeated under it (`pm_publish_bias_said()`; kept when it adds 'sigma'). se_ranef already
published every row. Tests: `test-knit-tables.R` (each class: the numbers of print() are in the knit tables).

2026-12-20, R Markdown tables, step 3: the knit view of results is the `pm_publish()` tables by default
(`pm_knit_publish()`; `options(predictmeans.knit = "console")` for the console view; a result pm_publish() cannot set
falls back to the console view, e.g. curves without `at`). Vignettes knitted twice (console vs default) and diffed:
contrasts (contrastmeans and pm_joint tables; one sentence on what the result shows), other-classes (one joint test),
tree-improvement (means tables) change; the others differ only in random HTML ids. Precomputed documents re-knitted.
Found while re-knitting: (a) `pm_publish()` of `pm_bayesslopes` (inherits `pm_slopes`) went through the frequentist
`pm_publish_pairs_like()`: "z tests", empty SE/p, "Slopes of the mean" for logit-scale slopes. `pm_publish_pairs_like()`
now has a Bayesian branch (settings$inference: Posterior SD, pd, credible note, simultaneous band note; response-scale
differences "from the draws"); `pm_bayes_slopes()` records `scale = "link"` and `response`, so the note names the
scale. `pm_bayescontrasts`/`pm_bayesmeans` have no pm_publish() method: they stop clearly and knit as console.
(b) `print.pm_semimeans()` (own layout, pairs without adj) removed: semireg means print through
`print.predictmeans()`. Test in `test-bayes.R` (slopes test).

2026-12-20, R Markdown block, Rule 1 review (14 findings, all fixed): (1) `pm_publish_cell_digits()` gives more
decimals to any column group (not p, df) whose nonzero values would show as 0.00; note values (`{sed}`, ranges) too,
and a range never reads "a to a" (`R/publish-views.R`); (2) Bayesian curves published as posterior summaries
(Posterior SD, credible note, "per draw"); (3) the letters note says what the letters compare
(`pm_comparison_text()`, shared with print); (4) the class probabilities of ordinal fits are a second knit table;
(5) notes for `vcov` (HC3 etc.), Kenward-Roger, normal (z) limits and `permlist` ("the model's t limits; p-values
from N permutations"); (6) equivalence: "Equivalence p" column and its note (`pm_equiv_text()`), a pairs table when
only `equivalence` is given; (7) semireg means: response label from the semer fit (logit/log scale named);
(8) `pm_back_label(random =)`: semireg fits without non-smooth random effects say "mean", not "median"
(`pm_sr_design_re()`); (9) `options(predictmeans.advice = FALSE)` also drops advice from pm_publish();
(10) `test-knit-tables.R` rewritten (6 tests, every note above); (11) wide layout notes where the limits are;
(12) semireg two-part df label; (13) `back_transform$bias_hint` replaces text matching of the label (the 'sigma'
wording of the advice is kept in `R/advice.R`, one place); (14) roxygen lists the knit tables and fallbacks.

2026-12-20, docs (maintainer: is `pm_inline()` meant to be `pm_equation()`?): no, `pm_inline()` is exported and
quotes one number of a `pm_publish()` table in the text (`?pm_publish_verbs`). `pm_equation()` was missing from the
"Tables and figures for a paper" lists: added to the README row, the package help (description and see-also), the
see-also of `pm_publish()` and `pm_figure()`, the overview and migrating vignettes and the skill's `publishing.md` (new
section "The model as equations"; its list of classes pm_publish() takes brought up to date). `pm_publish(x)` help
lists `pm_equation()` and `anova()` of semireg fits. README: the pairs columns in their order; one line on the knit
default.

2026-12-21, development rule (maintainer): "Vectorized" added to Rule no. 1 in CLAUDE.md and to the rule1-reviewer
agent: matrix operations over loops, only what is used computed, size checks before dense pairs x pairs objects,
speed changes keep the numbers and are timed on the whole call. Prompted by the outside review of 2026-12-21: the
diagonal-only SEs make a 50-mean permutation call 10.5 times faster (7.24 s -> 0.69 s, identical pairs).

2026-12-21, outside review item 11 (vectorized): `pm_perm_tstats()` forms the variances by `rowSums((rK %*% V) * rK)`,
not the k x k `rK V rK'` (93% of a 50-mean raw-permlist call: 7.24 s -> 0.69 s). `pm_perm_family(wald = )`: the raw
refits' joint Wald F only when `contrastmeans(joint = TRUE)` asks for it. Old build vs new at tolerance 0: identical
pairs (westfall, tukey, lmer mvt) and contrastmeans with the joint permutation p. `dev/benchmarks.R` times the
50-mean case.

2026-12-21, outside review item 4: `pm_publish_cov_note()` built " = " from an empty name vector when every covariate
varies by level ("Means at  = , x at the value of each level."); the fixed part is pasted only when there is one.
Test in `test-publish.R` (fixed only, level-wise only, mixed, none).

2026-12-21, outside review item 3 (C01): with survival 3.8-3 a Cox `tt()` fit's frame holds the expanded risk sets
(15,643 rows for 226), so the data check stopped with "data changed" before the unsupported term was named (survival
3.8-12 named it). `pm_surv_terms_check()` (`R/adapter-survival.R`) reads the term labels (tt, pspline, ridge,
interactions with strata) in `pm_model_info()`, before any data are read; the coefficient check stays as the
backstop (frailty(sparse = FALSE)). Both messages from `pm_surv_unsupported_stop()`. Tests in `test-survival.R`.

2026-12-21, outside review item 8 (P02): `pm_vc_boot()` (`R/vc-test.R`) and `pm_permglmm()` (`R/permglmm.R`) asked
the workers to load both lme4 and glmmTMB; on Windows (socket cluster) a missing glmmTMB stopped the call and left
the cluster open. Workers now load only the fit's engine (`inherits(fit, "glmmTMB")`, the semer of a semireg fit);
`pm_perm_mapper()` caps `ncore` at the number of tasks, stops the cluster when setup fails (`on.exit`) and names the
package that could not be loaded. Test in `test-vc-test.R` runs the socket branch by setting `.Platform$OS.type` in a
copy of the function: clear error, no connections left, `stats` loads, one task -> one worker.

2026-12-21, outside review item 1 (F01) and what the sweep over classes found. (a) semireg: a cell without data had a
zero row in D (estimate 0, response exp(0) = 1, SE 0, vcov row 0, df Inf counted as "normal" in the df note);
`pm_srm_design()` (`R/semireg-means.R`) now leaves such cells out, as `pm_estimate_means()` does for other models
(bias_adjust variances through `des$keep`, the covariate note from the kept rows). (b) A level aliased with a
covariate held at a value the level never has: lm, glm, lmer, glmer and glmmTMB gave NA; a gam gave the mean with
the coefficient mgcv sets to 0 (Kmatrix skipped the null space for gam) and semireg ignored Kmatrix's `estimable`
flags (the semer drops the column). gam: `pm_gam_parametric()` / `pm_gam_dropped()` (`R/adapter.R`): rank
deficient when mgcv set a parametric coefficient to 0 with variance 0; the null space from the parametric columns
only (penalised columns are identified by their penalty). semireg: `pm_srm_estimable()` reads `estimable` and
`null_proj` of Kmatrix (estimable pairs of non-estimable means kept, as `pm_compare_sed()`), vcov rows NA, advice
`nonestimable_means`. (c) One masking step `pm_mask_nonestimable()` (`R/tidy.R`): estimate, SE, df, limits,
comparison limits and response columns, letters NA; used by predictmeans and semireg (df was left). Snapshot of the
52 calls unchanged (tolerance 0). Tests: `test-nonestimable.R` (8 classes at z = 0, gam against `predict.gam()`,
semireg empty cell on both scales), `test-advice-semireg.R` (empty cells left out).

2026-12-21, outside review Block 3 (items 9-10): tests that depended on package versions: `test-equation-e2.R` reads
`gam.vcomp()` through `pm_gam_vcomp_matrix()` (a list or a matrix by mgcv version); `test-inner-outer.R` accepts
lme4's binomial -2 log L with or without the saturated constant (lme4 1.1-37: 56.36 + 127.15 = 183.51 = SAS; lme4
2.1.0 here: 183.51); the LaTeX compile test skips when `kpsewhich` cannot find booktabs, multirow, graphicx or
threeparttable. CI: two jobs with hard dependencies only (R 4.4 on Ubuntu, the declared floor; release on Windows,
the case of item 8), testthat and knitr added, vignettes not built. Rehearsed here: a library without the 35
non-recommended Suggests, `R CMD check --ignore-vignettes`: examples OK; 17 tests used lmerTest (8), ordinal (7),
glmmTMB or mvtnorm without a skip (CRAN's noSuggests check would fail them too): `skip_if_not_installed()` added in
9 files; these files pass with and without the Suggests. Left: a NOTE on Rd links to glmmTMB and TMB when they are
not installed (harmless). `dev/benchmarks-ci.R`: the 1.5 rule on the
unrounded ratio (1.504 was printed and judged as 1.50), ratio printed to 3 decimals, a call failing in both versions
reported.

2026-12-21, outside review item 6 (P0, answers to Q1-Q2): `exact = TRUE` reached only permmodels()' own tables.
`pm_perm_family()` gave `exact = FALSE` for raw refits and `pm_perm_maxT()`/`pm_perm_crit()` had no `exact`, so
predictmeans()/contrastmeans() with a complete enumeration used (b + 1)/(B + 1) and the floor(alpha (B + 1))-th
largest |t|. Now: `pm_permmodels_result()` stores `attr(, "exact")` (raw refits); `pm_perm_maxT(exact =)` and
`pm_perm_crit(exact =)` use e = !exact in p = (b + e)/(B + e) and k = floor(alpha (B + e)) + 1 - e; `exact` goes
through `pm_pair_pvalues()` (perm_T), `pm_pair_table()`, `pm_adjust_p()`, `pm_adjust_crit()` and contrastmeans().
`pm_perm_crit()` rounds T to 6 digits (as the p-values) and adds half a unit, so limits exclude 0 exactly when
p <= alpha at ties (the identity permutation ties with the observed |t|). Incomplete enumeration keeps the +1:
`pm_perm_complete()` (failed refits: raw, Freedman-Lane with refits, and its refits in predictmeans()), with a
warning; a row (pm_perm_p) or family (maxT, crit) with an NA statistic keeps e = 1. Checks: 720 permutations of 6
observations, p.value, single-step and step-down p.adj and contrastmeans' max-|t| equal a count made in the test;
limits agree with p <= 0.1 (`test-perm-maxt.R`, `test-perm-ci.R`, `test-perm-engine.R`). Freedman-Lane floor
(`p_raw`): it binds for step-down (b - c: 0.733 per-row vs 0.689 from the family model), which has no limits; for
single-step max-|t| a simulation of 150 data sets (4 groups of 3 with a covariate, 199 permutations, conf_level =
0.8) gave 0 of 900 rows where p.adj <= alpha and the adjusted limits disagree. Snapshot of the 52 calls: only the
6 permutation calls change, only limits, LSD and comparison intervals (relative difference <= 4e-7); p-values and
letters identical. Related test files (40) pass.

2026-12-21, outside review item 7 (P0): `pm_vc_boot()` (`R/vc-test.R`) gave (0 + 1)/(0 + 1) = 1 when no draw was
valid and labelled any shortfall "stopped early". Now: no valid draw -> p NA and note "not tested: all k bootstrap
refits failed" (varcomp() warns with it, anova.semireg() shows it in the test column); label "(B draws, k failed,
stopped early)" with "stopped early" only when the 20-exceedance rule broke the loop before `nboot`. New
`pm_check_count(x, name, zero = FALSE)` (`R/misc.R`), one check of every resampling count: permmodels() and
permlmer() `nperm` (when `perms` is NULL), bootmodels() and permindex() `nsim`, varcomp(test = TRUE) `nsim` and
(bootstrap) `nboot`, anova.semireg(joint_method = "bootstrap") `nboot`, heritability() `nsim` and `nboot` (>= 0).
Before: varcomp nboot = 0 gave p = 1, nboot = 2.5 ran 2 draws, nboot = NA an unclear error; permmodels nperm = 2.5
ran 2 permutations, -1 or "a" an unclear error; bootmodels nsim = 0 a names error. Tests (`test-vc-test.R`, 0.2 s):
the workers replaced by a map that fails chosen draws (`local_mocked_bindings(pm_perm_mapper =)`): all fail -> NA,
label "(0 draws, 30 failed)", varcomp warning; half fail -> "(15 draws, 15 failed)", p = 1/16; count errors.
Related tests (varcomp, heritability, permindex, bootmodels, permlmer, permmodels-fl, perm-engine, anova-lmer,
publish-readers, semipred, semireg-engine) pass.

2026-12-21, outside review item 2 (fit data, answers to Q4): gls and lme have no model frame, so data changed after
the fit gave other means without a word (gls/lme: 2.04 vs 1.28 after x + 1), `predictmeans(gls, data = saved)` still
read the changed data (getData came before the user's data for nlme and lmer), and `predictmeans(lmer, data = saved)`
stopped. Now: `pm_get_data(model, data = NULL)` (`R/utils-refit.R`), the one place for the data of a fit: the user's
data (argument, or `attr(model, "pm_data")` for gls/lme, set by predictmeans() and covariatemeans() so that
Kenward-Roger and every other reader take the same rows), else lme's own copy (`model$data`, keep.data), else the
call's data, else getData(); then `pm_used_rows()` (subset; na.omit/na.exclude rows removed by their row names, so
getData()'s rows, which for gls keep na.exclude rows, come out right) and `pm_check_nlme_data()`: X b from the fit's
terms (saved bases) and contrasts equals `fitted[, "fixed"]` (lme) / `fitted` (gls) to 1e-8 relative, and the
response equals fitted + residuals; else a stop (condition class `pm_data_mismatch`, rethrown by the source loop of
`pm_recover_data()`) listing the causes. `pm_recover_data()` (`R/refgrid.R`): the user's data first for every class;
`pm_check_refit_data()` also runs on the user's data (lm, glm, lmer: wrong data given stop). `model$terms`, not
`terms()`: the package's terms.gls() reads the data (recursion). Found on the way: `get_cor_grouping()`
(`R/build-variance-matrices.R`) removed na.exclude rows a second time (20 groups for 22 rows). Tests
(`test-refit-data.R`): drift for gls (stop), lme (fit's means), lmer (stop); `data = saved` for gls, lmer and
covariatemeans(gls); wrong data for gls, lmer, lm; a changed response only; after serialisation; subset, na.omit,
na.exclude and varFixed weights for gls/lme against a hand computation (x at the mean of the fit's rows, poly basis
from them). Full suite: 0 failures after renaming a clash with the existing `pm_fit_rows()` (pm_data); snapshot of
the 52 calls identical.

2026-12-21, outside review item 5 (F10, answers to Q3): with `average = "response"` the ratio is exp(est1 - est2),
the back-transformed ratio of the model-scale means, while the means table shows averages of back-transformed cells;
`pm_publish()` headed it "Ratio of the means". Equal when the effect is the same in every cell (y ~ A + G Poisson:
0.921875 both), not with an interaction (y ~ A * G: 0.9293 vs 3.278/3.556 = 0.9219). Now `pm_ratio_label(rcol,
average)` (`R/pm-data.R`; used by pm_publish() and the two forest plots) says "ratio of the model-scale means" /
"odds ratio of the model-scale means" when `settings$average == "response"`; `pm_advice_ratio_scale()`
(`R/advice.R`, id `ratio_model_scale`, in the ?advice table) gives the largest difference (ratio vs ratio of the
response means, odds ratio vs odds ratio of the response probabilities) only when some pair differs by more than
1e-6 relative. `pm_cov_reduce_label()` records a user function by its code (deparse, one line). No
`settings$estimand`: `settings$average` already says which means, and the advice says what the ratio is. Tests
(`test-response-scale.R`): interaction (advice with both numbers, publish header), additive (equal, no advice),
average = "link" (ratio = ratio of the means shown, old label), logit odds ratios, cov_reduce code. Snapshot of the
52 calls identical.

2026-12-21, outside review item 12 (speed): `pm_families()` (`R/p-adjust.R`) took the QR rank of the contrast rows
of every family, but only Scheffe reads `r`. New argument `need_rank` (callers pass `adj == "scheffe"`: pair table,
pm_slopes, semireg means, contrastmeans; semireg means and contrastmeans no longer build L or its QR otherwise).
lm with 200 means (19,900 pairs): adj "none" 1.157 -> 0.602 s, "mvt" 1.726 -> 1.179 s, "scheffe" 1.20 s both.
Snapshot of the 52 calls identical at tolerance 0; Scheffe/mvt/none pairs of semireg means, pm_slopes and
contrastmeans identical on both builds; 16 related test files pass.

2026-12-21, outside review item 13 (speed): `pm_compare_sed()` took the pair SEs as rowSums((rK V) * rK), rK the
n(n-1)/2 x p pair rows: 19,900 x 200 x 200 for 200 means, 2/3 of the call. Plain differences (no common-cell rows)
now take rK V = (K V)[j, ] - (K V)[i, ] (n x p products); rK itself stays (df by pair, estimability, separated
rows, perm, mvt, Scheffe). Not the C = K V K' route (C_jj + C_ii - 2 C_ij): it loses digits when the means are
much more variable than their differences (large block variance). Snapshot of the 52 calls: equal at 1e-12,
differences about 2e-16 (std.error and what follows from it); printed output and letters identical. Ill-conditioned
check (y ~ g * x, x near 2000): both routes 1e-8 from the centred fit (the fit's covariance, not the route).
200 means, adj "none": 0.602 -> 0.325 s (1.157 s before item 12). 23 related test files pass.

2026-12-21, outside review item 14 (mvt): `pm_pair_pvalues()` built cov2cor(rK V rK') of all the pairs although
`pm_adjust_p()`/`pm_adjust_crit()` read only the blocks R[ok, ok] of each family, and the 1000-contrast check came
after. Now `pm_cor_rows(L, V)` (`R/p-adjust.R`) returns a function of a family's rows, each block made once (memo),
read through `pm_R_block()` (a matrix still works); `pm_mvt_size()` is the one check, called in pm_p_mvt() and
pm_q_mvt() before the block is forced (lazy argument). Used by predictmeans, pm_slopes (whose pair SEs now come from
rowSums((rC V) * rC), not diag of rC V rC') and semireg means (no masking needed: pairs without an SE are not in a
family). lm with 200 means, adj = "mvt": 49.5 s and about 7 GB before the stop -> 0.53 s, 158 MB; 72 cells,
atvar (6 families of 66 pairs): same pairs at tolerance 0, 281 -> 64 MB (45 s, mvtnorm's integrals). Snapshot of the
52 calls identical at tolerance 0 (mvt_atvar included); mvt/scheffe/none of semireg means, pm_slopes, contrastmeans
identical. Test (`test-p-adjust.R`): block = cov2cor of the full matrix's block, made once; 50 means stop with the
size before any correlation is made (mocked pm_cor_rows()). Not changed: one pmvt() per pair is mvtnorm's cost
(40 means, 780 pairs: over 9 minutes); a candidate for item 15 only if a user needs mvt with hundreds of pairs.

2026-12-21, outside review item 15 (profiles of the other candidates, representative fits, one core):
- semireg trace: `pm_sr_info()` took the effective df as sum(diag(Cov %*% C'WC)), a (p + q)^3 product for a trace.
  Now `pm_trace_prod()` (`R/semireg-engine.R`): the sum over the nonzeros of C'WC, at most (p + q)^2 terms; df equal
  to 1e-15 (gaussian, binomial, Gamma, glmmTMB fits); `se_ranef()` skips it (`edf = FALSE`; it never used it).
- semireg Zt: `pm_sr_replace_Zt()` did Zt[rows, ] <- block for each smooth, which copies the sparse Zt each time
  (Matrix replCmat4): 24% of every refit. Now Zt is joined once from its terms' row blocks (rbind); the same object
  (identical()), 0.35 -> 0.003 s per fit at n = 3000 with six smooths. anova() of that fit 5.95 -> 4.26 s, the fit
  2.08 -> 1.82 s; fits, logLik, anova and semipred() identical at tolerance 0.
- Not changed, as the profiles show nothing of ours to gain: semipred() at n = 3000 (2.6 s): 35% mgcv's
  PredictMat for 15,240 points (every observed x for 5 levels, the documented default) against 2,000 TPRS knots,
  21% the Satterthwaite df at each point (already vectorized, pm_quad_diag()); anova.semireg() is otherwise the ML
  refits themselves (lme4's optimizer); clmm class probabilities and mean class 0.02-0.04 s; brms ordinal and
  binomial means 0.08-0.12 s; se_ranef() with 2,000 groups 0.38 s, of which the full inverse of the mixed model
  equations: it needs the diagonal of the inverse's u block, which Matrix gives only through the inverse.
53 related test files pass (semireg, semipred, se_ranef, varcomp, vc-test and the predictmeans files).

2026-12-21, outside review (fuller report, Bayesian class probabilities): each class's probability is summarised by
its posterior median, and the medians of a mean need not sum to 1 (each draw sums to 1). The stored brms fits of the
tests: cumulative 0.963-0.978, sratio 0.961-0.978, acat 0.965-0.977, cumulative with an empty cell 0.966-0.974. New
note `bayes_prob_medians` (`pm_advice_bayes_prob_sum()`, `R/advice.R`; limit `bayes_prob_sum = 0.001`, beyond the
rounding of 4 printed digits) with the range of the sums and what to read instead; not for `mean_class`. No posterior
means added (the review: only if asked). In the ?advice table; test in `test-bayes.R` (the cumulative fit; a unit
case at 1.0005, no note, and 0.98, note).

2026-12-21, Rule 1 review of 690366a..20632d3 (7 findings, each tested against the code; all fixed):
1. gaussian gam: mgcv splits an aliased coefficient between the aliased columns (it lowers `m$rank` only), so the
   zero-coefficient test (`pm_gam_dropped()`) missed it and an aliased level's mean at another covariate value was
   reported estimable. `pm_gam_rank_deficient()` (`R/adapter.R`) also reads `rank < length(coefficients)`;
   `R/refgrid.R` uses it. Test in `test-nonestimable.R` (gaussian: NA at x2 = 0, own value by default).
2. Regression of item 2: gls/lme `data` already without the NA rows (`na.omit(d)`, row names renumbered) stopped,
   as `pm_used_rows()` dropped the fit's NA row names from them again. Now rows are dropped only when the data have
   more rows than the fit (`pm_fit_nrow()`), by name when all names are row names, else by position.
3. `R/refgrid.R`: tryCatch(pm_data_mismatch = stop, error = NULL) could not rethrow (the outer error handler caught
   the re-signalled condition), so `Kmatrix()` with wrong gls data said "Can't find the variable(s)". One error
   handler that rethrows the mismatch.
4. Freedman-Lane, V fixed: p from one reduced model per row (`pm_perm_fl_t()`) but pointwise limits, bonferroni and
   sidak limits from the joint reduced model (`pm_perm_fl_T()`): p <= alpha with limits containing 0 (1 of 66
   pairs, Oats, 199 permutations, level 0.2; the reviewer's enumeration of 720). `pm_perm_fl_t(keep_T = TRUE)`
   (and the robust one) returns each row's permuted |t| (k x B, the size of the joint T), `pm_perm_family()` passes
   it as `Tp`; `pm_pair_table()`, `contrastmeans()` and `pm_adjust_crit()` (bonferroni, sidak) use it; max-|t|
   keeps T. Snapshot: only the four Freedman-Lane calls change, in conf.low/high, lsd and comparison limits.
5. Same functions: a row with fewer valid statistics than permutations kept e = !exact; now
   `e <- !perm$exact | valid < perm$nperm` (as `pm_perm_crit()` already did).
6. `pm_check_nlme_data()` ran 17 times per predictmeans() call of a gls fit (4 for lme). `pm_attach_fit_rows()`
   (`R/utils-refit.R`, called by predictmeans() and covariatemeans()) finds and checks the rows once and keeps them
   as attr(model, "pm_data") (marked); `pm_get_data()` returns them when no other data are asked for. Now 1.
7. `ratio_model_scale` text shortened to the two numbers and what to do (under 200 characters).
Also a misplaced comment in `R/tidy.R` (pm_cov_fixed()'s, above pm_mask_nonestimable()). Tests: test-refit-data.R
(NA rows, one check, Kmatrix message), test-perm-maxt.R (limits agree with p: enumerated and sampled, none, sidak,
bonferroni, contrastmeans); 41 files with gls/lme fits and 39 permutation files pass (one tidy snapshot updated:
the Freedman-Lane pairs' limits).

2026-12-21, CI of PR 94 (two tests of this block, no package code): the mvt size test needs mvtnorm (Suggests;
`adj = "mvt"` asks for it before the size check), red on the hard-dependencies job: `skip_if_not_installed("mvtnorm")`
(reproduced here with a library without mvtnorm: 1 error, then 0). macOS: mgcv zeroed `z` rather than `Aa3` (which
of two aliased columns it drops depends on the platform's pivoting; the means were right there): the test accepts
either.

2026-12-22, example timings (local R CMD check --as-cran of 2.0.2.9000 noted `semireg` 10.0 s and `semireg_tmb`
7.5 s; an examples-only check of the same tarball was under 5 s, so borderline). Per-expression timings in fresh R
(namespaces loaded, as in the check's one -Ex.R): `semireg` 3.6 s, of which `semipred(contr =, band =
"simultaneous")` 1.9 s; `semireg_tmb` 2.6 s. The time of `semipred(contr =)` is `pm_sim_crit()`'s t branch: a
`qchisq()` per row and draw (115 rows x 10000 draws in `?semireg`, 1.15 million calls, 1.1 s). (1) `pm_sim_crit()`
(`R/p-adjust.R`) now takes one `qchisq()` per distinct df and draw and indexes it to the rows: the same inputs, so the
same numbers (test-p-adjust.R compares the draws with the per-row code, `expect_identical`, for equal, distinct and
mixed df with Inf, > 1e8 and NA). Equal df (the `semireg_tmb` example: 78 rows, df 469): the simulation 1.0 s ->
0.13 s. Distinct Satterthwaite df gain nothing (no exact shortcut; no approximation of `qchisq()`, the
Wilson-Hilferty one was removed for accuracy). (2) `?semireg`: the `contr` line moved into `\donttest{}` and a plain
`semipred(fm, "QB", "pressure")$plt` kept (maintainer, 2026-12-22: exact speed-up first, `\donttest` only if still
over budget). Now `?semireg` 2.0 s and `?semireg_tmb` 2.2 s (budget 2.5 s, half the limit). local-dev made the active
branch.

2026-12-22, release 2.0.2 (resubmission: CRAN's pre-test rejected the 2.0.2 of 2026-12-11 for the moved vsni.co.uk URL, fixed on main since). Rule no. 1 review of `8630154..HEAD`: no findings (`pm_sim_crit()` whole calls identical at tolerance 0). `?pm_equation` example split so no line is over 100 characters (R CMD check NOTE). Version 2.0.2; NEWS.md development section merged into the 2.0.2 section.

2026-12-22, CRAN pre-test of the 2.0.2 resubmission (Debian r-devel; Windows OK): NOTE 'Rd files without \usage: tidy_results.Rd; \arguments should not be documented without \usage' (new in R-devel, not seen by R 4.6.2). `?tidy_results` gets an `@usage` with the 16 S3 methods it documents, and `?predictmeans-defunct` (the same case) one with the six removed functions; `devtools::check_man()` clean.

2026-12-22, checks after the second rejection. CI's R-devel job of PR #95 had shown the `\usage` NOTE (the job passes on a NOTE: check-r-package's `error-on` is "warning"); the other jobs had no NOTE apart from the expected ones of the hard-dependency job (Suggests missing, installed size on R 4.4, Rd xrefs to glmmTMB and TMB). R-devel's NEWS since 4.6.2: `--as-cran` reports `\arguments` without `\usage` (`_R_CHECK_RD_CONTENTS_USAGE_`) and dependencies listed twice; DESCRIPTION has no duplicates. R-devel's `checkRdContents()` (from its QC.R, run in R 4.6.2) flags `tidy_results.Rd` in `0c69b9f` (as CRAN; `predictmeans-defunct.Rd` is internal, so not checked) and nothing now, no missing `\value` either. The PDF and HTML manual had never been checked before a submission (CI and `dev/build-cran.R` used `--no-manual`): `dev/build-cran.R` now checks them (LaTeX and HTML Tidy are on the maintainer's machine) and stops on a NOTE for a release version; CI's R-devel and "as on CRAN" jobs fail on a NOTE (maintainer, 2026-12-22; rcmdcheck does not count the installed-size INFO). No package change.

2026-12-22, `dev/build-cran.R check` runs the checks done by hand for the resubmission (maintainer). (1) `check_manual_tools()` before the build: `pdflatex` and `makeindex` (PDFLATEX/MAKEINDEX, as `tools::texi2dvi()`), HTML Tidy >= 5 (`tools:::.find_tidy_cmd()`, honours R_TIDYCMD) and V8 (`tools:::.make_KaTeX_checker()`), the lookups of R CMD check; a missing one stops at once instead of a NOTE or WARNING after 13 minutes. (2) The tarball's md5 in the 'Built' line, to compare with the upload. (3) `rdevel_rd_contents()`: R-devel's `checkRdContents()` from its `tools/R/QC.R` (svn.r-project.org, else the GitHub mirror wch/r-source) on the unpacked tarball, `_R_CHECK_RD_CONTENTS_USAGE_` on and `_VALUE_` off as in R-devel's `--as-cran`; a NOTE stops a release version, a failed download only warns (CI's R-devel job still checks). Checked: `0c69b9f` gives CRAN's NOTE word for word, `9748609` nothing; a failed first URL falls back to the mirror (testing found the fallback broken, an error object passed to `as.integer()`; fixed); two failed URLs and a helper this R lacks stop with a clear message. End to end on `9748609` in a temporary folder: tools found, Rd check OK, R CMD check --as-cran with the manual 0/0/0 (14.4 min). R's untar warning 'skipping pax global extended headers' (the commit id `git archive` stores) is muffled. NEWS.md not changed: it is in the tarball submitted from `9748609`, which stays as it is (md5 b8e7d468...).

2026-12-22, Rule no. 1 review of `0c69b9f..dc260f4` (docs and tooling: the `\usage` sections, CI failing on a NOTE, the `dev/build-cran.R` checks; medium effort). One finding, fixed: `dev/build-cran.R` took only `.9000` as a development version, so a `.9001` build would have been stopped as a release by the "Version contains large components" NOTE; it now uses R's own rule (a component >= 1234 other than the year, `tools:::.check_package_CRAN_incoming()`; checked on 2.0.2, 2.0.2.9000, 2.0.2.9001, 2.0.10, 2026.12.22). Checked fine: the 16 `\method` usages and 6 defunct stubs match the code (R CMD check --as-cran with the manual 0/0/0 on `9748609`; CI's checks with NOT_CRAN=true green on it; the package files have not changed since); CI's R-devel and "as on CRAN" jobs ran with `error-on: "note"`, and check-r-package sets `_R_CHECK_CRAN_INCOMING_=false`, so a development version gets no version NOTE there (the incoming checks, URLs included, run only in `dev/build-cran.R`); of R-devel's QC.R functions that `checkRdContents()` reaches, only the two taken from R-devel differ from R 4.6.2 (helpers in other files not compared; CI's R-devel job stays the authority). Answered: a release version with an unavoidable NOTE (days since the last update) stops the script after the check, with the tarball kept in 'out'; a transient NOTE in CI (the time server unreachable) fails the job until re-run (maintainer's choice). `pkgdown::check_pkgdown()`: no problems.

2026-12-22, outside competitive assessment (predictmeans vs emmeans, 2026-12-20) checked against the code: `dev/review-competitive-2026-12-22.md` (what the paper gets wrong or leaves out, each claim checked, plan A-F). Probe `dev/check-gee-survey.R` (geepack, survey): `geeglm` and `svyglm` take the glm route (they inherit glm; `?pm_coef` lists geeglm under emmeans); means, robust SEs and df equal emmeans; but `weights = "proportional"` on a stratified `svyglm` averages with sample shares (596.33, 670.66 on apistrat), emmeans with population shares from the survey weights (600.74, 675.08): plan A0. No package file changed (CRAN checks 2.0.2).

2026-12-22, plan D1: draft article "predictmeans for emmeans users" in `dev/drafts/emmeans.Rmd` (call map; split plot, Poisson glm, Dunnett and polynomial contrasts, slopes, each computed by both packages: equal means, SEs, pairs (p to 5e-8), slopes; differences on purpose shown with numbers: empty cells, observed vs expected KR information (16.08144 vs 16.08186 in the balanced Oats; `KR-expected` equals emmeans), lme df (KR 25 vs containment 26), exact vs Taylor bias adjustment, precision weights). Two stale vignette sentences noted in the review note. No package file changed.

2026-12-22, A0 (the maintainer relaxed the rule: package changes on the cloud branch, no PR to `main` until CRAN answers): `pm_freq_w.svyglm()` (`R/Kmatrix.R`) counts the survey weights (the fit's prior weights, rescaled: same shares) for proportional/outer/cells/flat; `weights_by = "survey weights"`. Checked: all four schemes equal emmeans 2.0.4; `"cells"` equals `svyby()` domain means (593.7469, 676.5304); proportional equals the cell means averaged by hand with the population shares of stype. `lm` precision weights stay rows. survey added to Suggests; test `test-survey-weights.R`; related tests (categorical, kmatrix, kmatrix-combinations, semireg-cases) pass. NEWS gets the development heading now (version stays 2.0.2 until CRAN answers).

2026-12-22, A1: pairs of back-transformed means get `response`, `response.std.error`, `response.conf.*`, `response.adj.conf.*`: the difference of the means shown, delta method from the means' gradient J (d mu / d b) and the coefficients' covariance, D V D' by its diagonal (`pm_response_diff_cols()`, `R/tidy.R`; `pm_response_average()` now also returns J). Limits with the pairs' own critical values (pointwise, simultaneous); none with a permlist; NA for common-cell pairs; class probabilities keep `mean_type = "prob_diff"`. Checked against emmeans `regrid()` + `pairs()`: logistic glm (link and response averaging) to 1e-10, KR lmer log(y) (`KR-expected`) to 1e-10, Poisson glmer, sqrt lm to 1e-11; Taylor bias to 1e-7 (emmeans differentiates numerically; its `regrid()` drops the bias adjustment unless `bias.adjust = TRUE`). emmeans' regrid limits use the means' df (7.29 for Oats), predictmeans each pair's (45, as emmeans' model-scale pairs). `summary()` shows `response`; `pm_publish()` keeps the ratio (response block only for curves or without a ratio). Snapshot of the 52 calls: only the new columns (8 calls), all else identical at tolerance 0. Test `test-response-diff.R`.

2026-12-22, A2: `pm_equiv_kind()`/`pm_equiv_desc()` (`R/vcov.R`) name the test of the margins: c(-d, Inf) non-inferiority, c(-Inf, d) non-superiority, else equivalence (TOST); used by `pm_equiv_text()` (print, summary, publish line) and the `pm_publish()` column head and note. `print()` now also gives the line when comparisons are asked for (before: an unexplained p.equiv column). `pm_equiv_margins()` stops on c(-Inf, Inf). p-values unchanged: by hand (pt) to 1e-12 and emmeans `test(side = ">", delta = 5)` to 1e-10 for predictmeans and contrastmeans (`test-noninferiority.R`); the equivalence, print, knit-tables, bayes, plot-args and semireg-cases tests pass.

2026-12-22, A3: `contrast_family(by = )` marks each row's level (`attr(, "family")`, `attr(, "family_by")`); `contrastmeans()` passes it to `pm_families()` (t tests and permutation), so p.adj and adj.conf.* are within each level; Scheffe takes each family's rank (`pm_families(L = ctrmatrix)`). Settings `families` (by, n); print() and pm_publish() say "within each level of". Checked against emmeans `contrast(emmeans(fm, ~ nitro | Variety), "trt.vs.ctrl")` on Oats: holm, bonferroni, sidak, scheffe to 1e-8, mvt to 2e-3; permutation bonferroni = 3 x p (`test-contrast-families.R`); 45 related test files pass. Draft guide and contrasts vignette updated.

2026-12-22, B1: `weights` also takes the user's weights: `pm_weights_arg()` (scheme or class `pm_user_weights`), `pm_weights_label()` ("user"), `pm_user_cell_weights()` (named vector over one factor's levels, or data frame + `weight`; every combination with data needs a weight, 0 leaves it out; unnamed factors equal; scaled to 1) and `pm_user_weights_text()` (print and pm_publish line), all in `R/Kmatrix.R`; front ends call `pm_weights_arg()` instead of `match.arg()`. Checks: K by hand (1e-12), fitted-cell averages (1e-10), emmeans `emmeans(rg, "wool", weights = w)` means, SEs and contrast to 1e-10 (`test-user-weights.R`); snapshot of the 52 calls unchanged at tolerance 0; 19 related test files pass. `pm_equation(type = "by")` keeps the five schemes only.

2026-12-22, B2: `weights = "rows"` (G-computation) in `Kmatrix()`: the observed profiles of `cov_reduce = "average"` extended to all variables not in the term (other factors with the covariates, each distinct row with its frequency), so refgrid, estimability, `average = "response"` and the A1 pair columns come from the existing engine; no cell weights; rows counted once; random effects 0. Settings `cov_reduce = "rows"`, `weights_by = "each data row once"`; back-transformation note "Over the data rows"; covariate line "averaged over their observed values" (also for `cov_reduce = "average"`, which said "fixed at"). Checks (`test-rows-average.R`): K = column means of the counterfactual model matrix (1e-12), response means by hand (1e-10), marginaleffects `avg_predictions`/`avg_comparisons` means, SEs, differences (1e-8), emmeans 2.0.4 `ref_grid(counterfactuals =)` (1e-8), lmer KR and covariatemeans by hand; = "proportional" without covariates; snapshot of 52 calls unchanged; 25 related test files pass.

2026-12-22, B3: `pm_estimand()` (`R/tidy.R`) builds `settings$estimand` of `predictmeans()` from the settings: random effects (typical cluster, or averaged with bias_adjust; only when back-transformed, where the two differ), the factors averaged over and the weights scheme in words, `weights = "rows"`, and covariates not given (their cov_reduce). NULL when nothing is averaged over. Printed after "Confidence limits"; first note of `pm_publish()` (publish-views snapshot accepted: only the new line). Tests in `test-rows-average.R`.

2026-12-22, C2: `contrast_family(interaction = )` with `pm_interaction_coefs()` (`R/contrast_family.R`): row-wise products of one family's coefficients per factor (the Kronecker product on the grid, vectorised over the means); works with `by`; stops on a missing combination or the wrong number of families. Checked: a linear-by-pair contrast by hand (1e-10), emmeans `contrast(interaction = )` for (poly, pairwise), (trt.vs.ctrl, consec), (consec, eff): names, estimates, SEs (1e-10) (`test-interaction-contrasts.R`).

2026-12-22, C1: `contrastmeans(result)` and `pm_joint(result)` (`pm_contrastmeans_result()`, `pm_joint_result()`). The result keeps `attr(, "df_basis")` (`pm_df_basis()`, `R/df-basis.R`, made in `pm_tidy_parts()` after V, rows reordered with `atvar`): K, beta, the unadjusted Phi and the df pieces in coefficient space (KR: Phi_A with P and W; Satterthwaite: the `pm_satt` parts; inner-outer: the df of each coefficient, `pm_inference()$io`; else one df). Contrasts C of the means are L = C K through the model path's functions; the KR joint test was split into `pm_kr_ftest_parts()` (`R/kr.R`) and the Satterthwaite one into `pm_satt_ftest()` (`R/satterthwaite.R`, used by `pm_inference()`), and the t tests of `contrastmeans()` into `pm_contrast_t()`, the joint table into `pm_contrast_joint()`, so both paths share one code. The basis is kept only if it reproduces the result's df of a mean. Tests: `test-result-contrasts.R` (lm, glm, gam, lmer KR/S/containment, lme, gls, glmer; with `atvar`, by-families and slices; 1e-10 after `saveRDS()`). Snapshot of 52 calls: results identical (tolerance 0); printed output differs only by the B3 estimand line.

2026-12-22, D1: the emmeans guide moved from `dev/drafts/` to `vignettes/articles/emmeans.Rmd` (site menu "Upgrading"); call map gains interaction contrasts, families by group and `contrastmeans(result)`, with a knitted check against emmeans. `vignettes/response-scale.Rmd`: `bias_adjust = TRUE` is exact (quadrature), `"taylor"` is emmeans' value; `vignettes/sas.Rmd`: observed and expected KR nearly agree in balanced designs.

2026-12-22, D2-D4: overview article gains "Which call answers my question" (16 rows) and "Designed experiments" (all five designs of D3 already had worked examples; indexed, none added). Letters caution in `?predictmeans` (`group`) and `vignettes/predictmeans.Rmd` (forest of differences, `equivalence = 10`). Found while knitting it: `pm_pairs_plot()` with `atvar` labelled rows "0:Golden Rain - 0.2:Golden Rain" in panels side by side, unreadable; now rows are `pairs$contrast` and `pm_forest(ncol = 1)` stacks the panels. Test in `test-autoplot.R`.

2026-12-22, D5: `vignettes/articles/validation.Rmd` (menu "Checks against SAS and Genstat"). Reference rows checked against each test file's `test_that()` titles and tolerances; four first-draft claims did not hold and were corrected (letters: multcompView and the definition, not multcomp; R2: Piepho and Nakagawa's published values, not SAS; GLMM df: inner-outer is closest but liberal with 4 clusters, 7.7%; permutation: fails with rare binary events and wrong variance models, not "within range"; the bootstrap row was dropped for want of a summary). New cells of `dev/sim-df.R` (4 blocks, whole-plot variance 0.1 and 0), 1000 data sets each: see `dev/sim-df/README.md`.

2026-12-22, E1: `gee::gee` fits stopped ("incorrect number of dimensions": `model.frame()` of a gee fit is its settings list; then no `vcov` method). One helper `pm_model_frame()` (`R/refgrid.R`; a data frame with rows, else NULL) now used by `pm_recover_data()`, `pm_setup()` and `covariatemeans()`; `R/adapter-gee.R`: `pm_vcov.gee` = robust.variance, `pm_df_rule.gee` = z (geeglm, which inherits "gee", passes on to the glm route). `test-gee-survey.R` (geeglm gaussian/binomial, gee gaussian/binomial with a contrast, svyglm) against emmeans at 1e-8. geepack and gee in Suggests. Outside-check answers of `dev/review-competitive-2026-12-22.md` tested (section at its end): all five hold; the svyglm caveat (shares taken as known in the SEs) added to `?Kmatrix`.

2026-12-22, E2-E3: `dev/sim-cluster-df.R` (results in `dev/sim-cluster-df/results.md`). `pm_vcov_resolve()` stores `attr(V, "clusters")`; `pm_inference()` sets the df to G - 1 for vcov = ~ cluster unless `df_method = "residual"` (label "clusters - 1 (G clusters)"). New advice id `gee_few_clusters` (`pm_advice_gee_clusters()`, limit `gee_clusters = 40`), in `?advice`. Tests in `test-vcov.R` and `test-gee-survey.R`. Snapshot of the 52 calls unchanged. E3: no adapter (note in the review).

2026-12-22, F1: `pm_eff_size(x, sigma, edf, conf_level)` (`R/eff-size.R`): d = estimate / sigma, SE = sqrt((SE/sigma)^2 + d^2/(2 edf)) (emmeans' delta method), pointwise t limits with each difference's df; class `pm_eff_size` with print and tidy. Equals `emmeans::eff_size()` at 1e-10 for lm; for lmer the SEs agree and emmeans' df are those of the means (6.8) after its regrid, ours the differences' (45). `test-eff-size.R`.

2026-12-22, F2-F3: `dev/bench-emmeans.R` times whole calls against emmeans (means and all pairs with limits; same means checked): predictmeans 0.04-0.91 times emmeans' time in four workloads (an earlier run timed a different emmeans call for the 780 pairs: 0.19 s instead of 2.6 s) (`dev/bench-emmeans/results.md`). F3 (interactive interface) not in the package. Second outside review of 13d6ef1 tested (end of `dev/review-competitive-2026-12-22.md`): svyglm df warning fixed (`pm_model_df.svyglm()`), additive weighting invariance test, bias_adjust SE note; mean-space KR storage, survey row standardisation and response-scale margins proposed.

2026-12-22, Rule 1 review of 90f156e..bed8cc9 (15 findings; `497b020`, `4dd61d6`, `2070b36`, `f113c57`): response-scale pair limits from `pm_response_diff_cols()` with the response difference's df; `pm_vcov_sandwich()` only for lm/aov/glm/negbin and G from rows of weight > 0; rows weights by cases/trials/survey weights (`pm_freq_weights()`); `pm_estimand(ba =)` and `pm_given_covariates(given, cv)`; `pm_joint()` takes a numeric df (`pm_df_arg()`), `contrastmeans()` passes it; `pm_wald_quad()` checks the rank of L V L' (qr, tol 1e-8) first; `pm_refuse_other_result()` (`R/df-basis.R`); `pm_equiv_desc()` names the direction; KR/Satterthwaite pieces of the basis in mean space when m < p (`pm_kr_D()` in `R/kr.R`; the model path keeps its order of products, snapshot unchanged at tolerance 0 except the estimand line of `glm_cov`, which was wrong); `pm_model_df.svyglm()` stops on df <= 0. Validation article and survey SE wording corrected; precomputed vignettes rebuilt.

2026-12-22, survey margins and equivalence scales (`9cdfe95`, `dbaa459`, `0d26b62`): `pm_svy_margins()` / `pm_svy_augment()` (`R/survey-margins.R`) rebuild each mean's rows from the reference grid (checked: the fit's model matrix, the K rows, the fit's covariance from the influence functions or replicate refits), then one zero coefficient per mean with Cov(b, e) from `survey::svyrecvar()` of cbind(IF_b, H) (or `svrVar()` of replicate refits); `pm_estimate()` augments K and mp, `R/tidy.R` the response Jacobian; `contrastmeans()`/`pm_joint()` model paths go through `predictmeans()` for these fits. `pm_equiv_arg()` / `pm_equiv_margins()` (`R/vcov.R`) carry the scale and noun as attributes; ratio margins are logged, response margins tested in `R/tidy.R` on the response differences. Simulation `dev/sim-survey-margins.R`.

2026-12-22, Rule 1 review of `a88a49e..9bea3de` (12 findings, `d6bf0c7`, `4531be9`, `94de282`): `pm_svy_margins()` takes each mean's rows from `Kmatrix()$rows_basis` (basis + the variables each mean fixes, its fctnames row) instead of the refgrid, keeps only E (n x m) and Kw (and the rows for replicate designs), uses `model$replicates` when stored and `model$naive.cov`; the replicate weights are subset only when their rows differ from the fit's; failures return the reason (advice `survey_margins_fixed`); `survey_shares_fixed` for share weights; `pm_survey_text()`/`pm_survey_advice()` for contrastmeans()/pm_joint() results. `pm_bias_funs()` skips the second derivative at sigma^2 = 0. `pm_equiv_arg(trans_I =)`, `pm_semireg_equiv()`, `pm_equiv_shown()`, Bayesian ratio kinds through `pm_bayes_ratio_kind()`. Kmatrix's null space from the rows with positive prior weight.

2026-12-22, advice `rd_wald_few_events` (`pm_advice_rd_events()`, `R/advice.R`; limit `pm_advice_limits$rd_events = 10`): events and non-events per level of the term from the fit's response (cbind() counts, or proportions times prior weights; svyglm: the sample's own rows), triggered only by `equivalence_scale = "response"` on a binomial or quasibinomial fit. Basis: `dev/sim-rd-wald.R`, results in `dev/sim-rd-wald/results.md`.


2026-12-22, survey SEs for `weights = "proportional"`/`"cells"`, `covariatemeans()` and `pm_slopes()` (`R/survey-margins.R`: `M` rows per mean, `pm_svy_curves()`; `Kmatrix()$rows_basis$within`; `pm_svy_schemes`): influence function of the share-weighted mean; checked against the written-out formula and JK1 refits (`tests/testthat/test-gee-survey.R`). `pm_get_data()` reads `svyglm`'s `model$data` (pm_slopes() failed before). Advice `survey_shares_fixed` only for "outer"; printed line, settings and pm_publish note for curves and slopes.

2026-12-22, Rule 1 review of `94de282..e6abddd` (12 findings) fixed: survey engine on distinct rows with the indicator route (`R/survey-margins.R`; `rows_basis$values` under variable names), `pm_pos_weight_rows()` (reference values, reference row, pm_slopes `at`), `pm_recover_data()` reads svyglm `model$data`, factor(x) term names kept (`check.names = FALSE`, count tables), difference curves labelled (`pm_cov_difference(svy =)`), advice `survey_covariates_fixed`, fallback `fix`, `survey_shares_fixed` in contrastmeans/pm_joint, `rd_wald_few_events` per cell and counts only, `pm_model_df.lm()` silent; survey timings in `dev/benchmarks.R`.

2026-12-22, survey SEs for `weights = "outer"` (`pm_svy_units_outer()`, `R/survey-margins.R`; the distinct-row units now `pm_svy_units_rows()`): influence of each factor's shares through its level indicators; checked against refits and a hand jackknife (`test-gee-survey.R`); advice `survey_shares_fixed` retired.

- 2026-12-22: coverage of `weights = "outer"` survey means (`dev/sim-survey-outer.R`, 2000 cluster samples per row): 97.5% (10 clusters) and 94.6% (30) with the shares' error in the SEs, 85.6% and 80.1% with them fixed; results in `dev/sim-survey-margins/results-outer.md`.
- 2026-12-22: scam adapter (`R/adapter-scam.R`; means, curves, contrasts, slopes, joint tests = scam's `predict(se.fit = TRUE)` to 1e-10; unconstrained scam = gam at the same sp; other functions stop via `pm_means_only`, `R/foreign.R`) and sommer adapter (`R/adapter-sommer.R`; `mmes`/`mmer` single-trait gaussian; covariance from `predict(D = I)`, rank-dropped columns through `fixedRank$relation`; containment df from the random terms' factors via `pm_containment_core()`, = lmer's; advice `sommer_df`; sommer in Suggests; `test-sommer.R`). `pm_terms_with()` reads `pm_fixed_terms()`. `derivative.scam()` disagrees with differencing scam's own predictions, so slopes are checked by finite differences.
- 2026-12-22: scam coverage (`dev/sim-scam.R`): means 91.6-96.3%, slopes 74% next to a flat stretch (93-98% elsewhere); advice `scam_constraint` in `pm_slopes()` (`pm_advice_scam_constraint()`, `R/advice.R`), test in `test-unsupported-smooths.R`.
- 2026-12-22: Rule 1 review fixes (46e390e..29add44, 8 findings): span rule in `pm_containment_core()` (whole-plot df 44 -> 8 with plots labelled 1..12; lmer containment too); sommer design checked against the fit's `W` (contrasts), classed `pm_adapter_error` passed on by `Kmatrix()`; b and V once per fit (`pm_sommer_parts()`); outer survey cells counted before they are built; `?advice` row, article note, stop message; Gu test.
- 2026-12-23: own bases os, ztps, user get mgcv's sum-to-zero constraint outside semireg (`pm_sm_constraint()`, `R/semireg-smooth.R`; flag `pm_psp_state$semireg` set by `pm_sm_build()`): gam = semireg to 1e-7 (before 1.5e-4: the constant doubled the intercept, one unpenalised column too many in REML), gamm4 = semireg to 1e-10, gamm and brms fit (were errors / intercept twice); semireg unchanged (snapshot). Review `dev/review-splines-other-classes.md` (P1 of P1-P4); tests `test-own-bases.R`.
- 2026-12-23: P2, lvis/pspline2d outside semireg: constant's coefficient 0 (`pm_psp_constraint()`, `R/semireg-spatial.R`); `smooth2random.pm_pspline.smooth()` also gives mgcv's trans.D/trans.U/rind and the type 1 (nlme) form, default type 1 as mgcv's generic (semireg passes 2 and reads trans.A). gam = semireg REML to 1e-6 (lvis 1-D/2-D, pspline2d 1-D, semiconstrained 2-D), gamm4 = semireg, gamm within nlme's tolerance (as for mgcv's own bases). Found: semireg's default 2-D pspline2d fit stops at a local REML optimum (-57.066; gam, gamm4 and 30 starts of semireg's own deviance function give -56.958; pairs 1.5e-2, SEs up to 10%); not fixed, P5 in the review note.
- 2026-12-23: P5, semireg's local REML optimum: `pm_sr_restart()` (`R/semireg-engine.R`), gaussian lme4 engine; restart from the fit with zero variances set to 1 when some but not all variances are 0, keep the higher REML (by more than 1e-4), record in `semireg_info$restart`, advice `reml_restart`. 40 simulated pspline2d fields: 1 short (0.107 in log-likelihood), the restart reached the best of 20 random starts in it. Cost: 30 pspline2d fits 6.3 -> 11.9 s (restart runs when a variance is 0); CI's by-f benchmark unchanged. Snapshot unchanged. Not done: GLMMs and semireg_tmb().
- 2026-12-23: maintainer kept the REML restart for every fit with a variance at 0 ("Keep it for all"); decision line in CLAUDE.md.
- 2026-12-23: P3, advice `random_matrix` for a numeric matrix in a random term (lme, lmer, glmmTMB, sommer): `pm_matrix_random()` + `pm_advice_matrix_random()` (`R/advice.R`), note in predictmeans, caution in covariatemeans/pm_slopes; one-level carrier groups left out of `few_re_levels` (`R/fit-health.R`). Tests in test-own-bases.R and test-sommer.R.
- 2026-12-23: P4, article other-classes: section "predictmeans' spline bases in other classes" (route A `s()` in gam/gamm4/brms = semireg's model; route B Z in a random term: pairs right, means at 0, curves linear part; advice `random_matrix`). Means gam vs semireg on 3 pspline2d fields: 1e-6 to 1.6e-5.
- 2026-12-23: review `dev/review-semireg-vs-others.md` (semireg/semireg_tmb against gam, bam, gamm4, gamm, brms, sommer, scam, SpATS); simulation `dev/sim-semireg-vs-others/` (1000 split plots: same SEs from every fitter, coverage semireg 0.94-0.96 vs gam/gamm4 0.92-0.94 from residual df; timings n = 2,000-50,000). Smooth vignette: gam side by side, coverage table, section "semireg(), semireg_tmb() or another fitter?".
- 2026-12-23: Rule 1 review of `3f0d497..5e7e7ca` (13 findings), all fixed: pen.ind in the order of mgcv's coefficients (gamm4 SEs of pspline2d up to 1.4x gam's, brms s2rPred), unique type-2 names outside semireg (gamm4 with a factor by), no dense trans.U in semireg's build; a user basis is constrained when its unpenalised part holds the constant (`pm_user_has_constant()`); `pm_sr_refit_from_full()` (anova refits also from the full fit's theta, only when one deviance evaluation there is lower: LRT 0 for variances at 0; warm anova by-f 0.18 -> 0.22 s, 2-D field 0.92 -> 1.29 s); `random_matrix` only for one-level groups (random regression not flagged) and `few_re_levels` drops only those groups; `reml_restart` says ML for ML fits; docs: gamm and bam not recommended for many-variance bases, 2e-5; restart simulation in `dev/sim-semireg-restart.R` (lme4 alone short 1 of 40, semireg 0).
- 2026-12-23: outside-check answers on `dev/review-semireg-vs-others.md` tested: 1, 2, 4 hold; 3 showed our bam claim wrong with many groups (n 10,000, G 2,000: semireg 5 s, bam 325 s, discrete 67 s; `dev/sim-semireg-vs-others/timing-groups.R`); vignette and review note corrected.
- 2026-12-23: outside-check answers on `dev/review-splines-other-classes.md` tested, all six hold (gaussian sp moves with the duplicated constant, poisson not; gamm/gamm4 stop; brms constant in the span of Xs); `?semireg` says the REML restart is one more start, not a search.
- 2026-12-23: whole-package review, block 1 (input robustness). Method: differential runs against emmeans (SE and df pinned; 16 model types x 8 seeds, 18 formula variants x 3 seeds), invariance runs (contrast coding, row order, characters, reversed levels, shifted covariate) and about 80 hostile inputs over the front ends. Numbers agreed except for the documented differences. Fixed: `atvar` with character variables (`pm_var_levels()`), families with ": " in level names and the fixed covariate counted by `contrast_family()`, `pm_slopes(df_method = <number>)`. One reader each in `R/checks.R`: `pm_modelterm_arg()`, `pm_trans_arg()`, `pm_check_model()`, `pm_ctrmatrix_arg()` (matrix, vector, data frame, list, family name; used by contrastmeans and pm_joint for models and saved results). `pm_pairs_overall()`/`pm_pairs_atvar()` rewritten (112 lines less; no all-pairs label data frame; `f_loj_krc()` gone); 528 + 52 snapshot calls unchanged at tolerance 0, except the contrast names of `contrast_family(by = )` in models with a covariate. Tests: `test-argument-forms.R`.
- 2026-12-23: whole-package review, block 2 (structure, no change of results). `R/bayes.R` (2259 lines) split into `R/bayes-core.R`, `-fits`, `-means`, `-families`, `-checks`, `-survival`, `-curves`; `pm_bayes_wrap()` (248 lines) reads each package's fit in its own function (24 fits wrapped identically). `pm_tidy_parts()` (338 lines) is now `pm_tidy_means()`, `pm_tidy_response()`, `pm_tidy_vcov()`, `pm_tidy_pairs()`, `pm_tidy_settings()`. `R/misc.R` (910 lines, five topics) split into `R/letters.R`, `R/df-term.R`, `R/spline-bases.R` and the files the rest belongs to (checks, re-terms, varpar-exact, zero-inflation, fit-health, mymodelparm). Removed: about 150 lines of commented-out code, unused locals, `adiag()` (from magic; now `pm_block_diag()`), `f_loj_krc()`, `pm_anova_advice()`; `pm_eq_eval()` moved to the tests. 772 snapshot calls identical at tolerance 0; all 154 test files pass. Coverage before: 90.3%.
- 2026-12-23: whole-package review, block 3 (tests). Shared helpers in `helper-common.R` (`quiet()`, `ids_of()`, `oats_fac()`, `rep_data()`, `perm_all()`) and `helper-bayes.R` instead of 80 copies in 46 files (`q()` as a shared helper resolves to base R's `q()`: hence `quiet()`); `test-bayes.R` (42 tests, 200 s) split by topic. New: `test-variance-matrices.R` (Sigma of lme/gls = nlme's `getVarCov()` and `vcov()`, rows shuffled, varIdent, corAR1), `test-invariance.R` (5 classes x coding, row order, characters, level order, covariate units, response units), `test-variable-types.R`, every `plot()` method, the quadrature of 2- and 4-class categorical fits. The suite runs in parallel (`TESTTHAT_PARALLEL=TRUE TESTTHAT_CPUS=4`, slow files first by `Config/testthat/start-first`): 11 minutes on 4 cores instead of 25.
- 2026-12-23: found by testing the notes of `?predictmeans`: (1) silent wrong answer: characters and logicals in a call (`as.numeric(chr)`, `I(1 * lgl)`) were evaluated as factor codes; `pm_grid_basis()` (`R/Kmatrix.R`) gives them back the type they had in the fit; reference `predict()` over the grid (emmeans has the same error). (2) `df_method = "inner-outer"` stopped for lmer in `predictmeans()` (`match.arg()` of `pm_df_term()`); `pm_inference()` now takes the terms' df that come with it (= nlme's). (3) lme with `factor(x)` stopped ("undefined columns"). 500 combinations of class x df_method x front end run without an error and agree between front ends. Snapshot of 52 calls identical.
- 2026-12-23: whole-package review, block 4 (documentation). `?predictmeans` rewritten: arguments of one to five lines, sections "Pairwise comparisons", "Averaging over the other factors" (table), "Degrees of freedom" (table by model class, measured: 12 classes x 10 methods), "Models with strata or smooths", "Back-transformed means", "Class probabilities", "Zero inflation"; Value: means/pairs/settings first, 1.x tables after; two outdated notes (factor() in a formula, colons in level names) tested and removed. Kmatrix, pm_equation (by class), pm_draws (by function and family), permmodels, permlmer, semireg, semipred split into sections; the zero-inflation text is in one place; titles in Title Case, `\seealso` on every page. Checked by comparing all \code{} names, percentages and citations before and after: none lost. Articles `designed-experiment` (lme4::cake) and `plot-gallery`. Found while writing them: `pm_slopes()` had no overall slope (now `modelterm = NULL`, = `emtrends(~ 1)`; advice `slopes_averaged`), and the published means left out the equivalence result when `adj` was given.
- 2026-12-23: contrasts and joint tests of a saved result with `atvar` whose model has more coefficients than the term has means (blocks as fixed effects, covariates): the Kenward-Roger/Satterthwaite pieces were kept in the order of `modelterm` while the means are grouped by `atvar`: df up to 10 off and, for `pm_joint(result)`, F tests of the wrong means (p 0.13 for 0.011). In the branch since f113c57 (2026-12-22), never released. The basis is now made in the final order (`pm_tidy_parts()`), `pm_basis_order()` removed; test in `test-result-contrasts.R`.
- 2026-12-23: competitive assessment PDF, item 8 (and 1, 10, 13): contrasts on the response scale. `pm_default_trans()` (`R/back-transform.R`) is the one default back-transformation; `pm_response_diff_cols()` (`R/tidy.R`) takes the estimate and its gradient, so pairs, contrasts of a model (`pm_response_means()`) and of a result (`pm_result_response()`; the result keeps the derivatives, or for `average = "response"` the covariance and a df basis of its own, `pm_basis_response()`) share it. Checked: contrasts = pairs for 20 model classes by both routes (estimate, SE, df, limits; at most 3e-13), = emmeans `contrast(regrid())` for general, averaged and interaction contrasts. Bayesian: per draw, by hand. Found on the way and fixed: contrasts of a saved result of a completely separated fit gave NaN for contrasts not using the separated mean and p = 0 for those that do (now as from the model); `contrast_family()` of a multinomial result stopped with "level names are not unique" (now within each class); a contrast matrix as second argument of `contrastmeans(result, )` was printed in full in the error; the equivalence test of contrasts was missing from `print()` and `pm_publish()`. `R/publish-bayes.R`: `pm_publish()` and knitr output of Bayesian means, pairs, probabilities and contrasts.
- 2026-12-23: limits on the response scale (maintainer: "predictmeans must be statistically accurate and robust, not just match emmeans"). `R/response-limits.R`: differences and contrasts of back-transformed means (pairs, `contrastmeans()` of a model or a result, `covariatemeans(contr = )`, `semipred(contr = )`) get profile limits: the extremes of sum c_i h(x_i) over the means' confidence ellipse, by a monotone fixed-point search from several starts (`pm_limit_dist()`; checked against a brute-force search on 12,000 pairs and 300 contrasts of 4 means: never less than the best point found), instead of estimate +- t SE. `average = "response"` and `bias_adjust` means are put on the link scale by bisection (`pm_work_scale()`), so their limits stay in range. `p.equiv` with `equivalence_scale = "response"` inverts the same limits (`pm_response_tost()`). First version: limits recovered from those of the means (MOVER); replaced the same day, because profile limits missed less (worst side 3.9% against 7.1%) and agree with the model-scale test. Advice `rd_wald_few_events` and `dev/sim-rd-wald/` removed (never in `main`). Evidence `dev/sim-response-limits/`; tests `test-response-limits.R`; notes `dev/review-package-2026-12-23.md`. SEs unchanged. Simultaneous bands of curve differences on the response scale: critical value of the largest |t| of the response-scale differences (`pm_diff_resp()`), at least the model scale's; with the model scale's 1.96 the band of two parallel lines covered 90-91% (now 95-96%, `sim.R band`); curve differences get their own df (`response.df`, `response.Df`). `pm_publish()` shows the response-scale difference when the margins are on that scale. Snapshots (52 and 720 calls against 1f3963e): only response-scale limits differ. Time: 1770 Poisson pairs 0.35 -> 0.49 s, their equivalence test on the response scale 2.2 s.
- 2026-12-23: `pm_slopes()`, `covariatemeans()` and `semipred()` with `modelterm = "cyl"` for `factor(cyl)` name the
  column `cyl` again, as 2.0.2 (since 006c2e7 it was `factor(cyl)`; found when the article for emmeans users stopped).
  `pm_typed_vars()`, `pm_as_typed()` (`R/checks.R`); numbers and advice are the same for both spellings. All vignettes
  and articles knitted with errors stopping.
- 2026-12-23: Rule 1 review of `6580071..ffc92ea` (11 findings, all fixed). The limit search of the block above could stop
  on a flat part of the inverse link (probit or cloglog probabilities of 0 or 1 to double precision: slope exactly 0)
  or at a saddle (interaction contrast of an additive model): limits 0 to 0 and `p.equiv` = 0, a silent wrong answer; its
  "never less than the best point found" had been tried on logit cases with moderate SEs only. New search
  (`R/response-limits.R`), without derivatives for pairs: `pm_dist_two()` scans the whole ellipse of the two means (64
  to 2048 angles by the size of the region) and refines the best three local maxima by golden sections;
  `pm_dist_many()` (three or more means) starts from up to 280 directions, each climbing by small angles near its own
  maximum, follows the best six, then scans the circles through every axis. Against brute force: 1.12 million
  random pairs (7 inverse links, correlation up to 1, SEs up to 6) at most 0.12% short (sqrt, clipped at 0), and
  0 of 780 random contrasts of 3 or 4 means (additive, linear, full designs) more than 0.001% short. The correlation of
  the means is that of the model scale (a `trans` that turns had the wrong sign); means with `bias_adjust` keep their
  own m and SE with the adjusted inverse, as `covariatemeans()` had (before linearised: a contrast of one mean had other
  limits than the mean); `average = "response"` without limits on the working scale is NA with the message, not
  estimate +- t SE. The delta-method SE is NA where the slope is 0. Contrasts of two means take the pair's search
  (`contrastmeans(result, "pairwise")` with margins, 1225 pairs: 14.5 to 1.5 s).
  Class probabilities (`mean_type = "prob"`) get the response differences (estimate and SE equal `prob_diff`'s).
  `pm_modelterm_arg()` leaves a label with ":" inside (`factor(dose, levels = 1:3)`) alone; `predictmeans()` finds a
  factor used only inside a call in the data (`relevel(trt, ref = "b")`); `pm_ctrmatrix_arg()` stops on weights with some
  wrong or repeated names. The texts say when the limits agree with the model-scale test and when not.
- 2026-12-23: Rule 1 review of `ffc92ea..684aa02` (the rewritten limit search): 8 findings, all confirmed and fixed.
  (1) Contrasts of more than 8 means could have limits too short (cauchit, 10 groups, 99.63%: -0.486, true -0.524):
  the starts were 280 directions, which miss the few means that should move far. `pm_dist_many()` now starts from
  dynamic programming over the budget |z|^2 = 1 of the region (`pm_budget_starts()`, steps of 1/32; exact to the step
  for independent and equally correlated means, `pm_region_root()`), then climbs; each contrast is searched in the
  space of its own means. 2,470 problem sides of 3 to 50 means: 2 more than 0.1% short (arcsine, random correlations
  of mixed sign); 1,368 sides with new seeds: 0. `pm_dist_solve()` (`p.equiv`) follows the ray through the point found
  instead of false position (3.6 searches on average, before 7.3; same values to 4e-9): pairs and contrasts with
  margins of 48 models 97 s, before 173 s. Contrasts of 9 or more means are slower: the old search took only 16
  directions there (128 up to 8 means), which gave the short limits. Contrasts with the grand mean, logistic glm,
  seconds old -> new: 5 means 0.11 -> 0.04 (with margins 1.13 -> 0.19), 10 means 0.03 -> 0.06 (0.21 -> 0.37), 20 means
  0.06 -> 0.13 (0.57 -> 0.73), 50 means 0.36 -> 0.64 (3.5 -> 2.9); another model with 50 means 0.3 -> 1.6 (4.6 -> 9.0).
  (7) Pairs with a back-transformation that turns (`pm_turns()`: sin, Taylor
  adjustment) are searched inside the region too (43 of 250 pairs too short before, now 0). (5) A difference whose
  gradient is 0 (interaction contrast of equal means in an additive model) had df from rounding noise: other limits
  with other units of y. Now the smallest df of its means (`low_df` in `pm_response_diff_cols()`). (6) `average =
  "response"` means use the df of the average (`response.df`), as the same mean as a contrast did. (2) No note "not a
  term of the model" for factors that interact in a larger term or in `interaction(A, B)`. (4) `interaction()` with a
  combination without data and `cut()` stop saying what to write (`pm_grid_stop()`). (3) Texts: a third exception to
  "leaves out 0 exactly when significant" (a back-transformation that rises and falls);
  `dev/sim-response-limits/results.md` says for what the accuracy was checked. (8) `pm_work_limits()` (unused)
  deleted. Tests: contrasts of 10 means against brute force, `p.equiv` of several contrasts, turning inverses, df
  independent of the units, survey and `semipred()` limits, the notes and stops.
- 2026-12-23: CRAN accepted 2.0.2 (tarball built from `9748609`). DESCRIPTION 2.0.2.9000; the NEWS heading for the
  development version was there already.
- 2026-12-24, Rule 1 review of `684aa02..d9da4d2` (10 findings, no wrong number for ordinary fits). (1) `pm_grid_stop()`:
  a numeric variable inside `interaction()` is written `factor(dose)` in the advice (`A * dose` is another model). (2) It
  works on the calls of the terms, not their text (a column name with a space stopped it). (3) `pm_dist_many()`: limits
  that overflow (exp of more than 709) are NA for that row, before an error for the whole table. (4) `pm_basis.gam()`
  gives the same clear stop. (5) The smallest df (now of the means, their differences and the row itself) is used not only
  for a gradient of 0 but where the delta SE gives under a tenth of the width of the 95% limits: an effect of 0.01%
  changed the limits by up to 50%. (6) SEs above 20 on the link scale with q above 2.8: finer angles (`fine`), 0 of 234
  new sides short. (7) A contrast of zeros: no warning, no `response.df`. (8) `average-df.R`: the df of `average =
  "response"` means, 23,278 fits: their own df miss 2.7 and 2.5% a side, the link-scale mean's 2.0 and 2.0%: kept. Tests for 1 to 7.
- 2026-12-24, CI of the pull request (local R CMD check without the tests and without --as-cran had missed these): (1)
  `pm_sr_restart()` starts from the zero variances at 1 and at 0.1 (review note P5: from 1 alone rounding decided). (2)
  `contrast_family(interaction = )` with one factor left stopped in R 4.4 (`unique()` of a data frame without columns has
  0 rows there). (3) gamm4 and enhancer (tests) in Suggests. (4) Rd lines over 90/100 characters. (5) The test of a very
  large SE compares the distance searched, not the limit near 0.
- 2026-12-24, `covariatemeans()` (the maintainer's outside check, a dwreml fit): the empty-cell check bound `preddf` (rows
  of the fit) to the model frame or the user's `data` (all rows): stopped when they differ. Reproduced for every class
  with `data` holding NA responses and for `lme` without `data`; an `lmer` fit with an empty cell stopped on its NA df.
  Now `pm_cells_seen()` (`R/empty-cells.R`) reads the cells from `preddf` alone, once, before anything is computed, for
  Bayesian fits too. The proposed patch (three sources of data in order, `cbind()` when the rows agree) was not used:
  no other data are needed.
- 2026-12-24: messy-data test (maintainer: "Build the messy-data test now, before the merge"). `helper-messy.R`: the
  conformance classes and 18 more fits (na.exclude, subset, weights, log and two-column responses, zero inflation, bam,
  gaulss, scam, sommer), 21 functions, data of three kinds (`na`: missing responses, covariate, unused column; `level`:
  a level without responses; `cell`: an empty combination), with no `data`, with `data` and with `data` in another
  order; each result equal to that of the fit to the used rows (1e-4), or a stop listed in `pm_messy_stops`
  (`test-messy-na.R`, `-na2`, `-level`, `-cell`; `test-messy-refits.R`: the wrong numbers found on the way). Fixed:
  `pm_refit_same_rows()` (reduced and null models on the full fit's rows: `pm_vc_refit()`, `pm_boot_fit()`);
  `pm_refit(data = )` drops the call's `subset` (the data are the rows used; a subset by position took out others);
  `pm_unpad()` (na.exclude fits as na.omit ones, at the entrance `pm_unsupported_stop()`, which now returns the model);
  raw permutations of glm on the used rows; `build_RE_mats()` no longer drops rows with NA in unused columns; `n` of
  lme means, `pm_slopes()` default `at`, `pm_data(data = )` from the fit's rows; Type III map and equations without
  unused levels (lme, gls, polr); `pm_data()` of coxme (its model frame has no rows: it returned none); mmrm and
  stanreg name `droplevels()`. An interaction without a test in `pm_check()`
  says "not available" instead of OK. Snapshot of the 52 reference calls unchanged (tolerance 0).
- 2026-12-24: Rule 1 review of `d9da4d2..dbd6582` (9 findings, all confirmed and fixed). (1) Weights and offsets outside
  the data: `pm_refit_rows()` takes them from the model frame as columns `.pm_w`, `.pm_off` before rows are left out or
  permuted, `pm_call_data()` points the call to them (used by `pm_refit(data =)`, `pm_vc_refit_call()`, `CookD()`,
  `pm_perm_raw.lm()`, `pm_boot_fit.lme()`); `pm_vc_test()` warns when a reduced model cannot be fitted. (2) `CookD()` of
  lmer on `pm_model_rows()`; stops with the reason when every refit fails. (3) `pm_perm_raw.lme()` keeps the data in
  their order and puts the permuted response in `.pm_y`: a transformed response had p = 1 always (found while fixing). (4)
  `pm_perm_raw.lm()` on the fit's data, the model frame only when they are gone or changed. (5) `pm_lrt()`: a likelihood
  ratio below 1e-6 is 0. (6) `pm_used_rows()`: data that have the fit's rows are not subset again. (7)
  `pm_same_response()` for `permlmer()`/`pm_permglmm()`. (8) multinom with an empty level names `droplevels()`. (9) NEWS
  wording. Also found:
  `pm_vc_boot_parts_fit.pm_lm_reml()` without the offset; `pm_equation.glmmTMB` offset twice and `log(x)`
  (`pm_eq_frame()`); resampling stops name the first error (`pm_perm_catch()`). Messy test: 5 more fits (weights, log,
  weights/offset outside the data), a class that no longer fits the clean data is reported, equations compared as shown
  (CI on Ubuntu 4.4: numbers written to 15 digits differed in the last one).
- 2026-12-24: Rule 1 review of `dbd6582..63e8ee1` (8 findings, all confirmed; 1-3 were new wrong numbers of `63e8ee1`,
  one cause: each caller re-read the data its own way). One route for the data of a refit now: `pm_refit_data()`
  (`R/utils-refit.R`) takes the rows the fit used in its order (`pm_used_rows()`, also for `pm_model_rows()`), adds the
  fit's weights, offset and outside variables from the model frame, and compares every column with the model frame
  (`pm_check_refit_data(outside = TRUE)`); used by `CookD()`, `bootmodels()`, raw permutations of lm/glm,
  `pm_refit_same_rows()` (variance tests, null models: always, not only when the numbers of rows differ) and
  `pm_permglmm()`. The model frame is used when the data are gone or changed, if it holds every variable; else a stop.
  Character subsets that reorder rows; `predictmeans()` with repeated rows; `pm_same_response()` relative to the
  spread, not the mean. Tests against the rows given as data and permutations written out by hand (lm, lme).
- 2026-12-24: Rule 1 review of `63e8ee1..49bed1b` (10 findings, all confirmed). Three were new in `49bed1b`: `.`
  formulas took the added weights as predictors (silent), false "data have changed" stops with `poly()`, `scale()`,
  `ns()` and `cut()` when rows were left out, and with tibbles. The common cause of the last three rounds: refits read
  the data again and had to prove that they were those of the fit. Now they read nothing again: `pm_refit_data()`
  (`R/utils-refit.R`) gives the columns of the fit's own model frame (terms as computed: `.pm_v2_` is `log(x)`),
  `pm_call_data()` / `pm_frame_formula()` make the call's formulas use them (lm, glm: a terms object with `predvars`,
  so names stay; lme4, glmmTMB, mgcv: the names in the formula, put back by `pm_refit_names()`). Used by `CookD()`,
  `bootmodels()`, raw and Freedman-Lane permutations, `varcomp()` (tests and deviance functions), `permlmer()`, ML and
  REML refits (`pm_lmer_reml()`). lme and gls keep no model frame: `pm_get_data()` with its check, as before. Data are
  read only for variables that the fit does not hold (`CookD(group = )`: `pm_cookd_group()`) and for the reference
  grid; `pm_check_refit_data()` is stricter there (level order, a covariate made a factor, dates, names such as `my
  x`). `pm_used_rows()` works on row numbers (tibbles). Found on the way: Type III tests with `log(x)`
  (`pm_type3_map()` computed the terms again from the model frame), binomial proportions in raw permutations, `glm.nb`
  in raw permutations. Known and left: `permmodels()` of `gam` fits gives an empty ANOVA table (coefficients are
  right). References of the tests: the same model with each term as a plain variable; `CookD()` and `glm.nb` written
  out by hand.
- 2026-12-24: Rule 1 review of `49bed1b..478465f` (10 findings, all confirmed). New in `478465f`: other parts of the
  call still named the variables of the formula, not the columns of the model frame: `contrasts` (df 1.4 for 27, wrong
  `CookD()`), `ziformula = ~ .`, `knots`, `paraPen`, `priors`; names such as `C/N`; a formula given as text;
  `reorder()` with rows left out; `model = FALSE` with another response, weights or offset. Older: `lm(fs[[i]], d)` in
  a loop, NA in the group of `CookD()`, Type III tests of `factor(dose)` with empty cells.
  The fix: `pm_fit_call()` (`R/utils-refit.R`) makes the call of every refit from what the fit stored (formulas,
  family, contrasts), `pm_column_keys()` renames lists named by variables, and `pm_check_refit()` is a guard: a refit
  whose design is not that of the fit (KR and ML refits, `varcomp()` tests, working models), or that does not give the
  fit's coefficients on all its rows (`CookD()`, `bootmodels()`, raw permutations), stops. The three rounds before
  would each have been stopped by it.
  Found on the way: the Freedman-Lane tables of `glmer` and `glmmTMB` fits with `factor(dose)` showed the column names
  and their `permlist` was refused (new in `478465f`), and they used the default contrasts, not the fit's;
  `model.matrix()` of a gam uses `options("contrasts")` of the moment (`pm_gam_model_matrix()`); svyglm refits
  (`CookD()` was 0).
  Checked against the same models with plain variables and refits written out: `contrasts` (list, function, matrix,
  options), some 35 kinds of fit for false stops of the guard.
- 2026-12-24: Rule 1 review of `c16007e` (8 findings) and the older items left open, all fixed.
  Type III of Freedman-Lane permutations: the reduced model dropped the term's own columns, so with treatment contrasts
  a main effect was tested at the first level of the others (in 2.0.2 too); `pm_fl_type3()` takes the hypotheses of
  `pm_type3_map()`, reduced model X N with N the null space of L. gam: `pm_fl_design.gam()`, V = phi (W^-1 + B S^- B'),
  checked against the fit's estimates and SEs. Type III with aliased coefficients: `pm_type3_map_cells()` works on the
  design only (an `lm` of the factor terms on the cells with data, plain column names), covariates by
  `pm_type3_numeric()` on a full grid, estimability from the null space of the design. `(A | g)`: `|| ` replaced by the
  columns of Z (`pm_vc_columns()`). Refits: `pm_family_copy()` (mgcv families keep theta in an environment),
  `pm_lme_random()`, `pm_hidden_contrasts()` (contrasts lme4 and glmmTMB do not store, found by trying), `.pm_a_id`
  columns for arguments with a value per row, `pm_nlme_codings()`, `pm_check_nlme_refit()`. GEE and survey fits:
  `pm_gee_dispersion()`, `pm_sigma2()` (`sigma()` of a svyglm is a variance), `pm_anova_gee()`.
  New systematic check (`test-contrast-coding-1.R`, `-2.R`): every class and function gives the same results with
  treatment and sum-to-zero contrasts, read after `options(contrasts = )` has changed; it found the Type III, multinom,
  polr, lme/gls and aov errors above. A stop of both fits counts as a failure unless its message is a known one.
- 2026-12-24: Rule 1 review of `c16007e..e3fadd3`: 8 findings, all fixed.
  (1) Type III with an empty cell away from the reference levels: the columns of zeros got the scale 1e-300, so every
  hypothesis looked estimable and main effects had wrong numbers (new in this PR). Columns of zeros have scale 1; the
  null space (`pm_alias_null()`) and the estimable part of a hypothesis (`pm_estimable_part()`, relative tolerance)
  are one helper each for both routes. Test: each of the 9 cells empty in turn, three models, reference levels moved,
  two codings.
  (2) A logical variable was a covariate in Type III tests (also in 2.0.2): `pm_is_factor()` (`R/adapter.R`) is now the
  one definition of a factor in the tests, checks and advice. New systematic check `test-logical-factor.R`: every class
  and function gives the results of `factor(v)`. It also found: `predictmeans()` and the other means functions stopped
  for `gam`, `bam`, `scam` with a logical (`pm_logicals_back()`), `CookD()` of `gam` and `geeglm` with a logical in
  sum-to-zero contrasts stopped. `lme`, `gls` and `coxme` do not store the contrasts of a logical: when
  `options(contrasts = )` has changed they stop and say so.
  (3, 4) The refits of `lme` and `gls` fits in `permmodels()` and `bootmodels()` start from `pm_fit_call()` and
  `pm_check_nlme_refit()` (they evaluated `random = rs[[i]]` again); `contrasts` in the call is carried by the data.
  (5) `pm_terms_no_offset()` takes the offset out of the terms object itself, for the means and the Type III tests
  (`reformulate()` changed the order of the variables, so `B:A + A + B + offset(o)` stopped).
  Terms are now taken out in one place, `pm_terms_drop()` (`R/refgrid.R`), also for `strata()` and `frailty()`.
  (6) Names in backticks with empty cells. (7) `CookD()` of `geeglm(waves = )`: the waves stay with their rows.
  (8) F tests of GEE and survey fits are labelled F, Df.res, Pr(>F); wording of NEWS; MCMCglmm left out of the coding
  check, where it compared nothing. Snapshot of 52 calls unchanged at tolerance 0.
  Second systematic check, `test-model-forms.R`: the same model written in another way (character variables, `B:A + x + B
  + A`) gives the same results in every class. It found Cox models with `strata()` or `frailty()` that stopped because
  `drop.terms()` keeps the saved bases by position. The sweep also ran other reference levels: the only difference is
  the Satterthwaite df of tests with several df in `mmrm` fits (63.7 or 70.7, the same F), a property of the method
  (Fai and Cornelius; `?pm_joint`), and names in backticks in every class that can be fitted with them.
- 2026-12-24: CI on `e3fadd3` failed in two tests. (1) `sommer` fits do not store their contrasts and stop when
  `options(contrasts = )` has changed: listed in the coding check (`sommer` was not installed in the cloud session).
  (2) R-devel only: a Type III permutation p-value of an `lmer` fit was 0.475 with one coding and 0.500 with the other.
  A real bug: `lme4::refit()` starts at the variances of the fit, and nloptr's first step is the size of the start, so
  a variance that the machine's rounding left at 1e-9 instead of 0 ends the search at once (0.475 is the p-value with
  every refit held at 0). Measured: from 1e-10 to 1e-5, 12 to 15 of 40 refits with one variance and 21 to 25 of 25 with
  four parameters stopped short, by up to 2.5 and 5.1 units of log-likelihood; from exactly 0, 0 and 8. `pm_mer_refit()`
  now starts where the fit did (`pm_mer_start()`), and repeats the restarts of `semireg()` fits. All resampling of
  `lme4` fits goes through it. p-values of a regular design (Oats) unchanged; about 25% more time per refit.
- 2026-12-24: Rule 1 review of `e3fadd3..f8109f2` (7 findings, all fixed).
  (1) `pm_mer_refit()` of `glmer` fits, new in that range: `lme4::refit()` runs only the second stage of `glmer()`
  (Nelder-Mead); from relative SDs of 1 it stopped up to 17 units of log-likelihood short with random slopes, and from
  the fit's values (as before) up to 2.5. Both stages are now run: equal to `glmer()` itself (36 simulated responses of 3
  models), and faster than before with scaled covariates. What stays short is what
  `glmer()` leaves (0.6 with an unscaled covariate of 10 to 40; a bobyqa polish would gain it for the resamples only,
  not for the user's fit, so it is not done).
  (2) Random slopes of a logical after `options(contrasts = )` changed. Looking further: lme4 and glmmTMB use the argument
  `contrasts` for the fixed part only, so a *factor* in both parts had its random part refitted in the new coding
  (`varcomp()` SEs, raw permutations); `lme` fits do not store the coding of a logical, nor of a character variable in the
  random part only (`R2_model()` wrong, Kenward-Roger lost). `pm_hidden_contrasts()` now tries every factor left of a bar,
  the contrasts of the fixed part first; `pm_nlme_re_data()` finds the coding that gives the fitted values of each level;
  `bias_adjust` uses them. Checked: 5 kinds of fit x logical, factor, character x with and without the variable in the fixed
  part x 3 codings x 7 functions: equal to 1e-5, or the known stop for a logical in the fixed part of an `lme` fit.
  (3) `survmeans()` with logicals. (4) `pm_alias_null()` took `year + I(year^2)` for 2001 to 2004 as aliased (eigenvalues
  of X'X): now `qr()` with the tolerance of `lm()` and lme4. (5) The logical and model-form checks accept a stop of both fits
  only for listed messages, and classes that stop at empty cells are checked with unequal cells; `CookD()` of `gam` fits
  with aliased terms uses a generalised inverse (= the `lm` fit). (6) Wording (waves changed since the fit). (7) Test time
  0.37 s: no change.
- 2026-12-24: the timings job on `adb1dcc` failed (`permmodels()` of an `lmer` fit 1.51 times the time on `main`; limit 1.5):
  `pm_mer_refit()` leaves out lme4's derivatives at the optimum for `lmer` refits (same log-likelihood and `vcov()`,
  difference 0 in 40 refits): 1.32 to 1.15 times `main` here. `pm_refitter()` (`R/utils-refit.R`) builds the call of
  a refit once for all resampled data sets (`permmodels(method = "raw")` of lm/glm, `bootmodels()`): about 1.35 to 1.15 times `main`; same
  tables at tolerance 0.
- 2026-12-24: CI on `2c62c97`: `test-messy-refits.R` replaced the internal `pm_refit()` to make refits fail, which
  `permmodels(method = "raw")` no longer calls (`pm_refitter()`). The test now makes every refit fail for real (`start`
  changed since the fit); no package code changed.
- 2026-12-24: Rule 1 review of `f8109f2..71447e5`, 6 findings, all fixed. (1, 2) `pm_cookd_inverse()`: no rank from the
  eigenvalues of V. A gam with `rank < p` compares the estimable functions C'b (C = complement of the null space of the
  design and penalties, `pm_alias_null()`; several linear predictors by block), = `lm`/`glm` for GCV, REML, poisson,
  `bam`, a smooth, gaulss; other fits a scaled `solve()` (`pm_scaled_inverse()`), = the centred year to 1e-4; no finite
  SE or too collinear: a clear stop. (3) `pm_mer_inside()`: refits of `glmer` fits with cs()/ar1() terms at a bound (SD
  0, rho at -1/(p - 1)) start 0.001 inside it when the usual start stops (15 of 40 failures, now 0). (4)
  `pm_mer_refit(check = TRUE)` keeps the derivatives for `permlmer()`, which counts lme4's convergence warnings. (5)
  `pm_nlme_re_data()`:
  tolerance relative to the random part. (6) Tests: both messages of a double stop are read; "no covariates" only for
  `tmb_outside`.
- 2026-12-24: found while fixing (2), on `main` and CRAN too: `year + I(year^2)` in `lmer`/`semireg` fits gave KR SE 34
  for 0.39, df 0.004 for 4.83 (products of covariances: the error grows with the fourth power of the condition number).
  `pm_x_basis()` (`R/kr.R`): columns with a relative QR pivot below 1e-3 are replaced by their orthonormal basis in
  `pm_vcov_kr()`, `pm_lmer_varpar_exact()`, the numerical deviance (`pm_lmer_varpar()`), `pm_nlme_reml()` (KR,
  Satterthwaite, `se_ranef()`), and transformed back; the df pieces are attribute "D". Other fits keep the formulas and
  their numbers. Not changed: lme4's own estimates with such columns (0.5% off, it warns), glmmTMB (no finite SE, advice
  says to centre), mgcv.
- 2026-12-24: found with the CookD checks: `gam(y ~ A*B + s(g, bs = "re"), method = "REML")` with an empty cell gives sp
  6.11, the cell-factor form and `lmer` 4.97. mgcv counts the aliased coefficient when the scale is estimated (REML,
  P-REML, P-ML; not ML, GCV, NCV, fREML or a known scale). `CookD()` is right (equal at a fixed sp). New advice
  `gam_reml_aliased` (`pm_health_gam_reml()`, `R/fit-health.R`).
- 2026-12-24: Rule 1 review of `71447e5..a3543ec` (6 findings, no wrong number from the diff itself; all fixed). (1)
  `pm_sr_satt_ddf()` built its variances from the raw X (df 63 for 12): basis there too. (2) `pm_sr_uncond()`: the
  Jacobian of raw beta (poisson, day 196 to 205: SE 1.0 for 0.13); now in the basis (`devfun0(X)`). (3) NEWS claimed
  0.5% for all; wording corrected, new advice `collinear_covariate` for lme4 fits (`pm_health_collinear()`). (4)
  `pm_x_basis()` made a dense n x p QR for every fit (n = 20000, p = 300: 0.25 s to 2.4 s): the pivots from a Cholesky
  of the scaled X'X first (0.28 s). (5) `pm_containment_core()`: ranks in the scale of the columns, X through its
  basis. (6) `pm_vc_table()`: lower limit 0 when the chi-square quantile is below its df.
- 2026-12-24: CI (R-devel) failure on `a3543ec`, `test-model-forms.R`, tmb_nb Type III p 0.0784 and 0.0771 for the
  same model written in two ways. Cause: no overdispersion, log size 19; with the size fixed at any value from e^17 up
  both forms equal the poisson fit. glmmTMB inverts the joint Hessian, whose size entry is rounding noise.
  `pm_tmb_vcov_full()` (`R/adapter.R`) gives the covariance of the other parameters given a dispersion at its limit
  (`pm_tmb_disp_limit()`: nbinom1, nbinom2, truncated, betabinomial), used by the means, tests, `varcomp()` and
  overall means; the curves and random effects already conditioned on it.
- 2026-12-24: CI (R 4.4) failure on `1741be5`: my raw-year test of `semireg()` compared fits with their own estimates
  (df 6.81 and 6.66, limit 2%). At the same variance parameters raw and centred agree to 1e-6 (df) and 1e-5 (SE); the
  rest is lme4's optimiser. The tests of `lmer` and `semireg` now fix the variance parameters (`start`, `maxeval = 1`)
  and ask 1e-3. That test also showed that `pm_lmer_varpar()` evaluated the call's `start` and `control` again, which
  stopped for fits made inside a function: left out now.
- 2026-12-24: results independent of the units of the data (found while planning the dwreml adapter: the check of the
  observed information called Slate Hall's information "not positive definite" because sigma^2 is 4e4 and the
  correlations below 1). Information matrices of variance parameters are scaled to a unit diagonal before eigenvalues
  are compared (`pm_info_unit()`), one inverse for Satterthwaite, Kenward-Roger and `varcomp()` (`pm_vc_inv()`; before:
  1e-8 absolute for lmer, 5e-9 for nlme, `solve()`/`ginv()` at 1e-10 in `R/kr.R`). Variances are compared by their share
  of the variance of an observation, variance x mean square of the Z columns (`pm_re_ms()`, `pm_gam_ms()`): the zero
  bound of `varcomp()`, the boundary rule of Kenward-Roger, `se_ranef()`'s advice and `pm_singular()` (lme4's
  `isSingular()` calls a slope per minute singular). numDeriv gets each parameter in units of its size
  (`pm_num_hessian()`, `pm_num_jacobian()`, powers of 2, so elsewhere the same to the last bit). Steps of the
  derivative of a back-transformation are small against its distance to a pole or edge (`pm_fd_room()`). Legacy tables
  and LSDs get more decimals when an SE is below 0.001 (`pm_table_decimals()`). `varcomp()` is not rounded. Checked: 13
  fits, y x 1e6 and 1e-6, x x 1440 and 0.001, 15 results each: the same up to units (what is left is the optimiser of
  glmer, glmmTMB and gam); the 52 calls of `dev/snapshot-predictmeans.R` are the same to 1e-14 (the internal attribute
  "condi" is gone). Tests: `test-invariance.R` (fail on the build before).
- 2026-12-24: when is a variance zero? One rule, `pm_var_zero()` (`R/re-terms.R`): its share of an observation's variance
  is at most 1e-6 of the residual variance (no residual variance: of the largest). Before: 1e-6 of the largest
  (`varcomp()`), 1e-8 of the largest (`se_ranef()`, smooths), 1e-8 (`R/kr.R`). Found with a semireg fit whose optimiser
  stopped at 3e-8 instead of 0 (Kenward-Roger then fell back to the expected information), and then with animals of SD
  1500 beside a residual SD of 1: `varcomp()` gave residual 0. For lme and gls `pm_nlme_keep()` compared the norm of
  d Sigma / d theta with that of Sigma: from SD 100 on a real plot variance was left out (df 130, not 22; AR(1) and
  varIdent parameters with SE 0). Now the norm is that of Sigma^-1/2 G Sigma^-1/2; the parameters left out there are the
  zero variances of `varcomp()` (`out` of `pm_vc_delta()`). Checked against the exact ANOVA values (df 22, SE of the plot
  variance) for SD 3 to 5000, and lmer, glmmTMB, semireg, gls, lme with AR(1) and varIdent, aov, gam at SD 3, 100, 1500.
  Also relative now: the checks that data are those of the fit (`pm_check_nlme_data()`, `pm_check_refit_frame()`,
  coxme), equal designs by column (`pm_same_cols()`), constant covariates of the inner-outer df, equal slopes in
  `pm_slopes()`, the zero variances of `pm_sr_satt_ddf()`. The data check of an lme fit no longer warns "variable '...'
  is absent, its contrast will be ignored" for factors of the random part only (`pm_contrasts_in()`).
- 2026-12-24: adapter for `dwreml` fits (`R/adapter-dwreml.R`; plan and evidence `dev/review-dwreml.md`; the
  maintainer: "run all steps in the plan"). `pm_dw_eval()` runs dwreml once at given variance parameters; a random term
  with one level per row gives Sigma^-1 for any structure; means are GLS on R's own `model.matrix()`, checked by rank
  and regression sum of squares against dwreml's; first-order Kenward-Roger with the observed information (differences
  of dwreml's score) by `pm_kr_first_order()` (`R/satt-nlme.R`), now shared with `gls` / `lme`. Never `vcov(fit)`,
  `Cinv` or `CinvFull`. `df_method = "residual"` on request, with advice `dwreml_df`. Results of the last four fits
  kept (`pm_dw_entry()`). Unobserved factor levels are dropped and the user's `data =` is matched by the order of its
  complete rows, as dwreml keeps no row names (both found by the messy-data test, which now has the class). "Parameters
  not converged" is said only when the step left is over 2% of a standard error (dwreml flags steps of 0.003 SE, which
  move SEs by 3e-5). `pm_kr_ftest()` and `pm_nlme_df()` read `pm_coef()` / `pm_vcov()`. Tests: `test-dwreml.R` (a
  stored run where dwreml is not installed), `helper-sas.R` (the SAS AR(1) reference, shared with `test-sas-ar1.R`).
- 2026-12-24: Rule 1 review of `a3543ec..48448a8` (15 findings; 14 fixed, one a limit of lme4's optimiser, now said in
  NEWS). dwreml: sigma2 given by `dispersion =` counted once (`pm_dw_s2()`), `pm_contrasts.dwreml()`, offsets found by
  evaluating the call (`pm_dw_offset()`), the evaluation compared with the fit's variances and log-likelihood, `grp()`,
  a column `mv`, `poly()` with missing plots, advice `correlation_at_bound`, few levels (`pm_re_levels.dwreml()`); table in
  `dev/review-dwreml.md`. Every class: infinite Kenward-Roger and Satterthwaite df when a variance holds no estimated
  parameter (`pm_kr_ddf_formula()`, `pm_satt_ddf()`); `pm_singular()` by the rule of `pm_var_zero()`; `atvar` that is
  not character stops for a single factor too (`at = list(x = 1)` matched it and was ignored); `?advice` could not be opened
  (an escaped percent sign), `test-help-pages.R` now renders every page.
- 2026-12-24: Rule 1 review of the fixes (`48448a8..40c2069`): 11 findings, all fixed, and four more found while
  testing them (table in `dev/review-dwreml.md`). dwreml: a single missing plot (effect `mv`), variances at the soft
  bound `b` (`pm_dw_at_bound()`; left out of the information, not of the covariance: `pm_dw_W()`), the tolerance of
  `pm_dw_own()` set from the lag seen in 3,043 fits, loops over responses, terms made from all rows of the call's data
  (`pm_dw_terms()`, `pm_dw_source()`; the evaluations then run on that data with `subset`). `gls` and `lme`: a
  residual SD given in the control is not a parameter (`pm_nlme_keep()`, `pm_nlme_fixed_sigma()`: before, only dwreml
  had the infinite df the entry above gives to every class); nested groups of a `gls` correlation, which had stopped
  the Kenward-Roger df ("cannot xtfrm data frames") and left the residual df; the subject of its between-within df is
  the innermost group (`pm_bw_subject()`; permutations, `varcomp()` and equations were right: checked against one
  factor). `glmer` without a dispersion keeps lme4's tolerance for a singular fit; one rule for the joint
  Satterthwaite df (`pm_satt_joint_ddf()`); `semireg()` fits check `atvar` as the others; `test-help-pages.R` works on
  the installed package (it would have failed in CI: `NOT_CRAN` is true there, but was not in the R CMD check here).
  `dev/dwreml-probe/random-fits.R`: random data against `lmer`. Left: nlme multiplies the covariance of an ML `gls`
  fit by N/(N - p), also when sigma is given; and lme4's default optimiser stopped short of 0 in 3 of 845 random split
  plots (531 with a variance whose REML estimate is 0): the variance, 2e-6 to 1e-4 of the residual one, then counts as
  estimated and the df are too small (9 instead of 51, 10 instead of 15).
- 2026-12-24: a variance of an `lmer()` or `semireg()` fit that lme4's default optimiser left just above 0 (the item
  "left" above; the maintainer's decision). Measured in four designs (split plot, crossed, random slopes, 1,200 rows;
  2,378 fits against bobyqa at `rhoend = 1e-9`): 14 left between 1e-6 and 1e-4 of the residual variance, the criterion
  at 0 not higher in all 14 (one of them a local optimum) and higher for every variance truly above 0. (16 other
  correlated-slope fits were at another local optimum than bobyqa's: not this question.) `lme()`: 0 of 348 zero
  variances above 1e-6; `glmmTMB`: 0 of 395 (and containment df). Rule in one place, `pm_lmm_zero()` (`R/re-terms.R`):
  `pm_var_zero()`, then for shares up to 1e-3 the criterion at 0, as lme4's own `check.boundary()` does below SD 1e-5.
  `pm_re_zero()` (components: Kenward-Roger, `varcomp()`, `se_ranef()`, straight smooths) and `pm_theta_zero()` (SDs
  given the components before: `pm_singular()`, the df of `semipred()`). The deviance function comes from the fit
  (`pm_lmm_devfun()`, also behind `pm_sr_devfun()`), only when a variance is in that range: 0.09 s with 100,000 rows.
  Split-plot seeds 181, 593, 229: 15.3, 51.1, 56.0 df (tight fit 15.3, 51.1, 56.0; before 10.1, 9.1, 50.6).
  Simulation: `dev/sim-zero-variance/lmer-stops-short.R` (none missed, none wrongly taken as 0). Tests with an
  optimiser that stops where it is told (`test-singular-adjdfe.R`). Found on the way, not changed: terms with a
  structured covariance in `lmer()` (`cs()`, `ar1()`; lme4 >= 2.0) are treated as unstructured by Kenward-Roger:
  `ar1(0 + Days | Subject)` gives 17 df where `gls()` with `corAR1()` gives 66 to 75.
- 2026-12-24: structured terms of `lmer()`/`glmer()` (`diag()`, `cs()`, `ar1()`, with `hom =`; lme4 >= 2.0) were read
  as unstructured everywhere. New `R/mer-cov.R`: `pm_mer_cov()` (codes, places of the parameters), `pm_mer_par()`
  (lme4's parameters: relative SDs, then the correlation; not theta), `pm_mer_deriv()` (first and second derivatives
  of each term's covariance), `pm_mer_known()` (variance at 0; correlation at its bound, by the same rule of 1e-3 of
  the residual variance and the criterion at the bound), `pm_mer_varcorr()` (lme4's `VarCorr()` is NA when an SD is
  0), `pm_mer_nested()`. Kenward-Roger: E matrices from the structure, + (tr(P G_rs) - y'P G_rs P y)/2 in the observed
  information, first-order (the rule of `gls` and dwreml). Satterthwaite and `varcomp()`: derivatives over lme4's
  parameters and sigma, a correlation measured from its nearer bound; the deviance function is made from the fit,
  never by refitting the call. `varcomp(test = TRUE)`: reduced models `diag(hom = TRUE)` / `diag()`; a term with one
  variance is tested as one variance (also glmmTMB's `homdiag()`, now one row `g.var`). `permlmer()`: V of the null
  model from its own terms; nesting by the covariances a term can give. `pm_equation()`: the term's own structure.
  Checks: `diag` = `(x || g)`, `diag(hom)` = `(1 | g:f)`, `cs(hom)` = `(1 | g) + (1 | g:f)`, `ar1` =
  `gls(corExp(nugget = TRUE))` to 1e-7 for estimates, SEs and df (KR, Satterthwaite) and for `varcomp()`; `ar1` and
  `cs` = dwreml to 1e-4; 540 random fits (one SD or one each, weights, a second term, correlations -0.4 to 1): the
  information by formula and by numerical derivatives agree to 1e-5. Tests: `test-mer-cov.R`. `semireg()` still
  refuses these terms (`semireg_tmb()` has them). Found on the way: `lmerControl(autoscale = TRUE)` (below).
- 2026-12-24: a correlation of +-1 in an unstructured term of `lmer()`/`semireg()`. The derivatives by the
  (co)variances are not 0 at that bound, so the observed information was often not positive definite (20% of the
  singular fits of `(x | id)`, 12 groups) and the Kenward-Roger df nonsense in the rest (tenth percentile 1.7 where
  Satterthwaite has 17; minimum 0.005). `pm_mer_singular()` (`R/mer-cov.R`): the term's parameters are the
  (co)variances M of its directions, G = B M B'; those between directions without variance are known 0, with the
  second derivatives of the rank-r matrices in the observed information; which directions have no variance is asked by
  the rule for variances (`pm_lmm_zero()`, eigenvalues on the scale of an observation). `pm_satt_parts()` uses the
  same parameters for REML fits. With one variance at 0 lme4's factor has a
  parameter too many, so Satterthwaite df and `varcomp()` SEs were off (11.8 df instead of 12.6); `pm_mer_varpar()`
  makes the factor again without it. Checks: 550 singular fits with 2 and 3 components against lmerTest (1e-4; its df
  are off with a variance at 0, where predictmeans equals `(0 + x | id)` to 1e-6), 139 against `lme()` (its optimum
  differs a little: median ratio 0.998). Type I error of the 5% t tests in 570 null data sets: 3 to 7%, as
  Satterthwaite. `glmer()`: lme4 2.1 stores no Hessian for singular fits, and `varcomp()` then took its deviance
  function as one of theta alone (it is of theta and beta): SE 0.218 instead of 0.076. Tests: `test-mer-cov.R`.
- 2026-12-24: lme4 fits on rescaled columns (`autoscale = TRUE`, `check.scaleX = "...rescale"`). `getME(, "X")` is the
  scaled X, `fixef()`/`vcov()` are converted back by lme4 except with one covariate or after a dropped column, so
  Kenward-Roger mixed two units. One conversion at the entry of every front end, `pm_mer_unscale()`
  (`R/utils-refit.R`, called by `pm_unpad()`): the fit with X, coefficients, decomposition, REML criterion and
  (`glmer()`) the Hessian of the optimiser in the original units; refits come back through it too (`pm_refit()`,
  `pm_check_refit()`), response refits run on the user's scale first (`pm_mer_refit()`: `lme4::refit()` of a `glmer()`
  fit with a covariate of size 1500 fails unscaled), deviance functions and `semireg()` leave the rescaling out
  (`pm_mer_plain_control()`). Checks: 5 `lmer()` models and 2 `glmer()` models in 20 functions against the plain fit,
  1e-4 or better; `glmer()` SEs equal those of the fit with the covariate in small units to 1e-7. Tests:
  `test-mer-rescaled.R`.
- 2026-12-24: `anova()` Type III with an aliased covariate and no factor term (also `~ 0 + x`): `pm_type3_map_cells()`
  had no row for its one cell. Test in `test-anova-empty.R`.
- 2026-12-24: `lmer()` fits that stopped short of their optimum (the maintainer: "Add the lmer warning"). Two causes:
  at a correlation of +-1 a diagonal element of lme4's factor is 0 and the elements below it have a sign the search
  cannot change; and BOBYQA (nlopt) takes its first step from the distance to the bound and works in the units of the
  covariate, so a slope for `x` in units of 1000 stopped up to 29 short in the deviance, mostly not singular.
  `pm_lmm_short()` (`R/re-terms.R`): a first-order test in the space of covariance matrices (`pm_cov_descent()`: the
  derivative by G + t w w' has no negative eigenvalue at an optimum) and the Newton gain per parameter
  (`pm_par_gain()`), then `nlminb()` in unit-free parameters (`pm_lmm_search_on()`), only for terms that can stop
  short (`pm_us_hard()`). Advice `optimum_not_reached` in every front end (`pm_fit_health()`), `varcomp()`,
  `se_ranef()`, `R2_model()`, with the start for `update()`; about 5 ms. `semireg()` fits with a random slope had the
  same fault (26 of 119, up to 29): the engine and `pm_mer_refit()` use the same search (`pm_sr_search_again()`), now
  0 of 229. `lme4::refit()` takes an optimiser by name only (`nlminbwrap` keeps a point next to a bound).
  `dev/sim-lmer-optimum.R`, `test-optimum.R`; the 52 snapshot calls unchanged.
- 2026-12-24: found by R CMD check of `ef451ef`: `pm_sr_uncond()` moved the theta of a GLMM `semireg()` fit a little at
  each call (since `cee7cfa`, never in `main`): `getME(fit, "theta")` read after the derivatives is the last point
  evaluated, because lme4 shares that memory. It now restores a copy; a test checks that no function moves a fit. The
  NOTE on `of_theta` in `pm_lmm_devfun()` is gone (`pm_devfun_par()`).
- 2026-12-25: Rule 1 review of `40c2069..418e693`: 6 findings, all fixed.
  (1) The `update()` call of `optimum_not_reached` failed for `cs()` and `ar1()` terms: a trial step of lme4's
  optimiser to a correlation at its bound leaves NaN coefficients, with any optimiser (49 to 118 of 680 short fits;
  the log-likelihood looks right, so a check of that alone misses it). The start is now 1e-4 inside the bounds, with
  5 digits, and the call only evaluates it (`pm_nlminb_control(stay = TRUE)`: `nlminbwrap`, `iter.max = 0`). Fits by
  another optimiser get `nlminbwrap` too: `bobyqa` leaves a start at the optimum and stopped short again (20 of 614).
  The user's other `lmerControl()` settings are kept, also from a variable (`control = my`: 74 of 74 calls right).
  780 calls run as printed: all right to 0.0013.
  (2) A saddle point just off a correlation of 1 was missed because the first-order test ran only for terms at the
  bound; it now runs for every term (`pm_cov_descent()`; 10-17% more evaluations). One `semireg()` fit of 138 had
  depended on the units of `x`; 211 data sets in three units now agree to 0.007 in the deviance, SEs to 0.08%.
  (3), (4) `heritability()`, `permmodels()`, `bootmodels()`, `permlmer()` (new `print.pm_permlmer()`) and `pm_check()`
  (row "Optimum") report it too; NEWS and `?advice` name the functions instead of "every function".
  (5) A fit without residual variation has no finite optimum: nothing is suggested (`pm_no_residual()`).
  (6) A vector in the formula's environment (`ns(x, knots = KN)`) is a constant in `pm_recover_data()` when it is not
  one value per row and its terms still have one row per data row; it was a missing variable, also in `main`. `gam()`
  stops with what to do. `pm_check()` prints lme4's convergence message without its links. Tests: `test-optimum.R`,
  `test-refit-data.R`.
- 2026-12-25: Rule 1 review of `418e693..9e94946` (the fixes of the review before): 7 findings, all right, all fixed.
  (1) A vector or a constant of the formula (`B` in `cut(x, B)`, `TH` in `pmax(x - TH, 0)`) changed after the fit gave
  the means of another model: `pm_check_refit_data(constants =)` computes the term again and stops, naming it.
  (2) `(x | id)` with x far from 0 (years, dates): `semireg()` and the advice of `lmer()` fits stopped over 100
  log-likelihood units short. The search runs in an orthonormal basis of each term's columns (`pm_term_base()`,
  `pm_par_basis()`) and of X (`pm_lmm_search_devfun()`): 24 of 24 fits equal those of the centred covariate, SEs too.
  (3) `pm_no_residual()` called fits with a small residual variance unbounded; now only when the criterion still falls
  with the random effects three times larger. (4) The printed start gets the digits it needs (3 to 15, by the
  criterion). (5) `permlmer()` names its models by argument (`match.call()`), not by position. (6) A fit with an
  optimiser given as a function is reported too. (7) `gam()` without a covariate in `data` is asked for the data.
  Not fixed (older, in `main` too): `coxph()`, `survreg()`, `multinom()` and fits with `model = FALSE` keep no data;
  when their data changed after the fit, the means are of the changed data without a word. A trial check (fitted
  values computed again) found every case but stopped 4 right calls of 116 (`survreg()` with `cluster()`), so it was
  not kept.
- 2026-12-25: `varcomp()` for dwreml fits (`R/varcomp-dwreml.R`, class method in `R/varcomp.R`; `pm_means_also` in
  `R/foreign.R` lists what works beyond the means). The structure of each term is read from `G.param` and `R.param`;
  variances are given on their own scale (times sigma^2 when dwreml estimated it); `us`, `chol`, `ante`, `rr` as the
  variances and covariances they imply; SEs and limits by `pm_vc_delta()` from `pm_dw_varpar_vcov()` (one cache with
  the Kenward-Roger df). Checks: 88 values of the stored SAS runs (COVTEST CL), the REML likelihood by hand (AR1 x AR1
  with nugget, two sites by `dsum`, `rr` + `diag`, `us` x AR1), `gls`, `us` = `chol` = `ante` = `corgh`, dwreml's own
  average-information SEs in 19 fits. dwreml's `summary()` is wrong for a random `chol()` (elements times sigma^2).
  Advice: `correlation_at_bound` speaks of SEs and limits in `varcomp()`, not of df, and leaves out the weights of
  `hm()`; `variance_at_zero` suggests `test = TRUE` only where there is a test. Test helpers `dw_*()` moved to
  `helper-dwreml.R`.
- 2026-12-25: `se_ranef()` and `heritability()` for dwreml fits (`pm_ranef_cov.dwreml()`, `R/ranef-dwreml.R`;
  `pm_dw_h2()`, `R/heritability-dwreml.R`). Henderson's equations of (beta, u) come from the evaluation the means
  already use (`pm_dw_omega()`), on R's X: no new evaluation. Rows per level of the term; `rr()` as loadings x scores;
  a variance at its bound gives effects and SEs of 0. Heritability of related genotypes (`vm()`) by G and C of the
  genotypes with data; the BLUE variances from C^-1 - G^-1; delta-method SEs of every form but the simulated one.
  Checks: `lmer` (1e-6), the stored SAS Std Err Pred, by hand for `us`, `chol`, `rr` + `diag`, `vm` with untested
  lines and AR1 x AR1 with missing plots, dwreml's own effects and SEs in 400 random fits
  (`dev/dwreml-probe/random-fits.R`), `lme` for a stored run (`_data/dwreml-ranef.rds`), published heritabilities. The
  random fits showed a wrong stop: with `rr() + diag()` the fit's stored effects of a variance at its bound can be a
  step behind; they are now left out of the check.
- 2026-12-25: `R2_model()` for dwreml fits, both methods (`pm_r2_parts.dwreml()`, `R/r2-classes.R`). Z, G and R of any
  structure are read from the equations of the means by `pm_dw_split()` (`R/ranef-dwreml.R`, now also behind the G of
  `heritability()`); traces by blocks of columns. A random term of `units` counts as residual (advice
  `r2_plot_error`); the singular-fit advice does not speak of it. One model written with the field trend as residual
  or as a random term has the same fixed share but another Total (20% and 83% in an example): advice
  `r2_correlated_residuals`. One helper `pm_r2_nakagawa()` for the three places that built that result. Checks: `lmer`
  (also 316 random fits), `lme` and `gls` with AR(1), `lme` with a variance per age, the formulas written out for
  `us`, `chol`, `rr` + `diag`, `vm` and AR1 x AR1 + `units`; `lme` for the stored run. Test helpers `re_*()` that
  several files use moved to `helper-dwreml.R`.
- 2026-12-25: `anova()` and `df_term()` for dwreml fits (`R/anova-dwreml.R`), types I, II, III, any df method. The Type
  II/III hypotheses of every class now come from one helper, `pm_anova_hyps()` (the two loops of `pm_anova_wald()`
  gone); data, design matrix and fixed terms of a fit from `pm_design_data()`, `pm_design_X()`, `pm_fixed_terms()`.
  Checks: `lmer` (F 2e-7, df 2e-6 over 60 tables), dwreml's own Wald statistics, `gls` with AR(1). Fixed on the way:
  `anova(lmer, type = "I", type1_basis = "fitted", ddf = "Satterthwaite")` took its df from the eigenvectors of an
  identity matrix, that is from rounding.
- 2026-12-25: `residplot()`, `pm_check()` and `residvariogram()` for dwreml fits (`R/diag-dwreml.R`). Normalized
  residuals in the order of the data (the convention of `gls`/`lme`) from the equations of the means, sparse; a random
  `units` term is part of the residual. Tests of normality of random effects only among independent effects of one
  variance. Checks: `lmer`, `gls`, `lme`, dense matrices by hand for AR1 x AR1 with a nugget and missing plots. Fixed on
  the way, every class: `pm_check()` stopped for a factor with many numeric levels (`poly()` of degree 24) and for more
  than 5000 random effects; `residplot()` counted fitted values that differ by rounding as different ones and drew a
  loess through 4 means. 486 stored results of 26 fits of other classes are unchanged but for rounding (1e-15).
  `dev/dwreml-probe/random-fits.R` now also compares `anova()` and the residuals.
- 2026-12-25: `pm_fa()` (`R/fa-dwreml.R`): factor analytic summary of `rr(Site, k):Geno` with its specific variances
  in dwreml fits (loadings on principal axes, variance explained, genetic correlations, OP and RMSD, total effects by
  site with prediction-error SEs, `predict = TRUE` for predicted values), with `print()`, `tidy()`, `pm_publish()`,
  `knit_print()` and four plots (`R/autoplot-fa.R`: biplot, variance explained, stability, performance; labels placed
  at drawing time, so `pm_figure()` sizes work without ggrepel). Checks: dense matrices by hand (1e-6), `se_ranef()`
  over 277 random fits (1e-14). Simulated coverage of the 95% limits 87 to 95%, because the loadings are taken as
  known: said in the output (`dev/dwreml-probe/sim-fa.R`). `pm_dw_mme()` split so that variances of combinations need
  no whole inverse (`pm_dw_mme_var()`).
- 2026-12-25: the SEs of `pm_fa()` allow for the estimated variance parameters, loadings and their rotation included:
  prediction-error variance + 2 x the variance the estimated parameters add (Kackar and Harville 1984; Prasad and Rao
  1990; the first-order Kenward-Roger rule), t limits with Satterthwaite df (new column `df`), `vcov_adjust = FALSE` for
  the former SEs. `pm_dw_mse()` and `pm_dw_mme_diff()` (`R/ranef-dwreml.R`): derivatives of the fit's own mixed model
  equations, once per fit. Checked against numerical derivatives of dense matrices and of the REML likelihood (SEs 1e-3,
  df 5e-3). Coverage of the 95% limits over 241 simulated trials of 5 designs 94 to 96%, before 85 to 93%
  (`dev/dwreml-probe/sim-fa.R`). Advice `fa_se_unadjusted` when the correction cannot be computed. `se_ranef()` is
  unchanged (SAS's Std Err Pred).
- 2026-12-25: `pm_equation()` for `dwreml` fits (`R/equation-dwreml.R`, hooks in `R/equation.R`, nodes for bold
  matrices and direct products in `R/equation-views.R`): random terms and residuals of any structure of `varcomp()` as
  direct products of one matrix per factor, with a sentence on each matrix; `at()` terms merged, sections of `dsum()`
  indexed, `str()` of intercepts and slopes as lmer's. Equations and numbers equal lmer's for the same models;
  estimates equal `varcomp()` (1e-8); the fitted equation equals X b (1e-10) for 10 structures
  (`test-equation-dwreml.R`). `pol()`, `lin()`, `own()` and other models stop, naming the model.
- 2026-12-25: `se_ranef(vcov_adjust = TRUE)` for `dwreml` fits (`pm_dw_ranef_se()`, `R/ranef-dwreml.R`): SEs,
  Satterthwaite df and t limits of the effects and of the predicted values that allow for the estimated variance
  parameters, by the rule of `pm_fa()` (`pm_dw_mse()`); other classes and `type = "conditional"` stop with a message.
  The default is unchanged. Checked against a closed form (balanced one-way), dense matrices with numDeriv, and
  `pm_fa()`. Coverage of 95% limits 95 to 98.5% in 9 one-way designs (known parameters 87 to 94%) and 95.2% in small
  AR(1) x AR(1) trials (91.0%) (`dev/dwreml-probe/sim-ranef.R`). Advice `fa_se_unadjusted` is now
  `blup_se_unadjusted`, for both functions.
- 2026-12-25: several responses in `dwreml` fits: `cbind()` and `as.multivariate` stop inside dwreml 1.0.95; the
  stacked model (`us(trait)` for the genotypes and the errors of a plot) works in every function and equals the closed
  form of a balanced design (`manova()` mean squares and products: (co)variances 1e-4, SEs 1e-5, df 1e-3, BLUPs 1e-4).
  The message of a `cbind()` fit gives the stacked call.
- 2026-12-25: several responses in one fit (the maintainer's request; `R/multi-response.R`, `test-multi-response.R`,
  rules and checks in `dev/review-vglm.md`, part B5): `lm()`/`aov()` with `cbind()` and `vglm()` fits whose means are
  linear predictors, with one or several responses, through a carrier `pm_mvfit` in every means front end, and `dwreml`
  fits of responses stacked as `trait` by the same rule (`pm_response_factor()`), so `"Geno"` is no longer averaged over
  the traits there; the
  responses are a factor `trait`, terms are taken by response, never averaged over. Exact t and F within a response and
  for one combination of the responses, Satterthwaite df otherwise, Hotelling's T^2 for one contrast over responses.
  Summaries, plot scales and forest panels by response. Advice `across_responses` and `vglm_normal`. The model frame of
  a vglm fit is now read without VGAM attached (`pm_vglm_frame()`).
  Plots of `dwreml` fits name the response (they said "response").
- 2026-12-25: `varcomp()` of `dwreml` fits with a residual structure that has its own variances in each group,
  `dsum(~ id(Subject):corv(Age) | Sex)` (also `ar1v`, `ar1h`, `us`, `ante`, ...): variances and correlations by group
  instead of dwreml's raw parameters and a residual variance of 1 (which the rule for a zero variance also read); =
  `gls()` of each group, SEs and limits included. `pm_equation()` of such a fit gives the matrix the index of the group.
- 2026-12-25: article "Variance structures with dwreml" (`vignettes/articles/variance-structures.Rmd.orig`, knitted by
  `dev/precompute-vignettes.R variance-structures`, about a minute; needs dwreml and agridat; an error now stops the
  script). Found while writing: dwreml's default start for Slate Hall with blocks, `units` and AR1 x AR1 stops at a
  REML log-likelihood of -676.07, below the smaller model's -671.93, and `update()` stays there; starting values give
  -670.42.
  Fixed on the way: `str()` of a `se_ranef()` result stopped (it reads `as.list()`, the 1.x list): `str.pm_ranef()`.
- 2026-12-25: Rule 1 review of `9e94946..ae1b8f5` (dwreml, second part; several responses): 10 findings, all fixed.
  (1) `VGAM::rrvglm()` fits (class vglm too) gave SEs up to 6 times too large: they stop (`pm_vglm_stop()`), and any
  vglm covariance whose rows are not exactly the coefficients is refused. (2) Lost advice of `lm(cbind())` fits:
  `family()` of the carrier gave a function as its link (`lk$link` matched `linkinv`), so the fit-health check stopped
  silently; aliased terms are named without the response, and curves and slopes read the stacked data (extrapolation).
  (3) `se_ranef(predict = TRUE)` and `pm_fa(predict = TRUE)` of effects common to stacked responses averaged the
  responses: NA with a message (`pm_ranef_one_response()`). (4) `R2_model()` of stacked responses stops. (5)
  Back-transformed means are "the median of each response", and `bias_adjust` is no longer recommended where it stops.
  (6) `r$LSD` and the SED table are NA for several responses (`pm_mv_no_pool()`; by response in the attribute "Within
  levels of atvar"); wide tables give SE, SED and LSD by response in the notes. (7) Help and messages: no other
  function takes vglm fits. (8) `pm_slopes(scale = "response")` works for vglm fits with a mean (= glm). (9)
  `heritability()` counted a residual covariance among the variances (`pm_dw_resvars()`). (10) Wording of NEWS and the
  article; the variogram simulation is now `dev/dwreml-probe/sim-variogram.R`. Also: ":" in a response's name becomes
  "."; responses inside `log(cbind(...))` keep the names the user wrote.
- 2026-12-25: means that the model sets equal (a constraint such as `binormal(eq.mean = TRUE)`, or hand-made
  contrasts; any class): the pair had p = NaN and one of the two means lost its letter, and `adj = "mvt"` stopped. Now
  `pm_same_by_model()` (`R/predictmeans-stages.R`): estimate and SE 0, no test (NA), in no family, one letter, with
  advice `pairs_equal_by_model`; `contrastmeans()` likewise. The 52 reference calls and the dwreml means are unchanged
  (tolerance 0 and 1e-12).
- 2026-12-25: `pm_publish()` and the knit view of `heritability()`, `R2_model()` and the R2 of Bayesian fits
  (`R/publish-shares.R`; the maintainer: "Add both tables"), any class. The table of heritability names each form with
  its definition, gives SE and limits only for the forms that have them (and by which method: delta or bootstrap), the
  variances and the advice; R2 is in percent, as printed. What the numbers are is worded once for `print()` and the
  table (`pm_h2_kind()`, `pm_h2_variances()`, `pm_r2_title()`, `pm_bayes_r2_title()`; the printed output is
  unchanged). Shares have no units, so an estimate or limit near 0 takes no more decimals than the others; an SE does.
  The articles `variance-structures` and `bayesian` were rebuilt: they show the tables.
- 2026-12-25: last check before the pull request. Timings against `main` (`dev/benchmarks-ci.R`): none clearly slower.
  The four articles that now show the new tables render. README, the main vignette and the agent skill name `dwreml`,
  `scam`, `sommer` and several responses (the skill still said that scam fits stop; `design.md` has two new sections).
- 2026-12-25: `se_ranef()`: `vcov_adjust = TRUE` is the default for REML fits of `lmer`, `lme`, gaussian `semireg()`
  and `dwreml` (the maintainer: "Make it the default"). New `R/ranef-mse.R`: the rule in one place, `pm_mse_rule()`
  (also `pm_dw_mse()`: `pm_fa()` and `dwreml` numbers are unchanged), when it applies (`pm_ranef_known()`), and the
  derivatives for `lmer` and `lme` in closed form (dC = B dG B' + A dR A'; `pm_ranef_moves_mer()`,
  `pm_ranef_moves_lme()`), with the covariance of the variance parameters of Kenward-Roger (`pm_vcov_kr()`,
  `pm_vcov_kr_nlme()`), so a variance at zero is left out as for the means. Checks: numerical derivatives of dense
  matrices for `lmer` with weights, an offset, slopes and a crossed term, and `lme` with slopes, AR(1) and `varIdent`
  (1e-8); the balanced one-way design in closed form; `lme` = `lmer` = `dwreml` for the split plot. Coverage of the
  95% limits in 8 cases (`dev/sim-ranef/`): 95 to 98%, against 82 to 94%. The added variance is taken at the observed
  data, as for `dwreml`; its expected value (SAS's `DDFM=KR` by its manual) covers as well but less for extreme
  effects; `dev/sas/se-ranef-kr.sas` is for a run by the maintainer. ML fits keep the plug-in SEs with the advice
  `blup_se_unadjusted`; GLMMs and `glmmTMB` keep them, and the header says "variance parameters taken as known". Found
  on the way and fixed: `se_ranef(vcov_adjust = TRUE)` of a `dwreml` fit stopped for `rand_term =` or `predict = TRUE`
  with several terms (a column `df` too short); `pm_vcov_kr()` used dense q x q matrices for nested terms with many
  levels: sparse since (`pm_kr_woodbury()`, above 200 columns; 1500 subjects 0.03 s, before 29 s; equal to 1e-9, below
  200 columns bit by bit).
- 2026-12-25: the maintainer ran `dev/sas/se-ranef-kr.sas`: SAS's SEs and df of the 23 BLUPs with `DDFM=KR` equal the
  derivatives and the covariance of the variance components behind `se_ranef()` to 1.3e-6 (new test in
  `test-se-ranef.R`). SAS takes the expected value of the added variance and df = 2 var^2/Var(var); in simulated
  trials its limits were 28 to 51% wider with 4 or 6 blocks (coverage 98 to 99.5%) and covered the largest of 30
  genotypes in 92.6%, `se_ranef()` in 96.4% (`dev/sim-ranef/results.md`): the rule stays.
- 2026-12-25: Rule 1 review of ae1b8f5..bca57f8, seven findings, all fixed. (1) Wrong numbers: `pm_same_by_model()`
  compared a pair with the largest SE of the whole table, so with several responses in very different units (cfu 1e9,
  a concentration 0.02) real differences of the small one were set to 0 without a test; now each pair or contrast is
  compared with the SEs of its own means. (2) The help and NEWS say that fits with a variance at zero are not in the
  coverage. (3) A correlation at its bound gets the advice `correlation_at_bound` from `se_ranef()` (`dwreml` and
  `lmer`). (4) A message when Kenward-Roger needs dense matrices for more than 1000 random effects. (5) `pm_publish()`
  of `se_ranef(predict = TRUE)` gives the df of both sets of limits. (6) Gaussian `glmmTMB` fits get the advice
  `blup_se_unadjusted`. (7) Weights of 0 in an `lmer` fit are named as the reason. Also: `se_ranef(predict = TRUE)` of
  a `semireg()` fit gives NA for the spline coefficients of its smooths.
- 2026-12-25: `test-optimum.R` on PR #98's CI (macOS, R-devel, R release): how far `lmer()` stops short depends on the
  platform, so the corrected heritability is compared with the model in units of 1; without residual variation `lmer()`
  itself can stop, so that check runs at given parameters. It then showed a fault of the search (`pm_lmm_search_on()`):
  where the likelihood has no finite optimum it kept a point from its way there and suggested it (up to 23 of 25 data
  sets from fixed starts; none from `lmer()`'s own fits here). Now the parameters stay as they were (0 of 320), and the
  search goes on from three times the SDs while that is better, so a residual SD 1e-3 of the random ones is still
  found. Ordinary fits: the same results (`dev/sim-lmer-optimum.R`, same seeds, old and new code: 48 of 48 found).
- 2026-12-25: `test-se-ranef.R` on PR #98's CI (R 4.4): `nlme`'s optimiser gave up on a quadratic in years near 2000;
  the test uses years near 200 and `optim`, still with nearly collinear columns. No package code changed.
- 2026-12-25: `test-back-transform.R` on PR #98's CI (R-devel): an SE of an `nbinom2` fit differed from emmeans by 5e-6.
  The data were Poisson counts, so the dispersion was at its limit, where glmmTMB's `vcov()` holds rounding error that
  `pm_tmb_vcov_full()` leaves out; the test now fits overdispersed counts. No package code changed.
- 2026-12-29: contrasts and joint tests of `semireg()` / `semireg_tmb()` fits (gap 1 of the review of 2026-12-29; both
  functions stopped). One new file, `R/semireg-basis.R`: `pm_sr_basis()` holds the rule of SEs and df of the means and
  of any combination of them (Kenward-Roger when the smooths cancel, Satterthwaite with the smoothing parameters held,
  inner-outer, the user's df) in the space of the means; `predictmeans()` pairs, `contrastmeans()` and `pm_joint()` read
  it, from the fit or a saved result (`attr(x, "df_basis")`, `type = "semireg"`). `pm_sr_satt_ddf()` and the glmmTMB
  version share one derivative step (`pm_sr_satt_grad()`), which also gives the matrices (`pm_sr_satt_parts()`).
  `pm_basis_contrasts()` and `pm_basis_joint()` (`R/df-basis.R`) are the one entry for contrasts of any result.
  Checks: contrasts = pairs to 1e-8; a common smooth = `lmer` (Kenward-Roger t and F) to 1e-6; estimate and conditional
  SE = `gam()` to 1e-3; F with 1 df = t^2; snapshot of the semireg family the same to 1e-8 (19 calls). Size
  (`dev/sim-semireg-contrasts/`): 4.5-5.4% with 4 blocks, 5.7-6.6% with 6 (SE 0.7); `gam()` 8.8 and 8.0%.
- 2026-12-29: found on the way: pairs of `semireg()` means over empty cells compared unlike cells although the warning
  said common cells (since 2.0). `pm_srm_common()` now gives their rows by the rule of every other class
  (`R/empty-cells.R`), with column `over` and the advice `empty_cells`; the same estimate, SE and df as `lmer` with a
  common smooth. The basis is then in the space of the coefficients. `semipred(contr = )` was right already; both build
  the rows with `pm_sr_grid_rows()`.
- 2026-12-29: `semipred(contr = )` takes several contrasts of the curves (gap 2): a family of `contrast_family()`, or
  weights (`pm_ctrmatrix_arg()`); two levels as before. `pm_sp_contr()` reads the argument, `pm_sp_contrasts()` stacks
  the rows of all contrasts, `pm_sim_crit(by = )` simulates once: the joint maximum gives the band and `p.adj`, the
  maximum within a contrast its `p.value` (the draws of the two-curve call, so the same p-value). Pairs go through
  `pm_diff_table()`, other contrasts on the response scale through `pm_dist_contrasts()` (limits checked by brute
  force). Empty cells: `pm_sp_common_cells()` takes the contrast matrix. `settings$contr_weights` marks a result with
  several contrasts. Speed: `pm_chisq_ratio()` (chi-square quantiles of more than 64 df by interpolation in 1/sqrt(df),
  error below 1e-9) and `pm_max_pt()` (t probabilities only where the maximum can be; exact): 7.5 s -> 2.8 s for the
  band of a split plot. Found on the way: `semipred()`/`covariatemeans()` lost their class and advice when the plot
  could not be drawn (`pm_curve_add_plot()`). Size of the test that four curves are equal in split plots
  (`dev/sim-semipred-contrasts/`): 4.6% (4 blocks), 4.0% (8), 1.4% (Poisson, 6 blocks: conservative); without the
  adjustment for pairs 17, 16 and 7%.
- 2026-12-29: response-scale differences of GLMM means (inner-outer df) had the df of a mean (457 for treatments of
  whole clusters with 27 on the model scale), so their limits were too short and could leave out 0 where the test was
  not significant: the gradient of h(a) - h(b) uses the intercept, and `pm_io_row_df()` took it for a mean. They now
  take the df of the same contrast on the model scale (its stratum), in `predictmeans()`, `contrastmeans()` (fit and
  result), `covariatemeans(contr = )` and `semipred(contr = )`. Not the smallest df of the gradient's coefficients: that
  depends on the coding of the factors. Kenward-Roger and Satterthwaite df were right. Since the profile limits of
  2026-12-23, not released (`test-response-diff.R`).
- 2026-12-29: advice `smooths_left_out` (the maintainer's question: `contrastmeans(fit, ...)` against
  `contrastmeans(fit$semer, ...)`). `pm_sr_semer_smooths()` (`R/semireg-engine.R`) keeps with `fit$semer`, as attribute
  `semireg_smooths`, its smooth blocks and which variables have curves of their own; `pm_advice_semer()` (`R/advice.R`)
  gives a caution when the differences, curves or slopes asked for leave out something the fit estimated, a note for
  means under a common smooth (differences right), nothing for contrasts and tests there, for random curves
  (`(s(x) | g)`) and for smooths with variance 0. Also from the result of `predictmeans(fit$semer)`. Smooth blocks are
  no longer named as random factors with few levels (`few_re_levels`) by `varcomp()`, `se_ranef()`, `pm_check()` and
  the front ends on `fit$semer`: `pm_check_re_levels()` leaves them out (`test-semireg-semer.R`).
- 2026-12-29: advice `gam_residual_df` (gap 3): `gam`, `bam`, `scam` fits with `s(., bs = "re")` or `"fs"` keep the
  residual df, and the advice says when they are too many. `R/gam-random-df.R` computes the Satterthwaite df of every
  mean and comparison from the fit's own pieces (`Vp`, penalties, smoothing parameters) with the expected REML
  information: equal to lmer's `KR-expected` df (`test-gam-random-df.R`), within 2% of `semireg()`'s with a smooth
  besides, and valid for GCV fits. Given when a 5% test on the df used rejects over 6%: a caution for comparisons, a
  note when only the limits of single means rest on the random effects. Simulation `dev/sim-gam-random-df/`: 4 blocks
  9.5-10% rejected on the residual df (the advice says 9.1-9.7%), 4.4-5.7% on the df it gives. `gamm()$gam` and
  `gamm4()$gam` do not show their random effects: no advice (HANDOVER, known problems). `pm_semer_advice_from()` is
  now `pm_result_cautions()`.
- 2026-12-29: gap 3, second step (the maintainer: "Make them the default"): Satterthwaite df are the default of `gam`,
  `bam` and `scam` fits with random-effect smooths, in every front end (`pm_df_rule.gam()`, `pm_gam_satt_parts()`,
  `R/gam-random-df.R`), t tests also for Poisson and binomial fits. The variances of the random-effect smooths and the
  scale count as estimated, the smoothing parameters of ordinary smooths are held (the rule of `semireg()`, whose df
  they now equal to 0.1%; with all of them free a point where a smoothing variance dominates can get 2 df). Fits that
  cannot be written so (`paraPen`, `gamm()$gam`) keep the residual df, with a message. Joint tests, curves
  by treatment, random slopes, counts and binary data simulated (`dev/sim-gam-random-df/sim-default.R`).
- 2026-12-29: gap 4: `predictmeans()` of semireg fits with `weights`, `average = "response"`, response-scale differences
  in the pairs (and in contrasts of a result), `equivalence_scale = "response"` and `mean_type = "overall"`. One code
  with the other classes: `pm_average_cols()`, `pm_partial_warning()` (`R/response-scale.R`), `pm_zi_overall()` with the
  smooths' coefficients, `pm_zi_health()`, `pm_zi_means_message()` (`R/zero-inflation.R`), `pm_ratio_kind()`; semireg's
  part is `pm_srm_response()`, `pm_srm_overall()` (`R/semireg-means.R`), the df of a gradient `pm_sr_means_df()`
  (`R/semireg-basis.R`). Pairs of semireg fits of `log(y)` now have the ratio columns (they were only there with a log
  link). Checked against `lmer()` (a smooth with variance 0: 1e-3 or better, all weights, bias-adjusted or not), `gam()`
  with the same basis and `semipred()` (`test-semireg-weights.R`).
- 2026-12-29: gap 3, `pm_joint()` and `contrastmeans()` of a result whose df are all infinite (a Poisson gam with every
  random-effect variance at 0) said that it kept no df basis: the check of the basis computed Inf - Inf
  (`pm_df_basis()`). Found by seed 5 of `sim-default.R`.
- 2026-12-29: gap 5: glmmTMB's own `s()` smooths are recognised by `pm_tmb_smooths()` (`R/foreign.R`): one stop for
  means, `df_term()`, `pm_equation()` and `permlmer()` with the `semireg_tmb()` call to run, their name instead of
  glmmTMB's `dummy`, one row per smooth in `R2_glmm()`. `bs = "ad"` and `"sz"` stop in `pm_sm_parse()`: their
  penalties overlap, so they are no independent random-effect blocks (`test-smooth-unsupported.R`).
- 2026-12-29: gap 6: pairs of semireg curves at one time in split plots with 3, 4 and 6 blocks: 4.2-5.8% rejected at 5%
  (1050-1098 sets each, `dev/sim-semireg-few-blocks/`), as the exact test (3.5-5.4%). The 8-9% of the review was a small
  run: nothing to correct, no advice.
- 2026-12-29: gap 7: `R/semireg-resample.R`. `permmodels()`, `bootmodels()`, `CookD()` take semireg fits: the front end
  passes `fit$semer` with the fit attached (`pm_semer_for_refits()`), and every refit goes through `pm_sr_refit()` (new
  arguments `y`, `X`, `null`, `rows`, `REML`, `resvar`), which keeps the smooths' designs. `pm_semer_refit_stop()` stops
  `fit$semer` alone: a refit from its formula took the placeholder factor for the smooth (residual SD 0.73, not 0.39),
  without a word, in `CookD()`, `bootmodels()` and `permlmer()`. lme4's `simulate()` was wrong twice (lme4 2.1): it
  rebuilds Z from the formula (so for `fit$semer`), and ignores the prior weights of an lmer fit; `pm_simulate()` now
  decides for `bootmodels()`, `residvariogram()`, `heritability()` and `pm_check()`, `pm_mer_simulate()` draws from the
  fit's own Z, Lambda and weights, `pm_draw_y()` the observations (also the bootstrap of `varcomp()`). Unweighted fits:
  lme4's draws, the same numbers. `simulate.semireg()` holds the curves (`smooths = "estimated"`) or draws new ones;
  means and covariances checked against theory. `pm_glmm_devfun()`: `varcomp()` of glmer-type fits with a variance at 0.
  Size of the tests: `dev/sim-semireg-resample/`.
- 2026-12-29: `pm_equation()`: random terms over the levels of a factor in lme4 and glmmTMB fits, written with dwreml's
  matrices (`pm_eq_factor_random()`, `R/equation-adapters.R`): us, diag, homdiag, cs, homcs, ar1, hetar1, toep, homtoep
  (`test-equation-structures.R`). `ou`, `exp`, `gau`, `mat`, `rr` still stop.
- 2026-12-29: Rule 1 review of `bca57f8..09fd1705`: 8 findings, all fixed with tests. (1) `pm_sr_refit()` of binomial
  fits counted the trials twice (lme4, `cbind()`: 6 became 36) or not at all (glmmTMB, `k/n` with weights: 6 became
  1), so `anova()`'s and `varcomp()`'s tests of the smooths were wrong (LRT 2704 and 0, right 43.7; also in 2.0.2);
  the trials are now stored once (`refit$weights`). Found on the way: glmmTMB's `simulate()` gives counts for a
  response of proportions, counted twice by a refit: `pm_simulate()` turns them back (`bootmodels()` of plain glmmTMB
  fits too). (2) `permmodels()` of generalized `semireg()` and of `semireg_tmb()` fits took an `offset()` of the formula
  out twice. (3) gam families whose scale is a parameter (`scat`, `gaulss`, `betar`): df at most the residual ones
  (`max_df`); without the limit a 5% test rejected 7.2% (scat) and 13.3% (gaulss), now 4.8% and 6.7%. (4)
  `simulate.semireg()` draws random curves `(s(x) | g)` anew. (5) A mean with SE 0 had NaN df. (6) A given `sp` counts
  as estimated (fewer df, on the safe side). (7) `pm_joint(by = )` lists the levels in their order over empty cells. (8)
  `pm_gam_satt_dv()` uses only the columns a row needs: `covariatemeans()` with 3000 values and 400 levels 4.7 -> 2.2 s.
- 2026-12-29: checks before the PR: the same model written in several ways (`cbind()` or proportions with trials;
  offset in the formula or as an argument) through every front end, and the state of the fit and data after each call.
  Two bugs: (1) `pm_glmm_devfun()` gave lme4 the fit's own offset vector, which lme4 overwrites: after `varcomp()` of
  a semireg GLMM with a variance at 0 and `offset =`, `permmodels()` gave F = 1e-4 for 7.5 (only on this branch, never
  released); it now gets a copy. (2) `pm_qresid()` of `glmmTMB` proportions ignored the trials (also in 2.0.2); it now
  reads successes and trials from the fit's TMB data. Both are kept as `test-fit-unchanged.R`. Timings against `main`:
  no call slower.
- 2026-12-29: first CI run of PR 99. (1) Identity permutation p = 0.5 for 1 (Ubuntu, R 4.4): the observed statistic
  and that of a refit to the same data differ by up to 1.2e-4 of it, and rounding to 6 digits then took up to 14% of
  equal statistics as smaller (`lmer`, 60 split plots; `lme` 3%, `semireg` 1-2%). `pm_perm_snap()` (`R/perm-engine.R`)
  sets refitted statistics within 1e-3 (or 1e-5 near 0) of the observed one to it, for `permmodels()` of mixed models
  (both methods) and their pairs and contrasts: 0 of 2460. The reference permutation results (`dev/snapshot-perm.R`)
  are identical at tolerance 0. Tried first: the observed statistic from a refit too; it left 1-3% and did nothing for
  `method = "raw"`. (2) Tests only: ASCII text of equations in a UTF-8 locale (`eq_ascii()`), `adj = "mvt"` without
  mvtnorm, a tolerance of 1e-4 for the optimum of `gam()` on Windows. Suites run here in the C locale do not show (2):
  run them with `LC_ALL=en_US.UTF-8`.
- 2026-12-29: macOS, PR 99: `test-gam-random-df.R` expected 9 df of a `bs = "fs"` fit and got 9.91. The fit differs,
  not the df: mgcv gives the level and the slope of the curves a variance each, along eigenvectors of two equal
  eigenvalues, so the split (and with it the REML and the df) depends on the row order and the machine (same data,
  rows shuffled: REML 105.71 or 104.70, 9.0 or 11.7 df). The df equal those computed from scratch (dense V, expected
  information) for each fit; the test now checks that, in three row orders.
- 2026-12-29: CI (Ubuntu, R 4.4), PR 99: `test-semipred-contrasts.R:27`, `p.adj < 0.05` and the simultaneous band
  disagreed at one point. `pm_sim_padj()` took the share of the 10000 simulated maxima at least as large as the
  statistic, `pm_sim_crit()` an interpolated quantile of them (R's type 7), so a statistic between the two draws
  around the critical value had p = 0.05 and a band without 0. `pm_sim_padj()` is now the inverse of that quantile
  (bands unchanged, p changes by less than one draw). Test: 2000 statistics at, between and outside the draws, five
  levels, t and normal scale (10 failures before).
- 2026-12-29: CI (Ubuntu, R 4.4), PR 99: `test-kr.R:201`, SEs of `semipred(unconditional = TRUE)` of a centred
  quadratic 0.98 for 0.84. A real fault, reproduced with R 4.4.3 from conda-forge (2 of 14 repetitions of that test,
  SEs up to 6e6): the deviance function kept in the fit gave 247.3 for 261.1. lme4's C++ keeps the address of X;
  `lFormula()`'s X is an ALTREP wrapper (after `attr<-`), whose data R moves when they are shared and asked for, so
  the address pointed to freed memory (V held 2005^2, the X of the test's other fit). Not reproduced in R 4.6.2,
  though X is a wrapper there too. `pm_own_X()` (`X + 0`, an ordinary matrix) at every maker of a deviance function
  and `merPredD`; 54 repetitions without a failure, and a test that moves the data on purpose (fails in R 4.4 before).
  lme4's own `lmer()` fits and `devFunOnly = TRUE` hold wrappers too (a report for lme4).
- 2026-12-30: guards against faults that come back in new places (the maintainer: "why some issues has been happened
  again and again"; "Build the guards"). (1) `test-code-rules.R`: the rules of CLAUDE.md that name one place in the
  code (`pm_own_X()`, `pm_mer_refit()`, `pm_simulate()`, `pm_num_hessian()`, `R/p-adjust.R`, ...) are checked by
  reading the calls of every function; on the code before `85343d5` it names the four functions without `pm_own_X()`.
  It found one call around a rule (`numDeriv::hessian()` in `pm_nlme_T()`, a fallback; same numbers). It also reads
  the form of the X that lme4 holds, so the memory fault shows on any R version, not in one run in ten on R 4.4.
  (2) R CMD check runs every Monday on `main`: new versions of lme4, glmmTMB or R show without a change here.
- 2026-12-30: raw years and units, block 1 (found by the same-model guard). `aov()` with `Error()`: `pm_aov_strata()` and
  `pm_aov_bases()` decided by the length of each column whether a stratum holds information on it; a covariate near 2000
  lost its part between the blocks. They now use the orthonormal columns of X (`pm_aov_qx()`; the singular values are
  cosines). Ordinary fits equal to 1e-10. `glmer()`: lme4's finite-difference Hessian (one step, 1e-4) is wrong with
  nearly collinear columns or odd units: slope SE 1.5% off at x = 100, half at 300, 2% of the right one at 2000.
  `pm_glmer_info()` (new `R/glmm-vcov.R`) takes it along orthonormal columns with steps of their own size when
  `pm_x_hard()` says so (error 1e-6; `dev/sim-raw-years/glmer.R`), used by `pm_vcov.merMod()`, `varcomp()` and
  `R2_model()`; all other fits keep lme4's numbers. Tests: `test-raw-years.R`.
- 2026-12-30: raw years and units, block 2 (`R/glmm-vcov.R`; `dev/sim-raw-years/other.R`). `glmmTMB`:
  `pm_tmb_rescale()` at the entry of every front end (`pm_unpad()`) puts the covariance from TMB's exact gradient
  along orthonormal columns into `sdr$cov.fixed` (its own: SEs 0.4% off at x of 230, 25 to 60% at 2300, NaN for some
  raw years); a flat dispersion or a variance at 0 is known. Error now 1e-6. `polr`: exact score and information
  (`pm_polr_info()`; equal to `clm()` to 1e-5; polr's own SE of a slope with raw years 0.00008 for 0.042). `multinom`:
  the exact information of the fit's own design, inverted whatever the units. Ordinary fits (`pm_x_hard()` NULL) keep
  the engine's covariance. `pm_ml_short()`: a fit of polr, multinom or glmmTMB 0.005 or more below its maximum (one
  Newton step; the rule of lmer) gets the advice `optimum_not_reached` (raw years: 0.02 to 5 below). `clmm`: a stop
  that says to centre (error over 1%). Noted: `polr(method = "cauchit")` cuts the scale at +-100, so its fit is
  slightly off (0.002 in the log-likelihood); `clm()` has the right one.
- 2026-12-30: guard 2, the same-model test (`helper-same-model.R`, `test-same-model-*.R`): 28 pairs of one model
  written in two ways (trials, binary responses, offsets, weights of 1), and every class of the messy-data test with x
  in other units, x as raw years and y in other units; every main function must give the same answers or say why not.
  Exceptions stand in the helper with their reasons.
- 2026-12-30: what it found besides the two blocks above. TMB's `sdreport()` differences the gradient again, so the
  joint precision of `glmmTMB` fits (`se_ranef()`, unconditional and zero-inflated curves) had the raw-year fault too:
  one function, `pm_tmb_joint()`, gives it the Hessian of `pm_tmb_rescale()` (now a rule in `test-code-rules.R`).
  `CookD()` of GEE fits: the robust covariance of 8 clusters and 7 coefficients has eigenvalues from 3.7 to 2e-7 (one
  negative with raw years), so the distances were up to 1.2e4 and -1.4e4; now the model-based covariance (Preisser and
  Qaqish 1996); with independence they equal `cooks.distance()` of `lm()` but for n/(n - p). `coxph()` with
  `frailty()` and raw years: survival's inner loop fails (the likelihood stays that of the null model): advice
  `optimum_not_reached`. `cox.zph()` of `A:x`, without A, is another test when x has another origin (p 0.18 to 0.028;
  A and GLOBAL do not move): said in `pm_check()`. Box-Cox line with equal weights, ties by rounding in the spread
  test, `.pm_offset` in `pm_equation()`: corrected. polr fits with `model = FALSE` work again (block 2 had broken
  them). Snapshot of the reference calls against `4d53696d`: identical (tolerance 0). The 109 related test files pass.
- 2026-12-30: a failed weekly R CMD check opens a GitHub issue "Weekly R CMD check failed" with the failed jobs, assigned
  to the repository's owner, or adds a comment while that issue is open (job `report-weekly-failure`). The script was run
  with a stand-in for `gh`; its first real run is the first failing Monday after the merge.
- 2026-12-30: the pkgdown job failed on `main` after PR #99 (and once in the PR): "Cannot select new package installation
  task". It was the only workflow without `RENV_CONFIG_AUTOLOADER_ENABLED: false`, so renv replaced the package server
  by cloud.r-project.org: 244 packages compiled from source in 25 minutes, and 40 downloads failed there in both runs.
  Added; the next pull request shows it (expected: ready-made packages, a much shorter job).
- 2026-12-30: Rule 1 review of `09fd1705..28756e5d`: 12 findings, all fixed. (1, 2) `polr` with raw years and a
  dropped column, or `model = FALSE`: the design was not found or not of full rank, so polr's own SEs (800 times too
  small) were used: `pm_polr_frame()`, `pm_polr_X()` (only the columns kept); without data and with a nearly singular
  Hessian a stop. (3) `multinom` with ordinary covariates: nnet's `vcov()` is a g-inverse with a relative cut-off, SEs
  half or 1/60 of the right ones (temperature 45 +- 6, moisture 0.13 +- 0.012, a rare class; also in 2.0.2):
  `pm_multinom_V()` inverts the same Hessian in scaled units, (4) also for `pm_equation()` and the fit-health advice.
  (5) `bootmodels()` coefficients of `glmer` fits: `pm_coef_table.glmerMod()`. (6) the same-model guard forgave
  everything once a fit said `optimum_not_reached`, and glmer does not fit at x + 2000: new change `far` (x + 300),
  the SEs of such a fit must be within 25%, the resampling tables' coefficients are compared; checked by planting six
  old faults, all seen. (7, 9, 10, 11) one limit for every engine was wrong: `pm_x_hard()` now has limits per engine,
  measured (`dev/sim-raw-years/thresholds.R`), with a third quantity, the part of a column the others leave; `CookD()`
  no longer warns for ages, `glmmTMB` fits with ordinary covariates keep their own covariance and the last one
  computed is kept (9.3 s to 3.1 s for the first call, n = 20,000), `clmm` stops only where an error over 1% was seen.
  (8) `CookD()` does not take `gee::gee()`: removed from the help and NEWS. (12) NEWS on ties. Also: when a covariance
  cannot be computed again, a message says so. New rule in `test-code-rules.R`: `stats::vcov()` only in listed
  functions. Snapshot of the 52 reference calls: identical (tolerance 0).
- 2026-12-30: R CMD check `--as-cran` warned that `test-equation-dwreml.R` names dwreml in `data(package = )`; the name
  is now in a variable (dwreml is not on CRAN, so it cannot be in Suggests).
- 2026-12-30: PR #100, first CI run: the new guards failed on four machines, each time for a result that depends on
  rounding. (1) `glmmTMB` with raw years and a dispersion at its limit (log size 30): the likelihood is flat there and
  its second derivatives are rounding error (-15 to 131 for 0), so `pm_tmb_rescale()` failed in some fits and the
  engine's SE was used (0.114 for 0.162, with the message). Beyond 20 the Hessian is now taken with the dispersion at
  15 and holds it known, with ordinary covariates too (62 simulated fits: the worst was 1.8% off, now right). (2) lme4
  can end at an SD of 1e-8 instead of 0 (`glmer`): `pm_check()` tested the normality of those effects and `se_ranef()`
  had SEs of 1e-8: one rule, `pm_ranef_zero()`. (3) `CookD()` gave NA for refits that failed, without a word: a
  warning. (4) the guard compared SEs of x in other units wrongly when a fit had stopped short (`pm_unit_se()`).
  Reproduced here by multiplying x by 1 + 1e-7 k: six such runs of the guards over the classes are clean. The website
  job now installs its packages in 3 minutes; it stopped later because the ready-made igraph needs `libglpk40`,
  installed now.
- 2026-12-30: Rule 1 review of 28756e5d..f018e86d: 8 findings, 7 fixed, 1 answered. (1) `pm_ranef_zero()` measured a
  variance of a generalised fit against 1 or the square of the linear predictor and set real effects to 0 (Gamma with
  identity link, mean 3000, block SD 1.5, likelihood ratio 164): now the residual variance of the working response
  (`pm_working()`), at most 1 on log and logit scales. (2) a dispersion held at log size 15 made SEs 15% too large
  with a mean of 1e6: the point moves with the largest count or number of trials (`pm_tmb_disp_at()`), checked against
  poisson and binomial fits for means of 5 to 1e7 and 20 to 100,000 trials (ratios within 0.001 where the fit reached
  its optimum). (3) `nbinom1`: evaluated at -12, smooth with large counts; the SE of 0.18 for 0.06 in one such fit is
  that of a fit that stopped short (block SD 0.42 for 0.18), which its advice says. (4) SEs that could not be computed
  again were named in the first call only: advice `vcov_far_covariate`. (5) the guard excused any fault of `CookD()`
  beside its warning: now NA and distances up to 10 times too large only (a planted factor of 100 is caught). (6)
  `pm_check()` takes the variance component, not the mean square of the shrunken effects. (7) answered: a failed
  recomputation without such a covariate already has its advice (`vcov_not_usable`, `optimum_not_reached`). (8) notes
  corrected. CI of f018e86d: one new test took glmmTMB's own SEs as its reference, 5% off on Ubuntu release by the
  same rounding error; now the poisson fit. `CookD()` of nbinom fits without overdispersion with raw years: distances
  0.5 to 12 times the right ones, by machine; its warning says wrong, not only too large. The entry above says 15 and
  -15 for (2) and (3), and its "now right" held for small counts only.
- 2026-12-30: CI of f57f70cf (Windows): `glmmTMB` nbinom1 with a mean of 1e6 whose search stopped far from the maximum
  (block SD 10 times too large, logLik NA): the SE of a difference was 17% too small (0.44 to 1.2 times the right one
  in 13 of 192 such fits here), glmmTMB's own noisy covariance being used where the recomputed Hessian was not
  positive definite in the variance parameters. `pm_tmb_rescale()` then takes the covariance of the coefficients given
  the variance estimates, as lme4 (`pm_tmb_inverse()`): 192 of 192 right, and `optimum_not_reached` says that the fit
  is no maximum. The same for ordinary families with raw years: `se_ranef()` of a poisson fit had 0.36 to 0.79 of the
  right SEs or NaN, now right. A variance parameter with negative curvature is no longer taken for flat; known
  parameters have a precision of 1e8 in TMB's joint precision. Test files are now also run as on "another machine"
  (every rnorm() draw times 1 + 1e-9 j): `test-raw-years.R` 8 times, `test-glmmtmb.R` 3 times, the guards once, all
  clean.
- 2026-12-30: short Rule 1 review of f018e86d..f9bca508: no wrong SE of a mean; 6 findings, all fixed. (1)
  `pm_ranef_zero()` compared a glmmTMB variance with itself where `pm_working()` stops (zero inflation, dispersion
  model, truncated, beta-binomial, tweedie), so none was zero: the variances of the working response now come from
  `pm_tmb_moments()` (`R/working.R`), for these fits too. (2) The effects of an `lme()` fit with one grouping factor
  had no name in `pm_ranef_list()`, so `pm_check()` tested the rounding noise of a zero variance. (3) `se_ranef()`,
  `varcomp()`, `R2_model()`, `heritability()`, `permmodels()` and `pm_check()` asked only whether an lmer fit had
  stopped short: one helper for all, `pm_fit_short()`. (4) Zero-inflation random effects at 0 with raw years:
  `thetazi` and `thetadisp` are variance parameters too (11 of 29 fits had failed, 0 now). (5) A zero-inflation part
  that has run to 0: its flat curvature is replaced by its own information (`pm_tmb_flat_zi()`; 3 of 46 failed, 0
  now). (6) `pm_vc_delta()`: a parameter without a variance leaves only its own components without an SE. Found on the
  way: `varcomp()` did not name a glmmTMB variance at 0.
- 2026-12-30: CI of c3aa6a23 (R devel): the test of `pm_tmb_moments()` took the `unique()` values of a product, which
  differ in the last digit between rows on some machines; it now compares every row. Package code unchanged.
- 2026-12-30: Rule 1 review of f9bca508..401c833d: no wrong number; 3 findings, all fixed. (1) `pm_tmb_moments()` made
  n x n values for gaussian fits with a dispersion model and a log link (10,000 rows: 3 s and 1.7 GB, now 0.15 s and
  0.2 GB). (2) A zero variance of a gaussian fit with a dispersion model was not recognised (the reference of
  `pm_re_ms()` was `sigma()`, NA there): the reference is now the mean residual variance of the rows,
  `pm_working_ref()`, and none with `dispformula = ~0`, whose residual variance is a random term. (3) `varcomp()` of a
  fit with only `equalto()` and `se_ranef()` of a fit without random effects in the conditional model stop with a
  clear message.
- 2026-12-31: `mmrm` fits beyond the means (`R/mmrm-parts.R`, `dev/review-mmrm.md`; the maintainer: "why not apply to
  mmrm?", then "go through all four"). `varcomp()`, `R2_model()`, `CookD()`, `bootmodels()`, `permmodels()` and
  `df_term()` for every covariance structure, groups and weights; `residplot()` and `pm_check()` with normalized
  residuals. Everything from the parts the fit holds; refits through `mmrm::fit_single_optimizer()` on them. New
  advice `mmrm_few_subjects`. `permmodels()` and `bootmodels()` of an intercept-only model stop with a clear message
  (every class; they failed with one about matrices). Conformance, same-model, unit and code-rule tests include mmrm.
  SAS program `dev/sas/mmrm-varcomp.sas`, waiting for the maintainer's run.
- 2027-01-01: `mmrm` against SAS: the maintainer's PROC MIXED run agrees on all four parts (`test-sas-mmrm.R`). It
  showed that mmrm's default optimiser stops a little short: `CookD()` of mmrm fits now refits with `nlminb` first
  (from 2e-3 to 3e-4 of SAS). Resampling keeps mmrm's own order: with few subjects `nlminb` accepts data sets without
  a maximum, on which the observed fit would have failed.
- 2027-01-01: Rule 1 review of `401c833d..c87192a2` (mmrm beyond the means): 9 findings, all fixed with tests. (1)
  `residplot()`, `pm_check()` of mmrm fits with data not sorted by subject named the wrong row and plotted the wrong
  observed values (older, also in 2.0.2): `pm_fit_rows()` puts the data in the order of the fit. (2) `CookD()` by
  visit: NA where the lags of `ar1h`, `toep`, `toeph`, `ad`, `adh` would change. (3, 4) advice `mmrm_few_subjects` by
  the number of contrasts within subjects and the df method used (`dev/sim-mmrm/joint-methods.R`); none for arm
  effects over the visits. (5) refits use the fit's optimiser, and stop when they do not reproduce the fit
  (`pm_mm_same_refit()`). (6) `offset()` in an mmrm formula stops (`pm_mm_check()`). (7) the advice with `permlist =
  NULL`. (8) df of the coefficient table for Residual, Between-Within and empirical fits; a note on the covariance
  used. (9) clear stops for a gam with smooths only and for `y ~ 0 + A`. R CMD check of `c87192a2` (without tests, PDF
  manual and the online CRAN checks): 0 errors, 0 warnings, 1 note (clock).
- 2027-01-01: the faults of `dev/review-classes-3.md`, part A, fixed (the maintainer: "Fix all 11 faults"), and two
  found on the way. (A1, A10, A13) `R2_model()` of glmmTMB fits: the variance of every family only in
  `pm_tmb_moments()` (`R/working.R`; simulated against formula 0.997-1.004, `dev/sim-classes-3/tmb-variances.R`), row
  by row, so zero-inflated nbinom2 fits (R2 0) and dispersion models (NA) are right too; a stop for ordbeta and other
  families without one. (A2) glmmPQL: `pm_pql_working()` (`R/adapter-pql.R`) gives the working lme fit at the entry;
  inner-outer df and the SEs of `summary(fit)`, back-transformed means, varcomp(), R2_model(), se_ranef(), pm_check();
  functions that refit stop. (A3, A5) rlm and the $gam part of gamm()/gamm4(): in `pm_means_only`; pm_check() works,
  rlm residuals over the robust scale. (A4) glmmTMB ordinal(): class `pm_tmb_ord`, one of `pm_ord_classes`, its parts
  from `pm_tmb_ord_parts()` (`R/ordinal-engines.R`; thresholds by the delta method); equal to clmm and clm to 1e-3, df
  as clmm. (A12, new) ordinal::clmm() (2026.7.26; clmm2() too) with one random term fits loglog when asked for cloglog
  and the other way round: data simulated with one link have the higher likelihood under the other name, clm(),
  polr(), glmmTMB and two random terms do not; class probabilities were off by up to 0.26. `pm_clmm_link()` takes the
  link that gives the fitted values; advice `clmm_link_swapped`. (A6) pm_check(): interactions without a Type III
  table by `pm_check_interaction()`, the joint test of the interaction contrasts (pm_joint(fit, "A:B") tests equal
  cell means, not the interaction); equal to lm's Type III test to 1e-8. (A7) no test of normality for Pearson or
  deviance residuals of counts and proportions (`pm_resid_discrete()`). (A8) gee::gee: model.frame() returns the fit,
  `pm_fit_rows()` drops it. (A9) quantile residuals of gam nb(), nbinom1, nbinom12, dispersion models and with the
  structural zeros (Kolmogorov-Smirnov p > 0.29 on simulated data). (A11) `pm_lmer_struct_stop()` names the structure.
  Tests: `test-classes-3.R`.
- 2027-01-01: Rule 1 review of `c87192a2..e7439f5` (the fixes of the mmrm review and of less common fits): 15
  findings, all fixed with tests (`dev/review-classes-3.md`, section Review; `test-classes-3.R`). Wrong numbers: the
  link of clmm fits with an offset or `model = FALSE`; `R2_model()` of glmer fits with a dispersion (70.0% for 57.3%;
  glmmTMB 59.2%), and `pm_mer_varcorr()` for cs()/ar1() terms of such fits: new `pm_mer_scale()`, 1 for glmer fits
  (VarCorr()'s useSc); glmmTMB dispersion models with random effects, an offset or one covariate: `pm_tmb_disp()`;
  interactions of gam, rq, ... with covariates: now the Type III hypotheses of `pm_type3_map()` (equal to lm in 26
  designs), not contrasts of means. Outliers of counts: `pm_resid_tail()`, gamma or beta tail with the fitted mean and
  the variance without the observation (false alarms 0-4%, 5-11% when the variance function is wrong, 76% at worst by
  the normal rule; `dev/sim-classes-3/outlier-flag.txt`). glmmPQL: log(x) and cbind(), pm_data() with an offset,
  residual df as glmer, residplot() on one scale. R CMD check of `e7439f5` (without tests and PDF manual): 0 errors, 0
  warnings, 0 notes.
- 2027-01-01: CI of PR #101 (`--as-cran`): `pm_vcov.pm_pql()` was not registered as a method of the exported generic
  `pm_vcov()` (a NOTE; results were right). Registered; `test-code-rules.R` now checks every method of an exported
  generic, since a local `R CMD check` without `--as-cran` does not report it.
- 2027-01-01: CI of PR #101: with raw years as covariate `bootmodels()` of an mmrm fit gave a sequential F 1.2% off
  (0.7% here; an error with values near 20000). Cause: `chol(solve(V))`, the covariance of the coefficients inverted
  once more. New `pm_inv_chol()` (`R/anova.R`) factors V itself (error 3e-9 at 2000, 4e-7 at 20000); also used by the
  Type I tests with `type1_basis = "fitted"` (lmer, dwreml), which had the same fault (0.1% at 2000, a stop at 20000).
- 2027-01-02: Rule 1 review of `e7439f5..5fad4f2`: 7 findings, all fixed with tests (`test-classes-3.R`). (1) New in
  PR #101: `R2_model()` gave 100% for a glmmTMB dispersion model with random effects only (`sigma()` has length 0):
  `pm_tmb_disp()` starts from zero. (2, 3, 4) `sigma()` of a dispersion model still used by `bias_adjust`,
  `R2_model(method = "nakagawa")` and `varcomp()`: where it holds is decided by `pm_tmb_one_sigma()`; nakagawa for
  another link on the scale of the linear predictor. (5) False outlier alarms with rare counts (one event among zeros:
  17-58%): a count is not taken as less variable than a Poisson one (now 0-1.3%; `outlier-flag.R` has these cases).
  (6) `se_ranef()` and `semireg()` still read `sqrtWrkWt()`: `pm_glmer_resvar()`, one place; a guard in
  `test-code-rules.R`. (7) The reason given for "no test" of an interaction was false for some classes. Also:
  `varcomp()` notes were stored but not printed. `eda4treeR` 1.1.0, the only reverse dependency: R CMD check OK with
  2.0.2 and with `main` (`1daaf64`), the same numbers in its examples.
