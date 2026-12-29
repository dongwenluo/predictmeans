# predictmeans(): arguments and result tables

Contents: Core call; Arguments; `pm$means`; `pm$pairs`; `pm$settings`; Methods.

## Core call

```r
pm <- predictmeans(model, modelterm, adj = NULL, atvar = NULL, conf_level = 0.95, trans = I)
summary(pm)
```

Means average over the other factors of the model (equal weights by default) with covariates at their means.
They match SAS `LSMEANS` and emmeans. Nothing is printed or drawn during the call.

## Arguments

- `modelterm`: a fixed-effect term as in the model (`"A"`, `"A:B"`); its variables must be factors. A wrong
  order or case gives an error naming the right term.
- `atvar`: compare the levels of the other factor(s) within each level of `atvar`.
- `adj`: `NULL` (default, no comparisons asked for), `"none"`, `"tukey"`, `"holm"`, `"hochberg"`, `"hommel"`,
  `"bonferroni"`, `"BH"`, `"BY"`, `"fdr"`, `"sidak"`, `"scheffe"`, `"mvt"` (exact single-step, = SAS
  `ADJUST=SIMULATE`; needs mvtnorm). Any letter case. `adj`, `atvar`, `permlist` or `letter_ci` ask for
  comparisons (unadjusted unless `adj` is given). Use `adj = "none"` for unadjusted comparisons.
- `conf_level`: default 0.95; tests, LSDs and letters use the significance level `1 - conf_level`
  (`settings$level`).
- `df_method`: `"auto"` (Kenward-Roger for REML `lmer`, `lme`, `gls`; Satterthwaite for ML fits and
  `gam` with random effects; `"inner-outer"` for GLMMs: df of the grouping level at which each effect varies; z tests,
  `"asymptotic (z)"`, for Poisson/binomial/negative binomial `glm`), `"Kenward-Roger"` (observed information, as
  SAS `DDFM=KR`), `"KR-expected"` (expected information, as pbkrtest/emmeans), `"KR-average"` (Genstat's df),
  `"Satterthwaite"`, `"containment"` (SAS `DDFM=CONTAIN`), `"between-within"` (SAS `DDFM=BETWITHIN`),
  `"residual"` (residual df), or one number (a fixed df). For `lme` and `gls` the KR and Satterthwaite methods work with
  any correlation/variance structure.
- `vcov_adjust = TRUE` (default): Kenward-Roger adjusted covariance for REML `lmer` (as SAS `DDFM=KR` and
  emmeans); `FALSE` gives unadjusted SEs.
- `vcov`: `"HC0"`-`"HC3"` or `~ cluster` for lm/glm; a matrix or a function for any model (e.g. clubSandwich).
  The df stay the model's.
- `weights`: `"equal"` (default), `"proportional"` (= SAS `OM`), `"outer"`, `"cells"`, `"flat"` (as emmeans).
- `covariate`, `cov_reduce`, `exclude`: values of the covariates at which the means are computed, a named list
  (`covariate = list(x = 40)`; covariates not named stay at their means); how other covariates are reduced
  (`"mean"`, `"median"`, `"average"` over the observed profiles, or a function); smooth terms to leave out (gam).
  For means along a range of a covariate use `covariatemeans()` instead (curves.md), whose `covariate` names the
  variable.
- `trans`: back-transformation of a transformed response (e.g. `exp`); `bias_adjust = TRUE` (with `sigma`): the
  mean, not the median, of a transformed response or GLMM; `average = "response"`: back-transform each cell, then
  average.
- `mean_type`: e.g. `"overall"` for zero-inflated fits ((1 - pi) mu), `"prob"`/`"mean_class"` for ordinal fits.
- `equivalence = d` or `c(lower, upper)`: TOST p-values in `p.equiv`, on the comparisons' scale; `equivalence_scale =
  "ratio"` takes ratios (`c(0.8, 1.25)`, log/logit/Cox models), `"response"` response differences (risk difference).
  `settings$equivalence` then carries attributes `scale` and `noun`.
- `letter_ci = TRUE`: letters from the overlap of the comparison intervals.
- `data`: without it the data are re-read from the call and checked against the fit; changed data stop.
- Use only the argument names on this page. An older name stops with a message giving the name to use.

## `pm$means` (one row per mean)

| column | meaning |
|---|---|
| factor (and covariate) columns | the level of each variable of `modelterm` |
| `estimate`, `std.error`, `df` | mean on the model (link) scale, SE, denominator df |
| `conf.low`, `conf.high` | limits of each mean at `conf_level`; not for comparing means |
| `over` | only when some mean averages over empty cells: the cells it averages; NA for the others |
| `comparison.low`, `comparison.high` | comparison intervals (with pairs): two means differ at `settings$level` when these do not overlap; NA for a mean over empty cells whose pairs are not differences of the shown means |
| `response`, `response.std.error`, `response.conf.low`, `response.conf.high` | back-transformed means (non-identity link or `trans`); SE by the delta method; limits clipped to the response's range, NA when the interval lies outside it or crosses the pole of `1/y` |
| `group` | letters, lowercase (only with comparisons; `options(predictmeans.letters = "upper")` for capitals); sharing a letter: no difference detected (not evidence of equality); a factor named `group` keeps its name and the letters go in `.group` (as emmeans) |
| `n` | observations in the cell |
| `estimable` | FALSE when the mean cannot be estimated (`estimate` NA) |

## `pm$pairs` (one row per pair)

NULL with one mean, or with more than 100 means and no comparison asked for.

| column | meaning |
|---|---|
| `by` | the `atvar` level; with `atvar` only pairs within a level are listed (the 1.x matrices keep all) |
| `contrast` | `"level1 - level2"`; within an `atvar` level without its factors (`"0 - 0.2"`) |
| `level1`, `level2` | the two means (`"a:b"` for several factors) |
| `over` | only with empty cells: the cells the pair is compared on (`"none"`: NA pair) |
| `estimate` | `level1` minus `level2` (link scale) |
| `std.error`, `df`, `statistic`, `p.value` | t test of the difference (`p.value` unadjusted) |
| `p.adj` | adjusted by `adj` (within each `by` level) |
| `p.equiv` | TOST p-value with `equivalence` |
| `conf.low`, `conf.high` | unadjusted limits of each difference |
| `lsd` | least significant difference (half-width of those limits) |
| `adj.conf.low`, `adj.conf.high` | simultaneous limits with tukey, bonferroni, sidak, scheffe, mvt (with `permlist` also westfall); exclude 0 exactly when `p.adj` < `settings$level` |
| `p.method` | `"t"`, `"tukey"`, `"permutation"` or `"bootstrap"` |
| `response`, `response.std.error`, `response.df`, `response.conf.low`, `response.conf.high`, `response.adj.conf.low`, `response.adj.conf.high` | back-transformed means: the difference of the two response-scale means (delta-method SE; profile limits, not estimate ± t SE); `response.df` only when its df differ from `df` (mixed models: the response difference carries the means' variance); simultaneous limits only with bonferroni or sidak |
| `ratio`, `ratio.std.error`, `ratio.conf.low`, `ratio.conf.high`, `ratio.adj.conf.low`, `ratio.adj.conf.high` | log link or `trans = exp`: ratio of the means, exp() of `estimate` and of each set of limits (`adj.` = simultaneous, with `adj.conf.*`); SE by the delta method; the prefix stays because `conf.low` holds the log-scale limits |
| `odds.ratio`, `odds.ratio.std.error`, `odds.ratio.conf.low`, `odds.ratio.conf.high`, `odds.ratio.adj.conf.low`, `odds.ratio.adj.conf.high` | logit link: odds ratio, as `ratio` |
| `hazard.ratio`, `time.ratio` (with the same suffixes) | Cox: hazard ratio; survreg on log time: time ratio |

`pm$LSD` comes from the pairs' own df and family; one value is printed only when all are equal
(`attr(pm$LSD, "equal")`), else the range and advice `lsd_varies`.

## `pm$settings`

A list: `modelterm`, `level`, `adjust`, `compare` (comparisons asked for: `adj`, `atvar`, `permlist` or `letter_ci`;
without, print and summary report no tests), `letter_ci`, `atvar`, `df_method`, `vcov_adjust`, `vcov` (`"model"` or what `vcov =`
gave), `source` (`"model"`, or `"emmeans"`/`"marginaleffects"` for a class without an adapter, `?pm_coef`),
`equivalence`, `comparison` (`mult`, `conf_level`, `pairs`, `disagree`, `exact`), `back_transform` (how and what:
mean, typical cluster, median or bias-adjusted mean; `note`: how cells are averaged), `bias_adjust` (SD used, else NA), `average`, `df_cases`,
`weights`, `cov_reduce`, `weights_by`, `estimand` (one line: what each mean is, averaged over what and how), `survey_margins` (svyglm with `weights =
"rows"`: "linearization" or "replicate weights" when the SEs include the covariate mix), `singular` (lmer/glmer), `nperm`, `covariates`, `component` (glmmTMB zero
inflation: `"conditional"` or `"overall"`), `model_class`, `version`.

## Methods

`print(pm)`: the means and a footer (number of pairs, how many differ, SED, LSD); `summary(pm)` adds the pairs
(50 rows at most); `print(pm, legacy = TRUE)` the 1.x tables; `options(predictmeans.digits = )` sets the significant
digits of every print (4); in R Markdown a returned result renders as its `pm_publish()` tables (every table of
`print()`); `options(predictmeans.knit = "console")` gives the console view.
`as.data.frame(pm)`, `as.data.frame(pm, what = "pairs")`, `tidy(pm)`, `glance(pm)` (re-exported from generics; one row:
term, numbers of means and pairs, df method, adjustment, SED range, mean LSD), `summary(pm)`, `coef(pm)`,
`vcov(pm)` (named `"a:b"`), `advice(pm)`. `tidy(x, scale = "response")` (predictmeans, contrastmeans, curves,
Bayesian results): the same rows with the back-transformed means, or the ratios of pairs, in `estimate`, `std.error`,
`conf.*`, `adj.conf.*` and a `scale` column naming them; tests (`df`, `statistic`, p-values) unchanged; stops when the
table has one scale.
`ggplot2::autoplot(pm, type = c("means", "bar", "ci", "pvalue"), interval = c("lsd", "sed", "ci", "comparison",
"none"), data = FALSE)`; `plot(pm)` is the same. `marginaleffects::hypotheses()` works after
`options(marginaleffects_model_classes = "predictmeans")`.
Older list elements remain for compatibility; use only `pm$means`, `pm$pairs`, `pm$settings` and the methods
above.
