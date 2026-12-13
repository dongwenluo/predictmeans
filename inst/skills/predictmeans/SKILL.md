---
name: predictmeans
description: Predicted (least-squares, marginal) means, pairwise comparisons, LSDs, letters, contrasts, joint tests, slopes, curves along a covariate, permutation and bootstrap tests, variance components and publication tables with the R package predictmeans. Use for any R analysis that compares treatments or factor levels from a fitted aov, lm, glm, gls, lme, lmer, glmer, glmmTMB, gam, semireg, ordinal, survival or Bayesian (brms, rstanarm, MCMCglmm) model; for compact letter displays, LSD or SED, Kenward-Roger or Satterthwaite df, back-transformed means, ratios or odds ratios, differences of smooth curves, randomisation tests, tables and figures of means for a paper, or reproducing SAS LSMEANS or Genstat predictions in R.
---

# predictmeans

Answer "which treatments differ, by how much, and how sure are we" from a fitted model. Label every number
(scale, df method, adjustment) and pass on every caution the package gives.

predictmeans 2.0 changed argument names and defaults: do not rely on memory of 1.x. Arguments are snake_case
(`conf_level`, `letter_ci`, `df_method`); `adj` asks for comparisons; nothing is plotted during a call (there is
no `plot` argument; `plot = FALSE` is ignored); other 1.x argument names stop with their 2.0 spelling.

## Workflow

1. Choose the model from the data and design before predictmeans: counts -> Poisson `glm`/`glmer`, then negative
   binomial (`MASS::glm.nb`, glmmTMB `nbinom2`) or quasi-Poisson when overdispersed, not `lm` on small counts;
   successes out of n -> binomial; a baseline measurement (start weight) -> a covariate; units within plots,
   blocks or animals, or repeated measures -> a random effect for that unit (the error stratum of each
   factor). Fit with a named data frame (`data = d`, not an expression); predictmeans re-reads it. Make
   treatment variables factors.
2. Check the fit: `pm_check(model)` (outliers, normality, variances; overdispersion of Poisson and binomial fits),
   `residplot(model)`. A `!` line means change the model, not only mention it.
3. Compute means and comparisons:
   ```r
   library(predictmeans)
   pm <- predictmeans(model, "A:B", atvar = "B", adj = "tukey")
   pm$means; pm$pairs; pm$settings     # stable tables: unrounded, fixed column names
   advice(pm)                          # read it every time
   ```
4. Plot from the result: `plot(pm)` or `ggplot2::autoplot(pm)`.
5. Report the means with SE and limits, the pairs with adjusted p-values (`p.adj`), the df method and
   adjustment from `pm$settings`, and every caution from `advice()`. "The mean of each treatment" is the model's
   mean (`pm$means`), adjusted for covariates and unequal numbers, not the raw group average. After a transformed
   response (e.g. log) the back-transformed mean is a median: for arithmetic means use `bias_adjust = TRUE` or a GLM.

## Which reference to read

Read only the file the task needs (paths relative to this file; installed copy:
`system.file("skills/predictmeans", package = "predictmeans")`).

| Task | Read |
|---|---|
| Arguments of `predictmeans()`, every column of `means`, `pairs`, `settings` | [references/results.md](references/results.md) |
| GLM/GLMM, transformed response, response scale, ratios, empty cells, separation | [references/scales.md](references/scales.md) |
| Contrasts, joint F tests (SAS SLICE), slopes, robust SEs, ANOVA, variance components, R2 | [references/contrasts.md](references/contrasts.md) |
| Curves along a covariate, differences of curves, `semireg()` smooths, gam | [references/curves.md](references/curves.md) |
| Permutation, randomisation and bootstrap tests | [references/resampling.md](references/resampling.md) |
| Tables and figures for a paper or report | [references/publishing.md](references/publishing.md) |
| brms, rstanarm, MCMCglmm fits | [references/bayesian.md](references/bayesian.md) |

The help pages give details (`?predictmeans`, `?advice` lists every advice id); vignettes:
`browseVignettes("predictmeans")`.

## Rules for reporting

- `advice(x)` returns `id`, `level` (`"caution"`: the result may mislead as it stands; `"note"`: a choice worth
  knowing) and `text`. Pass every caution on to the user in plain words, with the remedy its text gives. Never
  drop one.
- Say which scale a number is on. `estimate`, `conf.low`, `conf.high` are on the model (link) scale; `response*`
  columns are back-transformed (a unit with random effects zero, unless `bias_adjust = TRUE`). Tests are on the
  link scale.
- Do not compare means by their `conf.low`/`conf.high`: use the pairs, the letters (`group`) or the comparison
  intervals (`comparison.low`/`.high`).
- `p.value` is unadjusted; `p.adj` is adjusted by `adj` (within each `atvar` level). Many tests with
  `adj = "none"` give advice `many_tests_unadjusted`.
- Kenward-Roger SEs and df are the default for REML lmer fits; `vcov_adjust = FALSE` gives the 1.x numbers.
- Complete separation (advice `param_at_boundary`): results that use the separated level have no SE, limits or
  p-value; the estimate shows its limit (`-Inf`/`+Inf`; response scale 0, 1 or Inf). Report it as having no
  finite estimate on the link scale, give the response-scale limit without SE, limits or p-value, and give the
  remedy from the advice.
- `NA` with `estimable = FALSE`: the mean cannot be estimated from this design. Report it; do not impute. A mean
  over empty cells or confounded factors is different: it averages the cells that exist (`estimable = TRUE`,
  warning and advice naming them); say so when reporting it.
- Do not run tests the user did not ask for. Do not switch the df method, weights or adjustment silently: state
  any choice made.

## Pitfalls

- `modelterm` names a term of the model; the order of its factors (`"A:B"` or `"B:A"`) does not matter.
- `adj = NULL` (default) asks for no comparisons: `pm$pairs` is still made for up to 100 means, unadjusted
  (`p.adj` = `p.value`), and there are no letters. Give `adj` (`"tukey"`, `"holm"`, `"mvt"`, ...) for adjusted
  p-values and letters. `pairwise` is deprecated.
- GLMMs: back-transformed means are those of a typical cluster; ratios and odds ratios (`ratio`, `odds.ratio` in
  `pm$pairs`) do not depend on this.
- Permutations: `ncore = 1` by default; set `seed` for reproducible p-values; the smallest p-value is
  1/(nperm + 1). A p-value of NA means no resample gave a statistic: report it as missing, not as 1.
- "The data of the fit have changed since it was made": the data frame changed after fitting. Refit, or give the
  fit's data in `data`.
- Response-scale limits of NA (a message says why): the interval lies outside the values the response can take or
  crosses the pole of `1/y`. Report the model-scale limits instead.
- Load data sets with `data()` (the package has no lazy data).
