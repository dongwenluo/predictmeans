---
name: predictmeans
description: Predicted (least-squares, marginal) means, pairwise comparisons, LSDs, letters, contrasts, joint tests, slopes, curves along a covariate, permutation and bootstrap tests, variance components and publication tables with the R package predictmeans. Use for any R analysis that compares treatments or factor levels from a designed experiment or a fitted aov, lm, glm, gls, lme, lmer, glmer, glmmTMB, gam, semireg, dwreml, ordinal, survival or Bayesian (brms, rstanarm, MCMCglmm) model; for choosing the model of a field trial, split plot, repeated measures, crossover or blocked design; for compact letter displays, LSD or SED, Kenward-Roger or Satterthwaite df, back-transformed means, ratios or odds ratios, differences of smooth curves, randomisation tests, tables and figures of means for a paper, or reproducing SAS LSMEANS or Genstat predictions in R.
---

# predictmeans

Answer "which treatments differ, by how much, and how sure are we" from a model that matches the design. Label
every number (scale, df method, adjustment) and pass on every caution the package gives.

predictmeans 2.0 is not 1.x: write calls only with the argument names shown in these files. Arguments are
snake_case (`conf_level`, `letter_ci`, `df_method`, `bias_adjust`, `mean_type`); `adj` asks for comparisons;
nothing is plotted during a call (plot from the result). A name not shown here stops with a message giving its
2.0 spelling: use that spelling and go on.

## Workflow

1. **Choose the model from the design, not from the variable names.** Read
   [references/design.md](references/design.md) whenever the data have blocks, plots within plots, repeated
   measurements, subsamples, a baseline covariate, unequal numbers per cell, counts or proportions. Look at the
   data first (`str(d)`, `table()` of the factors, rows per unit) to find structure the request may not name.
2. Fit the model with a named data frame (`data = d`, not an expression); predictmeans re-reads it. Make
   treatment variables factors.
3. Check the fit: `pm_check(model)` (outliers, normality, variances, overdispersion), `residplot(model)`. If it
   flags overdispersion, a singular fit or separation, change the model or report it (design.md, scales.md).
4. Compute means and comparisons:
   ```r
   library(predictmeans)
   pm <- predictmeans(model, "A:B", atvar = "B", adj = "tukey")
   summary(pm)
   pm$means; pm$pairs; pm$settings     # stable tables: unrounded, fixed column names
   advice(pm)                          # read it every time
   ```
5. Plot from the result if wanted: `plot(pm)` or `ggplot2::autoplot(pm)`.
6. Report: the model and why it fits the design (the experimental unit of each treatment factor, random terms,
   any covariate), the means with SE and limits on a named scale, the pairs with adjusted p-values (`p.adj`), the
   df method and adjustment from `pm$settings`, and every caution from `advice()`.

## Which reference to read

Read only the files the task needs (paths relative to this file; installed copy:
`system.file("skills/predictmeans", package = "predictmeans")`).

| Task | Read |
|---|---|
| Which model for this design: experimental units, split plots, repeated measures, covariates, blocks, overdispersion, several responses, field and multi-site trials (dwreml) | [references/design.md](references/design.md) |
| Arguments of `predictmeans()`, every column of `means`, `pairs`, `settings` | [references/results.md](references/results.md) |
| GLM/GLMM, transformed response, response scale, ratios, empty cells, separation | [references/scales.md](references/scales.md) |
| Contrasts, joint F tests (SAS SLICE), slopes, robust SEs, ANOVA, variance components, R2 | [references/contrasts.md](references/contrasts.md) |
| Means at covariate values, curves along a covariate, differences of curves, `semireg()` smooths, gam | [references/curves.md](references/curves.md) |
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
  columns are back-transformed. For a GLMM they are the means of a typical cluster (random effects zero) unless
  `bias_adjust = TRUE`; for a log-transformed response they are medians (geometric means) unless
  `bias_adjust = TRUE`. Say which one you report. Tests are on the link scale.
- When the question asks for the expected count or mean over the whole population, or per unit including the
  structural zeros, the default is not that quantity: use `bias_adjust = TRUE` (population mean) or
  `mean_type = "overall"` (zero-inflated fits) and say so.
- Do not compare means by their `conf.low`/`conf.high`: use the pairs, the letters (`group`) or the comparison
  intervals (`comparison.low`/`.high`).
- `p.value` is unadjusted; `p.adj` is adjusted by `adj` (within each `atvar` level). When more than a few pairs
  are compared and the user did not ask for unadjusted tests, use an adjustment (`"tukey"` for all pairs,
  `"mvt"` or a Dunnett contrast family for treatments against a control) and name it. Many tests with
  `adj = "none"` give advice `many_tests_unadjusted`.
- Kenward-Roger SEs and df are the default for REML lmer fits; `vcov_adjust = FALSE` gives unadjusted SEs.
- Complete separation (advice `param_at_boundary`): results that use the separated level have no SE, limits or
  p-value; the estimate shows its limit (`-Inf`/`+Inf`; response scale 0, 1 or Inf). Report it as having no
  finite estimate on the link scale, give the response-scale limit without SE, limits or p-value (`null` or
  missing, never 0, in any machine-readable output), and give the remedy from the advice. An exact binomial
  interval for that level is fine if labelled as such.
- Singular fit (advice `singular_fit`): a variance component is estimated at zero. Report it and what it means
  (that random term adds nothing to these data); do not drop the term silently.
- `NA` with `estimable = FALSE`: the mean cannot be estimated from this design. Report it; do not impute. A mean
  over empty cells or confounded factors is different: it averages the cells that exist (`estimable = TRUE`,
  warning and advice naming them); say so when reporting it.
- Do not run tests the user did not ask for. Do not switch the df method, weights or adjustment silently: state
  any choice made.

## Pitfalls

- `modelterm` names a term of the model; the order of its factors (`"A:B"` or `"B:A"`) does not matter.
- `adj = NULL` (default) asks for no comparisons: `pm$pairs` is still made for up to 100 means, unadjusted
  (`p.adj` = `p.value`), and there are no letters. Give `adj` (`"tukey"`, `"holm"`, `"mvt"`, ...) for adjusted
  p-values and letters.
- Comparisons within each level of another factor: `modelterm = "A:B"` with `atvar = "B"` from the one full
  model, not separate models per level, and not an adjustment over all cells.
- GLMMs: back-transformed means are those of a typical cluster; ratios and odds ratios (`ratio`, `odds.ratio` in
  `pm$pairs`) do not depend on this.
- Permutations: `ncore = 1` by default; set `seed` for reproducible p-values; the smallest p-value is
  1/(nperm + 1). A p-value of NA means no resample gave a statistic: report it as missing, not as 1.
- "The data of the fit have changed since it was made": the data frame changed after fitting. Refit, or give the
  fit's data in `data`.
- Response-scale limits of NA (a message says why): the interval lies outside the values the response can take or
  crosses the pole of `1/y`. Report the model-scale limits instead.
- Load data sets with `data()` (the package has no lazy data).
