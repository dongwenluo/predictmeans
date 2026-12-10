---
name: predictmeans
description: Predicted (least-squares, marginal) means, pairwise comparisons, LSDs, contrasts, joint tests, slopes, permutation tests and smooth curves in mixed models with the R package predictmeans. Use for any R analysis of means of factor levels from aov, lm, glm, gls, lme, lmer, glmer, glmmTMB, gam, semireg or other fitted models, for comparing treatments, letters (compact letter display), LSD or SED, Kenward-Roger or Satterthwaite df, back-transformed means, curves along a covariate, or reproducing SAS LSMEANS / Genstat predictions in R.
license: GPL (>= 2)
---

# predictmeans

Answers "which treatments differ, by how much, and how sure are we" from a fitted model, with every number
labelled (scale, df method, adjustment) and advice when the fit or the data call for caution.

## Load the reference first

The full reference (every column of the result tables, defaults, recipes) ships with the package. Read it before
writing code:

```r
cat(readLines(system.file("llms-context.md", package = "predictmeans")), sep = "\n")
```

Help pages (`?predictmeans`, `?advice`, `?semipred`) and vignettes (`browseVignettes("predictmeans")`) give details.
Do not rely on memory of predictmeans 1.x: argument names and defaults changed in 2.0 (snake_case: `conf_level`,
`letter_ci`; `adj` asks for comparisons; no plots during the call).

## Workflow

1. Fit the model with a named data frame (`data = d`, not an expression): predictmeans re-reads it. Factors must be
   factors.
2. Check the fit: `pm_check(model)` (outliers, normality, variances, overdispersion), `residplot(model)`.
3. Means and comparisons:
   ```r
   pm <- predictmeans(model, "A:B", atvar = "B", adj = "tukey")
   pm$means; pm$pairs; pm$settings     # stable tables: unrounded, fixed column names
   advice(pm)                          # read it every time
   ```
   Other questions: `contrastmeans()` (own contrasts, `specify_contrast()`, `contrast_family()`),
   `pm_joint()` (F tests, SAS SLICE), `pm_slopes()` (slopes of a covariate), `covariatemeans()` / `semipred()`
   (curves along a covariate, differences of curves), `permmodels()` + `predictmeans(permlist = )` (permutation
   p-values), `varcomp()`, `R2_model()`, `anova()` of lmer fits (Kenward-Roger F tests).
4. Plots draw from the result: `plot(pm)` or `ggplot2::autoplot(pm)`; curves: `plot(cm, panel = character(0))` for
   one panel.
5. Report: the means with SE and limits, the pairs with the adjusted p-values (`p.adj`), the df method and
   adjustment from `pm$settings`, and every caution from `advice()`. For a paper: `pm_publish(pm)` (table with
   those notes; `format(tb, "latex")`, `flextable::as_flextable(tb)`) and `pm_inline()` for numbers in the text.

## Rules for reporting

- `advice(x)` returns `id`, `level` (`"caution"`: the result may mislead as it stands; `"note"`: a choice worth
  knowing) and `text`. Pass every caution on to the user in plain words, with what to do. Never drop it. The ids are
  stable and listed in `?advice`.
- Say which scale a number is on. `estimate`, `conf.low`, `conf.high` are on the model (link) scale; `response*`
  columns are back-transformed (a unit with random effects zero, unless `bias_adjust = TRUE`). Tests are on the
  link scale.
- `conf.low`/`conf.high` of means are not for comparing means: use the pairs, the letters (`group`) or the
  comparison intervals (`comparison.low`/`.high`).
- `p.value` is unadjusted, `p.adj` is adjusted by `adj` (within each `atvar` level). Many tests with
  `adj = "none"` give advice `many_tests_unadjusted`.
- Kenward-Roger SEs and df are the default for REML lmer fits; `vcov_adjust = FALSE` gives the 1.x numbers.
- Complete separation (a level with all-zero counts or all-0/1 outcomes; advice `param_at_boundary`): the
  results that use it have no SE, limits or p-value, and the estimate shows its limit (`-Inf`/`+Inf`; on the
  response scale 0, 1 or Inf). Report it as having no finite estimate on the link scale. On the response scale
  the estimate is its limit (0, 1, or Inf for a ratio): report that value and say it has no SE, limits or
  p-value. Give the remedy the advice text gives.
- `NA` with `estimable = FALSE`: the mean cannot be estimated from this design. Report it, do not impute.
  Empty cells and confounded factors are different: the mean is the average over the cells that exist
  (`estimable = TRUE`), with a warning and advice naming them; report that it is such an average.
- Do not run tests the user did not ask for, and do not switch the df method, weights or adjustment silently:
  state any choice made.

## Pitfalls

- `modelterm` names a term of the model; the order of the factors in it (`"A:B"` or `"B:A"`) does not matter.
- `adj = NULL` (default) asks for no comparisons: `pm$pairs` is still made for up to 100 means, unadjusted
  (`p.adj` = `p.value`). Give `adj` (e.g. `"tukey"`, `"holm"`, `"mvt"`) for adjusted p-values and the letters.
  `pairwise` is deprecated.
- GLMMs: back-transformed means are those of a typical cluster; ratios and odds ratios (`ratio`, `odds.ratio`
  in `pm$pairs`) do not depend on this.
- Permutations: `ncore = 1` by default; set `seed` for reproducible p-values; the smallest p-value is
  1/(nperm + 1). A p-value of NA means no resample gave a statistic; report it as missing, not as 1.
- "The data of the fit have changed since it was made": the data frame was changed after fitting. Refit, or give
  the fit's data in `data`.
- Response-scale limits of NA (a message says why): the interval lies outside the values the response can take
  or crosses the pole of `1/y`. Report the model-scale limits instead.
