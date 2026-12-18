# Link and response scale, empty cells, separation

## GLM and GLMM

```r
library(predictmeans)
data(Drug)
g <- glm(cbind(R, N - R) ~ Drug + log10Dose, family = binomial, data = Drug)
pm <- predictmeans(g, "Drug", adj = "none")
summary(pm)
pm$means     # estimate on the logit scale; response* columns are probabilities
pm$pairs     # odds.ratio with limits
```

- Tests, letters, `conf.low`/`conf.high` are on the link scale; `response*` columns are back-transformed.
- Back-transformed GLMM means are those of a unit with all random effects zero (a typical cluster), averaged on
  the link scale. `bias_adjust = TRUE` (with `sigma`) gives population means (emmeans' `bias.adjust`);
  `average = "response"` averages the back-transformed cells (emmeans' `regrid()`). Ratios and odds ratios do not
  depend on this.
- Overdispersion: check it before using Poisson or binomial p-values (`pm_check(model)`; design.md). Quasi
  families, `MASS::glm.nb`, a unit-level random effect or glmmTMB families all work with `predictmeans()`; say
  which one was used.
- Poisson/binomial `glm`: z tests (`df_method = "asymptotic (z)"`). GLMMs: inner-outer df.
- Zero-inflated glmmTMB: `mean_type = "overall"` for (1 - pi) mu; the default is the count part's mean.

## Transformed response

```r
predictmeans(lmer(log(y) ~ A + (1 | block), data = d), "A", trans = exp)   # geometric means; ratios in pairs
```

A response transformation found in the formula is used without `trans`. `settings$back_transform` says what the
back-transformed numbers are. After `log(y)` they are geometric means (medians), not arithmetic means: say so;
`bias_adjust = TRUE` gives arithmetic means (sigma from the fit; `sigma =` sets it).

## Empty cells and confounded factors

- Cell means of unobserved combinations are not shown. A mean over an empty cell averages the observed cells
  (warning, advice `empty_cells`); its pairs are compared on the cells both means have (column `over`).
- Factors confounded in the data (each pasture on one farm): the means average over the combinations that exist,
  with a warning naming the factors. Write the nesting (`A/B`) or drop the aliased factor; `weights = "cells"`
  for frequency-weighted means.
- Means that cannot be estimated are NA (`estimable = FALSE`); their estimable differences are kept. Check
  `estimable` and `n`.

## Complete separation

A level with all-zero counts or all-0/1 outcomes (advice `param_at_boundary`): results that use it have no SE,
limits or p-value; the estimate shows its limit (`-Inf`/`+Inf`; response scale 0, 1 or Inf; NA where the sign is
not determined). The signs agree with detectseparation. Report that level as having no finite estimate, with no
SE, limits or p-value (`null`, not 0, in machine-readable output); an exact binomial interval
(`binom.test()`) for it may be given, labelled as such.
