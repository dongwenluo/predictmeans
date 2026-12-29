# Permutation, randomisation and bootstrap tests

```r
library(predictmeans)
Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats)

# p-values for terms and pairs (Freedman-Lane by default; lm, aov, glm, lme, gls, lmer, glmer, glmmTMB)
perm <- permmodels(fm, nperm = 999, seed = 1)
predictmeans(fm, "nitro", permlist = perm, adj = "tukey")$pairs
permstats(perm)        # effect sizes; param.size = rejection rate of the parametric test

# randomisation test: permutations within blocks
idx <- permindex(Oats, block = "Block", nsim = 999, seed = 1)
permmodels(lm(yield ~ Block + nitro, data = Oats), perms = idx)$ANOVA

# random effects, or any two nested mixed models
# permlmer(fm0, fm1, nperm = 999, seed = 1)
```

- `ncore = 1` by default; set `seed` for reproducible p-values (identical for any `ncore`). The smallest
  p-value is 1/(nperm + 1). A p-value of NA means no resample gave a statistic: report it as missing.
- With `permlist`: `adj = "tukey"`/`"mvt"` is the single-step, `adj = "westfall"` the step-down max-|t|
  (Westfall-Young); `"scheffe"` is not available; Kenward-Roger is not used.
- GLMs/GLMMs are permuted on the link (working) scale; `permlmer()` uses randomised quantile residuals for 0/1
  responses. `refit = FALSE` is faster for mixed models.
- Unequal variances in lm/glm: `permmodels(fit, robust = TRUE)` (HC3 statistics with sign flips).
- `method = "raw"`: permutes the response (lm, glm) or the fitted values plus decorrelated residuals (mixed
  models), refitting each time; the default (`"auto"`) is Freedman-Lane, which permutes residuals per test.
- `permcombine(y1 = perm1, y2 = perm2)`: combine several responses made with the same permutations (same rows,
  seed and nperm); Fisher or Tippett, min-p adjusted p-values.
- `semireg()` fits: `permmodels(fit)`, `bootmodels(fit)`, `CookD(fit)`, `simulate(fit)`; never `fit$semer`.
- `bootmodels()`: bootstrap. Advice `few_permutations` and `failed_resamples` say when to rerun.
