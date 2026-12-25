# Contrasts, joint tests, slopes, ANOVA, variance components

```r
library(predictmeans)
Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats)

# own contrasts by level names
K <- Kmatrix(fm, "nitro:Variety")
cm <- specify_contrast(K, N_Victory = `0.6:Victory` - `0:Victory`)
as.data.frame(contrastmeans(fm, "nitro:Variety", ctrmatrix = cm))

# standard families: "trt.vs.ctrl" (Dunnett), polynomial, ...
contrastmeans(fm, "nitro", ctrmatrix = contrast_family(Kmatrix(fm, "nitro"), "trt.vs.ctrl"),
              adj = "mvt")$contrasts

# joint F tests: nitrogen within each variety (SAS SLICE)
pm_joint(fm, "nitro:Variety", by = "Variety")

# slopes of a numeric covariate by group
Oats2 <- as.data.frame(nlme::Oats)
fm2 <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats2)
sl <- pm_slopes(fm2, "nitro", "Variety", adj = "tukey")
sl$slopes; sl$pairs
```

- `pm_slopes()` slopes are on the link scale by default; `scale = "response"` gives the change of the mean per unit
  (counts or probability per unit for a GLM) at one `at` (default: the covariate's mean); read `advice()` for
  which mean it is (a typical cluster, offset at 0).

- Every comparison table (`predictmeans()$pairs`, `contrastmeans()$contrasts` with first column `contrast`,
  `pm_slopes()$slopes`/`$pairs`, curve `$pairs`) uses `estimate`, `std.error`, `df`, `statistic`, `p.value`
  (unadjusted), `p.adj`, `conf.low`, `conf.high` and, with tukey, bonferroni, sidak, scheffe, mvt,
  `adj.conf.low`/`adj.conf.high`; `ratio` or `odds.ratio` on log/logit scales; `response` with its limits: the
  difference (contrast) of the back-transformed means (probabilities, counts).
- A saved result stands for the model: `contrastmeans(pm, "trt.vs.ctrl", adj = "mvt")`, same df.
- F tests (`pm_joint()`, `contrastmeans(joint = TRUE)$joint`) use `df1`, `df2`, `statistic` (F; `$F.ratio` still reads it), `p.value`.
  Use the named tables (`$contrasts`, `$joint`), not the first, rounded list element.
- `vcov = "HC3"` (or `~ cluster`) gives robust SEs in `predictmeans()`, `contrastmeans()`, `pm_slopes()`,
  `pm_joint()`.
- `anova(lmer_fit)`: Type III F tests with Kenward-Roger df (no lmerTest needed); `ddf = "Satterthwaite"`,
  `type = "I"`/`"II"`; `anova(m1, m2)` is lme4's comparison.
- `varcomp(fm)`: variance components. `varcomp(fm, test = TRUE)`: an LRT per row with boundary mixtures (as SAS
  GLIMMIX COVTEST), the exact restricted LRT when the tested variance is the only random effect of a gaussian
  REML fit. Use `test_method = "bootstrap"` for GLMMs, small data and rows the warning flags (the default is
  conservative there).
- Dunnett (each treatment against one control): `contrast_family(Kmatrix(fm, "trt"), "trt.vs.ctrl")` with
  `adj = "mvt"`, as above.
- `R2_model(fm)`, `R2_model(fm, method = "nakagawa")`; non-gaussian models: R2 on the link scale.
- Also: `se_ranef()` (random effects, BLUPs, with SEs and t limits that allow for the estimated variances),
  `heritability()`, `pm_fa()` (factor analytic summary of a multi-site `dwreml` fit), `residvariogram()` (spatial checks), `CookD()`, `df_term()`.
