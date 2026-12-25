# predictmeans <img src="man/figures/logo.png" align="right" height="139" alt="predictmeans logo" />

Predicted (least-squares) means, standard errors, LSDs, pairwise comparisons and
contrasts for linear, generalized linear and mixed models: `aov`, `lm`, `glm`, `gls`,
`lme`, `lmer`, `glmer`, `glmmTMB`, `gam`, semiparametric `semireg`, ordinal, categorical
and survival models, `mmrm`, `betareg`, `scam`, `sommer`, `dwreml` (AR1 x AR1 field trials,
factor analytic models), several responses at once (`lm(cbind(y1, y2) ~ ...)`, `VGAM::vglm`),
Bayesian `brms`, `rstanarm` and `MCMCglmm` fits, and other classes through emmeans. Kenward–Roger, Satterthwaite or containment degrees of
freedom; permutation and bootstrap tests; R² and variance components for mixed models;
model checks; tables and figures for a paper. On CRAN since 2014.

## Why predictmeans

- **Defaults chosen on evidence**: Kenward–Roger df and adjusted SEs for REML `lmer`;
  permutation p-values (b + 1)/(B + 1); `aov` with `Error()` analysed by strata (SEs
  from stratum mean squares, as Genstat); means over empty cells average the observed
  cells with equal weight, with a warning.
- **Checked against outside references** in the tests: real SAS PROC MIXED and Genstat
  runs, pbkrtest, `nlme::lme` and emmeans.
- **Robust**: stops with a clear message rather than return a silently wrong answer.
- **Advice from the data**: one line on what to do when this fit needs it (empty cells,
  singular fit, small df, complete separation, ...); `advice(x)` returns it,
  `options(predictmeans.advice = FALSE)` turns it off.
- **Reproducible**: resampling results are identical for any `ncore`.
- **Compared with emmeans and marginaleffects**: the same means and SEs where they should
  agree. predictmeans adds checked mixed-model df, LSDs and letters, rules for unbalanced
  data, permutation tests, smooth curves in mixed models and report tables, for designed
  experiments. emmeans and marginaleffects cover many more model classes and non-linear
  quantities. See "predictmeans, emmeans and marginaleffects" in `vignette("predictmeans")`.

## Workflow

![From a fitted model to the report: diagnostics, tests, means and contrasts, variance components, then tables and plots](man/figures/workflow.webp)

## Installation

1. From CRAN (vignettes included):

   ```r
   install.packages("predictmeans")
   ```

2. The development version from GitHub, without vignettes (quicker):

   ```r
   install.packages("pak")
   pak::pkg_install("dongwenluo/predictmeans")
   ```

3. The development version from GitHub, with its vignettes:

   ```r
   install.packages("pak")
   options(pkg.build_vignettes = TRUE)    # without this pak installs no vignettes from GitHub
   pak::pkg_install("dongwenluo/predictmeans", dependencies = TRUE)   # TRUE: also the packages the vignettes use
   browseVignettes("predictmeans")
   ```

## Example

```r
library(predictmeans)
Oats <- as.data.frame(nlme::Oats)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats)

pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
summary(pm)
pm$means     # one row per mean: estimate, std.error, df, conf.low, conf.high, group, n, ...
pm$pairs     # one row per comparison: estimate, std.error, df, limits, statistic, p.value, p.adj, ...
advice(pm)   # cautions for this fit and these data, if any
ggplot2::autoplot(pm)
pm_publish(pm)   # a table for a paper: letters, SE, notes; also LaTeX, Markdown, Word
```

Every `predictmeans()` result has two data frames with fixed column names, `means` and
`pairs`, and a list `settings` (how they were computed); `as.data.frame()`, `tidy()`,
`coef()` and `vcov()` work on it. In R Markdown or Quarto a result shows its `pm_publish()` table;
`options(predictmeans.knit = "console")` keeps the console view.

## Main functions

| Task | Function |
|---|---|
| Means and pairwise comparisons | `predictmeans()`, `covariatemeans()`, `survmeans()` |
| Contrasts | `specify_contrast()`, `contrast_family()`, `contrastmeans()` |
| Joint tests (slices) and slopes | `pm_joint()`, `pm_slopes()` |
| Resampling tests | `permmodels()`, `permlmer()`, `bootmodels()` |
| Semiparametric models | `semireg()`, `semireg_tmb()`, `semipred()` |
| Variance components, R², heritability | `varcomp()`, `R2_model()`, `heritability()` |
| Factor analytic models of multi-site trials (`dwreml`) | `pm_fa()` |
| Model checks and advice | `pm_check()`, `residplot()`, `residvariogram()`, `CookD()`, `advice()` |
| Tables, model equations and figures for a paper | `pm_publish()`, `pm_inline()`, `pm_equation()`, `pm_figure()`, `pm_save()` |
| Reference grid / K matrix | `Kmatrix()` |

## Documentation

The [package website](https://dongwenluo.github.io/predictmeans/) has the help pages, the
vignettes (getting started; checking the model; contrasts, joint tests and slopes; link
and response scale; permutation and bootstrap tests; smooth curves in mixed models;
missing cells and non-estimable means; R² for mixed models; matching SAS PROC MIXED;
migrating from version 1.x) and articles with worked examples (one trial from the plan to the
report, plots by question, ordinal and categorical responses, survival, spatial field trials,
variance structures with `dwreml`, tree improvement, Bayesian fits, other model classes).

An agent skill (the open Agent Skills format: Claude Code, Claude apps and other agents) is installed with the
package. It tells the agent how to use predictmeans, which reference file to read for the task (result tables,
scales, contrasts, curves, resampling, tables for a paper, Bayesian fits) and to pass on every caution of
`advice()`. Copy its folder into the agent's skills folder, for example for Claude Code:

```r
dir.create("~/.claude/skills", recursive = TRUE, showWarnings = FALSE)
file.copy(system.file("skills", "predictmeans", package = "predictmeans"), "~/.claude/skills", recursive = TRUE)
```

Other assistants can read the same files directly; `system.file("llms-context.md", package = "predictmeans")`
lists them.
