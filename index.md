# predictmeans

Predicted (least-squares) means, standard errors, LSDs, pairwise
comparisons and contrasts for linear, generalized linear and mixed
models: `aov`, `lm`, `glm`, `gls`, `lme`, `lmer`, `glmer`, `glmmTMB`,
`gam`, semiparametric `semireg`, ordinal, categorical and survival
models, `mmrm`, `betareg`, `scam`, `sommer`, `dwreml` (AR1 x AR1 field
trials, factor analytic models), several responses at once
(`lm(cbind(y1, y2) ~ ...)`,
[`VGAM::vglm`](https://rdrr.io/pkg/VGAM/man/vglm.html)), Bayesian
`brms`, `rstanarm` and `MCMCglmm` fits, and other classes through
emmeans. Kenward–Roger, Satterthwaite or containment degrees of freedom;
permutation and bootstrap tests; R² and variance components for mixed
models; model checks; tables and figures for a paper. On CRAN since
2014.

## Why predictmeans

- **Defaults chosen on evidence**: Kenward–Roger df and adjusted SEs for
  REML `lmer`; permutation p-values (b + 1)/(B + 1); `aov` with
  `Error()` analysed by strata (SEs from stratum mean squares, as
  Genstat); means over empty cells average the observed cells with equal
  weight, with a warning.
- **Checked against outside references** in the tests: real SAS PROC
  MIXED and Genstat runs, pbkrtest,
  [`nlme::lme`](https://rdrr.io/pkg/nlme/man/lme.html) and emmeans.
- **Robust**: stops with a clear message rather than return a silently
  wrong answer.
- **Advice from the data**: one line on what to do when this fit needs
  it (empty cells, singular fit, small df, complete separation, …);
  `advice(x)` returns it, `options(predictmeans.advice = FALSE)` turns
  it off.
- **Reproducible**: resampling results are identical for any `ncore`.
- **Compared with emmeans and marginaleffects**: the same means and SEs
  where they should agree. predictmeans adds checked mixed-model df,
  LSDs and letters, rules for unbalanced data, permutation tests, smooth
  curves in mixed models and report tables, for designed experiments.
  emmeans and marginaleffects cover many more model classes and
  non-linear quantities. See “predictmeans, emmeans and marginaleffects”
  in
  [`vignette("predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/predictmeans.md).

## Workflow

![From a fitted model to the report: diagnostics, tests, means and
contrasts, variance components, then tables and
plots](reference/figures/workflow.webp)

From a fitted model to the report: diagnostics, tests, means and
contrasts, variance components, then tables and plots

## Installation

1.  From CRAN (vignettes included):

    ``` r

    install.packages("predictmeans")
    ```

2.  The development version from GitHub, without vignettes (quicker):

    ``` r

    install.packages("pak")
    pak::pkg_install("dongwenluo/predictmeans")
    ```

3.  The development version from GitHub, with its vignettes:

    ``` r

    install.packages("pak")
    options(pkg.build_vignettes = TRUE)    # without this pak installs no vignettes from GitHub
    pak::pkg_install("dongwenluo/predictmeans", dependencies = TRUE)   # TRUE: also the packages the vignettes use
    browseVignettes("predictmeans")
    ```

## Example

``` r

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

Every
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
result has two data frames with fixed column names, `means` and `pairs`,
and a list `settings` (how they were computed);
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html),
[`tidy()`](https://generics.r-lib.org/reference/tidy.html),
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) work on it. In R Markdown
or Quarto a result shows its
[`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
table; `options(predictmeans.knit = "console")` keeps the console view.

## Main functions

| Task | Function |
|----|----|
| Means and pairwise comparisons | [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md), [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md), [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md) |
| Contrasts | [`specify_contrast()`](https://dongwenluo.github.io/predictmeans/reference/specify_contrast.md), [`contrast_family()`](https://dongwenluo.github.io/predictmeans/reference/contrast_family.md), [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md) |
| Joint tests (slices) and slopes | [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md), [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md) |
| Resampling tests | [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md), [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md), [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md) |
| Semiparametric models | [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md), [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md), [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md) |
| Variance components, R², heritability | [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md), [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md), [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md) |
| Factor analytic models of multi-site trials (`dwreml`) | [`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md) |
| Model checks and advice | [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md), [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md), [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md), [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md), [`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md) |
| Tables, model equations and figures for a paper | [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md), [`pm_inline()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md), [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md), [`pm_figure()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md), [`pm_save()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md) |
| Reference grid / K matrix | [`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md) |

## Documentation

The [package website](https://dongwenluo.github.io/predictmeans/) has
the help pages, the vignettes (getting started; checking the model;
contrasts, joint tests and slopes; link and response scale; permutation
and bootstrap tests; smooth curves in mixed models; missing cells and
non-estimable means; R² for mixed models; matching SAS PROC MIXED;
migrating from version 1.x) and articles with worked examples (one trial
from the plan to the report, plots by question, ordinal and categorical
responses, survival, spatial field trials, variance structures with
`dwreml`, tree improvement, Bayesian fits, other model classes).

An agent skill (the open Agent Skills format: Claude Code, Claude apps
and other agents) is installed with the package. It tells the agent how
to use predictmeans, which reference file to read for the task (result
tables, scales, contrasts, curves, resampling, tables for a paper,
Bayesian fits) and to pass on every caution of
[`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md).
Copy its folder into the agent’s skills folder, for example for Claude
Code:

``` r

dir.create("~/.claude/skills", recursive = TRUE, showWarnings = FALSE)
file.copy(system.file("skills", "predictmeans", package = "predictmeans"), "~/.claude/skills", recursive = TRUE)
```

Other assistants can read the same files directly;
`system.file("llms-context.md", package = "predictmeans")` lists them.
