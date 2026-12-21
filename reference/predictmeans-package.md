# Predicted Means for Linear and Semiparametric Models

This package provides functions to diagnose and make inferences from
linear, generalized linear, mixed and semiparametric models, such as
those obtained from 'aov', 'lm', 'glm', 'gls', 'lme', 'lmer', 'glmer',
'glmmTMB', 'gam' and 'semireg'. Inferences include predicted means and
standard errors, contrasts, multiple comparisons, permutation tests,
adjusted R-square, graphs (`autoplot()`), and tables, model equations
and figures for a paper
([`pm_publish`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md),
[`pm_equation`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md),
[`pm_figure`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)).
Vignettes (`browseVignettes("predictmeans")`) show worked examples. For
AI assistants, an agent skill is installed with the package:
`system.file("skills/predictmeans", package = "predictmeans")` (a
`SKILL.md` with the workflow and reporting rules, and one reference file
per topic: result tables, scales, contrasts, curves, resampling, tables
for a paper, Bayesian fits);
`system.file("llms-context.md", package = "predictmeans")` lists those
files.

## Details

|          |              |
|----------|--------------|
| Package: | predictmeans |
| Type:    | Package      |
| License: | GPL (\>= 2)  |

## Workflow

![From a fitted model to the report: diagnostics, tests, means and
contrasts, variance components, then tables and
plots](figures/workflow.webp)

## What predictmeans aims for

- Defaults chosen on evidence (simulation, literature): Kenward-Roger df
  and adjusted SEs for REML `lmer` fits; permutation p-values \\(b +
  1)/(B + 1)\\, never 0; Genstat-style stratum SEs for `aov` models with
  `Error()` strata.

- Checked against outside references: SAS PROC MIXED and Genstat runs
  ([`dev/sas`](https://github.com/dongwenluo/predictmeans/tree/main/dev/sas),
  [`dev/genstat`](https://github.com/dongwenluo/predictmeans/tree/main/dev/genstat)),
  pbkrtest, nlme and emmeans, in tests with stated tolerances.

- Works across `lm`, `glm`, `aov`, `lmer`, `glmer`, `lme`, `gls`,
  `glmmTMB`, `gam` and `semireg` fits; when a result cannot be computed
  correctly it stops with a clear message.

- Advice triggered by this fit and data, read with
  [`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md).

- Results are the same for any `ncore`.

## References

Welham, S., Cullis, B., Gogel, B., Gilmour, A., & Thompson, R. (2004),
*Prediction in linear mixed models*, Australian and New Zealand Journal
of Statistics, 46(3), 325-347.

## See also

[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
[`autoplot.predictmeans`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md),
[`tidy.predictmeans`](https://dongwenluo.github.io/predictmeans/reference/tidy.predictmeans.md),
[`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md),
[`pm_check`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md),
[`pm_publish`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md),
[`pm_equation`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)

## Author

Dongwen Luo, Siva Ganesh, John Koolaard and James Curran

Maintainer: Dongwen Luo \<dongwen.luo@agresearch.co.nz\>
