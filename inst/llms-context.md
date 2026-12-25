# predictmeans: context for AI assistants and scripted use

The full reference now lives in the agent skill shipped with the package, one file per topic:
`system.file("skills/predictmeans", package = "predictmeans")`. Read `SKILL.md` there first (workflow, rules for
reporting, pitfalls), then only the reference file the task needs:

| Topic | File (in `references/`) |
|---|---|
| Which model for the design: experimental units, split plots, repeated measures, covariates, overdispersion, several responses, field and multi-site trials (dwreml) | `design.md` |
| Arguments of `predictmeans()`, every column of `means`, `pairs`, `settings` | `results.md` |
| GLM/GLMM, transformed response, response scale, ratios, empty cells, separation | `scales.md` |
| Contrasts, joint F tests, slopes, robust SEs, ANOVA, variance components, R2 | `contrasts.md` |
| Means at covariate values, curves along a covariate, differences of curves, `semireg()` smooths, gam | `curves.md` |
| Permutation, randomisation and bootstrap tests | `resampling.md` |
| Tables and figures for a paper or report | `publishing.md` |
| brms, rstanarm, MCMCglmm fits | `bayesian.md` |

```r
d <- system.file("skills/predictmeans", package = "predictmeans")
cat(readLines(file.path(d, "SKILL.md")), sep = "\n")
cat(readLines(file.path(d, "references", "results.md")), sep = "\n")
```

Full documentation: the help pages, `browseVignettes("predictmeans")` and https://dongwenluo.github.io/predictmeans/.
