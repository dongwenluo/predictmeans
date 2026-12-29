# Curves along a covariate and smooths

Contents: which function; covariatemeans(); differences of curves; semireg() smooths; semipred(); gam and
spline bases.

## Which function

| Question | Use |
|---|---|
| Treatment means at one value of a covariate (e.g. at x = 40, or adjusted to the mean of a baseline) | `predictmeans(model, "A", covariate = list(x = 40))` (a named list of values; default: the covariate's mean) |
| Means of each group along a range of the covariate | `covariatemeans(model, "A", covariate = "x")` (the variable's name) |
| Over which range two curves differ | `covariatemeans(..., contr = , band = "simultaneous")` or `semipred(..., contr = , band = "simultaneous")` |
| Slope per group of a straight line, and whether slopes differ | `pm_slopes(model, "x", "A")` (contrasts.md) |
| Slope of a smooth curve along x | `semipred(fit, "A", "x", deriv = 1)` |

`covariate` means different things in `predictmeans()` (values) and `covariatemeans()` (a name): do not swap
them. A mean at a covariate value far from the observed range of a group is an extrapolation: check
`range(d$x)` per group and say so.

## covariatemeans()

```r
cm <- covariatemeans(model, "A", covariate = "x")
cm$means                                  # = as.data.frame(cm)
ggplot2::autoplot(cm)                     # or plot(cm); plot(cm, panel = character(0)) for one panel
```

Class `c("covariatemeans", "pm_curves")`; nothing is drawn during the call. `cm$means`: factor columns, the
covariate under its own name, `estimate`, `std.error`, `df`, `conf.low`, `conf.high` (model scale), and
`response*` columns when back-transformed. `cm$settings` as for `predictmeans()` plus `covariate`, `contrast`,
`band`, `test`. `bias_adjust = TRUE`: the mean of the response instead of the typical cluster.

## Differences of curves

```r
cm <- covariatemeans(model, "A", covariate = "x", contr = c("a1", "a3"), band = "simultaneous")
cm$pairs; cm$significant
```

`cm$pairs`: `level1`, `level2`, the covariate, `estimate` (`a1` - `a3`, model scale), `std.error`, `df`,
pointwise `conf.low`/`conf.high`, `statistic`, `p.value`; with `band = "simultaneous"` also `p.adj`,
`adj.conf.low`, `adj.conf.high` (Scheffe over the covariate: "over which range do the curves differ"). Report
ranges from the simultaneous band; pointwise ranges give advice `pointwise_regions`. `cm$settings$test` is the
joint F test of equal curves.

## semireg() smooths

```r
fit <- semireg(y ~ A + s(x, by = A) + (1 | Block), data = d)
```

- Smooths in the formula with mgcv bases; fixed terms (`A + A:x`) are added automatically. `bs = "os"`
  (O'Sullivan), `xt = list(knots =, range =)`, numeric `by`, `bs = "fs"`, `s(x1, x2)`,
  `bs = "ztps"`, `bs = "user"` with `xt = list(basis = f)`.
- `s(x, f)`, `s(x, f1*f2)`: common curve plus deviation curves, a variance per factor term. `(s(x) | id)`:
  subject curves. `t2(x1, x2)` tensor products (`te()` fitted as `t2()`, `ti()` refused: use gam).
- Equal to `gam(method = "REML")`. Write smooths only as `s()`/`t2()` terms in the formula
  (`vignette("migrating")` for older code).
- `anova(fit)`: fixed effects plus an LRT of each smooth variance. `semireg_tmb()` needs glmmTMB.
- `predictmeans()` on a gaussian semireg fit: means with the smooth included, Satterthwaite df. Contrasts and joint
  tests: `contrastmeans(fit, "A", "trt.vs.ctrl")`, `pm_joint(fit, "A")`; at another x pass the result:
  `contrastmeans(predictmeans(fit, "A", covariate = c(x = 5)), "trt.vs.ctrl")`.

- `gam()`, `bam()` with random effects as `s(g, bs = "re")`: Satterthwaite df by default. Not for `gamm()$gam` and
  `gamm4()$gam` (residual df, too many for whole-plot or between-block comparisons): use `semireg()` or `gam()`.
- Never pass `fit$semer` for means, contrasts, tests, curves or slopes: the smooths are random effects there and held at
  0 (advice `smooths_left_out`). It is for `permlmer()` and lme4's own functions.

## semipred()

```r
sp <- semipred(fit, "A", "x")                         # curves
semipred(fit, "A", "x", contr = c(1, 3))              # difference of two curves
semipred(fit, "A", "x", contr = "pairwise", band = "simultaneous")   # all pairs: one band, one test table
semipred(fit, "A", "x", contr = list("c vs a, b" = c(a = -.5, b = -.5, c = 1)))   # any contrast (weights sum to 0)
semipred(fit, "A", "x", deriv = 1)                    # slopes, with bands
```

Class `c("semipred", "pm_curves")`: `$means` (NULL with `contr` or `deriv`), `$slopes` (with `statistic`,
`p.value` of slope = 0), `$pairs`. Pointwise t limits in `conf.low`/`conf.high`; `band = "simultaneous"` adds
`adj.conf.*` and `p.adj` (smallest 1e-4). Limits are two-sided at `conf_level`. `$significant`
gives the ranges. Several contrasts: `settings$test` has a row for each, `p.value` for it alone and `p.adj` for all
contrasts and points together (simultaneous). For a multi-factor term, `contr` takes positions or labels (`"Lamb:Resistant"`).

## gam and spline bases

- `mgcv::gam()`: means through `predict.gam(type = "lpmatrix")`; non-gaussian families use
  `vcov(fit, unconditional = TRUE)` by default. Multi-predictor families (gaulss, ziplss, ...) use the first
  predictor (advice `gam_first_predictor`).
- Formula bases (`bs()`, `ns()`, splines2, `poly()`, `rms::rcs()`) work in lm/lmer/glmmTMB.
- scam fits (monotone or convex smooths) give means, contrasts, curves and slopes; gss, SpATS, fields fits stop with
  what to use.
- semireg's bases (`os`, `ztps`, `lvis`, `pspline2d`, `user`) also work in `s()` of gam, gamm4 and brms (the same
  fit as semireg). A spline given as a matrix in a random term (`sommer::vsm(ism(Z))`, `nlme::pdIdent(~ Z - 1)`,
  `(0 + Z | g)`) gives right treatment differences, but curves and slopes are its straight-line part only (advice
  `random_matrix`): fit curves with `s()`.
