# semireg / semireg_tmb / semipred: review and plan (2026-11-29)

Starting point: `main` dde9b13 (after the clean-up: `semipred()` in stages, `pm_semireg_means()` in steps).
An outside review (another AI, at 75ecf98) was used as a list of claims to test, not as instructions.
Each claim was checked against the code, and reproduced where possible
(script: scratchpad `claims.R`; the cases become regression tests in step 1).

## 1. Claims checked

| # | Claim | Verdict | Evidence |
|---|---|---|---|
| A | Several user smooths on the same covariates overwrite each other | **Confirmed, worse than stated** | 3 `s(u, v, bs = "user")` terms -> one block `s_u_v`; the fit silently holds one smooth. `pm_sm_name()` sees only data names, not earlier blocks (`R/semireg-smooth.R`, block loop) |
| B | `bias_adjust` can return impossible probabilities | **Confirmed** | binomial, `sigma = 5`: response -0.12 where the integral is 0.54. `pm_bias_funs()` (`R/back-transform.R`) reads disagreement of two Gauss-Hermite rules as "mean not finite" and falls back to the second-order formula. Shared by predictmeans/covariatemeans: all front ends affected |
| C1 | `subset =` with a smooth fails | **Confirmed** | `semireg(y ~ s(u), subset = u > .2)`: `all(dim(Zt[rowsi, ]) == dim(smoothZt[[i]]))` stop; the basis is built before the subset |
| C2 | `null = "constant"` also gets a slope | **Confirmed** | fixed part `(Intercept) + u`; `pm_sm_fixed_terms()` accepts a larger span |
| D | Named columns of `at` are ignored | **Confirmed** | `at = cbind(v = .2, u = .8)` predicts at u = .2, v = .8: `colnames(at) <- covariate` overwrites |
| E | Boundary hides points, but the test of equal surfaces uses all of them | **Confirmed by the code** | `pm_sp_contrast()`: `curve_test` from all points; only `pairs` filtered; `pred_df` not filtered. Documented as "where predictions are shown", but the test's domain is not said |
| F1 | No lme4 convergence check | **Confirmed** | `optimizeLmer()`/`mkMerMod()` without `checkConv()`; `@optinfo$derivs` NULL; `control$checkConv` ignored |
| F2 | The formula environment is replaced | **Confirmed** | a basis function local to the function that made the formula: "object 'bb' not found" (`environment(formula) <- parent.frame()`) |
| F3 | A saved fit fails in a new R session | **Confirmed** | `readRDS()` + `semipred(unconditional = TRUE)`: "NULL value passed as symbol address" (the stored `devfun` holds external pointers) |
| G | Settings say "unconditional" when the correction was not available | **Confirmed by the code** | `pm_semi_design()` silently keeps V when `pm_sr_uncond_cached()` is NULL; `unc` is set separately in `pm_sp_curves()` |
| H | `dev/` simulations call removed arguments | **Confirmed** | `prt`, `covariateV`, `smoothZ`, `simultaneous` in `sim-curve-difference.R`, `sim-semipred-deriv.R`, `sim-semipred-df.R`, `sim-semireg-*.R` |
| I | No `predict()` method, no prediction matrix | **Confirmed** | no `predict.semireg`; the matrix exists internally (`pm_semi_design()$D_mx`) |
| J | User basis must have full column rank | **True; partly a valid restriction** | Rank deficiency *within* the basis is harmless for lme4 (Lambda'Z'Z Lambda + I is always positive definite): it can be allowed. Overlap with the fixed part (the null-space check) must stay: it confounds fixed and random parts |
| K | `te()` -> `t2()` should be opt-in | **Disagree in part** | the maintainer's decision (2026-11-21) is to fit `t2()` with a message. Keep it; add the requested and fitted terms to the fit's smooth table, so the change is recorded |
| L | Random-slope integration via v_i = z_i' Sigma z_i | **Valid extension** | `pm_bias_sigma2()` takes one sigma^2; row-wise variance is a contained change in the one place (`R/response-scale.R`) |
| M | "Unconditional" equals mgcv's correction | **Documentation point** | ours is the first-order term J V_theta J'; mgcv also adds a second-order term (`test-semireg-engine.R` says so); the help must say "first-order" |
| N | Simultaneous bands are simultaneous over the grid only | **Documentation point** | true: max-\|t\| over the given points; say so, and record the points used |
| O | Structured user bases (several named blocks, shared variances, explicit null space) for LVIS/PSANOVA | **Valid, large** | after A and J; needs its own design note |
| P | Response-scale averaging across front ends | **Defer** | touches `predictmeans()`/`covariatemeans()` decisions; not a semireg step |

## 2. Plan (one step per message; each with tests, NEWS, O16)

**Block 1. Correctness (wrong results that look right)**
1. **A** Unique block names: allocate names against earlier blocks; a shared variance only through `id`. Test: 3 user bases on (u, v) give 3 blocks and match `gam()` with the same bases (REML, 1e-6).
2. **B** `pm_bias_funs()`: an adaptive rule (more Gauss-Hermite points, then `integrate()`), and the result checked against the response range (probabilities in [0, 1]). Taylor only when asked (`bias_adjust = "taylor"`). A true pole (reciprocal near 0) stops with a message. Reference: `integrate()` to 1e-6, for logit, probit, log and inverse links.
3. **C1** One set of rows: apply `subset`/`na.action` to the data first, then build bases, weights and offset from it. Test: subset = prefiltered data (logLik, coefficients, 1e-8), with weights and offset.
4. **C2** Null space: try the candidate fixed parts from smallest to largest and take the first that spans exactly. Test: `null = "constant"` has no slope.
5. **D** `at`: match named columns to `covariate`, accept a data frame, stop on missing or duplicated names; position only for unnamed matrices.
6. **E** Boundary: filter the points before the band and the test, so every table, the test and `pred_df` use the same points. The settings record the number of points.

**Block 2. Reliability**
7. **F1** Run lme4's `checkConv()` with `control$checkConv`; store the result; advice on failure.
8. **F2** Keep the user's formula environment (for evaluating bases); the package's own evaluation uses an enclosure, not a replacement.
9. **F3** Rebuild `devfun` from stored R data when the pointer is dead (`pm_sr_refit()` path). Test: `saveRDS()`, new process, `semipred(unconditional = TRUE)` = same session.
10. **G** The settings record `vcov` requested, used, and why (a fallback says so; also the df fallback). The advice engine gets one line.
11. **H** Update the `dev/sim-*` semireg scripts to the 2.0 API. Run one replication per scenario as a smoke test, and save seeds, versions and counts.

**Block 3. Prediction interface**
12. **I** `predict.semireg(newdata, type = c("link", "response", "terms", "lpmatrix"), se.fit, re_form)`, built on `pm_semi_design()` (one design function for all). Checked against `semipred()` and, for the gaussian case, `gam()`.
13. **L** Row-wise mixing variance for the population average (random slopes), in `pm_bias_sigma2()`; checked by `integrate()` and simulation.
14. **M, N** Help text: first-order correction; bands simultaneous over the given points (the points stored in the settings).

**Block 4. Bases (design note first: `dev/review-semireg-bases.md`)**
15. **J** Allow rank-deficient user bases (keep the null-space check). Check against `gam()` with the same penalty.
16. **O** Structured user basis: a list of named blocks, an explicit null space, `id` for shared variances, and optional derivative functions. Reference: the maintainer's LVIS/PSANOVA example against the original nlme fits.
17. **K** Store the requested and fitted smooth terms (te -> t2) in the fit's table.

**Block 5 (later).** Joint tests of several smooth components (`anova.semireg` with a set of blocks). Covariance solves restricted to the needed rows (benchmarks first).

Each block ends with the Rule no. 1 review (high effort for blocks 1, 3 and 4), R CMD check and one pull request. The clean-up snapshot (`dev/snapshot-semireg.R`) shows that results not meant to change did not change.

## Questions for an outside check
- Check: is lme4's penalised least squares well defined when the random-effects design Z is rank deficient (Lambda'Z'Z Lambda + I positive definite)?
- Check: is E[plogis(eta + s Z)], Z standard normal, in (0, 1) and finite for every eta and s?
- Check: does mgcv's `vcov(gam, unconditional = TRUE)` add a second-order term beyond J V_theta J'?
- Check: is a max-|t| band over a finite grid of points narrower than, or equal to, the band over the whole continuous curve?
- Check: does `t2()` give independent random effects for each penalty, where `te()` does not?
