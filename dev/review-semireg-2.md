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

Done (2026-11-29): A, J, B, C1, C2, D, E, O (block 1 complete) (bases `lvis`, `pspline2d`; product interaction and native Genstat defaults not yet checked against a Genstat run). Found during C1, still open: `update.semerMod()` (the random-part refit)
drops prior weights (pre-existing).

Block 2 done: F1 (2026-11-29; GLMMs default to bobyqa, the maintainer's choice), F2, F3, G, H, and `update.semerMod()` weights (block 2 complete). Its Rule no. 1 review (9 findings) closed: refits count a formula `offset()` once (also
on main: `anova()` smooth tests); `update()` stops on a changed fixed part; GLMM convergence check with glmer's
parameter count and `glmerControl()` accepted; convergence advice per engine; dense lvis/pspline2d penalties in
plain `gam()`; correction fallback said once with its reason; semireg fits timed in CI (bobyqa kept).

Block 3: I done (2026-11-29; `predict.semireg()`, types link/response/lpmatrix; no `terms`, see the dev log); L done (row-wise z' Sigma z for slopes and random curves in every front end); M, N done (block 3 complete). Its Rule no. 1 review (12 findings) closed: slopes on scale()/poly()/ns() via predvars; predict() response by the link; predictmeans() of semireg fits uses trans/bias_adjust/sigma; ratio advice when SDs differ; SDs recorded in curve settings; help on structures; NA rows and sparse design in predict(). Deferred: `predict()` with a group's fitted random effects (`re_form`-like), only on a concrete need (cross-validation within observed groups); it needs rules for new levels and which terms.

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

## 3. Spatial splines (LVIS, PSANOVA): test of the outside example (2026-11-29)

Data: the maintainer's upload (an outside AI's example: `lvis_basis.R` and `spats_export.R`, a simulated
15 x 10 trial with 3 missing plots, and `nlme` REML fits). It is kept as data, not committed. The stored
matrices were used as `bs = "user"` bases, one smooth per block, with fixed part `trt + block + cc*rr`.

| Model | Blocks (columns) | semireg | nlme reference |
|---|---|---|---|
| LVIS, separate variances | 14, 9, 126 | REML logLik -152.5726 (after step A) | -152.5726 |
| LVIS, one common variance | 149 on 147 plots | refused: rank 147 of 149 | -157.8039 |
| R SpATS PSANOVA | 15, 10, 15, 10, 150 | refused: rank 147 of 150 | -148.3152 |

- Step A was the condition: before it, the three LVIS blocks became one.
- The blocks with more columns than observed plots are blocked by four checks, in this order. Each was switched
  off in turn, as an experiment, and then restored:
  1. our rank check (J);
  2. our null-space check (on the observed rows every such block spans the constant);
  3. lme4's `check.nobs.vs.nlev` / `nRE` (can be set in `control`);
  4. the row alignment `dim(Zt[rowsi, ]) == dim(smoothZt)`, the same code as C1.
  So J must be done with C1, and the null-space check must use the declared null space (O), not the observed rows.
- Claim checked: the PSANOVA smooth-by-smooth block is whitened by the sum of the marginal penalty eigenvalues
  (`penalty_diagonal$f_col_f_row` = d_col + d_row exactly, column index fastest), not the product. So a
  PSANOVA basis cannot be made from two whitened 1-D bases; it needs its own constructor (or SpATS's matrices).
  Not checked: Genstat's "SpATS" against R's `SpATS::PSANOVA()` (no Genstat run; the claim is the outside
  AI's inference).
- Noise found: a lookup basis on a grid (rows of a stored matrix) gives the warning "fails just beyond the
  ends of the data" at every fit. For a grid basis, slopes are not defined, so this warning should come only
  with `deriv`.

A second outside example (maintainer's info, same data, at 75ecf98) reached the nlme REML of all three models
(within 3e-8) by two workarounds, both made unnecessary by this plan:
- a numeric `by` column of ones per block, against the name clash (fixed by step A);
- a reparameterised basis: each block is projected off span{1, c, r, cr} on the full planned grid, and
  its right singular vectors are kept (LVIS 13, 8, 125; one variance 146; PSANOVA 13, 8, 13, 8, 146).
  This is exact for REML only, because the fixed part absorbs what is removed.

Step J should make it unnecessary by fitting the wide blocks as given. If a reduction is ever needed, do it on
the planned grid, never on the observed rows, so that prediction SEs at missing plots are kept. The same
example reports the per-block scaling (sum of squares n) as the reason the variances differ from nlme's; the
fit should store the scale factors and report variances on the user's scale (planned with O).

**Step J done (2026-11-29).** The unreduced bases fit directly: REML -152.5726, -157.8039 and -148.3152, and the
treatment means and SEs equal the Genstat reruns (1e-6). See `test-genstat-grid.R`. The remaining limit is
`semireg_tmb()`, which stops for blocks wider than the data: glmmTMB drops the unused placeholder levels.

Plan changes:
- Step 15 (J) moves into block 1, after C1. It adds rank-deficient blocks, blocks wider than the data
  (lme4 checks off for smooth blocks only), and the null-space check on a declared null space.
- Step 16 (O) gets two built-in constructors with their own design note: `lvis()` (first differences,
  linear B-splines, product interaction, optional common variance with a stated scaling) and `psanova()`
  (SpATS's five blocks, sum interaction). References: the nlme fits above, and `SpATS::SpATS()` (to install;
  REML and fitted values), with a Genstat run by the maintainer for the Genstat settings.
- The design and the spatial surface stay separate: the plot is the experimental unit for treatments, and
  tree coordinates only enter the surface.

## Questions for an outside check
- Check: is lme4's penalised least squares well defined when the random-effects design Z is rank deficient (Lambda'Z'Z Lambda + I positive definite)?
- Check: is E[plogis(eta + s Z)], Z standard normal, in (0, 1) and finite for every eta and s?
- Check: does mgcv's `vcov(gam, unconditional = TRUE)` add a second-order term beyond J V_theta J'?
- Check: is a max-|t| band over a finite grid of points narrower than, or equal to, the band over the whole continuous curve?
- Check: does `t2()` give independent random effects for each penalty, where `te()` does not?
- Check: does SpATS's PSANOVA whiten the smooth-by-smooth block by sqrt(d_a + d_b), the sum of the marginal eigenvalues?
- Check: can lme4 fit a random-effect block with more columns than observations when check.nobs.vs.nRE = "ignore"?
