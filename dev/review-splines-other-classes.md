# predictmeans' own spline bases in other model classes (review, 2026-12-23)

The maintainer asked: can the splines built into predictmeans be used in other classes that fit splines (sommer
for geo-spatial smooths, and others)?

## What predictmeans has

- Five mgcv smooth classes: `bs = "os"` (O'Sullivan), `"ztps"` (thin plate, 2-D), `"lvis"`, `"pspline2d"` (field
  trials) and `"user"`. They are registered when predictmeans is loaded, so any package that builds smooths with
  `mgcv::smoothCon()` can use them.
- `ZOSull()` and `Ztps()` build the random-effect matrix Z of a mixed-model spline. They are internal, and `smZ()`
  stops since 2.0.

## Checks run (scripts `sp1.R`-`sp9.R` in the session scratchpad; simulated data, 150 rows in 1-D, a 12 x 10 field in 2-D)

**Route A: the basis as `s(x, bs = ...)` in another mgcv-based fitter.** The reference is semireg's REML fit of
the same model.

| fitter | os | ztps | lvis / pspline2d | user |
|---|---|---|---|---|
| gam, bam | fit; predictmeans = `predict.gam()` (0) but not semireg's REML fit: curves 1.5e-4 off | pairs 2.9e-4 off | pairs 7e-4 / 1.5e-2 off, SEs down to 0.90 of semireg's | fit |
| scam | fit; = `predict.scam()` (0) | | | |
| gamm, gamm4 (and so `stan_gamm4`) | error "singular" | error | error "nothing to replace with" | error "singular" |
| brms | builds, but `Xs` holds a constant: the intercept twice, not identified under flat priors | | | |

Cause: the bases carry the constant and x with no constraint (`object$C` has no rows), as semireg needs. mgcv gam
then has an unpenalised column equal to the intercept (rank p - 1). That changes the REML criterion, so the
smoothing parameter is slightly off. gamm and gamm4 cannot fit a duplicated fixed column.

Prototype (not committed): `C = colSums(X)` (mgcv's own sum-to-zero constraint) for os and ztps:
- gam = semireg (6.5e-8, SE ratio 1);
- gamm4 = semireg (1e-10; ztps pairs 2.6e-10);
- gamm fits, and brms `Xs` has one column (x);
- semireg itself is unchanged (it calls `smoothCon(absorb.cons = FALSE)`; 4e-11).

The same change for lvis/pspline2d breaks their sparse multi-penalty path. gamm4 also refuses their own
`smooth2random()`.

**Route B: Z as a random-effect matrix** (Z from `Ztps()`; fixed part trt + col + row). Treatment differences:

| fit | pairs vs semireg | SE ratio | df |
|---|---|---|---|
| sommer `mmes(random = ~ vsm(ism(Z)))` | 1.9e-6 | 0.992-0.997 (no KR) | z tests, advice `sommer_df` |
| `lme(random = list(one = pdIdent(~ Z - 1)))` | 5e-8 | 1 | KR, = semireg |
| `glmmTMB(... + homdiag(0 + Z \| one))` | 3e-9 | 0.992-1.000 | |

Problems:
1. **Silent wrong answer: curves.** `covariatemeans()` / `pm_slopes()` of x in these fits give only the fixed
   linear part: 0.178 and -0.405 at x = 0.25 and 0.75, where the truth is 1 and -1. predictmeans cannot see that Z
   is a basis of x.
2. **Means mean something else.** The means of these fits are the fixed part (the spline at 0); semireg's include
   the surface at the given point. Here they differ by 0.2, with SEs 3.4 times as large. The pairs are the same.
   No line says which mean it is.
3. **Builders internal.** `ZOSull()` and `Ztps()` can only be reached with `:::`.

sommer's own 2-D P-spline `spl2Dc()` does not fit in sommer 4.5.32 `mmes()` ("must use the vsm() descriptor
interface"; its help example is commented out). In sommer, a spatial spline is therefore only a Z matrix.

## Plan (for the maintainer's approval)

- **P1. Constraint for os, ztps and user** (null part linear or constant): `C = colSums(X)`. Then gam and bam give
  semireg's REML fit, and gamm, gamm4, `stan_gamm4` and brms work. semireg is unchanged (snapshot; a 1e-10 change
  is the most expected).
  - Tests: gam = semireg (1e-6); gamm4 = semireg; brms standata without a constant column (skip if not installed).
  - NEWS "Changes that affect results": gam fits with these bases move by about 1e-4.
- **P2. lvis and pspline2d outside semireg.** First confirm the cause of gam's difference (expected: the same
  redundant constant). Then either make the constraint work on their sparse path, or stop outside semireg with a
  clear message. Decide by test.
- **P3. Explained.** An advice line when a random term's covariate is a numeric matrix:
  - which fits: lme `pdIdent(~ Z - 1)`, lmer/glmmTMB `(0 + Z | g)`, sommer `vsm(ism(Z))`;
  - curves and slopes: "fixed part only; a spline inside a random term is not in them: fit it with
    `semireg()`/`gam()` for curves";
  - means: "the random spline is held at 0; the pairs are not affected".
  Only for such fits.
- **P4. Docs.** A short section in the article on other classes: the tables above, and the route to use (curves:
  semireg, gam, gamm4; spatially adjusted treatment pairs: any of them, sommer included).
- **Question for the maintainer:** export a Z builder (e.g. `spline_Z(x, bs = "os" | "ztps", k)`, for sommer and
  lme users) or keep `ZOSull()`/`Ztps()` internal? Recommendation: keep them internal. 2.0 removed `smZ()`, curves
  from such fits cannot be right, and `s()` in semireg/gam/gamm4 covers the use.

## Done

- P1 (2026-12-23, maintainer: "Start P1 keep internal"): `pm_sm_constraint()` (`R/semireg-smooth.R`) gives os, ztps
  and user (null part linear or constant) the constraint `colSums(X)` except while `semireg()` builds its smooths
  (`pm_psp_state$semireg`, set in `pm_sm_build()`): semireg builds them through `gam(fit = FALSE)`, which would absorb
  it. gam/bam = semireg (curves 1e-7, pairs 5e-11 for ztps, 8e-10 for user), gamm4 = semireg (6e-11), gamm within
  3e-4, brms `Xs` one column. SEs differ from semireg's only by its Kenward-Roger adjustment. Tests
  `test-own-bases.R`. Z builders stay internal (maintainer).

- P2 (2026-12-23): lvis and pspline2d outside semireg. Cause of gam's difference: the basis's constant doubled the
  intercept (rank p - 1), as for os. Fix: `pm_psp_constraint()` (coefficient of the constant column = 0, absorbed by
  mgcv as dropping that column, so the penalties stay diagonal selectors); `smooth2random.pm_pspline.smooth()` also
  returns mgcv's `trans.D`, `trans.U`, `rind` and the type 1 (nlme) form, so gamm4 and gamm fit them (semireg reads
  `trans.A`, unchanged). gam REML = semireg's to 1e-6 and pairs to 1e-7 for lvis (1-D, 2-D), pspline2d 1-D and the
  semiconstrained 2-D surface; gamm4 the same. gamm: 1-D lvis within 1.5e-3 of the optimum, but 2-D lvis 0.56 below
  it and semiconstrained pspline2d 0.067 (Rule 1 review, 2026-12-23); bam stopped 0.63 below on the P5 field; so
  gamm and bam are not recommended for the many-variance bases.
- **New finding (P5, open): semireg's default 2-D pspline2d fit stopped at a local REML optimum.** Test field
  (12 x 10, nseg = c(6, 4), 5 variances): semireg -57.0656; gam and gamm4 -56.9582; 30 random starts of semireg's own
  deviance function (`lme4::mkLmerDevfun()` on its `Zt`) best -56.9582. The two fits put the variance in different
  components (semireg: smooth_col_row 0.0117, by-terms 0; gam: row_by_smooth_col, smooth_col_row about 0). Pairs
  differ by 1.5e-2 and SEs by up to 10%. Likely cause: semireg's start (its blocks are scaled, gamm4's are not).
  Proposed fix: after lme4 converges, refit from a second start (the unscaled blocks, or each zero variance set
  positive) when there are 3 or more smooth variances, and keep the higher REML; a message when the two differ.

- P5 (2026-12-23, maintainer: "Fix P5 first"): `pm_sr_restart()` in the gaussian lme4 engine. lme4's own
  `restart_edge` (already on) did not help: it restarts only when a small step off 0 lowers the deviance, and at
  this local optimum it does not. Rule: when some but not all variances are 0, optimise once more from the fit with
  the zeros set to 1 (the scale of lme4's start; semireg scales its blocks) and keep the higher REML. Evidence: 40
  simulated 12 x 10 fields, 1 stopped short (the field above, by 0.107), and this restart reached the best of 20
  random starts there; on the field above semireg now gives -56.95821 (gam -56.95823). Cost: fits with a variance
  at 0 about twice as long (30 pspline2d fits 6.3 -> 11.9 s); fits without one unchanged. Not covered: GLMMs
  (two-stage optimisation) and `semireg_tmb()`.
  Maintainer (2026-12-23): "Keep it for all": the restart runs for every fit with some variances at 0, whatever
  their number (a limit to 3 or more variances was offered and declined).
  2026-12-24 (Windows CI of the pull request): from 1 alone the restart depends on rounding: with y changed by 1e-13 to
  1e-7 of itself it missed -56.958 in about a quarter of 75 runs, from 0.1 in none. In 109 fits with variances at 0
  (pspline2d, two os smooths, t2) 6 stopped short; 1 alone and 0.1 alone each left 3, both 2. So both starts are run.

- P3 (2026-12-23, maintainer: "Start P3"): advice `random_matrix` (`pm_matrix_random()`,
  `pm_advice_matrix_random()`, `R/advice.R`). Found from the fit: the random terms' variables that hold a numeric
  matrix of several columns (lme `reStruct` formulas, lmer/glmmTMB random-only variables; sommer from `W`: a
  random block of several columns with values other than 0 and 1). predictmeans: a note (the means hold the term
  at 0; differences do not depend on it); covariatemeans and pm_slopes: a caution (fixed part only; fit the smooth
  with semireg() or gam()). A one-level group that only carries the basis is left out of `few_re_levels`. Never
  for semireg fits, random slopes or factor terms (tests in `test-own-bases.R`, `test-sommer.R`).

- P4 (2026-12-23): section "predictmeans' spline bases in other classes" in `vignettes/articles/other-classes.Rmd`
  (both routes, a table of what is right on each, advice `random_matrix`). All of P1-P5 done.

- Rule 1 review (2026-12-23) of `3f0d497..5e7e7ca`: 13 findings, all fixed. gamm4 SEs of pspline2d were wrong
  (pen.ind in the basis's order, not mgcv's coefficient order); gamm4 failed with a factor `by` (term names); a
  penalised `user` basis was left unconstrained; anova's refits could stop at the local optimum the full fit's
  restart had left (LRT 0.21 for variances at 0; now refitted also from the full fit's values,
  `pm_sr_refit_from_full()`); `random_matrix` fired for random regression (now only one-level groups); gamm and bam
  stop well below the REML optimum of 2-D lvis/pspline2d (docs say so). Restart evidence in
  `dev/sim-semireg-restart.R`.

## Questions for an outside check

1. Check: in `mgcv::gam(method = "REML")`, does an unpenalised basis column equal to the intercept change the
   estimated smoothing parameter (through the count of unpenalised coefficients in the REML criterion)?
2. Check: does `mgcv::smoothCon(absorb.cons = FALSE)` leave the design and penalty unchanged whatever `object$C` is?
3. Check: do `gamm()` and `gamm4()` fail when a smooth's null space contains the constant and the model has an
   intercept?
4. Check: in brms, is an `Xs` column equal to a constant, next to the model intercept, unidentified under the
   default flat prior on `b`?
5. Check: can a REML fit with several variance components stop at a local optimum where some variances are 0, and
   does restarting from that point with the zero variances set positive find a higher REML?
6. Check: for `lme(y ~ x, random = list(g = pdIdent(~ Z - 1)))` with Z a spline basis of x, is the fixed-part
   curve the linear part only, not the fitted smooth?

### Outside-check answers (2026-12-23), each tested
1. Holds (yes for gaussian, no for known scale). Intercept plus a B-spline basis whose penalty null space holds the
   constant, by `paraPen`: gaussian sp 6.2811 with the duplicate vs 6.2524 without; poisson 37.6594 both (the REML
   moves by a constant only). This is why P1's curves were about 1e-4 off for gaussian fits.
2. Holds (yes): a `cr` smooth with `C` NULL, zero rows or sum-to-zero gives identical `X` and `S` from
   `smoothCon(absorb.cons = FALSE)` (other arguments such as `scale.penalty` still act, as the answer says).
3. Holds (yes): with `C` of zero rows, `gamm()` stops ("Singularity in backsolve at level 0, block 1"), and
   `gamm4()` drops a column in lmer and then stops ("singular matrix in 'backsolve'"); with sum-to-zero it fits.
4. Holds, with a correction to our question: the constant is not one column of `Xs` but lies in its span
   (`[1, Xs]` rank 2 of 3 without the constraint; 2 of 2 with it). `b` has a flat prior; the Intercept prior is
   student_t, so the posterior is proper but identified along that ridge by the prior only, as the answer says.
5. Holds: lme4 can stop at such a point (P5 field, 1 of 40 in `dev/sim-semireg-restart.R`); a restart helps when
   it lands in the higher basin. Ours sets the zero variances to 1 (the blocks' scale), not a small step, and keeps
   the better fit; it is not a search, and `?semireg` now says so. On the P5 field 40 random starts found nothing
   higher than the restart's -56.958.
6. Holds (yes): the fixed part is the linear part; the smooth needs the random part and the joint covariance of
   (beta, u - u_hat). That is advice `random_matrix`.
