# Fit health: advice on fits that should not be trusted, for every model class (2026-12-07)

The maintainer's Nematodirus case was `semireg_tmb(eggs ~ s(FEC1BV, by = Group, bs = "os") + (1|VID), nbinom2)`,
with sparse counts and Group nested in Collection. It gave a ratio plot with a band and a p-value, while the advice
said only "The fit is still valid". The maintainer's ideas, with this note's critique, are in the plan; the fix must
cover every class predictmeans handles, not only glmmTMB.

## H0: what happens now (`dev/sim-advice-health.R`, simulated data with the same design)

| case | engine | predictmeans / semipred now | gap |
|---|---|---|---|
| 1. NB counts 20-40% non-zero, `s(x, by = Group)` | pdHess TRUE, SEs finite | a test, advice `smooth_linear` ("fit is still valid") | none here |
| 1b. sparser: Ewe_R has 1 non-zero count of 12 | `pdHess` FALSE, all SEs NaN; intercept -26, Group +24, Ewe_R slope 16 (log scale); every theta -12 to -20 (variances 0); NB size 1.5e10 (Poisson) | `CovMat` (`pm_sr_info()`, conditional on theta) finite with SE 68,000 for the Ewe_R coefficients; `semipred(contr = Lamb_R vs Ewe_R)` p = 0.94; advice only `contr_overlap`, `smooth_linear` | quasi-separation not named; engine NaN not named; "fit is still valid" wrong |
| 1c. 1b as a plain glmmTMB `Group * x` | pdHess TRUE, SE 5,485 for Ewe_R | `large_se` (a generic SE ratio) | quasi-separation not named; p = 0.998 printed as a test |
| 2. + Collection (Ewe in 1-2, Lamb in 3-4) | `Collection4` dropped (NA); vcov NaN row | `semipred(contr = Lamb_R vs Ewe_R)` stops: "no cell in common" | fine (clear stop) |
| 3. the same aliasing in glmmTMB, glmer.nb, lmer, lm | NA coefficient (glmmTMB, lm) or none (lme4) | means over observed cells, Ewe-Lamb pairs NA with `over = "none"`, within-Ewe/Lamb pairs on common collections; advice `empty_cells` | fine; the aliased factor pair is not named in the advice |
| 4. glm binomial, level c without events | estimate -19.6, SE 1959 | `large_se`; pairs a-c p = 0.99 | separation not named |
| 5. clm, level b only in the top class | vcov NA | stops: "no usable covariance matrix" | fine |
| 6. glmmTMB `ziformula = ~1` on Poisson data | zi intercept -20.8, SE 4464, pdHess TRUE | advice `bias_adjust` only | zi component at its boundary not named |
| 7. clean NB glmmTMB, clean lm | fine | `bias_adjust`, `many_tests_unadjusted` | (must stay so) |

Conclusions:
- Aliasing is already handled correctly: estimability, NA pairs, the common-cell rule, and semipred's stop. Only the
  advice could name the aliased factor pair. It should reuse the confounded-factors wording, not add a second rule.
- The covariance predictmeans uses for semireg fits is conditional on the variance parameters, as lme4 and SAS
  treat a zero variance as known. It stays finite where glmmTMB's own NaN comes from variances at 0. It is not
  wrong, but it is not glmmTMB's, and the advice must say so.
- The real gap is the parameter at the boundary, in any class with a log, logit, probit or cloglog link:
  - quasi-separation in glm, glmer, glmmTMB and semireg (|estimate| > 10 with SE > 100, or SE NaN);
  - a zero-inflation or dispersion component at its bound;
  - an NB size at its bound (Poisson).

  Its Wald SEs and p-values are meaningless. The useful message names the cell (counts or events per cell) and the
  remedy: drop the level or component, combine levels, or a penalised or Bayesian fit.
- The suppression in `pm_sr_conv_advice()` (`boundary = TRUE`) must not hide these. `smooth_linear` must not claim
  the fit is valid.

## Second round (the maintainer's real output, 2026-12-07)
Rows now come in the order: separation (`param_at_boundary`, "complete" when a level has 0 responses of one kind),
the zero-inflation part or NB size (`component_at_boundary`), NA logLik (`loglik_na`), the Hessian note
(`vcov_engine_nan`, which now names the boundary as a cause and limits "finite" to coefficients not named). A
sparse reference level gets its own sentence. `semipred(contr = )` refuses a separated level.

## Third round: NA only for complete separation (the maintainer's critique, 2026-12-07)
The first rule (link-scale SE > 10 => NA) mixed two cases. With complete separation the MLE is at infinity: the
link estimate and its SE only show where the optimizer stopped, and the Wald p (about 1 for 0 of 72 against 30 of
72) is wrong (Hauck-Donner), so NA is the honest output. A large but finite SE (few events, curve ends, an
extrapolated covariate) is real uncertainty: NA hid it, left gaps in bands, and depended on an arbitrary cut and on
the optimizer. Now:
- the rows set to NA come from the data (`pm_health_sep_dir()`, `pm_separated_rows()`): for each level with no
  responses of one kind, the null space of X without that level's rows holds the directions in which the fit runs
  to infinity; a row L is NA when L moves along them. So a mean of the level, a mean averaged over it, its slope and
  a pair with it are NA; B within the level (A + B) and 25 (a - b) are not. No SE, no `vcov`, no optimizer.
- large finite SEs keep their Wald numbers and bands with the caution (Hauck-Donner; compare by a likelihood-ratio
  test of refits); a band too wide for the view is clipped by `coord_cartesian()` and the caption says so.
- `semipred(contr = )` no longer stops: a difference with the separated level is an NA row.
Rule 1 review of this round (9 findings): the level rule missed separation in an interaction cell or along a
covariate (labelled quasi, Wald kept) and took the whole null space as infinite where a level could not be pushed one
way (B + A:x); prior weights were ignored; zi overall means over separated and other cells lost their SEs; pm_slopes
did not apply the rule; the plot caption read the advice text; clipping missed free y scales and difference plots;
the outside reference was only claimed; the SVD was slow on large X. Fixed by finding the separated rows S from the
data: fixed-step IRLS of the fixed-effect design (binomial: logit; counts: Poisson log with log(rows) as offset over
equal rows; gam: with its penalty at the fitted smoothing parameters), from the fit's own coefficients, 6 steps then
3: a finite MLE has converged, separated rows keep moving (by about 1 per step) or reach the cap of 500. Then
D = null(X without S) (Clarkson and Jennrich 1991: combinations in the row space of the other rows have the finite
MLE of the fit to them; others none). Reference: `dev/separation-reference.R` (detectseparation 0.4.0 on 9 binomial
cases, the analytic answer on 3 Poisson cases), frozen in `tests/testthat/ref-separation*.csv`; all agree. Time:
n = 2e5, p = 62: 18 s against 25 s for the glm fit itself (only fits with a boundary finding). One case of the old
tests was relabelled: NB `Group * x` with Ewe_R's only non-zero count at its largest x is complete separation along
x (glm's coefficients keep moving), not quasi.

Second Rule 1 review of this round (11 findings): starting at the fit's own coefficients with a fixed 6 + 3 steps
flagged "every row" whenever the start was not the fixed-only MLE (glmer and glmmTMB with large random effects,
zero-inflated fits, Poisson offsets of large exposures, factor responses); gam with linked smoothing parameters (`id`)
and Cox fits with an event-free reference level missed the separation. Fixed: IRLS with step-halving on the
(penalised) deviance to convergence (relative change < 1e-8), then one Newton step, S = rows that move > 1e-3; the
model's offset; factor responses as glm; gam `full.sp`; a failed or unconverged check falls back to the levels with no
responses of one kind; Cox: null space of [1, X]. Random effects are penalised, so separation of the fixed design is
what makes the fixed estimates diverge; zero inflation does not change it (a level with only zeros still runs to
-infinity). Distinct rows by a deterministic key (no random draws). n = 3e5, p = 61: 7.9 s (was 18.9 s).

Limits (the maintainer's decision, 2026-12-07): a separated row's estimate is its limit, not where the optimizer
stopped. The fit runs through the interior of the cone {r : X_notS r = 0, P r = 0, t_i x_i'r >= 0 on separated rows},
so L b goes to +Inf when L r > 0 for all such r, which by Farkas' lemma holds exactly when L is a non-negative
combination of the rows t_i x_i (a non-negative least-squares fit with residual 0); -Inf likewise; otherwise NA (the
difference of two levels with no events, the slope of such a level, a curve of such a level beyond its data). On the
response scale the limit is the boundary (0 or 1). detectseparation's signs agree wherever ours is determined.

Fourth review (2026-12-08): the cone test is whitened by the SVD of the constraint rows, so it does not depend on the
units of a covariate (a sign claimed outside a level's data with x in large units); faces are exact up to 3
dimensions, a batched non-negative least-squares test beyond. Response-scale averages and curve differences use the
limits; Cox fits have a constant per stratum and leave out rows never at risk; a zero-inflation part that can explain
the separated zeros on its own leaves the limits without a sign. Fifth review (2026-12-08): the rank of the
null space and of the cone is judged on columns of unit length (units 1, 1e6 and 1e9 agree); the generator test is
certified and linear in the rows; tolerance 1e-9, so a polynomial curve of a separated level has its limit only at the
data values; non-estimable stays NA; fitted p0 = 1 on separated rows leaves them unconstrained.

## Questions for an outside check
1. Check: for a log-link count model in which one factor level has a single non-zero count, does the maximum
   likelihood estimate of that level's effect diverge (quasi-separation), so its Wald SE and p-value are meaningless?
2. Check: when a variance parameter of a glmmTMB fit is estimated at 0 (log SD towards -infinity), can TMB's
   `sdreport()` give NaN standard errors for the fixed effects although the covariance of the fixed effects given
   the variance parameters is finite?
3. Check: is the covariance of the fixed effects conditional on the variance estimates what lme4 (`vcov()` of a
   merMod) and SAS PROC MIXED/GLIMMIX report by default?
4. Check: does a zero-inflation intercept of about -20 on the logit scale with SE in the thousands mean the
   zero-inflation probability is estimated at 0, so the component can be dropped and the fits compared by AIC?
5. Check: is |estimate| > 10 on a logit or log link together with SE > 100 a usable flag for (quasi-)separation, as in
   the detection rules of the detectseparation and brglm2 literature (Heinze and Schemper 2002; Kosmidis 2020)?
6. Check: when one level of a factor in a log-link count model has only zero counts, is that complete separation,
   with the level's coefficient diverging to -infinity and no finite maximum likelihood estimate?
7. Check: can TMB give a logLik of NA (and so no AIC) when parameters are at such a boundary, so that model
   comparison by AIC needs a refit after removing the separated level?
8. Check: for a binomial glm, are the coefficients that detectseparation::detect_infinite_estimates() reports as
   infinite exactly those whose fitted cells have a very large link-scale Wald SE (here over 10)?
9. Check: is the Wald test of a coefficient whose MLE is at infinity (complete separation) invalid whatever its
   numbers, while for a finite but large estimate (quasi-separation) the Wald interval is valid but the test loses
   power (Hauck-Donner)?
10. Check: with S the largest set of rows that a direction d (X d >= 0 on events, <= 0 on non-events, strict on S)
   can separate, are the combinations L b with a finite maximum likelihood estimate exactly those in the row space
   of the design rows outside S?
11. Check: is a row in S exactly when its linear predictor keeps changing under further Newton-Raphson iterations
   from the fitted estimates, while every other row's converges?
12. Check: in a GLMM with a penalised (Gaussian) random effect, do the fixed effects run to infinity exactly when the
   fixed-effect design alone is completely separated (Clarkson and Jennrich's condition on X and y)?
13. Check: when the MLE of a logistic regression does not exist, does the fit (and every maximising sequence) run
   through the interior of the recession cone, so that a linear combination L b tends to +Infinity exactly when L is
   a non-negative combination of the rows y*_i x_i of the separated observations (Farkas' lemma)?
14. Check: is membership of a vector in the cone generated by a set of vectors unchanged when an invertible linear map
   is applied to the vector and to every generator (so the test can be done after whitening)?
15. Check: in a stratified Cox model, is a level whose subjects all belong to strata with no events (or are all
   censored before the first event time of their stratum) not identifiable from the partial likelihood?
