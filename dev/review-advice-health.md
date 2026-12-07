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

For every front end, means, curve points, pairs and contrasts whose link-scale SE exceeds 10 (the cell rule of the
boundary finding) get NA SEs, limits and tests, with estimates kept (`pm_boundary_na()`). Outside reference:
detectseparation's linear-programming check names the same infinite coefficients on binomial glm fits.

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
