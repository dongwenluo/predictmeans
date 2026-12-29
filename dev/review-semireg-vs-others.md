# semireg() and semireg_tmb() against other smooth fitters (review, 2026-12-23)

The maintainer asked: pros and cons of `semireg()` / `semireg_tmb()` against the other classes that fit smooth
curves, and a better smooth vignette.

## New evidence

**Same model, same fit, different df** (`dev/sim-semireg-vs-others/sim.R`, 1000 split plots, MC SE 0.007).
Three treatments on whole plots in 6 blocks, 11 times, a curve per treatment; every fitter has
`s(t, by = A, bs = "os", k = 6)` and random Block and Block:A, by REML. Coverage of 95% limits at t = 5:

| fitter | 3 pairs | mean of a1 | df (pairs / mean) | SE (pairs / mean) | time per fit |
|---|---|---|---|---|---|
| `semireg()` (KR) | 0.942-0.959 | 0.940 | 15.6 / 11.7 | 0.251 / 0.268 | 0.22 s |
| `semireg_tmb()` | 0.942-0.959 | 0.940 | 15.6 / 11.7 | 0.251 / 0.268 | 0.44 s |
| `mgcv::gam()`, random effects as `s(., bs = "re")` | 0.925-0.939 | 0.917 | 165 | 0.251 / 0.268 | 0.21 s |
| `gamm4()` (its `$gam`) | 0.925-0.939 | 0.917 | 180 | 0.251 / 0.268 | 0.19 s |

The SEs are the same to three decimals (the fits are the same model at the same REML optimum); the whole difference
is the df. gam and gamm4 give the residual df, but these means and pairs rest on the whole-plot variation.

**Time by n** (`dev/sim-semireg-vs-others/timing.R`; one smooth with 20 knots and a random intercept of 50 groups):

| n | semireg | semireg_tmb | gam | bam | gamm4 |
|---|---|---|---|---|---|
| 2,000 | 0.7 s | 5.0 s | 0.9 s | 0.07 s | 1.6 s |
| 10,000 | 1.6 s | 18 s | 5.2 s | 0.2 s | 7.4 s |
| 50,000 | 7.5 s | 89 s | 39 s | 0.8 s | 52 s |

**Time by number of groups G** (outside check 3; `dev/sim-semireg-vs-others/timing-groups.R`): `bam()` holds
`s(g, bs = "re")` as G dense columns, lme4 keeps them sparse.

| n | G | semireg | bam | bam, discrete = TRUE |
|---|---|---|---|---|
| 10,000 | 50 | 1.8 s | 0.2 s | 0.06 s |
| 10,000 | 500 | 2.8 s | 8.0 s | 1.7 s |
| 10,000 | 2,000 | 5.2 s | 325 s | 67 s |
| 50,000 | 50 | 7.6 s | 0.7 s | 0.1 s |
| 50,000 | 2,000 | 11.9 s | 626 s | 86 s |

## Pros and cons

**`semireg()`** (lme4)
- Pros:
  - The smoothing variances are estimated by REML with any lme4 random structure: crossed, nested, random slopes,
    subject curves `(s(x) | id)`.
  - Means and pairs get the design's df: KR for gaussian fits, inner-outer for GLMMs. The coverage gain is above;
    the GLMM evidence is in `dev/sim-semireg-glmm-df.R` (z 5.8% against t 3.1% at 5%).
  - Curves: t bands with Satterthwaite df, simultaneous bands, derivatives with bands, a max-|t| test of equal
    curves.
  - Tests and components: LRTs of each smooth variance (`anova()`), `varcomp()`, permutation tests through
    `fit$semer`.
  - Field-trial bases (`lvis`, `pspline2d`) are checked against Genstat; `os` and `ztps` against the HRW and Wand
    lme scripts.
  - Faster than gam and gamm4 above n = 2,000.
- Cons:
  - Families: lme4's only (gaussian, binomial, poisson, Gamma, inverse.gaussian).
  - Residual errors are independent: no AR1 (use `semireg_tmb()`).
  - Smooths: `te()` is fitted as `t2()` and `ti()` is refused. There are no shape constraints (scam) and no
    location-scale families (gam).
  - The REML restart is for gaussian fits only.
  - For very large n with few groups, `bam()` is ten times faster (with many groups it is far slower, below).

**`semireg_tmb()`** (glmmTMB)
- Pros:
  - The same smooths and df as `semireg()` (above).
  - glmmTMB's families: negative binomial, zero inflation, beta, Tweedie, and more.
  - Dispersion formulas and residual structures (`ar1()`, `ou()`, `cs()`, `toep()`); Satterthwaite df with AR1
    (`dev/sim-semireg-tmb-df.R`).
- Cons:
  - Slower: 2 times on small data, 12 times at n = 50,000.
  - Needs glmmTMB, which is in Suggests.
  - Stops for blocks with more columns than observations.
  - No REML restart.

**`mgcv::gam()` / `bam()`**
- Pros:
  - Every mgcv smooth (`te`, `ti`, adaptive, cyclic, soap film, MRF) and location-scale families.
  - `bam()` is fast for large n when the random effects have few levels; with many levels it is far slower than
    lme4 (dense columns, below).
  - `vcov(unconditional = TRUE)`, mgcv's correction for the smoothing parameters, used by predictmeans.
  - semireg's bases work in `s()` (P1, P2).
- Cons:
  - Random effects only as `s(g, bs = "re")`: slow for many levels, and no correlated random slopes.
  - predictmeans gave the residual df: limits that cover too little in designed experiments, 0.92 against
    0.94-0.96 above. Since 2026-12-29 Satterthwaite df are the default (`dev/sim-gam-random-df/`).

**`gamm4()`**
- The lme4 random structure of semireg (it is the same model), but predictmeans reads its `$gam` with the residual
  df, so it covers as gam does.
- Slower than semireg above n = 2,000. `semipred()` (derivative bands, the max-|t| test of equal curves) and
  `anova()`'s LRTs of the smooth variances are for semireg fits only.

**`gamm()`** (nlme)
- Pros: nlme's correlation structures.
- Cons: PQL for non-gaussian families, and REML about 1e-3 below the optimum (P2).

**brms, `stan_gamm4()`**
- Pros: fully Bayesian, any family; semireg's bases work (P1).
- Cons: minutes per fit, and Stan must be installed.

**sommer, lme, lmer with a basis matrix Z**
- Treatment pairs are right, but curves are the fixed part only (advice `random_matrix`).

**scam; SpATS**
- scam: shape constraints (predictmeans adapter).
- SpATS: a fast PSANOVA for field trials, but predictmeans stops for it (no adapter).

**Summary:** for designed experiments (blocks, whole plots, subjects) use `semireg()`, or `semireg_tmb()` for its
families and AR1. For large observational data, shape constraints, `te()`/`ti()` or location-scale families use
gam, bam or scam.

## Vignette (`vignettes/smooth.Rmd.orig`)

- "What predictmeans adds": after the split-plot example, the same model fitted by `gam()`, with the same means and
  SEs and df 165 against 15, followed by the coverage table above.
- A new section, "semireg(), semireg_tmb() or another fitter?": a short table of when to use which, with the timing
  line.

## Contrasts and joint tests (2026-12-29)

`contrastmeans()` and `pm_joint()` take `semireg()` fits and their `predictmeans()` results. The rule for a contrast of
the means: the smooths cancel (fixed effects only) -> Kenward-Roger, as `lmer`; else Satterthwaite with the smoothing
parameters held; generalized fits: the strata's df. The joint F uses Kenward-Roger when the smooths cancel in every row,
else Fai and Cornelius' df from Satterthwaite's. Size in split plots with 4 blocks: 5.3% (contrast) and 5.4% (joint, a
curve per treatment); the same F from `gam()` on its residual df: 8.8% (`dev/sim-semireg-contrasts/`).

## Several contrasts of curves (2026-12-29)

`semipred(contr = "pairwise")`, another family or weights. One simulation of the estimates gives the largest |t| over all
points of all contrasts (band, `p.adj`) and within each contrast (`p.value`). No Bonferroni or Holm step on top: the
joint maximum already counts points and contrasts, with their correlation. Size with four equal curves: 4.6%
(4 blocks), 4.0% (8 blocks), 1.4% (Poisson, 6 blocks); without it 17, 16 and 7% (`dev/sim-semipred-contrasts/`).

## Permutation, bootstrap, Cook's distance, simulation (2026-12-29)

`permmodels(fit)`, `bootmodels(fit)`, `CookD(fit)`: the mixed model with the smooths as random effects, each refit
with the smooths' own designs (`pm_sr_refit()`) and new smoothing parameters; the tests are those of the fixed effects
of `anova(fit)`. `simulate(fit)` keeps the estimated curves by default: the curve is the same in a new experiment, the
blocks are not. bootmodels() draws new curves, as its null model says (random coefficients).

## Questions for an outside check

1. Check: for a gaussian smooth with random block and whole-plot effects, do `gam(method = "REML")` with
   `s(., bs = "re")` terms and `lmer`-based `semireg()` reach the same REML optimum and give the same SEs for
   treatment means at a covariate value?
2. Check: is the residual df too large for comparing whole-plot treatments at a fixed time in a split plot with
   curves over time, so that t limits with it cover less than 95%?
3. Check: does `mgcv::bam()` with `method = "fREML"` fit a smooth plus a random intercept faster than
   `lme4::lmer()`-based fits for n of 10,000 or more?
4. Check: does `gamm4()` refuse `te()` smooths and ask for `t2()`, because the penalties of `te()` overlap and
   cannot be written as independent random-effect blocks?
5. Check: in a mixed model with a penalized spline per treatment, is the difference of two treatment means at one time a
   linear combination of fixed and random (spline) coefficients, so that the Kenward-Roger adjustment for fixed effects
   does not apply to it?
6. Check: for a joint F test of several such contrasts, is Fai and Cornelius' (1996) df, from the Satterthwaite df of
   the orthogonalized contrasts, an accepted choice (as in lmerTest)?
7. Check: does the critical value from the simulated maximum of |t| over all covariate points and all pairs of curves
   control the familywise error over both at once, so that no further adjustment for the number of pairs is needed?
8. Check: does lme4's `simulate()` for an `lmer()` fit with prior weights draw every observation with variance sigma^2,
   not sigma^2/w?

### Outside-check answers (2026-12-23), each tested
1. Holds (yes, with the same basis, the re terms left out of the mean, and gam's default `Vp`). A split plot (6 blocks,
   3 whole plots, 2 subplots, 11 times): means equal, SEs 0.16901 in semireg (with and without Kenward-Roger) and
   gam; df 11.0 against 370. The REMLs differ by a constant (-137.07 vs -138.31), as the answer says. predictmeans
   leaves the `re` terms out of gam means by itself.
2. Holds (yes): the coverage in the table above (gam, gamm4 0.92-0.94 with residual df; semireg 0.94-0.96).
3. Holds: our claim was wrong as a general rule. `bam()` is faster only with few groups; with 500 or more levels
   lme4's sparse fit wins (table above). The vignette and the pros and cons now say so.
4. Holds (yes): gamm4 stops for `te()` and `ti()` with "te smooths not useable with gamm4: use t2 instead"; `t2()`
   fits.
