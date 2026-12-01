# Bayesian fits in predictmeans (design note, 2026-11-30)

Follows `dev/review-classes-2.md` (Steps A–C). Bayesian fits (`brmsfit`, `stanreg`, `MCMCglmm`) are refused today: the
fallback (`R/foreign.R`) stops when emmeans' basis carries posterior draws. This note proposes how to support them. It
is 2.1 or later work, after the maintainer's decisions in section 5.

## 1. What changes and what does not

The reference grid and the K matrix (`Kmatrix()`, `R/refgrid.R`) do not change: a mean is still K β. What changes is the
inference: instead of an estimate with a covariance and df, there are S posterior draws of β (an S × p matrix), and
every quantity is computed per draw.

| feature | frequentist (now) | Bayesian (proposed) |
|---|---|---|
| grid, weights, empty cells, `atvar`, contrasts, plots | K matrix | same K matrix |
| mean, difference | K b, L b | K β_s for each draw s; summary of the S values |
| SE | sqrt(diag(K V K')) | posterior SD |
| interval | t limits with df | credible interval (equal-tailed or HPD) |
| df | KR, Satterthwaite, ... | none: the posterior includes the uncertainty of the variance parameters |
| p-value, `adj` | t tests, multiplicity families (`R/p-adjust.R`) | probability of direction; simultaneous bands from the draws (max-\|z\| quantile over the family) |
| `equivalence` (TOST) | two one-sided tests | posterior probability inside the margins (ROPE) |
| LSD, letters | from SEDs and df | no single LSD; letters only from intervals that exclude 0, labelled so |
| back-transformation | inverse link of the mean; delta-method SEs; `bias_adjust` | inverse link per draw (exact); population average by integrating over the random effects per draw |
| permutation, bootstrap | yes | not applicable (stop with a message) |
| `varcomp()`, R² | REML estimates, profile/delta intervals | draws of the variance parameters, per-draw R² |

## 2. Where the draws come from

- **Through emmeans** (no new dependency): `emm_basis()` for `brmsfit`, `stanreg` and `MCMCglmm` returns the design rows
  and `post.beta` (S × p). `pm_fb_emmeans()` already builds the rows for predictmeans' grid; it would keep `post.beta`
  instead of stopping.
- **A generic for other classes**: `pm_draws(model)` (adapter contract, `?pm_coef`), returning the S × p matrix with
  columns named as `pm_coef()`. A class with draws is Bayesian; `pm_coef()` is then the posterior mean (for the K
  matrix checks only).
- brms specifics handled by emmeans: the centred intercept, distributional parameters (only the `mu` part enters the
  means), multivariate responses (refused, as now).

## 3. One decision point

`pm_inference()` (`R/inference.R`) gains a posterior branch, so the choice stays in one place:
- `inf$draws` (S × p); `inf$df(L)` returns `NA` and `inf$summary(L)` gives estimate, SD, interval, probability of
  direction for the rows of L;
- `settings$inference = "Bayesian"`, `settings$interval = "equal-tailed"` (or `"HPD"`), `settings$draws = S`;
- columns keep the broom names where they mean the same (`estimate`, `conf.low`, `conf.high`), and `std.error` is
  renamed `posterior.sd` so a posterior SD is never read as a frequentist SE; `p.value` is replaced by `pd`
  (probability of direction).

## 4. Advice (R/advice.R)

Triggered by this fit only:
- `posterior_not_converged`: any Rhat of the fixed effects above 1.01, or bulk ESS below 400: the summaries may not be
  reliable; run longer chains.
- `posterior_few_draws`: fewer than 1,000 draws for interval limits (Monte Carlo error of the 2.5% quantile).

## 5. Decisions for the maintainer

Taken as proposed (2026-12-01, the maintainer asked for all steps D): median + equal-tailed interval; pd, no
p-value; letters only with `adj` (simultaneous bands); brms and rstanarm in Suggests, tests on saved fits. Done:
D1-D6 (dev log of 2026-12-01). The limits are documented for users in `?pm_draws` (sections "What is done", "What
is not done", "Accuracy and checks"), `?R2_model`, `?varcomp`, `?survmeans` and the Limits sections of the bayesian
and survival articles. Open items:
- pm_joint() of Bayesian fits (it stops): a joint F test has no counterpart here; a posterior region for several
  contrasts could be. (covariatemeans() and pm_slopes() done on 2026-12-01: = emmeans' and emtrends' draws.)
- brms `cox()` family; zero-inflated and hurdle families (the overall mean (1 - zi) mu per draw, as glmmTMB's
  mean_type = "overall"); ordinal families (class probabilities per draw).
- Random slopes in bias_adjust, R2 and marginal survival curves.
- MCMCglmm and other classes: a `pm_draws()` method each.
- Outside references for Nakagawa's R2 per draw and the brms survival quantities: a SAS PROC PHREG / LIFEREG run
  with a BAYES statement on the lung data (dev/sas/) would be one for the survival part.

1. Default point summary and interval: posterior median with equal-tailed interval (invariant under the inverse link,
   so the back-transformed interval is the transformed interval), or mean with HPD (not invariant)?
   Proposal: median + equal-tailed.
2. Report probability of direction (and ROPE with `equivalence`), or no test-like quantity at all? Proposal: `pd`
   only, no p-value.
3. Letters for Bayesian fits: from simultaneous intervals of the differences, or not at all? Proposal: only with
   `adj` given (simultaneous bands), labelled.
4. Dependencies: brms and rstanarm in Suggests only; tests use small fits saved in `tests/testthat/_data/` (no Stan
   compilation on CRAN or CI).

## 6. Steps

| step | what | references |
|---|---|---|
| D1 | means, pairs, contrasts from the draws through emmeans' basis (`brmsfit`, `stanreg`); posterior branch in `pm_inference()`; table columns and settings | emmeans for the same fits (it also summarises the draws); `bayestestR::describe_posterior()` |
| D2 | exact back-transformation per draw; population averages of GLMMs per draw | emmeans `regrid`; hand computation from the draws |
| D3 | probability of direction, ROPE (`equivalence`), simultaneous bands | `bayestestR::p_direction()`, `rope()` |
| D4 | `varcomp()` and R² from the draws | brms `VarCorr()`; `performance::r2_bayes()` |
| D5 | `pm_draws()` exported for other classes; article | — |
| D6 | survival quantities per draw: survival at t, median, restricted mean, marginal over random effects (section 7) | brms `posterior_epred()`; `survival::survfit()` of the frequentist fit |

Check of sense: a model with flat priors and many observations gives means and intervals close to the frequentist
fit of the same model (lmer with Kenward-Roger), within Monte Carlo error.

Packages needed here (not installed now): brms or rstanarm, posterior, bayestestR; a Stan toolchain only to make the
saved test fits.

## 7. Survival models (added 2026-11-30, from background notes of the maintainer; claims to test, not given)

Bayesian survival fits are a main reason to support brms: few clusters (where frequentist frailty variances are
unstable), crossed and nested random effects, random slopes, and full posterior uncertainty for survival
quantities.
- **Families.** `brm(time | cens(censored) ~ x + (1 | site), family = weibull())` (also `lognormal()`,
  `exponential()`, `gamma()`): accelerated failure time models on the log-time scale. `family = cox()` models
  the baseline hazard with M-splines and a full likelihood, so it is not the partial likelihood of `coxph()` /
  `coxme()`; numbers will differ from them.
- **Censoring.** brms codes right censoring in `cens()` the other way round from `Surv()` (1 or "right" =
  censored); the adapter reads the model, never guesses, and the article uses labelled censoring.
- **What a mean is.** For the AFT families exp(beta) is a time ratio. With a common Weibull shape alpha, the
  hazard ratio is exp(-alpha beta), so it is computed per draw (beta_s, alpha_s), which carries the uncertainty of
  the shape. The output must say which ratio it gives (`settings$back_transform`).
- **Conditional and marginal.** With random effects, exp(x'beta) at u = 0 is conditional (a typical cluster).
  The population-averaged survival S(t | x) = integral of S(t | x, u) f(u) du is not the value at u = 0. Per draw
  it is a one-dimensional integral (Gauss-Hermite for a random intercept), the Bayesian version of `bias_adjust`.
  Marginal hazard ratios are not constant over time even when the conditional ones are, so they are reported at
  stated times, if at all.
- **Survival quantities.** Survival at time t, median survival time and restricted mean survival time are functions
  of the draws (per draw, then summarised). They need a new kind of grid (time points); this is beyond the K-matrix
  means and is a later step (D6), not part of D1-D5.
- **Checks.** Frequentist counterparts with flat priors and many events: brms Weibull with `(1 | site)` against
  `survreg()` with a frailty or `tramME::SurvregME()`; brms `cox()` against `coxme()` only loosely (different
  baseline model). Proportional hazards: `cox.zph()` applies to the frequentist fits, not to brms; a posterior
  predictive check of the survival curves instead.

## Questions for an outside check

1. Check: does `emmeans::emm_basis()` for a `brmsfit` return `post.beta` draws whose product with the design rows gives
   exactly the draws that `emmeans()` summarises?
2. Check: is an equal-tailed credible interval invariant under a monotone back-transformation, while an HPD interval is
   not?
3. Check: for a Gaussian mixed model with flat priors on the fixed effects and enough data, are posterior intervals of
   a mean close to Kenward-Roger confidence intervals?
4. Check: does brms report the intercept of a centred design (`Intercept`) differently from `b_Intercept`, so that a
   design matrix built from the formula must use the uncentred intercept?
5. Check: is a Monte Carlo error of quantile limits with 1,000 draws small enough (about 0.01 SD) for two-digit
   reporting?
6. Check: for a brms Weibull model with log link and a common shape alpha, is the hazard ratio of a coefficient
   beta equal to exp(-alpha beta)?
7. Check: does `brms::cens()` treat 1 (or "right") as right-censored, the reverse of the event indicator of
   `survival::Surv()`?
