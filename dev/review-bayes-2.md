# Bayesian limits, block F (design note, 2026-12-02)

Open items of `dev/review-bayes.md` §5 and HANDOVER step 3, listed for users in `?pm_draws` "What is not done".
Decisions agreed here first; then code, one step per message.

## 1. What each item means and what it would take

| id | item | what it needs | reference available | size |
|---|---|---|---|---|
| F1 | brms `categorical()` (unordered classes) | per-draw softmax class probabilities at each cell, averaged over the other factors with the means' weights (the rule of `pm_ord_class()`, decision of 2026-12-01); pairs as differences of probabilities or log odds ratios, as `R/categorical.R` does for `multinom` | `brms::posterior_epred()`; `nnet::multinom` of the same data (flat priors, within MC error) | medium |
| F2 | MCMCglmm `us()` / `idh()` random structures | parse `VCV` names `a:b.g`; random-effect covariance per draw z' Sigma z (the one function `pm_bayes_zvar()`) for `bias_adjust`, `R2_model()`, `varcomp()` | `MCMCglmm::VCV` by hand; lme4 of the same model | small-medium |
| F3 | MCMCglmm ordinal / threshold families | cut points `CP` per draw, probit link with the `units` variance (ordinal: latent sd sqrt(1 + units)); class probabilities as F1 | `predict.MCMCglmm`; `ordinal::clm(link = "probit")` | medium |
| F4 | MCMCglmm several responses (`cbind(y1, y2) ~ trait - 1 + ...`) | means per trait (trait as a factor of the means); random covariance across traits | `MCMCglmm` posterior means by hand | large; rarely used through predictmeans |
| F5 (done 2026-12-02) | brms `mixture()` families | the mean is a mixture of component means: sum_k theta_k mu_k per draw; pairs of mixture means | `posterior_epred()` | medium; component labels can switch between chains (label switching): a clear stop when Rhat of the theta's is large |

Not proposed: brms zero-one-inflated families, multivariate brms formulas (several responses), non-linear formulas
(stay as clear stops).

## 2. Decisions for the maintainer

1. Scope: F1, F2 and F3 (most asked for, references exist); F4 and F5 stay documented limits. Or all five?
2. F1 output: the same table layout as `multinom` fits in `R/categorical.R` (class as a factor of the means;
   `mean_type = "prob"` default, `"prob_diff"`, `"link"`), so one layout for both. Proposal: yes.
3. F3 probabilities: with the `units` variance folded into the latent scale (the population of observations, as
   `predict.MCMCglmm(marginal = )`) or at units = 0 (a typical observation, as the poisson/categorical means of
   MCMCglmm now)? Proposal: units folded in for probabilities (they are probabilities of an observation), labelled.
4. Fixtures: brms categorical fit made with cmdstanr on this machine (as finding 3) or in the cloud; MCMCglmm fits are
   fast and are made in the tests (no Stan). Proposal: as stated.

## 3. Steps (after agreement)

Agreed 2026-12-02: scope F1-F3 (F4, F5 stay documented limits); F2 output as multinom (proposal); F3 probabilities
with the units variance folded in, labelled; fixtures as proposed.

F1 brms categorical (fixture, code in `R/bayes.R` reusing `pm_ord_class()`-style averaging, test against
`posterior_epred()`); F2 MCMCglmm us()/idh(); F3 MCMCglmm ordinal; then the Rule 1 review, R CMD check, one commit.
Each step: NEWS.md line, dev log, O16, `?pm_draws` sections updated.

## Questions for an outside check

1. Check: does brms `posterior_epred()` of a `categorical()` fit return per-draw class probabilities that sum to 1
   for each observation?
2. Check: for an MCMCglmm `family = "ordinal"` fit, is the probability of class k at linear predictor eta equal to
   pnorm(CP_k - eta, sd = sqrt(1 + units)) - pnorm(CP_(k-1) - eta, sd = sqrt(1 + units)), with CP_0 = 0 fixed?
3. Check: are MCMCglmm `us(1 + x):g` variance columns named "(Intercept):(Intercept).g", "x:(Intercept).g", ... in
   `VCV`?
4. Check: can the mixing proportions of a brms `mixture()` fit switch labels between chains, so that summaries of
   component means are invalid without an ordering constraint?

## 4. F5 brms mixture() (agreed 2026-12-02; F4 stays a documented limit)

The maintainer's decision: the overall mean sum_k theta_k mu_k per draw is always given (it does not depend on the
component labels); means per component only when the components are ordered (brms `order = "mu"`, the default for
components of one family, or `order = "none"` refused for component means), else a clear stop. theta fixed or
modelled; families of the components with a mean mu on their link (gaussian, lognormal median not allowed in the
overall mean, poisson, ...). Reference: posterior_epred() (the overall mean) and the draws of mu_k.
