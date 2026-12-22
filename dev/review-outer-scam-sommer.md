# Plan: survey SEs for weights = "outer"; adapters for scam and sommer (2026-12-22)

The maintainer's request: SEs for `weights = "outer"` that include the error of the survey shares; adapters for
scam and sommer fits. Probed here: scam 1.2-23, sommer 4.5-32 (built in a scratch library), survey 4.5.

## 1. weights = "outer" for svyglm fits

What "outer" is: each mean averages its cells c (all combinations of the factors averaged over, also those absent
from the data) with W_c = prod_j s_j(c_j), s_j the survey-weighted shares of factor j's levels
(`pm_cell_weights()`, R/Kmatrix.R). Today the SEs take the s_j as known (advice `survey_shares_fixed`).

Influence function (linearization). mu_a = sum_c W_c h(x_ca' b). With IF(s_jl) = w_i ([l_j(i) = l] - s_jl) / sum w,
    H_ia = (w_i / sum w) sum_j (g_aj(l_j(i)) - mu_a) + D_a' IF_i(b),
    g_aj(l) = sum_{c: c_j = l} (W_c / s_jl) h(x_ca' b)      (the mean with factor j held at level l)
so the indicator route of `pm_svy_margins()` applies unchanged: columns Z_i(j,l) = w_i [l_j(i) = l] (sum_j L_j
columns, a few), V = L' Var(IF_b, Z) L with T[(j,l), a] = (g_aj(l) - mu_a) / sum w. Exact (a quadratic form), one
`svyrecvar()` call, postStrata included. Replicate designs: shares from each replicate's weights, b from its refit.

Steps:
1a. `Kmatrix()` (svyglm, "outer"): `rows_basis$outer = list(factors, grid)`: the cells of each mean (the
    reference-grid rows it averages over) and their nuisance factor levels; the K-row check of the engine
    (sum_c W_c x_ca = K row, 1e-8) guards it.
1b. `R/survey-margins.R`: `pm_svy_outer()` builds W, h, g and T from the grid and returns the same `aug(fun, D,
    rows)` as the other schemes (one engine, no copy of the variance code); `pm_svy_schemes` gains "outer";
    `survey_shares_fixed` then only fires when the engine falls back (`survey_margins_fixed` covers that) - drop
    the id or keep it for the fallback: decided by the code (one id per situation).
1c. Checks: JK1 replicate refits = linearization (as for proportional/cells, test-gee-survey.R, 1e-6 on a
    design where they must agree: the jackknife variance of the margins, by hand, with shares recomputed per
    replicate); coverage simulation in `dev/sim-survey-margins/` (add "outer": 2,000 samples of a stratified
    cluster design; single means and differences); covariatemeans/pm_slopes/contrastmeans/pm_joint get it through
    the augmented coefficients as now.
1d. Docs: ?Kmatrix paragraph, ?advice rows, NEWS, the review note's questions.

## 2. scam adapter (class c("scam", "glm", "lm"))

Found: eta = Xp beta_t with Xp = `predict(fit, newdata, type = "lpmatrix")` and beta_t = `fit$coefficients.t` (the
exponentiated, constrained coefficients); `vcov(fit)` = `fit$Vp.t`; then Xp V Xp' gives `predict(se.fit = TRUE)`
exactly (difference 0). `fit$coefficients` (unconstrained scale) and `fit$Vp` do not (error 2.99 and 0.035).

Steps:
2a. `R/adapter-scam.R`: `pm_coef.scam` (coefficients.t), `pm_vcov.scam` (vcov(fit)), `pm_basis.scam` (lpmatrix
    through the fit's own predict), `pm_linkinv.scam` (family), `pm_df.scam` (residual df n - sum(edf), as gam),
    `pm_data`. "scam" leaves `pm_unsupported_smooths`; because scam inherits "lm"/"glm", a scam fit is stopped
    (clear message) in every function the adapter does not cover: refits and residual methods (permmodels,
    bootmodels, residplot, CookD, varcomp, R2_glmm, pm_check, variogram, pm_equation). One list of the covered
    front ends: predictmeans, contrastmeans, covariatemeans, pm_slopes, pm_joint, tidy/pm_publish/autoplot.
2b. Statistics (explained): the covariance is scam's delta-method Bayesian covariance of beta_t, conditional on
    the smoothing parameters (no correction exists in scam). Near the constraint (a flat stretch of a monotone
    smooth: beta_t near 0) normal limits may cross the constraint. A simulation first (`dev/sim-scam/`: monotone
    curve with a flat part; coverage of pointwise means and of slopes); if coverage falls below about 93% there,
    an advice id `scam_constraint` (triggered by constrained coefficients near 0 in the smooths a mean uses);
    otherwise no advice.
2c. Outside references: `predict(fit, newdata, se.fit = TRUE)` for every grid point (1e-10), means as weighted
    averages of those rows; slopes against `scam::derivative.scam()` (value and SE); a gaussian scam with
    unconstrained smooths (bs = "tp") against mgcv::gam with the same sp.
2d. Tests in test-unsupported-smooths.R (scam now works; gss, SpATS, fields still stop) and a new test-scam.R.

## 3. sommer adapter (mmes; mmer is deprecated by its author)

Found (sommer 4.5-32): `fit$b` (fixed effects, names "Intercept", ...), no `vcov()` method, `Ci` not kept by
default; the fixed-effect covariance comes from `predict(fit, D = <matrix over all of b, u>)`'s `vcov`, = lmer's
unadjusted vcov to about 1e-4 on DT_example (the variance estimates differ in their last digits). Rank-deficient
X stops in mmes unless `fixedRank = "drop"`. `predict(fit, D = "Env")` gives means and SEs: an outside reference.
Old `mmer` fits carry `Beta` and `VarBeta` directly.

Steps:
3a. `R/adapter-sommer.R`: coefficients from `fit$b` (names mapped to the model matrix of `fit$fixedFormula`:
    "Intercept" -> "(Intercept)"); covariance from sommer's own predict with an identity D (or `VarBeta` for mmer);
    basis = model.matrix of the fixed formula with the fit's contrasts and levels; dropped coefficients
    (`zeroCoefficients`) as aliased (NA, non-estimable means as for lm).
3b. df: sommer gives none (its predict uses z, df = Inf). Default: containment df from sommer's random terms
    (`R/df-containment.R`, the term variables parsed from `vsm(ism(...))` and the Z columns of `randomDesign`),
    with an lmer fit of the same model as the check (same containment df); "asymptotic" when a term's structure
    cannot be parsed (relationship matrices, `vsm(usm(...))`), labelled. No Kenward-Roger: sommer's structures
    (relationship matrices, spatial splines) are not those of `pm_vcov_kr()`; advice `sommer_unadjusted` (SEs
    without the KR adjustment, containment df; for a small trial refit with lmer for KR) only when the design is
    small (df below 30, the rule already used for KR advice).
3c. Scope: single-trait gaussian fits. Multi-trait fits and other families stop with a clear message (what to
    use). Refit-based functions stop as for scam.
3d. References: `predict(fit, D = "Env")` means and SEs at 1e-8 (same covariance); lmer of the same model (means
    1e-4, df equal); a genomic model (`vsm(ism(id), Gu = A)`) runs and equals sommer's predict.
3e. sommer to Suggests (compiled: RcppArmadillo, enhancer, RcppProgress; about 10 minutes from source, binaries on
    CRAN/P3M for CI). Tests `skip_if_not_installed("sommer")`.

## Order and size

1 (outer) first: it changes survey SEs (statistical, reviewed at high effort). Then 2 (scam), then 3 (sommer).
One commit per step; related tests; NEWS, dev log, O16, CLAUDE.md lines (scam/sommer leave the "stop" decision of
2026-12-09; outer joins the survey decision); then the Rule 1 review, full suite, R CMD check. No PR until CRAN
answers.

## Questions for an outside check

- Check: is the influence function of a product-of-shares weighted mean the sum over factors of
  (w_i / sum w)(g_aj(l_j(i)) - mu_a), with g_aj the mean holding factor j at level l?
- Check: does scam's `vcov()` (Vp.t) with `predict(type = "lpmatrix")` give the SE of any linear combination of
  the linear predictor, as `predict(se.fit = TRUE)` does for single rows?
- Check: are normal-theory limits of a scam mean unreliable where the monotone smooth is flat (coefficients near
  the constraint)?
- Check: is SAS-type containment df a defensible default for sommer fits, which report none?
- Check: does sommer's fixed-effect block of the inverse mixed-model coefficient matrix equal lme4's unadjusted
  vcov for the same model and variance estimates?

## Done

- Step 1 (2026-12-22): "outer" in `pm_svy_margins()` through a second kind of unit (`pm_svy_units_outer()`, the
  cells of the factors averaged over; the distinct-row units moved to `pm_svy_units_rows()`, same numbers: the route
  check and the 124 survey tests unchanged). Checks: the influence of each row found by refitting with its weight
  nudged (w_i d mu / d w_i through svyrecvar()) = the linearization to 1e-7 (cluster, stratified with interactions,
  post-stratified; gaussian and quasibinomial, link and response scale); the jackknife over JK1 replicates by hand
  = the replicate route to 1e-13; additive models: "outer" = "proportional" exactly. Advice `survey_shares_fixed`
  retired (no case left: "outer" now has its shares' error, or falls back with `survey_margins_fixed`).
  Coverage (`dev/sim-survey-outer.R`, 2000 cluster samples per row, `dev/sim-survey-margins/results-outer.md`): single
  means 97.5% (10 clusters) and 94.6% (30) with the shares' error, 85.6% and 80.1% with the shares fixed; differences
  95-97% either way (the shares cancel in a difference of an averaged-over factor's means).
- Steps 2 and 3 (2026-12-22): scam and sommer adapters. scam (`R/adapter-scam.R`): `coefficients.t`, `vcov()`,
  lpmatrix basis through `pm_smooth_fit()` (the gam route of `Kmatrix()`); means, curves and contrasts =
  `predict(se.fit = TRUE)` to 1e-10 (gaussian and poisson, link and response scale); an unconstrained scam = `gam()`
  at the same sp (1e-14, df too); slopes = the central difference of scam's own predictions (1e-6).
  `scam::derivative.scam()` is not that derivative on these data (6.28 against 7.87 for the difference of scam's
  predictions at x = 0.498, in neither data nor sorted order), so it is not used as a reference. sommer
  (`R/adapter-sommer.R`): `mmes` and `mmer`, single-trait gaussian; covariance from `predict(fit, D = I)`; for
  `fixedRank = "drop"` fits the rows carry the dropped columns' relation (`fit$fixedRank$relation`) so sommer
  accepts them, and the covariance equals that of the fit without the dropped columns (1e-6). Means = sommer's
  `predict(D = "Env")` (1e-8); containment df = lmer's (`pm_containment_core()` split out of
  `pm_containment_df()`, lmer numbers unchanged); SEs = lmer's unadjusted ones to 1e-4. Advice `sommer_df` (one id
  for both cases of the plan: z tests when a random term is not made of factors; no KR with unbalanced groups and df
  under 30). Both classes are in `pm_means_only` (`R/foreign.R`): residplot, permmodels, varcomp, pm_equation, ...
  stop with what to use. Not done: a genomic model (`Gu = A`) test (its Z is the indicator of the id factor, the
  same code path). Coverage of scam limits (`dev/sim-scam.R`, 1000 data sets per row, monotone curve flat then
  rising, `dev/sim-scam/results.md`): means 91.6-96.3% (gam 95.4-97.0%); slopes 93.1-97.6%, but 74% at x = 0.4,
  just before the bend, where the true slope is 0 and the constrained estimate cannot go below it (gam 99%). Below
  the plan's 93%, so advice `scam_constraint` (`pm_slopes()`, a constrained smooth of the covariate and a slope
  within 2 SE of 0).
- Rule 1 review of 46e390e..29add44 (8 findings), all fixed: (1) containment by names only gave whole-plot
  treatments the residual df when plots are labelled 1..12 (44 against KR's 8): `pm_containment_core()` adds the
  span rule (a random effect contains a term whose columns lie in the span of its Z), for lmer and sommer alike;
  test with lmer's containment and KR df (8). (2) scam slopes near a flat stretch: advice `scam_constraint`
  (29add44). (3) helmert-fitted, sum-predicted sommer means were wrong with no word (same column names): the fit's
  X (first columns of `W`) is checked; the adapter's stops are class `pm_adapter_error`, which `Kmatrix()` passes
  on. (4) "outer" survey margins: the number of cells is checked before they are built (reason "too many cells").
  (5) sommer b and V computed once per fit (`pm_sommer_parts()`, a cache keyed on the fit's estimates and
  `options("contrasts")`). (6) `pm_joint` in the `sommer_df` row of `?advice`. (7) the article says where the two
  classes are tested. (8) the means-only stop no longer says every function refits. Gu test added (means = sommer's
  predict, 1e-8).
