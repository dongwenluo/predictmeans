# Plan: an adapter for dwreml fits (2026-12-24, plan only, nothing built)

Aim: `predictmeans()`, `contrastmeans()`, `pm_joint()`, `covariatemeans()` and `pm_slopes()` for fits of `dwreml`
(Butler, Welham and others; 1.0.95, GPL, not on CRAN). Its own `predict()` stops in 1.0.95 ("prediction still under
development") and its Wald tests have no denominator df, so these are the numbers its users lack.

## What a fit gives (tried on 1.0.95, R 4.6.2)

| Question | Found |
|---|---|
| Coefficients | `coef(fit)$fixed`: one column per level (`Variety_Victory`), the last ones aliased (value 0, `vcoeff` 0); any `options(contrasts)` ignored |
| Same means as `lmer` | yes: mapped to treatment contrasts, coefficients differ by 1e-8 (oats, a covariate, missing `y`) |
| Covariance of the fixed effects | not kept in an ordinary fit (only its diagonal, `vcoeff`) |
| `vcov(fit)` | needs `dwreml.options(CinvFull = )` set before the fit, and then fills one triangle only: not usable as it is |
| Covariance from an ordinary fit | one evaluation at its own estimates (`fixgammas = TRUE`, `maxit = 1`, `CinvFull` = all fixed terms): the parameters do not move, equals `vcov(lmer)` to 1e-8, AR1 residuals: `vcov(gls)` to 6e-4 (both programs' own estimates of the correlation) |
| The same with `maxit = 0` | **crashes R (segfault): never call it** |
| Covariance of the variance parameters | `fit$ai` is already the inverse average information (ratios to sigma2, then sigma2) |
| Satterthwaite df | central differences of that evaluation: 9.86, 10.07, 9.73 against `lmer`'s 9.76, 9.97, 9.64 (average against observed information); 0.13 s |
| Component at zero | `vparameters.con` is "B", its row of `ai` is 0 |
| Empty cell, covariate aliased with a factor | the dropped coefficients have `vcoeff` 0 |

## Rules

- **One evaluation function**, `pm_dwreml_eval(fit, par)`: the fit's call with its own `G.param` / `R.param`, data =
  `fit$mf`, options set and put back (`CinvFull = NULL` does not reset it: the old formula must be given back), console
  output caught, MUMPS log files in `tempdir()`. After it, the variance parameters, sigma2 and `vcoeff` must equal the
  fit's (1e-6), otherwise stop: never means with the covariance of another fit. Kept in a cache for the last fit.
- **Coefficients**: the level columns are mapped to `model.matrix()` of the fixed formula by solving X T = X_dwreml;
  the residual must be 0, otherwise stop. Coefficients not estimated are NA, so estimability works as for `lm`.
- **df**: Satterthwaite by default, for every variance structure (AR1, unstructured, known matrices), parameters at a
  bound or fixed left out, as `R/kr.R` does. `"containment"` when all random terms are factors and the residuals
  independent; `"asymptotic"` on request.
- **Kenward-Roger**: only where the covariance matrix is linear in the parameters (variance components, unstructured):
  there the adjustment follows from the first and second differences of the same evaluation. For AR1 and the like it
  needs a term (R_ij) the fit does not give: Satterthwaite, and the advice says the SEs are not adjusted.
- **Stops clearly**: non-gaussian families, multivariate responses, fits not converged, fixed terms that are not plain
  R terms (`spl()`, `at()`, ...), known matrices no longer found. Functions that refit stop through `pm_means_only`.
- **Not on CRAN**: not in Suggests; found by name when needed (`pm_need()`), so `R CMD check` stays clean. CI cannot
  install it. Tests with real fits run where it is installed; the mapping, triangle and df arithmetic are also tested
  everywhere on a small stored result of a real run on simulated data.

## Steps (one commit each)

1. `R/adapter-dwreml.R`: evaluation, coefficients, covariance, data, stops. References: `lmer` (split plot, missing
   values, covariate, empty cell) and `gls` / `lme` (AR1, unstructured), all with dwreml's variance parameters given, so
   that only the formula is compared (1e-6).
2. df: Satterthwaite from the differences; step size checked (df stable over steps 1e-2 to 1e-4) and correlations near
   their bounds. References: `lmer` and `pm`'s nlme route with the average information (1e-3).
3. Kenward-Roger for linear structures. Reference: `pm_vcov_kr(information = "average")` (1e-3). Kept only if it
   agrees; otherwise Satterthwaite with the advice.
4. Advice `dwreml_df`, help, `_pkgdown.yml`, NEWS, dev log, O16, CLAUDE.md line; the lists of `helper-messy.R`.
5. Coverage simulation of means and differences in a small spatial trial (AR1 x AR1), Satterthwaite against z.
6. Block checks and the Rule 1 review, then a small PR when asked.

Not in this plan: means that include random effects (varieties fitted as random), `se_ranef()`, `varcomp()`, equations.

## Risks

- dwreml is young: names and behaviour may change. The check after the evaluation turns that into a stop, not a wrong
  number; the tested version is named in the help.
- A crash inside dwreml ends the R session and cannot be caught, so only the calls listed above are used.
- Many variance parameters and thousands of fixed effects: 2 evaluations per parameter, each with a full inverse of the
  fixed-effect block. Timed in step 2; above a size to be found there, a message says why it is slow.
- The binary tried here was built for R 4.5.2.

## Questions for an outside check

- Check: is the inverse of the average information a valid covariance of the REML variance parameters for Satterthwaite
  df, as the observed information is?
- Check: with a covariance matrix linear in its parameters, is the Kenward-Roger adjusted covariance Phi minus the sum
  of W_ij times the second derivative of Phi?
- Check: for AR1 residuals, does that identity fail because of the second derivatives of the covariance matrix (the
  R_ij term)?
- Check: does fixing the ratios to sigma2 and running one iteration give the same C^-1 as the converged fit?
- Check: is it right to leave a variance parameter estimated at its bound out of the Satterthwaite df?
