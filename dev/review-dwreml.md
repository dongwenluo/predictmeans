# Plan: an adapter for dwreml fits (2026-12-24, plan only, nothing built)

Aim: `predictmeans()`, `contrastmeans()`, `pm_joint()`, `covariatemeans()` and `pm_slopes()` for fits of `dwreml`
(Butler, Welham and others; 1.0.95, GPL, not on CRAN), which has the syntax and variance models of ASReml-R. Its own
`predict()` stops in 1.0.95 ("prediction still under development") and its Wald tests have no denominator df.
The adapter must work for any variance structure, so nothing in it may depend on which one was fitted.

## The idea

One evaluation of the fit at given variance parameters gives everything: `fixgammas = TRUE`, `maxit = 1`,
`snp = TRUE`, the fit's own `G.param` / `R.param`. `snp = TRUE` returns the coefficient matrix C of the mixed model
equations, which is inverted here (sparse, `Matrix`): covariance of the fixed effects = sigma2 x its fixed block. The
same call at slightly moved parameters gives the derivatives for Satterthwaite df. dwreml does the variance model.

**Not `CinvFull`** (dwreml's option for the same inverse), nor `vcov(fit)`, which reads it and fills one triangle only.
With `CinvFull` repeated calls crash R or hang after 28 to 135 calls (segfault, "double free or corruption"), and with
`maxit = 0` at once. With `snp` or `Cmat`: 300 calls on each of 4 models, no crash (`dev/dwreml-probe/crash-loop.R`).

## Tried on complex models (`dev/dwreml-probe/cases.R`)

Reference: Sigma built by hand from the fitted parameters, then GLS, its derivatives and the average information in
plain R; dwreml's own numbers are not used. "vcoeff" is the diagonal dwreml keeps in every fit.

| Model | Parameters | Covariance against | Largest difference | Satterthwaite df |
|---|---|---|---|---|
| Slate Hall Farm, `ar1(Row):ar1(Column)` | 2 | hand | 7e-15 | = hand (77.2-90.5) |
| the same + nugget (`units`) | 3 | hand | 5e-14 | = hand |
| the same as blocks (`Rep + RowBlk + ColBlk`) | 3 | hand | 3e-14 | = hand |
| 3 sites, `diag(Site):Geno`, own AR1 x AR1 per site (`dsum`) | 12 | hand | 1e-14 | = hand (24.2-49.0) |
| 3 sites, `us(Site):Geno` | 6 | hand | 1e-14 | = hand |
| 3 sites, `corgh(Site):Geno` | 6 | hand | 1e-14 | = hand, and = `us` to 0.002 |
| 3 sites, `us(Site):Geno + at(Site):Rep`, `dsum` AR1 x AR1 | 18 | vcoeff | 5e-15 | 9.4-50.1; two variances at 0 left out |
| 3 sites, factor analytic: `rr(Site, 1):Geno + diag(Site):Geno` | 6 | vcoeff | 2e-14 | stable |
| 3 sites, `corh(Site):Geno`, own residual variances | 7 | vcoeff | 2e-14 | stable |
| Repeated measures, `us(Time)` | 10 | hand | 1e-15 | 21, the exact value; logLik = `gls` |
| the same as `chol(Time)`, `corgh(Time)` | 10 | vcoeff | 7e-15 | 21 |
| `ar1h(Time)` | 5 | hand | 6e-15 | = hand (23.4-40.3) |
| `ante(Time)` | 7 | vcoeff | 4e-15 | stable |
| Relationship matrix, `vm(Geno, K)` | 1 | hand | 5e-15 | = hand |
| Random regression, `str(~ Subject + Subject:x, ~ us(2):id(27))` | 3 | hand | 4e-15 | 25 |
| Fixed `at(Site):x`, `pol()`, `lin()` | 1 | vcoeff | 8e-15 | stable |

"= hand": to about 1e-4, step 1e-3; "stable": the same for steps 1e-2, 1e-3 and 1e-4. Time for the df: 0.05 to 1.6 s.
With `lmer` (split plot, missing values, covariate) the coefficients agree to 1e-8 and the covariance to 1e-8.

Also found:
- `fit$ai` is the inverse average information of the parameters as dwreml holds them, sigma2 last when it is estimated;
  parameters at a bound have rows of 0.
- Joint covariance of fixed effects and a random term (Slate Hall, varieties random): exact too (1e-15, by `CinvFull`;
  the same C holds it). So means of random varieties (BLUPs) are possible later.
- With default settings several spatial fits end with "parameter convergence false" though the likelihood converged.
- `cbind(y1, y2) ~ trait` failed in my one try, so multivariate fits are not covered yet. The same model with the data
  stacked and `us(trait)` in the residual works.

## Kenward-Roger: possible for linear structures only

For a covariance linear in its parameters (variance components, `us()`, `diag()`, `str()` with `us()`) the adjusted
covariance is Phi - sum W_ij d2Phi / (d theta_i d theta_j), from the same evaluation. Tried: blocks 62.3380 = by hand
(unadjusted 62.0193); `us(Site)` 0.491323 against 0.491324 (unadjusted 0.483853).

For AR1 and other correlations a term (second derivatives of Sigma) is missing. That matters: on Slate Hall the hand
calculation gives SEs of differences 2.7-2.9% larger than unadjusted, with a nugget about 7%. So for these
models the first version has Satterthwaite df and unadjusted SEs, says so, and step 5 measures what that costs.

## Rules

- **One evaluation function**, `pm_dwreml_eval(fit, par)`: data = `fit$mf`, dwreml's options put back to the old values
  (NULL does not reset a formula option), console output caught, MUMPS log files in `tempdir()`. After it the variance
  parameters, sigma2, `vcoeff` and the coefficients (C^-1 rhs) must equal the fit's, otherwise stop: never means with
  the covariance of another fit. Results of the last fit are kept.
- **Parameters** are moved by their name in `G.param` / `R.param`, each found exactly once; those fixed or at a bound
  are left out, as in `R/kr.R`.
- **Coefficients**: dwreml has one column per level, the aliased ones with `vcoeff` 0. They are mapped to
  `model.matrix()` of the fixed formula by solving X T = X_dwreml; the residual must be 0, otherwise stop.
- **df**: Satterthwaite by default for every structure; `"containment"` only when all random terms are factors and the
  residuals independent; `"asymptotic"` on request.
- **Fixed terms**: plain R terms first; `lin()`, `pol()` and `at()` through their columns if the mapping holds,
  otherwise a stop that names the term.
- **Stops clearly**: non-gaussian families, multivariate responses, likelihood not converged, a relationship matrix no
  longer found. "Parameters not converged" is advice: refit with more iterations.
- Functions that refit stop through `pm_means_only`.
- **Not on CRAN**: not in Suggests; found by name when needed, so `R CMD check` stays clean. CI cannot install it: tests
  with real fits run where it is installed; the arithmetic is also tested everywhere on a small stored result of a
  real run on simulated data.

## Steps (one commit each)

1. `R/adapter-dwreml.R`: evaluation, coefficients, covariance, data, stops; the table above as tests (1e-8).
2. Satterthwaite df; the hand calculation as reference (1e-3), `us` = `chol` = `corgh`, correlations near their bounds.
3. Kenward-Roger for linear structures, against the hand calculation and `pm_vcov_kr(information = "average")` (1e-3).
4. Advice (`dwreml_df`: SEs not adjusted, parameters not converged), help, article section with a spatial trial and a
   multi-site trial, `_pkgdown.yml`, NEWS, dev log, O16, CLAUDE.md line, the lists of `helper-messy.R`.
5. Coverage simulation (AR1 x AR1 with and without nugget, small and medium trial): unadjusted SEs with Satterthwaite
   df against z and against the full Kenward-Roger by hand. If the limits are clearly too short, the AR1 case is
   decided again before release (see the open question).
6. Block checks and the Rule 1 review, then a small PR when asked.

Later, each its own plan: means of random terms (BLUPs, e.g. varieties random, with prediction-error SEs), multivariate
responses, `se_ranef()`, `varcomp()`, equations.

## Open question for the maintainer

- AR1 models: is "Satterthwaite df, unadjusted SEs, with advice" enough for the first version? The alternative is to
  build the second derivatives of the correlation models ourselves (`ar1` first), which is exact for those models only.

## Risks

- dwreml is young: names and behaviour may change. The check after the evaluation turns that into a stop, not a wrong
  number; the tested version is named in the help.
- A crash inside dwreml ends the R session and cannot be caught. 1200 calls without one is evidence, not proof; the
  binary tried was built for R 4.5.2 and run on 4.6.2. The crash is worth reporting to dwreml's maintainer.
- Large trials: C is as large as fixed plus random effects, and each parameter needs 2 evaluations. Timed in step 2 with
  some thousand effects; above a size found there, a message says why it is slow.
- Real ASReml-R fits (class `asreml`) are not in the plan: no licence here, so nothing could be checked.

## Questions for an outside check

- Check: is sigma2 times the fixed block of the inverse coefficient matrix of the mixed model equations the covariance
  of the fixed effects for any G and R structure, reduced rank included?
- Check: is the inverse of the average information a valid covariance of the REML variance parameters for Satterthwaite
  df, as the observed information is?
- Check: with a covariance matrix linear in its parameters, is the Kenward-Roger adjusted covariance Phi minus the sum
  of W_ij times the second derivative of Phi?
- Check: for AR1 residuals, does that identity fail because of the second derivatives of Sigma (the R_ij term)?
- Check: is it right to leave a variance parameter estimated at its bound out of the Satterthwaite df?
