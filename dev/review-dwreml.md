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

**Never `vcov(fit)`, `Cinv` or `CinvFull`.** `vcov()` fills one triangle only, and with `Cinv = Cij(TRUE) ~ ...` it
holds only part of the inverse, the rest silently 0 (see "Findings of another AI").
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

## Kenward-Roger for every structure, AR1 included

**Decision proposed: first-order Kenward-Roger, the rule predictmeans has for `gls` / `lme`** (`R/satt-nlme.R`; = SAS
`DDFM=KR(FIRSTORDER)`, and = SAS `DDFM=KR` for variance components and `us()`). SAS's default `KR` adds a term in the
second derivatives of Sigma, which depends on how AR1 is parameterised, and which is too large in small trials (below).

**How, without knowing the structure.** The evaluation gets one more random term with one level per row and a known
variance g. Its block of C, less I/g, with the other random effects and the missing plots (`mv_`) absorbed, is
Sigma^-1 of the observed data: exact to 5e-14 against Sigma built by hand. With V_i = (d Sigma^-1 / d theta_i) X, by
differences of two evaluations:

    P_i = X'V_i,  Q_ij = V_i' Sigma V_j,  Phi_A = Phi + 2 Phi {sum W_ij (Q_ij - P_i Phi P_j)} Phi

Phi, P, Q and W are what `R/kr.R` works with, so its F test and df serve unchanged. Only sparse solves: no n x n matrix.
Sigma does not depend on the fixed effects, so these evaluations are made with an intercept only (18 s -> 7 s for
1188 plots and 64 varieties). No list of variance models, no kernels: `ar1`, `us`, `rr`, `ante`, `vm`, `dsum` alike.

**W, the covariance of the variance parameters:** the observed information, as SAS and as predictmeans for `lmer` and
`gls`; dwreml's `ai` is the average information. dwreml's score, differenced, gives it in 2 evaluations per parameter.
If it is not positive definite: the average information, with a message (the rule of `pm_kr_info_check()`).
A trap found here: one iteration reports the score *after* its step (0.3 of the full one), so the differences were
0.7 of the truth for `us` and multi-site models, but right for one AR1 x AR1 field. With `step.size = 1e-10` they equal
the second differences of the log-likelihood to 4e-4 on three models, off the diagonal too (`info-check.R`).

**Checked** (`kr1.R`, 16 of the models above): adjusted SEs = the hand calculation to 5e-7 for the 10 with a hand Sigma;
steps 1e-2 and 1e-3 agree to 5e-5 for all 16. `us` = `corgh` (multi-site SEs 1.2-3.6% larger than unadjusted in both).
Against the real SAS run of AR(1) with 5 of 48 values missing (`sas-ar1.R`), every printed digit:

| SAS `KR(FIRSTORDER)` | Group A | Group B | Time 1 | Time 2 | Time 3 | Time 4 |
|---|---|---|---|---|---|---|
| SE, SAS | 0.3538 | 0.3493 | 0.3257 | 0.3228 | 0.3228 | 0.3355 |
| SE, dwreml by this route | 0.3538 | 0.3493 | 0.3257 | 0.3228 | 0.3228 | 0.3355 |
| df, SAS | 12.9 | 12.3 | 25.0 | 25.1 | 25.1 | 26.2 |
| df, by this route | 12.9 | 12.3 | 25.0 | 25.1 | 25.1 | 26.2 |
| df with dwreml's `ai` instead | 11.9 | 11.3 | 24.0 | 24.2 | 24.2 | 25.3 |

**Which adjustment is right** (`sim-ar1.R`): simulated AR1 x AR1 trials, all pairwise differences, observed information.
SE ratio = mean estimated SE / true SE (1 is right; Monte Carlo error 0.4-0.6%); coverage of 95% limits.

| Trial (data sets) | | Unadjusted, z | Unadjusted, t | First order | SAS `KR` | SAS `KR2` |
|---|---|---|---|---|---|---|
| 10 x 15, 25 varieties (1095) | SE ratio | 0.986 | 0.986 | 1.000 | 1.018 | 0.997 |
| | coverage | 94.4 | 94.7 | 95.0 | 95.4 | 95.0 |
| the same + nugget (727) | SE ratio | 0.966 | 0.966 | 0.994 | 0.996 | 0.995 |
| | coverage | 93.9 | 94.3 | 94.9 | 95.0 | 94.9 |
| 6 x 8, 16 varieties (3399) | SE ratio | 0.933 | 0.933 | **1.001** | **1.065** | 0.990 |
| | coverage | 92.0 | 93.5 | 94.9 | 96.3 | 94.7 |
| the same + nugget (1730) | SE ratio | 0.892 | 0.892 | 0.986 | 1.022 | 0.986 |
| | coverage | 90.4 | 92.1 | 94.3 | 95.1 | 94.1 |

- Unadjusted SEs (the first plan for AR1) are 7 to 11% too small in small trials: not good enough as the default.
- First order is right in three of the four, and 1.4% low in the hardest one, where `KR` is 2.2% high.
- That last row is weaker evidence: 36% of its data sets were left out (not converged, a correlation near 1, or an
  information matrix that is not positive definite), as 48 plots cannot carry four variance parameters.
- `KR2` is no better than first order, and needs more second derivatives.

SAS's `KR` itself is not planned. If a user must match it: it is the mean of the first-order covariance and
Phi - sum W_ij d2Phi / (d theta_i d theta_j) (Slate Hall: 59.596 by hand and by this), about 2 k^2 evaluations.

**Time** (evaluations: 1 + 4 k for k parameters): AR1 x AR1, 150 plots, about 0.5 s; 3 sites, 12 parameters, about 2 s;
6 sites, 1188 plots,
24 parameters, 23 s (17 for Sigma^-1, 6 for the information), 90% of it inside dwreml. With few parameters size matters
little: AR1 x AR1 with 200 varieties, 2000 plots 3.4 s, 5000 plots 11.5 s and 560 MB. Once per fit, then kept.

## A trial adapter, end to end (2026-12-24)

A draft adapter was put in a throwaway copy of the package (`dev/dwreml-probe/draft-adapter.R`; not in predictmeans) and
used through the real functions. Largest relative difference from the same model by another package:

| Fit | Reference | Estimates | SE | df |
|---|---|---|---|---|
| Split plot, balanced; missing values + covariate | `lmer` | 5e-5 | 5e-5 | 5e-5 |
| Empty cells, `subset`, a variance at 0, `contr.sum` | `lmer` | 1e-4 | 1e-4 | 1e-4 |
| Split plot with a slope per level, tight convergence: `pm_joint()`, `pm_slopes()`, `covariatemeans()`, `contrastmeans()`, tukey pairs, Satterthwaite, proportional weights | `lmer` | 6e-6 | 2e-6 | 1e-5 |
| AR(1), 5 of 48 values missing | `gls(corAR1)` | 1e-4 | 1e-4 | 1e-4 |
| Slate Hall, AR1 x AR1, dwreml's default convergence | `gls` (own AR1 x AR1 class) | 1e-4 | 2e-4 | 1e-3 |
| the same, `vp.tol = 1e-9`, `ll.tol = 1e-12` | `gls` | 5e-7 | 2e-6 | 1e-5 |

So what is left is where the two optimisers stop. Fits made in a wrapper function and kept in a list work too.
Same NA pattern and warnings for empty cells as `lmer`. `varcomp()`, `CookD()`, `R2_model()`, `permmodels()` and
`residplot()` stop with the means-only message; `se_ranef()` and `anova()` with their own.

What it changed in this plan:
- **Coefficients need no parsing of dwreml's names.** With Sigma^-1 at hand they are generalised least squares on R's
  own `model.matrix()` of the fixed formula. Check on every fit: the rank and the regression sum of squares
  b' Phi^-1 b must equal those from dwreml's own coefficients (they do not depend on the coding).
- **The check of the information matrix must not depend on units**: sigma2 is 39,000 at Slate Hall and the correlations
  are below 1, and an absolute tolerance called a good matrix "not positive definite" (df 4% off). predictmeans itself
  had the same fault for `lmer`: fixed on 2026-12-24 (`pm_info_unit()`, `R/varcomp.R`).

**dwreml 1.0.95 takes these arguments and ignores them without a word**, so the means would answer another question:

| Given | What dwreml fits | The adapter |
|---|---|---|
| `weights = w` | the unweighted model (same log-likelihood) | stops, unless the weights are all equal |
| `offset(x)` in `fixed` | the model without it (sigma2 1.172 = `lmer` without, 1.492 with) | stops |
| `family = binomial()`, `poisson()` | the gaussian model | stops |

Also: a response written as `log(y)` fails in dwreml, so it must be a column; predictmeans cannot know the
transformation, and the user gives `trans =` (help). `poly(x, 2)` fits, but the fit keeps only its columns, not `x`: the
data are then read from the call, checked against the fit's rows, or asked for with `data =`.

## Findings of another AI (2026-12-24), tested here

| Claim | Here | In the plan |
|---|---|---|
| `Cinv = Cij(TRUE)` gives a partial inverse; `vcov()` the rest as 0 | **True.** Oats: 41 of 78 entries, SEs of pairs wrong by up to 4.02. A 6-site factor-analytic fit: 10 of 15 entries 0, C2 - C3 5.53 instead of 3.74 (my model, so not the figures quoted) | `vcov()` and `Cinv` never read; C from `snp`. A test compares the pairs' SEs with `lmer` |
| Default `icntl4 = 2` ends R on Windows | Not testable here (Linux). `icntl4 = 0` also stops `mumps_log.txt` being written into the user's folder | Evaluations run with `icntl4 = 0`, put back after |
| `formula()`, `terms()`, `coef()` return lists | **True** (3, 3 and 2 elements); `model.frame()` is a data frame here | Read `fit$formulae`, `fit$coefficients`, `fit$mf`, never the generics |
| `pol()` returns NULL | **True**; `model.frame()` cannot find it either | Columns from the fit; a stop that names the term if they do not map |
| `update()` fails on list elements and in wrappers | **True.** The stored call fails likewise: `dwreml(fixed = f, random = r)` fitted in a function, "object 'r' not found" | The call is rebuilt from `fit$formulae` and `fit$mf` (works: same covariance, difference 0) |

predictmeans today stops on a dwreml fit ("write pm_coef(), pm_vcov() and pm_basis() methods"), also with `Cinv` on: it
does not use the partial covariance.

## Rules

- **One evaluation function**, `pm_dwreml_eval(fit, par)`: data = `fit$mf`, dwreml's options put back to the old values
  (NULL does not reset a formula option), console output caught, `icntl4 = 0` (no log file). After it the variance
  parameters, sigma2, `vcoeff` and the coefficients (C^-1 rhs) must equal the fit's, otherwise stop: never means with
  the covariance of another fit. Results of the last fit are kept.
- **Parameters** are moved by their name in `G.param` / `R.param`, each found exactly once; those fixed or at a bound
  are left out, as in `R/kr.R`.
- **Coefficients** and their covariance: generalised least squares with Sigma^-1 from the evaluation, on R's own
  `model.matrix()` of the fixed formula. Rank and regression sum of squares must equal dwreml's, otherwise stop.
- **SEs and df**: first-order Kenward-Roger by default for every structure, as for `lmer`, `gls` and `lme`;
  Satterthwaite with
  unadjusted SEs on request, or when the adjustment fails (a message, `pm_try_vcov_kr()`). `"containment"` only when
  all random terms are factors and the residuals independent; `"asymptotic"` on request.
- **Fixed terms**: plain R terms first. `lin(x)`, `pol(x, k)` and `at(f)` can be rewritten in R's terms (`x`,
  `poly(x, k)`, `f`), kept only if the sum-of-squares check holds; until then a stop that names the term.
- **Stops clearly** (through `pm_adapter_stop()`, or the message is hidden behind "can't handle a model of class"):
  weights, offsets and families dwreml ignored, multivariate responses, likelihood not converged, a relationship
  matrix no longer found. "Parameters not converged" is advice: refit with more iterations.
- Functions that refit stop through `pm_means_only`.
- **Not on CRAN**: not in Suggests; found by name when needed, so `R CMD check` stays clean. CI cannot install it: tests
  with real fits run where it is installed; the arithmetic is also tested everywhere on a small stored result of a
  real run on simulated data.

## Steps (one commit each)

1. `R/adapter-dwreml.R`: evaluation, coefficients, covariance, data, stops; the tables above as tests (1e-8 against the
   hand calculation; `lmer` and `gls` with tight convergence, 1e-4). Edits elsewhere are one line each: the class lists
   in `R/foreign.R` and `R/refgrid.R`, the KR route in `R/inference.R`, and `pm_coef()`/`pm_vcov()` in place of
   `coef()`/`vcov()` in `pm_nlme_df()` (`R/satt-nlme.R`) and `pm_kr_ftest()` (`R/kr.R`).
2. Observed information (`W`), Satterthwaite df; references: the hand calculation, second differences of the
   log-likelihood (1e-3), `us` = `chol` = `corgh`, correlations near their bounds.
3. First-order Kenward-Roger by the row term, any structure; references: the SAS AR(1) run (printed digits),
   `pm_vcov_kr_nlme()` for the same `gls` fit, `lmer` for variance components, the hand calculation.
4. Advice (`dwreml_df`: adjustment not made, parameters not converged), help, article section with a spatial trial and a
   multi-site trial, `_pkgdown.yml`, NEWS, dev log, O16, CLAUDE.md line, the lists of `helper-messy.R`.
5. Coverage simulation: AR1 x AR1 is done (above); one multi-site case (`us` + `dsum`) to add.
6. Block checks and the Rule 1 review, then a small PR when asked.

Later, each its own plan: means of random terms (BLUPs, e.g. varieties random, with prediction-error SEs), multivariate
responses, `se_ranef()`, `varcomp()`, equations.

## Question for the maintainer

- First-order Kenward-Roger as the default for all dwreml fits (it is not SAS's default `DDFM=KR` for AR1): agreed?

## Risks

- dwreml is young: names and behaviour may change. The check after the evaluation turns that into a stop, not a wrong
  number; the tested version is named in the help.
- A crash inside dwreml ends the R session and cannot be caught. 1200 calls without one is evidence, not proof; the
  binary tried was built for R 4.5.2 and run on 4.6.2. The crash, the partial
  `vcov()`, and the ignored weights, offset and family are worth reporting to dwreml's maintainer.
- Large trials: each parameter needs 4 evaluations (about 0.35 s for two of them and 0.12 s for the others at 1188
  plots). Above a size found in step 3, a message says why it is slow and that Satterthwaite is faster.
- The row term must stay out of the user's sight and clear of a user's column of the same name (a plain name made
  unique: one starting with a dot breaks dwreml's parser).
- Real ASReml-R fits (class `asreml`) are not in the plan: no licence here, so nothing could be checked.

## Questions for an outside check

- Check: is sigma2 times the fixed block of the inverse coefficient matrix of the mixed model equations the covariance
  of the fixed effects for any G and R structure, reduced rank included?
- Check: is the inverse of the average information a valid covariance of the REML variance parameters for Satterthwaite
  df, as the observed information is?
- Check: with an extra independent random term of known variance g for every row, is its block of C (other random
  effects absorbed) minus I/g equal to the inverse of the covariance matrix of the data?
- Check: is first-order Kenward-Roger (without the second derivatives of Sigma) free of the parameterisation of an AR1
  covariance, and SAS's `DDFM=KR` not?
- Check: is it right to leave a variance parameter estimated at its bound out of the Satterthwaite df?
