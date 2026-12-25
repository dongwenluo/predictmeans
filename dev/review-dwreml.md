# An adapter for dwreml fits (planned and built 2026-12-24)

Aim: `predictmeans()`, `contrastmeans()`, `pm_joint()`, `covariatemeans()` and `pm_slopes()` for fits of `dwreml`
(Butler, Welham and others; 1.0.95, GPL, not on CRAN), which has the syntax and variance models of ASReml-R. Its own
`predict()` stops in 1.0.95 ("prediction still under development") and its Wald tests have no denominator df.
The adapter must work for any variance structure, so nothing in it may depend on which one was fitted.

**State:** decided by the maintainer on 2026-12-24 ("run all steps in the plan"): first-order Kenward-Roger is the
default for every dwreml fit. Code `R/adapter-dwreml.R`, tests `tests/testthat/test-dwreml.R`. What the built adapter
gives, and what changed from the plan, is in "Built"; a second adapter written by another AI is compared in "A second
adapter".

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
  the same C holds it). So means of random varieties (BLUPs) are possible (done, below).
- With default settings several spatial fits end with "parameter convergence false" though the likelihood converged.
- Several responses: `cbind(y1, y2) ~ trait` (4 forms tried, 2026-12-25) stops inside dwreml 1.0.95 ("cannot coerce type
  'closure'"), and `as.multivariate =` too ("implies 400 observations"), so no such fit can reach predictmeans (it would
  stop, `pm_dw_check()`). The same model stacked, `y ~ trait, random = ~ us(trait):Geno, residual = ~ id(plot):us(trait)`,
  works in every function: (co)variances, means, SEs, df and BLUPs equal the closed form of a balanced design (mean
  squares and products of `manova()`, 1e-4 or better, `test-dwreml.R`).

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
Same NA pattern and warnings for empty cells as `lmer`. `CookD()`, `permmodels()` and `residplot()` stop with the
means-only message; `anova()` with its own. (Since 2026-12-25 `residplot()` and `anova()` work: sections below.)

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

## A second adapter, by another AI (2026-12-24): used as a reference

The maintainer sent it (functions, ten examples, five test blocks). It was read and run here, not copied. Its estimates
are right. Its weak point is inference: **the residual df for every test, and SEs without adjustment**, whatever is
between blocks, farms or sites.

| Fit | Second adapter | Reference | Built adapter |
|---|---|---|---|
| Oats, varieties (whole plots) | df 60 | df 10 (`lmer`) | = `lmer` |
| Oats, unbalanced, an empty cell | df 51, SEs up to 0.3% off | df 8.7 to 37 (`lmer`) | SEs 1e-6, df 1e-5 |
| 6 farms in 3 regions, regions | df 112; one pair p 0.0019, joint p 0.0039 | df 2.98; p 0.050 and 0.093 (`lmer`) | = `lmer` to 1e-6 |
| the same, cultivars | p up to 197 times too small | df 20 to 25 (`lmer`) | = `lmer` to 1e-7 |
| `besag.met` C1, AR1 x AR1, 64 varieties | df 126, SEs up to 2.4% too small, 598 of 2016 pairs below 0.05 | df 62 to 117 (`gls`) | = `gls` (SEs 1e-6, df 4e-6), 579 pairs |
| 4 sites, `site:block` + `dsum` | df 164; sites p 0.053 and 0.012 | none in another package | df 3.2 to 4.8; p 0.14 and 0.054 |

With 60 df where 10 are right, 95% limits cover 92.7%. Its tests compare estimates and SEs only, with loose tolerances,
so they could not see this: ours compare df and p-values too. It also said "not estimable" for designs of full rank,
and counted missing plots in `n`.

Taken from it: the test of empty cells with missing values, the `poly()`, `I()` and `poly(raw = TRUE)` tests, reading
variables the fit does not keep from the call's data, and the advice to refit. Right and useful, but each its own plan
(below): `varcomp()`, Piepho's R2 (= `lme` to 1e-6), a summary and plots of factor analytic fits (scores and loadings
are only defined up to rotation, so what is shown must not depend on it).

## Built

| Check (`test-dwreml.R` or by hand) | Agreement |
|---|---|
| Split plot, balanced, unbalanced, empty cell: `lmer` | SEs 1e-6, df 1e-5 |
| `poly`, `ns`, `I`, `poly(raw)`, `lin`, `pol`, `at`; random intercept and slope: `lmer` | 1e-8 to 1e-6 |
| Unstructured residuals, `us` = `chol` = `corgh`: `gls` | SEs 1e-6, df 1e-5 |
| Relationship matrix `vm(Geno, K)`: `lme` | SEs 5e-9, df 3e-7 |
| AR(1), 5 of 48 missing: SAS `KR(FIRSTORDER)` and Satterthwaite | every printed digit |
| AR1 x AR1 + nugget; two sites by `dsum`: by hand | 1e-6 |

Changed from the plan:
- **The user's data.** dwreml keeps no row names, so `data =` is matched by the order of its complete rows and then
  compared value by value; data in another order stop. A factor level without any observed plot is dropped, as `lmer`
  does. Both were found by the messy-data test, which has the class now.
- **"Parameters not converged"** is said only when the step left is over 2% of a standard error. dwreml flagged Slate
  Hall at 0.003 SE; refitting moved SEs by 3e-5 and df by 5e-5.
- **`df_method = "residual"`** (unadjusted SEs, no evaluations) is there for very large trials, with advice that it is
  liberal. `"containment"` was dropped: it cannot be right in general for correlated residuals.
- **Time**: 480 plots and 16 parameters 8.5 s, 1600 plots, 8 sites and 32 parameters 49 s, 87 to 90% inside dwreml;
  later calls on the same fit are fast. A message is given when more than 30 s are expected.
- A variable of the user called `pmrow` (the name of the row term) stops with a request to rename it.

## Rule 1 review of the adapter (2026-12-24, `a3543ec..48448a8`)

Every finding was reproduced and fixed, with a test against `lmer`, a hand calculation or the known variance.

| Finding | Before | Now |
|---|---|---|
| `dispersion = s` (sigma2 given) | covariance times sigma2 twice: SE 148 for 8.5 | by hand 1e-8; z when nothing in it is estimated |
| Contrasts set on a factor | means on the wrong levels | the fit's own design (`pm_contrasts.dwreml()`) |
| `offset()` seen only by evaluating the call | means of the model without it | stops; stops too when the formula is not found |
| Relationship matrix changed after the fit | SEs doubled, no message in a balanced design | variances and log-likelihood compared, not only coefficients |
| `group =` (`grp()`) | failed with a wrong reason | columns mapped by name; stops when not found |
| A column `mv`; `poly()` with missing plots | stopped | work |
| Correlation at dwreml's bound 0.998 | 32 df for a between-subject test, mild note | caution `correlation_at_bound` |
| Advice of `pm_slopes()`, few levels | "no interaction" where there is one | the ids of `lmer` |

Weights, family and a given sigma2 are now read from the fit's data attributes, not from the call.

A second review, of these fixes (`48448a8..40c2069`), gave 11 findings, all fixed; testing them against `lmer` on random
data (`dev/dwreml-probe/random-fits.R`) found two more, the first two rows:

| Finding | Before | Now |
|---|---|---|
| Exactly one missing plot (dwreml calls its effect `mv`, not `mv_1`) | every such fit stopped | as `lmer` (3e-6) |
| A variance at dwreml's soft bound (code `b`; 0 in `lmer` in all 20 of 3,727 fits) | counted as estimated: SE up to 2.8% too large | left out, as `B` |
| What a fit stores lags one step behind its parameters | 10 of 150 good fits refused | none of 150, nor of 904 fits of six structures |
| Fits in a loop over responses (`fo <- reformulate(...)`) | all but the last stopped | work; "now another formula" when its terms differ |
| `ns()`, `poly()`, `scale()` with `subset` or rows left out | stopped | made from all rows of the data, as dwreml and R do |
| A covariate called `offset` | stopped | works |

The lag: over 3,043 fits of nine structures at most 0.0011 of a variance, 0.001 of a standard error and 0.0004 of the
log-likelihood, so the evaluation may differ from the fit by 1% of a variance and 0.01 of the log-likelihood. Against
`lmer` (281 fits with three random terms, variances often 0): SEs within 0.02%, df within 0.2%.

What cannot be seen, because the fit holds no trace of it:

- `x` shifted or rescaled after a fit with `poly(x, 2)` or `ns(x, 3)`: the columns dwreml keeps do not change; the
  results are then right in the new units.
- An `offset()` in a formula object (`dwreml(fo, ...)`) redefined after the fit with the same terms but without the
  offset: the results are those of the model without it, which is what dwreml fitted. Written in the call it is seen.
- A variance dwreml holds at its bound though the likelihood rises from there (5 of 3,727 fits; `lmer` gave 1e-8 to
  0.6% of the residual variance): it counts as 0, as dwreml reports it.

## Coverage in a multi-site trial (`dev/dwreml-probe/sim-multisite.R`)

Simulated: 4 sites of 6 x 8 (2 blocks) or 9 x 8 plots (3 blocks), 6 treatments, each site with its own AR1 x AR1 field
and residual SD (1.5 to 6), random blocks of SD 2; 581 and 566 data sets used (2.2% and 1.0% did not converge). SE
ratio = root mean estimated variance / root mean squared error of the pairs (1 is right); coverage of 95% limits,
Monte Carlo SE 0.3 to 0.6. (Run before the fixes of the second review; 35 of the data sets repeated after them: one
changed, a block variance at code `b`, and no limit moved across the true difference.)

| Blocks | Pairs of | Kenward-Roger (default): SE ratio, coverage, mean df | Satterthwaite: SE ratio, coverage | Residual df: coverage, df |
|---|---|---|---|---|
| 2 | sites | 1.042, 96.0, 5.6 | 1.036, 95.8 | **91.7**, 168 |
| 2 | treatments | 1.008, 95.2, 52 | **0.934**, 93.6 | **93.2**, 168 |
| 2 | treatments within sites | 1.032, 95.5, 15 | 1.007, 94.9 | **92.4**, 168 |
| 3 | sites | 1.036, 95.6, 9.9 | 1.030, 95.6 | 93.0, 264 |
| 3 | treatments | 1.021, 95.4, 82 | 0.972, 94.5 | 94.2, 264 |
| 3 | treatments within sites | 1.029, 95.5, 24 | 1.012, 95.0 | 93.7, 264 |

So first-order Kenward-Roger covers 95.2 to 96.0% everywhere; with residual df and unadjusted SEs 5.8 to 8.3% of the 95%
limits miss instead of 5%, most between sites.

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
  Satterthwaite (unadjusted SEs) on request; z tests with a message when no df can be computed; `"residual"` on request
  for very large trials. Other df methods give a warning and Kenward-Roger.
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
5. Coverage simulation: AR1 x AR1 and one multi-site case, both above.
6. Block checks and the Rule 1 review, then a small PR when asked.

Later, each its own plan: multivariate responses, factor analytic summary and plots (with the total genotype effects of
`rr() + diag()`), equations. (`varcomp()`, `se_ranef()`, `heritability()`, `R2_model()`: done, below.)

## varcomp() (2026-12-25, `R/varcomp-dwreml.R`)

- **What is shown.** The variances themselves (dwreml holds ratios to sigma^2 when it estimates sigma^2). Structures made
  of variances and correlations as those; `us`, `chol`, `ante`, `rr` as the variances and covariances they imply, so one
  model written in different ways has one table. The structure is read from the fit's `G.param` and `R.param`.
- **SEs** by the delta method from the covariance of the variance parameters the df already use (observed information,
  or dwreml's average information on request); limits by the rules of the other classes (`pm_vc_delta()`).

| Check (`test-dwreml-varcomp.R`, or by hand *) | Agreement |
|---|---|
| Split plot balanced, unbalanced, empty cell; `str()` intercept and slope; intercept + AR(1); `us` residual: SAS `COVTEST CL` | every printed digit or 0.1% (88 values) |
| AR1 x AR1 with nugget; `corh` and `dsum` of AR1 x AR1; `rr` + `diag`; `us` x AR1: Hessian of the REML likelihood by hand | SEs 0.2 to 0.5% |
| `us` = `chol` = `ante` of the highest order = `corgh` | 1e-3 |
| AR(1), stored run: `gls` | 1e-3 |
| 19 fits, average information: dwreml's own SEs (*) | 1e-5 (`ante`, `chol`, `rr` have other parameters there) |

- **A fault of dwreml 1.0.95** (worth reporting): `summary()$varcomp` multiplies the elements of a random `chol()` by
  sigma^2, where the Cholesky factor of the covariance matrix is sigma times them: 5.26 is shown where the variance is
  7.12 (= `us()`). Loadings of `rr()` are multiplied by sigma, rightly.
- Not covered: parameters tied by `vcm` (estimates without SEs, with a message); tests (`test = TRUE`).

## se_ranef() and heritability() (2026-12-25, `R/ranef-dwreml.R`, `R/heritability-dwreml.R`)

- **Equations.** The evaluation made for the means holds the precision of (one effect per plot, random effects, missing
  plots). With plot effects = X beta it is Henderson's equations of (beta, u) on R's own X, so no new evaluation is
  needed and the fixed part is predictmeans' (dwreml's parameterisation of X does not matter).
- **What is shown.** One row per level of the term. `rr(Site, k):Geno`: the effects by site, loadings x scores. `vm()`:
  all lines of the matrix. A variance at its bound: effects and SEs 0, as `lmer` (dwreml holds 1e-6 there). The
  predicted value of a level is the fixed part plus that term only.
- **Heritability** of related genotypes: G of the genotypes with data is the inverse of the equations' Schur complement
  without the plots (right however the matrix was given); C their prediction error covariance; the information of the
  fixed-genotype model is C^-1 - G^-1. Cullis 1 - v_BLUP/v_G, Piepho (v_G/2)/(v_G/2 + v_BLUE/2), Oakey the eigenvalues
  of I - G^-1 C, reliability 1 - C_ii/G_ii: with G = sigma_g^2 I the usual forms.
- **SEs** by the delta method on the variance parameters (numerical derivatives of each form, 2 evaluations each).

| Check (`test-dwreml-ranef.R`, or by hand *) | Agreement |
|---|---|
| `lmer`: split plot, missing plots, empty cell, covariates, random slopes; both SEs, predicted values | 1e-6 |
| SAS PROC MIXED, unbalanced split plot: Est, Std Err Pred | 2e-4 (printed digits) |
| By hand (u = G Z' P y, C = G - G Z' P Z G): `us` = `chol`, `rr` + `diag` with missing plots, `vm` with untested lines, AR1 x AR1 with missing plots, random AR(1) | 1e-6 (1e-5 with a variance at its bound) |
| dwreml's own effects and prediction error SEs, 400 random fits of 5 structures (*, `random-fits.R`) | 1e-13; 1e-5 where the fit's stored effects are one step behind its parameters |
| `lme` with AR(1), stored run | 1e-3 |
| Heritability: `lmer`, 5 designs, all forms and the SEs of the standard, family and repeatability forms | 1e-5, 1e-4 |
| The alpha design of John and Williams: Schmidt et al. (2019) | every printed digit |
| `vm()` with untested lines, AR1 x AR1 with missing plots: by hand | 1e-6, 1e-8 |
| Balanced blocks: the SEs of Cullis, Piepho and Oakey are that of the standard form | 1e-5 |
| Delta SE against 200 bootstrap samples (*) | 0.069, 0.077 |

- **Faults of dwreml 1.0.95** met on the way (worth reporting): `vm(Geno, K) + Geno` stops with "list2scsc" (use
  `ide(Geno)`); `str(~ Geno:Site + Geno:x, ~ id(5):id(30))` crashes R.
- Not covered: the total genotype effect of `rr() + diag()` (with the factor analytic summary); effects that differ
  between sites have no single heritability (stop).

## R2_model() (2026-12-25, `pm_r2_parts.dwreml()`, `R/r2-classes.R`)

- **Definition:** that of the other classes (Piepho 2023; Nakagawa with mean variances). Only the traces of Z G Z' and R
  are needed. The equations of the means hold them for any structure (`pm_dw_split()`): the plots' block is R^-1, the one
  between plots and effects R^-1 Z, and what is left for the effects is G^-1. Traces by blocks of 500 columns, never a
  plots x plots matrix kept: 0.4 s for 4800 plots and 3700 effects.
- **`units` is residual.** In ASReml-R syntax the nugget beside AR1 x AR1 residuals is a random term, one effect per plot.
  Counted as random it would be "explained" variation. It is recognised by dwreml's own factor `units`, not by "one plot
  per level", which is also true of the varieties of an unreplicated trial.
- **A limit of the definition, not of the code:** the same trend is residual in `residual = ~ ar1(Row):ar1(Col)` and
  random in `random = ~ ar1v(Row):ar1(Col)`. In a simulated field the two fits had the same log-likelihood (-134.0788)
  and the same fixed share (20%), but Total 20% and 83%. The advice `r2_correlated_residuals` says so.

| Check (`test-dwreml-r2.R`, or by hand *) | Agreement |
|---|---|
| `lmer`: split plot with missing plots, empty cell, random slopes; both methods | 1e-6 |
| `lme` with AR(1), `gls` with AR(1); `lme` with a variance per age | 1e-5; 1e-4 |
| Formulas written out: `us` = `chol`, `rr` + `diag` with missing plots, `vm` with untested lines, AR1 x AR1 + `units` | 1e-6 |
| `lmer`, 316 random fits, variances often 0 (*, `random-fits.R`) | median 3e-6, largest 5e-4 (dwreml's default stopping rule in half of them) |

## anova() and df_term() (2026-12-25, `R/anova-dwreml.R`)

- **Hypotheses** are those of every other class (`pm_anova_hyps()`, `R/anova.R`, taken out of the two loops of
  `pm_anova_wald()`), on R's own design matrix; F, SEs and df from `pm_inference()`, as for the means. One layout for
  the three types: F, Df, Df.res, Pr(>F); dwreml has no sums of squares to match.
- **dwreml's `Wald()`** (options `typeI`, `typeII`) has no denominator df. Its statistics are our Df x F with
  `"KR-average"` (unadjusted covariance): sequential = type I with `type1_basis = "fitted"`, conditional = type II.
- Two fits: a stop that names `dwreml::lrt()`.
- **Found on the way, also in `lmer` fits:** `type1_basis = "fitted"` with Satterthwaite df. The rows were scaled so that
  L V L' = I; its eigenvectors, which that rule needs, were then those of the rounding error, and the df with them (a
  factor of 1.7 in one example). The rows now have a unit diagonal, as those of the "design" basis; F does not change.

| Check (`test-dwreml-anova.R`) | Agreement |
|---|---|
| `lmer`: types I (both bases), II, III x Kenward-Roger, Satterthwaite, KR-average; missing plots, empty cell, aliased covariate, no intercept | F 2e-7, df 2e-6 |
| dwreml's own Wald statistics, sequential and conditional | 1e-6 |
| `gls` with AR(1), missing values (`pm_joint()`), stored run | 1e-3 |
| `df_term()`: `lmer`, means and contrasts, three df methods | 1e-6 |
| `lmer`, 88 random fits, variances often 0, dwreml's default stopping rule in half of them (`random-fits.R`, by hand) | F and df: median 2e-5, largest 7e-4 |

## pm_check(), residplot(), residvariogram() (2026-12-25, `R/diag-dwreml.R`)

- **Residual** = error of the plot: the residual term plus a random `units` term (the nugget). The fitted values leave
  both out, as dwreml's `residuals(spatial = "plot")`, which misses `at(Site, 1):units`.
- **Normalized**, the convention of `gls` and `lme`: L^-1 e with V_e = L L' in the order of the data, which dwreml asks to
  be the order of the field. The plots' block of the equations is R^-1 = M'M; with a nugget D, V_e = M^-1 (I + M D M')
  M^-T. Both factors are sparse Cholesky factors without reordering: 4800 plots with a nugget and 100 missing plots 4 s
  (the fit 63 s), no plots x plots matrix.
- **Random effects**: a Q-Q plot per term, divided by their SD when the variances differ; tests of normality only among
  effects that are independent with one variance (the genotypes at one site), Holm over the sites.
- **`residvariogram()`** without an envelope: it needs refits to simulated responses (as for `semireg()`).
- **Found on the way:** `pm_check()` stopped for any class when a factor had many numeric levels (25 varieties called 1 to
  25: `poly()` of degree 24), and for more than 5000 random effects (`shapiro.test()`).

| Check (`test-dwreml-diag.R`, or by hand *) | Agreement |
|---|---|
| `lmer`: residuals, fitted values, random effects, every row of `pm_check()` | 5e-8 |
| `gls` and `lme` with AR(1), missing values | 5e-8, 4e-7; stored run 1e-3 |
| AR1 x AR1 + `units`, missing plots; two sites with a nugget at one: dense matrices | 1e-12 |
| dwreml's own plot residuals and effects | 1e-6 |
| `lmer`, the 88 random fits (*); dwreml's stored residuals, 35 random fits of 6 structures (*) | 2e-4 SD; 3e-14 |

## pm_fa(): factor analytic summary (2026-12-25, `R/fa-dwreml.R`, `R/autoplot-fa.R`)

- **Model**: g_ij = sum_r l_ir f_jr + d_ij, `rr(Site, k):Geno` with the specific variances of `diag(Site):Geno`,
  `Site:Geno` or `at(Site):Geno`, found by their factors and relationship; other terms of the genotypes are left out and
  named (advice `fa_other_terms`).
- **Rotation**: principal axes (singular value decomposition of the loadings), the sum of each column of loadings
  positive. Percentages, OP and RMSD as Smith and Cullis (2018); overall percentages are ratios of sums over the sites.
- **SEs** (`pm_dw_mse()`): OP and the effects by site are L(theta) b, b the solution of the mixed model equations M b
  = r. With the parameters theta known their prediction-error variance is v = L M^-1 L' sigma^2. The estimated
  parameters add g = d W d', d = dt/dtheta = (dL) b + L M^-1 (dr - dM b), W the inverse observed information (Kackar
  and Harville 1984), and v at the estimates is too small by about g on average, so SE^2 = v + 2 g (Prasad and Rao
  1990): the first-order Kenward-Roger rule used for the means. df: Satterthwaite, 2 SE^4/Var(v), at least 1; t
  limits.
- **Derivatives**: dM and dr from central differences of the fit's own equations (2 evaluations per parameter), those of
  the loadings' rotation included in dL. 6 sites x 30 genotypes: 1 to 2 s; 10 sites x 300 genotypes, 30 parameters: 52 s
  once per fit (a message says so), then 3.5 s. `vcov_adjust = FALSE`: 1.6 s, the parameters taken as known.
- **Coverage of 95% limits** (`dev/dwreml-probe/sim-fa.R`, 241 trials; MC SE 0.3 to 1.3): below, with the parameters
  taken as known in brackets. Tried on the same designs and not better (scratch runs): v + g (OP covered 1% less), v +
  2 g with normal limits (90 to 95%), the second-order correction with the curvature of v (within 1% of v + 2 g,
  dearer).

| Design (sites x genotypes x replicates) | Effects by site | OP |
|---|---|---|
| 6 x 30 x 2 | 95.0 (90.6) | 94.6 (91.2) |
| 12 x 60 x 2 | 95.3 (92.2) | 94.7 (93.2) |
| 5 x 15 x 2 | 95.4 (88.4) | 95.3 (92.5) |
| 8 x 40 x 1, no specific variances | 95.7 (86.3) | 93.9 (90.9) |
| 6 x 30 x 2, two factors | 95.0 (91.5) | 94.6 (84.9) |

- **When it cannot** (parameters tied by `vcm`): the SEs with the parameters as known, said in the advice
  (`blup_se_unadjusted`) and the print. Variances at 0 are taken as known, as in the Kenward-Roger df.
- **dwreml 1.0.95** stops ("average information matrix is singular") for two or more factors with the default residual;
  `residual = ~ idv(units)` fits. In the help.
- The reference code sent by the maintainer (biplot, variance explained, OP against RMSD) set the three plots; `type =`
  picks one, so no package for combining plots is needed.

| Check (`test-dwreml-fa.R`, or by hand *) | Agreement |
|---|---|
| Dense G, V and P by hand: loadings, percentages, OP, RMSD, scores, effects by site and their SEs; missing plots, genotypes absent at a site, relationship matrix, one specific variance | 1e-6; stored run 1e-5 |
| SEs and df that allow for the parameters: REML likelihood, its Hessian and the derivatives of dense matrices by numDeriv; one factor with sigma^2 estimated, two factors with missing plots (stored run) | SEs 1e-3, df 5e-3 |
| Rows of `se_ranef()` (the effects), `varcomp()` (covariance), `predictmeans()` (site means), `vcov_adjust = FALSE` | 1e-8 |
| 288 random fits with 1 to 3 factors, 6 to 8 sites, 15 missing plots (*): 277 converged; effects and SEs against the joint covariance of `se_ranef()` | 1e-14 |
| `agridat::besag.met`, two factors: 62.5% and 11.4%, as another AI's code from the same model | as printed |

## pm_equation() (2026-12-25, `R/equation-dwreml.R`)

A term is written as the direct product of one covariance matrix per factor, read from `G.param` / `R.param` (every factor,
also `id()` and `vm()`), never from parameter names. Independent effects keep the scalar form of the other classes
(`u_jk ~ N(0, sigma^2_j)`, one variance per level for `diag()` and `at()`); anything else is written with the vector of
the effects or errors, and one sentence per matrix. `str(~ id + id:x, ~ us(2):id(n))` is lmer's `(x | id)`. Sections of
`dsum()` get the index s; sections of different models a line each. The numbers are those of `varcomp()`; nothing is
evaluated again. No words yet, so a stop: `pol`, `lin`, `own`, `mvar1`, `mbf`, `hm`, `pvm`, `grp`.

| Check | Agreement |
|---|---|
| Oats (blocks and plots), Orthodont with random slopes against `lmer()`: symbols, regression, by level | identical text |
| the same: coefficients, SEs, df, p-values; variances and correlations | 1e-4; 1e-3 |
| 10 structures (AR1 x AR1 with nugget, AR1 x AR1 per site, us, corh, corgh x vm, rr + diag, ar1h, us of errors): value of the fitted equation = X b | 1e-10 |
| the same: variances and correlations = `varcomp()`, none left out | 1e-8 |

## se_ranef(vcov_adjust = TRUE) (2026-12-25, `pm_dw_ranef_se()`, `R/ranef-dwreml.R`)

The rule of `pm_fa()` (`pm_dw_mse()`) for every row of `se_ranef()` and its predicted values: prediction-error variance
plus 2 x the variance the estimated parameters add, t limits with Satterthwaite df. Loadings of `rr()` are parameters
too: the weights move with the fit. Since the same day (the maintainer: "Make it the default") it is the default, for
REML fits of `lmer`, `lme` and gaussian `semireg()` too (`R/ranef-mse.R`, `dev/sim-ranef/results.md`).

| Check | Agreement |
|---|---|
| Balanced one-way design in closed form (Prasad-Rao): SEs; df | 1e-5; 1e-4 |
| Orthodont, random intercepts and slopes, and AR(1) errors with predicted values: dense matrices, REML Hessian and derivatives by numDeriv | SEs 1e-3, df 1e-2 |
| `rr(Site, 1):Geno` alone against `pm_fa()` | 1e-8 |
| Coverage of 95% limits, balanced one-way, 4 to 40 groups (9 designs x 40,000 trials, `sim-ranef.R`) | 95.0 to 98.5% (known parameters: 87.1 to 94.0%) |
| Coverage in a trial of 30 plots, 10 genotypes, AR(1) x AR(1) errors, 449 dwreml fits | 95.2% (known: 91.0%) |

## Risks

- dwreml is young: names and behaviour may change. The check after the evaluation turns that into a stop, not a wrong
  number; the tested version is named in the help.
- A crash inside dwreml ends the R session and cannot be caught. 1200 calls without one is evidence, not proof; the
  binary tried was built for R 4.5.2 and run on 4.6.2.
- To report to dwreml's maintainer (email drafted 2026-12-25 for the maintainer of predictmeans to send; an example of
  each in `dev/dwreml-probe/report-examples.R`): crashes (`CinvFull`; `AIC()` of a model with one random term, 5 of 5
  tries; `str()` with a covariate); ignored weights, offset and family; `vcov()` with 0 for what `Cinv` does not hold;
  stopping below the likelihood of a smaller model; small points. predictmeans avoids or checks for all of these it
  meets, and never calls `AIC()` on a dwreml fit.
- Large trials: each parameter needs 4 evaluations (about 0.35 s for two of them and 0.12 s for the others at 1188
  plots). Above a size found in step 3, a message says why it is slow and that Satterthwaite is faster.
- The row term must stay out of the user's sight and clear of a user's column of the same name (a plain name made
  unique: one starting with a dot breaks dwreml's parser).
- Real ASReml-R fits (class `asreml`) are not in the plan: no licence here, so nothing could be checked.

## Questions for an outside check

- Check: in the balanced one-way random model, is the variance added to the BLUP of group i by the estimated variances
  (ybar_i - ybar)^2 (1 - B)^2 (2/(a - 1) + 2/(a (n - 1))), with B = 1 - MSE/MSA?
- Check: in `residual = ~ ar1(Row):ar1(Col)`, is the covariance of two plots sigma^2 rho_Row^|r - r'| rho_Col^|c - c'|, and
  is `Sigma_Row (x) Sigma_Col` the right order when columns change fastest within rows?
- Check: is sigma2 times the fixed block of the inverse coefficient matrix of the mixed model equations the covariance
  of the fixed effects for any G and R structure, reduced rank included?
- Check: is the inverse of the average information a valid covariance of the REML variance parameters for Satterthwaite
  df, as the observed information is?
- Check: with an extra independent random term of known variance g for every row, is its block of C (other random
  effects absorbed) minus I/g equal to the inverse of the covariance matrix of the data?
- Check: is first-order Kenward-Roger (without the second derivatives of Sigma) free of the parameterisation of an AR1
  covariance, and SAS's `DDFM=KR` not?
- Check: in a trial of 6 farms, 2 per region, are the df for region means about 3 and not the residual df?
- Check: is it right to leave a variance parameter estimated at its bound out of the Satterthwaite df?
- Check: with G = sigma^2 L L', is the Cholesky factor of G equal to sigma L (and not sigma^2 L)?
- Check: is C^-1 - G^-1 (C the prediction error covariance of the genotype effects, G their covariance) the information
  on the genotypes in the model with genotypes fixed, the variance parameters being the same?
- Check: for genotypes related by G, is 1 - v_BLUP/v_G, with v_G the mean variance of a difference under G, the natural
  extension of Cullis's heritability 1 - v_BLUP/(2 sigma_g^2)?
- Check: in a spatial model with AR1 x AR1 residuals and a random `units` term, is the variance of `units` error of the
  plots, so that an R2 should not count it as explained?
- Check: is the joint Satterthwaite df of a hypothesis L b = 0 (Fai and Cornelius) changed when L is replaced by A L with
  A square and nonsingular, while the F value and the Kenward-Roger df are not?
- Check: in a factor analytic mixed model, are prediction-error variances from the mixed model equations at the REML
  estimates too small, because the loadings and specific variances are estimated, and does the Kackar-Harville term
  (doubled, Prasad and Rao) correct them to first order?
- Check: when a prediction is L(theta) b(theta) with the weights L (loadings, their rotation) also depending on the
  estimated parameters, must the derivative in the Kackar-Harville term include that of L?
