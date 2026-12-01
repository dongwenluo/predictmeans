# More model classes, part 2: class code behind generics, a fallback through emmeans and marginaleffects, native mmrm and betareg (design note, 2026-11-30)

Follows `dev/review-classes.md` (ordinal and categorical models, done) and plan Parts A and B. It is 2.1 work, after the
maintainer's CRAN decision on 2.0.0.

## 1. State

predictmeans handles 18 model classes:
- `lm`, `aov`, `aov` with `Error()`, `glm`;
- `gls`, `lme`;
- `lmer`, `glmer`, `glmmTMB` (with zero inflation and covariance structures);
- `gam`, `semireg()`, `semireg_tmb()`;
- `polr`, `clm`, `clmm`, `vglm` (parallel, non-parallel and multinomial), `multinom`.

`test-model-classes.R` runs 15 functions on 13 of them; each works or refuses with a message (4 refusals). The others are
checked against emmeans, SAS and Genstat.

Adding a class is still costly. The code has 323 `inherits()` branches outside the adapter generics (`R/adapter.R`:
`pm_coef`, `pm_vcov`, `pm_basis`, ...). The largest counts are in:
- `R/inference.R` 19, `R/residplot.R` 18, `R/varcomp.R` 17, `R/anova.R` 16, `R/vc-test.R` 15;
- `R/R2_glmm.R` 14, `R/permmodels.R` 13, `R/pm_check.R` 12.

A new class gets means and pairs from the adapter, but df rules, refits (permutation, bootstrap), diagnostics, R2 and
`varcomp()` each need branches in several files.

## 2. Proposal

### Step A: class code behind internal generics (no change in output)

State found on starting (2026-11-30):
- A1 is done: `pm_model_parm()` already reads coefficients and covariance through `pm_coef()`/`pm_vcov()`.
- A4 is done: `pm_df_rule()` is a generic with methods per class; `pm_df_method()` keeps only the rules shared by all
  classes.

The functions that still dispatch through `inherits()` ladders, three or more branches each:

| Function | Branches |
|---|---|
| `pm_varcomp_fit` | 12 |
| `pm_r2_piepho` | 9 |
| `permmodels` | 8 |
| `pm_resid_data` | 7 |
| `pm_model_info`, `pm_setup`, `pm_check` | 6 each |
| `pm_inference`, `bootmodels`, `pm_coef_table` | 5 each |

Done:
- A-a: `pm_varcomp_fit()`'s class ladder is the internal generic `pm_vc_by_class()`. Snapshots diag and semireg are
  identical at tolerance 0.
- A-b: `pm_r2_piepho()`'s class branches are the internal generic `pm_r2_mixed_parts()` (merMod, glmmTMB).
- A-c: `permmodels()`'s class rules are `pm_perm_statistic()` and `pm_perm_check()` (by scheme).
- A-d: `pm_resid_data()` is a generic (class responses refused, aovlist by strata), with `pm_resid_kind()` for the
  residual type.
- A-e: `pm_coef_table()` and the bootstrap parts of the variance tests (`pm_vc_boot_parts_fit()`) are generics.
- A7: the map of the internal generics that hold class code is in the header of `R/adapter.R`, and `?pm_coef`
  points to it. `inherits()` calls are down from 323 to 290 (these include checks on error objects); the remaining
  ladders are small: `pm_model_info`, `pm_setup` (ordinal option checks), `pm_check`, 3-6 each. The made-up class
  test of `test-model-classes.R` and the example in `?pm_coef` already cover the contract. The generics stay
  internal (`@exportS3Method NULL`): exporting them waits until Step B shows which ones a fallback class needs.

Step A ends here. A2 (one unwrapping helper) is not needed: `pm_fit()` already unwraps semireg fits for the front
ends.

Planned steps:
Each step is shown unchanged by the five snapshots at tolerance 0, `dev/benchmarks.R` and the related tests:
1. `mymodelparm()` folded into `pm_coef()`/`pm_vcov()`/`pm_residual_df()`.
2. One unwrapping helper for semireg fits (`$semer`) and the aovlist carrier.
3. Pure dispatch to S3: `pm_ranef_cov()`, `pm_r2_parts()`.
4. df rules: `pm_df_rule()` (methods per class). `pm_inference()` stays the one place that decides.
5. Refits: `pm_refit_y(model, y)` for permutation and bootstrap (`R/boot-parts.R`, `R/perm-*.R`, `R/vc-test.R`).
6. Diagnostics: `pm_resid_parts()` for `residplot()`, `CookD()`, `pm_check()`.
7. Count the branches again (target under about 100, mostly in methods). Document the adapter contract in `?pm_coef`:
   - required methods, and the optional ones that enable permutation, bootstrap, diagnostics and R2;
   - what stops with a message when a method is missing.

### Step B: a fallback for classes predictmeans does not know

Done (2026-11-30), `R/foreign.R`:
- `pm_means_model()` passes every model through `pm_foreign()`. The source is chosen once by `pm_fb_source()`:
  1. native: `pm_native_classes`, or a class with the user's own `pm_*` methods;
  2. emmeans: an `emm_basis` method, found as emmeans finds it (`getAnywhere()`: emmeans keeps methods for other
     packages' classes unregistered until attached, and mmrm keeps its own);
  3. default: `coef()` and `vcov()` agree in size (unchanged);
  4. marginaleffects.
- The wrapped model keeps its class with "pm_foreign" appended, so the adapter methods are found first and every
  other method of the class still works.
- Level 2 calls `emm_basis()` on predictmeans' own grid rows (the fit's factor levels), not `ref_grid()`. So grid,
  weights and empty cells stay predictmeans', and the df come per row (`pm_df()`).
- betareg uses `mode = "link"`: its default is a response-scale pseudo basis. A pseudo basis (columns or
  coefficients that change with the grid) or a Bayesian fit stops.
- Level 3: the Jacobian of link predictions, accepted only when exactly linear (second differences and X b checked
  on each grid), so it is exact to rounding (1e-13 against level 2), not a delta-method approximation.
- df: as for any unknown class (`df.residual()`, else z). Offsets refused.
- Results:
  - equal to emmeans to 1e-6 for betareg (link and response), rq, survreg, coxph ("hazard"), and mmrm (with
    Satterthwaite df per mean and pair; before it ran with z);
  - permutation, bootstrap, `varcomp()` and the others still list their classes and stop.

Design as planned:
One internal generic, `pm_foreign_basis(model, grid)`, used only when there is no native `pm_coef()` method. It has two
levels, chosen in one place.
- **Level 2, emmeans** (`emmeans::emm_basis()`): exact linear means and SEDs; emmeans' df where it has them (about 50
  classes).
- **Level 3, marginaleffects** (insight's `get_coef`/`set_coef`/`get_vcov` and `predict()`):
  - means are predictions on the reference grid; SEs by the numerical delta method;
  - df normal unless the class gives residual df;
  - about 100 classes, and non-linear means (response scale) too.

What predictmeans adds on top: tables, pairs, adjustments, letters, comparison intervals, plots, advice.

Rule no. 1:
- **Labelled:** `settings$source` = "emmeans" or "marginaleffects", and one advice line `foreign_basis`, e.g. "means and
  SEs from marginaleffects (numerical delta method, df normal): no Kenward-Roger".
- **Accurate:** for linear models level 3 is checked against level 2 and native to 1e-6, the accuracy of the numerical
  derivatives (stated, not hidden).
- **Robust:** a class with neither level stops: "class X is not handled; install emmeans or marginaleffects, or write
  pm_coef/pm_vcov/pm_basis methods (?pm_coef)".
- **No silent substitution:** level 2 or 3 never replaces native inference for a native class.
- **Not available through the fallback:** permutation, bootstrap and diagnostics, unless the class has the optional
  methods. They stop with that message.
- **Dependencies:** both packages stay in Suggests.

### Step C: native classes where the inference is better or the audience needs it

Done (2026-11-30), `R/adapter-mmrm-betareg.R`:
- **mmrm**: `pm_coef`, `pm_vcov`, `pm_contrasts`, `pm_df` methods; df from the fit (`df_1d()` per row, `df_md()` for
  joint tests with its F statistic: scaled for Kenward-Roger, through `attr(pm_df(joint = TRUE), "stat")` in
  `pm_inference()`). Another `df_method` warns (a refit is needed). The label names the df method and mmrm's `vcov`.
  - Checked against SAS PROC MIXED runs already in `dev/sas/`:
    - Satterthwaite equals `DDFM=SATTERTHWAITE` in every printed value (unstructured 77/77; AR(1) with 5 missing
      118/118: means, SEs, df, differences, Type 3 F);
    - `vcov = "Kenward-Roger-Linear"` equals `DDFM=KR` (unstructured, linear in its parameters) and
      `KR(FIRSTORDER)` (AR(1)), predictmeans' own Kenward-Roger rule.
  - mmrm's default `vcov = "Kenward-Roger"` differs from SAS even for the unstructured covariance (mean SE 0.678
    against 0.690 = unadjusted); it depends on mmrm's parametrisation. predictmeans keeps the user's fit and gives
    advice `mmrm_kr_parametrisation`.
- **betareg**: the mean model (`coef(model = "mean")`), its link, z tests (`pm_df_rule.betareg()`); with a precision
  model too, equal to emmeans `mode = "link"` on both scales.
- **glm.nb**: works through `glm` (z tests), equal to emmeans; a test, no code.
- **asreml**: not done; needs reference outputs from the maintainer (no licence here).

**C2 (planned 2026-11-30, the maintainer: survival analysis matters to the users): native `coxph` and `survreg`.**
Today both go through emmeans' basis (Step B), checked against emmeans only. Native adapters would:
- read the coefficients and covariance from the fit (coxph: robust/cluster covariance when the fit has one;
  survreg: without the log(scale) row), with z tests, and handle strata (coxph) and the distribution (survreg);
- say what the numbers are: coxph has no intercept, so its means are log relative hazards against a stated
  baseline, and pairs are log hazard ratios (back-transformed: hazard ratios); survreg means are on the log-time
  scale (back-transformed: the time scale of the distribution, not mean survival);
- be checked against SAS PROC PHREG (Efron and Breslow ties, strata) and PROC LIFEREG (Weibull, log-normal,
  exponential): LS-means, differences, SEs, limits and hazard ratios. Program `dev/sas/survival.sas` (data
  `dev/sas/lung.txt`, the survival package's lung data, complete cases), to be run by the maintainer.
Clustered survival data (added after background notes from the maintainer, 2026-11-30; claims to be tested, not
taken as given): four treatments that answer different questions, and the output must say which one a fit uses:
`coxph(cluster = )` robust SEs (marginal effects), `strata()` (own baseline per cluster), `frailty()` shared frailty
(penalized likelihood; SAS PHREG `RANDOM`), `coxme` Gaussian random effects (Laplace; no SAS equivalent: check against
coxme's own output and emmeans). Hazard ratios of frailty models are conditional on the cluster effect (label as
for GLMMs). Piecewise-exponential survival (Poisson glmer/glmmTMB with a log-exposure offset) is already native:
an article example, no code.
SAS run (2026-11-30, `dev/sas/survival-results-2026-11-30.pdf`): PHREG prints no LS-means (no intercept), only
their differences and hazard ratios; predictmeans' Cox means are log hazards relative to the data's average linear
predictor (design centred at its column means, so the same for any coding of the factors; first written against
"covariates at 0, first levels", which changed with the coding: Rule no. 1 review) and only their differences are
compared with SAS. Native adapters
(`R/adapter-survival.R`): equal to every printed digit for PHREG Efron, Breslow, strata, robust (sandwich) SEs, LIFEREG
Weibull, log-normal and exponential (means and differences, z tests: before, the emmeans route gave t with 221 df);
gamma and log-normal frailty equal SAS at SAS's frailty variance (the variances themselves differ by engine: R
0.0116 / 0.0243, SAS 0.0123 / 0.0264); coxme equal to its own fixed effects (no SAS equivalent).

**Plots for survival models (the maintainer, 2026-11-30)**, done 2026-11-30 (see the dev log); survmeans() gives curves
at a stated covariate pattern, not averaged over other factors (no exact limits for an average of curves):
- P1 `autoplot(type = "pairs")`, for every class: a forest plot of the pairwise differences with their limits; on the
  response scale the ratios (hazard ratios, time ratios, odds ratios) on a log axis with a line at 1.
- P2 adjusted survival curves: a new `survmeans(model, modelterm, times)` giving S(t) for each level of the term,
  averaged over the other factors as `predictmeans()` averages (direct adjustment), with pointwise limits (and the
  median survival time with its limits); coxph through `survfit(model, newdata = )`, survreg analytically with the
  delta method; drawn by `autoplot.pm_curves()` (time on the x axis, a step curve for Cox). Check: survfit() and
  `predict(survreg, type = "quantile")`; SAS PHREG BASELINE / LIFEREG output on request.
- P3 diagnostics: `residplot()` for coxph/survreg (martingale or deviance residuals against the linear predictor) and
  the proportional-hazards check (`cox.zph()` scaled Schoenfeld residuals against time, one panel per term);
  `pm_check()` reports the PH test.
- P4 the article: a survival section with these plots.

Rule no. 1 review of C2 (2026-11-30): 14 findings, all fixed (dev log): coding-invariant Cox means; terms without a
mean (`tt()`, `pspline()`, `ridge()`, strata interactions, non-sparse frailty) stop by name; stratified Cox curves per
stratum, NA past follow-up; stratified survreg refused where a single scale is needed; labels, ratio columns and
advice wording; `na.exclude`, weights and frailty in the diagnostics; the pairs plot with `atvar`; a regression in
`pm_recover_data()` (lost `poly()` predvars for other classes).

`pm_foreign(m, source)` forced on a native class puts "pm_foreign" first, so the fallback can still be checked
against the native code (`test-foreign.R`).

Planned:
1. **`mmrm`** (repeated measures; Kenward-Roger and Satterthwaite built in): predictmeans takes mmrm's own df and
   covariance. Reference: the SAS PROC MIXED runs in `dev/sas/` (UN, AR(1), CS) and emmeans.
2. **`betareg`** (proportions): the mean and precision models; the response-scale layer for means on (0, 1). Reference:
   emmeans and marginaleffects.
3. **`glm.nb`**: probably works through `glm`; a test confirms it, no new code expected.
4. **`asreml`**, if the maintainer wants it: the main tool of plant and tree breeding. It can only be checked against
   reference outputs the maintainer supplies (no licence here).

Bayesian fits (`brms`, `rstanarm`) are not proposed: their means come from posterior draws, a different inference. They
would need their own note.

### Step D: one conformance matrix
`test-model-classes.R` is driven by a list of classes. Every class, native or fallback, runs the same functions and
gets its expected refusals. emmeans and marginaleffects are outside references where they support the class (equal
means and SEs to 1e-6 for linear models, the 2% mixed-model rule otherwise).

Done 2026-12-01: 27 classes x 15 functions (`tests/testthat/helper-conformance.R`), emmeans references for 21
classes; the matrix found three faults, fixed (vglm slopes without VGAM attached, coxme curves, the permmodels
refusal message). The table is in the other-classes article.

## 3. Order and cost

| Step | What | Size | Prerequisite |
|---|---|---|---|
| A1-A7 | class code behind generics | large, no change in output | snapshots |
| B | fallback, levels 2 and 3 | medium | A (the adapter contract) |
| D | conformance matrix | small | B |
| C1, C2 | mmrm, betareg | small each after A | packages installed (CRAN is blocked here now) |
| C4 | asreml | depends on reference outputs | the maintainer's runs |

Each block ends with the Rule no. 1 review, R CMD check, the pkgdown index check and one PR, as before.

## Questions for an outside check

1. Check: does `emmeans::emm_basis()` give a linear basis (X, b, V, df) that reproduces `emmeans()` means and SEs exactly
   for every class emmeans supports?
2. Check: are marginaleffects' delta-method SEs for linear predictions equal to the exact ones up to the error of its
   numerical derivatives (about 1e-7 relative with the default step)?
3. Check: does marginaleffects use normal (z) inference by default for mixed models such as `lmer`, unless `df` is set?
4. Check: does `mmrm` provide Kenward-Roger and Satterthwaite df for linear contrasts through its own interface (e.g.
   `mmrm::df_1d()`)?
5. Check: can a class be supported by emmeans and marginaleffects with different df for the same contrast, so that the
   level chosen changes a p-value?
