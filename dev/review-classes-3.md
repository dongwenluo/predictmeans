# Every class against every function, third pass (2027-01-01)

Question of the maintainer: which functions do not work for a class predictmeans handles, why, and what to do.
Method: real fits of 73 kinds (the conformance classes and less common ones) against 32 functions, then 37 more fits of
glmmTMB and mgcv families and covariance structures. Each cell: works, stops with a message, or fails with an R error;
means, SEs and df next to emmeans where it takes the class. Not run: `dwreml` (not installed), `brms` (stored fits only),
`sommer` beyond the means (the rest stops by its own rule, `pm_means_only`),
the glmmTMB family `bell` (needs gsl).

**All faults of part A are fixed (2027-01-01), with tests (`tests/testthat/test-classes-3.R`)**, and the two more
found on the way (A12, A13). Part B waits for the maintainer.

Means, pairs and SEs of the main classes agree with emmeans; differences are decisions already made (KR, inner-outer df,
smoothing-parameter correction).

## A. Faults (wrong number, or an R error instead of a message)

| # | fit | what happens | why | fix |
|---|---|---|---|---|
| A1 | glmmTMB `betabinomial`, `ordbeta` | `R2_model()` about 0 (0.003 where the binomial fit gives 0.18), no word | `pm_working_tmb()` does not know the family; the fallback uses `sigma()^2` as the residual variance | working variance of each family; stop for a family without one |
| A2 | `MASS::glmmPQL` | df 3123 (the same working model as `lme`: 88); SEs 4% below glmmPQL's own; SE of the residual variance 0.023, not 0.140; `CookD()`, `permmodels()`, `bootmodels()` fail | taken as an `lme` fit of the counts, which its call names; it is one of a working response on the link scale | use the working `lme` fit for df and `varcomp()`; clear stop for the refitting functions |
| A3 | `MASS::rlm` | `permmodels()` prints the p-values of least squares beside the robust t values; `R2_model()` has no robust definition; `CookD()`, `bootmodels()`, `varcomp()`, `pm_check()` fail | inherits `lm` | stop, as for other robust fits; `pm_check()` to work |
| A4 | glmmTMB `ordinal()` | every SE is NA and the advice blames the Hessian; emmeans and `clmm` give 0.51 | the intercept is fixed at 0, so its row of `vcov()` is NA | a fixed coefficient has variance 0; class probabilities as for `clmm` |
| A5 | `gamm()$gam`, `gamm4()$gam` | `varcomp()` lists the smooth only, without the blocks and the residual; `R2_model()`, `pm_equation()`, `permmodels()` fail | the `gam` part does not hold the random effects | stop and name `$lme` / `$mer`, or `semireg()` |
| A6 | `gam`, `bam`, `rq`, `MixMod` | `pm_check()`: "Type III test not available ... no estimable effect", though `pm_joint()` tests the term | `pm_anova()` does not take the class | use `pm_joint()` there |
| A7 | `hurdle`, `zeroinfl`, `MixMod`, count `geeglm` | `pm_check()` flags non-normal residuals of counts | Pearson residuals tested for normality | quantile residuals, or no normality test |
| A8 | `gee::gee` | `pm_slopes()`, `pm_data()` fail (also before this branch) | no row count in `pm_fit_rows()` | handle the missing model frame |
| A9 | gam `nb()`, glmmTMB `nbinom12` | `residplot()`, `pm_check()` fail | theta not read; the package's Pearson residuals fail | read theta; quantile residuals |
| A10 | glmmTMB beta, tweedie, lognormal, genpois, compois, t, skewnormal, nbinom12 | `R2_model()`: "argument phi is missing" | the fallback of A1 is evaluated first | with A1; beta has its working variance already |
| A11 | glmmTMB `toep()`, `rr()`, `homdiag()` | `permmodels()`: "could not find function toep" | the working fit is made by `lmer()` | message naming the structure |
| A12 | `ordinal::clmm`, `cloglog` / `loglog`, one random term | class probabilities of the wrong link (off by up to 0.26) | ordinal 2026.7.26 fits the other link (checked with simulated data, `clm()`, `polr()`, glmmTMB and the fit's own fitted values; right with two random terms) | the link that gives the fitted values: `pm_clmm_link()`; advice `clmm_link_swapped` |
| A13 | glmmTMB with `ziformula` or `dispformula` | `R2_model()` 0 or NA; quantile residuals without the extra zeros, or NA | `sigma()` is not one number there; `fitted()` includes the zeros | `pm_tmb_moments()` by row; the zeros added to the distribution |

What was done, where it differs from the plan above:

- A2: `pm_pql_working()` (`R/adapter-pql.R`) turns the fit into its working `lme` fit at the entry of every front end.
  The df are inner-outer, as for every GLMM (82, those of `summary(fit)`), not Satterthwaite. Equal to
  `summary(fit)` to 1e-6.
- A4: `pm_tmb_ord_parts()` (`R/ordinal-engines.R`); equal to `clmm()` and `clm()` to 1e-3 (the optimisers). Functions
  that need residuals or refits stop.
- A6: not `pm_joint(fit, "A:B")`, which tests that all cell means are equal, but the interaction contrasts
  (`pm_check_interaction()`); equal to the Type III test of the same `lm()` to 1e-8 for a `gam` without smooths.
- A7: no test of normality; quantile residuals for glmmTMB `nbinom1`, `nbinom12`, zero inflation and dispersion models.

- After the Rule 1 review (15 findings, next section) A6 is the Type III hypothesis itself (`pm_check_interaction()`).

## Review (2027-01-01, `c87192a2..e7439f5`): 15 findings, all fixed

Numbers refer to the order of the reviewer. Wrong numbers without a word:

1. `clmm()` with `offset()` or `model = FALSE` kept the link named: the offset is in the model frame only. Found now,
   from the data of the call with `model = FALSE`; when it cannot be checked the advice says so. `bootmodels()` now
   stops for every clmm fit with an offset (it looked in the wrong place).
2. `glmer()` with a dispersion (older, also in 2.0.2): lme4's working weights hold 1/sigma^2 and its random effects
   are not scaled by sigma, so `R2_model()` counted sigma^2 twice; `cs()`/`ar1()` variances likewise (found on the
   way).
3. glmmTMB `dispformula` with random effects, an offset or one covariate without intercept: one variance for all rows.
4. `residplot()` of glmmPQL fits: counts against log-scale means in one panel.
6, 7. Interactions with covariates in `pm_check()`: depended on the reference level, or tested another hypothesis than
   lm.

Less: 5 extreme counts no longer flagged (`pm_resid_tail()`, `dev/sim-classes-3/outlier-flag.R`); 8, 14 "no test" with a
false reason; 9, 10 `log(x)`, `cbind()` and offsets in glmmPQL fits; 11 `df_method = "residual"` of glmmPQL; 12 gam
`negbin()`, `ocat`, `twlss`, `quasi()`, and rows counted twice for gam fits of several linear predictors; 13 rows of
`gee::gee()` fits with missing values; 15 an empty Cook's distance panel for rlm.

## B. Stops with a clear message; worth building, in this order

1. All terms in one call: `pm_joint(fit)` without a term, for every class (glmmTMB, betareg, `coxme`, `geeglm`, ... have
   no one-fit `anova()`).
2. `varcomp()` and `se_ranef()` for `clmm` and `coxme`; `varcomp()` and `residplot()` for sommer.
3. `residplot()` and `pm_check()` for class responses (`polr`, `clm`, `clmm`, `vglm`): randomized quantile residuals.
4. `bootmodels()` and `CookD()` for `polr`, `clm`, `betareg`, `survreg`; `CookD()` for `coxph`.
5. `heritability()` for `lme` and gaussian glmmTMB; `df_term()` for `lme` and `gls`.
6. `pm_equation()` for `glm.nb`, `glmer.nb`, `svyglm`, `geeglm` and more families.
7. Adapters: `robustlmm::rlmer` (emmeans takes it, predictmeans does not), `pscl` hurdle and zero-inflated fits.

## C. Right to refuse

`permmodels()` of GEE and survey fits (permuted rows ignore clusters and design), `R2_model()` of GEE fits, resampling of
`aov` with `Error()` (use `lmer`), p-values of Bayesian fits, `rms` fits.

## Why the tests missed A

`test-model-classes.R` asks that a cell runs or stops with a message, not that its number is right, and has 29 classes;
families and classes that inherit from `lm` or `lme` are not in it. `test-classes-3.R` compares each fit of A with the same
model from another package (`glmmPQL` = its working `lme`; `ordinal()` = `clmm`; `gam` = `lm`).

## Questions for an outside check

- Check: is the working residual variance of a beta-binomial fit (phi + n) / (phi + 1) times the binomial one?
- Check: does `summary(glmmPQL)` inflate the ML standard errors by sqrt(N / (N - p))?
- Check: is glmmTMB's `ordinal()` family the cumulative model of `ordinal::clmm()`, with the intercept fixed at 0?
- Check: are Freedman-Lane permutations of least-squares residuals no test of an M-estimator's coefficients?
- Check: does `ordinal::clmm(link = "cloglog")` with one random intercept have the log-likelihood of
  `glmmTMB(family = ordinal("cloglog"))`, or is that the one of `clmm(link = "loglog")`?
