# pm_publish() review and model equations for papers (plan, 2026-12-16)

The maintainer asked (2026-12-16): review `pm_publish()`, refactor and enhance it; add the model formula for
publication for every model class predictmeans handles, made from the fitted model; and equations for special
situations, e.g. a regression with a factor: one regression equation per factor level.

Nothing here is built yet. Parts A-C are ordered: A (fixes) and B (refactor) are small and come first.

## A. Review of pm_publish(): findings (probed on lm, glm, lmer, covariatemeans, anova, varcomp)

| # | Finding | Rule 1 | Fix |
|---|---|---|---|
| A1 | Means at a covariate value do not say which value: `predictmeans(lm(y ~ f*x), "f")` prints the means at x = 5.5 (the mean) with no note; `settings$covariates` has it. | Accurate (every number says what it is) | Note kind `covariate`: "Means at x = 5.5 (the mean of x)" / "at x = 5"; for curves, the value is a column already. |
| A2 | Pairs of a log-link fit: two "Lower 95%" / "Upper 95%" column pairs (differences and ratios) with no spanning header. | Explained | Spans "Log scale" / "Ratio" (the model-scale label of `pm_scale_label()`), as the means table has. |
| A3 | `varcomp()` rows keep lme4's labels (`Variety:Block.(Intercept)`, `residual`). | Explained | Labels `Block:Variety`, `Residual`; random slopes `Subject: pressure`; one helper, also used by the equations (part C). |
| A4 | Results with numbers but no table: `pm_slopes()`, `se_ranef()` (`pm_ranef`), `pm_joint()`, permutation results (`pm_permmodels`), and the fitted model itself (coefficients). | Effective | Readers for each (one row per slope / BLUP / test / coefficient), through the existing model; `pm_publish(model)` = coefficient table (estimate, SE, df and method from `pm_inference()`, t, p). |
| A5 | Type III `anova()` tables keep the `(Intercept)` row. | (style) | Question for the maintainer: drop it by default (`intercept = FALSE`)? |

## B. Refactor (no change of output; snapshot of ~25 tables in text, LaTeX and Markdown, tolerance 0)

- `pm_publish_pct(s)` for the "95%" label (now built 5 times).
- `pm_publish_rows(d, head, blocks)`: order by levels, character columns, `block`, `kind` (now repeated in
  `pm_publish_long()`, `pm_publish_probs()`, `pm_publish.pm_curves()`).
- `pm_publish_estimate_cols(what, s, back, sim)`: estimate, SE, limits and the response-scale block (now written
  twice, long means and curves).
- `pm_publish_pairs_like()` takes 10 arguments: one `spec` list (`rows`, `head`, `adj`, `sim`, `type`).
- The anova reader's role guessing by column-name regex: one table of known column names (`Sum Sq`, `Mean Sq`,
  `F value`, `Chisq`, `NumDF`, `DenDF`, `npar`, `LRT`, ...) with a role each; unknown names stop being guessed
  silently (they get role `statistic` with a note in the dev tests).
- Snapshot script `dev/snapshot-publish.R` (like `dev/snapshot-predictmeans.R`) for before/after.

## C. Model equations: `pm_equation()`

### What the user gets
```r
eq <- pm_equation(fm)                          # the statistical model in symbols, with assumptions and indices
eq <- pm_equation(fm, type = "fitted")         # the same with the estimates
eq <- pm_equation(fl, type = "by", by = "f")   # one fitted equation per level of f, in the covariates
eq                                             # text (Unicode)
format(eq, "latex"); format(eq, "markdown")    # LaTeX (align*); pandoc $$ math (Word gets native equations)
pm_publish(eq)                                 # type "by": a table of the coefficients per level, with SE and df
```
In R Markdown or Quarto a chunk that returns `eq` draws LaTeX for a PDF and pandoc math otherwise (as
`knit_print.pm_publish()`).

### Three types
1. **`type = "model"`: the model in symbols.** Effects notation, as in design textbooks and Genstat:
   - Oats: y_ijk = mu + alpha_i + gamma_j + (alpha gamma)_ij + u_k + v_jk + e_ijk, u_k ~ N(0, s2_Block),
     v_jk ~ N(0, s2_Block:Variety), e_ijk ~ N(0, s2), all independent; i = 1..4 (nitro: 0, 0.2, 0.4, 0.6),
     j = 1..3 (Variety: ...), k = 1..6 (Block).
   - One rule for every term: a factor main effect gets a Greek letter and the factor's index; an interaction the
     bracketed product of its parts' symbols with their indices; a covariate its slope symbol times the covariate
     (`beta_1 x_ijk`); a factor-by-covariate term `(alpha beta)_i x_ij` (the slope differs by level).
   - Reserved symbols are never used for effects: mu, beta (slopes), epsilon, eta, sigma, rho, pi, phi, lambda,
     theta. The user can give their own: `symbols = c(nitro = "N", Block = "b")`.
   - `notation = "regression"`: beta_0 + beta_1 x + beta_2 [f = b] + ... (one coefficient per model-matrix
     column, indicators in Iverson brackets), the form of the coefficient table.
2. **`type = "fitted"`: the same with numbers** (regression notation; effects notation has no unique numbers).
   Variance components and other parameters from the fit (`varcomp()`, `sigma()`, dispersion, thresholds).
   Coefficients by significant digits (4 by default, `digits =`), never fixed decimals: a fixed-decimal rounding
   of a coefficient on a covariate measured in thousands loses the answer. A note says the numbers are rounded.
3. **`type = "by"`: one equation per level** of the factors in `by` (default: the factors that interact with a
   covariate), in the covariates `covariate` (default: all numeric predictors):
   - ANCOVA `y ~ f*x`: y-hat = a_i + b_i x for each level i of f, with the SE and df of every a_i and b_i.
   - A GLM: on the link scale (log(mu) = a_i + b_i x) and, exactly, on the response scale (mu = exp(a_i + b_i x));
     the response form is a transformation of the same equation, never a linear approximation.
   - Polynomial terms (`poly(x, 2)`, orthogonal or raw, `I(x^2)`) in powers of x; `log(x)` as log(x).
   - Factors not in `by` are averaged by the rule of the means (Kmatrix weights, the `weights =` argument),
     other covariates are at their reference values (`cov_reduce`, `at`); a note names both.
   - Mixed models: for a typical unit (random effects at 0, note); GLMMs: the same, never called a population
     average.

### How the numbers are made (one place each, nothing new about the statistics)
- **Fitted equation:** the coefficients of `pm_coef()` with the column names of the model matrix; check:
  the equation, evaluated from its stored parts (not its text), equals `predict()` on the link scale at every
  row of the data (1e-10).
- **Equations by level:** the linear predictor at a level c is eta_c(x) = K_c(x) b, with K_c from `Kmatrix()`
  (its averaging, estimability and covariate rules). It is a sum of known functions g_m(x) of the covariates (the
  numeric parts of the model's terms). Kmatrix rows at N >= M points of the covariates, G a = K b solved by QR,
  so each coefficient is an exact linear function A b of the model's coefficients. Its SE, df and limits come from
  `pm_inference()` as for any contrast (Kenward-Roger for lmer, etc.). A residual check: if K b is not exactly
  (1e-8) a combination of the g_m (a spline basis, `ns()`, smooths), it stops: "not a closed-form equation in x;
  use covariatemeans()/semipred() curves".
- **Model in symbols:** an adapter per class gives the parts: response (expression, transformation), family and
  link, fixed terms (factors, covariates, offsets), random terms (`pm_findbars()`; grouping, effects, their
  covariance: independent or unstructured), residual (weights, `nlme` variance functions, correlation
  structures, `mmrm` covariance), and extra parts (thresholds, zero inflation, dispersion formula, smooths,
  strata of `Error()`). One builder turns the parts into the equation model; one renderer per view.
  New generic `pm_eq_parts()` in `R/adapter.R` style, methods in `R/equation-adapters.R`.

### Classes, in stages (each stage: tests, NEWS, dev log, O16)
- **E1:** lm, aov, glm (offset, weights, transformed response), lmer, glmer, lme, gls (varIdent, varPower,
  corAR1, corCompSymm, corSymm), aovlist (strata as random terms of the design).
- **E2:** glmmTMB (zero inflation, dispersion formula, families: nbinom1/2, beta, tweedie), polr, clm, clmm
  (logit P(Y <= c) = theta_c - eta, with the sign convention of the package), multinom (log(p_c/p_1) = eta_c),
  betareg (y ~ Beta(mean mu, precision phi)), survreg (log T = eta + sigma W), coxph and coxme
  (h(t) = h_0(t) exp(eta)), mmrm.
- **E3:** gam and semireg smooths: `f_j(x)` with a line saying what it is (semireg `os`: f(x) = b0 + b1 x +
  sum_k u_k z_k(x), u_k ~ N(0, s2_f), O'Sullivan spline; gam: penalised regression spline, basis, k, edf);
  Bayesian fits (brms, rstanarm, MCMCglmm): the same model, numbers = posterior means with a note, priors not
  shown (a note says so).
- Classes through `pm_foreign()`: stop with a clear message (no symbols from an unknown class).

### Files
`R/equation.R` (generic, builder, `print`/`format`/`knit_print`), `R/equation-adapters.R` (`pm_eq_parts()`
methods), `R/equation-by.R` (equations by level), `R/equation-views.R` (text, LaTeX, Markdown renderers);
`tests/testthat/test-equation*.R`. No new dependency (no equatiomatic: its notation is one coefficient per
dummy column only, it has no variance structures, strata or equations by level).

### Tests (outside references)
- Fitted equations = `predict()` at the data (lm, glm with offset, lmer `re.form = NA`, lme, gls, glmmTMB, polr
  latent scale, betareg, survreg).
- Equations by level: `y ~ f*x` = separate `lm()` fits per level (estimates exactly; SEs from the pooled
  variance); slopes = `emmeans::emtrends()` and `pm_slopes()`; intercepts = `predictmeans(covariate = c(x = 0))`;
  quadratic `poly(x, 2)` per level = `lm(y ~ x + I(x^2))` per level.
- Symbols: the LaTeX of 12 models (Oats split plot, RCBD, ANCOVA, Poisson GLMM with offset, gls varIdent + AR1,
  aovlist, polr, Cox, zero-inflated NB, semireg os, ...) compared with hand-written forms in the tests; every
  view compiles (LaTeX through `tinytex` when installed; Markdown through pandoc to .docx when installed).
- Robust: spline in x stops for `type = "by"`; a factor with 50 levels gives a by-table but no 50-line equation
  (`max_lines`, a message); non-estimable levels give NA with a note.

## Order
1. A1-A3 fixes (+ tests), commit. 2. B refactor with the snapshot, commit. 3. A4 readers, commit.
4. C: E1 (model, fitted, by), views, `pm_publish(eq)`; figures shown to the maintainer before the look is fixed.
5. E2, E3. 6. Vignette section "Tables and equations for a paper", `_pkgdown.yml`, NEWS, O16; Rule 1 review
   (high: the by-level coefficients and their SEs are statistics), R CMD check, PR when asked.

## The maintainer's answers (2026-12-16)
1. Effects notation (mu + alpha_i + ...) is the default for `type = "model"`, regression notation the option: yes.
2. The `(Intercept)` row of Type III anova tables is dropped by default (A5): yes, `intercept = TRUE` keeps it.
3. Name `pm_equation()`: yes.

## Status (2026-12-16)
A1-A3 done (`7db70b9`), B done with an identical snapshot (`c902a3c`; the anova role table left out: the regex
is one place already), A5 done. A4 done for pm_slopes, se_ranef, pm_joint and permutation results (the 26
earlier tables unchanged); the fitted model's coefficient table moves to C (`pm_publish(pm_equation(fit))`), so
pm_publish computes nothing. C1 (lm/aov/glm, `69da5a0`), C2 (lmer, glmer, lme, gls, aovlist, `60e2299`) and C3
(`type = "by"`, `pm_publish(eq)` for "by" and "fitted") done; the maintainer approved the look. E2 done: glmmTMB
(`2e0bbfb`), polr/clm/clmm/multinom (`5a9a8c3`), betareg/survreg/coxph (`dbdfc79`), mmrm (`81f6fdf`); coxme stops
(not yet). E3 done: gam/bam smooths (`a851071`), semireg smooth blocks (`26ba41b`), Bayesian fits (brms, rstanarm,
gaussian MCMCglmm; posterior medians, `b58f6ce`). Next: the vignette section "Tables and equations for a paper",
then the Rule 1 review. Open from A1: `semipred()` and Bayesian curves do not record `settings$covariates` yet.

## Questions for an outside check
1. Check: does pandoc convert `$$...$$` TeX math in Markdown into native Word (OMML) equations when it writes
   .docx?
2. Check: for `MASS::polr` and `ordinal::clm`, is the model logit P(Y <= c) = theta_c - eta (minus sign), so a
   positive coefficient raises the chance of a higher class?
3. Check: is the linear predictor of an lm/glm with terms `f*x + f*I(x^2)` at each level of f exactly a quadratic
   in x whose coefficients are linear functions of the model's coefficients?
4. Check: for an lmer fit, are SEs of per-level intercepts and slopes built from L b with the Kenward-Roger
   covariance the same as those of `emmeans::emtrends()` (slopes) and `emmeans()` at x = 0 (intercepts)?
5. Check: in glmmTMB's `nbinom2` family is Var(y) = mu + mu^2/theta, and in `nbinom1` Var(y) = mu(1 + phi)?
