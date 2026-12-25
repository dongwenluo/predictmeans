# Part B3: VGAM::vglm (and nnet::multinom) (review note, 2026-11-25)

**Decided 2026-11-25:** E1-E6 agreed as proposed. B3a done (`R/ordinal.R`, `test-ordinal.R`). B3b done
2026-11-26 (`R/categorical.R`, `test-categorical.R`), with one change to E2 chosen by the maintainer: the
default `mean_type = "prob"` compares each class probability on the logit scale (log odds ratios of the class
against the others, limits inside 0-1, as a binomial glm); `"prob_diff"` gives E2's differences of
probabilities; `"link"` E2's option (a).

For the maintainer's decisions before any code. Packages here: VGAM 1.1-14, nnet,
ordinal, emmeans 2.0.4 (which has no vglm method; it supports nnet::multinom).

## What vglm fits

A vglm has M linear predictors eta_1, ..., eta_M (M = J - 1 for J classes), each
x'b_j, with constraint matrices that tie coefficients across predictors. On the
wine data (`rating`, 5 classes), checked here:

| family | predictors | coefficients | same fit as |
|---|---|---|---|
| `cumulative(parallel = TRUE)` | logit P(Y <= j) = theta_j + x'b | one b, J - 1 intercepts | `clm`, `polr`, but **sign flipped** (b = -2.503 for warm; clm +2.503); `reverse = TRUE` flips it back |
| `cumulative(parallel = FALSE ~ x)` | logit P(Y <= j) = theta_j + x'b_j | b varies with j for x (partial proportional odds) | `clm(nominal = ~ x)` (refused by predictmeans now) |
| `propodds()` | = cumulative(parallel = TRUE, reverse = TRUE) | | `clm` |
| `acat()`, `cratio()`, `sratio()` | adjacent-category / continuation ratio logits | parallel or not | none in predictmeans |
| `multinomial(refLevel = r)` | log P(Y = j) / P(Y = r) = x'b_j | b for each non-reference class | `nnet::multinom` (emmeans supports it) |

Only the parallel models have one latent scale. For the others each mean is a
vector (one value per predictor, or per class).

## Decisions

**E1. Scope and order.** Proposal:
- B3a: parallel `cumulative()` / `propodds()` (and `acat`, `cratio`, `sratio` with
  `parallel = TRUE`): the B1 machinery, with the sign and the link of each family
  read from the fit, so a positive latent difference always means higher classes
  more likely. Reference: the same model by `clm()` (identical MLE) to 1e-6.
- B3b: non-parallel models and `multinomial()`, through the class probabilities
  (E2). Together with `nnet::multinom` (the plan's "later"), since emmeans covers
  it and it is the same model as `vglm(multinomial)`.
- Not: `vgam()` (smooths), `vglmm`/`rrvglm`, families that are not for a
  categorical response (they stop with a message).

**E2. What a "mean" is when there is no single latent scale (B3b).** Options:
- (a) Means of each linear predictor eta_j, and pairs within each predictor (a
  `by` column, as `atvar`): the model's own scale, every test exact on it, but
  J - 1 tables, and for multinomial each depends on the reference class.
- (b) Class probabilities as the means (mean_type = "prob" the only type), pairs
  as differences of probabilities with delta-method SEs, letters per class.
- Proposal: (b) as the default for B3b: it does not depend on the reference class
  or the coding, it is what users report, and emmeans does the same for multinom
  (`mode = "prob"`); (a) on request (`mean_type = "link"`) for the model-scale
  tests. Pairs of probabilities are Wald tests on the probability scale: one
  advice line says so (they are less exact near 0 and 1).

**E3. Degrees of freedom.** z (no dispersion), as polr/clm (pm_df_rule). vglm
with a dispersion family is not categorical and stops (E1).

**E4. Sign and labels.** The summary line of B1 ("log odds ratios of a higher
class") for parallel cumulative fits whatever `reverse =` was; for acat/cratio/
sratio the line names their scale (adjacent-category / continuation-ratio log
odds). Proposal: always report so that a positive difference means higher classes
more likely, and say which logit it is.

**E5. References.** B3a: `clm` on the same data (identical model) for cumulative,
and `clm(link = )` for other links; for acat/cratio/sratio, the probabilities of
`predict(type = "response")` and SEs against a numerical delta method
(`numDeriv` on the coefficients). B3b: `emmeans` on the equivalent `nnet::multinom`
fit (same MLE, different optimiser: 1e-4) and `predict.vglm()`; non-parallel
cumulative against `predict()` and the numerical delta method.

**E6. Other functions.** `residplot()`, `pm_check()`, `R2_model()`, `varcomp()`,
`permmodels()`, `bootmodels()`: stop with the class list (as B1), until each is
added and checked.

## Effort

B3a: small (adapter methods, sign, families; about B1's size). B3b: larger (a
mean is a vector; the pairs, letters and plots work per class), one or two days
of the B1 kind with its review.

# Part B5: several responses, and vglm families with a mean (2026-12-25)

The maintainer: "For several responses, it is better to make predictmeans can handle even limited, since VGAM also has
similar requirement." Done in `R/multi-response.R`; tests `test-multi-response.R`. The same rule serves `dwreml` fits
of stacked responses (the maintainer: "should be consider together").

**What it is.** One carrier (class `pm_mvfit`, as `pm_catfit` for the categorical families) writes the fit as a model of
the stacked responses, `.y ~ trait * (terms)`, with the fit's own coefficients theta and covariance V. The design row of
response j at x is x (each coefficient's column) times H[k(j), ], H the constraint matrices of the vglm side by side and
k(j) the linear predictor of the mean of response j; for `lm` H picks the block of response j. k(j) is found from the
fit: the parameter whose value (`predictvglm(untransform = TRUE)`) equals `fitted()` in every row. No list of families
is needed, and a family without such a parameter stops (zipoisson, weibullR, binom2.or).

**One rule for three classes.** `pm_response_factor()` alone says whether a fit has several responses and which factor
holds them: the carrier's factor, or `trait` in the fixed terms of a `dwreml` fit (the name ASReml-R reserves for the
responses). Everything after it (`pm_mv_front()`, families, SEDs, contrasts, joint tests by response, plots, notes) is
the same code. A `dwreml` fit keeps its own coefficients, covariance and Kenward-Roger df, so no stop is needed for
tests over several responses. In `lmer`, `gls`, ... a factor called `trait` is a factor like any other: there the
means of `"A"` are averaged over it, as over any factor.

**Rules.**
- A term without `trait` is taken by response: never an average over responses. Pairs and tests within a response are
  those of its own fit (one family per response for `adj`).
- `lm`: V = Sigma-hat (x) (X'X)^-1, nu residual df. A contrast of one response, or of one combination of the
  responses, is an exact t with nu df. Any other row a has the variance tr(Sigma G), G = A'(X'X)^-1 A (A: the row as a
  p x q matrix): Satterthwaite df = nu tr(Sigma G)^2 / tr((Sigma G)^2), from the Wishart distribution of Sigma-hat;
  never below nu.
- Joint tests: all rows of one combination of the responses, exact F(r, nu); all rows the same contrast of the
  coefficients, Hotelling's T^2, F(r, nu - r + 1); anything else stops and names `anova(fit)`.
- Scheffe within a response only. Robust covariances, offsets and `bias_adjust` (several responses) stop.
- `vglm`: z tests. Normal families (`uninormal`, `binormal`) have ML standard deviations: advice `vglm_normal` gives the
  loss of width of the limits against t limits when it is 3% or more.
- SED and LSD summaries, plot scales and the forest panels are per response; `glance()` leaves the SED columns NA.

**Checks.** Each response's own `lm` (means, limits, pairs, letters, slopes, curves, contrasts, joint F; with weights
and missing values): 1e-8. `lm(y1 - y2)` for the pairs of one level between responses: 1e-8. The Satterthwaite df from
the matrices by hand. `summary(manova(), test = "Hotelling")` for one hypothesis df: F and df equal. emmeans `~ g |
rep.meas`. `glm()` for `poissonff` and `binomialff` (1e-6), `glm()` of the stacked data for `parallel = TRUE`,
`MASS::glm.nb()` (means 1e-5, SEs 1e-3), `betareg()` (1e-5). `dwreml` with `residual = ~ id(plot):us(trait)` against
`lm(cbind())` of the same data: means, SEs, df, letters, slopes, curves, contrasts and joint F of each response
(1e-5); between responses the same estimates and SEs (1e-4), df within 5% (REML information against the Wishart).

**After the Rule 1 review (2026-12-25).** Reduced-rank fits (`rrvglm()`, of class vglm too) stop: the rows of their
`vcov()` are loadings and slopes, not the coefficients (`pm_vglm_stop()`; a covariance whose rows are not exactly the
coefficients is refused for every vglm fit). The advice of each response's own fit is given again (aliased terms,
extrapolation, separated levels). `r$LSD` and the SED table of 1.x are NA over responses; wide tables, the
back-transformation label and `R2_model()`, `se_ranef(predict = TRUE)` and `pm_fa(predict = TRUE)` of stacked `dwreml`
fits no longer pool, average or count over them. `pm_slopes(scale = "response")` works for `vglm` fits (= `glm()`).
Responses constrained to equal means: their pair is no test and they share a letter (`pm_same_by_model()`).

**Not covered.** `aov()` with `Error()` and `cbind()`; brms multivariate formulas and mgcv's `mvn` (one predictor at a
time, `mean_type = "lp2"`); sommer and MCMCglmm fits of several responses; dwreml `cbind()` (stops inside dwreml: stack
the responses).

## Questions for an outside check

1. For `lm(cbind(y1, y2) ~ ...)`: is the difference between the means of y1 and y2 at the same level of a factor an
   exact t test with the residual df of the fit?
2. For a contrast that uses different design rows for the two responses: is nu tr(Sigma G)^2 / tr((Sigma G)^2) the
   Satterthwaite df of its estimated variance when nu Sigma-hat is Wishart?
3. One contrast tested jointly over r responses: is T^2 (nu - r + 1) / (nu r) exactly F(r, nu - r + 1)?
4. Is Scheffe's method with the F quantile on the residual df wrong for the union of contrasts over responses and
   treatments (it would need the largest root of a Wishart ratio)?
