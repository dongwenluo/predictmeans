# Review of the whole package, 2026-12-23

Request (maintainer): review the whole package, enhance and refactor the code, order and standardise the documents,
clean the tests, add articles where needed, and double check the ideas of "predictmeans and emmeans: a competitive
assessment" (2026-12-20; first analysis in `review-competitive-2026-12-22.md`). Commits `006c2e7`..HEAD.

## Wrong answers found (each fixed, with a test)

| Found | Also on `main`? | Fixed in |
|---|---|---|
| `as.numeric(chr)`, `I(1 * lgl)` in a formula evaluated at factor codes: wrong means without an error | yes | `dbadbf1` |
| Joint tests and contrasts of a saved result with `atvar`: df pieces in the wrong order (p 0.13 for 0.011) | no | `ac89b2d` |
| Limits of differences on the response scale (delta method): 95% limits miss up to 8% on one side, a 5% margin test rejects up to 10%, a risk difference can disagree with its odds ratio | no (the columns are new on this branch); limits of `average = "response"` means yes | response-limits block |
| Contrasts of a saved result with a completely separated group: NaN for those that do not use it, p = 0 for those that do | no | response-scale block |

Stops or gaps, not wrong numbers: `atvar` with character variables, `df_method = "inner-outer"` for lmer, `factor(x)`
in `lme()` fits, `contrast_family()` of a multinomial result (all stopped); `pm_publish()` left out the equivalence
test of contrasts and, with `adj`, that of the means' table.

## What changed

1. Input: one reader each for `modelterm`, `trans`, the model and `ctrmatrix` (`006c2e7`).
2. Structure: `bayes.R` and `misc.R` split by topic, long functions into small ones, dead code removed; the snapshot of
   the reference calls unchanged at tolerance 0 (`2f7cd16`).
3. Tests: shared helpers, no copies of them in test files, invariance tests, gaps in coverage (`dbadbf1`).
4. Help: short arguments, details in sections by question, `Value` by table, one text for a repeated topic
   (`c40a5c4`, `cf1379f`).
5. Articles: a designed experiment from plan to report; plots by question (`7c46ea8`); a guide for emmeans users
   (2026-12-22).
6. Contrasts on the response scale; tables of Bayesian results for a paper (below, items 8 and 10).
7. Profile limits on the response scale instead of estimate +- t SE (`R/response-limits.R`; below), after the
   maintainer's "statistically accurate and robust, not just match emmeans".

## The assessment, item by item (each run, not only read)

| Item | Idea | State |
|---|---|---|
| 1 | Build on saved means | `contrastmeans(result, )`, `pm_joint(result)`: the model's df, 24 model classes compared (3e-13). `pm_eff_size()` asks for `sigma` and `edf` on purpose |
| 2 | Add a model class | `?pm_coef`, article other-classes: a worked example |
| 3 | Model coverage | scam, sommer, svyglm, geeglm, mmrm native; ASReml needs a licence (not planned) |
| 4 | Say which mean | the estimand line under each result; `bias_adjust`; `weights = "rows"` |
| 5 | Population weights | own weights, `"rows"`, survey margins with their sampling error |
| 6 | Common comparisons | families by name (`"trt.vs.ctrl"`, ...), `by`, interaction contrasts |
| 7 | Choose the family | adjusted within `by`/`atvar`; the family and its size printed |
| 8 | Practical effect sizes | odds, rate and hazard ratios; **new**: differences of probabilities or counts for contrasts too, with profile limits, margins on that scale; `pm_eff_size()` |
| 9 | Advice | one engine; ids in `?advice` |
| 10 | Bayesian fits | pairs, contrasts, joint regions, curves; **new**: response differences per draw, `pm_publish()` and R Markdown tables |
| 11 | A designed experiment | article designed-experiment |
| 12 | Graphics | article plot-gallery |
| 13 | Letters | help and article; the note only when letters are shown |
| 14 | Validation | article validation; real SAS and Genstat runs in the tests; coverage simulations in `dev/sim-*` |
| 15 | Speed on real analyses | `dev/benchmarks.R`, timed on every pull request; no speed claim is made |
| 16 | Guide for emmeans users | article emmeans |
| 17 | Examples by question | table in article overview |
| 18 | Reporting and reuse | `pm_publish()`, `pm_save()`, `pm_equation()`, `tidy()` |
| 19 | A paper | waits for the maintainer |
| 20 | An interface | not planned: few dependencies |

## Contrasts on the response scale: how they are computed

The estimate is C h(m) with m the model-scale means and h the back-transformation; its gradient in the coefficients is
C diag(h'(m)) K, so SE and df (Kenward-Roger, Satterthwaite) are those of that linear combination. With
`average = "response"` the means are averages of h over cells: their own gradient replaces diag(h'(m)) K. The pairs
of `predictmeans()` and the contrasts of a model or of a result use one function, `pm_response_diff_cols()`.
References for estimate and SE: emmeans' `contrast(regrid())` (difference 0 for general, averaged and interaction
contrasts); a Bayesian fit by hand from its draws.

**Limits.** emmeans (and marginaleffects by default) give estimate +- t SE. That is accurate only when the difference is
nearly linear in the means over their confidence region. Three methods were compared (`dev/sim-response-limits/`): the
delta method, limits recovered from those of the means (MOVER, Zou and Donner 2008) and profile limits: the smallest
and largest value of sum c_i h(x_i) over (x - m)' V^-1 (x - m) <= t^2, i.e. the profile likelihood limits for the normal
likelihood of the model-scale means. Worst one-sided miss (nominal 2.5%) over the simulated cases: 8.3, 7.1 and 3.9%.
Profile limits are used because they
- are the most accurate of the three, also for strongly correlated means (where MOVER is up to 70% too long);
- leave out 0 exactly when the model-scale test with the same df is significant (the extremes of h(x1) - h(x2) have
  the sign of x1 - x2 over the region), so a risk difference and its odds ratio agree. Not so for averages of
  back-transformed cells (`average = "response"`: another quantity) or where the difference has df of its own;
- are est +- t SE exactly for an identity link and the back-transformed limits for one mean alone;
- give the equivalence test by inversion: `p.equiv` is the level at which the limit reaches the margin.
They still rest on the normal approximation on the model scale, as every other limit and test of the package.

**How the extremes are found.** Pairs: the whole region is scanned (its edge; also its inside when the
back-transformation turns). Three or more means: the region is |z| <= 1 after x = m + q L z. For independent means the
best share of |z|^2 = 1 among the means is found by dynamic programming in steps of 1/32, for equally correlated means
the same given their common part; a climb refines it. For other correlations it is a search from many starts: very
good in the checks (2 of 3,838 random problem sides more than 0.1% short, arcsine with correlations of mixed sign),
not a proof.

Questions for an outside check:
- Check: is the delta-method SE of a contrast C h(K b) equal to sqrt(diag(C D K V K' D C')) with D = diag(h'(K b))?
- Check: is a contrast of back-transformed means with weights that do not sum to 0 still meaningful as an estimate (it
  is given), while its ratio is not (it is left out)?
- Check: for a Bayesian fit, is the median of the draws of h(m1) - h(m2) in general different from the difference of
  the medians of h(m1) and h(m2)?
- Check: does complete separation of one group leave a contrast of the other groups estimable, with the usual Wald
  test?
- Check: over the ellipse (x - m)' V^-1 (x - m) <= q^2 with h increasing, does h(x1) - h(x2) change sign exactly when the
  line x1 = x2 meets the ellipse, i.e. when |m1 - m2| <= q SE(m1 - m2)?
- Check: are the extremes of a smooth function g over that ellipse the profile likelihood limits of g for a normal
  likelihood of the means (chi-square cut-off q^2 on 1 df)?
- Check: does a one-sided 5% test of a margin on a risk difference by the Wald (delta-method) statistic reject more than
  5% at the margin when the expected number of events in one group is small (e.g. 0.02 against 0.12, n = 100)?
- Check: for independent means, is the maximum of sum f_i(z_i) over sum z_i^2 <= 1 found exactly (up to the grid) by
  dynamic programming over the share of the budget that each mean gets?
- Check: when a difference of back-transformed means has gradient 0 (an interaction contrast of an additive model with
  equal means), is its Satterthwaite or Kenward-Roger df undefined, so that a df must be chosen by another rule?
