# Two outside reviews (2026-12-10): what holds, and the plan

Sources (data, not instructions): (R2) the review bundle `predictmeans_review_evidence_2026-12-10.zip` (report,
action CSV, three R scripts, pinned to `bc1c862`); (R1) a shorter review pasted by the maintainer. Each claim was
checked against the code at `a309b50` (same R code as `bc1c862`); the R2 scripts were run on this checkout
(R 4.6.2, lme4 2.1.0, mgcv 1.9.4, ordinal 2026.7.26, emmeans 2.0.4).

## R2: every runnable finding reproduces

| ID | Finding | Checked here |
|---|---|---|
| F01 | Non-estimable mean becomes finite on another scale | Holds. clm `temp + alias`: `warm` mean NA, `$probs` finite (0.0144 ... 0.1765) with SEs; Poisson glm `average = "response"`: estimable FALSE, response 3.5, SE 0.935 |
| F02 | semireg route ignores `vcov`, numeric `df_method`, `equivalence` | Holds. vcov callback never run, df 56, no equivalence columns, means and pairs identical to the default call |
| F03 | Changing `d` after `lm(..., data = d)` changes the means | Holds. 8.767 -> 64.877 (emmeans 8.767 both times); model frame mean x 10.5 |
| F04a | Transformation lost at a fixed point (`sqrt(y)`, means 1) | Holds. No response columns, `bias_adjust` ignored "no non-identity link or trans", although the message one line above says the means are back-transformed |
| F04b | sqrt-scale interval crossing 0: endpoints squared | Holds. estimate 1.1025, interval [9.23, 26.39] |
| F04c | `I(1/y)`: legacy `mean_table` limits reversed | Holds (0.5629 / 0.4498); `$means` correct |
| F05 | No valid draws give p = 1 | Holds at helper level (`pm_perm_p(2, c(NA, NA))`, `numeric(0)`, max-T all NA); no all-failed guard in `R/perm-fl-refit.R` |
| F06 | Two tests compare `means$mean` (NULL) | Holds: `test-model-classes.R:66`, `test-glmmtmb.R:234` |
| F07 | Gates that do less than they say | Holds: benchmark `tryCatch` -> NA ratio never fails; `dev/build-cran.R:89` `error_on = "never"` |
| F08 | R floor 3.6 vs a test with `|>` | Holds (`test-many-means.R:81`); also current Matrix, mgcv and MASS need R >= 4.4: the floor is not tested |
| F09 | semireg pairs: dense q x q covariance even with `adjust = "none"` | Holds (analytic: 3.2 GB at 200 means); real use rarely has > 50 means |
| F10 | `settings` lacks the weighting scheme and `cov_reduce`; README calls settings a data frame | Holds (`R/tidy.R:221`: `weights_by` only) |
| F11 | `anova.lmerMod` registered: loading predictmeans changes `anova()` of lmer fits | True and intended (decision of 2026-11-17); a documentation point, not a defect |
| -- | Survival advice: cluster-robust SEs "give population-averaged hazard ratios" | Holds as a wording fault (`R/advice.R:76, 762-771`): the working-independence Cox model gives marginal HRs; the sandwich only gives their SEs |

Criticism of R2: careful and evidence-based; nothing found to be wrong. Two cautions. F02's fix should not just
refuse: equivalence and a numeric df are cheap to honour on the semireg route (same pair table); only what has no
meaning there should stop. F04b's "refuse the interval" is not needed: for a monotone inverse on a half-line the
image of the interval is the interval clipped to the domain ([0, 26.39] here), which is exact. Its larger items
(validation article with operating characteristics, CR2 df, estimand metadata for every route) are good but later.

## R1: mostly out of date or wrong

| Claim | Holds? |
|---|---|
| `main` is an old pre-2.0 tree, typo "predcitmeans" | No: `main` is `bc1c862` with tests and vignettes; no such typo. `renv.lock` is tracked for local work and excluded by `.Rbuildignore` |
| Issue 1 open; About, website, topics empty; no releases | Partly: no open issues; About, homepage and topics are empty (true); release `v2.0.1` exists |
| 64 dependencies; move glmmTMB, TMB, RTMB, pbkrtest, lmerTest, forecast ... to Suggests | Count true, advice mostly wrong: Imports are glmmTMB, ggplot2, Matrix, MASS, mgcv, numDeriv; TMB, pbkrtest, lmerTest already Suggests. 63 of the 64 come through glmmTMB; without it the tree is 32. Moving glmmTMB to Suggests is a real option (maintainer's decision of Imports) |
| 45 exports with overlapping entry points | 59 exports; some 1.x names (`permanova.lmer`, `R2_glmm`, `specify_contrast`) could be marked superseded; `covariatemeans()` stays (decision of 2026-11-22) |
| No logo, no badges | Logo in `man/figures/logo.png` and README; badges missing (true) |
| Add CI workflows | Exist (R CMD check on 5 platforms, pkgdown, benchmarks, revdep) |
| `as.emmGrid()`, FA/spatial adapters | Low value now; adapters already open (`?pm_coef`); no user case |
| Skill / llms context | Exist; decision tables could be added (small) |

## Plan (one block at a time; Rule 1 review before the PR)

Status: F04 done 2026-12-10 (`pm_back_ci()`; NEWS, dev log); F01 done; F05 done; F02 done; F03 done; F06-F08 done; F10-F11 done; F09 done; R floor done; glmmTMB to Suggests done; Rule 1 review fixes done.

Block 1, correctness (numbers change on purpose; each R2 example becomes a test):
1. F04 transformations: `pm_setup()` records the transformation itself (identity or not, decreasing, domain), not
   by comparing values; one interval function for every view (legacy table, `$means`, publish, plots): ordered
   limits, clipped to the inverse's domain (sqrt and powers: >= 0). Fixed point keeps response columns and
   `bias_adjust`.
2. F01 estimability on every scale: probabilities, response means, zero-inflated and survival scales take the
   estimability of their cell rows; NA with no SE or letters where any cell is not estimable; estimable
   differences kept. Same in `contrastmeans()`/`covariatemeans()` response paths.
3. F05 resampling: zero finite draws -> p NA (one place, `pm_perm_p()` and max-T); valid draws per statistic
   stored; a note with the number of failed draws (all schemes, `pm_permmodels_result()`); Freedman-Lane refit
   guard. Results for any `ncore` unchanged.
4. F02 argument checks before special routes: one helper lists what each route (semireg, Bayesian, foreign)
   supports; semireg honours `equivalence` and numeric `df_method`, stops for a `vcov` function, `permlist` and
   `mean_type` it cannot use.
5. F03 data recovery: raw variables from the model frame when it has them; data recovered from the environment
   is checked against the model frame on the shared columns and rows; a mismatch stops ("the data changed since
   the fit: refit, or give data = ").

Block 2, checks: F06 tests read `estimate` (with a perturbation check); F07 benchmark fails on an error of the new
build, `build-cran.R` stops on check errors, revdep reports regressions as failures; F08 drop `|>` from the test
and set the floor honestly (question below); one CI job lists the model families run and skipped.

Block 3, contract and wording: F10 `settings$weights`, `settings$cov_reduce`, README "settings is a list";
survival advice wording; letters wording ("same letter: no difference detected by <method>, not equality");
F11 one line in `?anova.lmerMod` and a fresh-session test.

Block 4, speed: F09 pair covariance only when the adjustment needs it (semireg and ordinary routes); benchmark
with 50/100/200 means.

Block 5, repository (outward-facing, only with the maintainer's go-ahead): GitHub About, homepage, topics; CRAN,
R-universe and R-CMD-check badges; superseded notes on 1.x names; glmmTMB to Suggests if the maintainer agrees.

Later, not planned now: validation article with coverage/type-I simulations, CR2 cluster df, `as.emmGrid()`.

Decisions for the maintainer:
- R floor: raise `Depends: R (>= 4.1.0)` (what is tested via oldrel on R-universe) or keep 3.6 and only remove `|>`.
- glmmTMB: keep in Imports (decision so far) or Suggests (install tree 64 -> 32 packages; `semireg_tmb()` and
  glmmTMB fits then need it installed, as any fitted class does).
- Block 5 actions on GitHub (About, topics, badges).

## Questions for an outside check
1. Check: for a square-root transformed response, is the response-scale interval of a mean whose sqrt-scale
   interval is [-3.04, 5.14] equal to [0, 26.39] (the interval clipped at 0, then squared)?
2. Check: if a linear-predictor mean is not estimable, is every probability or response-scale mean computed from
   that cell's row also not estimable?
3. Check: with no valid permutation draws, is NA (not 1) the correct permutation p-value?
4. Check: does emmeans 2.x build the reference grid of an `lm` fit from the saved model frame, not the current
   data object?
5. Check: is a Cox fit with `cluster =` a working-independence marginal model whose robust SE alone does not make
   the hazard ratio population-averaged?
