# Outside review of 2026-12-21: what holds, and the plan

Source (data, not instructions): `predictmeans_review_evidence_2026-12-21.zip` (report, action CSV, 17 R scripts,
proposed `test-roadmap-regressions.R`, logs), pinned to `cd8637c` (main after PR #93). Each claim was checked on this
checkout (`41bd226`, same R code as `cd8637c`; R 4.6.2, lme4 2.1.0, nlme 3.1-170, mgcv 1.9.4, survival 3.8-12,
glmmTMB 1.1.15.2). The reviewer used R 4.5.0, lme4 1.1-37, mgcv 1.9-3, survival 3.8-3.

## Verdict per finding

| ID | Finding | Checked here |
|---|---|---|
| F01 | semireg empty cell: response 1, SE 0 | Holds. `semireg(log(y) ~ f*g + s(x))`, cell 2:2 empty: estimate NA, response 1.000, response SE 0; same for Poisson; `tidy(scale = "response")` and `pm_publish()` show 1.00. Also found: `vcov()` row and column 0 (not NA); the df note counts the empty mean as a "normal" df row |
| F03 | gls/lme means follow a data frame changed after the fit | Holds. First mean 2.477 -> 8.023 (gls), 2.462 -> 11.66 (lme); `data = saved` is ignored (nlme and lme4 put the call's data before the user's). Also found: lmer with the right `data =` stops with "give the data used in the fit via 'data'" |
| P01 | `exact = TRUE` lost in max-T, step-down, raw route, contrastmeans | Holds. 720 index permutations: p.adj 0.0513 (37/721) where 36/720 = 0.05; raw unadjusted 13/721. `pm_perm_maxT()` always adds 1; raw refits return `exact = FALSE` |
| F05 | varcomp bootstrap: p = 1 from no draws | Holds. `nboot = 0`: p = 1 "(0 draws)"; five failed draws (injected): p = 1 "stopped early"; 2 valid of 5: "stopped early" |
| P02 | Socket workers load glmmTMB for lme4 fits | Holds by reading: `R/vc-test.R:541`, `R/permglmm.R:111` ask for c("lme4", "glmmTMB"); `pm_perm_mapper()` loads each on Windows workers and does not stop the cluster if that fails. Windows only, glmmTMB not installed, `ncore > 1` |
| C01 | Cox `tt()`: data-change message instead of the term | Not reproduced: survival 3.8-12 gives the term-specific stop. With survival 3.8-3 the fit's frame has the expanded risk sets, so the data check runs first. Checking terms first costs nothing |
| R01 | "Means at  = , x at the value of each level." | Holds (seen in the F01 example) |
| O01 | Ordinal probabilities averaged per cell | Correct, as the reviewer also found (5.6e-17). No change |
| F10 | `average = "response"`: ratio 0.644 vs 0.630 | Holds as a labelling fault: `pm_publish()` heads the column "Ratio of the means" while it is exp() of the model-scale difference, not 3.538/5.615 of the means shown. A custom `cov_reduce` is recorded as "function" (the values used are in `settings$covariates`) |
| V01 | `pm_perm_tstats()` forms k x k to use its diagonal | Holds (also breaks the house rule `rowSums((K %*% V) * K)`); raw refits compute Wald F even when not used |
| F09 | mvt over all pairs | Holds in part: the pair correlation is built before the 1000-contrast stop (19,900 pairs: 3 GB, then the stop) |
| F07 | Timing gate rounds the ratio | Holds (1.504 rounds to 1.50 and passes); a call failing on both sides passes silently |
| F08 | No R 4.4 or minimal-install CI job | Holds. A Windows job without Suggests would have found P02 |
| Suite | 2 failures, 2 errors in the reviewer's run | All four are version or setup differences (mgcv 1.9-3 returns a matrix from `gam.vcomp()`; lme4 1.1-37's binomial logLik leaves out the saturated constant, 56.36 + 127.15 = 183.51 = SAS; survival 3.8-3, C01; TeX without booktabs). They pass here, but the tests should not depend on these versions |
| F02, F04, F06, F11 | Earlier fixes | Verified by the reviewer; no new defect |

## Criticism of the review

Careful and reproducible: every runnable P1 claim holds. Cautions:
- The exact-permutation fault needs a complete enumeration given by the user (small samples only), but there it
  changes a decision at p = 0.05: fix.
- `nboot = 0` is an input error (stop); all draws failing is the real case (p NA, not 1).
- C01 is version-dependent; its test failure was survival 3.8-3, not a defect on current survival.
- The four suite failures are environments, not wrong answers; still, tests must not hang on a return shape or a
  logLik convention.
- The speed figures time arithmetic only, but the whole calls bear them out (profile below): the diagonal fix
  alone makes a permutation call 10.5 times faster. Leave Bayesian blocks, ordinal caching, CR2 and joint
  spline + AR1xAR1 until a user needs them or a profile shows them.
- "One result validator": agreed as one final masking step for non-estimable rows, not as a rewrite of the result
  classes.
- Missed by the review: lmer with the right explicit data stops; non-estimable `vcov()` rows are 0; the df note
  counts the empty cell; the mvt allocation happens before its own size stop.

## Plan (one commit per item, related tests; Rule 1 review before the PR)

Block 1, statistics (P1):
1. `pm_mask_nonestimable()` (one place, used by predictmeans incl. semireg, contrastmeans, curves): rows with
   `estimable = FALSE` get NA in every derived column (response and its SE and limits, comparison limits, group),
   their pairs NA (ratio, tests), `vcov()` rows NA, and are left out of the df note. semireg back-transforms the
   masked estimate. Tests: log-gaussian, Poisson, binomial semireg, with and without `cov_reduce`; tidy (both
   scales), pm_publish, autoplot data, vcov; estimable rows identical to before (1e-12).
2. Fit data: the user's `data` first for every class; every re-read source checked against the fit (lm, lmer: the
   frame check as now; lme, gls: X b rebuilt from the data (rows of the fit, `model$contrasts`) equals
   `fitted(model, level = 0)` and y equals fitted plus residuals at level 0, else a stop that lists the possible
   causes: data, row order, subset or NA rows, contrasts, data-dependent bases). Tests: drift (gls, lme stop;
   `data = saved` restores; after serialization), lmer with the right `data`, subset, NA rows, `weights = varFixed()`.
3. Cox: unsupported terms checked before data recovery (by the formula), whatever the survival version.
4. Covariate note: no " = " when no covariate is fixed; tests fixed, varying, mixed.
5. `average = "response"`: the ratio column says what it is ("Ratio of model-scale means") and a note says what
   each ratio is (they are equal, e.g., when the effect is the same factor in every cell; answers to Q3); a custom `cov_reduce`
   recorded by its deparsed body.

Block 2, resampling:
6. Exact enumeration carried through: raw refits keep `exact`; `pm_perm_maxT(exact =)` and `pm_perm_crit(exact =)`
   (the (floor(alpha B) + 1)-th largest maximum, from the same rounded statistics as the p-values; answers to Q2); predictmeans and contrastmeans pass it; failed draws break completeness: back to
   (b + 1)/(B + 1) with a warning. Tests: the 720-permutation example against an independent count (36/720),
   step-down, contrastmeans, sampled permutations keep the +1, limits exclude 0 exactly when p.adj <= alpha.
7. varcomp bootstrap: `nboot` a positive whole number; no valid draw: p NA with a note; the label says "B draws (k
   failed)" and "stopped early" only when the stopping rule stopped it. Tests with an injected mapper.
8. Workers: packages by the fit's engine (`R/vc-test.R`, `R/permglmm.R`); the cluster is stopped when a worker
   cannot load one. Test: the Windows branch emulated on Linux with a missing package: clear error, no open
   connections.

Block 3, tests and CI:
9. Version-proof tests: `pm_gam_vcomp_matrix()` in `test-equation-e2.R`; the glmer -2 log L compared with the
   saturated constant added when lme4 leaves it out; the LaTeX test skipped when `kpsewhich` cannot find booktabs,
   multirow or threeparttable.
10. CI: an R 4.4 job and a Windows job with hard dependencies only; the timing gate compares unrounded ratios and
    reports a call failing on both sides.

Block 4, speed (numbers unchanged: snapshot of the 52 calls at tolerance 0, or 1e-12 where a sum is reordered;
`dev/benchmarks.R`). Whole calls profiled here (lm, 4 blocks; one core):

| Call | Time | Where |
|---|---|---|
| raw permlist (199 refits), 50 means, westfall | 7.24 s | `pm_perm_tstats()` 93% |
| the same with the diagonal only | 0.69 s | pairs identical at tolerance 0 |
| 200 means, adj none | 1.73 s | `pm_compare_sed()` 38%, `pm_pair_table()` 35%, `pm_families()` (QR rank) 34% |
| 100 means, tukey | 0.35 s | `pm_adjust_p()` 37% |
| lmer KR, 100 means | 0.39 s | `pm_kr_ddf()` 24% |

11. `pm_perm_tstats()` by `rowSums((rK %*% V) * rK)` (done with Block 2, same file); Wald F of raw refits only
    when a joint test is asked for.
12. `pm_families()`: the rank of L only for Scheffe (the only method that uses it).
13. Pair estimates and SEs by index (`pm_pair_index()`: V[j,j] + V[i,i] - 2 V[i,j]) where the pairs are plain
    differences of means; the dense contrast rows stay where a pair needs its own row (KR df, common-support pairs,
    aliased rows).
14. mvt: the family size checked before the pair correlation is built; with `atvar`, one correlation per family.
15. Then profile the other candidates of the review (semireg trace, ordinal quadrature, Bayesian probabilities,
    `se_ranef()` solves) on representative fits; change only what a profile shows.

## The fuller report (pasted by the maintainer, same review): extra points

| Point | Checked here | In the plan |
|---|---|---|
| A record per resampling test (requested, valid, failed, stopped early and why) | permmodels/bootmodels keep `nperm` and `failures`; the varcomp bootstrap keeps neither | Item 7 widened: one record, `pm_resample_record()`, in every resampling result |
| One result constructor and validator | Agreed as a validator, not a new constructor: the result classes stay | Item 1 becomes `pm_check_result()` (row keys, `vcov()` names = mean rows, non-estimable rows NA on every scale, scale labels) at each front end's final assembly; the conformance tests run it on every class |
| Estimand of the means and of the comparisons recorded separately | Holds (only `average` and `weights` now) | Item 5: `settings$estimand` (means; comparisons) and the labels read from it |
| Bayesian class probabilities: medians need not sum to 1 | Holds (each draw sums to 1; the row of medians 0.9966) | New item: a note only when a row's medians visibly differ from 1; no posterior means added unless asked |
| Slurm: workers within the allocation | No `SLURM_CPUS_PER_TASK` or core check anywhere | Optional Block 5: `ncore` capped at the allocation with a message; the Freedman-Lane refit mapper made once per call; `dev/bench-workers.R` for the maintainer's cluster (1, 2, 4, 8, 16 workers, BLAS threads 1). Default stays 1 |
| Pair differences by index, rank only for Scheffe, F only when joint | Holds by reading | Block 4: rank and F made lazy (exact, cheap); pair indexing only after the whole call is profiled at 50/100/200 means |
| 482 `inherits()`, about 23 direct S4 slot reads | Counts hold | No refactor for its own sake; a repeated decision moves into a method only when a change touches it |
| Machine-readable compatibility matrix | The conformance helper has the classes | Deferred (could be generated from the helper later) |

## Outside-check answers (two AIs, 2026-12-21), tested here

| Q | Answers | Tested here | Consequence |
|---|---|---|---|
| 1 exact p = b/B | Yes (both) | Holds: the identity is one of the B, so b >= 1 | Item 6 as planned |
| 2 limits at the k-th largest, k = floor(alpha B) | No (both): the (k+1)-th | Holds: 2000 random tie patterns, k-th disagrees with p <= alpha 4 times (B = 720) and 23 (B = 120), (k+1)-th never. The sampled rule now in `pm_perm_crit()` (k-th, k = floor(alpha (B + 1))) never disagrees with (b + 1)/(B + 1); the question was wrong, not the code | Item 6: exact limits at the (floor(alpha B) + 1)-th largest; one index for both, floor(alpha (B + !exact)) + exact |
| 2 (extra) tie convention | p rounds |t| to 6 decimals, the limits use unrounded values | Holds by reading `pm_perm_maxT()` / `pm_perm_crit()` | Item 6: the critical value from the same rounded statistics; test at a tie |
| 2 (extra) p.adj floored at the raw p, limits from max-T only | Can disagree when the floor binds | Cannot bind when raw p and max-T come from the same draws (T_hb <= M_b); can with Freedman-Lane, whose raw p comes from one reduced model per row and max-T from one for the family | Item 6: check the Freedman-Lane case; if the floor binds, the limits say so or use the same reduced model |
| 3 ratio differs whenever cells differ | No (both): equal when A_A/G_A = A_B/G_B, e.g. an additive model with shared weights | Holds: a proportional Poisson example gives 1/3 both ways | Item 5 unchanged (the label says which estimand); the note must not claim they always differ; tests with a proportional and a non-proportional case |
| 4 X b = `fitted(level = 0)` shows changed data | Qualified (both): rows aligned by `na.action`, `model$contrasts`; a mismatch has several causes; a changed response is not seen | Holds: aligned, 0 difference for lme and gls (`na.omit`, `na.exclude`). `offset()` (one answer): nlme 3.1-170 refuses it in lme and gls, so no case. y = fitted0 + resid0 also holds exactly and catches a changed response | Item 2: compare X b (with `model$contrasts`, rows of the fit) and y - fitted0 - resid0; the stop lists the causes (data, row order, subset/NA rows, contrasts, data-dependent bases), not "the data changed" |
| 5 zero valid draws: undefined | Yes (both) | Holds | Item 7 as planned (NA, record of requested/valid/failed) |
| 6 KR pair variance A[j,j] + A[i,i] - 2 A[i,j]; df needs the pair's row | Yes (both) | Holds: unbalanced Oats, 66 pairs, SEs equal to 4e-15; df 42.3 for a pair whose means have 18.3 and 15.9 | Item 13: SEs by index where the pair is a plain difference; df from the pair's row; common-support pairs keep their own row |
| 7 only Scheffe needs the rank | Yes (both) | Holds: `f$r` is read only by the scheffe lines of `pm_adjust_p()` and `pm_adjust_crit()` | Item 12 (also the eager rank in `contrastmeans()`, `R/contrastmeans.R:260`) |

## Questions for an outside check

Answered by two outside AIs on 2026-12-21; tested in the table above.

1. Check: with a complete enumeration of B index permutations (identity included), is the single-step max-|t|
   p-value #{b: max_i |t_ib| >= |t_obs|}/B, with no +1?
2. Check: for that enumeration, do limits at the k-th largest permuted maximum, k = floor(alpha B), exclude 0
   exactly when that p-value is <= alpha?
3. Check: with `average = "response"`, does exp(difference of model-scale means) differ from the ratio of the
   averaged response means whenever the averaged cells differ?
4. Check: for lme and gls fits, does X b rebuilt from the fit's data equal `fitted(model, level = 0)`, so that a
   difference shows the data changed?
5. Check: is a parametric-bootstrap p-value from zero valid draws undefined rather than 1?
6. Check: with the Kenward-Roger adjusted covariance A of the means, is the adjusted variance of mean j minus mean i
   A[j,j] + A[i,i] - 2 A[i,j], while its df still needs the pair's own contrast row?
7. Check: among Tukey, mvt, Bonferroni, Holm, Sidak and Scheffe adjustments, does only Scheffe need the rank of the
   contrast matrix?
