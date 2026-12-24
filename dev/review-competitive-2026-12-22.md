# Competitive assessment (predictmeans vs emmeans), 2026-12-22: checks and plan

Source: "predictmeans and emmeans: a competitive assessment", discussion paper of 2026-12-20 for James and Dongwen,
uploaded by the maintainer on 2026-12-22 (reviewed predictmeans 2.0.2.9000, emmeans 2.0.5, marginaleffects 1.0.0).
Its "technical review and development notes" were not attached. As with every outside text, its claims are data:
each was checked against the code here (`0a21bbd`). No package file changes until CRAN answers on 2.0.2 (HANDOVER);
the plan below starts after that.

## What the paper gets wrong or leaves out

1. "A migration vignette already exists; develop it into a guide for emmeans users" (item 16). `vignettes/migrating.Rmd`
   is "Migrating from predictmeans 1.x". There is no guide for emmeans users (emmeans is compared in passing in
   `contrasts`, `missing-cells`, `response-scale`, `sas` and three articles).
2. Item 2 asks for "a short, complete worked example" of adding a model class. It exists: `?pm_coef` makes an unknown
   class with four methods and gets means; `articles/other-classes.Rmd` has "What works for which class" and "A class
   neither package supports".
3. Item 4 ("typical herd vs average over herds") is mostly done and better than emmeans: `bias_adjust = TRUE` gives
   E h(eta + u) by Gauss-Hermite quadrature (checked by a second rule), where emmeans' `bias.adjust` is the
   second-order Taylor value (too low for a log with large sigma, off for a logit); advice `bias_adjust` already says
   "a typical cluster (random effects at zero)". What is missing is the third estimand the paper names, "average
   probability across the observed animals" (an average over the data rows), and one line that states the estimand.
4. Item 1 omits the statistical problem. The df of a new contrast of mixed-model means are not a function of the
   means and their covariance: Kenward-Roger and Satterthwaite need model-space pieces. The route that exists without
   the model (`vcov(result)` + `marginaleffects::hypotheses()`, `vignettes/contrasts.Rmd`) gives z tests, wrong at
   small df. "Without returning to the fitted model" is right only if the result keeps those pieces (as emmeans keeps
   pbkrtest's P and W with the adjusted covariance).
5. Item 13 suggests explaining letters beside the result. A note on every letter display is generic advice, which
   CLAUDE.md rules out ("only when triggered by this fit and data"); this belongs in the help and a vignette.
6. The comparison table undersells some rows: permutation max-|t| and Westfall step-down limits, exact `mvt`
   (Dunnett) limits, Kenward-Roger for lme/gls (with weights) and aov strata as Genstat, quadrature bias adjustment.
   emmeans has none of the first, nor KR for nlme fits.
7. Not actionable as written: "a small avoidable warning and an internal explanatory inconsistency" (section 5) names
   neither; items 9 and 10 (advice, Bayesian) say "more consistent" without a case.
8. Item 20 (interactive interface) conflicts with "keep dependencies few"; if ever, a separate package.

## Claims checked

| Item | Claim | Checked here | Verdict |
|---|---|---|---|
| 1 | Build further comparisons on saved means | `vcov.predictmeans()` and `coef()` exist; `contrastmeans()` needs the model; no df pieces stored | Gap (df design: plan C1) |
| 2 | Worked example for new classes | `?pm_coef` example; `other-classes` article | Done (link it better) |
| 3 | ASReml, sommer, GEE, survey | Probed (`dev/check-gee-survey.R`, geepack and survey installed here): `geeglm` and `svyglm` inherit `glm`, so they take the native glm route, not emmeans (`?pm_coef` wrongly lists `geeglm` under emmeans). Means, robust SEs and df equal emmeans for a gaussian GEE (dietox) and a stratified `svyglm` (apistrat); binomial GEE: df Inf here, 2145 in emmeans. But `weights = "proportional"` on the survey fit gives sample shares (596.33, 670.66), emmeans population shares from the survey weights (600.74, 675.08) | Gap (A0); doc fix (E1) |
| 4 | Say whose mean | `bias_adjust` advice and `pm_back_label()` exist; no estimand line; no row-average estimand | Partly done (B2, B3) |
| 5 | Custom weights; population averaging keeping relationships | `weights` = five schemes only (`match.arg`); `cov_reduce = "average"` keeps the covariates' joint profiles but crosses them with every factor cell | Gap (B1, B2) |
| 6 | Common comparisons without matrices | `contrast_family()`: emmeans' pairwise, trt.vs.ctrl, consec, poly, eff, del.eff, with `by`; no interaction contrasts | Mostly done (C2) |
| 7 | Choose the family | `atvar` in predictmeans; `contrastmeans()` adjusts all rows as one family even with `contrast_family(by =)` (`pm_families(rep("all", nr))`, `R/contrastmeans.R:260, 288`) | Gap (A3) |
| 8 | Effect sizes; one-sided | logit pairs give odds ratios only, no difference of probabilities; no standardised difference; `equivalence = c(-d, Inf)` already gives a non-inferiority p (`p.equiv`, checked) but is not documented or labelled | Gaps (A1, A2, F1) |
| 11-13, 17, 18 | Workflows, gallery, letters, question index, reporting | `overview` article has "Where each task is shown"; `pm_publish()`, `pm_figure()`, `tidy()` exist | Docs (D) |
| 14 | Validation visible; coverage simulations | SAS/Genstat/emmeans checks in tests and `vignettes/sas.Rmd`; permutation and missing-cell simulations exist; no KR coverage study | Docs + one simulation (D5) |
| 15 | No speed claim without a study | README makes no speed claim against other packages | Holds; low priority |

## Plan (after CRAN answers; one block at a time, the maintainer's order)

Each change: an outside reference (emmeans, marginaleffects, a hand calculation or SAS), the snapshot of the 52 calls
unchanged unless intended, advice only where triggered, NEWS/dev log/O16.

**A. Small and exact (first).**
- A0 Survey fits (a number that changes): with `svyglm`, `weights = "proportional"`, `"outer"` and `"cells"` count
  the survey weights (each row stands for that many population units: the rule `?Kmatrix` already states for
  trials and case weights), so the means are population means; `settings$weights_by = "survey weights"`.
  Reference: emmeans (600.7431, 675.0766 in `dev/check-gee-survey.R`) and `survey::svyby()` on the same grid.
  Precision weights of `lm`/`glm` stay rows: they say how precise a row is, not how many units it stands for
  (emmeans counts them as frequencies too: checked on a weighted `lm`, 1.66002 vs 1.68856 with row counts). **Done 2026-12-22** (`pm_freq_w.svyglm()`).
- A1 Differences on the response scale: for each pair, the difference of the back-transformed means with its
  delta-method SE and limits (probability, count), next to the ratio columns; average = "link" and "response" say
  which means are differenced. Reference: emmeans `regrid()` then `pairs()`; marginaleffects `comparisons()`. **Done 2026-12-22** (pairs of `predictmeans()`; `contrastmeans()` and Bayesian pairs not yet).
- A2 Non-inferiority: document `equivalence = c(-d, Inf)` / `c(-Inf, d)`, label the result "non-inferiority" (one
  one-sided test, not TOST), test against a hand t. **Done 2026-12-22.**
- A3 `contrastmeans()` families by group: carry the groups of `contrast_family(by =)` (or a `by` argument) into
  `pm_families()`, so adjustment and simultaneous limits are within each group, as `atvar` does; print says the
  family ("within each Variety: 3 families of 2"). **Done 2026-12-22** (the groups of `contrast_family(by =)`; no `by` argument added).

**B. Whose mean (the paper's main theme; the biggest effect on reported numbers).**
- B1 Custom weights: `weights` also takes a named numeric vector or data frame of weights for the combinations
  averaged over (e.g. the intended share of each site), normalised, recorded in `settings$weights`. Reference:
  emmeans with numeric weights; K by hand. **Done 2026-12-22.**
- B2 Average over the observed rows: each mean = the average over the data rows of the prediction with the focal
  factor(s) set to that level, each row keeping its own other factors and covariates (G-computation). Linear in beta
  on the link scale (K = column means of the counterfactual X), so SEs and df come from the existing engine; with
  `average = "response"` the back-transformed rows are averaged. GLMMs: random effects at 0 (typical) unless
  `bias_adjust`. Reference: emmeans `counterfactuals`, marginaleffects `avg_predictions(variables = )`. **Done 2026-12-22** (`weights = "rows"`).
- B3 One estimand line per result (planned as item 5 of the 2026-12-21 review, not done): `settings$estimand`, e.g.
  "mean of yield for a typical block, averaged over Variety with equal weights, covariates at their means"; printed
  once, used by `pm_publish()` notes. **Done 2026-12-22** (`predictmeans()`; `pm_estimand()`).

**C. Build on a result (convenience; exact df is the condition).**
- C1 `contrastmeans()` (and `pm_joint()`) accept a predictmeans result: settings reused; df exactly as from the model.
  The result keeps a compact df basis in the space of its m means: for KR, K Phi K', K Phi_A K', the r matrices
  K Phi P_i Phi K' and W (every KR term for L = C K is a product of these; pbkrtest's `Lb_ddf()` uses the same
  pieces in coefficient space); for Satterthwaite the r matrices K (dPhi/dtheta_i) K' and A; else the df rule.
  Size m x m x r, checked before it is made. A result without it (older results, foreign classes) stops with
  "pass the model", never z tests. Check: identical to `contrastmeans(model)` at 1e-10 for lm, lmer (KR, S), lme,
  gls, glmer, gam, also after `saveRDS()`/`readRDS()`. **Done 2026-12-22**, with the pieces kept in coefficient space
  instead (`attr(result, "df_basis")`, `R/df-basis.R`: K, beta, Phi, and Phi_A with P and W, or lmerTest's pieces;
  p x p x r, at most 5e5 numbers): L = C K then goes through the model path's own df functions (`pm_kr_ddf()`,
  `pm_kr_ftest_parts()`, `pm_satt_ddf()`, `pm_satt_ftest()`), so no second formula exists. Kept only when it gives
  the result's own df of a mean; inner-outer df (GLMMs) keep the df of each coefficient (`pm_io_row_df()`).
  Results stop ("pass the model") with means over empty cells, permutation, Bayesian and class-specific df
  (`pm_df()` methods: mmrm, ...).
- C2 Interaction contrasts: `contrast_family(interaction = c("poly", "pairwise"))` (a comparison of comparisons:
  do the dose trends differ between varieties?). Reference: emmeans `contrast(interaction = )`. **Done 2026-12-22.**

**D. Documents (articles can be drafted in `dev/` now).**
- D1 "For emmeans users": each common emmeans call and its predictmeans call, the numbers side by side, and where
  they differ on purpose (missing cells, KR for lme, quadrature bias adjustment, permutation). Drafted 2026-12-22 in
  `dev/drafts/emmeans.Rmd` (knits; every number computed by both packages): move to `vignettes/articles/` and list it
  in `_pkgdown.yml` after CRAN. Found while drafting (fix with it): `vignettes/response-scale.Rmd` says
  `bias_adjust = TRUE` is second order "as emmeans'" (it is exact by quadrature; `"taylor"` is emmeans' value);
  `vignettes/sas.Rmd` says observed and expected KR "agree in balanced designs" (Oats: 16.08144 vs 16.08186). **Done 2026-12-22**: `vignettes/articles/emmeans.Rmd` (Upgrading menu), with interaction contrasts, families by
  group and contrasts of a saved result; both sentences fixed.
- D2 Question index in the overview article ("Which treatment differs from the control?" -> one example each).
  **Done 2026-12-22** (16 questions, each with its call and the section that shows it).
- D3 Designed experiments from model check to table: RCB, split plot, alpha lattice, repeated measures, multi-site
  (the paper's unbalanced multi-site trial), spatial (exists); add only those missing. **Done 2026-12-22**: all exist
  (RCB and spatial: spatial article; split plot: Getting started, checking; alpha lattice: checking; repeated
  measures: overview; several sites with unequal entries: tree improvement 5.1); indexed in the overview.
- D4 Letters: in `?predictmeans` and a vignette, what a shared letter does not mean, with the forest plot of
  differences and `equivalence` as alternatives. **Done 2026-12-22** (`?predictmeans` value `group`, Getting
  started after the bar chart); the forest plot of pairs with `atvar` fixed on the way (rows repeated the level
  and the panels were side by side, unreadable: now rows name the levels compared, panels one above another).
- D5 Validation article: one table of every outside reference (method, reference, tolerance, test file), and a
  coverage simulation for KR in small split plots (with a variance component near zero); the permutation and
  missing-cell studies listed. **Done 2026-12-22**: `vignettes/articles/validation.Rmd` (31 rows of outside references, each checked
  against its test file; the simulation studies with their findings, including where a method fails). New cells
  `sp_4blk_wp_small`, `sp_4blk_wp0` of `dev/sim-df.R`: KR 4.4-5.3% with variance 0.1; at a true 0 the whole-plot F
  2.6% and the subplot t 7.0% (containment 0.9%, z 10.2%).

**E. Model coverage.** E1 `?pm_coef`: `geeglm` and `svyglm` take the glm route (they inherit it); `gee` goes
through emmeans; add both to the tests (`skip_if_not_installed()`, values of `dev/check-gee-survey.R`) and to the
class table of the `other-classes` article. **E1 done 2026-12-22**: geeglm and svyglm equal emmeans (means, SEs, df: 857 and 194); `gee` fits failed
(its `model.frame()` is a settings list, and no covariance method): now `pm_model_frame()` (`R/refgrid.R`) and
`R/adapter-gee.R` (robust.variance, z tests, as emmeans); `test-gee-survey.R`. Binomial geeglm: z tests (emmeans the
residual df 2145). E2 few clusters: a sandwich covariance (GEE, `vcov = ~ Block`) keeps the
residual df (857 for 72 pigs in dietox, as emmeans), too many when clusters are few; first a simulation of coverage
(CR1 with n - p, G - 1, normal), then an option or advice on the evidence. **E2 done 2026-12-22** (`dev/sim-cluster-df.R`, 2000 data sets per
row, clusters of 5, ICC 0.5): CR1 with n - p rejected 12.9 / 8.8 / 6.9 / 5.3% (6 / 10 / 20 / 40 clusters) for a
between-cluster treatment, with G - 1 6.9 / 5.8 / 5.5 / 4.8%, z worse than n - p; geeglm's sandwich worse still
(17.0% with 6, 10.8% with 10, 5.7% with 40). Decision: `vcov = ~ cluster` uses G - 1 df (`df_method = "residual"`
keeps n - p); GEE fits keep their df (= emmeans) with advice `gee_few_clusters` below 40 clusters. **E3**: a note
only; no adapter for sommer or ASReml until a user needs one. E3 sommer `mmer`: adapter cost; ASReml
only with the maintainer's licence. An adapter only when a user needs one (CLAUDE.md rule for scam, gss, ...).

**F. Later.** F1 standardised differences only with an explicit SD (residual, total, or a named component) and its
uncertainty, as emmeans `eff_size()`; **F1 done 2026-12-22**: `pm_eff_size()` (`R/eff-size.R`), = emmeans at 1e-10 (lm), SEs at 1e-6 (lmer KR); df of the differences (emmeans gives the means' df after regridding, 6.8 vs 45 in a split plot); F2 timings against emmeans on realistic workloads (before any speed claim); **F2 done 2026-12-22** (`dev/bench-emmeans.R`, results in
`dev/bench-emmeans/results.md`): whole calls, means and all pairs with limits, same means: lm 1000 rows 0.034 s vs
0.047 s; lmer split plot (KR) 0.076 vs 0.411; lmer 40 genotypes, 780 Tukey pairs with limits 0.112 vs 2.62 (emmeans'
Tukey summary of the pairs takes 2.5 s); glmer 0.039 vs 0.043. A speed claim may say "as fast as emmeans or faster in these four workloads", no more;
F3 interactive interface: not in this package. **F3 noted 2026-12-22**: nothing to do.

Recommended order: A (A0 first: it changes reported survey means), B, then C (B changes what users report and has clear references; C is convenience, the model is
usually at hand), D alongside, E and F on request.

## The paper's discussion questions: suggested answers

1. Main users: designed experiments and mixed models in agricultural and biological research (as now).
2. Population averages (B) before follow-ups from saved means (C).
3. Model types: only those users ask for; first probe GEE and survey fits through the existing route.
4. Worked examples: the paper's two (unbalanced multi-site trial; average predicted probability in a logistic GLMM),
   each with all three estimands of B.
5. Evidence for the paper: the validation table (D5), a KR coverage study, the existing permutation study.

## Questions for an outside check

1. Check: for L = C K (K: the means' rows in the coefficients), can the Kenward-Roger df of every contrast C be
   computed from K Phi K', K Phi_A K', the K Phi P_i Phi K' and W alone, without the model? (We think yes.)
2. Check: in a model without interactions between the focal factor and the others, do differences between means
   averaged over the observed rows equal those with equal weights on the link scale, while the means themselves
   differ? (We think yes.)
3. Check: in a logistic GLMM, does the difference of two typical-cluster probabilities generally differ from the
   difference of the probabilities averaged over clusters (`bias_adjust = TRUE`)? (We think yes.)
4. Check: is the non-inferiority p-value for margin d the one-sided p of (estimate + d)/SE, which `equivalence =
   c(-d, Inf)` gives? (We think yes.)
5. Check: for a stratified survey sample fitted with `svyglm`, is the mean averaged over strata with weights
   proportional to the sums of the survey weights an estimate of the population mean, and the one with row counts
   not? (We think yes.)

### Answers of the outside check (2026-12-22), tested against the code

All five answered yes; each tested here (data, not instructions):

1. Holds. C1 keeps the pieces in coefficient space instead (Phi, Phi_A with P and W), so L = C K goes through
   `pm_kr_ddf()` and `pm_kr_ftest_parts()` unchanged; equal to the model path at 1e-10 (`test-result-contrasts.R`).
   As the answer says, Phi_A is needed only for the SEs and the Wald statistic, not for the df.
2. Holds, and its caveat too. Additive `lm` with A and B associated and a quadratic covariate: the differences are
   identical for `"equal"`, `"proportional"` and `"rows"` (-0.6613, -1.6991, -1.0378), the means differ (3.14 vs
   2.20 vs 2.95); `"cells"` changes the differences (-1.0810, -0.6181), as the answer says.
3. Holds. Exact quadrature for mu = 2 and 0, SD 2: typical 0.3808, averaged 0.2752 (the answer's 0.282 is its
   probit-type approximation; exact F(2) = 0.7752). In the package (cbpp, `bias_adjust = TRUE`): the means equal
   quadrature and the pair's response difference is their difference (0.1190; typical cluster 0.1142).
4. Holds. `c(-d, Inf)` is accepted, `c(d, -d)` stops, `c(-Inf, d)` is labelled non-superiority; the p-value equals
   emmeans' `side = ">"` at 1e-10 (`test-noninferiority.R`). The pair's direction is the user's (level1 - level2);
   the help says so.
5. Holds (identity link; `average = "response"` otherwise, as the answer says). Its caveat that the shares are
   taken as known, so the SEs leave out their sampling error, was not in the help: added to `?Kmatrix` (weights).

### Second outside review (2026-12-22, of commit 13d6ef1), tested against the code

Its five verdicts agree with the section above; its extra claims and suggestions:

- Holds, fixed: `svyglm` fits warned "residual degrees of freedom in object suggest this is not an lm fit"
  (`summary.lm()` sees survey's design df, 194, not n - p = 196; the df used were right, = emmeans). Now
  `pm_model_df.svyglm()` reads `df.residual`; test in `test-gee-survey.R` (no warning for each weighting and a
  quasibinomial fit).
- Holds, test added: additive model, equal / proportional / rows weights give the same link-scale differences and SEs,
  the means and the response-scale differences differ, cells changes the differences (`test-rows-average.R`).
- Holds, doc: `bias_adjust` SEs take the variance components as known (added to `?predictmeans`); the help never says
  averaging attenuates differences (in cbpp they grow).
- Already documented: equivalence margins are on the scale of the comparisons, `p.equiv` is not adjusted for
  multiplicity (`?predictmeans`, `equivalence`).
- Holds, done in `f113c57` (Rule 1 review finding 12): keep the KR pieces in mean space when m < p: every quantity is a function of
  L Phi L', L Phi P_i Phi L', L Phi_A L' and L beta with L = C K, so D_i = K Phi P_i Phi K' (r m^2 numbers instead of
  r p^2) gives the same df; the rank of a contrast set still from C K (K is kept, m x p). Fewer results over the
  5e5 limit. Same for Satterthwaite's Jacobians. Needs: `pm_kr_ddf()` / `pm_kr_ftest_parts()` taking Phi P_i Phi
  directly; snapshot and test-result-contrasts unchanged at 1e-10.
- Proposals for later (the maintainer's choice): survey-weighted row standardisation (`weights = "rows"` with the
  survey weights, for covariates and non-identity links); SEs that include the sampling error of estimated survey
  shares; response-scale equivalence margins.

### Rule 1 review of 90f156e..bed8cc9 (15 findings), 2026-12-22

Fixed: 1 response-scale pair limits from the response difference's own df (`response.df` when it differs) and
simultaneous only for Bonferroni/Sidak; 2 `vcov = ~ cluster` / HC only for lm, aov, glm, negbin (else a stop);
3 `weights = "rows"` counts cases, trials and survey weights; 4 estimand line with `bias_adjust` and random slopes;
5 a numeric `df_method` in `pm_joint()` and in `contrastmeans(joint = TRUE)`; 7 clusters counted from rows of
weight > 0; 8 a joint test with a singular covariance stops with the rank; 9 survey SE wording with the checked
apistrat numbers (5.3% and 6.8% smaller than `svyby()`, domains of 87 and 113 schools); 10 validation article no
longer says Kenward-Roger holds 5% in every design; 11 precomputed vignettes and articles rebuilt; 12 mean-space
basis (20 means of 120 coefficients: 0.69 MB -> 0.06 MB, whole call 0.31 s both, df equal to 1e-12); 13 Bayesian,
curve, slope and contrast results passed to `contrastmeans()`/`pm_joint()` stop with "pass the model";
14 non-inferiority notes name the direction; 15 advice wording (11% for 10 clusters, no dev/ path in `?advice`).
Answered: 6 clusters - 1 df also for glm: simulated (`dev/sim-cluster-df/results.md`: Poisson, 6 clusters, z 17.2%,
G - 1 9.0%; binomial z 13.5%, G - 1 5.8%), so it stays.

### Third outside review (2026-12-22, of the five updates and the mean-space proposal), tested against the code

- Holds, fixed: a `svyglm` with more coefficients than design df (apiclus1, 15 PSUs, 17 coefficients: df.residual
  -2) gave z tests without a word; now a stop naming both numbers (`pm_model_df.svyglm()`, test in
  `test-gee-survey.R`).
- Holds, test added: on the Poisson (log link) fixture response-scale ratios are equal across equal / proportional /
  rows weights while response differences differ (`test-rows-average.R`).
- Holds, already tested: `equivalence = c(-d, Inf)` and `c(-Inf, d)` pass the check (`pm_equiv_margins()` rejects
  only two infinite ends; `test-noninferiority.R`).
- Holds: Phi and Phi_A are projected separately (A1, A2 and the df from K Phi K', the Wald statistic from K Phi_A K');
  every D_i comes from the same P_i, so one sign convention.
- The cbpp attenuation remark agrees with the help (no claim of attenuation). The survey proposals stay with the
  maintainer.
- Found while checking: the estimand line read an unnamed `covariate = 0.5` as no covariate given ("covariates at
  their mean"); fixed in `f113c57`.

### The three proposals, done (maintainer: "Do all three", 2026-12-22)

1. `weights = "rows"` with survey weights: already gave `survey::svypredmeans()`'s margins (finding 3 of the Rule 1
   review); test added against it (stratified and cluster designs, gaussian and logit, 1e-10).
2. SEs with the sampling error of the covariate mix (`R/survey-margins.R`): Korn-Graubard linearization with the
   covariance of its two parts (svypredmeans() drops it), or refits over replicate weights. Coverage
   (`dev/sim-survey-margins/results.md`): single means 73-83% before, 94-96% now. Checked against the written-out
   formula (1e-10) and a jackknife refit (1e-8). Pairs, contrasts and joint tests use it through one zero
   coefficient per mean. Not in `covariatemeans()` and `pm_slopes()` (they hold the mix fixed, documented), nor for
   `"proportional"`/`"cells"` shares (still taken as known).
3. `equivalence_scale = c("comparison", "response", "ratio")`: ratios tested as their logs (identical p-values),
   response differences with their delta-method SE and own df; stops where the scale does not exist.

Questions for an outside check (these three):
- Check: is the variance of a Korn-Graubard predictive margin the design variance of the summed influence
  function w_i (h(x_i(a)'b) - mu_a)/W + D_a' IF_i(b), so that adding the two parts without their covariance (as
  svypredmeans() does) is an approximation?
- Check: for an identity link and an additive model, does the covariate part cancel exactly in the difference of
  two predictive margins?
- Check: is a TOST on ratio margins (0.8, 1.25) identical to a TOST on (log 0.8, log 1.25) of the log-scale
  difference?
- Check: is the delta-method TOST of a risk difference from a logistic model a valid non-inferiority test for
  large samples?

### Rule 1 review of a88a49e..9bea3de (survey margins, equivalence_scale): 12 findings, all fixed

1. Replicate designs with NA rows always fell back (replicate weights dropped twice): fixed, test against the
   complete-case design.
2. A default call was 40 times slower (grid of all combinations forced, n x p x m kept): each mean's rows now come
   from the label table, the linearization keeps n x m; n = 30000, 32 means: 8.1 s -> 1.8 s (0.3 s with the mix fixed).
3. Replicates looped in R: one product per mean; the fit's stored replicates used (`return.replicates = TRUE`:
   5.8 s -> 2.9 s for 200 bootstrap replicates, n = 5000, 32 means).
4. "Equal to svypredmeans()" held only with `average = "response"` or an identity link: NEWS and ?Kmatrix say so.
5. Fallback through `R/advice.R` (`survey_margins_fixed`).
6. Wrong stop wording (semireg, trans = I, reversed ratio margins): fixed; semireg takes ratio margins.
7. Ratio margins shown as logs in the Bayesian print; Bayesian ratio kinds: fixed.
8. Slow test skipped on CRAN.
9. Extra summary.glm() warning: svyglm's stored `naive.cov` used.
10. contrastmeans()/pm_joint() say what their SEs include (print, pm_publish), and carry the survey advice.
11. Shares of "proportional"/"outer"/"cells" taken as known: advice `survey_shares_fixed`.
12. (older) A level whose rows all have prior weight 0 gave another level's mean: estimability now from the rows
    with positive weight.

### Answers to the four questions (outside check, 2026-12-22), tested against the code

1. Full linearization vs svypredmeans(): holds. `pm_svy_margins()` passes cbind(IF_b, H) to `svyrecvar()`, so the
   cross terms are in; svypredmeans() adds the two parts. apiclus1, `api00 ~ stype + ell + meals`: SEs 20.8 / 38.6 /
   34.1 vs svypredmeans() 21.7 / 29.7 / 26.8 (the cross terms can raise or lower them).
2. Identity link, additive model: holds exactly. Pair SEs with and without the covariate part agree to 9e-16; with
   `stype:ell` they differ (ratios 0.993 / 1.000 / 0.998). "cells" does not apply (no covariate part there).
3. Ratio margins: holds for what predictmeans tests: the log of the comparisons, identical p-values. The caveat is
   real with `average = "response"`: the ratio column and the ratio margins are of the model-scale means (1.034 in a
   Poisson A*B example), not the ratio of the response means shown (1.058). The advice `ratio_model_scale` said so
   for the column; it now also says the ratio margins test those ratios (test in test-noninferiority.R).
4. Delta-method TOST of a risk difference: holds asymptotically; predictmeans uses the one-sided test for c(-d, Inf).
   Its caveat (skewed Wald statistic near 0 or 1, score tests such as Miettinen-Nurminen better there) is not flagged
   by any advice; now advice `rd_wald_few_events` (maintainer: "Add the advice"): fewer than 10 events or non-events
   in a level; simulation `dev/sim-rd-wald/` (5.6-9.9% at the 5% level below 10, 5.0-5.7% from 10 on).
   **Superseded 2026-12-23**: the test now uses profile limits (about 5% or less with few events too), the advice and
   its simulation are gone (`dev/sim-response-limits/`).

### Survey SEs for the share weightings, covariatemeans() and pm_slopes() (maintainer, 2026-12-22)

- `weights = "proportional"` and `"cells"`: each mean is sum_i w_i M_ia g_a(x_i) / sum w M (M: all rows, or those of
  the mean's own level for "cells"; covariates at their fixed reference value), so the shares' sampling error enters
  through the same influence function as "rows", w_i M_ia (g_a - mu_a) / sum w M + D_a' IF_i(b). One engine
  (`pm_svy_margins()`, rows of `Kmatrix()$rows_basis` with `within`). Equal to the written-out formula (1e-8) and to
  JK1 refits with each replicate's own fit and shares (1e-8, link and response scale).
- `covariatemeans()` and `pm_slopes()`: the same augmentation (`pm_svy_curves()`); slopes augment the means at
  at +- h together, so the slope's SE is that of the difference of the replicates' curves (1e-6).
- `"outer"` (a product of one-factor shares) still takes them as known: advice `survey_shares_fixed`.
- Found on the way: `pm_slopes()` could not find the data of any `svyglm` fit (`pm_get_data()` read `call$data`;
  now `model$data`).

Questions for an outside check:
- Check: for "cells" weights, is the influence function of a ratio mean sum w M g / sum w M equal to
  w_i M_i (g_i - mu) / sum w M (plus the coefficients' part)?
- Check: does the covariate-mix part cancel from a link-scale slope when the covariate does not interact with the
  factors averaged over?
- Check: with "proportional" weights and a fixed covariate value, is the mean's extra variance only that of the
  estimated factor shares?

### Rule 1 review of 94de282..e6abddd (advice clause, rd advice, survey extension): 12 findings, all fixed

1. Survey domains: weight-0 rows set the covariate reference value and pm_slopes()'s `at` (27.6 outside a domain
   with ell < 15): `pm_pos_weight_rows()` (R/Kmatrix.R) for reference values, the reference row and `at`.
2. `covariatemeans(contr = )`: settings, printed line, pm_publish note and survey advice now as for the curves.
3. Speed: the engine works on the distinct rows (variables a mean does not set); with fewer distinct rows than means
   the design variance is of indicator columns carried by T (exact, equal to the direct route to 1e-10, also
   post-stratified). apipop 6157 rows, 426 points: proportional/cells 1.9-2.3 s -> 0.5 s, replicates (100) 7.4-8.5 s
   -> 0.9 s, rows 3.6 -> 1.75 s (half of it inside survey::svyrecvar()); `dev/benchmarks.R` has a survey entry.
4. Memory: no n x m mask; peak 598 MB -> 139 MB; size check 2e7 with the route's own size.
5. "proportional" vs "rows": new advice `survey_covariates_fixed` names the covariates held at one value; the
   article other-classes no longer calls the proportional means population means.
6. Fallback advice says what to do (`attr(reason, "fix")`).
7. `survey_shares_fixed` given by contrastmeans() and pm_joint() ("outer") as the ?advice table says.
8. `rd_wald_few_events` only with whole-number events (not a continuous proportion).
9. ... counted per cell of the factors that share a model term with the term; simulation column fixed (table stands).
10. "proportional" in a domain without a level: the reference row now comes from a row with positive weight.
11. "NaNs produced" from summary.lm() on a saturated glm: silenced (only the df is used).
12. `factor(x)` in svyglm formulas (data from `model$data` in pm_recover_data()) and model terms `factor(x)`
    (names kept by `check.names = FALSE` and the count tables); a non-finite influence value gives NA, not 0.

Questions for an outside check:
- Check: is svyrecvar() linear in its columns, so that Var(Z T) = T' Var(Z) T holds exactly, also with postStrata?
- Check: should rows with prior weight 0 be left out of a covariate's reference mean in a survey domain?
