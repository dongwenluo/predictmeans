# Handover: predictmeans (state at 2026-12-03)

Read first: `CLAUDE.md` (the maintainer's rules and every decision already made), then this file, then
`AGENTS.md` (how to work here, testing traps). Look up details on demand in row **O16** of
`dev/predictmeans-2.0-plan.md` (one long row: every change, in order) and in `dev/NEWS-2.0-development.md` (the
full development log); don't read them in full. `NEWS.md` is the short release note for users; don't let it grow
into a log. Design notes for each block: `dev/review-*.md` (decisions agreed, then code).

The next sessions may be run by an AI other than Claude. Everything needed is in these files; nothing depends on
Claude-only tools except the review agent, whose checklist is in `.claude/agents/rule1-reviewer.md` and can be
followed by hand (see "How a block is finished").

## Repository and branch

- R package **predictmeans**, DESCRIPTION 2.0.0 (not yet on CRAN; see Open step 4). Maintainer: Windows 11,
  R 4.6.2, Positron, renv (`renv.lock` includes Suggests). Cloud sessions: R 4.6.2, all Suggests installed (brms,
  rstanarm, MCMCglmm, posterior, bayestestR, splines2 too). Run R with `RENV_CONFIG_AUTOLOADER_ENABLED=FALSE`
  (inside the repo renv would otherwise activate an empty library).
- GitHub `dongwenluo/predictmeans`, default branch `main`. Work goes on a branch and reaches `main` by pull
  request; CI on every PR: R CMD check (Ubuntu release/devel, "as on CRAN", macOS, Windows), pkgdown, timings
  (fails above 1.5 x the base's time). Merge only when all checks are green and the maintainer says so.
- **Working branch: `local-dev`** (pushed to GitHub with the splines blocks 1-10). `origin/main` is at `9f606b2` (the Bayesian
  block, PRs #64 and #65). `local-dev` is 37 commits ahead of `origin/main`, none in a pull request yet; the
  maintainer opens the PR:

  | commit | content |
  |---|---|
  | (next) | handover for a new conversation |
  | `262e727` | splines housekeeping: handover, smooth vignette row and gaulss example for multi-predictor gam fits |
  | `a62dd47` | final Rule 1 review of the splines branch: glmmTMB overall + vcov stops, lpK note, skip_on_cran |
  | `6f94ed1` | splines block 10: ziplss overall curves; `mean_type = "lp2"`, ...; multinom/mvn first predictor |
  | `04c48fa` | NAMESPACE: `pm_linkinv.gam` |
  | `e821200` | splines block 9: response-scale means of twlss, gammals, ziplss (`mean_type = "overall"`) |
  | `18d2092` | splines block 8: gam fits with several linear predictors gave wrong means (fixed) |
  | `05ddba4` | splines block 7: gam default covariance unconditional for non-gaussian families (maintainer's decision) |
  | `fc3402e` | splines block 6: `covariatemeans(vcov = )`; handover |
  | `4c352d3` | splines block 5: smooth vignette, user basis with a penalty, "Which spline, where" table |
  | `1ee0f89` | splines block 4b: `bs = "user"` with `xt$penalty`; empty-argument fix in formula walkers |
  | `d089582` | splines block 4: semireg ts/cc/cp = gam REML; `ti()` message; df of gam means studied |
  | `a338e10` | splines block 3: mgcv gam smooth types = `predict.gam()` (tests only) |
  | `dfff22f` | splines blocks 1-2: semireg means use `cov_reduce`; formula spline bases = `predict()`; `pm_basis_stable_check()` |
  | `9e7f35d` | AGENTS.md: renv autoloader off on the maintainer's machine via `~/.Renviron` |
  | `fb58cf3` | articles updated (maintainer): tree-improvement article, `workflow.png` (both copies), smooth vignette re-knit |
  | `4ef33a3` | handover after the plot style block |
  | `a888a5f` | plot style block (`dev/review-plot-style.md`): one style list, bar intervals cut at 0, plot() for every autoplot() class |
  | `615718b` | AGENTS.md: how generic R-package skills apply here |
  | `7e8bea8` | handover at 2026-12-02 night |
  | `d9985cf` | Rule 1 review of `a9e014b` (advice `ordinal_cell_average`, vglm vs emmeans), R CMD check NOTEs, examples |
  | `dfa92c8` | brms ordinal probabilities with an empty cell (fixture `brms-cumulative-empty.rds`) |
  | `88f620f` | SAS same-draws check: survival formulas on SAS's PROC MCMC / PHREG draws = SAS's summaries |
  | `1362c96` | block F: brms categorical(), MCMCglmm us()/idh() and ordinal (`dev/review-bayes-2.md`) |
  | `f3be0d9` | brms categorical() with random effects: `bias_adjust` by Gauss-Hermite |
  | `23fe861` | brms mixture(): overall mean, component means only for ordered components |
  | `d48c78e` | handover at 2026-12-02 evening |
  | `03bab13` | docs: R2 vignette short (article R2-GLMM is the home), overview a short tour, new article `semireg-examples` |
  | `fd334e9` | docs: predictmeans, resampling, missing-cells vignettes reordered; stale "no Bayesian fits" line fixed |
  | `6ecf4f3` | real-data examples checked against SAS PROC MIXED KR (`test-sas-agridat.R`) |
  | `9d85d14` | data `yates_missing`, `harvey_lsmeans`, `john_alpha` copied from agridat (MIT); no agridat dependency |
  | `cb4ad0a` | docs: contrasts, permutation and survival examples in one home each, links elsewhere |
  | `6a1a590` | docs: clear headings; tree-improvement headings by the book's example numbers |
  | `f5fa708` | survival article uses cmdstanr when installed; test suite, R CMD check and site build pass |

- Checks on `262e727` (Windows, `C:/R/win-library`, renv autoloader off): full suite 708 tests, 0 failures
  (NOT_CRAN=true, on `a62dd47`); R CMD check 0 errors / 0 warnings / 0 notes; `pkgdown::check_pkgdown()` clean.
  `dev/build-site.R` not run since `a888a5f` (the site builds in CI on the PR).
- Uncommitted: only the two `workflow.png` files (see "Pending with the maintainer" below).
- R on the maintainer's machine: `RENV_CONFIG_AUTOLOADER_ENABLED=FALSE` is set in `~/.Renviron`, so the console
  uses `C:/R/win-library` (every Suggests installed). renv's project library holds only a partial set. The docs block
  (`03bab13`..`f5fa708`) had no Rule 1 review, by the maintainer's decision (documentation only, except the three
  data sets and their SAS test).
- `AGENTS.md`, `CLAUDE.md` and `HANDOVER.md` are in the package root, excluded by `.Rbuildignore`; pkgdown
  publishes every top-level `.md`, so build the site with `dev/build-site.R`. Never add other private notes to
  the root.

## Open: next steps, in order

1. **Pull request** of `local-dev` into `main`: "open PR" when the maintainer says so; merge only on "all green,
   merge". Windows note: on the maintainer's machine brms compiles with cmdstanr only (`CMDSTAN` in `~/.Renviron`,
   outside the repo); `make-test-fits.R` and the survival article pick cmdstanr when it is installed, else rstan.
   Nothing machine-specific is in the repo.
2. **SAS same-draws check** — done (`88f620f`).
3. **Remaining Bayesian limits** — done (block F, `dev/review-bayes-2.md`). One documented limit stays, the
   maintainer's decision: MCMCglmm models with several responses (F4; in `?pm_draws` "What is not done").
4. **CRAN.** The 2.0.0 resubmission fixes are on `main`; `main` has grown a lot since (ordinal and categorical
   models, survival and Bayesian fits, heritability, variograms, ...). Decide: submit `main` as 2.0.0 (NEWS.md
   lists it all under 2.0.0) or bump to 2.1.0. Then win-builder R-devel (`devtools::check_win_devel()`), fill
   `cran-comments.md`, submit from the maintainer's computer.
5. **Paper** (plan Part C): `dev/paper/outline.md`; journal to be chosen (JSS or The R Journal).
6. **Piepho note** (`dev/sas/piepho-table6-note.md`): the maintainer checks tone and sends it.

Pending with the maintainer:
- `man/figures/workflow.png` and `vignettes/articles/figures/workflow.png` are modified in the working tree
  (changed 2026-12-03 11:13, not by the splines work): commit them if they are the maintainer's edits, else
  restore them. Left uncommitted on purpose.
- Optional spline items, not started (dev log "Splines block 3", "8"-"10"): `mean_type = "lp2"` in
  `contrastmeans()`, `pm_slopes()`, `pm_joint()`; gam soap film / sphere / mrf / shape-constrained smooths;
  adapters for scam, gss, SpATS, fields and brms smooths (only when a user needs one); rms `rcs()` and lspline
  tests (not in Suggests). None is a known wrong answer.

## The splines block (2026-12-03): where things are

Plan `.posit/assistant/plans/2026-12-02-0038-plan.md` (made with Posit Assistant; two outside AI reviews were
background only, each claim checked). Rule in CLAUDE.md ("Splines, build or reuse").

- **Three routes** (table in `vignette("smooth")`, "Which spline, where"): formula bases (`bs`, `ns`, splines2,
  `poly`) in lm/lmer/glmmTMB through `predvars` (`test-spline-bases.R`); `mgcv::gam()` smooths through
  `predict.gam(type = "lpmatrix")` (`test-gam-smooths.R`); `semireg()`/`semireg_tmb()` smooths
  (`test-semireg-formula.R`, `test-semireg-user-penalty.R`).
- **Fixed**: `cov_reduce` was ignored for semireg means (now `pm_semireg_means()` -> `pm_semi_design()` ->
  `Kmatrix()`); `x[, -1]` in a formula stopped `semireg()` (`pm_special_terms()`, `pm_coerced_vars()`).
- **New**: `pm_basis_stable_check()` (`R/Kmatrix.R`) stops a basis recomputed from the rows given (a wrapper
  without `makepredictcall()`); `xt$penalty` for `bs = "user"` (`pm_user_penalty()`, `R/semireg-smooth.R`; null
  space up to quadratic becomes fixed terms; = gam `bs = "ps"`, `m = c(2, 1:3)`); `covariatemeans(vcov = )` (e.g.
  `vcov(fit, unconditional = TRUE)` for gam; `predictmeans()` and `pm_slopes()` already took it).
- **Decided (maintainer, splines block 7)**: gam fits of non-gaussian families use `vcov(fit, unconditional = TRUE)`
  by default (`pm_vcov_gam_default()`, `R/vcov.R`; bam, gaulss-type and no-Vc fits keep `vcov(fit)`); residual df
  kept. Simulations in the dev log ("Splines block 4", "4b", "7"). Fixed in block 8: gaulss-type fits gave wrong
  means (all predictors' columns added); now the first predictor, advice `gam_first_predictor`.
  Block 9: response-scale means for twlss/gammals (exp) and ziplss (`mean_type = "overall"`, `pm_ziplss_overall()`).
  Block 10: ziplss overall curves in covariatemeans(); `mean_type = "lp2"`, ... for the other predictors; multinom
  and mvn had the gaulss fault too (fixed; single-predictor families identical to `05ddba4`). Every block had the
  Rule 1 review except 3 (tests) and 5 (docs); final review of the whole branch: `a62dd47`.
- **Not covered** (dev log): gam soap film, sphere, mrf, shape-constrained smooths, multi-predictor families;
  rms `rcs()` and lspline (not in Suggests); `ti()` in semireg (refused; use gam).
- **Lessons**: a wrapper returning an `"ns"` object fails inside `lm()` itself (splines looks it up by name);
  `for (a in as.list(e))` fails on the empty symbol, use an index loop; `predict.gam()` returns 1-d arrays
  (compare with `as.vector()`); emtrends' default step is too large for a slope reference.

## The plot style block (2026-12-02): where things are

Design note `dev/review-plot-style.md` (decisions, audit table, Rule 1 review findings).

- **One style list** `pm_style_defaults` in `R/plot-style.R`: every colour, alpha and width; no hex colour elsewhere.
  `pm_curve_style_defaults` is the subset that `plot_args`/`style` of curve plots accept. `pm_theme(base_size, open)`
  ends every ggplot (`open = TRUE` for bar charts). `pm_point_alpha(n)`, `pm_base_par()` (base graphics of
  `permlmer(plot = TRUE)` in `R/permlmer.R` and `R/permglmm.R`).
- **Tokens with a meaning**: `line` estimates (dark blue), `ref` the dashed red line of no difference (0.8 wide),
  `guide` grey residual/QQ/1:1 and median lines, `trend` orange smooths, `lsd` grey20 LSD/SED bar, `palette`
  Okabe-Ito with black fifth (orange, sky blue, yellow are below 3:1 on white; tested with colorspace).
- **Bar intervals cut at 0** (`pm_bar_clip()`, used in `autoplot.predictmeans()` for `type = "bar"` with `ci` or
  `comparison`): only when the compared bars share a sign (within each `atvar` level, else the whole plot); cut ends
  have no cap; caption wording in `pm_plot_cut_text()` (`R/advice.R`). Across signs a cut can hide an overlap.
- **plot() = autoplot()** for every class, through `pm_plot_via_autoplot(.object, ...)` (`.object`, because
  `autoplot.predictmeans()` has an argument `x`); `plot.pm_residplot()` = its print. `test-plot-methods.R` fails when
  a class gains `autoplot()` without `plot()`.
- Possible next step (not asked yet): autoplots for other results with plottable data (`pm_slopes`, `se_ranef()`,
  permutation results).

## The documentation block (2026-12-02): where things are

- Rule: each worked example has one home; other pages link to it. Homes: Oats split plot -> `predictmeans.Rmd`;
  checks -> `checking`; contrasts and `specify_contrast()` -> `contrasts`; permutation/bootstrap -> `resampling`;
  survival (incl. brms Weibull, section 6) -> article `survival`; R² examples -> article `R2-GLMM`; semireg
  examples -> article `semireg-examples`. The overview article is a tour with a "where each task is shown" table
  plus the ATP and Drug examples only.
- New data (in `R/data.R`, credit to agridat 1.27 / Kevin Wright, MIT): `yates_missing` (missing plots, no empty
  cell; in `missing-cells`), `harvey_lsmeans` (in `sas`), `john_alpha` (in `checking`). SAS reference:
  `dev/sas/pm-reference-agridat.sas` and its results PDF. Load with `data()`: the package has no LazyData.
- Help pane showed no vignettes because the dev build was installed without `build_vignettes = TRUE`
  (AGENTS.md now says so).
- Precomputed vignettes: re-knitting `smooth` changes only optimizer-level digits; don't commit that unless its
  source changed.
- Left from the duplicate inventory (small): `df_method` shown in both `sas` and `migrating`; the Drug GLM in
  `predictmeans`, `response-scale` and the overview; `migrating.Rmd`'s 480-line `smZ()` section could move to
  `smooth`. More agridat candidates (copy into data/ as above, check against SAS): gilmour.serpentine (spatial),
  kenward.cattle (repeated measures), beall.webworms (counts, zero-inflation), jansen.strawberry (ordinal),
  yates.oats / gomez.splitsplit (strata), pearce.apple (covariate), federer.diagcheck (augmented design).

## The Bayesian block (2026-11-30 to 2026-12-01): where things are

Design note `dev/review-bayes.md`; user docs `?pm_draws` (sections "What is done", "What is not done", "Accuracy
and checks") and the articles `vignettes/articles/bayesian.Rmd` and `survival.Rmd`.

- **Code**: all in `R/bayes.R` (about 1,700 lines). The fit is wrapped once by `pm_bayes_wrap()` (brmsfit,
  stanreg, MCMCglmm -> class `pm_bayesfit`: fixed formula, rows used, fit-time predvars, draws named as design
  columns, link, and the family parts `surv`, `cox`, `ord`, `zih`). `pm_inference()` has a posterior branch; the
  front ends (`predictmeans()`, `contrastmeans()`, `covariatemeans()`, `pm_slopes()`, `pm_joint()`, `varcomp()`,
  `R2_model()`, `survmeans()`, `pm_check()`, `residplot()`) call the `pm_bayes_*` functions; the others refuse
  Bayesian fits with a clear message. Other Bayesian classes: write a `pm_draws()` method (exported generic).
- **Summaries**: posterior median, posterior SD, equal-tailed limits (type-7 quantiles), probability of direction;
  simultaneous bands (Besag et al. 1995) and letters only with `adj`; ROPE with `equivalence`; joint region
  `p.contour` = (b + 1)/(S + 1). Back-transformation per draw (`pm_bayes_back()`); `bias_adjust = TRUE` averages
  over the random effects of each draw (`pm_bayes_popmean()`: Gauss-Hermite 31/61, trapezoid, then adaptive);
  random-effect variance at a row z' Sigma z per draw (`pm_bayes_zvar()`, one parser `pm_bayes_re(part =)`).
- **Families**: gaussian and GLM families; lognormal; Weibull/exponential/lognormal survival (time and hazard
  ratios, `survmeans()` conditional or marginal); `cox()` (hazard ratios, curves from brms' spline baseline,
  `pm_bayes_cox_base()`); ordinal cumulative/sratio/cratio/acat (latent means x'b - mean(thresholds); class
  probabilities per cell averaged over the other factors, `pm_bayes_probs()`); zero-inflated and hurdle
  (`mean_type = "overall"`: per grid cell with the family's inverse link, averaged over the cells on the response
  scale, zi/hu random effects integrated with `bias_adjust`; pairs are log ratios of overall means, on common
  cells when cells are empty: `pm_bayes_overall_tab()`, `pm_bayes_overall_pairs()`, `pm_bayes_zi_part()`).
  MCMCglmm: gaussian, poisson, two-class categorical (stored as "multinomial"), random intercepts; data must be
  given (`data =` or `fit$data <- d`); means at units = 0 are labelled as not the mean.
- **Tests**: `tests/testthat/test-bayes.R` (31 tests, about 200 expectations with the loops; all but one fast
  quadrature test start with `skip_on_cran()`), on saved fits in
  `tests/testthat/_data/brms-*.rds` (no Stan compilation in tests). The fits are made by
  `dev/bayes/make-test-fits.R`; run only the section you need (running the whole script refits and overwrites
  every fixture). References: emmeans' draws, `posterior_epred()`, `log_lik()`, bayestestR, `VarCorr()`,
  `performance::r2_nakagawa()` of glmmTMB held at a draw, `integrate()`, `survreg()`/`coxph()`, and the SAS run.
- **SAS reference (2026-12-01)**: `dev/sas/survival-bayes.sas` run by the maintainer; results
  `dev/sas/survival-bayes-results-2026-12-01.pdf`, summaries `dev/sas/survival-bayes-results.csv` (copy in
  `tests/testthat/_data/sas/`). LIFEREG log time ratios within 0.005, PHREG hazard ratios within 1.1%, PROC MCMC
  frailty-model S(t), marginal S(t) and medians within 4.5% (SAS's intercept mixed poorly, ESS 14).
- **Decisions of this block** (also in CLAUDE.md where general): median + equal-tailed interval; pd, no p-value;
  letters only with `adj`; brms/rstanarm/MCMCglmm in Suggests; class probabilities and overall means averaged over
  the cells on the response scale (native ordinal fits changed too: `pm_ord_class()` in `R/ordinal.R`, = emmeans).
- **Lessons** (avoid repeating): a sqrt link leaves the sign of each cell's linear predictor unidentified (chains at
  opposite signs, Rhat 1.8): test fixtures must converge (tests check Rhat); with an even number of draws the
  median averages two draws, so exp(median log ratio) and median(ratio) differ in the 9th digit (tolerance 1e-6);
  ape masks `varcomp()` when MCMCglmm is attached (tests use `predictmeans::varcomp`); a coefficient of an empty
  cell is not identified and shows a large Rhat that does not affect the means.

## Done since 2026-11-29 (before the Bayesian block), by area

Details and file names in O16; user-facing summary in NEWS.md.

- **2.1 Step A**: class ladders (varcomp, R², permmodels, residuals, coefficient tables, variance-test bootstrap)
  as internal generics; map in `R/adapter.R`; snapshots identical.
- **2.1 Step B**: classes without an adapter through emmeans' basis or marginaleffects' link Jacobian
  (`R/foreign.R`, advice `foreign_basis`).
- **2.1 Step C**: native mmrm (= SAS PROC MIXED Satterthwaite and KR-Linear) and betareg; C2: native coxph,
  coxme, survreg (= SAS PHREG/LIFEREG), `survmeans()`, survival diagnostics; article "Survival analysis".
- **2.1 Step D**: conformance matrix, 28 classes x 15 functions (`tests/testthat/helper-conformance.R`,
  `test-model-classes.R`; table in the other-classes article via `dev/conformance-matrix.R`).
- **semireg review** (`dev/review-semireg-2.md`, blocks 1-5) and the spatial article (Slate Hall, Genstat checks).

## Earlier work

See `dev/NEWS-2.0-development.md` and the plan's status table (rows O1-O17): ordinal and categorical models,
heritability, residvariogram, corAR1xAR1, anova of lmer (Type I KR), inner-outer df, CRAN pre-test fixes, ...

## How a block is finished (the maintainer's process, any AI)

1. Design note `dev/review-<topic>.md` with "Questions for an outside check" (yes/no claims); the maintainer
   agrees; then code, one step per message, related tests only.
2. Each change: NEWS.md line (right section), dev-log entry, O16 update, roxygen + `devtools::document()`.
3. Review against Rule no. 1: follow `.claude/agents/rule1-reviewer.md` (read-only review of
   `git diff <base>..HEAD`: correct with an outside reference, accurate, robust on edge cases and other classes,
   effective, explained), at most 15 findings, each confirmed by running code; fix or answer every finding.
4. R CMD check (NOT_CRAN=true) and `pkgdown::check_pkgdown()`; one commit; PR only when asked; merge only on
   "all green, merge", after checking the CI runs of the head commit.
5. References only from real runs (SAS/Genstat output files uploaded by the maintainer, emmeans, simulations);
   never values typed into chat; never commit the maintainer's research data.
