# Handover: predictmeans (state at 2026-12-02)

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
- **The Bayesian block is merged into `main`** (PR #64 from `claude/wizardly-gauss-gpqwr4`, then PR #65 back to
  `main`; head `7258073`). Local working branch: **`local-dev`**, level with `main` at handover except the review
  fixes of 2026-12-02 (below, not yet committed). Commits of the block, for reference:

  | commit | content |
  |---|---|
  | `12aa0bb`, `c5046b2`, `3357177` | Bayesian E1-E4: joint posterior region, brms cox / cumulative / zero-inflated / hurdle, random slopes, R² reference |
  | `8b7c2b6`, `952e305` | E6-E9: brms sratio/cratio/acat, modelled zi/hu, cox() survival curves, MCMCglmm |
  | `ae8072f` | E5: the 15 review findings of E1-E4 |
  | `d85e4c1` | the 12 review findings of E5-E9; SAS BAYES reference for the survival quantities |
  | `a9e014b` | class probabilities averaged over the cells (ordinal and Bayesian; the maintainer's decision) |

- Checks: R CMD check (NOT_CRAN=true, so the full test suite runs) Status OK on `ae8072f`, `d85e4c1` and
  `a9e014b` (the code head; the commits after it change only the handover files); `test-bayes.R`,
  `test-ordinal.R`, `test-categorical.R`, `test-ordinal-sas.R`, `test-model-classes.R`, `test-empty-cells.R`,
  `test-nested.R` pass on `a9e014b`; `pkgdown::check_pkgdown()` clean.
- `AGENTS.md`, `CLAUDE.md` and `HANDOVER.md` are in the package root, excluded by `.Rbuildignore`; pkgdown
  publishes every top-level `.md`, so build the site with `dev/build-site.R`. Never add other private notes to
  the root.

## Open: next steps, in order

1. **Review block of 2026-12-02 done** (Rule 1 review of `a9e014b`, by hand from the checklist), on `local-dev`
   (pushed): finding 1 fixed (advice `ordinal_latent_average` -> `ordinal_cell_average`), finding 2 fixed (vglm
   averaged probabilities and mean class against emmeans), finding 3 fixed (brms fixture
   `brms-cumulative-empty.rds`: probabilities over observed cells = `posterior_epred()`); R CMD check NOTEs fixed,
   stale `predictmeans(plot = FALSE)` removed from examples. R CMD check 0/0/0 before the last two commits (examples,
   fixture); run it once more in the cloud, then "open PR" from `local-dev` when the maintainer says so.
   Windows note: on the maintainer's machine brms compiles with cmdstanr only (`CMDSTAN` set in `~/.Renviron`, outside
   the repo); `make-test-fits.R` picks cmdstanr when `CMDSTAN` is set, else rstan. Nothing machine-specific is in the
   repo.
2. **SAS same-draws check (E4, part a)** — done 2026-12-02: predictmeans' survival formulas on SAS's PROC MCMC and
   PHREG draws reproduce SAS's own summaries (`tests/testthat/_data/sas/bayes-*`, test-bayes.R). Former text:
   upload the CSV files of
   `dev/sas/survival-bayes.sas` (`~/pm_sas_out/bayes_lifereg_draws.csv`, `bayes_phreg_draws.csv`,
   `bayes_mcmc_draws.csv`, `bayes_mcmc_summaries.csv`). Then read SAS's draws through a small `pm_draws()` adapter
   and test that predictmeans reproduces SAS's own derived quantities (time ratios, hazard ratios, S(t), medians)
   from the same draws, to the printed digits. Part (b), SAS's fits against the brms fits, is done (below).
   Note on percentiles: SAS's default (PCTLDEF=5) is R's `quantile(type = 2)`; predictmeans uses type 7.
3. **Remaining Bayesian limits** — block F done 2026-12-02 (brms categorical, MCMCglmm us()/idh() and ordinal; dev/review-bayes-2.md); brms mixture() done 2026-12-02 (overall mean; component means for ordered components); still open (documented limit, the maintainer's decision): MCMCglmm several responses. Former text: (documented for users in `?pm_draws` "What is not done", and in
   `dev/review-bayes.md` §5): MCMCglmm us()/idh() structures, several responses, ordinal (threshold) families;
   brms categorical and mixture families; correlated mu/zi random effects (`|ID|`) with `bias_adjust`; modelled
   shape/sigma of hurdle negbinomial/lognormal with `mean_type = "overall"`. Only on the maintainer's request.
4. **CRAN.** The 2.0.0 resubmission fixes are on `main`; `main` has grown a lot since (ordinal and categorical
   models, survival and Bayesian fits, heritability, variograms, ...). Decide: submit `main` as 2.0.0 (NEWS.md
   lists it all under 2.0.0) or bump to 2.1.0. Then win-builder R-devel (`devtools::check_win_devel()`), fill
   `cran-comments.md`, submit from the maintainer's computer.
5. **Paper** (plan Part C): `dev/paper/outline.md`; journal to be chosen (JSS or The R Journal).
6. **Piepho note** (`dev/sas/piepho-table6-note.md`): the maintainer checks tone and sends it.

No decision is pending with the maintainer at handover.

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
