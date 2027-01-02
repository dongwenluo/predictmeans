# Handover: predictmeans (state at 2027-01-01)

Read first: `CLAUDE.md` (the maintainer's rules and every decision already made), then this file, then
`AGENTS.md` (how to work here, testing traps). Look up details on demand in row **O16** of
`dev/predictmeans-2.0-plan.md` (one long row: every change, in order) and in `dev/NEWS-2.0-development.md` (the
full development log); don't read them in full. `NEWS.md` is the short release note for users; don't let it grow
into a log. Design notes for each block: `dev/review-*.md` (decisions agreed, then code).

The next sessions may be run by an AI other than Claude. Everything needed is in these files; nothing depends on
Claude-only tools except the review agent, whose checklist is in `.claude/agents/rule1-reviewer.md` and can be
followed by hand (see "How a block is finished").

## Status and next steps (2027-01-01): start here

The one list of open work; the sections below give branches, background and history. Whoever works here keeps it current.

**State.** 2.0.2 is on CRAN; `main` is at PR #101 (`1daaf64`, merged 2027-01-01, all 9 checks green on `5fad4f2`);
`local-dev` is there too; the cloud branch `claude/wizardly-gauss-gpqwr4` is active. In PR #98 (`7f8a163`, 2026-12-25): results independent of units, the dwreml adapter (means part),
lme4 >= 2.0 structured terms, `lmer()` variances just above 0, `lmer()` fits short of their optimum, `varcomp()`,
`se_ranef()`, `heritability()`, `R2_model()`, `anova()`, `df_term()`, `pm_check()`, `residplot()`,
`pm_fa()` and `pm_equation()` for dwreml fits; several responses (`lm(cbind())`, `vglm`, stacked `dwreml`);
`pm_publish()` tables of `heritability()` and `R2_model()`.
R CMD check of `029eb12` (without tests and PDF manual): 0 errors, 0 warnings, 0 notes. All 188 test files (13,000
tests) pass: the full run on the code of `a7e6e9a`, the 12 files related to the new tables on `029eb12`.

**In PR #101 (merged 2027-01-01, `1daaf64`).** `mmrm` fits beyond the means (`dev/review-mmrm.md`) and wrong results of
less common fits corrected (`dev/review-classes-3.md`, part A and section Review). Its CI found two more, fixed with
tests: a method not registered, and sequential F values that lost digits with raw years (`pm_inv_chol()`, `R/anova.R`).
Rule 1 review of `e7439f5..5fad4f2` (the fixes of the 15 findings and of the CI) done 2027-01-02: 7 findings, all
fixed with tests on the cloud branch, not in `main` yet (one is a wrong answer that came with PR #101: `R2_model()` of
100% for a glmmTMB dispersion model with random effects only). Next review: from `5fad4f2`.

**In PR #100 (merged 2026-12-30, `a080f28`).** Three guards against faults that come back (the maintainer: "Build
the guards"; CLAUDE.md, "Checks"): `test-code-rules.R`, `test-same-model-*.R`, a weekly R CMD check. What they found is
fixed: wrong SEs with a covariate far from 0 (raw years) or in odd units in `glmer`, `glmmTMB`, `polr`, `multinom` and
`aov(Error())` fits (`R/glmm-vcov.R`; also in 2.0.2), `clmm` stops, and smaller ones (dev log, 2026-12-30). Rule 1
review of `09fd1705..28756e5d` done (2026-12-30): 12 findings, all fixed with tests (five were wrong SEs given without a
word: `polr` with a dropped term or `model = FALSE`, `multinom` with ordinary covariates, `multinom` in `pm_equation()`,
the coefficients of `bootmodels()`; the guard itself passed with old faults planted, now it sees them). R CMD check
`--as-cran` of `dbee3e29` (without tests and PDF manual): 0 errors, 1 warning (one line of `test-equation-dwreml.R` from PR #98, corrected after it), 1 note (clock).
Its first CI run found results that depend on rounding (dev log, last entry: `glmmTMB`
dispersion at its limit, `glmer` variances of 1e-15, failed refits in `CookD()`), fixed in `f018e86d`. Rule 1 review of
`28756e5d..f018e86d`: 8 findings, 7 fixed with tests, 1 answered (two were wrong answers of `f018e86d` itself: small real
random effects set to 0, SEs too large with counts of 100,000 and more). CI of `f57f70cf` (Windows) then found an
SE 17% too small in a `glmmTMB` fit that had stopped short: fixed (`pm_tmb_inverse()`), all 206 test files pass.
Short Rule 1 review of `f018e86d..f9bca508`: no wrong SE of a mean, 6 findings (two were wrong decisions of `f57f70cf`
that a variance is not zero), all fixed with tests. Review of `f9bca508..401c833d`: no wrong number, 3 findings, fixed
(`247a82d`); all 9 CI jobs green on that commit, 206 test files (14,066 tests) pass.

**In PR #99 (merged 2026-12-29).** Contrasts and joint tests of `semireg()` / `semireg_tmb()` fits and
their results (`R/semireg-basis.R`, `test-semireg-contrasts.R`), semireg pairs over empty cells on common cells, and
`semipred(contr = )` for several contrasts of curves (`pm_sp_contrasts()`, `R/semipred.R`,
`test-semipred-contrasts.R`); df of response-scale differences of GLMM means corrected (`test-response-diff.R`);
advice `smooths_left_out` for results from `fit$semer` (`pm_advice_semer()`, `test-semireg-semer.R`) (2026-12-29).
Then the gaps of the list below: Satterthwaite df by default for `gam`, `bam`, `scam` fits with random effects
(`R/gam-random-df.R`), semireg means with weights and on the response scale, resampling and simulation of semireg fits
(`R/semireg-resample.R`), structured random terms in `pm_equation()`. Corrected on the way, wrong also in CRAN 2.0.2:
tests of smooths and random effects of binomial `semireg()` fits with `cbind()` and `semireg_tmb()` fits of
proportions with weights; `bootmodels()` of weighted `lmer` fits and of `glmmTMB` fits of proportions; quantile
residuals (`residplot()`, `pm_check()`) of `glmmTMB` fits of proportions. All 196 test files pass, R CMD check
(without tests and PDF manual) 0 errors, 0 warnings, 0 notes, Rule 1 review done (2026-12-29). After that review,
checks before the PR (the same model written in several ways; calls must not change the fit) gave two small fixes and
`test-fit-unchanged.R` (related tests only re-run); they are in the next review's range. CI then found, one run at a time:
- ties of refitted permutation statistics (`pm_perm_snap()`), and tests that passed only in the C locale, with every
  suggested package or on one machine (`bs = "fs"`): fixed;
- `p.adj` of a simulated band against the band between two draws (`pm_sim_padj()`; also in 2.0.2): fixed;
- lme4's stored deviance function reading freed memory (R 4.4; `pm_own_X()`; also in 2.0.2): SEs of
  `semipred(unconditional = TRUE)` of 5.9 instead of 0.85: fixed. An R 4.4 job is the one that shows such faults: keep it.

**dwreml adapter: done.** (`R/adapter-dwreml.R`, `test-dwreml.R`, evidence in
`dev/review-dwreml.md`)

| Function | dwreml fits |
|---|---|
| `predictmeans()`, `contrastmeans()`, `covariatemeans()`, `pm_slopes()`, `pm_joint()`, `Kmatrix()` | work, any variance structure, Kenward-Roger (first order) or Satterthwaite df |
| `varcomp()` | works, any variance structure (2026-12-25, `R/varcomp-dwreml.R`); no `test = TRUE`, no SEs with `vcm` |
| `se_ranef()`, predicted values of random terms (BLUPs) | work, any variance structure (2026-12-25, `R/ranef-dwreml.R`); SEs allow for the estimated parameters (default since 2026-12-25, as `lmer` and `lme`: `R/ranef-mse.R`); the total of `rr()` + `diag()`: `pm_fa()` |
| `heritability()` | works (2026-12-25, `R/heritability-dwreml.R`), also with `vm()` and AR1 x AR1; delta-method SEs, no `nboot` |
| `R2_model()` | works, both methods, any structure (2026-12-25, `pm_r2_parts.dwreml()`); a `units` term counts as residual |
| `anova()`, `df_term()` | work, types I, II, III, Kenward-Roger or Satterthwaite df (2026-12-25, `R/anova-dwreml.R`) |
| `pm_check()`, `residplot()`, `residvariogram()` | work, any structure (2026-12-25, `R/diag-dwreml.R`); the variogram has no envelope |
| `pm_equation()` | works (2026-12-25, `R/equation-dwreml.R`): any structure of `varcomp()`; `pol()`, `lin()`, `own()`, ... stop |
| Factor analytic summary, `pm_fa()` | works (2026-12-25, `R/fa-dwreml.R`, `R/autoplot-fa.R`): loadings, variance explained, OP, RMSD, effects by site, SEs that allow for the estimated parameters; biplot, PVE, stability and performance plots; `rr()` only, not `fa()` of ASReml-R |
| Several responses | stacked in one column with `us(trait)`: every function above works but `R2_model()`, which stops (closed form, `test-dwreml.R`), means and tests by trait as for `lm(cbind())` and `vglm` (2026-12-25, `R/multi-response.R`); `cbind()` stops inside dwreml 1.0.95 |
| `pm_publish()`, `pm_inline()`, `autoplot()`, `pm_figure()`, `pm_save()`, `tidy()`, `glance()` | work on every result above (run on an AR1 x AR1 and a factor analytic fit, 2026-12-25), since 2026-12-25 also of `heritability()` and `R2_model()` in every class (`R/publish-shares.R`) |
| `permmodels()`, `bootmodels()`, `CookD()` | stop on purpose: they refit the model many times |

**Next, in order** (the order of 1 is a proposal; the maintainer decides):

1. dwreml, second part, one commit each: (a) `varcomp()`: done; (b) `se_ranef()`, BLUPs, `heritability()`: done;
   (c) `R2_model()`: done; (d) `df_term()`, `anova()`, `pm_check()`, `residplot()`: done;
   (e) factor analytic summary `pm_fa()`: done; (f) `pm_equation()`: done;
   (g) `se_ranef(vcov_adjust = TRUE)`: done, the default since 2026-12-25, for `lmer`, `lme` and `semireg()` too;
   (h) several responses: done, one rule for `lm(cbind())`, `vglm` and stacked `dwreml` (`dev/review-vglm.md`, part B5);
   (i) an article on dwreml's variance structures, above all AR1 x AR1 spatial models: done
   (`vignettes/articles/variance-structures.Rmd.orig`; needs dwreml and agridat to rebuild).
2. Rule 1 review of `ae1b8f5..bca57f8`: done, 7 findings, all fixed with tests (dev log, 2026-12-25). PR #98
   merged. Rule 1 review of `bca57f8..09fd1705` (contrasts, gaps 1 to 7): done
   2026-12-29, 8 findings, all fixed with tests. Rule 1 review of `09fd1705..28756e5d` (the CI fixes of PR #99, the
   guards and what they found): done 2026-12-30, 12 findings, all fixed with tests. For the next review, in any case
   before a CRAN release: `5fad4f2..HEAD` (done 2026-12-30: `28756e5d..f018e86d`, 8 findings,
   `f018e86d..f9bca508`, 6, and `f9bca508..401c833d`, 3; the fixes of the last come after it).
3. Gaps found by the review of 2026-12-29 (the maintainer: "keep going for all close gap steps, then do no.1 rule
   review"). (1) contrasts
   and joint tests of `semireg()` fits: done. (2) `semipred(contr = )` for all pairs or a contrast of three or more
   curves: done. (3) `gam()` fits with `s(., bs = "re")` on the residual df (10% false positives with 4
   blocks): done, Satterthwaite df are the default (the maintainer, 2026-12-29).
   (4) `predictmeans()` of semireg fits with `weights`, `average = "response"`, overall means of zero-inflated fits:
   done. (5) messages for `glmmTMB` fits with their own `s()`, `bs = "ad"` and `"sz"` in `semireg()`: done. (6) few
   blocks: the pairs hold 5% also with 3 or 4 blocks, no change needed (`dev/sim-semireg-few-blocks/`). (7)
   `bootmodels()`, `permmodels()`, `CookD()`, `simulate()` for semireg fits (`R/semireg-resample.R`) and `ar1()` and
   other structures in `pm_equation()`: done.
4. `mmrm` beyond the means (2026-12-31, `dev/review-mmrm.md`): done, in `main` (PR #101). Agrees with the
   maintainer's SAS run of 2027-01-01 (`test-sas-mmrm.R`). Full test run of 2026-12-31: 207 files, 4 failures of one
   cause, fixed, those files pass; the snapshot of 52 results of other models is unchanged at tolerance 0. Rule 1
   review of `401c833d..c87192a2` done 2027-01-01: 9 findings, all fixed with tests (dev log). R CMD check of `c87192a2`
   (without tests and PDF manual): 0 errors, 0 warnings, 1 note (clock).
   Less common fits (2027-01-01, `dev/review-classes-3.md`, part A: 11 faults, and two found on the way): fixed on the
   cloud branch, with tests (`test-classes-3.R`). Full test run on that code: 13,363 tests, 0 failures; snapshot of the
   main classes unchanged at tolerance 0. Rule 1 review of `c87192a2..e7439f5` (the fixes of the mmrm review and this
   block) done 2027-01-01: 15 findings, all fixed with tests (`dev/review-classes-3.md`, section Review). R CMD check of
   `e7439f5` (without tests and PDF manual): 0 errors, 0 warnings, 0 notes. In `main` (PR #101). Part B (things to build): when
   the maintainer asks.
5. CRAN release (suggested as 2.1.0, late January 2027: CRAN asks for 1-2 months between releases, and `main` corrects
   wrong results of 2.0.2): only when the maintainer asks. The reverse dependency `eda4treeR` 1.1.0 is OK with `main`
   (`1daaf64`, 2027-01-02: R CMD check clean, the same numbers as with 2.0.2).
6. The paper outline and the Piepho note: with the maintainer.

**Reviews (the maintainer, 2026-12-25: keep the necessary ones):** one Rule 1 review per finished block, before its PR.
Its findings get the smallest fix and a test; the fixes are covered by the next block's review, not by a review of
their own, unless the maintainer asks. A problem found on the way that is not part of the block goes in the list below.

**Known problems, not fixed:**
- `ordinal::clmm()` with one random term fits loglog for cloglog and the other way round (ordinal 2026.7.26):
  predictmeans uses the link fitted and says so; not yet reported to the ordinal author (the maintainer decides).
- Every class against every function (2027-01-01, `dev/review-classes-3.md`): the faults (part A) are fixed; part B, the
  list of things to build, waits for the maintainer.
- Fitting functions that stop short or fail with raw years or odd units (`polr()`, `multinom()`, `glmmTMB()`, `glmer()`,
  `coxph()` with `frailty()`): predictmeans says so (advice `optimum_not_reached`, warnings) but does not refit; the
  exceptions of the same-model test are listed in `helper-same-model.R`.
- `gamm()$gam` and `gamm4()$gam` fits use the residual df: the `gam` part does not hold the random effects, so neither
  Satterthwaite df nor the advice `gam_residual_df` can be given.
- `coxph()`, `survreg()`, `multinom()` and fits with `model = FALSE`: when the data were changed after the fit, the means are
  of the changed data, without a word (also in `main`). A trial check stopped 4 right calls of 116 (`survreg()` with
  `cluster()`), so it was not kept (dev log, 2026-12-25).
- Prediction-error SEs of `se_ranef()` for ML fits, GLMMs and `glmmTMB` take the variance parameters as known, so their
  limits are too short in small trials (REML fits allow for them since 2026-12-25). Not tried for GLMMs.
- `gam()` with `s(x, g, bs = "fs")`: mgcv's own fit depends on the row order and the machine (which part of a curve's level
  and slope gets which variance is arbitrary there; REML 105.71 or 104.70 for the same data, rows shuffled), and so do
  its SEs and df. The df are right for the fit at hand. No advice says so yet; `semireg()` with `(s(x) | g)` is the choice
  to compare with (not checked).
- lme4 itself (2.0-6, 2.1-0): the X inside an `lmer()` fit and `lmer(devFunOnly = TRUE)` can be an ALTREP wrapper whose
  data R moves (R 4.4), which leaves lme4's C++ with the address of freed memory. predictmeans' own functions are safe
  (`pm_own_X()`, 2026-12-29); not reported to lme4 yet (the maintainer's decision).
- Simulated bands (`pm_sim_crit()`): the seed is fixed, but the draws go through `eigen()`, whose vectors have no fixed
  sign, so another machine (BLAS) gets other draws: `p.adj` near 0.05 differs by the simulation error (sd 0.002; seen:
  0.050 and 0.055). Draws through a Cholesky factor would be the same everywhere.
- `semireg()` with a random slope: 2 of 396 simulated fits stop at a local optimum of their own (0.013 and 0.017 in the
  deviance).

## Repository, branches and where you work

### Shared state (whoever finishes a PR updates this part)

- R package **predictmeans**: **2.0.2 is on CRAN** (accepted 2026-12-23; the tarball built from `9748609`, PR #96, md5
  `b8e7d46863e5b3fd8407a0e0add99939`). `main` and both dev branches are 2.0.2.9000 (development). Tag `v2.0.2` is on `9748609` (moved there 2026-12-23). GitHub `dongwenluo/predictmeans`, default branch `main`: the
  complete, reliable copy of the package. Everything needed to develop, test and build it is in `main`.
- **Branches kept:** `main`, `local-dev` (local work, the maintainer's Windows machine), `claude/wizardly-gauss-gpqwr4`
  (cloud work), and `gh-pages` (the published site; never touch it by hand). Short-lived branches for one PR are
  deleted after the merge.
- CI on every PR: R CMD check (Ubuntu release/devel, "as on CRAN", macOS, Windows), pkgdown (skipped for PRs that
  change only `.md` files), timings (fails above 1.5 x the base's time). Merge only when all checks of the head commit
  are green and the maintainer says so; merge commit, never squash.
- The brms test fits `tests/testthat/_data/brms-*.rds` (14 MB) are in git; `test-bayes.R` skips when a fit file is
  absent (`read_fit()`), so they can be left out of a built package.
- CRAN tarball: `Rscript dev/build-cran.R main [check]` builds `predictmeans_<version>.tar.gz` from a commit
  (`git archive`: the committed files only) without the brms fits (about 4 MB) into `c:/Work 2022/predictmeans-cran`
  (`options(pm.out = )` for another folder); `check` runs R-devel's Rd contents check and R CMD check --as-cran on it
  with NOT_CRAN=false. The brms fits stay in git and in the tarball CI builds, so CI keeps running the Bayesian tests.
  Release steps: merge to `main` with CI green; bump DESCRIPTION and the NEWS heading; write `cran-comments.md` in
  the output folder; run the script with `check` (it first checks that LaTeX, HTML Tidy and V8 are there, prints the
  tarball's md5 to compare with the upload, runs R-devel's Rd contents check, then checks the PDF and HTML manual as
  CRAN does; a NOTE stops a release version);
  CI's R-devel job must have no NOTE (it fails on one since 2026-12-22: R-devel gets CRAN's new checks first, and
  the `\usage` NOTE that rejected 2.0.2 on 2026-12-22 showed only there, while CRAN's Windows R-devel pre-test passed);
  win-builder and mac-builder (`devtools::check_win_devel()`, `check_win_release()`,
  `check_mac_release()` on the repo); the revdep workflow on `main`; submit the tarball at
  https://cran.r-project.org/submit.html (upload the file, paste `cran-comments.md` as the comment; the old
  `predictmeans-cran/build-tarball.R` copy step is no longer needed: `dev/build-cran.R` replaces it); tag `v<version>`.
- The docs block (`03bab13`..`f5fa708`) had no Rule 1 review, by the maintainer's decision (documentation only,
  except the three data sets and their SAS test).
- `AGENTS.md`, `CLAUDE.md` and `HANDOVER.md` are in the package root, excluded by `.Rbuildignore`; pkgdown
  publishes every top-level `.md`, so build the site with `dev/build-site.R`. Never add other private notes to
  the root.

### Branch rules: every change reaches `main`, `local-dev` and the cloud branch

Work on one of the two dev branches, never both at the same time. The **active branch** now: `claude/wizardly-gauss-gpqwr4` (the cloud branch)
(change this line when you switch; set 2026-12-22 evening, the maintainer's choice; before:
`local-dev` from 2026-12-22 (example timings, the 2.0.2 resubmission), the cloud branch from 2026-12-11, `local-dev`
from 2026-12-10). `local-dev` is idle and equal to the cloud branch at the switch.

| You work on | Do this |
|---|---|
| `local-dev` | Start: `git fetch`, `git merge origin/main`, read this file. Work, commit, push. When asked: PR `local-dev` -> `main`; after the merge on "all green, merge": `git fetch`, `git merge --ff-only origin/main`, `git push`, then bring the cloud branch up: `git push origin origin/main:refs/heads/claude/wizardly-gauss-gpqwr4`. |
| `claude/wizardly-gauss-gpqwr4` | Start: `git fetch`, `git merge origin/main`, read this file. Work, commit, push. When asked: PR cloud branch -> `main`; after the merge: bring `local-dev` up (`git switch local-dev`, `git merge --ff-only origin/main`, `git push`) and the cloud branch (`git merge --ff-only origin/main` there). |

- The sync pushes are fast-forwards only: never `--force`. If a fast-forward is refused, a dev branch has commits
  `main` lacks: stop and ask the maintainer (merge that branch into `main` first, or `git merge origin/main` into it
  and fix the conflicts).
- `main` is protected by the ruleset `protect-main` (GitHub: Settings > Rules): changes only by pull request (0 approvals,
  merge commits only), no force-push, no deletion; the maintainer can bypass. Required status checks are off on purpose
  (pkgdown is skipped for some PRs; runners fail now and then), so "all checks green" stays our rule.
- When you finish: update your own section below (and the shared part above if `main` changed), commit, PR when asked.

### Local (branch `local-dev`)

- Maintainer: Windows 11, R 4.6.2, Positron, renv (`renv.lock` includes Suggests). `RENV_CONFIG_AUTOLOADER_ENABLED=FALSE`
  is set in `~/.Renviron`, so the console uses `C:/R/win-library` (every Suggests installed); renv's project library
  holds only a partial set. brms compiles with cmdstanr only (`CMDSTAN` in `~/.Renviron`, outside the repo);
  `make-test-fits.R` and the survival article pick cmdstanr when it is installed, else rstan. Nothing
  machine-specific is in the repo.
- Last done (2026-12-22, local-dev active again): example timings. `pm_sim_crit()` takes one `qchisq()` per distinct
  df (same draws; `be9df31`); the `?semireg` curve test moved into `\donttest{}` (`cb5013a`). `?semireg` 2.0 s,
  `?semireg_tmb` 2.2 s. `dev/build-cran.R local-dev check` on `cb5013a`: no timing NOTE. Two NOTEs remain: the
  `.9000` version, and `pm_equation.Rd` with an example line wider than 100 characters (from main, not fixed yet).
  The tarball is 4.04 MB (3.06 MB at 2.0.2). Not yet in a PR.
- Then (2026-12-22): release block for the 2.0.2 resubmission: review of `8630154..5259192` (no findings),
  `?pm_equation` example line under 100 characters, version 2.0.2, NEWS development section merged into 2.0.2.
- Then (2026-12-22): CRAN's Debian R-devel pre-test NOTE (`\arguments` without `\usage`, new in R-devel with `--as-cran`): `?tidy_results` and `?predictmeans-defunct` get a usage section. CI's R-devel job had shown the NOTE but
  passed; the R-devel and "as on CRAN" jobs now fail on a NOTE, and `dev/build-cran.R` checks the PDF and HTML manual and stops on a NOTE for a release. R-devel's `checkRdContents()` (from its source) finds nothing now.
- Then (2026-12-22): `dev/build-cran.R` with `check` runs the checks done by hand for the resubmission: LaTeX, HTML
  Tidy and V8 before the build (`check_manual_tools()`: a missing one gave a NOTE only after 13 minutes), the
  tarball's md5, and R-devel's Rd contents check on the tarball before R CMD check (`rdevel_rd_contents()`: R-devel's
  `checkRdContents()` from its `tools/R/QC.R`, with `--as-cran`'s `_R_CHECK_RD_CONTENTS_USAGE_`). It gives CRAN's
  NOTE word for word on `0c69b9f` and nothing now. NEWS.md not changed: it is in the tarball submitted from `9748609`.
  Rule 1 review of `0c69b9f..dc260f4`: one finding, fixed in `f498207`. PR #96 merged as `90f156e` with all 9 checks
  green; `local-dev` and the cloud branch fast-forwarded to it. `main`'s package files equal `9748609`'s, so the
  tarball built from it (md5 `b8e7d46863e5b3fd8407a0e0add99939`) is the one to submit. Submitted the same day:
  pre-tests OK on Windows and Debian (R-devel r91136); CRAN's copy in `incoming/recheck/` has the same md5; CRAN's
  reverse-dependency check (eda4treeR) followed. **Accepted 2026-12-23**; bumped to 2.0.2.9000 the same day; `v2.0.2`
  moved from `1e67383` to `9748609` by the maintainer. Then (evening) the cloud branch became the active branch: see "Cloud",
  2026-12-22.
- Last done (2026-12-11): **2.0.2 submitted to CRAN** (tag `v2.0.2` on `1e67383`, the commit the submitted tarball was built from; PRs #85 and #86, then `main` = `12a9444`, which differs from the tag only by the Cave (2021) URL fix `82a0661` and one duplicate logo removed). Block A: the agent skill restructured (`SKILL.md` + seven `references/*.md`; `inst/llms-context.md` an index). Block B: documentation review of the README, NEWS (regrouped), DESCRIPTION, every vignette, article and help page. Tarball 5.45 MB -> 3.05 MB (`workflow.webp`, palette PNGs for the smooth vignette, the Genstat grid fixture left out of the CRAN build). `dev/ai-eval/` works on Windows (`proc.R`) and has a Codex agent; the real evaluation was never run (no `claude`/`codex` CLI here). The local `R CMD check --as-cran` on the submitted tarball had one NOTE, the moved Cave URL (fixed on `main` after the build). `dev/build-cran.R` now fetches and builds from `origin/<branch>` (a build from a stale local `main` produced 2.0.1.9000 once). Development version 2.0.2.9000 started.
- Next (2.0.2 accepted 2026-12-23): the PR of the cloud branch to `main`; then the paper (plan §8, Phase 4) and the Piepho note as below.
- Last done: predictmeans 2.0.1 released on CRAN (2026-12-03; tag `v2.0.1` on `a8147de`): splines blocks 1-10, plot style, Bayesian block F, docs (PRs #66-#74). Development version 2.0.1.9000 started. The articles `bayesian` and `survival` are now precomputed (website build installs no Stan packages).
- Last done (2026-12-07, PRs #76 and #77 and the SAS runs): see "State at the move to the cloud" below.
- Next (handover to the cloud, 2026-12-11): the cloud branch is active. First message to a cloud session: work on
  `claude/wizardly-gauss-gpqwr4` (or the random `claude/...` branch it starts on, then `git merge origin/claude/wizardly-gauss-gpqwr4`
  into it), read AGENTS.md, CLAUDE.md and this file. Start: `git fetch`, `git merge origin/main`. State: version 2.0.2.9000;
  **2.0.2 is submitted to CRAN** (tag `v2.0.2` on `1e67383`); the two commits the cloud branch held beyond `main` (`2e023c8`:
  version bump, `dev/build-cran.R` builds from `origin/<branch>`, HANDOVER, and the handover commit) reached `main` with PR #87 (`ac47d84`, also
  the macOS test fix `3d2a99c`); the cloud branch was synced to `ac47d84` on 2026-12-11. While CRAN
  has not answered: only small fixes; if CRAN asks for changes, fix on the cloud branch, PR, then `Rscript dev/build-cran.R main
  check` (the maintainer submits; `cran-comments.md` is kept in `c:/Work 2022/predictmeans-cran`, not in the repo). Known open
  item: the submitted tarball has one R CMD check NOTE, the moved Cave (2021) URL, already fixed on `main` (`82a0661`).
  Open next steps: "Open: next steps" below (paper outline, Piepho note), the AI evaluation of the restructured skill is done
  (2026-12-11, Haiku, 225 runs, `dev/ai-eval/results/haiku-2026-12-11.md`: skill 100% of runs pass every check, named 97%, none 93%); then 5 plain-wording tasks and a rubric grader (`grade.R`;
  300 runs, `results/haiku-graded-2026-12-11.md`: all checks skill 97%, named 95%, none 88%; new tasks 88/88/72%;
  then the skill's model-choice lines (`f8a07aa`): old vs new, 20 runs per task, `results/ab-skill-2026-12-11.md`:
  targeted tasks 0.81 -> 0.95 (odds ratio 4.8, 1.7-14), held-out tasks 1.00 both (too easy to tell); next: harder
  held-out tasks before the next skill edit),
  the GitHub homepage (About gear -> website, maintainer only), and a Rule 1 review of anything after `a0bfa8f` before the next PR.
  Do not run `Rscript dev/build-cran.R` with its default output folder in the cloud: set `options(pm.out = )`.

### Cloud (branch `claude/wizardly-gauss-gpqwr4`)

- Cloud sessions: R 4.6.2, all Suggests installed (brms, rstanarm, MCMCglmm, posterior, bayestestR, splines2 too).
  Run R with `RENV_CONFIG_AUTOLOADER_ENABLED=FALSE` (inside the repo renv would otherwise activate an empty library).
- A cloud session may start on a new random `claude/...` branch: tell it in the first message to work on
  `claude/wizardly-gauss-gpqwr4`, or merge its branch into this one by PR.
- Next (handover to the cloud, 2026-12-22): the cloud branch is active, equal to `local-dev` (`main` plus HANDOVER
  commits). First message to a cloud session: work on `claude/wizardly-gauss-gpqwr4` (or the random `claude/...`
  branch it starts on, then `git merge origin/claude/wizardly-gauss-gpqwr4` into it); read AGENTS.md, CLAUDE.md and
  this file; start with `git fetch`, `git merge origin/main`. State: 2.0.2 accepted by CRAN on 2026-12-23,
  DESCRIPTION 2.0.2.9000 (shared state above). PRs to `main` are possible again.
  - PR #97 (all work since `90f156e`) merged as `0fa2df0` (2026-12-24, all 9 checks green on `c8080be`, macOS after a
    re-run started by the maintainer); `local-dev` and the cloud branch fast-forwarded to it. Reviewed to `a3543ec`;
    the next Rule 1 review starts there, so it also covers the fixes after it (`a302cef`..`c8080be`: glmmTMB SEs
    without overdispersion, `semireg()` with raw years). Older problems found from now on go into a new, small PR.
  - Adapter for `dwreml` fits (2026-12-24): built (`R/adapter-dwreml.R`, `test-dwreml.R`; evidence and rules in
    `dev/review-dwreml.md`), first-order Kenward-Roger by default; coverage 95.2-96.0% in simulated 4-site trials. Rule 1
    reviews done to `40c2069` (15 findings, fixed in `a1950d9`; 11 more in the fixes, fixed in `6f51e42`, with four
    found while testing them, the last in `787d75d`). Checks: R CMD check with `NOT_CRAN=true`, dwreml and sommer
    installed, on `7bc57c4` 0/0/0 (12,208 tests passed, 4 skipped); the 52 snapshot calls unchanged. What is left:
    "Status and next steps" at the top.
    dwreml is not on CRAN: real fits are tested only where it is installed (CI replays a stored run).
    That short review is done (2026-12-25, `40c2069..418e693`, 6 findings, all fixed; see the last reviewed commit).
  - `lmer()`/`semireg()` variances that lme4's optimiser stops just above 0 now count as zero (the maintainer's decision,
    2026-12-24; `pm_lmm_zero()`, `R/re-terms.R`): 51 df instead of 9 in the worst of 2,378 simulated fits.
  - `diag()`, `cs()` and `ar1()` terms of `lmer()`/`glmer()` (lme4 >= 2.0) are read by their structure (the maintainer,
    2026-12-24; `R/mer-cov.R`): Kenward-Roger, Satterthwaite, `varcomp()`, `permlmer()`, `pm_equation()` give the results
    of the same model written with plain bars or `gls()`.
  - Found while checking that, and fixed (2026-12-24): Kenward-Roger df of `(x | id)` fits with a correlation of +-1
    (0.005 where 17 is right; `cee7cfa`), `varcomp()` SEs of singular `glmer()` fits, lme4 fits on rescaled columns
    (`autoscale = TRUE`), Type III tests with an aliased covariate and no factor.
  - `lmer()` fits that stopped short of their optimum are reported (the maintainer, 2026-12-24: "Add the lmer warning";
    advice `optimum_not_reached`): with random slopes, at a correlation of +-1 or with a covariate in large or small
    units, 255 of 574 simulated fits, 254 found. `semireg()` had the same fault and now searches on
    (`pm_lmm_search_on()`, `dev/sim-lmer-optimum.R`). Bootstrap and permutation refits of `lmer()` fits still search
    as `lmer()` does, like the observed statistic.
    Checks: all 180 test files without a failure (12,383 checks), the 52 snapshot calls unchanged. R CMD check of
    `ef451ef` had 1 error and 1 note, both fixed; on `418e693` 0/0/0 (12,370 tests passed, 4 skipped).
  - Fixes of that review (2026-12-25): the suggested `update()` call works for `cs()`/`ar1()` terms and for other
    optimisers (780 calls run as printed), saddle points are found, `heritability()`, `permmodels()`, `bootmodels()`,
    `permlmer()` and `pm_check()` report a short fit too, and `ns(x, knots = KN)` with `KN` outside the data works.
    Checks on `9e94946`: R CMD check 0/0/0 (12,398 tests passed, 4 skipped).
  - Second review (2026-12-25, `418e693..9e94946`, 7 findings, all fixed): random slopes on years or dates reach the
    optimum of the centred covariate; a constant of the formula changed after the fit stops (dev log).
  - New on the cloud branch since `0fa2df0` (2026-12-24): results independent of the units of y and x, and of the size of
    one large variance (`lme` fits with animals or blocks of SD above 100 residual SDs had df 130 instead of 22, also in
    2.0.2; `varcomp()` gave the residual variance as 0). Rules in CLAUDE.md, "Units". Reviewed with the
    adapter (above).
  - CRAN release of `main` (suggested as 2.1.0: wrong numbers of 2.0.2 are fixed in PR #97): not yet (the maintainer,
    2026-12-24); prepare it only when asked.
  - Type III of `permmodels()` (Freedman-Lane, treatment contrasts) gave wrong permutation p-values for main effects in
    an interaction, also in 2.0.2 on CRAN: fixed in PR #97.
  - Coding check (2026-12-24): `test-contrast-coding-1.R`, `-2.R` (lists in `helper-messy.R`): every class and function
    gives the same results whatever the contrasts of the fit and the options of the session.
  - Messy-data test (2026-12-24, in PR #97): `helper-messy.R`, `test-messy-*.R`; every class and function on data with
    missing values, an empty level or cell. A new class or function goes into its lists. Fixes in the dev log.
  - Refits of `lme4` fits with a new response only through `pm_mer_refit()` (2026-12-24): never `lme4::refit()` itself,
    which can stop at once from a variance of 1e-9 and runs only the second stage of `glmer()`. The data of a refit
    only through `pm_refit_data()`, which finds the contrasts of random slopes again.
  - Model-form check (2026-12-24): `test-model-forms.R`: the same model written in another way gives the same results.
  - Logical check (2026-12-24): `test-logical-factor.R`: a logical variable gives the results of the factor made of it.
  - Tag `v2.0.2` is on `9748609`, the commit CRAN accepted (moved by the maintainer, 2026-12-23). A cloud session may not
    push tags (HTTP 403): the maintainer runs tag commands in the local copy.
  - Next release: PR on "open PR", merge on "all green, merge"; the maintainer then runs `Rscript dev/build-cran.R main
    check` on Windows and submits. A test build in the cloud only with
    `options(pm.out = tempdir())` set before `source("dev/build-cran.R")` (the default folder is a Windows path).
- Last done (2026-12-20, R Markdown tables as the default, after the output fixes): in a document a result shows its
  `pm_publish()` tables (`pm_knit_publish()`, `pm_knit_tables()` in `R/publish-markdown.R`: every table print() shows,
  advice once under the last); `options(predictmeans.knit = "console")` gives the console view; results pm_publish()
  cannot set (curves without `at`, Bayesian means/contrasts) and errors fall back to it. Long layout when the means are
  back-transformed. Bayesian slopes and curves published as posterior summaries; `print.pm_semimeans()` removed.
  Rule 1 review of `ea0a52b..57fab8b` (high): 14 findings, fixed in `013f1d7` (decimals, notes for letters, vcov, KR,
  z, permlist and equivalence, ordinal probabilities table, semireg labels via `pm_back_label(random =)` and
  `bias_hint`, advice option); last reviewed commit: `013f1d7`. R CMD check with the full suite on `013f1d7`: 0/0/0;
  check_pkgdown clean. Earlier the same day: the seven output fixes (no tests without `adj`, column order,
  comparison-interval line only with `letter_ci`, constant covariate column, `pm_check_dots()`, median note,
  `pm_trans_check()`), reviewed and fixed in `2dcdecb`. Merged into `main` by PR #93 (`cd8637c`, all 7 CI checks
  green); `local-dev` and the cloud branch fast-forwarded to it. Then the outside review of 2026-12-21
  (`dev/review-external-2026-12-21.md`; answers of two outside AIs to its 7 questions tested there): done items 1
  (non-estimable means: semireg empty cells left out; gam and semireg aliased levels NA, `pm_mask_nonestimable()`),
  3 (Cox terms), 4 (covariate note), 8 (worker packages), 11 (permutation SEs from the diagonal) and Block 3
  (version-proof tests, CI jobs with hard dependencies only, 17 tests guarded for missing Suggests, timing gate).
  Then (2026-12-21) the rest of that review: items 6 (exact enumeration: p = b/B, limits at the (floor(alpha B) +
  1)-th largest |t|, from the same rounded statistics), 7 (bootstrap with no valid draw: NA and a record), 2 (gls/lme
  data checked against the fit; the user's data first for every class), 5 (ratio estimand label with
  `average = "response"`), 12-15 (speed: rank only for Scheffe, pair SEs by index, mvt correlation per family with a
  size check, semireg Zt and effective df) and the Bayesian medians note (`bayes_prob_medians`). Rule 1 review of
  `690366a..20632d3` (high): 7 findings, fixed in `8630154` (gaussian gam aliasing from the rank; gls/lme data
  without the NA rows; `Kmatrix()` rethrows the data mismatch; Freedman-Lane pointwise/bonferroni/sidak limits from
  each pair's own permutations; the nlme data check once per call; shorter `ratio_model_scale`); last reviewed
  commit: `8630154`. Full suite on `20632d3`: 141 files, 928 tests, 0 failures (files touched by the fixes rerun
  after them); snapshot of the 52 calls against `690366a`: only the permutation calls change, in their limits, LSD
  and comparison intervals; check_pkgdown clean; R CMD check with the full suite (NOT_CRAN) on `8630154`: 0/0/0. PR #94 (two
  CI test fixes in `e352919`: the mvt size test skips without mvtnorm; the gam test accepts either aliased column,
  macOS drops `z`) merged as `22730f8` with all 9 checks green; `local-dev` and the cloud branch fast-forwarded to
  it. Next: the general list below (CRAN answer, paper and Piepho note); the next block starts after `22730f8`.
- Last done (2026-12-18, output review, block 1 of 5): one column order for every result table (`pm_col_order()`,
  `R/tidy.R`: keys (atvar first), statistics, second-scale columns, then group/n/estimable); `$pairs` with `atvar`
  lists only within-level pairs (the 1.x matrices keep all; advice counts 66 -> 18 in the Oats case), a `contrast`
  column after `by`; letters stored without padding (aligned only in print). Snapshot of the 52 calls: only these
  intended changes. Full suite 0 failures after updating 7 expectations. Step 2 done: ratio columns with SE (delta
  method) and simultaneous limits from one helper `pm_ratio_cols()` (prefix kept, maintainer); contrastmeans
  Cox/survreg label fixed. Step 3 done: `tidy(x, scale = "response")` (`pm_tidy_scale()`), joint F tests name F
  `statistic` (`$F.ratio` alias). Step 4 done: tidy contract (generics in Imports, `tidy`/`glance` re-exported,
  `R/tidy-methods.R` with `pm_tidy_names()`, `.group`, permmodels ANOVA stored numeric; no classes for CookD/df_term).
  Step 5 done: `print(pm)` = means + footer with the pairs count, `summary(pm)` adds the pairs table (50 rows),
  `print(pm, legacy = TRUE)` / `options(predictmeans.print = "legacy")` the 1.x list; every print/summary method has
  `digits = getOption("predictmeans.digits", 4)` (significant; `pm_publish()` keeps 2 decimals); `knit_print` of
  results renders `pm_publish()` only with `options(predictmeans.knit = "publish")` (`pm_knit_publish()`,
  `R/publish-markdown.R`; default the console view, after the Rule 1 review); `summary.pm_bayesmeans()`; step-wise
  LSD note said once. Docs (maintainer): `summary(pm)` after each `pm <- predictmeans(...)` in help, README,
  vignettes, articles, skill; the four precomputed docs re-knitted. Rule 1 review of `0e632ac..eb20b93` (high): 15
  findings, fixed in `9bc75cf` (see the dev log); last reviewed commit: `9bc75cf`. After it: `4d8cab2` (summary() of
  semireg means, re-knit) and a test update, for the next review. Full suite: 9762 passed; the 11 failures were
  the new tests run against the old code, all pass on HEAD. R CMD check: 0 errors, the codoc warning fixed.
  PR #92 merged as `6580392` (2026-12-18, all 7 checks green); `local-dev` and the cloud branch fast-forwarded to it.
  (Review of `9bc75cf..HEAD` done 2026-12-20, see above.)
- Last done (2026-12-17, PR #91 merged as `0e632ac`, all 7 checks green; `local-dev` and the cloud branch
  fast-forwarded to it): `settings$covariates` for `semipred()` and Bayesian curves
  (`ab8c6c3`); `pm_equation()` for coxme (`3472d9a`) and for MCMCglmm poisson/categorical on the latent scale
  (`5502ebb`); Rule 1 review (high) of `a0bfa8f..5502ebb`: 9 findings, all fixed in one commit (coxme design checked
  against the fit, stops when options("contrasts") differ; coxme `strata()` now works in `predictmeans()`; clear
  stops; `vfixed` note; pi defined; `settings$sm_left_out`). R CMD check 0/0/0 on `bfa6082`.
- Last done (2026-12-16, PR #90 merged): pm_publish() review (`dev/review-equations.md`): A1-A3 (covariate
  values in the notes, ratio spans, varcomp labels and tests), B (shared helpers; snapshot `dev/snapshot-publish.R`
  identical), A5 (Type III `(Intercept)` row left out, `intercept = TRUE`), A4 (tables of pm_slopes, se_ranef,
  pm_joint, permmodels). Part C, `pm_equation()` (`R/equation*.R`): C1 lm/aov/glm, C2 lmer/glmer/lme/gls/aovlist,
  C3 `type = "by"` (one equation per level, exact coefficients with SEs/df) and `pm_publish(eq)`; the maintainer
  approved the look. E2 classes done: glmmTMB, polr, clm, clmm, multinom, betareg, survreg, coxph, mmrm (coxme not
  yet). E3 done: gam smooths, semireg smooth blocks, Bayesian fits (posterior medians). Rows filled as far as they fit
  (76 characters of text, 90 visible LaTeX); vignette section "The model as equations" done. Rule 1
  review (high) of `c79bb2b..411e544`: 11 findings, all fixed in `a0bfa8f` (`test-equation-review.R`); R CMD check
  0/0/1 before the fix (the NOTE, a partial `switch` match, fixed). Merged to `main` as PR #90 (`7eb8f93`, 2026-12-16, all 7 checks green);
  `local-dev` and the cloud branch fast-forwarded to it.
- Last done (2026-12-13): the maintainer's revised skill (references/design.md and more) merged after checks;
  the ai-eval held-out tasks are now covered by design.md; a fresh held-out set of 7 tasks (designs the skill
  does not name: Latin square, strip plot, exposure offset, BACI, augmented control, unequal dose spacing,
  site variances) is in `dev/ai-eval/tasks.R` and the local ellmer file, references checked, not yet piloted.
- Last done (2026-12-11): `pm_slopes(scale = "response")` (slopes of the mean, delta-method SEs, link-scale df);
  a local, git-ignored ellmer version of the AI evaluation (`dev/ai-eval/local/`, the maintainer's own runs).
- Last done (2026-12-09, PR #82, merged as `5fc26b6`): publication tables and figures. `pm_publish()` (`R/publish*.R`; design note `dev/review-publish.md`) for predictmeans, contrastmeans, covariatemeans/semipred, anova, varcomp; text, LaTeX, Markdown/knitr and Word (flextable, Suggests) views; verbs, `pm_inline()`, merge and stack; `autoplot(letters = TRUE)`, forest plots, `pm_figure()`, `pm_save()`. Rule 1 review done (`4f55f3e`). Next: PR to `main` when the maintainer asks. Then (2026-12-09, the maintainer's answers): `pm$LSD` from the pairs' own df and family, also without `atvar` (`pm_lsd_from_pairs()`); letters lowercase by default (`pm_letter_set()`, `options(predictmeans.letters = "upper")` for 1.x); `autoplot(letters = TRUE)` on bar charts only, one average LSD bar for the whole chart, one caption sentence. Then figure fitting in `pm_figure()` (text 9/10/11 pt by width, legend top for bar charts and right otherwise, letters upright when too wide, x labels at 45 degrees, also on p-value tiles). Rule 1 review of 4f55f3e..ae8aec6 done, 8 findings fixed in `d3b3cc4`. CI of PR #82 fixed (locale-free snapshot of the text view; `pm_save()` falls back to the platform's device where cairo cannot open, macOS without XQuartz). Then the cloud container got the en_US.UTF-8 locale (`/etc/R/Renviron.site`: `LANG=en_US.UTF-8`) and working rstan/rstanarm/brms; the Stan articles `bayesian` and `survival` were re-precomputed (lowercase letters, legend placement; other numbers differ only in Monte Carlo digits, the conclusions are the same).
- Last done (2026-12-08, PR #81): the agent skill (`inst/skills/predictmeans/SKILL.md`); the AI evaluation `dev/ai-eval/` (15 tasks, Haiku results); covariatemeans() on semireg fits gives semipred()'s curves, pm_slopes() and pm_joint() stop there (found by the evaluation and the review).
- Last done (2026-12-08): complete separation, found from the data (IRLS of the fixed-effect design to divergence,
  `R/fit-health.R`), in every front end: results that use separated rows have no SE, limits or p-value and show their
  limit (-Inf/+Inf; 0 or 1 on the response scale; NA where the sign is not determined), from the cone of directions
  in which the fit runs (`pm_cone_make()`, `pm_separated_limit()`; unit-free, exact faces up to 3 dimensions, a
  certified generator test beyond); signs agree with detectseparation. Also `adj` replaces `pairwise` (deprecated),
  no rounding of Poisson means, Cox estimability by strata and rows at risk (`pm_surv_null_space()`). Five Rule no. 1
  reviews, all findings fixed. Before it (2026-12-07): the fit-health block H0-H7 (`dev/review-advice-health.md`).
  Full suite 0 failures; R CMD check: the container's locale WARNING and clock NOTE only; pkgdown index clean. Not
  yet in a PR.
- The rebuilt container needed: the Bayesian Suggests from Posit's Ubuntu binaries
  (`options(repos = c(CRAN = "https://packagemanager.posit.co/cran/__linux__/noble/latest"))`) and the system
  library `libglpk40` (apt) for rstanarm. Re-knitting the Stan articles here only changes Monte Carlo digits
  (other Stan versions): keep the committed ones unless the package changes what they print.
- Last done (2026-12-09, PR #83, merged as `bc1c862`; all CI checks green): (B0) the basis check
  finds row-dependent bases also in balanced data (was a silently wrong mean); (A) `autoplot()`/`plot()` for
  `pm_slopes()` (also Bayesian), `se_ranef()` (caterpillar) and permutation/bootstrap results (`R/autoplot-perm.R`;
  the raw scheme and `bootmodels()` keep `$dist`, `permlmer()` `attr(, "perm_dist")` and class `pm_permlmer`);
  (B1) `mean_type = "lp2"` in `contrastmeans()`, `pm_slopes()`, `pm_joint()`; (B2) soap-film smooths: NA outside
  the boundary explained and no longer spread to every mean, sos/mrf tested; (B3-B5) scam, gss, SpATS, fields and
  rms fits stop with what to use (`pm_unsupported_stop()`, `R/foreign.R`), `rcs()`/lspline bases tested; scam, rms,
  lspline in Suggests. Rule 1 review of ae8aec6..7e24969: 11 findings, fixed in `36bfb5d` (one answered). Full
  suite 0 failures after the reference test fix; snapshot of the 52 calls unchanged by these blocks; `check_pkgdown()`
  clean; R CMD check 0 errors, 0 notes, 2 doc WARNINGs (`mean_type` missing from hand-written usage), fixed after.
- Last done (2026-12-10, not yet in a PR): the outside review of 2026-12-10 (`dev/review-external-2026-12-10.md`,
  F01-F11): non-estimable means NA on every scale, NA p-values when no resample is valid, options refused on the
  semireg and Bayesian routes, data re-read from the call checked against the fit, response-scale limits through
  one helper (`pm_back_ci()`), CI/script checks, `settings$weights`/`cov_reduce`, wording, semireg pairs without the
  pairs x pairs covariance. Then R >= 4.4 (maintainer), glmmTMB from Imports to Suggests (maintainer; 32 packages
  fewer), the snapshot script fixed for the 2.0 argument names. Rule 1 review of a309b50..98474c2: 14 findings, all
  fixed in `3db9db4` (glmmTMB entry hook, F03 for terms, one response-scale rule for semireg/links/curves, odd powers,
  Box-Cox, confounded `average = "response"`, `mean_table` with `bias_adjust`, a factor named `group`, clmm stop,
  semireg options, survival article re-run). Snapshot of the 52 calls unchanged by the fixes; R CMD check 0 errors, 0 warnings, 0 notes (tests included).
  The GitHub homepage (About -> website) is to be set by the maintainer: this session cannot write repository settings.
- Next: nothing running in the cloud; development moves to `local-dev` after the PR of this work (2026-12-10).
  After the merge the cloud branch is fast-forwarded to `main` and left idle. Advice work done: the maintainer's cases of 2026-12-07 (covariate ranges, fit health, the boundary rule, separation) are in PRs #79 and #80; new advice only when the maintainer sends new cases. `local-dev` brought up to `main` (`bc1c862`).


## State at the move to the cloud (2026-12-07)

`main` has everything below after PR #77 (merge `f880b39`) and the PR that carries this note; `local-dev` and `main` are
level. **The cloud branch `claude/wizardly-gauss-gpqwr4` is behind `main` and has one commit `main` lacks (`9f3b551`,
the 2026-12-04 HANDOVER edit that made it the active branch).** First thing in the cloud session: `git fetch`, then
`git merge origin/main` on the cloud branch (a HANDOVER.md conflict is expected: keep `main`'s text and the active-branch
line of this file), commit, push. Do not force-push.

Done since 2.0.1 (details: NEWS.md development section, `dev/NEWS-2.0-development.md` end, row O16):
- `semipred()` and semireg fits with an empty cell (rank-deficient fits): curves of observed cells, NA for the empty
  cell, `contr` on the cells both levels have (column `over`); clear stops with `deriv`, `mean_type = "overall"`,
  `boundary`, row-wise `bias_adjust`.
- `contr` between two cells of a multi-factor `modelterm` (`"A:B"`): position in the table of curves (first factor
  slowest) or label (`"Lamb:Resistant"`), any two cells (`pm_sp_contrast()`, `R/semipred.R`).
- `s(x, by = f1:f2)` and `(s(x) || g)` stop with messages; `s(x, C)` (a factor of the cells) is a different model from
  `s(x, A*B)`: documented with an example in `vignette("smooth")`.
- Advice on covariate ranges (`R/advice.R`): `extrapolation_cell` (own level, averaged-over cells, surfaces by
  `semiboundary()`), `contr_overlap`, `covariate_confounded` (pairs of levels, 20%), `low_df_contrast`; thresholds in
  `pm_advice_limits`. From the Nematode example (BVgroup nearly a cut of FEC1BV).
- SAS reference runs (SAS OnDemand only, no file output: PROC PRINT, upload the Results window): gaussian and Poisson
  `semireg()` models equal `semipred()` (`test-semipred-sas.R`, `_data/sas/semireg-*.csv`; program
  `dev/sas/semireg-reference.sas`, generated by `dev/semireg-sas-export.R`).
- CRAN tarball: `Rscript dev/build-cran.R main [check]` builds from a git commit without the brms fits (about 4 MB)
  into `c:/Work 2022/predictmeans-cran` (the maintainer's folder; in the cloud set `options(pm.out = )`).
- Rule no. 1 reviews of everything above done (last reviewed commit `0095de1`; the Poisson SAS test and notes after
  it change no package code). R CMD check 0/0/0 on `0095de1`.

Cloud-session notes: the maintainer's Nematode data (FEC_df) is private and not in the repo; the examples that use the
same structure are simulated (`vignette("smooth")`, `tests/testthat/test-advice-ranges.R`).

Next: "Status and next steps" at the top.

## Longer list of open and closed items (current order: "Status and next steps" at the top)

1. **Pull requests**: one PR per batch of finished blocks, only when the maintainer says "open PR" (small changes are
   committed and pushed to the dev branch meanwhile; later small changes are added to the open PR); merge only on
   "all green, merge"; then sync the branches (see "Branch rules").
2. **SAS same-draws check** — done (`88f620f`).
3. **Remaining Bayesian limits** — done (block F, `dev/review-bayes-2.md`). One documented limit stays, the
   maintainer's decision: MCMCglmm models with several responses (F4; in `?pm_draws` "What is not done").
4. **Paper** (plan §8, Phase 4: a software paper with the SAS validation and the permutation simulation study): the
   outline is not written yet (planned as `dev/paper/outline.md`); journal to be chosen (JSS or The R Journal).
5. **Piepho note** (`dev/sas/piepho-table6-note.md`): the maintainer checks tone and sends it.
6. **Competitive assessment** (outside paper of 2026-12-20, reviewed 2026-12-22): checks and plan in
   `dev/review-competitive-2026-12-22.md` (blocks A-F; A0 first: `svyglm` means with `weights = "proportional"`
   use sample shares, emmeans population shares; probe `dev/check-gee-survey.R`). Started 2026-12-22, in
   the order the maintainer chooses; drafts of articles (D) can be written in `dev/` before.
   D1 drafted: `dev/drafts/emmeans.Rmd` (knits with emmeans installed).
   A0 done on the cloud branch (survey weights; NEWS has the development heading, DESCRIPTION still 2.0.2).
   A1 done (response-scale differences in the pairs).
   A2 done (non-inferiority labels). A3 done (contrastmeans families by `by` level). B1 done (your own weights). B2 done (`weights = "rows"`, G-computation). B3 done (estimand line). C2 done (interaction contrasts). C1 done (`contrastmeans()`/`pm_joint()` of a result, `R/df-basis.R`). D1-D5 done (emmeans article, question and design indexes, letters caution, validation article). E1-E3 and F1-F3 done (gee/geeglm/svyglm; clusters - 1 df for vcov = ~cluster; pm_eff_size(); timings vs emmeans in dev/bench-emmeans/). Rule 1 review of `90f156e..bed8cc9`: 15 findings, 14 fixed and 1 answered (`497b020`, `4dd61d6`, `2070b36`, `f113c57`); third outside review tested (svyglm df <= 0 now stops). Full suite 0 failures and R CMD check 0/0/0 on `a88a49e`. Then the three proposals (maintainer: "Do all three"): svypredmeans() test, survey margins with the covariate mix in their SEs (`R/survey-margins.R`), `equivalence_scale` (`9cdfe95`, `dbaa459`, `0d26b62`). Rule 1 review of `a88a49e..9bea3de`: 12 findings (11 in the block, 1 older: a level with all rows at weight 0 gave another level's mean), all fixed in `d6bf0c7`, `4531be9`, `94de282`. Outside-check answers tested (one advice clause added); advice `rd_wald_few_events` (`dev/sim-rd-wald/`). R CMD check with the full suite: 0 errors, 0 notes, 2 warnings (usage lines without `equivalence_scale`, fixed in `92622c8`, doc checks then OK). Snapshot of the 52 calls unchanged by the review fixes. Then (maintainer, 2026-12-22) survey SEs for `weights = "proportional"`/`"cells"`, `covariatemeans()` and `pm_slopes()` (share influence functions, checked against JK1 refits; `pm_slopes()` now finds `svyglm` data); `"outer"` still takes shares as known. Rule 1 review of `94de282..e6abddd`: 12 findings, all fixed in `1c4233a` (survey domains, distinct-row engine: proportional/cells 4x faster, memory 598 -> 139 MB; factor() terms; difference-curve labels; advice `survey_covariates_fixed`; rd advice per cell and counts only; see `dev/review-competitive-2026-12-22.md`). R CMD check with the full suite on `1c4233a`: 0 errors, 0 warnings, 0 notes; full suite 0 failures of 10441; snapshot of the 52 calls unchanged. Then (maintainer's plan `dev/review-outer-scam-sommer.md`, 2026-12-22): survey SEs for `weights = "outer"` (shares' error; coverage 97.5%/94.6% vs 85.6%/80.1% fixed, `dev/sim-survey-outer.R`), scam adapter (= `predict.scam(se.fit = TRUE)`; advice `scam_constraint`: slopes next to a flat stretch covered 74%, `dev/sim-scam.R`), sommer adapter (`mmes`/`mmer`, single-trait gaussian; covariance from sommer's `predict()`, containment df; sommer in Suggests). Rule 1 review of `46e390e..29add44`: 8 findings, all fixed (`29add44`, `3f0d497`): containment now also by span in the data (whole-plot df 44 -> 8 with plots labelled 1..12; lmer containment too), sommer design checked against the fit's `W`, outer cells counted first. R CMD check with the full suite on `3f0d497`: 0 errors, 0 warnings, 0 notes (10466 tests, sommer tests run); snapshot of the 52 calls unchanged; check_pkgdown clean.

Pending with the maintainer:
- Spline items done 2026-12-09 (see "Last done"). Still open, only when a user needs one: adapters for scam, gss,
  SpATS, fields and brms smooths (they stop clearly now).
- Spline bases in other classes (2026-12-23, `dev/review-splines-other-classes.md`), P1-P5 done on the cloud branch
  (`a7ae13d`..`c847652`): os/ztps/user carry mgcv's sum-to-zero constraint and lvis/pspline2d drop their constant
  outside semireg (gam/gamm4/brms fit semireg's model); semireg's REML restart from zero variances (`pm_sr_restart()`,
  advice `reml_restart`; maintainer: "Keep it for all"); advice `random_matrix`; article section in
  `other-classes.Rmd`; then the review of semireg against other fitters (`dev/review-semireg-vs-others.md`) and the
  smooth vignette. Rule 1 review done (13 findings fixed in `6580071`). Not covered by the restart: GLMMs and
  `semireg_tmb()`.
- Review of the whole package (2026-12-23, `dev/review-package-2026-12-23.md`), five blocks done on the cloud branch
  (`6580071`..`ecbdb99`): input checks, refactoring without a change of results, shared test helpers and new tests, help
  pages and two articles, the competitive assessment checked item by item. The main change of results: limits on the
  response scale are profile limits, not estimate +- t SE (`R/response-limits.R`, `dev/sim-response-limits/`; the
  maintainer: "statistically accurate and robust, not just match emmeans"). The Rule 1 review found that the first
  search could stop on a flat part of the inverse link (limits 0 to 0); rewritten and checked by brute force
  (`5b1137f`). The rewrite was reviewed too (`ffc92ea..684aa02`, 8 findings, all fixed in `e884517`):
  contrasts of more than 8 means could still be too short; the starts now come from dynamic programming, and `p.equiv`
  takes half the time. CLAUDE.md now says what the search guarantees (pairs) and what it does not (3 or more means with
  other correlations).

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
and checks") and the articles `vignettes/articles/bayesian.Rmd`, `survival.Rmd` and `variance-structures.Rmd`.

- **Code**: `R/bayes-*.R` (core, fits, means, families, checks, survival, curves; split 2026-12-23). The fit is wrapped once by `pm_bayes_wrap()` (brmsfit,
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
3. Commit the block (one commit per small block, related tests only). The Rule no. 1 review is run once, before the pull
   request, not after each commit or each round of fixes (maintainer, 2026-12-04 and 2026-12-25).
4. Before the pull request to `main` (and always before a release): review against Rule no. 1, following
   `.claude/agents/rule1-reviewer.md` (read-only review of `git diff <last reviewed commit>..HEAD`: correct with an
   outside reference, accurate, robust on edge cases and other classes, effective, explained), at most 15 findings,
   each confirmed by running code; fix or answer every finding; then R CMD check (NOT_CRAN=true) and
   `pkgdown::check_pkgdown()`. PR only when asked; merge only on "all green, merge", after checking the CI runs of
   the head commit. Then update the "Last reviewed commit" line below.
5. References only from real runs (SAS/Genstat output files uploaded by the maintainer, emmeans, simulations);
   never values typed into chat; never commit the maintainer's research data.

**Last reviewed commit (Rule no. 1):** `5fad4f2` (2027-01-02, cloud: `e7439f5..5fad4f2`, 7 findings, all fixed in
the commit after it); before it `e7439f5` (2027-01-01, cloud: `c87192a2..e7439f5`, 15 findings, all fixed in the
commits after it, which the next review covers); before it `c87192a2` (2027-01-01, cloud: `401c833d..c87192a2`, 9
findings, all fixed); before it `401c833d` (2026-12-30, cloud: `f9bca508..401c833d`, 3 findings, fixed in the
commit after it); before it `f9bca508` (2026-12-30, cloud: short review of `f018e86d..f9bca508`; 6 findings,
all fixed in the commit after it); before it `f018e86d` (2026-12-30, cloud: review of `28756e5d..f018e86d`, the fixes of the
review before and of the CI of PR #100; 8 findings, 7 fixed in the commit after it, 1 answered); before it `28756e5d`
(2026-12-30, cloud: review of `09fd1705..28756e5d`, the CI fixes of PR #99, the guards and what they found; 12 findings, all fixed in the commit after it, which the review of the next
block covers); before it `09fd1705` (2026-12-29, cloud: review of `bca57f8..09fd1705`; 8 findings, all fixed); before it
`bca57f8` (2026-12-25, cloud: review of `ae1b8f5..bca57f8`, the default of
`se_ranef()` and sparse Kenward-Roger; 7 findings, all fixed in the second commit after it, which the review of the next
block covers); before it `ae1b8f5` (2026-12-25, cloud: review of `9e94946..ae1b8f5`, dwreml second part and
several responses; 10 findings, all fixed in the commit after `a51882f`, which the review of the next block covers); before
it `9e94946` (2026-12-25, cloud: review of `418e693..9e94946`, the fixes of the review
before; 7 findings, all fixed in the commit after it, which the review of the next block covers); before it `418e693` (2026-12-25, cloud: review of `40c2069..418e693`, structured lme4 terms,
rescaled columns, short `lmer()` fits; 6 findings, all fixed in the commit after `357d9bc`); before it `40c2069`
(2026-12-24, cloud: review of `48448a8..40c2069`, those fixes; 11 findings, fixed in `6f51e42`); before it `48448a8` (review of `a3543ec..48448a8`, the dwreml adapter and
the units block; 15 findings, fixed in `a1950d9`); before it `a3543ec` (2026-12-24, cloud: review of `71447e5..a3543ec`; 6 findings, fixed in
`a302cef`..`1741be5`); before it `71447e5` (review of `f8109f2..71447e5`; 6 findings, fixed to `a3543ec`); before it `f8109f2` (review of `e3fadd3..f8109f2`; 7 findings, fixed in `74db603`); before it `e3fadd3` (review of `c16007e..e3fadd3`; 8 findings, fixed to `f8109f2`); before it `c16007e` (review of `478465f..c16007e`; 8 findings, fixed to `e3fadd3`); before it `478465f` (review of `49bed1b..478465f`; 10 findings, fixed in `c16007e`); before it `49bed1b` (review of `63e8ee1..49bed1b`; 10 findings, fixed in `478465f`); before it `63e8ee1` (review of `dbd6582..63e8ee1`, the fixes of the
review before; 8 findings, fixed in `49bed1b`); before it `dbd6582` (review of `d9da4d2..dbd6582`, messy-data
test and refits; 9 findings, fixed in `63e8ee1`); before it `d9da4d2` (review of `684aa02..d9da4d2`, the fixes of the limit
search; 10 findings, no wrong number for ordinary fits; 1-7 fixed in `c5d601e` with tests, 8 answered by a simulation
(`average-df.R`), 9 (version lines of CLAUDE.md and AGENTS.md) corrected, 10 (time with many means) noted; after
the fixes: full suite 11,165 tests, 0 failures, snapshots unchanged; R CMD check without tests 0/0/0, `check_pkgdown()` clean). Before it: `684aa02` (2026-12-23, cloud: review of `ffc92ea..684aa02`, the rewritten limit search; 8 findings fixed in `e884517`, which the next review covers: new starts, new solver of `p.equiv`, df of zero gradients and of `average = "response"` means, stops for `interaction()` and `cut()`). Before it: `ffc92ea` (2026-12-23, cloud: review of `6580071..ffc92ea`, the whole-package blocks 1-5 and the response-scale limits; 11 findings fixed in `5b1137f`, `ecbdb99`; after the fixes: full suite 11,094 tests, 0 failures, snapshots change only the response-scale limits, by 1e-14, every vignette and article knits, `check_pkgdown()` clean, R CMD check 0/0/0 without the tests, on `ecbdb99`). Before it: `6580071` (2026-12-23, cloud: review of `3f0d497..5e7e7ca`, spline bases in other classes, REML restart, random_matrix, smooth vignette; 13 findings fixed in `6580071`; R CMD check 0/0/0 on `5e7e7ca` and again on `def1842` after the fixes, snapshot of the 52 calls unchanged after the fixes). Before it: `3f0d497` (2026-12-22, cloud: review of `46e390e..29add44`, outer survey SEs, scam and sommer adapters; 8 findings fixed in `29add44`, `3f0d497`). Before it: `1c4233a` (2026-12-22, cloud: review of `94de282..e6abddd`, advice clause, rd advice, survey extension; 12 findings fixed in `1c4233a`). Before it: `94de282` (2026-12-22, cloud: review of `a88a49e..9bea3de`, survey margins and `equivalence_scale`; 12 findings fixed in `d6bf0c7`, `4531be9`, `94de282`). Before it: the review commit after `dc260f4` (2026-12-22, local: review of `0c69b9f..dc260f4`, `\usage` sections, CI fails on a NOTE, `dev/build-cran.R` checks; docs and tooling, medium; one finding, `dev/build-cran.R` took only `.9000` as a development version, fixed in that commit, which is reviewed with the next block). Before it: the commit of the 2.0.2 release block (2026-12-22, local: review of `8630154..5259192`, example timings; no findings). Before it: `8630154` (2026-12-21, cloud: review of `690366a..20632d3`, outside review 2026-12-21 items and speed; 7 findings fixed in `8630154`). Before it: `013f1d7` (2026-12-20, cloud: review of `ea0a52b..57fab8b`, R Markdown tables as the default; 14 findings fixed in `013f1d7`). Before it: `2dcdecb` (2026-12-20, cloud: review of `9bc75cf..13a88bd`, output fixes; 11 findings). Before it: `9bc75cf` (2026-12-18, output review blocks). Before it: `a9e7d3f` (2026-12-17, cloud: review of `a0bfa8f..5502ebb`, coxme and MCMCglmm equations, curve covariates; 9 findings fixed in `a9e7d3f`). Before it: `a0bfa8f` (2026-12-16, cloud: review of `c79bb2b..411e544`, pm_equation, pm_publish readers, 11 findings fixed). Before it: `19f62ed` (2026-12-13; R CMD check 0/0/0 on it, cloud: review of `c79bb2b..f09d9b8`, `pm_slopes(scale = "response")`, 12 findings, 11 fixed, 1 answered). Before it: `c79bb2b` (2026-12-11, local: review of `3db9db4..HEAD` for 2.0.2, 3 Low findings fixed in `c79bb2b`). Before it: `3db9db4` (2026-12-10, cloud: review of a309b50..98474c2, the outside review
F01-F11, R >= 4.4, glmmTMB to Suggests; F02 TOST, F03 legitimate uses, F01, F05, F09 algebra and the glmmTMB refit
paths checked fine; 14 findings, all fixed in `3db9db4`; snapshot of the 52 calls unchanged by the fixes;
`check_pkgdown()` clean; R CMD check 0 errors, 0 warnings, 0 notes (tests included). The fixes themselves are reviewed with the next block). Before it:
`36bfb5d` (2026-12-09, cloud: review of ae8aec6..7e24969, the basis check
B0, autoplot for slopes/random effects/permutations, mean_type lp2, soap film, unsupported smoothing classes, rcs and
lspline; no regression in B0 false stops, the Kmatrix fallback, the permutation p-values of every scheme, lp2;
11 findings, 10 fixed in `36bfb5d` (unsupported stop also in CookD/R2_model/survmeans/df_term/residvariogram, GLMM
statistic named, Bayesian slopes plot, soap curve differences, basis check speed, ziplss wording, captions, clmm
message, CRAN skip), 1 answered (additive soap pairs NA as the means); full suite 0 failures after the v1 reference
test fix; snapshot unchanged; `check_pkgdown()` clean; R CMD check 0 errors, 0 notes, 2 usage WARNINGs fixed
after (the container's locale WARNING is gone with en_US.UTF-8). The fixes themselves are reviewed with the next
block). Before it: `ae8aec6` (2026-12-09, cloud: review of 4f55f3e..ae8aec6, `pm$LSD` from the pairs' own df, lowercase letters, letters on bar charts only, `pm_figure()` fitting; pm$LSD agreed with the pairs in every case tried; 8 findings, all fixed in `d3b3cc4` (`base_size` by width, mvt critical value once, no LSD bar with letters on free y or response scale, `lsd_varies` wording for step-wise methods, LSD table by factor); full suite 0 failures (the 6 seen were test files edited during the run, passing on HEAD); `check_pkgdown()` clean; R CMD check: the container's locale WARNING and clock NOTE only. The fixes themselves are reviewed with the next block). Before it: `4f55f3e` (2026-12-09, cloud: review of b225e8e..4f55f3e, publication figures and tables (`pm_publish()`, its views, verbs and readers; letters on plots, forest plots, `pm_figure()`, `pm_save()`), 15 findings, all fixed in `4fd74fc` (curve band methods, response-scale curve differences, one LSD rule `pm_pairs_lsd()`, df of means and pairs, step-wise LSD labelled, varcomp profile limits matched by name, contrast forest limits, ratio limits read from the result, letters with NA means, `pm_figure()` copy, locale dashes, level order, anova digits, `table = "probs"`); full suite 0 failures; snapshot unchanged apart from the `lsd_varies` advice range (now the pairs' LSDs); `check_pkgdown()` clean; R CMD check: the container's locale WARNING and clock NOTE only once the Rd example widths were fixed. Open: `pm$LSD` (1.x slot) uses one df where the pairs have their own (KR); left as it is). Before it: `b225e8e` (2026-12-08, cloud: review of 834c0c3..2e4e9de, the agent skill, `dev/ai-eval/`, the CI test fixes and covariatemeans() on semireg fits, 12 findings, all fixed in `7ff4ec3`, `f6878a0` (pm_joint() stops on semireg fits, the semipred() hand-off, semireg fit health over the whole CovMat, skill claims, ai-eval scoring); full suite 0 failures; snapshot unchanged; `check_pkgdown()` clean; R CMD check: the container's locale WARNING and clock NOTE only; PR #81). Before it: `834c0c3` (2026-12-08, cloud: review of f7157f1..834c0c3, the fixes of review 4, 8 findings, all fixed in `10a2aaa` (units in the null space as well as the cone, a certified linear-time generator test, tolerance 1e-9, non-estimable stays NA, all right singular vectors, zero inflation through a covariate, Cox weights 0); full suite 0 failures; snapshot unchanged apart from `pois_atvar`; `check_pkgdown()` clean; R CMD check: the container's locale WARNING and clock NOTE only). Before it: `f7157f1` (2026-12-08, cloud: review of 3ec0cd2..f7157f1, separated rows found from the data, their limits, the `adj` merge and no rounding of counts, 12 findings, all fixed in `55fdcdb`, `9c760be`, `9e682e3` (unit-free cone test, response-scale limits, Cox strata and estimability, zero inflation, curve advice and plots); R CMD check then found an undefined `bnd` in `pm_srm_pairs()` (semireg means, `adj = "mvt"`), fixed after; full suite 0 failures; snapshot of 52 reference calls unchanged apart from `pois_atvar` (no rounding of Poisson means, intended); `check_pkgdown()` clean; R CMD check: the container's locale WARNING and clock NOTE only once `bnd` was fixed. The fixes themselves are reviewed with the next block). Before it: `3ec0cd2` (2026-12-07, cloud: review of f728d53..f17970a, fit health second round and the boundary NA rule for every front end, 14 findings, all fixed in `3ec0cd2`; full suite 0 failures; snapshot of 52 reference calls unchanged; R CMD check: the container's locale WARNING and clock NOTE only, the pm_joint usage-width NOTE fixed after). Before it: `f728d53` (2026-12-07, cloud: review of 0095de1..0aec70e, the fit-health block and the Poisson SAS test, 15 findings, all fixed in `35eae3a`; full suite 0 failures; R CMD check OK apart from the container's locale). Before it: `0095de1` (2026-12-07: reviews of b53f510..031da1b, 7 findings; 022d861..9dd0286, 9 findings; 9743eca..53c3abf, contr between cells, 7 findings; all fixed or answered; R CMD check 0/0/0). The commits after `0095de1` change
nothing yet. The SAS run of `dev/sas/semireg-reference.sas` is done (both models agree; `test-semipred-sas.R`); nothing is waiting for
review. The next review covers `git diff 0095de1..HEAD` once several new blocks have accumulated; then update this
line.
