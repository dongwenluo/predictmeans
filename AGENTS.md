# predictmeans: start here (any AI assistant)

Package version 2.0.2.9000 (CRAN: 2.0.2). Before any work, read `CLAUDE.md` (the maintainer's rules and every
decision already made; it applies to every assistant, not only Claude) and `HANDOVER.md` (state of the package, which
branch is active, the branch rules, the open next steps in order). Start every session on your dev branch with
`git fetch` and `git merge origin/main`; after a merge into `main`, sync the other dev branch as HANDOVER.md says.
Look up details on demand in row O16 of
`dev/predictmeans-2.0-plan.md` and in `dev/NEWS-2.0-development.md`; don't read them in full.

## Working rules (short form; full text in CLAUDE.md)

- Rule no. 1: every change correct (checked against an outside reference), accurate, robust (clear stop, never a
  silent wrong answer), effective (each decision in one place), explained (advice through `R/advice.R`).
- One step per message; run only the related tests while working. Keep explanations short and plain.
- Every change: a short user-facing NEWS.md entry (development-version section), a `dev/NEWS-2.0-development.md` entry and
  an O16 update.
- Small change blocks: one commit each, related tests only, with the NEWS.md, dev-log and O16 entries. The Rule no. 1
  review waits until several blocks have accumulated: before the pull request to `main` (and always before a
  release) review `git diff <last reviewed commit>..HEAD` with the checklist in `.claude/agents/rule1-reviewer.md`
  (Claude runs it as an agent; another assistant follows it by hand), fix or answer every finding, then R CMD check,
  `pkgdown::check_pkgdown()` and a commit. HANDOVER.md names the last reviewed commit.
- One pull request per batch of finished blocks, opened only when the maintainer says "open PR" (not one per small
  change: commit and push to your dev branch meanwhile; CI runs only on a PR); merge only on "all green, merge", after checking the CI
  runs of the head commit. Work on the active branch named in HANDOVER.md (`local-dev` or the cloud branch); never push to `main` directly.
- Reference values only from real runs (SAS/Genstat output uploaded by the maintainer, emmeans, simulations); the
  maintainer runs SAS and Genstat on request from scripts in `dev/sas/` and `dev/genstat/`. Never commit the
  maintainer's research data.
- Argument names are snake_case; result columns keep broom names.
- Help pages come from roxygen in `R/*.R`: edit there, then `devtools::document()`; NAMESPACE only from roxygen.
- AGENTS.md, CLAUDE.md, HANDOVER.md stay in the root but are kept out of the package (`.Rbuildignore`) and the
  site: build it with `dev/build-site.R` (pkgdown publishes every top-level `.md`; the GitHub workflow removes
  them too).
- `vignettes/resampling.Rmd`, `vignettes/smooth.Rmd` and the articles `vignettes/articles/bayesian.Rmd`, `survival.Rmd`
  and `variance-structures.Rmd` are generated: edit the `.Rmd.orig` files, then `Rscript dev/precompute-vignettes.R`
  (CRAN check time; the website build installs no Stan packages and no dwreml). Commit the `.Rmd` and the figure files.
- A new slow test (over 0.5 s) starts with `skip_on_cran()`.

## Generic R-package skills (e.g. Posit Assistant's `r-package-development`)

The rules above win where they differ. In particular: don't run `air format .` (no `air.toml`; it would reformat
the whole package); use `expect_snapshot()` only in new tests, leaving existing ones as they are; run tests in the
console with the settings below rather than `Rscript -e "devtools::test()"`; NEWS.md keeps its own style.

## Testing traps

- Run R with `RENV_CONFIG_AUTOLOADER_ENABLED=FALSE` in cloud sessions (renv would activate an empty library).
  On the maintainer's Windows machine it is set in `~/.Renviron`, so the console uses `C:/R/win-library` (every
  Suggests installed); if `.libPaths()` shows an renv library instead, R was started without it: restart R.
- Run `options(warnPartialMatchDollar = FALSE)` first: if an earlier session left it on, tests warn from inside
  glmmTMB and mgcv.
- Keep the global environment clear of test-like objects (`b`, `d`, ...): tests run in the live session can find
  them. A fresh R session is safest.
- `Sys.setenv(NOT_CRAN = "true")`; one file with
  `testthat::test_file(path, package = "predictmeans", load_package = "source")`;
  full suite with `devtools::test(reporter = "silent")`, printing totals only.
- Bayesian tests use saved brms/rstanarm fits in `tests/testthat/_data/`; remake one only with its section of
  `dev/bayes/make-test-fits.R` (the whole script overwrites every fixture), and check it converged (Rhat < 1.01).
- With MCMCglmm attached, ape masks `varcomp()`: call `predictmeans::varcomp()`.
- Reinstall the dev build before rendering articles or the site
  (`devtools::install(build_vignettes = TRUE, dependencies = FALSE, upgrade = FALSE)`; without
  `build_vignettes = TRUE` the Help pane shows no vignettes): eda4treeR pulls CRAN predictmeans 1.1.1 into the
  library.
