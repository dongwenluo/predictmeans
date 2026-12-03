## Update

This is an update of predictmeans 2.0.0 (on CRAN since 2026-11-24). It adds
support for more model classes (ordinal and categorical models, survival
models, mmrm, betareg, Bayesian fits from brms, rstanarm and MCMCglmm),
fixes wrong means for `gam` fits with several linear predictors, adds spline
and spatial bases for `semireg()`, and updates the vignettes. Imports are
unchanged; the packages of the new model classes are in Suggests. Details are
in NEWS.md.

## Test environments

* Local: Windows 11 x64, R 4.6.2: `R CMD check --as-cran`, tests run as on
  CRAN (`NOT_CRAN=false`).
* win-builder: R-release and R-devel.
* mac-builder: R-release.
* GitHub Actions (`--as-cran`): macOS, Windows and Ubuntu with R-release,
  Ubuntu with R-devel.

## R CMD check results

Local (Windows, R 4.6.2): 0 errors | 0 warnings | 0 notes.

GitHub Actions (all five platforms): 0 errors | 0 warnings.

win-builder R-release (R 4.6.2, 2026-10-29 ucrt): Status OK (no errors, warnings or notes).
win-builder R-devel (2026-11-17 r90926 ucrt): Status OK (no errors, warnings or notes).
mac-builder R-release (R 4.6.1, 2026-12-03): stopped at "checking package dependencies" because its
library lacked lme4, glmmTMB, ggplot2, numDeriv and knitr (a problem of the builder; the package was not
built or checked there). The macOS check on GitHub Actions (R-release, `--as-cran`) passes.

## Reverse dependencies

One reverse dependency, eda4treeR 1.1.0, checked with
`.github/workflows/revdep-check.yaml` (`dev/revdep-check.R`, 2026-12-03, R 4.6.2,
Ubuntu): `R CMD check` status OK with predictmeans 2.0.0 (CRAN) and OK with
2.0.1. No new problems.
