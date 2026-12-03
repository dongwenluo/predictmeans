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

win-builder R-release: (pending)
win-builder R-devel: (pending)
mac-builder R-release: (pending)

## Reverse dependencies

One reverse dependency, eda4treeR 1.1.0, checked with
`.github/workflows/revdep-check.yaml` (`dev/revdep-check.R`): (re-run with
2.0.1 pending).
