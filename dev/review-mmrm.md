# mmrm fits: everything beyond the means (2026-12-31)

Question of the maintainer: why did `varcomp()`, `R2_model()`, `CookD()`, `permmodels()` and `bootmodels()` stop on
`mmrm` fits? No statistical reason: an mmrm fit is `gls()` with a within-subject covariance, and all five worked for
`gls`. The code had not been written. It is in `R/mmrm-parts.R` now.

## What each function does

| function | method | checked against |
|---|---|---|
| `varcomp()` | the covariance of the visits as a function of mmrm's variance parameters, SEs by the delta method from their covariance (inverse observed information) | `gls()` (us, csh, cs, ar1), `mmrm::VarCorr()`; SAS, below |
| `R2_model()` | Piepho's R2 from X, the coefficients and the covariance of the data | `gls()` to 1e-3; SAS, below |
| `CookD()` | each subject (or row) deleted, ML refit | refits from the formula; `gls()` times n/(n - p), see below; SAS, below |
| `bootmodels()` | responses drawn from the null model, the model refitted | level by simulation, below |
| `permmodels()` | Freedman-Lane with refits, with V fixed (`refit = FALSE`), and `"raw"` | identity permutation gives p = 1; level by simulation |
| `df_term()` | the df of the fit (`mmrm::df_1d()`) | `predictmeans()` |
| `residplot()`, `pm_check()` | normalized residuals, mmrm's own | `residuals(fit, type = "normalized")`; SAS, below |

Every structure of mmrm (`us`, `toep`, `toeph`, `ar1`, `ar1h`, `ad`, `adh`, `cs`, `csh`, `sp_exp`, `sp_gau`), with and
without a covariance per group and weights: (X' V^-1 X)^-1 from our V equals the fit's `beta_vcov` to 1e-11.

Notes.
- Cook's distances are those of `gls()` times n/(n - p): nlme multiplies the covariance of ML coefficients by
  n/(n - p), mmrm and SAS do not.
- Resampling compares statistics with the model-based covariance, also for Kenward-Roger and empirical fits: the refits
  have no adjusted one, and a p-value needs the same statistic on both sides.
- `tmb_object$fn()` and `$gr()` change the fit (its normalized residuals moved by 1.3 in a test): never used
  (`test-code-rules.R`).
- `residuals` of mmrm is a method: `residuals(fit, type = "normalized")`. `mmrm::residuals()` does not exist.
- Not for mmrm, and they say so: `se_ranef()`, `heritability()` (no random effects), `varcomp(test = TRUE)`.
  `residvariogram()` works when the data have coordinates.

## Against SAS (the maintainer's run of 2027-01-01)

`dev/sas/mmrm-varcomp.sas`, PROC MIXED on `mmrm::fev_data`; test `test-sas-mmrm.R`. Largest relative differences:

| quantity | fit with mmrm's default optimiser | fit with `optimizer = "nlminb"` |
|---|---|---|
| covariance parameters, ten structures | 2e-3 (a correlation of 0.007), else 5e-4 | 4e-5 |
| their SEs | 1.4e-4 | 2e-5 |
| R2 | 1.7e-5 | 1e-8 |
| normalized residuals (absolute) | 1.6e-4 | 2e-7 |
| Cook's distance of 197 patients | 3e-4 (absolute 1e-6) | the same: its refits use `nlminb` |

- The left column is mmrm's stopping point, not our formulas: L-BFGS-B stops a little short of the maximum (-2 REML
  higher by 1e-6), at most 0.001 SE from it. A user who needs SAS's digits fits with `optimizer = "nlminb"`.
- `CookD()` refits with `nlminb` first since this run (before: up to 0.2% from SAS). The resampling tests use the
  optimiser of the fit (`fit$optimizer`), by default mmrm's own order: with 14 subjects and `us`, 60% of the resampled data sets have no maximum (the covariance goes to
  singular); mmrm() fails on them, `nlminb` accepts them, and a bootstrap p-value of 0.016 became 0.13. Observed and
  resampled fits must be made alike: the refit of the observed data must give the fit's likelihood, else they stop. Such failures are counted and reported (note and advice).

## Level of the tests (nominal 5%, no effect)

`dev/sim-mmrm/resampling-level.R`, test of arm x visit (3 df), 4 visits, a strong visit effect; percent of true nulls
rejected (SE 1.1 with 400 data sets):

| test | 14 subjects, `us`, 15% missing | 24, `us`, 30% missing | 10, `ar1`, 15% missing |
|---|---|---|---|
| Wald chi-square | 21.4 | 16.0 | 7.8 |
| F, Satterthwaite (mmrm's default) | 14.8 | 12.0 | 3.5 |
| F, Kenward-Roger-Linear | 6.5 | 4.8 | 3.5 |
| `bootmodels()` | 6.5 | 4.8 | 4.0 |
| bootstrap, covariance of the full fit | 5.8 | 5.5 | 4.0 |
| `permmodels()` (Freedman-Lane, refits) | 5.0 | 4.2 | 5.0 |
| `permmodels(refit = FALSE)` | 19.3 | 14.0 | 5.5 |
| `permmodels(method = "raw")` | 6.0 | 5.2 | 3.5 |

- With `us`, the Wald chi-square test and the covariance held fixed (`refit = FALSE`) reject far too often; both take
  the covariance as known. With `ar1` (few parameters) `refit = FALSE` holds the level: no advice there.
- mmrm's default, Satterthwaite: too often with an unstructured covariance, because the F statistic is Hotelling's T^2
  divided by its df and is judged by F(q, nu) instead of F(q, nu - q + 1) with its factor.
- Kenward-Roger-Linear, the bootstrap and Freedman-Lane with refits hold the level.
- The bootstrap draws from the null model with an intercept only, although the visit effect is strong; drawing with the
  covariance of the full fit (`boot_v`) gives the same.

By the number of subjects (`satterthwaite-joint.R`; `satt-*.csv`; 15% missing at the later visits), Satterthwaite joint
test, Kenward-Roger-Linear in brackets:

| subjects | us, 4 visits | us, 6 visits | ar1 | csh | ad, adh, toep, toeph |
|---|---|---|---|---|---|
| 10 | 17.5 (6.8) | 35.7 (8.7) | 6.3 | 7.0 | 8.2-11.0 |
| 14 | 12.7 (5.9) | 30.9 (6.8) | 5.0 | 5.4 | 6.2-8.4 |
| 20 | 9.7 (6.3) | 14.2 (4.2) | | 5.8 | 5.4-7.2 |
| 30 | 7.0 (4.4) | 13.8 (7.0) | | 6.4 | 5.0-5.4 |
| 40 | 6.5 (5.1) | 9.2 (4.0) | | | |
| 60 | 6.8 (6.1) | 8.2 (5.3) | | | |
| 100 | 5.5 (5.2) | 6.7 (5.2) | | | |

By df method and covariance of the coefficients (`joint-methods.R`, complete data, 2 arms, 600 data sets; in brackets
the level by the formula of the advice):

| method | `vcov` | 14 subjects | 20 | 40 |
|---|---|---|---|---|
| Satterthwaite | model-based | 9.0 (8.7) | 6.2 (7.3) | 6.3 (6.0) |
| Residual | model-based | 14.2 (13.6) | 8.2 (10.3) | 7.3 (7.3) |
| Between-Within | model-based | 13.8 (13.0) | 7.8 (9.9) | 7.3 (7.1) |
| Satterthwaite | Empirical | 13.8 | 7.3 | 7.0 |
| Satterthwaite | Empirical-Jackknife | 6.2 | 4.5 | 5.2 |
| Satterthwaite | Empirical-Bias-Reduced | 9.0 | 6.2 | 6.3 |

The t test of one difference: 4-6.4% (`us`), up to 8% with 10 subjects for the structures with several correlations.

Advice `mmrm_few_subjects`: for `us` when the level by the formula (complete data) is at least 6%. What counts is the
number k of independent contrasts within subjects, not the df of the test: an arm effect averaged over the visits has
one and is exact for any number of arms; an interaction or visit effect has at most visits - 1 (3 arms, 14 subjects, 6
df: 9.2% by the formula, 9.8% simulated). Cells tested all equal (`joint-df.R`): 7.3 to 12.2% quoted, 7.0 to 13.7%
simulated. And for `toep`, `toeph`, `ad`, `adh` below 20 subjects. The df themselves are mmrm's
and are not changed: the user chose the method when fitting.

## Questions for an outside check

1. Is an mmrm fit the same model as `nlme::gls()` with the same within-subject correlation and variance structure?
2. With complete data and an unstructured covariance, is the Wald statistic of q contrasts of one between-subject
   effect a Hotelling T^2 with nu = N - (between-subject parameters) df?
3. Does a bootstrap test stay valid when resampled data sets on which the fit fails are left out, provided the observed
   fit was made by the same procedure and had to converge too?
4. Is a bootstrap p-value valid when the observed statistic uses the Kenward-Roger covariance and the refits the
   unadjusted one? (Our answer: no, so both use the unadjusted one.)
