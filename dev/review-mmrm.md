# mmrm fits: everything beyond the means (2026-12-31)

Question of the maintainer: why did `varcomp()`, `R2_model()`, `CookD()`, `permmodels()` and `bootmodels()` stop on
`mmrm` fits? No statistical reason: an mmrm fit is `gls()` with a within-subject covariance, and all five worked for
`gls`. The code had not been written. It is in `R/mmrm-parts.R` now.

## What each function does

| function | method | checked against |
|---|---|---|
| `varcomp()` | the covariance of the visits as a function of mmrm's variance parameters, SEs by the delta method from their covariance (inverse observed information) | `gls()` (us, csh, cs, ar1), `mmrm::VarCorr()`; SAS: `dev/sas/mmrm-varcomp.sas`, not run yet |
| `R2_model()` | Piepho's R2 from X, the coefficients and the covariance of the data | `gls()` to 1e-3; SAS part 4 |
| `CookD()` | each subject (or row) deleted, ML refit | refits from the formula; `gls()` times n/(n - p), see below; SAS part 2 |
| `bootmodels()` | responses drawn from the null model, the model refitted | level by simulation, below |
| `permmodels()` | Freedman-Lane with refits, with V fixed (`refit = FALSE`), and `"raw"` | identity permutation gives p = 1; level by simulation |
| `df_term()` | the df of the fit (`mmrm::df_1d()`) | `predictmeans()` |
| `residplot()`, `pm_check()` | normalized residuals, mmrm's own | `residuals(fit, type = "normalized")`; SAS part 3 |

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

The t test of one difference: 4-6.4% (`us`), up to 8% with 10 subjects for the structures with several correlations.

Advice `mmrm_few_subjects`: for `us` when the level by the formula (complete data; `joint-df.R` checks it: 7.3 to 12.2%
quoted, 7.0 to 13.7% simulated) is at least 6%; for `toep`, `toeph`, `ad`, `adh` below 20 subjects. The df themselves are mmrm's
and are not changed: the user chose the method when fitting.

## Questions for an outside check

1. Is an mmrm fit the same model as `nlme::gls()` with the same within-subject correlation and variance structure?
2. With complete data and an unstructured covariance, is the Wald statistic of q contrasts of one between-subject
   effect a Hotelling T^2 with nu = N - (between-subject parameters) df?
3. Does SAS PROC MIXED `INFLUENCE(EFFECT= ITER=)` with METHOD=ML divide Cook's distance by the rank of X and use the
   covariance without the factor n/(n - p)?
4. Is a bootstrap p-value valid when the observed statistic uses the Kenward-Roger covariance and the refits the
   unadjusted one? (Our answer: no, so both use the unadjusted one.)
