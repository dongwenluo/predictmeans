# Genstat reference runs

`pm-reference.gen` asks Genstat's REML for:

1. **Oats split plot with a whole plot missing** (Block I, Golden Rain).
   pbkrtest's Kenward–Roger gives 9.25 df for the Variety differences, SAS's
   `DDFM=KR` 8.35 (it uses the observed information; `df_method = "Kenward-Roger"`).
   Genstat fits REML by average information (`METHOD=AI`), so its df may
   match either, or neither.
2. **AR(1) repeated measures with 5 of 48 values missing** — the same data
   as `dev/sas/pm-reference-ar1.sas` (`dev/sas/ar1.txt`). For AR(1), SAS's
   default `DDFM=KR` adds second-derivative terms; `KR(FIRSTORDER)` should
   match predictmeans.

The script was written without Genstat at hand; the first run may need small
syntax fixes. Reference values come only from the output Genstat writes
(the output window saved as a file, or the `.out` file), not from values
typed into chat.

## The first run (Genstat 23.1, 2026-11-13; output window pasted into chat)

1. **Oats, whole plot missing.** Variance components as SAS (Block 179.2,
   Block.Variety 131.3, residual 169.4). The Variety F test has **8.7** df,
   between SAS's observed-information Kenward–Roger (8.26) and pbkrtest's
   expected information (9.16): predictmeans' Kenward–Roger computed with
   Genstat's average-information matrix gives 8.75 (see the second run). Genstat's SEDs are the **unadjusted** ones
   (Variety 8.101, 7.609, average 7.937; the Kenward–Roger adjusted are
   8.18, 7.609), and its F statistic is Wald/df (1.28). Nitro and
   Variety.Nitro: 42.0 df.
2. **AR(1)** did not run as intended: Genstat added a residual term next to
   the AR(1) term on `Subj.Time` ("aliased random term", no convergence, no
   F-test df), because the 5 units with a missing response were dropped and
   `Subj.Time` was no longer the unit term. The script now asks REML to keep
   them (`MVINCLUDE=yvariate`), so that `Subj.Time` is the residual term with
   the AR(1) structure.

## The second run (AR(1) part, 2026-11-13; output window pasted into chat)

With `MVINCLUDE=yvariate` the AR(1) model fits:

- Variance parameters as SAS and `nlme::gls()`: residual variance 1.194,
  AR(1) correlation 0.6157.
- SEDs are the **unadjusted** ones, equal to predictmeans with
  `vcov_adjust = FALSE`: Group 0.4970; Time max 0.4139, min 0.2940;
  Time.Group max 0.6692, min 0.3912.
- Denominator df: Time.Group F 0.77 (Wald 2.32, as predictmeans) on **25.8**
  df. Kenward–Roger with the observed information (SAS, predictmeans) gives
  26.62, with the expected information (pbkrtest) 25.04. Kenward–Roger with
  Genstat's average-information matrix, A_ij = ½ y'P G_i P G_j P y (the
  matrix its REML iterations use), gives **25.76**, and **8.75** for the
  oats Variety test (Genstat 8.7). So Genstat's df are Kenward–Roger with
  the average information, while its SEDs and F statistics are not adjusted.
  `df_method = "KR-average"` gives these df (with `vcov_adjust = FALSE`
  also Genstat's SEDs).
- Time (3.71 on 25.6 df) and Group (5.62 on 11.7) are sequential (added in
  turn) tests, not SAS's Type 3, so they are not compared.

These are notes, not test references: a reference needs the output file.

## The second program (`pm-reference-2.gen`, to be run)

The oats split plot with four patterns of missing data, each testing a
different rule of predictmeans. What predictmeans gives (lmer REML), to
compare with Genstat's output once it is run (values from the output file
only):

| pattern | n | what it tests | predictmeans |
|---|---|---|---|
| A: whole plot I x GoldenRain + sub-plot II x Victory x 0.6 (= SAS run 3) | 67 | which Kenward-Roger information Genstat's df use | Variety F 1.21 on 8.30 (observed, = SAS), 9.14 (expected), 8.75 (average); unadjusted SEDs 7.813, 7.846, 7.364 |
| B: empty cell Victory x 0.6 (all blocks) | 66 | means over an empty cell (Genstat `PRESENT`) | Nitro means 79.39, 98.89, 114.22, 125.83; Variety 104.50, 109.79, 90.67; 0.6 - 0 compared on GoldenRain and Marvellous: 42.5 (SED 5.474) |
| C: sub-plot II x Victory x 0.6 | 71 | `aov(... Error())` by strata (predictmeans combines the strata) vs Genstat ANOVA (missing value estimated) and REML | REML: Variety F 1.38 on 9.91 / 9.99 / 9.95; aov strata: GoldenRain x 0 mean 79.94 |
| D: five scattered sub-plots | 67 | REML df with an unbalanced sub-plot stratum | Variety F 1.24 on 9.96 / 9.95 / 9.96; Nitro F 36.86 on 40.55 / 40.52 / 40.53 |

## Runs of 2026-11-14 (output files): reference tests

The maintainer ran both programs in Genstat 23.1 and saved the Output windows
as RTF. `rtf2txt.py` turned them into `genstat-results-2026-11-14-run1.txt`
(`pm-reference.gen`: oats with a whole plot missing, AR(1)) and `-run2.txt`
(`pm-reference-2.gen`: patterns A-D); the line with the user's working
directory is dropped. `parse-genstat.py` writes `genstat-results.csv` (383
printed values), tested in `tests/testthat/test-genstat-reference.R`.

What agrees (within one unit of Genstat's last printed digit), for all six
REML analyses:

- variance components (and the AR(1) correlation);
- predicted means (random terms excluded) and their SEDs (average, maximum,
  minimum, and within the same level of each factor): those of
  `vcov_adjust = FALSE`;
- the Wald tests that add the terms in turn (each computed from the full fit:
  the rows of the Cholesky factor of X'V^-1X for the term): Wald statistics,
  n.d.f.;
- their denominator df: Kenward-Roger with the average information
  (`df_method = "KR-average"`) in 17 of 18 tests;
- the F statistic: Kenward-Roger's scaling factor (average information) times
  Wald / n.d.f.; the factor is about 1 except for AR(1) Time (0.9959:
  3.7264 -> 3.71 as Genstat prints);
- pattern B (empty cell): Genstat's predictions averaging over the
  combinations present (`VPREDICT [PRESENTCOMBINATIONS=Variety, Nitro]`) equal
  predictmeans' means over empty cells (Nitro 79.39, 98.89, 114.22, 125.83;
  Variety 104.5, 109.8, 90.7), with the same SEs for Nitro.

What differs, and why:

- pattern B, Variety: d.d.f. 10.4 against Kenward-Roger 10.10 (average),
  10.19 (observed), 10.01 (expected); the Wald statistic agrees. It is the only
  rank-deficient model (the empty cell aliases one interaction coefficient),
  so Genstat's df probably treat the aliased parameter differently.
- pattern B, SEDs of the PRESENT predictions: Genstat gives those of the
  differences of the averages (0.6 against the others 5.214); predictmeans
  compares on the cells both means have (5.474), as decided after
  `dev/sim-empty-cells.R`.
- pattern B, `VPREDICT` for Variety: Genstat included the random term
  Block.Variety in the prediction (SEs 6.457, SEDs 3.871-4.181), a different
  prediction from the population means; not compared.
- pattern C, ANOVA by strata: Genstat estimates the missing value (113.0) and
  analyses the balanced design (Victory x 0.6 mean 120.7; SEDs Variety 6.88 on
  10 df, Nitro 4.46 on 44, Variety.Nitro 9.59 on 31.42, "not adjusted for
  missing values"). predictmeans' `aov(... Error())` combines the strata
  instead (Victory x 0.6 121.8; Variety SED about 6.63 on 9 df); Genstat's
  REML gives 121.5. The maintainer's decision (2026-11-14): estimate missing
  values as Genstat's ANOVA, with exact SEDs and a message recommending REML
  (`R/aovlist.R`, `test-aov-missing.R`): the means, stratum mean squares and
  the missing value now equal Genstat's.

## The third program (`pm-reference-3.gen`, run 2026-11-14)

Variance components and their s.e. for `varcomp()`, with edge cases: one-way
(Dyestuff), a component at zero (Dyestuff2), crossed (Penicillin), a random
slope (Orthodont) and a random intercept with AR(1). The s.e. of the 2026-11-14
runs are now parsed (table `vc`, key `se`) and equal `varcomp(information =
"average")` to the printed digits (`test-genstat-reference.R`); the default
observed information (as SAS) differs by up to 6% where plots are missing.
The run itself (`genstat-results-2026-11-14-run3.txt`, parsed by
`parse-genstat-varcomp.py` into `genstat-results-varcomp.csv`) agrees with
`varcomp(information = "average")` in all 26 values: Genstat centres age for
the random slope (lmer with `age - 11`), and its REML keeps the negative
Dyestuff2 component (-1.32, s.e. 1.36), which is the `aov` estimate.

## Tests of variance components (`pm-reference-4.gen`, run 2026-11-17: `genstat-results-2026-11-17-run4.txt`)

REML deviances of full and reduced models for `varcomp(test = TRUE)`
(`R/vc-test.R`); the change in deviance is the LRT. predictmeans' values:
Oats (complete) Block.Variety 7.66146, Block 4.97820; Orthodont with an
uncorrelated random slope (`age || Subject`): intercept variance 1.77110,
slope variance 3.68794.

Run of 2026-11-17 (Genstat 23.1). Oats: deviances 418.76 (full), 426.42
(Block.Variety dropped), 423.73 (Block dropped): LRT 7.66 and 4.97, as
predictmeans (7.661, 4.978). Orthodont: Genstat centres covariates ("All
covariates centred"), so its `Subject + Subject.age` is lmer's
`(1 | Subject) + (0 + agec | Subject)` with agec = age − 11: the slope
variance LRT 252.19 − 250.17 = 2.02 (predictmeans 2.018). Dropping the
intercept, Genstat estimated a negative slope variance (−0.245), which lme4
and SAS do not allow: not comparable. Random intercept + AR(1): 252.19 −
252.11 = 0.08, φ = 0.0472, as SAS and predictmeans (0.0770). The deviance
omits constants, so only differences compare with lme4's.

`type1-exam8.2.gen` (first run 2026-11-25 with covariates centred, Genstat's default:
`genstat-results-2026-11-25-type1-centred.txt`, a different model, not a reference; rerun with CADJUST=none: `genstat-results-2026-11-25-type1.txt`, the reference; all Wald statistics of both orders
= `type1_basis = "fitted"`; every d.d.f. Genstat prints is the term's Type II (KR, average information) d.d.f.): Genstat REML Wald tests of the Exam 8.2 clone trial (data inline),
parallel to `dev/sas/type1-exam8.2.sas`, for `anova(type = "I", type1_basis = "fitted", ddf = "KR-average")`
and `anova(type = "II", ddf = "KR-average")`; two orders of the fixed terms. R values in the header.

`heritability.gen` (runs 1 and 2, 2026-11-25, `genstat-results-2026-11-25-heritability.txt` and `-run2.txt`: components, BLUE variance 2.212, BLUP variance 1.760 and VHERITABILITY 0.7988 (= Cullis, Oakey) agree; all in `test-heritability.R`): REML of two simulated data sets (data inline) for `heritability()`:
genotypes random with the average variance of differences of BLUPs (Cullis) and VHERITABILITY if available,
genotypes fixed (Piepho), half-sib families with plots (single-tree h2). R values in the header.


- `variogram-slatehall.gen` -> `genstat-results-2026-11-25-variogram-slatehall.txt` (run by the maintainer
  2026-11-25): Slate Hall residuals (regression on replicates + variety; AR1 x AR1 REML, components as the REML
  Guide) and FVARIOGRAM in grid and directional forms. Reference for `residvariogram()` on a row x column grid
  (`test-variogram.R`; data in `tests/testthat/_data/variogram/`): 47 lags, counts exact, gamma to 6e-9.

- `ar1ar1-slatehall.gen` (2026-11-26, to run; data inline): reference for `corAR1xAR1()` (dev/review-ar1ar1.md, S4): Slate
  Hall, variety fixed, AR1 x AR1 residuals alone, with a nugget, with random replicates, and both; variance
  parameters, deviance, Wald d.d.f., variety means and all SEDs to 8 decimals (VPREDICT).

## Spatial grid regression kit (2026-11-29; `tests/testthat/test-genstat-grid.R`)

The maintainer uploaded a frozen regression kit (prepared with another AI). It uses the simulated 15 x 10
trial (147 of 150 plots observed), with LVIS (3 variances and 1 variance) and R SpATS PSANOVA bases passed
as `bs = "user"` smooths. The bases were projected off span{1, c, r, cr} on the planned grid; the
workarounds are described in `dev/review-semireg-2.md` section 3.
- Fixture: `tests/testthat/fixtures/genstat-grid-v1.rds`, plain data only.
- Contents: the R results at commit 75ecf98, and the results of three Genstat 24.20 reruns
  (`rerun_lvis_separate`, `rerun_lvis_common`, `boundary_psanova`). The positive-constrained PSANOVA
  rerun is excluded.
- Passes on the branch after step A: 211 checks, including the Genstat means, SEDs, surface,
  variances and residual variogram.
- Genstat output: `spatial-grid-2026-11-29/04_convergence_rerun_output.txt`, the Output window of the reruns.
  Uploaded 2026-11-29 together with the `boundary_psanova_*.csv` exports. The PSANOVA means and SEs in the
  CSVs equal the fixture's Genstat values exactly.
- To run (2026-11-29): `pspline2d-product-run.md`, Genstat's own cubic tensor spline (product interaction) on the
  same trial, the outside check still missing for the default `bs = "pspline2d"`.

- `spatial-slatehall.gen` (2026-11-30, run by the maintainer, output `genstat-results-2026-11-30-spatial-slatehall.txt`):
  the spatial models of the article "Spatial analysis of a field trial", section 3 (after Williams, VSNi blog
  2026-11-04), with and without blocking, on a common fixed part. Deviance and mean SED equal predictmeans' for the
  blocks, AR1 x AR1 without blocks, SpATS (`center = FALSE`) and LVIS (V2DSPLINE DIFFORDER=1, DEGREE=1); AR1 x AR1
  with blocks differs by 0.22 (Genstat's negative column variance), thin-plate by design (full THINPLATE basis
  against mgcv's rank 30). Test: `test-genstat-spatial.R`.
