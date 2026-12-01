# SAS reference output for df methods

`survival.sas` (to be run; Step C2): PROC PHREG (Efron, Breslow, strata, robust SEs by institution, gamma and
log-normal shared frailty) and PROC LIFEREG (Weibull, log-normal, exponential) on the lung data (`lung.txt`, inlined): LS-means of ph.ecog, differences, hazard ratios, parameter
estimates and covariance, for native `coxph`/`survreg` adapters. Run 2026-11-30 (SAS OnDemand): PHREG writes no
LS-means table (no intercept); the first version of the program then exported a stale LIFEREG table as
`phreg_robust_lsmeans.csv` and `phreg_frailty_*_lsmeans.csv` (ignore them); the program now asks PHREG for differences
and hazard ratios only.


`Omega.sas` and `Tables 5 & 6 foot_mv in one go.sas`: Piepho's own %omega macro and Table 5/6 program (full model only), for reference.
`piepho-table6.sas` (run 2026-11-23, `piepho-table6-results.csv`): Piepho (2023)
Table 6, lamb-level R2 of the cumulative probit model for the 16 covariate
subsets of the foot-shape data. `first_k` (each subset's coefficients paired
with the first k columns of yr b1 b2 b3) reproduces the published table in all
16 rows (to 0.01); `match` (the subset's own covariates) agrees with R
(ordinal::clmm, nAGQ = 10) to 0.01. The published values are wrong for the 12
subsets other than yr, yr b1, yr b1 b2, yr b1 b2 b3; Table 5 (full model) is
right.
`se-ranef.sas` (run 2026-11-24, SAS OnDemand; output `se-ranef-sas-output.pdf`;
BLUPs and Std Err Pred in `se-ranef-results.csv` and
`tests/testthat/_data/se-ranef-sas.rds`): PROC MIXED `RANDOM ... / SOLUTION` on Oats made
unbalanced (7 of 72 plots deleted: whole plot I x Marvellous and three subplots; data
inline). At SAS's variance estimates (Block 284.80, Block:Variety 110.97, residual 171.54)
`se_ranef(type = "prediction")` equals Std Err Pred for all 23 levels to 1e-4 (SAS's 4
decimals), and the BLUPs to 2e-4. At lme4's own REML fit (284.96, 110.97, 171.53) the SEs
agree to 1.7e-4 relative. Test: `test-se-ranef.R`.
`type1-exam8.2.sas` (runs 1-3 2026-11-25, `type1-exam8.2-sas-output.pdf`; test in `test-tree-examples.R`): Type 1 tests of the Exam 8.2 clone trial (data inline), to see whether
PROC MIXED builds sequential hypotheses from X'V^-1X (as Genstat) or from X'X (as lmerTest): X'X. `anova(type = "I")`
equals SAS with DDFM=KR and SATTERTHWAITE; Type 3 too, the nested term contcompf*std included.
`pm-reference-emptycells.sas` (run 2026-11-18, `sas-results-2026-11-18-emptycells.txt`; every value agrees, and the hypotheses equal SAS Type IV here): Type III F tests
with an empty cell (oats without Victory x 0.6), written as contrasts on the
cell means, for `anova()` (`R/anova.R`, `pm_type3_map_cells()`; the same
contrasts are in `tests/testthat/test-anova-empty.R`).

`pm-reference.sas` runs PROC MIXED with `DDFM=CONTAIN`, `BETWITHIN`,
`SATTERTHWAITE` and `KR` on four data sets and exports covariance parameters,
Type 3 tests, LSMEANS, differences and fixed-effect solutions as CSV files.
The data are in `oats.txt` (Yates oats, identical to `nlme::Oats`) and
`rep.txt` (12 subjects, 2 groups, 3 times).

Those CSV files, from an actual SAS run, are the reference values for tests.
Tables typed into chat, or produced by a chatbot, are not reliable: the two
sets received so far (2026-11) had wrong variance components, estimates and
SEs for the unbalanced and repeated-measures designs (see below).

## Checked in R (lme4 REML, emmeans/pbkrtest KR, predictmeans containment)

Design 1, balanced oats (N = 72):

| quantity | R | chat tables |
|---|---|---|
| variance components B, B×V, residual | 214.48, 106.06, 177.08 | same |
| Variety GR−Vic estimate, SE, KR df | 6.875, 7.0789, 10 | same |
| Variety Marv−Vic estimate | 12.1667 | 12.2083 (wrong) |
| Nitro 0.6−0.0 estimate, SE, KR df | 44, 4.4358, 45 | same |
| (GR,0.0)−(Vic,0.0) SE, KR df | 9.7150, 30.2 | 44.0, then 30.23 |
| cell mean (GR,0.0) SE, KR df | 9.1070, 16.1 | 14.3, then 12.82 (wrong) |
| containment df Variety, Nitro, V×N | 10, 45, 45 | same |

Design 2a, whole plot Block I × Golden Rain removed (N = 68):

| quantity | R | chat tables |
|---|---|---|
| variance components B, B×V, residual | 179.22, 131.32, 169.41 | 228.51, 112.55, 179.52 (wrong) |
| Variety LSMEANS GR, Marv, Vic | 103.2, 109.79, 97.63 | 97.69, 109.83, 97.63 (wrong) |
| GR−Vic estimate, SE (unadj / KR), KR df | 5.53, 8.10 / 8.16, 9.25 | 0.06, 7.62 / 7.67, 9.31 (wrong) |
| containment df Variety, Nitro | 9, 42 | same |
| KR F-test df Variety, Nitro | 9.16, 42.0 | 9.18, 42.0 |

Design 2b, also Block II × Victory × 0.6 removed (N = 67):

| quantity | R | chat table |
|---|---|---|
| variance components B, B×V, residual | 188.74, 118.59, 171.02 | 212.15, 118.84, 169.54 (wrong) |
| GR−Vic estimate, KR df | 4.92, 9.27 | 3.74, 9.38 (wrong) |
| containment df Variety, Nitro | 9, 41 | same |

Design 3, repeated measures, `TYPE=UN` (complete and balanced, so the REML UN
estimate is the pooled within-group covariance, 10 df):

| quantity | R (also by hand from subject differences) | chat tables |
|---|---|---|
| UN(1,1), UN(2,2), UN(3,3) | 2.5868, 2.9373, 3.1482 | 2.4317, 2.5893, 3.1977 (wrong) |
| Group A−B estimate, SE | 2.3000, 0.9761 | 2.3000, 0.9518 (SE wrong) |
| Time 3−1 estimate, SE | 5.2000, 0.1007 | 5.2000, 0.0850 (SE wrong) |
| Time 2−1 estimate, SE | 2.6417, 0.1028 | 2.6417, 0.0612 (SE wrong) |
| (A,T3)−(B,T3) estimate, SE | 4.8500, 1.0244 | 4.8500, 1.0324 (SE wrong) |
| CONTAIN / BETWITHIN df | 30 / 10 (Group), 20 (Time) by the documented rules | same |

The integer df (containment, between-within) follow SAS's documented rules
and agree everywhere; they are what `df_method = "containment"` is tested on.

## The first real SAS run (SAS OnDemand, 2026-11-12)

The maintainer ran `pm-reference.sas` in SAS Studio and sent the results page
as PDF (16 PROC MIXED runs: CONTAIN, BETWITHIN, SATTERTHWAITE, KR on four data
sets). `sas-results-2026-11-12.txt` is its text (`pdftotext -layout`),
`parse-sas-results.py` turns it into `sas-results.csv` (one row per table row,
at SAS's printed precision), and `compare-sas.R` compares every value with
predictmeans (lme4 REML; `gls()` with an unstructured covariance for the
repeated measures).

**A bug in the script:** list input read `Variety` as 8 characters
(`GoldenRa`), so `Variety='GoldenRain'` never matched. `Oats_MissWP` was the
full data (72 observations used) and `Oats_Miss` lacked only Block II ×
Victory × 0.6 (71). The comparison uses the data SAS actually used; the script
now sets `length Variety $ 10` and needs one more run for the missing whole
plot.

Agreement within one unit of SAS's last printed digit:

| | balanced (72) | one plot missing (71) | repeated measures, UN |
|---|---|---|---|
| variance components | all | Block 220.63 vs 220.60 (flat REML surface: −2RLL 520.37982970 in lme4, 520.37982974 in SAS); others agree | all 6 |
| LSMEANS, differences: estimates | all | all | all |
| SEs | all | within 4e-5 (relative), from the variance components above | all |
| CONTAIN df | all | all | all (30) |
| SATTERTHWAITE df | all | all | SAS ≈ 10; predictmeans used the residual df (30) for `gls` — now `df_method = "Satterthwaite"` gives SAS's values |
| KR df | all | 1% higher in predictmeans (e.g. 9.87 vs 9.79, 31.46 vs 31.3) | SAS ≈ 9–10; predictmeans 30 |
| Type 3 F (KR: scaled F) | all | all | — |
| BETWITHIN df | not in predictmeans | | |

**KR** (now `df_method = "Kenward-Roger"`, the default; with it, BETWITHIN, CONTAIN and
SATTERTHWAITE every df of this run agrees with SAS): SAS's DDFM=KR uses the observed information (the Hessian of the REML
log-likelihood) for the covariance of the variance parameters; pbkrtest, and
so predictmeans and emmeans, use the expected information. In balanced data
they coincide. With the observed information (by numerical derivatives) the
71-observation design gives 9.786, 9.968, 31.31, 44.66 and SE 9.94948 — SAS's
9.79, 9.97, 31.3, 44.7 and 9.9495. Satterthwaite in predictmeans already uses
the Hessian, which is why it matches SAS.

**BETWITHIN** (now `df_method = "between-within"`, `R/df-betwithin.R`; all
BETWITHIN values above agree): SAS splits the within-subject df into
subject-by-effect interactions: Variety 10 (Block × Variety), Nitro 15 (Block × Nitro),
Variety × Nitro 30 (Block × Variety × Nitro; 29 with the missing plot); in the
repeated measures Group 10, Time 10, Group × Time 10 (not Time 20 as guessed
in the table above).

**The tables above:** the R values for the balanced oats and the
unstructured repeated measures are confirmed by SAS (e.g. Marvellous − Victory
12.1667, UN(1,1) 2.5868); the chat tables were wrong. The missing-whole-plot
values (2a, 2b) are confirmed by the second run (below).

**Genstat (sent at the same time):** `Nitro` was a `VARIATE`, so its model has
a linear nitrogen effect (1 df), not the factor of the SAS runs. Fitted that
way in R: the variance components (214.5, 108.1, 168.7–168.8), F values and
predictions agree; Genstat's SED for Variety, 3.750, is sqrt(2 × 168.8 / 24)
(residual variance only; the marginal SED, as SAS LSMEANS and predictmeans
give, is 7.079), i.e. its predictions included the Block.Variety random term;
its denominator df for Variety in the unbalanced designs (8.7, 8.8) differ
from both KR (9.16, 9.13) and Satterthwaite (8.26, 8.33). The repeated
measures failed in Genstat (ASREML fault 1009).

## The second SAS run (fixed script, 2026-11-12)

These values are the package's SAS reference tests:
`tests/testthat/_data/sas/proc-mixed-reference.csv.gz` and
`tests/testthat/test-sas-reference.R` (all 16 runs, every value).


`sas-results-2026-11-12-run2.txt` / `sas-results-run2.csv`: the same 16 runs
with the intended data (68 and 67 observations). `compare-sas.R` reads the
observation counts and builds each data set as that run did:
`Rscript dev/sas/compare-sas.R <lib> dev/sas/sas-results-run2.csv`.

With `df_method` = "containment", "between-within", "Satterthwaite" and
"Kenward-Roger" (observed information; then called "KR-SAS") (and `gls` for the repeated measures), every value agrees within one
unit of SAS's last printed digit: all 60 variance components, 272 LS-means
and 976 differences (estimates, SEs, df) and 48 F tests with their df — except
65 LS-mean SEs off by about 2e-5 (relative), where the REML iterations
stopped. SAS confirms the R values of the tables above for 2a and 2b
(variance components 179.22, 131.32, 169.41 and 188.74, 118.59, 171.02;
Variety LS-means 103.15, 109.79, 97.625). With a whole plot missing the
expected and observed information differ much more than with one subplot
missing: Kenward-Roger df for Golden Rain − Victory 9.25 (pbkrtest,
`"KR-expected"`) against SAS's 8.35 (`"Kenward-Roger"`), and 9.16 against 8.26 for
the Variety F test. Between-within: Variety 9, Nitro 15, Variety × Nitro 27.

## The Tukey–Kramer run (SAS OnDemand, 2026-11-13)

`pm-reference-adjust.sas`: Tukey–Kramer adjusted differences of the LS-means
of Variety and Variety × Nitro on the 68-observation oats data, `DDFM=KR`,
with `ADJDFE=ROW` and `ADJDFE=SOURCE` (SAS's default). Results page as text
in `sas-results-2026-11-13-adjust.txt` (session URLs removed), parsed by
`parse-sas-adjust.py` into `sas-results-adjust.csv`, tested in
`tests/testthat/test-sas-adjust.R`.

- `adj = "tukey"` equals `ADJDFE=ROW` in all 69 differences: estimates, SEs,
  Kenward–Roger df, p-values and adjusted p-values (within SAS's last printed
  digit). Each pair is adjusted with its own df.
- `ADJDFE=SOURCE` uses the denominator df of the term's F test for every pair
  (Variety 8.26; Variety × Nitro 42, also for the pairs across whole plots
  whose own df are 22.2, so those are adjusted too liberally); its values are
  the same formula with that df. predictmeans keeps the row df.
- Confidence limits: SAS's `Lower`/`Upper` are `conf.low`/`conf.high` of
  `pairs`; its Tukey-adjusted limits (`AdjLower`/`AdjUpper`) are estimate ±
  `qtukey(0.95, k, df) / sqrt(2)` × SE, which predictmeans does not report.
  Both agree within 4e-5 (relative): the REML estimates of SAS and lme4
  differ by about 1e-5 where their iterations stop.

## The AR(1) run (SAS OnDemand, 2026-11-13)

`pm-reference-ar1.sas`: AR(1) repeated measures with 5 of 48 values missing
(`ar1.txt`, simulated), with `DDFM=KR`, `KR(FIRSTORDER)`, `KR2`,
`SATTERTHWAITE` and `BETWITHIN`. Results page as text in
`sas-results-2026-11-13-ar1.txt`, parsed into `sas-results-ar1.csv`
(`parse-sas-results.py` now also tells runs apart by their titles), and
tested in `tests/testthat/test-sas-ar1.R`.

- `"Kenward-Roger"` equals `KR(FIRSTORDER)` in every LS-mean, difference,
  SE, df and Type 3 F test (Group 5.00 on 12.6 df; Time 3.65 on 26.6). Its
  df also equal those of SAS's default `KR` and of `KR2`; their SEs are
  smaller (Group A 0.3474 and 0.3500 against 0.3538) because they add terms
  in the second derivatives of the AR(1) covariance, which depend on how it
  is parameterised.
- Satterthwaite and between-within agree everywhere. The Satterthwaite df
  of a test with several df (Fai and Cornelius 1996) depend on the basis of
  the contrasts: with successive differences Time had 25.48 df, with SAS's
  Type 3 basis (each level against the last) 26.11, as SAS. `pm_joint()`
  now uses SAS's basis when no `ctrmatrix` is given. Kenward-Roger does not
  depend on the basis (26.62 either way).

`pm-reference-varcomp.sas` (run 2026-11-14; results in
`sas-results-2026-11-14-varcomp.txt`, parsed by `parse-sas-varcomp.py` into
`sas-results-varcomp.csv`, tested in `test-sas-reference.R`): reference SEs and confidence limits of
variance components for `varcomp()` (`COVTEST CL ASYCOV`): oats with and
without missing plots, a random intercept and slope (unstructured), a random
intercept with AR(1), unstructured repeated measures, AR(1) with missing
values, a component estimated at zero (Dyestuff2) and crossed random effects
(Penicillin). The estimates of the 16 runs and the AR(1) run are already
compared in `test-sas-reference.R`. All estimates, standard errors and
limits of variances agree to the printed digits; the covariances' SEs of the
unstructured model equal the delta method from predictmeans' observed
information. SAS's limits for covariances and correlations are Wald on the
natural scale; predictmeans' are on the Fisher z scale (not compared).

## Tests of variance components (`pm-reference-vctest.sas`, run 2026-11-17: `sas-results-2026-11-17-vctest.txt`)

Reference for `varcomp(test = TRUE)` (`R/vc-test.R`). PROC MIXED fits each
model in full and reduced form (the LRT is the change in -2 Res Log
Likelihood); PROC GLIMMIX's COVTEST gives the LRT with SAS's p-value
(chi-bar-square on the boundary), the reference for the p-values of step 2.
predictmeans' LRTs, to compare with the run:

| case | test | predictmeans LRT |
|---|---|---|
| Orthodont `(age \| Subject)`, -2RLL 442.637 | drop the term | 66.5328 |
| | drop the slope, `(1 \| Subject)` | 4.36583 |
| | covariance 0, `(age \|\| Subject)` | 0.677894 |
| Oats `(1 \| Block/Variety)`, -2RLL 529.029 | Block.Variety variance 0 | 7.66146 |
| | Block variance 0 | 4.97820 |
| cbpp, binomial, Laplace | herd variance 0 | 14.0053 |

Run of 2026-11-17 (SAS OnDemand; the results page as text). Every LRT agrees
(differences of the -2 Res Log Likelihood in the iteration histories;
`tests/testthat/test-vc-test.R`):

| case | SAS | predictmeans |
|---|---|---|
| Orthodont: drop `(age \| Subject)` | 509.16950 − 442.63669 = 66.53281 | 66.53281 |
| drop the slope | 447.00252 − 442.63669 = 4.36583 | 4.36583 |
| covariance 0 (`type=vc`) | 443.31458 − 442.63669 = 0.67789 | 0.67789 |
| Oats: Block×Variety | 536.68997 − 529.02851 = 7.66146 | 7.66146 |
| Oats: Block | 534.00671 − 529.02851 = 4.97820 | 4.97820 |
| cbpp: herd (Laplace) | 198.05840 − 184.05256 = 14.00584 | 14.0053 |
| Orthodont: random intercept + AR(1), ρ = 0 | 447.00252 − 446.92551 = 0.07701 (ρ̂ 0.0472) | 0.07701 (glmmTMB, `dispformula = ~0`) |

The AR(1) case is the residual AR(1) of PROC MIXED's `REPEATED`; in glmmTMB
that is `ar1()` with `dispformula = ~0` (with a separate residual variance it
is another model).

GLIMMIX COVTEST p-values, the reference for the p-values of step 2:
Orthodont no slope (UN(2,1) = UN(2,2) = 0, mixture ½χ²₁ + ½χ²₂) 0.0747;
Oats Block 0.0128 and Block×Variety 0.0028 (½χ²₀ + ½χ²₁); cbpp herd < .0001.
`zerog` (drop the whole term, 3 df) is reported as a standard test (unadjusted
χ²₃). `covtest indep` did not test the covariance: it gave the zero-G test
again (66.53, 3 df); the covariance reference is PROC MIXED's `type=vc` fit.

## ordinal.sas (run 2026-11-26: ordinal-results-2026-11-26.pdf; test-ordinal-sas.R)

Reference for the ordinal models of B1-B3a (`R/ordinal.R`): PROC LOGISTIC cumulative
logit (Newton = observed information, as `clm`; Fisher = expected, as `vglm`), probit,
cloglog and adjacent-category links, and PROC GLIMMIX (Laplace) for `clmm` with its
containment df, on `ordinal::wine` and the 6-cluster data of `test-ordinal.R` (data
inline). Output: parameter estimates and covariances to 16 digits (HTML, saved as
PDF); every predictmeans number for these models is computed from them in R.

Results: clm = Newton and vglm = Fisher scoring to SAS's 4 decimals (estimates, SEs: the
vglm/clm SE difference is expected vs observed information); class probabilities to 4e-7;
probit, cloglog, adjacent-category (= minus vglm acat) to 1e-4; clmm = GLIMMIX Laplace to
6e-5 (variance 2.6e-6). df: GLIMMIX containment gives 57 within judges (predictmeans had
60: the 3 extra cut points were not subtracted; fixed) and 53 for a treatment between 6
clusters, where predictmeans keeps the inner-outer 4 (z-like df rejected 11% at 5% in the
simulation). The `%show` macro's 16-digit tables did not print; the
procedures' own tables were enough at 1e-4. Cause (2026-11-26): the titles contain
commas, so SAS read several arguments and stopped the macro; the calls now quote
their titles with `%str()`.

## glimmix-trials.sas (run 2026-11-29: glimmix-trials-results-2026-11-29.pdf; test-inner-outer.R)

Question: for events/trials data, does GLIMMIX count rows or trials in the df within
clusters? Data `io_clusters()` of `test-inner-outer.R` (8 clusters, Trt between, W within,
48 rows of 10 trials), quadrature with 3 points.

Results: covariance 0.1450 (SE 0.1095), -2 log L 183.51, F 0.05 / 1.27 / 0.89 for Trt, W,
Trt*W; `glmer(nAGQ = 3)` gives the same (test). DDFM=CONTAIN: Den DF 38 for all three terms
(rows: 48 - 8 - 2), = predictmeans `options(predictmeans.inner_outer_count = "rows")` for W
and Trt:W (for Trt predictmeans keeps the 6 between-cluster df). DDFM=BETWITHIN: 6 for all
three terms, with events/trials and with one row per trial (480 rows; covariance 0.1443).
So SAS counts rows; no SAS option counts trials (predictmeans' default, 470, chosen on the
simulation `dev/sim-df-io-trials.R`).

## survival-bayes.sas (2026-12-01, run 2026-12-01)

Bayesian survival models for the outside reference of predictmeans' Bayesian survival quantities
(dev/review-bayes.md, E4): LIFEREG and PHREG with BAYES statements and a PROC MCMC Weibull model with a random
institution effect, on the lung data with ecog < 3. Please upload the results PDF and the CSV files of `~/pm_sas_out`
(`bayes_*_draws.csv`, `bayes_mcmc_summaries.csv`). predictmeans reads the draws through a `pm_draws()` adapter and must
reproduce the summaries computed in SAS from the same draws; the fits are compared with the brms fixtures.

Run on 2026-12-01: results page `survival-bayes-results-2026-12-01.pdf`; its posterior medians and intervals in
`survival-bayes-results.csv` (copied to `tests/testthat/_data/sas/`), tested in `test-bayes.R` against predictmeans on
the brms fits (b): LIFEREG log time ratios within 0.005, PHREG hazard ratios within 1.1%, PROC MCMC time ratios,
S(t) and medians within 4.5% (its intercept and age coefficient mixed poorly: ESS 14 and 15 of 4000). The CSV files
of the draws were not uploaded, so the same-draws check (a) is still open.
