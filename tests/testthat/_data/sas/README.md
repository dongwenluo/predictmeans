# SAS PROC MIXED reference values

`proc-mixed-reference.csv.gz`: the tables printed by SAS PROC MIXED for
`dev/sas/pm-reference.sas` (in the package sources), run by the maintainer in
SAS OnDemand for Academics (SAS Studio), 2026-11-12 ("Results: Program 2",
the run with the fixed script). The results page was saved as PDF, its text
extracted with `pdftotext -layout` (`dev/sas/sas-results-2026-11-12-run2.txt`)
and parsed by `dev/sas/parse-sas-results.py` (`dev/sas/sas-results-run2.csv`);
this file keeps the columns the tests use. Values have the precision SAS
printed.

16 runs: four data sets (Yates' oats split plot, `nlme::Oats`; the same
without Block I x Golden Rain, 68 observations; also without Block II x
Victory x 0.6, 67; a repeated-measures trial, 12 subjects x 3 times, with an
unstructured covariance) x `DDFM=CONTAIN`, `BETWITHIN`, `SATTERTHWAITE`, `KR`.
Tables: covariance parameters (`covparms`), number of observations (`nobs`),
fixed-effect solutions (`solution`), Type 3 tests (`tests3`), LS-means
(`lsmeans`) and their differences (`diffs`).

`proc-mixed-adjust.csv.gz`: the Tukey-Kramer differences of LS-means printed
by `dev/sas/pm-reference-adjust.sas` (2026-11-13, "Results: Program 4"; text
in `dev/sas/sas-results-2026-11-13-adjust.txt`, parsed by
`dev/sas/parse-sas-adjust.py`): Variety and Variety x Nitro on the 68
observations, `DDFM=KR`, `ADJDFE=ROW` and `ADJDFE=SOURCE`.

`proc-mixed-varcomp.csv.gz`: the covariance parameter tables (estimate,
standard error, lower and upper limit; `COVTEST CL`) printed by
`dev/sas/pm-reference-varcomp.sas` (2026-11-14; text without the session URLs
in `dev/sas/sas-results-2026-11-14-varcomp.txt`, parsed by
`dev/sas/parse-sas-varcomp.py`): oats with and without missing plots, a random
intercept and slope (unstructured), a random intercept with AR(1),
unstructured repeated measures, AR(1) with missing values, Dyestuff,
Dyestuff2 (a component at zero) and Penicillin (crossed).

## Bayesian survival, same draws (2026-12-02)

`bayes-mcmc-draws.csv.gz` (PROC MCMC draws b0-b4, sigma, sd_inst), `bayes-phreg-draws.csv.gz` (PROC PHREG BAYES
draws of ecog1, ecog2) and `bayes-mcmc-summaries.csv` (SAS's DATA-step summaries of the derived quantities) from
`dev/sas/survival-bayes.sas`, run by the maintainer 2026-12-02 (OUTPOST files exported with PROC EXPORT; columns the
test uses kept). Checked by the "SAS same draws" test in `test-bayes.R`.

`semireg-gauss-proc-mixed.csv`: PROC MIXED REML on the design columns of a `semireg()` fit
(`y ~ s(x, by = A, bs = "os", k = 6) + (1 | id)`, gaussian; `dev/sas/semireg-reference.sas`, model 1), run by the
maintainer in SAS OnDemand for Academics on 2026-12-07 (Results window saved as text); values at full precision
(PROC PRINT, BEST16.). Variances, the six curve values at x = -1, 0, 1, and three differences with their SEs and
Satterthwaite df (SAS frees the smoothing variances, so its df differ a little from `semipred()`'s). Test:
`test-semipred-sas.R` (variances, estimates and SEs to 1e-4 relative; the agreement is about 5e-6).

`semireg-pois-proc-glimmix.csv`: PROC GLIMMIX (METHOD=LAPLACE) on the design columns of a Poisson `semireg()` fit
(`y ~ s(x, A:B, bs = "os", k = 6) + (1 | id)`, no data for the cell a:v; `dev/sas/semireg-reference.sas`, model 2),
run by the maintainer in SAS OnDemand for Academics on 2026-12-07 (Results window saved as text, full precision):
three variances with their SEs, the nine curve values of the observed cells at x = -1, 0, 1 with SEs, and
a:u - b:u (the common cell B = u). Test: `test-semipred-sas.R` (variances 1e-3, estimates 1e-3, SEs 2e-3: GLIMMIX's
SEs include the smoothing-parameter uncertainty, as semipred()'s default for a generalized fit; conditional SEs
are 3-5% smaller). An earlier example with variances at the boundary was not comparable.

`proc-mixed-mmrm.csv.gz`: PROC MIXED on `mmrm::fev_data` (`dev/sas/mmrm-varcomp.sas`), run by the maintainer in SAS
OnDemand for Academics on 2027-01-01 (Results window saved as PDF, full precision): covariance parameters of ten
structures with SEs, limits and their asymptotic covariance, Cook's distance of each patient (ML, iterative), scaled
residuals, and Piepho's R2 computed in PROC IML. Test: `test-sas-mmrm.R`.
