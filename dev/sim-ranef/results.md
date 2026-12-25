# Coverage of the 95% limits of se_ranef() (2026-12-25)

`Rscript dev/sim-ranef/sim.R <case> 75` (or 90) seconds per case, 659 to 1311 fits; Monte Carlo SE of the coverage at
most 0.7, of `slope` and `lme_ar1` 0.8 and 1.0. "Known": `vcov_adjust = FALSE`, normal limits, the variance parameters
taken as known. "Adjusted": the default since 2026-12-25 for REML fits (`pm_mse_rule()`, `R/ranef-mse.R`):
prediction-error variance + 2 x the variance the estimated parameters add, t limits with Satterthwaite df. "Largest":
the effect with the largest |BLUP| of each fit. Width: adjusted / known. Fits with a variance at zero are counted and
left out (their effects and SEs are 0 either way).

| Case | Effects | Known: all | largest | Adjusted: all | largest | Width | Variance at zero |
|---|---|---|---|---|---|---|---|
| 4 blocks, 4 treatments | blocks | 85.9 | 85.3 | 98.4 | 98.5 | 1.69 | 11% |
| 6 blocks, 4 treatments | blocks | 88.2 | 87.2 | 96.8 | 97.6 | 1.37 | 4% |
| Split plot, 6 blocks, 3 x 4 | blocks | 88.1 | 84.5 | 97.5 | 97.3 | 1.43 | 8% |
| | whole plots | 88.7 | 86.7 | 96.7 | 96.4 | 1.33 | |
| Random slopes, 10 subjects x 5 | intercepts | 82.0 | 81.1 | 95.3 | 98.4 | 1.53 | 3% |
| | slopes | 85.0 | 84.9 | 95.4 | 96.8 | 1.40 | |
| 30 genotypes, 3 replicates | genotypes | 92.0 | 87.2 | 95.6 | 96.8 | 1.15 | 1% |
| 100 genotypes, 3 replicates | genotypes | 94.2 | 91.9 | 95.0 | 96.2 | 1.03 | 0% |
| `lme()`, AR(1) errors, 12 subjects x 8 | subjects | 83.6 | 80.5 | 96.0 | 96.8 | 1.60 | 0% |
| `semireg()`, smooth trend, 8 subjects x 10 | subjects | 91.9 | 90.5 | 94.9 | 95.1 | 1.12 | 0% |

## The added variance at the data or its expected value

With W the covariance of the variance parameters and d the derivatives of a prediction, the added variance is d W d'. It
can be taken at the observed data (used here, as by `pm_fa()`; Booth and Hobert 1998 argue for it) or as its expected
value (Prasad and Rao 1990; Harville and Jeske 1992; what the SAS manual describes for `DDFM=KR`). A trial of both in
the same fits (a prototype, 837 to 1215 fits per case):

| | At the data | Expected value |
|---|---|---|
| Coverage of all effects, 7 kinds of effects | 95.7 to 98.4 | 95.6 to 97.7 |
| Quarter with the largest effects | 96.2 to 98.5 | 94.4 to 97.6 |
| the same, 30 genotypes | 96.3 | 94.4 |
| Width | 1 to 9% wider | |

Both are sound. At the data, extreme effects, which are the ones selected, keep their coverage. The mean over data sets
of the first is the second, with the same derivatives and the same W: a SAS run (`dev/sas/se-ranef-kr.sas`) equals them
to 1.3e-6.

## SAS's rule in the same fits

SAS `DDFM=KR` differs in two choices: the expected value, and df = 2 var^2/Var(var), var without the added variance
(here: 2 mse^2/Var(var)). Coverage (largest effect in brackets) and mean half-width of the 95% limits, random intercepts
of variance 1, 747 to 773 fits a case, Monte Carlo SE at most 0.4 (the largest effect about 0.5 to 1.0):

| Case | `se_ranef()` | half-width | SAS `DDFM=KR` | half-width |
|---|---|---|---|---|
| 4 blocks | 98.3 (98.3) | 1.97 | 99.5 (99.5) | 2.97 |
| 6 blocks | 97.3 (97.8) | 1.46 | 98.4 (97.9) | 1.87 |
| 30 genotypes | 95.2 (96.4) | 1.21 | 95.3 (92.6) | 1.23 |

SAS's limits are too wide with few blocks, and too short for the best of many genotypes.

## Questions for an outside check

- Check: is the plug-in prediction-error variance of a BLUP, at REML estimates, too small on average by the
  Kackar-Harville term, so that the estimated mean squared error adds that term twice (Prasad and Rao 1990)?
- Check: does SAS PROC MIXED with `DDFM=KR` also inflate the prediction-error variances of the random effects?
- Check: for a covariance linear in its parameters, is the derivative of the prediction-error covariance C by a
  parameter of G equal to B dG B', with B = [0; I] - A Z and A the matrix that gives (beta_hat, u_hat) = A y?
- Check: is an added variance taken at the observed data, instead of its expected value, a conditional mean squared
  error in the sense of Booth and Hobert (1998)?
