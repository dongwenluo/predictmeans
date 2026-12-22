# Predictive margins of svyglm fits: coverage of 95% intervals (dev/sim-survey-margins.R, 2026-12-22)

Finite population of 300 clusters of 40; covariate and outcome vary between clusters; the level of A depends on the
covariate (so each level has its own covariate mix). One-stage cluster samples of 10 or 30 clusters, `svyglm(y ~ A +
x)`, `weights = "rows"` margins (G-computation with the survey weights, = `survey::svypredmeans()`). Target: the
population's margins (census fit). 1000 samples per cell (Monte Carlo SE about 0.7 points at 95%); t limits with the
design df.

| model, clusters | coefficients only | + covariate part, no covariance (svypredmeans) | full linearization |
|---|---|---|---|
| gaussian, 10: means | 73.1 | 95.6 | 95.2 |
| gaussian, 10: difference | 94.3 | 94.3 | 94.3 |
| gaussian, 30: means | 78.0 | 96.6 | 95.8 |
| gaussian, 30: difference | 93.7 | 93.7 | 93.7 |
| logit, 10: means | 82.6 | 94.3 | 94.2 |
| logit, 10: difference | 92.9 | 93.1 | 93.4 |
| logit, 30: means | 81.4 | 94.9 | 94.3 |
| logit, 30: difference | 95.8 | 96.1 | 95.9 |

SEs of the coefficients only (the sample's covariate mix taken as fixed, predictmeans 2.0.2) under-cover single means
(73-83%); differences are fine with every method (the covariate part cancels exactly for an identity link). The full
linearization (one influence function: w_i (h(x_i(a)'b) - mu_a) / sum(w) + D' IF_beta,i, through
`survey::svyrecvar()`) is closest to 95%; `svypredmeans()` adds the two parts without their covariance.

apistrat / apiclus1 (awards; covariates ell, meals), SE of a mean, against a jackknife refit over replicate weights:
stratified gaussian 8.8 (coefficients) / 11.7 (svypredmeans) / 12.1 (full) / 12.2 (jackknife); clustered gaussian
9.8 / 22.0 / 26.5 / 30.0; clustered logit 0.050 / 0.074 / 0.084 / 0.093.
