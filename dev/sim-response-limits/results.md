# Limits on the response scale: delta method, limits recovered from those of the means, profile limits

Maintainer, 2026-12-23: "predictmeans must be statistically accurate and robust, not just match emmeans". The limits of
differences of back-transformed means were estimate +- t SE (the delta method: emmeans' `regrid()`, marginaleffects'
default). They are now profile limits: the smallest and largest value of sum c_i h(x_i) over the confidence region of
the means on the model scale, (x - m)' V^-1 (x - m) <= t^2 (`R/response-limits.R`). A third method was compared: limits
recovered from the limits of the means and their correlation (MOVER, Zou and Donner 2008). Percentage of data sets in
which the 95% limits miss on one side (nominal 2.5), the worst side over the cases of each row:

| Case (script) | delta method | MOVER | profile |
|---|---|---|---|
| two proportions, n = 20 to 200 (`sim.R binom`) | 5.3 | 7.1 | 3.8 |
| difference of differences of proportions, 20 to 200 per cell (`sim.R inter`) | 3.4 | 2.9 | 2.9 |
| `lm(log(y) ~ g)`, 4 to 20 per group, SD 0.2 to 1 (`sim.R lognormal`) | 5.7 | 3.0 | 2.9 |
| Poisson, 3 to 30 events in the smaller group (`sim.R poisson`) | 4.3 | 2.5 | 2.7 |
| two correlated logits, correlation 0 to 0.9, SE 0.2 to 0.8 (`sim.R corr`) | 8.3 | 4.6 | 3.9 |
| split plot `lmer(log(y))`, 4 blocks, Kenward-Roger df, by `predictmeans()` (`models.R lmer_log`) | 6.1 | | 3.3 |
| binomial `glmer`, 12 clusters (`models.R glmer`) | 4.9 | | 3.7 |
| Poisson `glm` with a covariate, 6 per group (`models.R poisson`) | 5.2 | | 2.8 |
| logistic, `average = "response"`, means and their difference (`models.R avg`) | 4.3 | | 3.3 |

Simulation errors: about 0.15 (`sim.R`, 20,000 data sets), 0.35 to 0.5 (`models.R`). Profile limits are 0 to 40% longer
than the delta method's where those are too short, and shorter for proportions near a half; MOVER's are up to 74%
longer for strongly correlated means. Profile limits of a pair leave out 0 exactly when the model-scale test with the
same df is significant, so a risk difference agrees with its odds ratio (not for averages of back-transformed cells,
another quantity, nor where the difference has df of its own).

**The search for the smallest and largest value** (second version, 2026-12-23; the first stopped where the inverse link is
flat, probit or cloglog probabilities of 0 or 1, and gave limits 0 to 0): against brute force, 1.12 million random pairs
(logit, probit, cloglog, cauchit, log, sqrt, x^2; correlations -0.95 to 1, SEs 0.1 to 6) at most 0.12% short, 780
contrasts of three or four means (additive, linear and full designs) at most 0.001% short. The tables here, run again
with it, are the same to simulation error (`inter` with 5,000 data sets, 0.23: worst side 3.1).

**Non-inferiority test at its margin** (5% one-sided, margin 0.1; `sim.R onesided`): 0.02 against 0.12 with 30, 100, 200
per group: delta method 9.3, 7.8, 6.2%; profile 2.7, 4.9, 4.2%. Exact binomial sums over all proportions, margins of 0 to
0.3 either way and 20 to 100 per group (`exact.R`): with at least 2 expected events and non-events the largest is 6.0%
(delta method 8.0%), with fewer 6.4% (11.7%). So the advice `rd_wald_few_events` (2026-12-22, a warning about the
delta-method test) is gone, and this directory replaces `dev/sim-rd-wald/`.

**Means averaged on the response scale**: the symmetric limits of a small mean miss on the high side and can lie below
0; the limits on the link scale of the average stay in the range (`models.R avg`: 0.6 to 3.3% a side, before 2.2 to 4.3).

**Simultaneous bands** of the difference of two lines on the response scale (`sim.R band`, 95%, 21 values of x):

| Model | critical value of the model scale | covers all | that of the response-scale differences | covers all |
|---|---|---|---|---|
| logit, two slopes, n = 30, 60 | 2.45, 2.45 | 95.1, 93.8 | 2.45, 2.47 | 95.1, 94.2 |
| logit, parallel, n = 40 (two cases) | 1.96 | 90.2, 91.4 | 2.27, 2.23 | 95.7, 95.2 |
| log, two slopes, n = 20 | 2.45 | 94.1 | 2.48 | 94.4 |
| log, parallel, n = 20 | 1.96 | 91.4 | 2.20 | 95.3 |

Parallel lines have one difference on the model scale but a different one at each x on the response scale. So
`covariatemeans(contr = )` and `semipred(contr = )` use the critical value of the response-scale differences (the
largest |t| over the covariate), never less than the model scale's (`pm_diff_resp()`, `R/covariatemeans.R`).

What does not change: estimates, SEs (delta method), the tests of no difference (on the model scale), ratios.
