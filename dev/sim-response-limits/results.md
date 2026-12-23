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

**Third version** (2026-12-23, after a review). "At most 0.001% short" held for 3 or 4 means and the links tried, not in
general: contrasts of more than 8 means could be up to 23% short (cauchit, 10 groups, 99.63%: -0.486, true -0.524), and
pairs with a back-transformation that rises and falls (sin, Taylor adjustment) never looked inside the region. The
starts now come from dynamic programming: the budget |z|^2 = 1 of the region is shared among the means in steps of
1/32, which finds the best share for independent and for equally correlated means, and the climb refines it. Checked on
two sets of random contrasts of 3 to 50 means, against searches from many more starts:

| Problems | sides | more than 0.1% short | worst |
|---|---|---|---|
| used while writing it (3 to 50 means) | 2,470 | 2 | 3.5% (arcsine, random correlations of mixed sign) |
| new seeds (3 to 40 means) | 1,368 | 0 | 0.04% |
| binomial tables among both | | 0 | below 0.01% |
| pairs: sin, x^2, Taylor, logit, probit (250 pairs each) | 2,500 | 0 | 0.00001% |

**Very large SEs** (2026-12-24, another review with an optimiser of its own, about 2,700 sides): 0 of 1,600 sides short
with SEs up to 20, but 5 of 494 with SEs of 20 to 150 on the link scale and general correlations (worst 7.6%: probit, 15
means, q = 4): h goes from one end to the other between two angles of the search. Where q SE is above 40 the search now
takes 2 to 8 times as many angles: the three saved cases are right to 0.001%, and 0 of 234 new sides (seeds 7, 8, 21)
were more than 0.001% short. Such a contrast takes 1 to 4 seconds.

So: found for pairs (the whole region is scanned) and for independent or equally correlated means; for other
correlations of 3 or more means it is a search from many starts, very good but not a proof.

`p.equiv` is the level at which the limit reaches the margin: each search gives a point, the line from the means
through it says where the margin is met, and the next search is there (3.6 searches a contrast and side on average,
before 7.3). The same values as by false position to 4e-9 (2,704 tests from 48 models), in half the time.

**Non-inferiority test at its margin** (5% one-sided, margin 0.1; `sim.R onesided`): 0.02 against 0.12 with 30, 100, 200
per group: delta method 9.3, 7.8, 6.2%; profile 2.7, 4.9, 4.2%. Exact binomial sums over all proportions, margins of 0 to
0.3 either way and 20 to 100 per group (`exact.R`): with at least 2 expected events and non-events the largest is 6.0%
(delta method 8.0%), with fewer 6.4% (11.7%). So the advice `rd_wald_few_events` (2026-12-22, a warning about the
delta-method test) is gone, and this directory replaces `dev/sim-rd-wald/`.

**Means averaged on the response scale**: the symmetric limits of a small mean miss on the high side and can lie below
0; the limits on the link scale of the average stay in the range (`models.R avg`: 0.6 to 3.3% a side, before 2.2 to 4.3).

Their df in mixed models (`average-df.R`, 2026-12-24: split plot, 5 blocks, `lmer(log(w) ~ g*h + (1 | b/h))`, means of g;
% missed on the low and high side, nominal 2.5; simulation error about 0.15 to 0.2 a case):

| block SD, effect of h | fits | median df: average / link-scale mean | df of the average (`response.df`, used) | df of the link-scale mean |
|---|---|---|---|---|
| 0.3, 1.5 | 5,802 | 8.1 / 4.8 | 2.5, 2.3 | 1.9, 2.1 |
| 0.8, 1.5 | 5,802 | 5.0 / 4.2 | 3.0, 2.5 | 2.1, 2.0 |
| 0.8, 3 | 5,804 | 6.3 / 4.2 | 2.6, 2.4 | 1.6, 1.4 |
| 1.5, 1.5 | 5,870 | 4.3 / 4.1 | 2.7, 2.9 | 2.2, 2.6 |
| all | 23,278 | 5.5 / 4.2 | 2.7, 2.5 | 2.0, 2.0 |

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
