# gam() with random effects as s(., bs = "re"): Satterthwaite df (the default) against the residual df

## The tests of predictmeans (`sim-default.R`, 2026-12-29)

Split plots with 4 or 6 blocks, 3 treatments on whole plots, 10 times, block SD 0.5, whole-plot SD 0.4, residual SD 0.4,
a curve per treatment, no effect in the data. Rejection rates at 5%:

| Test | 4 blocks (776 sets): Satterthwaite | residual df | 6 blocks (395 sets): Satterthwaite | residual df |
|---|---|---|---|---|
| two treatments at time 5 | 6.1% | 8.0% | 4.1% | 5.1% |
| `pm_joint()` of the three | 5.8% | 9.4% | 4.8% | 6.6% |
| two curves, average along time | 5.8% | 7.9% | 4.2% | 5.2% |
| a factor within the whole plots | 7.6% | 7.6% | 6.8% | 6.6% |
| random slopes: two slopes (`pm_slopes()`) | 5.3% | 7.9% | 4.8% | 5.8% |
| random slopes: two means | 4.9% | 7.5% | 6.3% | 8.6% |
| random slopes: joint test of the means | 4.8% | 7.9% | 5.8% | 7.8% |
| Poisson counts: two treatments | 3.9% | 6.3% | 2.8% | 4.3% |
| Poisson counts: joint test | 4.3% | 7.7% | 5.3% | 7.1% |
| binomial proportions: two treatments | 5.3% | 8.2% | 3.3% | 5.8% |

Simulation error (one SE): 0.8 points (4 blocks), 1.1 (6 blocks). In no case are the Satterthwaite df worse by more than
that, so they are the default in all of them. The df are Satterthwaite's with the variances of the random effects and
the residual as estimated and the smoothing parameters of the ordinary smooths held, as in `semireg()`. The factor
within the whole plots has about 100 df either way, so its extra rejection is no matter of df: the shrunken curve leaves
a small bias (0.4 SE) in an effect that alternates along time (324 other sets: 7.4% with the curves, 4.0% with
unpenalised ones, 4.9% with the true curve; its SE equals the SD of the estimates).

Seeds 1, 2, 6 (4 blocks) and 3, 4 (6 blocks). Seed 5 stopped at a fit whose random effects were all estimated at 0
(Poisson, z tests): `pm_joint()` of its result said that it kept no df; fixed, with a test.

## The simplest cases, earlier (`sim.R`, 2026-12-29)

The difference of two treatments, no effect, tested at 5%, with every variance as estimated (also those of the smooths),
and the size that the advice `gam_residual_df` names. Split plot as above (`log` mean 1 + these for the counts).
Randomized blocks: 3 treatments, 4 plots each per block, block and residual SD 0.5. Rejection rates:

| Fit | 4 blocks (884 sets): residual df | the advice says | Satterthwaite df | 6 blocks (672 sets): residual df | the advice says | Satterthwaite df |
|---|---|---|---|---|---|---|
| split plot, `method = "REML"` | 9.7% | 9.3% | 4.5% | 7.1% | 7.6% | 4.3% |
| split plot, GCV (mgcv's default) | 9.5% | 9.3% | 4.5% | 7.0% | 7.6% | 4.2% |
| split plot, 30% of the rows lost | 10.0% | 9.1% | 5.7% | 6.0% | 7.5% | 4.6% |
| split plot, Poisson counts (z tests) | 10.0% | 9.7% | 4.4% | 8.2% | 7.9% | 4.9% |
| randomized blocks, the difference | 5.8% | 5.0% | 5.8% | 4.5% | 5.0% | 4.5% |
| randomized blocks, one mean (limits that miss it) | 9.6% | 10.3% | 5.8% | 7.6% | 8.5% | 5.1% |

Simulation error (one SE): 0.7 to 1.0 points. "The advice says": the average of the size named by `gam_residual_df`
(`R/gam-random-df.R`), given or not. Within blocks the residual df are right, and no advice is given there. Seeds 1, 2
(4 blocks) and 3, 4 (6 blocks), 105 seconds each.
