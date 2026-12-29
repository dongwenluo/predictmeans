# gam() with random effects as s(., bs = "re"): the residual df and the df the advice gives

`sim.R` (2026-12-29): the difference of two treatments, no effect, tested at 5%. Split plot: 3 treatments on whole
plots, 10 times per plot, block SD 0.5, whole-plot SD 0.4, residual SD 0.4 (`log` mean 1 + these for the counts).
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
