# Contrasts and joint tests of semireg() means: size at 5%

`sim.R` (2026-12-29): split plots, 3 treatments on whole plots in 4 or 6 blocks, 10 times per plot, one curve per
treatment; all curves equal. Block SD 0.5, whole-plot SD 0.4, residual SD 0.4. Rejection rates at 5%:

| Test | 4 blocks (1938 trials) | 6 blocks (1056 trials) |
|---|---|---|
| `contrastmeans()`: a1 against the average of a2 and a3 at time 5, a curve per treatment (Satterthwaite) | 5.3% | 6.1% |
| `pm_joint()`: equal means at time 5, a curve per treatment (joint Satterthwaite F) | 5.4% | 5.9% |
| the same F of `gam()`, random effects as `s(., bs = "re")`, on its residual df | 8.8% | 8.0% |
| `contrastmeans()`, one common smooth (Kenward-Roger) | 5.2% | 5.7% |
| `pm_joint()`, one common smooth (Kenward-Roger) | 4.5% | 6.6% |

Simulation error (one SE): 0.5 points with 4 blocks, 0.7 with 6. The F statistics of `semireg()` and `gam()` are the
same to 0.01: only the denominator df differ (median 10 and 17, against the residual df).
Seeds 1, 11, 12 (4 blocks) and 2, 13 (6 blocks).
