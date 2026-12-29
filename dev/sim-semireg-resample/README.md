# permmodels() and bootmodels() of semireg() fits: size of the tests

`sim.R` (2026-12-29): split plots, 3 treatments on whole plots, 8 times, block SD 0.5, whole-plot SD 0.3, residual SD
0.4, the curve sin(time/2) in every treatment. `y ~ A + s(time, k = 5) + (1 | Block) + (1 | wp)`, the test of A, 99
permutations or bootstrap samples. True nulls rejected at 5%:

| Blocks | sets | `permmodels()` | `bootmodels()` | Kenward-Roger F of `anova()` |
|---|---|---|---|---|
| 4 | 366 | 4.9% | 4.6% | 4.1% |
| 6 | 68 | 4.4% | 2.9% | 4.4% |

One SE: 1.1 points (4 blocks), 2.6 (6 blocks, a small run). No sign that a test rejects too often; only the test of a
whole-plot treatment under a common curve was simulated, not the straight-line parts of curves by treatment.

Seeds 1, 2 (4 blocks) and 3 (6 blocks), 600 seconds each; seed 4 (4 blocks), 1800 seconds.
