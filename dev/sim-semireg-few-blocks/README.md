# Pairs of semireg() means at one time in split plots with few blocks

The question (deep review of 2026-12-29): in a small simulation the pairs of `semireg()` curves in split plots with 4
blocks rejected 8-9% of true nulls at 5%. A defect of the Satterthwaite df, or chance?

`sim.R` (2026-12-29): 3 treatments on whole plots, 10 times, no effect, block SD 0.5, residual SD 0.4; whole-plot SD 0.4,
or 0.15, often estimated near 0. Rejection rates at 5% (one SE: 0.7 points):

| Blocks, whole-plot SD | sets | a curve per treatment: pair at time 5 | pair at time 10 | a common curve (Kenward-Roger) | exact test (analysis of variance of the plot means) |
|---|---|---|---|---|---|
| 3, 0.4 | 1098 | 5.1% | 5.0% | 4.7% | 4.3% |
| 4, 0.4 | 1050 | 4.5% | 5.2% | 3.7% | 3.5% |
| 4, 0.15 | 1066 | 5.8% | 4.7% | 5.6% | 5.4% |
| 6, 0.4 | 1056 | 4.2% | 5.6% | 4.6% | 4.6% |

Chance. The pairs hold 5% within the simulation error, also with 3 blocks and with a whole-plot variance near 0, so
there is nothing to correct and no advice to give. In the few data sets whose whole-plot SD is estimated far below the
true one (0.4) every test rejects too often, the exact one too (19-30%): that is what a 5% test does in such data sets,
not a fault of the df.

Seeds 1 (4 blocks), 2 (0.15), 3 (3 blocks), 4 (6 blocks), 420 seconds each.
