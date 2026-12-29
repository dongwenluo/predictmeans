# Several contrasts of curves: size of the joint test and band

`semipred(contr = "pairwise", band = "simultaneous")` on four equal curves in split plots (treatments on whole plots,
11 times per plot, a curve per treatment, random blocks and whole plots). Run `sim.R <seconds> <seed> <blocks>
<gaussian|poisson>` several times with different seeds.

Percentage of data sets with a wrong difference (nominal 5%, Monte Carlo SE in brackets):

| Design | data sets | any pair, any time (`p.adj`, the band) | any pair, no adjustment for pairs (`p.value`) | one pair | a vs the average of b, c, d | pointwise limits, any pair, any time |
|---|---|---|---|---|---|---|
| gaussian, 4 blocks | 896 | 4.6 (0.7) | 16.9 (1.3) | 4.1 | 4.2 (0.7) | 59.7 (1.6) |
| gaussian, 8 blocks | 771 | 4.0 (0.7) | 15.7 (1.3) | 3.3 | 3.0 (0.6) | 62.8 (1.7) |
| Poisson, 6 blocks | 422 | 1.4 (0.6) | 6.9 (1.2) | 1.4 | 1.7 (0.6) | 53.3 (2.4) |

- `any pair`: the smallest `p.adj` below 0.05, the same as the simultaneous band leaving out 0 somewhere.
- `one pair` (the average over the six pairs) and `a vs the average`: the max-|t| test of one contrast alone.
- The level holds. For the Poisson fits the test is conservative (whole-plot df and the correction for the smoothing
  parameters), so small differences between curves are missed more often.
- Run 2026-12-29: seeds 1, 2 and 11 (4 blocks), 4 and 12 (8 blocks), 3 and 13 (Poisson); no fit failed.
