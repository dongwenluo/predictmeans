# Delta-method (Wald) non-inferiority test of a risk difference: type I error

`dev/sim-rd-wald.R`: one-sided 5% test of H0: p1 - p2 <= -0.1 at the boundary, n per group, 200,000 data sets per
row; data sets with 0 or n events in a group left out (a logit fit gives no SE there; column `separated`).

| n | p1 | p2 | fewest expected events or non-events | rejection rate |
|---|---|---|---|---|
| 30 | 0.02 | 0.12 | 0.6 | 9.9% |
| 100 | 0.02 | 0.12 | 2 | 8.0% |
| 200 | 0.02 | 0.12 | 4 | 6.5% |
| 500 | 0.02 | 0.12 | 10 | 5.7% |
| 30 | 0.10 | 0.20 | 3 | 5.6% |
| 50 | 0.10 | 0.20 | 5 | 6.0% |
| 100 | 0.10 | 0.20 | 10 | 5.3% |
| 30-500 | 0.40 | 0.50 | 12-200 | 4.6-5.1% |

Below about 10 events (or non-events) in a group the test rejects too often (up to twice the level); from 10 on it is
within 5.0-5.7%. Advice `rd_wald_few_events` (R/advice.R) is triggered by fewer than 10 observed events or non-events
in a level of a pair tested with `equivalence_scale = "response"`. Full output: `out.txt`.

(Rule 1 review, 2026-12-22: the script's column now takes the fewest of all four expected counts, n p1, n (1 - p1),
n p2, n (1 - p2); it was n p1 or n (1 - p2), which gives the same values for every row above, so the table stands.
The advice counts events per cell of the factors that share a model term with the term (y ~ f * site: f by site),
and only where the trials are known: whole numbers of events and non-events.)
