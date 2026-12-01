# Smoke test of the semireg simulation scripts on the 2.0 API (2026-11-29, review-semireg-2 H)

predictmeans 2.0.0 (branch after block 2 step G), lme4 2.1.0, R 4.6.2. Two replications per scenario, to check
that each script runs; the numbers are not results (MC SE 0.15). Seeds are fixed in each script (per data set:
1000 + i, 2000 + i, ... as written there; `sim-curve-difference.R` set.seed(11)). Each script now reports how many
data sets failed, or stops when all do (before, errors inside `tryCatch()` gave NULL and the summary said nothing).

| script | command | ran |
|---|---|---|
| sim-curve-difference.R | `Rscript dev/sim-curve-difference.R 2 .` | 3 families x 2 data sets, 0 failed |
| sim-semipred-deriv.R | `Rscript dev/sim-semipred-deriv.R 2 out.rds` | k = 6, 15: 2 data sets each |
| sim-semipred-df.R | `... 2 out.rds` | 2 designs x 2 |
| sim-semireg-df.R | `... 2 out.rds` | sd_plot 0.2, 0.4: 2 each |
| sim-semireg-glmm-df.R | `... 2 out.rds` | 2 x 2 |
| sim-semireg-lrt.R | `... 2 out.rds log` | 2 shapes x 2 |
| sim-semireg-tmb-df.R | `... 2 out.rds log` | 2 of 2 fits |
| sim-vc-test.R | `... 2 out.rds log` | cases a, b: 2 each |
| sim-vc-defaults.R | `Rscript dev/sim-vc-defaults.R A 2 outdir 19` | scenario A: 2 + 1 |

Changes: `prt` dropped, `covariateV` -> `at`, `smoothZ = list(smZ(x, k = 8, by = g, group = TRUE))` ->
`s(x, by = g, bs = "os", k = 8)`, `simultaneous = TRUE` -> `band = "simultaneous"`, the 1.x `pred_df` columns
(`LL`, `UL`, `response.LL`) -> the 2.0 tables (`pairs`, `slopes`: `conf.low`, `conf.high`, `response.conf.low`),
`pm_vc_test(method = "exact")` -> `"auto"`. `sim-curve-difference.R` gives `unconditional = FALSE` explicitly for
its conditional bands (2.0's default for generalized fits is the correction) and takes `nsim` as its first argument.
