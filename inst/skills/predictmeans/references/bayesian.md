# Bayesian fits (brms, rstanarm, MCMCglmm)

```r
pm <- predictmeans(brms_fit, "A", adj = "tukey")
summary(pm)
pm$means; pm$pairs; advice(pm)
ggplot2::autoplot(pm, type = "draws")
```

- Means, pairs, contrasts, curves and slopes come from the posterior draws (`pm_draws()`): posterior medians,
  posterior SDs, equal-tailed credible intervals and the probability of direction (`pd`). There are no df and no
  p-values: report credible intervals and pd, not "significance".
- `response` columns of pairs and contrasts: the difference of the back-transformed means of each draw.
- `adj` gives simultaneous bands and letters; `equivalence` gives `p.rope`.
- `pm_joint()` / `contrastmeans(joint = TRUE)`: contour probability (`p.contour`) instead of an F test.
- `bias_adjust = TRUE`: the mean over the random effects per draw. Zero-inflated and hurdle families:
  `mean_type = "overall"`. Ordinal families: `mean_type = "prob"` or `"mean_class"`.
- Survival (brms weibull, exponential, lognormal with `cens()`, cox): time or hazard ratios; `survmeans()` for
  curves and medians.
- `varcomp()`, `R2_model()` (Nakagawa per draw), `pm_check()` (Rhat, ESS, divergences), `residplot()` (traces).
- MCMCglmm keeps no data: `predictmeans(fit, "A", data = d)` or `fit$data <- d`.
- Report advice `posterior_not_converged` (Rhat > 1.01 or ESS < 400) and `posterior_few_draws` (< 1,000 draws).
- Not available (stops with a message): permutation and bootstrap tests, `semipred()`, `varcomp(test = TRUE)`,
  `CookD()`, `se_ranef()`, `heritability()`, MCMCglmm with several responses. Use `pp_check()` for posterior
  predictive checks. Supported families and terms: `?pm_draws`.
