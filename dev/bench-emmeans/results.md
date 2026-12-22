# Results: bench-emmeans (whole calls, median seconds)

R 4.6.2, predictmeans 2.0.2, emmeans 2.0.4, lme4 2.1.0, pbkrtest 0.5.5; median of 5 runs; 2026-12-22.

Each call: the means and all pairs with the adjustment, with limits (emmeans: summary of emmeans() and of
pairs(), infer = TRUE). predictmeans also gives the letters, LSDs, advice and the df basis.

| workload | predictmeans (s) | emmeans (s) | ratio | same means |
|---|---|---|---|---|
| lm, 3 factors x covariate, 1000 rows, A (6 means, Tukey) | 0.034 | 0.047 | 0.72 | yes |
| lmer split plot (Oats), nitro:Variety (12 means, Tukey, KR) | 0.076 | 0.411 | 0.18 | yes |
| lmer, 40 genotypes x 3 sites (480 rows), gen (40 means, 780 pairs, Tukey, KR) | 0.112 | 2.623 | 0.04 | yes |
| glmer binomial (cbpp), period (4 means, Holm) | 0.039 | 0.043 | 0.91 | yes |
