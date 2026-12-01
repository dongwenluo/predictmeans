## Small brms fits saved for tests/testthat/test-bayes.R (no Stan compilation in the tests). The compiled model is
## dropped (fit@stanmodel), which leaves the draws, data and formula the tests use. Run from the package root:
##   Rscript dev/bayes/make-test-fits.R
library(brms)
d <- lme4::cbpp
fit <- brm(incidence | trials(size) ~ period + (1 | herd), data = d, family = binomial(), chains = 2, iter = 2000,
           warmup = 1000, refresh = 0, seed = 2026)
fit$fit@stanmodel <- methods::new("stanmodel")
saveRDS(fit, "tests/testthat/_data/brms-cbpp.rds", compress = "xz")
