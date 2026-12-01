## Small brms fits saved for tests/testthat/test-bayes.R (no Stan compilation in the tests). The compiled model is
## dropped (fit@stanmodel), which leaves the draws, data and formula the tests use. Run from the package root:
##   Rscript dev/bayes/make-test-fits.R
library(brms)
d <- lme4::cbpp
fit <- brm(incidence | trials(size) ~ period + (1 | herd), data = d, family = binomial(), chains = 2, iter = 2000,
           warmup = 1000, refresh = 0, seed = 2026)
fit$fit@stanmodel <- methods::new("stanmodel")
saveRDS(fit, "tests/testthat/_data/brms-cbpp.rds", compress = "xz")

## Survival (D6): Weibull models of the lung data, right censoring coded for brms (cens = 1: censored, as brms reads
## it; Surv() codes the other way round). Without random effects (flat priors on the coefficients, brms' default)
## for the comparison with survreg(), and with a random institution effect.
l <- survival::lung
l <- l[stats::complete.cases(l[, c("time", "status", "ph.ecog", "sex", "age", "inst")]) & l$ph.ecog < 3, ]
l$ecog <- factor(l$ph.ecog)
l$sex <- factor(l$sex)
l$inst <- factor(l$inst)
l$cens <- as.integer(l$status == 1)
w0 <- brm(time | cens(cens) ~ ecog + sex + age, data = l, family = weibull(), chains = 2, iter = 2000,
          warmup = 1000, refresh = 0, seed = 2026)
w0$fit@stanmodel <- methods::new("stanmodel")
saveRDS(w0, "tests/testthat/_data/brms-weibull.rds", compress = "xz")
w1 <- brm(time | cens(cens) ~ ecog + sex + age + (1 | inst), data = l, family = weibull(), chains = 2, iter = 2000,
          warmup = 1000, refresh = 0, seed = 2026)
w1$fit@stanmodel <- methods::new("stanmodel")
saveRDS(w1, "tests/testthat/_data/brms-weibull-inst.rds", compress = "xz")
