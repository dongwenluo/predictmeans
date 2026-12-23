## Small brms fits saved for tests/testthat/test-bayes*.R (no Stan compilation in the tests). The compiled model is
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

## E2 (2026-12-01): more brms families. Zero-inflated and hurdle Poisson (counts with a random group effect),
## cox() of the lung data, cumulative logit of ordinal's wine data (random judge effect).
set.seed(11)
zd <- data.frame(A = factor(rep(c("a", "b", "c"), 80)), g = factor(rep(1:12, each = 20)))
zd$y <- ifelse(stats::runif(240) < 0.3, 0, stats::rpois(240, exp(0.5 + 0.4 * as.numeric(zd$A) +
                                                              stats::rnorm(12, 0, 0.3)[zd$g])))
for (fam in c("zero_inflated_poisson", "hurdle_poisson")) {
  f <- brm(y ~ A + (1 | g), data = zd, family = brmsfamily(fam), chains = 2, iter = 2000, warmup = 1000,
           refresh = 0, seed = 2026)
  f$fit@stanmodel <- methods::new("stanmodel")
  saveRDS(f, paste0("tests/testthat/_data/brms-", sub("_poisson", "", fam), ".rds"), compress = "xz")
}
cx <- brm(time | cens(cens) ~ ecog + sex + age, data = l, family = cox(), chains = 2, iter = 2000, warmup = 1000,
          refresh = 0, seed = 2026)
cx$fit@stanmodel <- methods::new("stanmodel")
saveRDS(cx, "tests/testthat/_data/brms-cox.rds", compress = "xz")
data(wine, package = "ordinal")
co <- brm(rating ~ temp + contact + (1 | judge), data = wine, family = cumulative("logit"), chains = 2, iter = 2000,
          warmup = 1000, refresh = 0, seed = 2026)
co$fit@stanmodel <- methods::new("stanmodel")
saveRDS(co, "tests/testthat/_data/brms-cumulative.rds", compress = "xz")

## E6, E7 (2026-12-01): the other ordinal families on the wine data; zero-inflated and hurdle Poisson with zi / hu
## modelled by a factor
for (fam in c("sratio", "cratio", "acat")) {
  f <- brm(rating ~ temp + contact + (1 | judge), data = wine, family = brmsfamily(fam, "logit"), chains = 2,
           iter = 2000, warmup = 1000, refresh = 0, seed = 2026)
  f$fit@stanmodel <- methods::new("stanmodel")
  saveRDS(f, paste0("tests/testthat/_data/brms-", fam, ".rds"), compress = "xz")
}
zd$B <- factor(rep(c("x", "y"), each = 120))
for (fam in c("zero_inflated_poisson", "hurdle_poisson")) {
  pz <- if (startsWith(fam, "hurdle")) "hu" else "zi"
  f <- brm(bf(y ~ A + (1 | g), stats::as.formula(paste(pz, "~ B"))), data = zd, family = brmsfamily(fam), chains = 2,
           iter = 2000, warmup = 1000, refresh = 0, seed = 2026)
  f$fit@stanmodel <- methods::new("stanmodel")
  saveRDS(f, paste0("tests/testthat/_data/brms-", sub("_poisson", "", fam), "-modelled.rds"), compress = "xz")
}

## E5 (review of E1-E4): a non-default link and a mean averaged over another factor (zero-inflated Poisson, softplus
## link log(1 + exp(eta))), and a hurdle negative binomial (zero truncation with a shape), both y ~ A + B + (1 | g).
## (Not sqrt: mu = eta^2 does not identify the sign of each cell's eta, and the chains settle at opposite signs.)
set.seed(12)
zb <- data.frame(A = factor(rep(c("a", "b", "c"), 80)), B = factor(rep(c("x", "y"), each = 120)),
                 g = factor(rep(1:12, each = 20)))
zb$y <- ifelse(stats::runif(240) < 0.25, 0, stats::rnbinom(240, size = 3, mu = exp(0.6 + 0.4 * as.numeric(zb$A) +
                                                                                    0.5 * (zb$B == "y") +
                                                                                    stats::rnorm(12, 0, 0.3)[zb$g])))
f <- brm(y ~ A + B + (1 | g), data = zb, family = zero_inflated_poisson(link = "softplus"), chains = 2, iter = 2000,
         warmup = 1000, refresh = 0, seed = 2026)
f$fit@stanmodel <- methods::new("stanmodel")
saveRDS(f, "tests/testthat/_data/brms-zip-softplus.rds", compress = "xz")
f <- brm(y ~ A + B + (1 | g), data = zb, family = hurdle_negbinomial(), chains = 2, iter = 2000, warmup = 1000,
         refresh = 0, seed = 2026)
f$fit@stanmodel <- methods::new("stanmodel")
saveRDS(f, "tests/testthat/_data/brms-hurdle-nb.rds", compress = "xz")

## Review of E5-E9: zi modelled with its own random effect and an empty cell (c:y): population overall means
## integrate the zi random effect; pairs on the common cells
set.seed(5)
d <- data.frame(A = factor(rep(c("a", "b", "c"), 160)), B = factor(rep(c("x", "y"), each = 240)),
                g = factor(rep(1:24, each = 20)))
uz <- rnorm(24, 0, 1.2); um <- rnorm(24, 0, 0.3)
pz <- plogis(-1 + 1.5 * (d$A == "c") + uz[d$g])
d$y <- ifelse(runif(480) < pz, 0, rpois(480, exp(1 + 0.2 * (d$A == "b") + um[d$g])))
d <- d[!(d$A == "c" & d$B == "y"), ]
f <- brm(bf(y ~ A * B + (1 | g), zi ~ A + (1 | g)), data = d, family = zero_inflated_poisson(),
         chains = 2, iter = 1500, warmup = 750, refresh = 0, seed = 1)
f$fit@stanmodel <- methods::new("stanmodel")
saveRDS(f, "tests/testthat/_data/brms-zi-re.rds", compress = "xz")

## Review of a9e014b (finding 3): cumulative logit with an empty cell (warm:yes removed from the wine data), no
## random effect: class probabilities of temp average the observed cells only (the 1.x rule, with a warning). The
## coefficient of the empty cell is not identified (large Rhat, never used by the means). Backend: cmdstanr where
## CMDSTAN is set (the maintainer's Windows machine, in ~/.Renviron), else rstan as for the other fits.
data(wine, package = "ordinal")
we <- droplevels(wine[!(wine$temp == "warm" & wine$contact == "yes"), ])
ce <- brm(rating ~ temp * contact, data = we, family = cumulative("logit"), chains = 2, iter = 2000, warmup = 1000,
          refresh = 0, seed = 2026, backend = if (nzchar(Sys.getenv("CMDSTAN"))) "cmdstanr" else "rstan")
ce$fit@stanmodel <- methods::new("stanmodel")
saveRDS(ce, "tests/testthat/_data/brms-cumulative-empty.rds", compress = "xz")

## Block F1 (dev/review-bayes-2.md, 2026-12-02): brms categorical() of MASS::housing (Sat unordered, counts as
## weights), the reference for class probabilities: posterior_epred() and nnet::multinom() of the same model
data(housing, package = "MASS")
hs <- transform(housing, Sat = factor(Sat, ordered = FALSE))
ca <- brm(Sat | weights(Freq) ~ Infl + Cont, data = hs, family = categorical(), chains = 2, iter = 2000, warmup = 1000,
          refresh = 0, seed = 2026, backend = if (nzchar(Sys.getenv("CMDSTAN"))) "cmdstanr" else "rstan")
ca$fit@stanmodel <- methods::new("stanmodel")
saveRDS(ca, "tests/testthat/_data/brms-categorical.rds", compress = "xz")

## Block F1 follow-up (2026-12-02): brms categorical() with a random intercept per class predictor (independent, the
## default (1 | g)); simulated: 3 classes, factors A (3 levels) and B (2), 30 groups. For the class probabilities of a
## typical group and averaged over groups (bias_adjust = TRUE).
set.seed(2612)
d <- expand.grid(rep = 1:8, A = factor(c("a1", "a2", "a3")), B = factor(c("b1", "b2")), g = factor(1:30))
u2 <- rnorm(30, 0, 0.8); u3 <- rnorm(30, 0, 0.5)
e2 <- -0.2 + 0.6 * (d$A == "a2") + 1.0 * (d$A == "a3") + 0.4 * (d$B == "b2") + u2[d$g]
e3 <- -0.5 + 0.2 * (d$A == "a2") + 1.2 * (d$A == "a3") - 0.3 * (d$B == "b2") + u3[d$g]
P <- cbind(1, exp(e2), exp(e3)); P <- P / rowSums(P)
d$y <- factor(c("c1", "c2", "c3")[apply(P, 1, function(p) sample(3, 1, prob = p))])
cr <- brm(y ~ A + B + (1 | g), data = d, family = categorical(), chains = 2, iter = 2000, warmup = 1000, refresh = 0,
          seed = 2026, backend = if (nzchar(Sys.getenv("CMDSTAN"))) "cmdstanr" else "rstan")
cr$fit@stanmodel <- methods::new("stanmodel")
saveRDS(cr, "tests/testthat/_data/brms-categorical-re.rds", compress = "xz")

## Block F5 (2026-12-02): a two-component gaussian mixture, y ~ A in both components, components ordered by their
## intercepts (brms default for one family)
set.seed(2613)
dm <- data.frame(A = factor(rep(c("a1", "a2", "a3"), each = 120)))
z <- rbinom(360, 1, 0.35)
dm$y <- ifelse(z == 1, 6 + 1.5 * (dm$A == "a2") + 3 * (dm$A == "a3"), 1 + 0.5 * (dm$A == "a2") - 0.5 * (dm$A == "a3")) +
  rnorm(360, 0, 0.8)
mx <- brm(bf(y ~ A), data = dm, family = mixture(gaussian, gaussian), chains = 2, iter = 2000, warmup = 1000,
          refresh = 0, seed = 2026, init = 0, backend = if (nzchar(Sys.getenv("CMDSTAN"))) "cmdstanr" else "rstan")
mx$fit@stanmodel <- methods::new("stanmodel")
saveRDS(mx, "tests/testthat/_data/brms-mixture.rds", compress = "xz")

## Block F5 review: the same mixture with a random intercept per group in both components (typical cluster)
set.seed(2614)
dm$g <- factor(rep(1:20, length.out = 360))
dm$y2 <- dm$y + rnorm(20, 0, 0.4)[dm$g]
mr <- brm(bf(y2 ~ A + (1 | g)), data = dm, family = mixture(gaussian, gaussian), chains = 2, iter = 2000,
          warmup = 1000, refresh = 0, seed = 2026, init = 0,
          backend = if (nzchar(Sys.getenv("CMDSTAN"))) "cmdstanr" else "rstan")
mr$fit@stanmodel <- methods::new("stanmodel")
saveRDS(mr, "tests/testthat/_data/brms-mixture-re.rds", compress = "xz")
