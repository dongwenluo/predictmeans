## A covariate far from 0 (raw years) or in large or small units: the same model as with the centred covariate, so the
## same means, SEs and tests (2026-12-30; found by the same-model guard). The references are the fits on the centred
## covariate, where the fitting functions' own numbers are right.

ry_data <- function(seed = 1) {
  set.seed(seed)
  d <- expand.grid(A = factor(1:3), g = factor(1:10), k = 1:8)
  u <- rnorm(10, 0, 0.5)[d$g]
  d$x <- d$k - 4.5
  d$year <- d$x + 2020
  d$big <- d$x * 1000
  d$count <- rpois(nrow(d), exp(1 + 0.3 * (d$A == 2) + 0.05 * d$k + u))
  d$y <- 2 + 0.5 * (d$A == 2) + 0.3 * d$x + u + rnorm(nrow(d), 0, 0.6)
  d$cls <- cut(0.4 * (d$A == 2) + 0.3 * d$x + u + rlogis(nrow(d)), c(-Inf, -1, 1, Inf), labels = c("low", "mid", "high"),
               ordered_result = TRUE)
  d
}

ry_same <- function(m, m0, var, unit = 1, tolerance = 1e-4) {
  num <- function(z) as.matrix(z[c("estimate", "std.error", "statistic", "p.value")])
  p <- quiet(predictmeans(m, "A", adj = "none"))$pairs
  p0 <- quiet(predictmeans(m0, "A", adj = "none"))$pairs
  expect_equal(num(p), num(p0), tolerance = tolerance, ignore_attr = TRUE)
  s <- quiet(pm_slopes(m, var, "A"))$slopes
  s0 <- quiet(pm_slopes(m0, "x", "A"))$slopes
  expect_equal(c(s$estimate, s$std.error) * unit, c(s0$estimate, s0$std.error), tolerance = tolerance)
  j <- quiet(pm_joint(m, "A"))
  j0 <- quiet(pm_joint(m0, "A"))
  expect_equal(j$tests$statistic, j0$tests$statistic, tolerance = tolerance)
}

test_that("aov() with Error() and a covariate: the strata do not depend on its origin", {
  d <- ry_data()
  d$x <- d$x + rnorm(nrow(d))                                         # (information between and within the blocks)
  d$year <- d$x + 2020
  m0 <- aov(y ~ A * x + Error(g), data = d)
  m <- aov(y ~ A * year + Error(g), data = d)
  ry_same(m, m0, "year", tolerance = 1e-6)                            # (SE of a mean 0.18 for 0.11 before)
  vc <- function(m) quiet(varcomp(m))$estimate
  expect_equal(vc(m), vc(m0), tolerance = 1e-6)
})

test_that("glmer(): SEs with raw years and large units are those of the centred covariate", {
  skip_on_cran()
  d <- ry_data()
  m0 <- quiet(lme4::glmer(count ~ A * x + (1 | g), data = d, family = poisson))
  m <- quiet(lme4::glmer(count ~ A * year + (1 | g), data = d, family = poisson))
  ry_same(m, m0, "year")                                              # (vcov(): 0.02 of the SE of the slope)
  expect_equal(quiet(varcomp(m))$std.error, quiet(varcomp(m0))$std.error, tolerance = 1e-3)
  expect_equal(quiet(R2_model(m)), quiet(R2_model(m0)), tolerance = 1e-3)
  ry_same(quiet(lme4::glmer(count ~ A * big + (1 | g), data = d, family = poisson)), m0, "big", 1000)
  # an ordinary fit keeps lme4's covariance
  expect_null(pm_glmer_info(m0))
  expect_identical(pm_vcov(m0), as.matrix(vcov(m0)))
})

test_that("glmmTMB(): SEs with raw years and large units are those of the centred covariate", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- ry_data()
  fit <- function(f, family) quiet(glmmTMB::glmmTMB(f, data = d, family = family))
  m0 <- fit(I(count > 3) ~ A * x + (1 | g), binomial)
  ry_same(fit(I(count > 3) ~ A * year + (1 | g), binomial), m0, "year", tolerance = 0.01)   # (the search stops 0.01 SE off)
  ry_same(fit(I(count > 3) ~ A * big + (1 | g), binomial), m0, "big", 1000)          # (vcov(): 25% off)
  # no overdispersion: the dispersion at its limit, where the likelihood is flat
  m0 <- fit(count ~ A * x + (1 | g), glmmTMB::nbinom2)
  m <- fit(count ~ A * big + (1 | g), glmmTMB::nbinom2)
  ry_same(m, m0, "big", 1000)
  # the fit is not changed, an ordinary one is used as it is
  par <- m$obj$env$last.par.best
  invisible(pm_tmb_rescale(m))
  expect_identical(m$obj$env$last.par.best, par)
  expect_identical(pm_tmb_rescale(m0), m0)
})

test_that("polr(): the exact covariance, equal to that of clm(), and a word when polr() stopped short", {
  skip_if_not_installed("MASS")
  d <- ry_data()
  exact <- function(m) pm_info_inv(pm_polr_info(m)$info)
  for (link in c("logistic", "probit", "cloglog", "loglog", "cauchit")) {
    m <- quiet(MASS::polr(cls ~ A * x, data = d, Hess = TRUE, method = link, control = list(reltol = 1e-14)))
    # (cauchit: polr() cuts the scale at +-100, where 0.3% of this distribution is beyond; its fit is slightly off)
    tol <- if (link == "cauchit") 0.03 else 1e-4
    expect_equal(exact(m), vcov(m), tolerance = tol, label = link)
    if (link == "loglog" || !requireNamespace("ordinal", quietly = TRUE)) next
    cl <- ordinal::clm(cls ~ A * x, data = d, link = if (link == "logistic") "logit" else link)
    nm <- names(coef(m))
    expect_equal(exact(m)[nm, nm], vcov(cl)[nm, nm], tolerance = tol, label = link)
  }
  w <- quiet(MASS::polr(cls ~ A * x, data = d, weights = rep(1:3, 80), Hess = TRUE))
  expect_equal(exact(w), vcov(w), tolerance = 1e-3)
  m0 <- quiet(MASS::polr(cls ~ A * x, data = d, Hess = TRUE))
  expect_identical(pm_ord_vcov(m0), vcov(m0))                         # (an ordinary fit keeps its own)
  ry_same(quiet(MASS::polr(cls ~ A * big, data = d, Hess = TRUE)), m0, "big", 1000, tolerance = 1e-3)
  m <- quiet(MASS::polr(cls ~ A * year, data = d, Hess = TRUE))
  p <- quiet(predictmeans(m, "A", adj = "none"))
  p0 <- quiet(predictmeans(m0, "A", adj = "none"))
  expect_equal(p$pairs$std.error, p0$pairs$std.error, tolerance = 0.02)
  gain <- as.numeric(logLik(m0) - logLik(m))
  expect_gt(gain, 0.005)
  expect_equal(pm_ml_short(m)$gain, gain, tolerance = 0.05)
  expect_match(advice(p)$text[advice(p)$id == "optimum_not_reached"], "polr\\(\\) stopped short.*centre or rescale")
  expect_false("optimum_not_reached" %in% advice(p0)$id)
})

test_that("multinom(): exact covariance in any unit, and a word when it stopped short", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  d <- ry_data()
  d$cl <- factor(d$cls, ordered = FALSE)
  m0 <- nnet::multinom(cl ~ A * x, data = d, trace = FALSE)
  m <- nnet::multinom(cl ~ A * year, data = d, trace = FALSE)
  b <- nnet::multinom(cl ~ A * big, data = d, trace = FALSE)
  pr <- function(m) quiet(predictmeans(m, "A", adj = "none"))
  expect_equal(pr(b)$pairs[c("estimate", "std.error")], pr(m0)$pairs[c("estimate", "std.error")], tolerance = 1e-3)
  expect_equal(pm_ml_short(m)$gain, as.numeric(logLik(m0) - logLik(m)), tolerance = 0.15)
  expect_true("optimum_not_reached" %in% advice(pr(m))$id)
  expect_false("optimum_not_reached" %in% advice(pr(m0))$id)
})

test_that("clmm() with raw years stops and says what to do", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  d <- ry_data(2)
  m0 <- quiet(ordinal::clmm(cls ~ A * x + (1 | g), data = d))
  expect_error(quiet(predictmeans(quiet(ordinal::clmm(cls ~ A * year + (1 | g), data = d)), "A")), "Centre or rescale")
  expect_true(all(is.finite(quiet(predictmeans(m0, "A", adj = "none"))$pairs$std.error)))
})

test_that("what else a covariate far from 0 touches: ranef SEs, Cook's distances, Cox checks, frailty", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- pm_conf_data()
  y <- transform(d, x = x + 2000)
  tmb <- function(d) quiet(glmmTMB::glmmTMB(cnt ~ A * x + B + (1 | Blk), d, family = poisson))
  a <- tmb(d)
  b <- tmb(y)
  # (the search with raw years stops a little short: 1%)
  expect_equal(quiet(se_ranef(b))$std.error, quiet(se_ranef(a))$std.error, tolerance = 0.01)
  expect_equal(quiet(se_ranef(b, type = "conditional"))$std.error, quiet(se_ranef(a, type = "conditional"))$std.error,
               tolerance = 0.01)
  expect_warning(suppressMessages(CookD(b, "Blk", plot = FALSE)), "Centre or rescale it")
  expect_no_warning(suppressMessages(CookD(lm(y ~ A * x, y), plot = FALSE)))
  skip_if_not_installed("survival")
  z <- as.data.frame(quiet(pm_check(survival::coxph(survival::Surv(time, status) ~ A * x + B, y), plot = FALSE)))
  expect_match(z$note[z$check == "Proportional hazards: A:x"], "depends on where the covariate is 0")
  ids <- function(m) advice(quiet(predictmeans(m, "B", adj = "none")))$id
  g <- quiet(survival::coxph(survival::Surv(time, status) ~ A * x + B + frailty(Blk), y))
  expect_true("optimum_not_reached" %in% ids(g))
  g <- quiet(survival::coxph(survival::Surv(time, status) ~ A * x + B + frailty(Blk), d))
  expect_false("optimum_not_reached" %in% ids(g))
})

test_that("CookD() of geeglm fits uses the model-based covariance: 8 clusters, 7 coefficients", {
  skip_on_cran()
  skip_if_not_installed("geepack")
  d <- pm_conf_data()
  d <- d[order(d$Blk), ]
  fit <- function(d) geepack::geeglm(y ~ A * x + B, id = Blk, data = d)
  a <- CookD(fit(d), plot = FALSE)
  # (independence: the lm() distances, but for the divisor of the variance)
  expect_equal(unname(as.vector(a)), unname(cooks.distance(lm(y ~ A * x + B, d))) * nrow(d)/(nrow(d) - 7),
               tolerance = 1e-6)
  expect_equal(CookD(fit(transform(d, x = x + 2000)), plot = FALSE), a, tolerance = 1e-4)
})
