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
  expect_identical(pm_tmb_rescale(m0), m0)                                   # (an ordinary fit is used as it is)
  # no overdispersion: the dispersion at its limit, where the likelihood is flat
  m0 <- fit(count ~ A * x + (1 | g), glmmTMB::nbinom2)
  m <- fit(count ~ A * big + (1 | g), glmmTMB::nbinom2)
  ry_same(m, m0, "big", 1000)
  # the fit is not changed
  par <- m$obj$env$last.par.best
  invisible(pm_tmb_rescale(m))
  expect_identical(m$obj$env$last.par.best, par)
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

## The Rule 1 review of 2026-12-30 (its findings 1 to 5, 7 and 10)

test_that("polr with raw years: a dropped column, and a fit without its model frame", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  set.seed(5)
  d <- expand.grid(A = factor(1:3), g = factor(1:12), yr = 1:8)
  u <- rnorm(12, 0, 0.5)[d$g]
  d$x <- d$yr - 4.5
  d$cls <- cut(0.4 * (d$A == 2) + 0.3 * d$x + u + rlogis(nrow(d)), c(-Inf, -1, 1, Inf), ordered_result = TRUE)
  d$w <- d$x + 2020
  d$B <- factor(ifelse(d$A == "3", "b2", "b1"))
  se <- function(m, x) quiet(pm_slopes(m, x, "A"))$slopes$std.error
  right <- se(quiet(MASS::polr(cls ~ A * x, d, Hess = TRUE)), "x")
  # (polr() stops short with raw years: 5%)
  expect_equal(se(quiet(MASS::polr(cls ~ A * w + B, d, Hess = TRUE)), "w"), right, tolerance = 0.05)
  m <- quiet(MASS::polr(cls ~ A * w, d, Hess = TRUE, model = FALSE))
  expect_equal(se(m, "w"), right, tolerance = 0.05)
  expect_true("optimum_not_reached" %in% advice(quiet(predictmeans(m, "A", data = d, adj = "none")))$id)
  # its data gone too: nothing to check them with
  old <- d
  rm(d)
  expect_error(pm_ord_vcov(m), "keeps no data")
  d <- transform(old, w = x)
  m <- quiet(MASS::polr(cls ~ A * w, d, Hess = TRUE, model = FALSE))
  rm(d)
  expect_equal(pm_ord_vcov(m), vcov(m))
})

test_that("multinom: the whole covariance, also where nnet's g-inverse drops a part, in every function", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  set.seed(4)
  n <- 600
  temp <- rnorm(n, 45, 6)
  moist <- rnorm(n, 0.13, 0.012)
  A <- gl(3, 1, n)
  P <- cbind(1, exp(0.5 * (A == 2) + 0.1 * (temp - 45) - 3), exp(20 * (moist - 0.13) - 4.3))
  y <- factor(apply(P, 1, function(p) sample(3, 1, prob = p)))
  d <- data.frame(y, A, temp, moist, t0 = (temp - 45)/6, m0 = (moist - 0.13)/0.012, w = temp + 2000)
  fit <- function(f) nnet::multinom(f, d, trace = FALSE, Hess = TRUE, maxit = 1000, reltol = 1e-14)
  m <- fit(y ~ A + temp + moist)
  s <- fit(y ~ A + t0 + m0)
  nm <- rownames(vcov(m))
  j <- grepl("temp|moist", nm)
  size <- rep(c(6, 0.012), 2)
  right <- sqrt(diag(vcov(s)))[j]
  expect_gt(max(abs(sqrt(diag(vcov(m)))[j] * size / right - 1)), 0.4)                   # nnet's own
  expect_equal(unname(sqrt(diag(pm_multinom_V(m)))[j] * size), unname(right), tolerance = 1e-3)
  e <- quiet(pm_equation(m, type = "fitted"))$coefficients
  expect_equal(e$std.error[j] * size, unname(right), tolerance = 1e-3)
  # ordinary fits: nnet's numbers
  expect_equal(unname(pm_multinom_V(s)), unname(vcov(s)), tolerance = 1e-7)
  # raw years in pm_equation()
  a <- quiet(pm_equation(fit(y ~ temp), type = "fitted"))$coefficients
  b <- quiet(pm_equation(fit(y ~ w), type = "fitted"))$coefficients
  expect_equal(b$std.error[c(2, 4)], a$std.error[c(2, 4)], tolerance = 0.02)
})

test_that("bootmodels() of glmer fits: the coefficients have the SEs of the other functions", {
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(A = factor(1:3), g = factor(1:10), k = 1:8)
  d$x <- d$k - 4.5
  d$w <- d$x + 300
  d$y <- rpois(nrow(d), exp(1 + 0.3 * (d$A == 2) + 0.05 * d$k + rnorm(10, 0, 0.5)[d$g]))
  a <- pm_coef_table(quiet(lme4::glmer(y ~ A * x + (1 | g), d, family = poisson)))
  m <- quiet(lme4::glmer(y ~ A * w + (1 | g), d, family = poisson))
  expect_equal(pm_coef_table(m)["w", 2:4], a["x", 2:4], tolerance = 0.01)
  expect_gt(abs(coef(summary(m))["w", 2] / a["x", 2] - 1), 0.2)                          # lme4's own
})

test_that("ordinary covariates of size 50 to 100 change nothing: no warning, no stop, the engine's covariance", {
  skip_on_cran()
  set.seed(9)
  d <- data.frame(g = gl(15, 20), trt = gl(2, 1, 300), age = rnorm(300, 55, 12))
  d$y <- rpois(300, exp(0.5 + 0.3 * (d$trt == 2) + 0.02 * (d$age - 55) + rnorm(15, 0, 0.5)[d$g]))
  m <- quiet(lme4::glmer(y ~ trt + age + (1 | g), d, family = poisson))
  expect_no_warning(suppressMessages(CookD(m, "g", plot = FALSE)))
  if (requireNamespace("glmmTMB", quietly = TRUE)) {
    b <- quiet(glmmTMB::glmmTMB(y ~ trt * age + (1 | g), d, family = poisson))
    expect_identical(pm_tmb_rescale(b), b)
  }
  skip_if_not_installed("ordinal")
  d$cls <- cut(0.04 * (d$age - 55) + rnorm(15, 0, 0.7)[d$g] + rlogis(300), c(-Inf, -1, 1, Inf), ordered_result = TRUE)
  m <- quiet(ordinal::clmm(cls ~ trt * age + (1 | g), data = d))
  expect_no_error(quiet(predictmeans(m, "trt", adj = "none")))
  # a size where clmm()'s derivatives can fail
  d$age <- 4 * d$age
  m <- quiet(ordinal::clmm(cls ~ trt * age + (1 | g), data = d))
  expect_error(quiet(predictmeans(m, "trt", adj = "none")), "can be wrong")
})

test_that("a covariance that can't be computed again: the fit's own, and a word", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  set.seed(2)
  d <- data.frame(A = gl(3, 1, 200), yr = 2015 + rnorm(200))
  d$cls <- cut(0.5 * (d$yr - 2015) + rlogis(200), c(-Inf, -1, 1, Inf), ordered_result = TRUE)
  m <- quiet(MASS::polr(cls ~ A + yr, d, Hess = TRUE))
  bad <- m
  bad$fitted.values <- m$fitted.values[, c(2, 1, 3)]                    # (not what its formula and data give)
  expect_message(V <- pm_ord_vcov(bad), "may be wrong: a covariate is far from 0")
  expect_equal(V, vcov(m))
  expect_no_message(pm_ord_vcov(m))
})

## Found by CI on other machines (PR 100, 2026-12-30): what depended on rounding

test_that("glmmTMB: a dispersion far beyond its limit is rounding error, and does not reach the SEs", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  # (which of these fits had an SE of 0.114 for 0.162 depends on the machine: here the fourth)
  fit <- function(d) quiet(glmmTMB::glmmTMB(cnt ~ A * x + B + (1 | Blk), d, family = glmmTMB::nbinom2))
  se <- function(m) quiet(pm_slopes(m, "x", "A"))$slopes$std.error
  right <- se(fit(pm_conf_data()))
  size <- numeric(0)
  for (k in 1:8) {
    m <- fit(transform(pm_conf_data(), x = x + 300 + k/1000))
    size <- c(size, glmmTMB::fixef(m)$disp)
    expect_equal(se(m), right, tolerance = 0.03)                        # (some stop short, by 2% in the SE)
  }
  expect_gt(max(size), 20)
  # with an ordinary covariate too
  m <- fit(pm_conf_data())
  m$fit$par[["betadisp"]] <- 30
  local_mocked_bindings(pm_tmb_disp_limit = function(model) list(est = 30, reached = TRUE, family = "nbinom2"))
  r <- pm_tmb_rescale(m)
  expect_true(r$sdr$pm_rescaled)
  j <- names(m$fit$par) == "beta"
  # (beside the poisson fit: glmmTMB's own SEs were 5% off here on one machine)
  p <- quiet(glmmTMB::glmmTMB(cnt ~ A * x + B + (1 | Blk), pm_conf_data(), family = poisson))
  expect_equal(unname(sqrt(diag(r$sdr$cov.fixed))[j] / sqrt(diag(vcov(p)$cond))), rep(1, sum(j)), tolerance = 1e-3)
})

test_that("glmer: a variance of 1e-15 is zero in se_ranef(), its advice and pm_check(), as one of exactly 0", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(g = gl(8, 12), A = gl(2, 1, 96))
  d$y <- rep(c(0, 1, 1, 0, 1, 0), 16)
  gf <- lme4::glFormula(y ~ A + (1 | g), d, family = binomial)
  at <- function(theta) {
    f <- lme4::updateGlmerDevfun(do.call(lme4::mkGlmerDevfun, gf), gf$reTrms)
    par <- c(theta, 0, 0)
    lme4::mkMerMod(environment(f), list(par = par, fval = f(par), feval = 1, conv = 0, message = ""), gf$reTrms,
                   fr = gf$fr, mc = quote(lme4::glmer(y ~ A + (1 | g), d, family = binomial)))
  }
  for (theta in c(0, 4e-8)) {
    r <- quiet(se_ranef(at(theta)))
    expect_identical(range(r$estimate, r$std.error), c(0, 0))
    expect_true("variance_at_zero" %in% advice(r)$id)
    expect_false(any(grepl("random effects", quiet(pm_check(at(theta)))$check)))
  }
  r <- quiet(se_ranef(at(0.5)))
  expect_true(all(r$std.error > 0))
  expect_false("variance_at_zero" %in% advice(r)$id)
})

test_that("CookD() says how many refits failed", {
  skip_on_cran()
  fm <- nlme::lme(yield ~ nitro, random = ~ 1 | Block, data = Oats)
  refit <- pm_refit
  local_mocked_bindings(pm_refit = function(model, data = NULL, ...) {
    if (!is.null(data) && !"I" %in% data$Block) stop("no convergence")
    refit(model, data = data, ...)
  })
  expect_warning(r <- CookD(fm, "Block", plot = FALSE), "1 of 6 refits failed \\(no convergence\\)")
  expect_identical(sum(is.na(r)), 1L)
})

## Rule 1 review of 28756e5d..f018e86d (2026-12-30): small real variances, large counts, words that came once

test_that("small but real random effects of a generalised fit are not taken for zero", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(g = gl(12, 10), A = gl(2, 1, 120))
  u <- rnorm(12, 0, 1.5)[d$g]
  d$y <- 3000 + 2 * (d$A == 2) + u + rnorm(120, 0, 0.6)           # (likelihood ratio of the variance: 164)
  m <- quiet(lme4::glmer(y ~ A + (1 | g), d, family = Gamma("identity")))
  r <- quiet(se_ranef(m))
  right <- quiet(se_ranef(lme4::lmer(y ~ A + (1 | g), d), vcov_adjust = FALSE))
  expect_equal(r$estimate, right$estimate, tolerance = 0.01)
  expect_equal(r$std.error, right$std.error, tolerance = 0.06)
  expect_false("variance_at_zero" %in% advice(r)$id)
  expect_true(any(grepl("random effects", quiet(pm_check(m))$check)))
  # counts of millions: the residual SD on the log scale is 0.0004, that of the groups 0.0008
  set.seed(1)
  d$n <- rpois(120, 5e6 * exp(rnorm(12, 0, 8e-4)[d$g]))
  m <- quiet(lme4::glmer(n ~ A + (1 | g), d, family = poisson))
  r <- quiet(se_ranef(m))
  expect_true(all(r$std.error > 0))
  expect_equal(r$estimate, lme4::ranef(m)$g[[1]])
})

test_that("pm_check() decides by the variance, not by its shrunken effects", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(g = gl(40, 3), A = gl(2, 1, 120))
  d$y <- rbinom(120, 1, 0.5)
  gf <- lme4::glFormula(y ~ A + (1 | g), d, family = binomial)
  f <- lme4::updateGlmerDevfun(do.call(lme4::mkGlmerDevfun, gf), gf$reTrms)
  par <- c(0.01, 0, 0)
  m <- lme4::mkMerMod(environment(f), list(par = par, fval = f(par), feval = 1, conv = 0, message = ""), gf$reTrms,
                      fr = gf$fr, mc = quote(lme4::glmer(y ~ A + (1 | g), d, family = binomial)))
  expect_lt(mean(lme4::ranef(m)$g[[1]]^2), 1e-6)
  expect_true(any(quiet(se_ranef(m))$std.error > 0))
  expect_true(any(grepl("random effects", quiet(pm_check(m))$check)))
})

test_that("glmmTMB without overdispersion: the SEs of the simpler fit at any mean", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(2)
  d <- data.frame(g = gl(10, 12), A = gl(2, 1, 120), z = rnorm(120))
  e <- exp(log(1e6) + 0.1 * (d$A == 2) + rnorm(10, 0, 0.2)[d$g])
  d$y <- round(e + rnorm(120, 0, 0.9 * sqrt(e)))
  se <- function(m) quiet(predictmeans(m, "A", adj = "none"))$pairs$std.error
  right <- se(quiet(glmmTMB::glmmTMB(y ~ A + z + (1 | g), d, family = poisson)))
  for (far in c(0, 300)) {
    d$x <- d$z + far
    for (fam in list(glmmTMB::nbinom1, glmmTMB::nbinom2)) {
      m <- quiet(glmmTMB::glmmTMB(y ~ A + x + (1 | g), d, family = fam,
                                  start = list(betadisp = if (fam()$family == "nbinom1") -22 else 24)))
      expect_true(pm_tmb_disp_limit(m)$reached)
      expect_equal(se(m) / right, 1, tolerance = 1e-3)          # (a ratio: SEs of 0.0002)
    }
  }
  # beta-binomial: 100,000 trials for the mean
  p <- plogis(-0.5 + 0.2 * (d$A == 2) + rnorm(10, 0, 0.3)[d$g])
  d$y <- round(1e5 * p + rnorm(120, 0, 0.6 * sqrt(1e5 * p * (1 - p))))
  d$n <- 1e5 - d$y
  right <- se(quiet(glmmTMB::glmmTMB(cbind(y, n) ~ A + z + (1 | g), d, family = binomial)))
  for (far in c(0, 300)) {
    d$x <- d$z + far
    m <- quiet(glmmTMB::glmmTMB(cbind(y, n) ~ A + x + (1 | g), d, family = glmmTMB::betabinomial,
                                start = list(betadisp = 24)))
    expect_true(pm_tmb_disp_limit(m)$reached)
    expect_equal(se(m) / right, 1, tolerance = 1e-3)
  }
})

test_that("glmmTMB stopped far from its maximum: the SEs given the variance estimates, and a word", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  # found by CI on Windows (2026-12-30): in some of these fits (which ones depends on the machine) the block SD ends 10
  # times too large and the Hessian is not positive definite; glmmTMB's own SEs were 0.4 to 1.2 times the right ones
  set.seed(2)
  d <- data.frame(g = gl(10, 12), A = gl(2, 1, 120), z = rnorm(120))
  e <- exp(log(1e6) + 0.1 * (d$A == 2) + rnorm(10, 0, 0.2)[d$g])
  d$y <- round(e + rnorm(120, 0, 0.9 * sqrt(e)))
  right <- quiet(predictmeans(glmmTMB::glmmTMB(y ~ A + z + (1 | g), d, family = poisson), "A", adj = "none"))
  for (k in 1:16) {
    d$x <- d$z * (1 + 1e-7 * k)
    m <- quiet(glmmTMB::glmmTMB(y ~ A + x + (1 | g), d, family = glmmTMB::nbinom1, start = list(betadisp = -22)))
    p <- quiet(predictmeans(m, "A", adj = "none"))
    expect_equal(p$pairs$std.error / right$pairs$std.error, 1, tolerance = 2e-3)
    if (isTRUE(quiet(pm_tmb_rescale(m))$sdr$pm_short)) expect_true("optimum_not_reached" %in% advice(p)$id)
  }
  # the covariance given the last parameter, whose curvature is negative
  H <- rbind(c(4, 1, 0.5), c(1, 3, 0.2), c(0.5, 0.2, -1))
  expect_null(pm_tmb_inverse(H, diag(3), 3, integer(0)))
  V <- pm_tmb_inverse(H, diag(3), 3, 3)$V
  expect_equal(V[1:2, 1:2], solve(H[1:2, 1:2]))
  expect_true(all(is.na(V[3, ])))
})

test_that("a fit that stopped short is named by every function that shows its variances", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(1)
  d <- data.frame(g = gl(10, 8), A = gl(2, 1, 80))
  d$y <- rpois(80, exp(1 + rnorm(10, 0, 0.5)[d$g]))
  m <- quiet(glmmTMB::glmmTMB(y ~ A + (1 | g), d, family = poisson))
  expect_false("optimum_not_reached" %in% advice(quiet(se_ranef(m)))$id)
  m$sdr$gradient.fixed[] <- 5                              # (a gradient of 5 where the maximum has 0)
  for (r in list(quiet(se_ranef(m)), quiet(varcomp(m)), quiet(predictmeans(m, "A", adj = "none")))) {
    expect_true("optimum_not_reached" %in% advice(r)$id)
  }
  pc <- as.data.frame(quiet(pm_check(m)))
  expect_match(pc$result[pc$check == "Optimum"], "glmmTMB() stopped short of it", fixed = TRUE)
})

test_that("raw years with a zero-inflation part at 0: the SEs of the centred fit", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  # its curvature is rounding error there: some fits had SEs NaN (which ones depends on the machine)
  sim <- function(seed, zero) {
    set.seed(seed)
    d <- data.frame(g = gl(10, 12), A = gl(3, 1, 120), z = round(runif(120, 0, 20)))
    d$y <- rpois(120, exp(1.3 + rnorm(10, 0, 0.5)[d$g])) * rbinom(120, 1, 1 - zero)
    transform(d, x = z - 10, year = z + 2000)
  }
  se <- function(m, ...) quiet(predictmeans(m, "A", adj = "none", ...))$pairs$std.error
  for (seed in c(1, 3, 6, 8, 9, 10)) {                      # (a random effect in the zero inflation, its variance 0)
    d <- sim(seed, 0.3)
    m <- lapply(list(y ~ A + x + (1 | g), y ~ A + year + (1 | g)), function(f) {
      quiet(glmmTMB::glmmTMB(f, d, family = poisson, ziformula = ~ 1 + (1 | g)))
    })
    expect_equal(se(m[[2]]) / se(m[[1]]), rep(1, 3), tolerance = 0.01)
  }
  for (seed in c(1, 2, 16, 17, 32)) {                       # (no zero inflation: the poisson fit without it)
    d <- sim(seed, 0)
    m <- quiet(glmmTMB::glmmTMB(y ~ A + year + (1 | g), d, family = poisson, ziformula = ~ 1))
    if (glmmTMB::fixef(m)$zi > -12) next
    right <- se(quiet(glmmTMB::glmmTMB(y ~ A + x + (1 | g), d, family = poisson)))
    expect_equal(se(m) / right, rep(1, 3), tolerance = 0.01)
    expect_equal(se(m, mean_type = "overall") / right, rep(1, 3), tolerance = 0.01)
  }
  # the information of a zero-inflation part at 0 replaces the rounding error of its curvature
  k <- which(names(m$fit$par) == "betazi")
  H <- diag(length(m$fit$par))
  H[k, k] <- -1e-6
  p <- stats::plogis(m$fit$par[[k]])
  expect_equal(pm_tmb_flat_zi(m, H, diag(nrow(H)))[k, k] / (120 * p * (1 - p)), 1)
})

test_that("a glmmTMB variance of zero is zero in every family", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- data.frame(g = gl(12, 10), A = gl(2, 1, 120), n = 20)
  zero_fit <- function(gen, ...) {                          # (the first data set whose group variance is 0)
    for (seed in 1:15) {
      set.seed(seed)
      d$y <- gen()
      m <- quiet(glmmTMB::glmmTMB(..., data = d))
      if (glmmTMB::VarCorr(m)$cond$g[1] < 1e-7) return(m)
    }
  }
  fits <- list(
    zi = zero_fit(function() rpois(120, 4) * rbinom(120, 1, 0.7), y ~ A + (1 | g), family = poisson,
                  ziformula = ~ 1),
    disp = zero_fit(function() rnbinom(120, mu = 4, size = 2), y ~ A + (1 | g), family = glmmTMB::nbinom2,
                    dispformula = ~ A),
    truncated = zero_fit(function() 1 + rpois(120, 2), y ~ A + (1 | g), family = glmmTMB::truncated_poisson),
    betabinomial = zero_fit(function() rbinom(120, 20, rbeta(120, 2, 3)), cbind(y, n - y) ~ A + (1 | g),
                            family = glmmTMB::betabinomial),
    tweedie = zero_fit(function() rpois(120, 2) * rgamma(120, 2), y ~ A + (1 | g), family = glmmTMB::tweedie),
    gaussian = zero_fit(function() rnorm(120, 10, c(1, 2)[d$A]), y ~ A + (1 | g), dispformula = ~ A))
  for (nm in names(fits)) {
    r <- quiet(se_ranef(fits[[nm]]))
    expect_true(all(r$std.error == 0), info = nm)
    expect_true("variance_at_zero" %in% advice(r)$id, info = nm)
    expect_true("variance_at_zero" %in% advice(quiet(varcomp(fits[[nm]])))$id, info = nm)
    expect_false(any(grepl("random effects", as.data.frame(quiet(pm_check(fits[[nm]])))$check)), info = nm)
  }
  # the variances of the working response with a dispersion model: those of the same fit without one
  set.seed(3)
  d$y <- rgamma(120, 3, 1)
  m1 <- quiet(glmmTMB::glmmTMB(y ~ A + (1 | g), d, family = Gamma("log")))
  expect_equal(pm_tmb_moments(m1)$resvar, rep(stats::sigma(m1)^2, 120), tolerance = 1e-10)
  m3 <- quiet(glmmTMB::glmmTMB(y ~ A + (1 | g), d, family = Gamma("log"), dispformula = ~ A))
  phi <- unname(exp(-cumsum(glmmTMB::fixef(m3)$disp)))      # (one per level of A)
  expect_equal(pm_tmb_moments(m3)$resvar, phi[d$A], tolerance = 1e-10)
  # gaussian: one value per row (not n per row), the row's residual variance in any units of y
  d$y <- rnorm(120, 10, c(1, 2)[d$A])
  for (unit in c(1, 1000)) {
    m4 <- quiet(glmmTMB::glmmTMB(I(y * unit) ~ A + (1 | g), d, dispformula = ~ A))
    s2 <- unname(exp(2 * cumsum(glmmTMB::fixef(m4)$disp)))
    expect_equal(pm_tmb_moments(m4)$resvar / s2[d$A], rep(1, 120), tolerance = 1e-10)
    expect_equal(attr(pm_re_ms(m4), "ref") * mean(1 / s2), 1, tolerance = 1e-10)
  }
  # a small real variance is kept
  expect_false(pm_ranef_zero(m4, "g.(Intercept)", 2.5e-3 * 1e6))
  # dispformula = ~ 0: the residual variance is a random term, no other to measure against
  d$obs <- gl(120, 1)
  m5 <- quiet(glmmTMB::glmmTMB(y ~ A + (1 | g) + (1 | obs), d, dispformula = ~ 0))
  expect_null(attr(pm_re_ms(m5), "ref"))
  expect_identical(pm_ranef_zero(m5, c("g.(Intercept)", "obs.(Intercept)"), c(2e-9, 0.6)), c(TRUE, FALSE))
  # no random effects in the conditional model: a clear stop
  d$y <- rpois(120, 3) * rbinom(120, 1, 0.6)
  m6 <- quiet(glmmTMB::glmmTMB(y ~ A, d, family = poisson, ziformula = ~ 1 + (1 | g)))
  expect_error(se_ranef(m6), "has none there")
})

test_that("an lme variance of zero with one grouping factor: no normality test of its rounding noise", {
  skip_on_cran()
  n <- 0
  for (seed in 1:8) {
    set.seed(seed)
    d <- data.frame(g = gl(12, 10), A = gl(2, 1, 120), y = rnorm(120))
    m <- quiet(nlme::lme(y ~ A, d, random = ~ 1 | g))
    zero <- all(quiet(se_ranef(m))$std.error == 0)
    pc <- as.data.frame(quiet(pm_check(m)))$check
    expect_identical("Normality of random effects: g" %in% pc, !zero)
    n <- n + zero
  }
  expect_gt(n, 0)
})

test_that("varcomp() with one glmmTMB variance at 0 and raw years keeps the SE of the other", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(1)
  d <- data.frame(g = gl(12, 10), h = gl(5, 2, 120), A = gl(2, 1, 120), z = runif(120, -5, 5))
  d$y <- rpois(120, exp(1.2 + 0.2 * (d$A == 2) + rnorm(12, 0, 0.5)[d$g] + 0.02 * d$z))
  d$x <- d$z + 2000
  v <- lapply(list(y ~ A * z + (1 | g) + (1 | h), y ~ A * x + (1 | g) + (1 | h)), function(f) {
    as.data.frame(quiet(varcomp(glmmTMB::glmmTMB(f, d, family = poisson))))
  })
  expect_equal(v[[2]]$SE[1] / v[[1]]$SE[1], 1, tolerance = 0.01)
  # a component of a parameter without a variance has none, the others keep theirs
  est <- function(x) structure(c(a = x[1]^2, b = x[2]^2), type = c("var", "var"), pair = list(NULL, NULL))
  one <- as.data.frame(pm_vc_delta(est, c(2, 3), rbind(c(0.1, NA), c(NA, NA)), "Satterthwaite", 0.95))
  expect_equal(one$SE, c(sqrt(0.1) * 4, NA), tolerance = 1e-6)
})

test_that("SEs that could not be computed again are named in every result, not in the first one only", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(g = gl(10, 12), A = gl(2, 1, 120), x = rnorm(120) + 300)
  d$y <- rpois(120, exp(1.5 + rnorm(10, 0, 0.3)[d$g]))
  m <- quiet(lme4::glmer(y ~ A * x + (1 | g), d, family = poisson))
  local_mocked_bindings(pm_varpar_vcov = function(...) stop("no"))
  assign("key", NULL, envir = pm_glmer_cache)
  on.exit(assign("key", NULL, envir = pm_glmer_cache), add = TRUE)
  expect_message(vcov1 <- pm_vcov(m), "may be wrong")
  for (r in list(quiet(pm_slopes(m, "x", "A")), quiet(predictmeans(m, "A", adj = "none")), quiet(se_ranef(m)),
                 quiet(varcomp(m)))) {
    expect_match(advice(r)$text[advice(r)$id == "vcov_far_covariate"], "Centre or rescale")
  }
})

test_that("the guards excuse only what the warning of CookD() describes", {
  right <- c(0.05, 0.2, 0.4)
  expect_true(pm_cook_near(right, c(0.05, NA, 3)))
  expect_false(pm_cook_near(right, 100 * right))
  expect_false(pm_cook_near(right, right / 2))
  expect_false(pm_cook_near(right, c(NA, NA, NA)))
  expect_false(pm_cook_near(right, simpleError("stops")))
})
