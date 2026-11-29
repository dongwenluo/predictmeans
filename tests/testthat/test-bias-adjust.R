## Bias-adjusted back-transformed means and averaging on the response scale
## (predictmeans(bias_adjust =, sigma =, average =)), against emmeans

glmm_data <- function() {
  set.seed(3)
  d <- expand.grid(A = factor(1:3), B = factor(1:2), rep = 1:4, block = factor(1:6))
  d$y <- rpois(nrow(d), exp(0.5 + 0.4 * as.integer(d$A) + 0.8 * (d$B == "2") + rnorm(6, 0, 0.6)[d$block]))
  d$r <- rbinom(nrow(d), 10, plogis(-0.5 + 0.3 * as.integer(d$A) + rnorm(6, 0, 0.8)[d$block]))
  d$w <- exp(1 + 0.2 * as.integer(d$A) + rnorm(6, 0, 0.3)[d$block] + rnorm(nrow(d), 0, 0.2))
  d
}
resp <- function(pm) pm$means[, c("response", "response.std.error")]

test_that("bias adjustment by hand: the mean of h(eta + u); 'taylor' is h(eta) + sigma^2/2 h''(eta)", {
  d <- glmm_data()
  m <- lme4::glmer(y ~ A * B + (1 | block), family = poisson, data = d)
  s2 <- as.data.frame(lme4::VarCorr(m))$vcov[1]
  pm <- predictmeans(m, "A", bias_adjust = TRUE, plot = FALSE)
  eta <- pm$means$estimate
  # log link: E exp(eta + u) = exp(eta + sigma^2/2), exactly
  expect_equal(pm$means$response, exp(eta + s2 / 2), tolerance = 1e-8)
  expect_equal(pm$means$response.std.error, exp(eta + s2 / 2) * pm$means$std.error, tolerance = 1e-8)
  # the second-order formula (emmeans' bias.adjust), lower
  pt <- predictmeans(m, "A", bias_adjust = "taylor", plot = FALSE)
  expect_equal(pt$means$response, exp(eta) * (1 + s2 / 2), tolerance = 1e-6)          # h'' = exp
  expect_equal(pt$means$response.std.error, exp(eta) * (1 + s2 / 2) * pt$means$std.error, tolerance = 1e-6)
  expect_true(all(pt$means$response < pm$means$response))
  expect_error(predictmeans(m, "A", bias_adjust = "yes", plot = FALSE), "TRUE, FALSE or \"taylor\"")
  expect_equal(pm$settings$bias_adjust, sqrt(s2))
  expect_identical(pm$settings$average, "link")
  p0 <- predictmeans(m, "A", plot = FALSE)
  expect_true(is.na(p0$settings$bias_adjust))
  expect_equal(p0$means$response, exp(eta))
  # a given sigma
  expect_equal(predictmeans(m, "A", bias_adjust = TRUE, sigma = 1, plot = FALSE)$means$response,
               exp(eta + 0.5), tolerance = 1e-8)
  expect_equal(predictmeans(m, "A", bias_adjust = "taylor", sigma = 1, plot = FALSE)$means$response,
               exp(eta) * 1.5, tolerance = 1e-6)
})

test_that("bias_adjust = 'taylor' equals emmeans (bias.adjust, regrid) for Poisson, binomial and a log response", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  d <- glmm_data()
  m <- lme4::glmer(y ~ A * B + (1 | block), family = poisson, data = d)
  s <- sqrt(as.data.frame(lme4::VarCorr(m))$vcov[1])
  e1 <- summary(emmeans::emmeans(m, ~ A, type = "response", bias.adjust = TRUE, sigma = s))
  expect_equal(unname(as.matrix(resp(predictmeans(m, "A", bias_adjust = "taylor", plot = FALSE)))),
               unname(as.matrix(e1[, c("rate", "SE")])), tolerance = 1e-6)
  e2 <- summary(emmeans::emmeans(emmeans::regrid(emmeans::ref_grid(m)), ~ A))
  expect_equal(unname(as.matrix(resp(predictmeans(m, "A", average = "response", plot = FALSE)))),
               unname(as.matrix(e2[, c("rate", "SE")])), tolerance = 1e-6)
  mb <- lme4::glmer(cbind(r, 10 - r) ~ A + B + (1 | block), family = binomial, data = d)
  sb <- sqrt(as.data.frame(lme4::VarCorr(mb))$vcov[1])
  eb <- summary(emmeans::emmeans(emmeans::regrid(emmeans::ref_grid(mb), bias.adjust = TRUE, sigma = sb), ~ A))
  pb <- predictmeans(mb, "A", bias_adjust = "taylor", average = "response", plot = FALSE)
  expect_equal(unname(as.matrix(resp(pb))), unname(as.matrix(eb[, c("prob", "SE")])), tolerance = 1e-6)
  ml <- lme4::lmer(log(w) ~ A + B + (1 | block), data = d)
  sl <- sqrt(sum(as.data.frame(lme4::VarCorr(ml))$vcov))          # default: random + residual variance
  el <- summary(emmeans::emmeans(ml, ~ A, type = "response", bias.adjust = TRUE, sigma = sl))
  pl <- predictmeans(ml, "A", trans = exp, bias_adjust = "taylor", plot = FALSE)
  expect_equal(unname(as.matrix(resp(pl))), unname(as.matrix(el[, c("response", "SE")])), tolerance = 1e-6)
})

test_that("identity scale and random slopes", {
  d <- glmm_data()
  fl <- lm(w ~ A + B, data = d)
  expect_warning(predictmeans(fl, "A", bias_adjust = TRUE, plot = FALSE), "back-transformed")
  d$x <- as.integer(d$B) - 1.5
  ms <- suppressWarnings(lme4::glmer(y ~ A + x + (x | block), family = poisson, data = d))
  # random slopes: the variance of the random part at the mean's x, z' Sigma z with z = (1, mean x)
  # (review-semireg-2 L; before: a stop asking for 'sigma')
  S <- as.matrix(lme4::VarCorr(ms)$block)
  z <- c(1, mean(d$x))
  p0 <- predictmeans(ms, "A", bias_adjust = TRUE, plot = FALSE)
  expect_equal(p0$means$response, exp(p0$means$estimate + drop(z %*% S %*% z) / 2), tolerance = 1e-8)
  pm <- predictmeans(ms, "A", bias_adjust = TRUE, sigma = 0.5, plot = FALSE)
  expect_equal(pm$means$response, exp(pm$means$estimate + 0.25 / 2), tolerance = 1e-8)
})

test_that("bias_adjust averages over random slopes and random curves row by row (review-semireg-2 L)", {
  skip_on_cran()
  set.seed(5)
  d <- data.frame(x = runif(400, 0, 2), f = gl(2, 200, labels = c("a", "b")), g = gl(40, 10))
  u0 <- rnorm(40, sd = 0.4); u1 <- rnorm(40, sd = 0.3)
  d$k <- rpois(400, exp(0.2 + 0.5 * d$x + 0.3 * (d$f == "b") + u0[d$g] + u1[d$g] * d$x))
  vz <- function(S, x) S[1, 1] + 2 * x * S[1, 2] + x^2 * S[2, 2]
  # lme4: log link, the closed form exp(eta + z' Sigma z / 2) at each x; differences of the curves
  m <- lme4::glmer(k ~ f + x + (1 + x | g), data = d, family = poisson)
  S <- as.matrix(lme4::VarCorr(m)$g)
  cm <- covariatemeans(m, "f", "x", at = c(0, 1, 2), bias_adjust = TRUE)
  expect_equal(cm$means$response, exp(cm$means$estimate + vz(S, cm$means$x) / 2), tolerance = 1e-10)
  cc <- covariatemeans(m, "f", "x", at = c(0, 1, 2), bias_adjust = TRUE, contr = c("b", "a"))
  ea <- cm$means$estimate[cm$means$f == "b"]
  eb <- cm$means$estimate[cm$means$f == "a"]
  v <- vz(S, c(0, 1, 2))
  expect_equal(cc$pairs$response, exp(ea + v / 2) - exp(eb + v / 2), tolerance = 1e-10)
  # average = "response": each grid row its own variance
  pr <- predictmeans(m, "f", bias_adjust = TRUE, average = "response")
  expect_equal(pr$means$response, predictmeans(m, "f", bias_adjust = TRUE)$means$response, tolerance = 1e-10)
  # glmmTMB; two terms of one group (lme4 names the second "g.1")
  mt <- glmmTMB::glmmTMB(k ~ f + x + (1 + x | g), data = d, family = poisson)
  ct <- covariatemeans(mt, "f", "x", at = c(0, 2), bias_adjust = TRUE)
  expect_equal(ct$means$response, exp(ct$means$estimate + vz(glmmTMB::VarCorr(mt)$cond$g, ct$means$x) / 2),
               tolerance = 1e-10)
  m2 <- lme4::glmer(k ~ f + x + (1 | g) + (0 + x | g), data = d, family = poisson)
  vc2 <- lme4::VarCorr(m2)
  s_int <- vc2[[which(vapply(vc2, colnames, "") == "(Intercept)")]][1]
  s_x <- vc2[[which(vapply(vc2, colnames, "") == "x")]][1]
  c2 <- covariatemeans(m2, "f", "x", at = c(0, 2), bias_adjust = TRUE)
  expect_equal(c2$means$response, exp(c2$means$estimate + (s_int + c2$means$x^2 * s_x) / 2), tolerance = 1e-10)
  # logit: integrate()
  d$r <- rbinom(400, 5, plogis(-0.5 + 0.6 * d$x + u0[d$g] + u1[d$g] * d$x))
  mb <- suppressMessages(lme4::glmer(cbind(r, 5 - r) ~ x + (1 + x | g), data = d, family = binomial))
  Sb <- as.matrix(lme4::VarCorr(mb)$g)
  cb <- covariatemeans(mb, "x", "x", at = c(0.5, 2), bias_adjust = TRUE)
  ref <- vapply(seq_len(nrow(cb$means)), function(i) stats::integrate(function(u) stats::plogis(cb$means$estimate[i] + u) *
    stats::dnorm(u, sd = sqrt(vz(Sb, cb$means$x[i]))), -Inf, Inf, rel.tol = 1e-10)$value, 0)
  expect_equal(cb$means$response, ref, tolerance = 1e-8)
  # semireg random curves (s(x) | g): the variance of the random part from lme4's own Z and Lambda
  set.seed(4)
  e <- data.frame(x = runif(300), g = gl(30, 10))
  e$k <- rpois(300, exp(0.5 + sin(3 * e$x) + rnorm(30, sd = 0.3)[e$g] + rnorm(30, sd = 0.3)[e$g] * sin(5 * e$x)))
  f <- semireg(k ~ s(x) + (s(x) | g), data = e, family = poisson)
  sm <- f$semer
  cn <- lme4::getME(sm, "cnms")
  nl <- vapply(lme4::getME(sm, "flist"), nlevels, 0)
  blk <- rep(names(cn), times = vapply(seq_along(cn), function(i) length(cn[[i]]) * nl[[names(cn)[i]]], 0))
  keep <- blk != "s_x"                               # the population smooth is the curve, not variation
  L <- lme4::getME(sm, "Lambda")
  Zk <- lme4::getME(sm, "Z")[1:4, keep]
  vref <- Matrix::rowSums((Zk %*% (L %*% Matrix::t(L))[keep, keep]) * Zk)
  sp <- semipred(f, covariate = "x", at = e$x[1:4], bias_adjust = TRUE)
  expect_equal(sp$means$x, e$x[1:4])
  expect_equal(sp$means$response, unname(exp(sp$means$estimate + vref / 2)), tolerance = 1e-10)
  # a design that cannot be rebuilt (a slope variable not in the grid) stops with what to do
  d$t <- rnorm(400)
  mt2 <- suppressMessages(lme4::glmer(k ~ f + x + (1 + t | g), data = d, family = poisson))
  expect_error(predictmeans(mt2, "f", bias_adjust = TRUE), "not in the reference grid")
})
