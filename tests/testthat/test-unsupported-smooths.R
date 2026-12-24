# Smoothing classes without an adapter stop with a clear message naming the class (maintainer, 2026-12-09):
# gss, SpATS and fields failed late with a generic message. scam (inherits "lm" and took the lm route with its
# working coefficients) has an adapter for the means since 2026-12-22 (R/adapter-scam.R) and stops elsewhere.
# pm_unsupported_stop() (R/foreign.R).

test_that("scam fits: means, curves, contrasts and slopes from scam's own basis; other functions stop", {
  skip_if_not_installed("scam")
  skip_on_cran()
  set.seed(1)
  d <- data.frame(f = factor(rep(c("a", "b", "c"), 40)), x = runif(120, 0, 3))
  d$y <- 1 + exp(d$x/2) + 0.5*as.numeric(d$f) + rnorm(120, sd = 0.3)
  s1 <- scam::scam(y ~ f + s(x, bs = "mpi"), data = d)
  # reference: scam's predict() (lpmatrix with the constrained coefficients and vcov(), = predict(se.fit = TRUE))
  pr <- function(nd) predict(s1, nd, se.fit = TRUE)
  p <- predictmeans(s1, "f")
  r <- pr(data.frame(f = factor(c("a", "b", "c")), x = mean(d$x)))
  expect_equal(p$means$estimate, as.vector(r$fit), tolerance = 1e-10)
  expect_equal(p$means$std.error, as.vector(r$se.fit), tolerance = 1e-10)
  expect_equal(p$means$df[1], s1$df.residual, tolerance = 1e-10)
  cm <- covariatemeans(s1, "f", covariate = "x", at = list(x = c(0.5, 2)))
  r2 <- pr(data.frame(f = cm$means$f, x = cm$means$x))
  expect_equal(cm$means$estimate, as.vector(r2$fit), tolerance = 1e-10)
  expect_equal(cm$means$std.error, as.vector(r2$se.fit), tolerance = 1e-10)
  # a contrast: its SE from the lpmatrix rows and vcov(fit)
  X <- predict(s1, data.frame(f = factor(c("a", "b"), levels(d$f)), x = mean(d$x)), type = "lpmatrix")
  l <- X[2, ] - X[1, ]
  ct <- contrastmeans(s1, "f", ctrmatrix = c(a = -1, b = 1))
  expect_equal(ct$contrasts$estimate, sum(l * s1$coefficients.t), tolerance = 1e-10)
  expect_equal(ct$contrasts$std.error, sqrt(drop(l %*% vcov(s1) %*% l)), tolerance = 1e-10)
  # slopes: the derivative of scam's own predictions (scam's derivative.scam() is not that: see dev/sim-scam/)
  h <- 1e-5
  fd <- (predict(s1, data.frame(f = factor("a", levels(d$f)), x = 1.5 + h)) -
           predict(s1, data.frame(f = factor("a", levels(d$f)), x = 1.5 - h))) / (2 * h)
  expect_equal(pm_slopes(s1, "x", "f", at = 1.5)$slopes$estimate[1], as.vector(fd), tolerance = 1e-6)
  expect_s3_class(pm_joint(s1, "f"), "data.frame")
  # slopes near the constraint (flat stretch): advice scam_constraint; a steep slope: none
  set.seed(5)
  d2 <- data.frame(x = runif(150), g = gl(2, 1, 150))
  d2$y <- ifelse(d2$x < 0.5, 0, 8 * (d2$x - 0.5)^2) + rnorm(150, sd = 0.3)
  s2 <- scam::scam(y ~ g + s(x, bs = "mpi"), data = d2)
  expect_true("scam_constraint" %in% advice(pm_slopes(s2, "x", "g", at = 0.2))$id)
  expect_false("scam_constraint" %in% advice(pm_slopes(s2, "x", "g", at = 0.95))$id)
  # an unconstrained smooth: scam = mgcv::gam() at the same smoothing parameter (means, SEs, df)
  s0 <- scam::scam(y ~ f + s(x, k = 10, bs = "tp"), data = d)
  g0 <- mgcv::gam(y ~ f + s(x, k = 10, bs = "tp"), data = d, sp = s0$sp)
  p0 <- predictmeans(s0, "f"); pg <- predictmeans(g0, "f")
  expect_equal(p0$means[, c("estimate", "std.error", "df")], pg$means[, c("estimate", "std.error", "df")],
               tolerance = 1e-10)
  # functions that refit or use residuals as for an lm: a clear stop
  msg <- "For class 'scam' \\(shape-constrained smooths \\(scam\\)\\) predictmeans gives means"
  expect_error(permmodels(s1, nperm = 19), msg)
  expect_error(varcomp(s1), msg)
  expect_error(residplot(s1, plot = FALSE), msg)
  expect_error(pm_check(s1), msg)
  expect_error(CookD(s1, plot = FALSE), msg)
  expect_error(R2_model(s1), msg)
  expect_error(residvariogram(s1), msg)
  expect_error(pm_equation(s1), msg)
})

test_that("gss, SpATS and fields fits stop with their class and what to use", {
  # (the check is by class; real fits of ssanova, SpATS and Krig were checked by hand, dev/NEWS-2.0-development.md)
  for (cl in list(c("ssanova", "list"), "SpATS", c("Krig", "Tps"), c("spatialProcess", "mKrig"))) {
    m <- structure(list(), class = cl)
    expect_error(predictmeans(m, "f"), paste0("Class '", cl[1], "' \\(.*\\) is not handled by predictmeans"))
  }
  expect_error(predictmeans(structure(list(), class = "SpATS"), "f"), "pspline2d")
  expect_error(predictmeans(structure(list(), class = "Krig"), "f"), "predictSE")
})

test_that("rms fits stop and say to use the same formula in lm()", {
  skip_if_not_installed("rms")
  skip_on_cran()
  set.seed(2)
  d <- data.frame(f = factor(rep(c("a", "b"), 50)), x = stats::rexp(100, 0.5))
  d$y <- log1p(d$x) + 0.4*(d$f == "b") + stats::rnorm(100, sd = 0.2)
  o <- rms::ols(y ~ f + rms::rcs(x, 4), data = d)
  expect_error(predictmeans(o, "f"), "Class 'ols' \\(an rms fit.*same formula in lm\\(\\)")
  d$t <- stats::rexp(100); d$e <- 1
  cp <- rms::cph(survival::Surv(t, e) ~ f + x, data = d)
  expect_error(survmeans(cp, "f"), "Class 'cph' \\(an rms fit")
})
