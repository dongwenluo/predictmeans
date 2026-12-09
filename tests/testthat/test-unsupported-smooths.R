# Smoothing classes without an adapter stop with a clear message naming the class (maintainer, 2026-12-09):
# scam inherits "lm" and took the lm route (with its re-parameterised coefficients); gss, SpATS and fields failed
# late with a generic message. pm_unsupported_stop() (R/foreign.R).

test_that("scam fits stop clearly in every front end instead of taking the lm route", {
  skip_if_not_installed("scam")
  skip_on_cran()
  set.seed(1)
  d <- data.frame(f = factor(rep(c("a", "b", "c"), 40)), x = runif(120, 0, 3))
  d$y <- 1 + exp(d$x/2) + 0.5*as.numeric(d$f) + rnorm(120, sd = 0.3)
  s1 <- scam::scam(y ~ f + s(x, bs = "mpi"), data = d)
  msg <- "Class 'scam' \\(shape-constrained smooths \\(scam\\)\\) is not handled"
  expect_error(predictmeans(s1, "f"), msg)
  expect_error(covariatemeans(s1, "f", covariate = "x"), msg)
  expect_error(contrastmeans(s1, "f", ctrmatrix = c(a = -1, b = 1)), msg)
  expect_error(pm_slopes(s1, "x", "f"), msg)
  expect_error(pm_joint(s1, "f"), msg)
  expect_error(Kmatrix(s1, "f"), msg)
  expect_error(permmodels(s1, nperm = 19), msg)
  expect_error(varcomp(s1), msg)
  expect_error(residplot(s1, plot = FALSE), msg)
  expect_error(pm_check(s1), msg)
  expect_error(CookD(s1, plot = FALSE), msg)
  expect_error(R2_model(s1), msg)
  expect_error(residvariogram(s1), msg)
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
