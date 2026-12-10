## Spline bases written in the formula of lm, lmer and glmmTMB fits (splines block 2): means, SEs, curves and
## slopes from the fitted basis ('predvars'), checked against predict() and emmeans on new covariate values.

q <- function(e) suppressWarnings(suppressMessages(e))
spline_data <- function() {
  set.seed(6203)
  d <- data.frame(g = factor(rep(c("a", "b", "c"), 40)), x = runif(120, 0, 4), blk = factor(rep(1:8, each = 15)))
  d$y <- with(d, sin(x) + as.numeric(g)/2 + rnorm(8, sd = 0.4)[blk] + rnorm(120, sd = 0.3))
  d
}

test_that("bs, ns, splines2 and raw poly bases give predict()'s means at a value and averaged over the data", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  skip_if_not_installed("splines2")
  d <- spline_data()
  bases <- list(y ~ g + splines::bs(x, df = 5), y ~ g + splines::ns(x, df = 4),
                y ~ g + splines2::bSpline(x, df = 5), y ~ g + splines2::naturalSpline(x, df = 4),
                y ~ g + splines2::mSpline(x, df = 5), y ~ g + splines2::iSpline(x, df = 5),
                y ~ g + poly(x, 3, raw = TRUE))
  fitters <- list(lm = function(f) lm(f, d),
                  lmer = function(f) lme4::lmer(update(f, . ~ . + (1 | blk)), d),
                  glmmTMB = function(f) glmmTMB::glmmTMB(update(f, . ~ . + (1 | blk)), data = d))
  lv <- levels(d$g)
  x0 <- 1.37                                   # not a data value, inside the range
  for (f in bases) for (m in names(fitters)) {
    fit <- q(fitters[[m]](f))
    pr <- function(nd) if (m == "lm") predict(fit, nd) else predict(fit, nd, re.form = NA)
    ref_x0 <- pr(data.frame(g = factor(lv, lv), x = x0, blk = d$blk[1]))
    ref_avg <- sapply(lv, function(l) mean(pr(transform(d, g = factor(l, lv)))))
    lab <- paste(m, deparse(f[[3]]))
    expect_equal(q(predictmeans(fit, "g", covariate = c(x = x0), vcov_adjust = FALSE))$means$estimate,
                 unname(ref_x0), tolerance = 1e-8, label = lab)
    expect_equal(q(predictmeans(fit, "g", cov_reduce = "average", vcov_adjust = FALSE))$means$estimate,
                 unname(ref_avg), tolerance = 1e-8, label = lab)
  }
})

test_that("ns() curves and SEs equal predict(); slopes equal the exact derivative of the fitted curve", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  d <- spline_data()
  fit <- lm(y ~ g * splines::ns(x, df = 4), d)
  lv <- levels(d$g)
  x0 <- 1.37
  pm <- q(predictmeans(fit, "g", covariate = c(x = x0)))
  expect_equal(pm$means$std.error, unname(predict(fit, data.frame(g = factor(lv, lv), x = x0), se.fit = TRUE)$se.fit),
               tolerance = 1e-8)
  xs <- c(0.5, 2, 3.5)
  cm <- q(covariatemeans(fit, "g", covariate = "x", at = xs, plot = FALSE))$means
  cm <- cm[order(cm$g, cm$x), ]
  ref <- predict(fit, data.frame(g = factor(rep(lv, each = 3), lv), x = rep(xs, 3)), se.fit = TRUE)
  expect_equal(cm$estimate, unname(ref$fit), tolerance = 1e-8)
  expect_equal(cm$std.error, unname(ref$se.fit), tolerance = 1e-8)
  # slopes: central differences of predict() with a small step (emtrends' default step is larger, so it is
  # not the reference here)
  h <- 1e-6
  exact <- sapply(lv, function(l) diff(predict(fit, data.frame(g = factor(l, lv), x = x0 + c(-h, h))))/(2*h))
  expect_equal(q(pm_slopes(fit, "x", "g", at = x0))$slopes$estimate, unname(exact), tolerance = 1e-6)
})

test_that("a wrapper that recomputes its basis from the rows given stops instead of a wrong mean", {
  d <- spline_data()
  # (a wrapper returning an "ns" object can fail inside lm() itself: splines' makepredictcall.ns() looks the
  # wrapper up by name; plain-matrix and centring wrappers fit, and have no saved knots or centre)
  myns <- function(x) unclass(splines::ns(x, df = 4))
  myc <- function(x) x - mean(x)
  fw <- lm(y ~ g + myns(x), d)
  fc <- lm(y ~ g + myc(x), d)
  expect_error(q(predictmeans(fw, "g", covariate = c(x = 1.37))), "computes its basis from the rows")
  expect_error(q(covariatemeans(fw, "g", covariate = "x", at = c(0.5, 2), plot = FALSE)), "makepredictcall")
  expect_error(q(predictmeans(fc, "g", covariate = c(x = 1.37))), "computes its basis from the rows")
})

test_that("the basis check also finds a wrapper when the first half of the rows has every value (balanced data)", {
  # (sorted by replicate: the first half has the same x values as all rows, so a centre or knots computed from
  # them would not move; the half with the smallest x does)
  set.seed(1)
  d <- data.frame(rep = rep(1:20, each = 10), x = rep(c(1:8, 20, 40), 20), g = factor(rep(c("a", "b"), 100)))
  d$y <- log(d$x) + (d$g == "b") + rnorm(200, sd = 0.2)
  myc <- function(x) x - mean(x)
  expect_error(q(predictmeans(lm(y ~ g + myc(x), d), "g", covariate = c(x = 5))), "computes its basis from the rows")
  # the basis in the formula (knots kept in predvars) and a plain covariate: the right means
  pm <- q(predictmeans(lm(y ~ g + x, d), "g", covariate = c(x = 5)))
  fx <- lm(y ~ g + x, d)
  expect_equal(pm$means$estimate, unname(predict(fx, data.frame(g = c("a", "b"), x = 5))), tolerance = 1e-10)
  fn <- lm(y ~ g + splines::ns(x, df = 3), d)
  expect_equal(q(predictmeans(fn, "g", covariate = c(x = 5)))$means$estimate,
               unname(predict(fn, data.frame(g = c("a", "b"), x = 5))), tolerance = 1e-10)
})

test_that("rms::rcs() and lspline's lspline(), qlspline(), elspline() in lm(): means and curves equal predict()", {
  skip_if_not_installed("rms")
  skip_if_not_installed("lspline")
  skip_on_cran()
  set.seed(2)
  d <- data.frame(f = factor(rep(c("a", "b"), 100)), x = stats::rexp(200, 0.5))
  d$y <- log1p(d$x) + 0.4*(d$f == "b") + stats::rnorm(200, sd = 0.2)
  d <- d[order(d$x), ]               # (sorted: a basis rebuilt from part of the rows would differ)
  q <- function(e) suppressWarnings(suppressMessages(e))
  # (their saved predvars call the functions without 'pkg::': the formula's environment holds them)
  env <- list2env(list(rcs = rms::rcs, lspline = lspline::lspline, qlspline = lspline::qlspline,
                       elspline = lspline::elspline, d = d), parent = globalenv())
  fm <- function(rhs) stats::as.formula(paste("y ~ f +", rhs), env = env)
  fits <- list(lm(fm("rcs(x, 4)"), d), lm(fm("lspline(x, c(1, 3))"), d), lm(fm("qlspline(x, 4)"), d),
               lm(fm("elspline(x, 3)"), d))
  for (m in fits) {
    pm <- q(predictmeans(m, "f", covariate = c(x = 1.5)))
    p <- predict(m, data.frame(f = factor(c("a", "b")), x = 1.5), se.fit = TRUE)
    expect_equal(pm$means$estimate, unname(p$fit), tolerance = 1e-10)
    expect_equal(pm$means$std.error, unname(p$se.fit), tolerance = 1e-10)
    cv <- q(covariatemeans(m, "f", covariate = "x", at = c(0.5, 3, 8)))$means
    expect_equal(cv$estimate[cv$f == "a"], unname(predict(m, data.frame(f = factor("a", c("a", "b")), x = c(0.5, 3, 8)))),
                 tolerance = 1e-10)
  }
})
