## bs = "user" with a penalty of the user's own (xt$penalty; splines block 4b): the same model as mgcv's P-spline
## (the same B-spline basis and difference penalty), so curves, SEs and slopes equal predict.gam().

user_pen_data <- function() {
  set.seed(2291)
  n <- 200
  d <- data.frame(g = factor(rep(c("a", "b"), n/2)), x = runif(n, 0, 3), blk = factor(rep(1:10, each = n/10)))
  d$y <- with(d, sin(2*x) + (g == "b") + rnorm(10, sd = 0.3)[blk] + rnorm(n, sd = 0.3))
  d
}

test_that("a B-spline basis with a difference penalty equals gam's P-spline: curves, SEs, slopes, both engines", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  d <- user_pen_data()
  k <- 12
  kn <- mgcv::smoothCon(mgcv::s(x, bs = "ps", k = k), data = d, absorb.cons = FALSE)[[1]]$knots
  bfun <- function(x) splines::splineDesign(kn, x, ord = 4, outer.ok = TRUE)
  xs <- c(0.2, 1, 2.5)
  nd <- data.frame(g = factor("a", c("a", "b")), x = xs, blk = d$blk[1])
  for (m in 1:2) {                              # second differences (line unpenalised), first (constant only)
    P <- crossprod(diff(diag(k), differences = m))
    gp <- mgcv::gam(y ~ g + s(x, bs = "ps", k = k, m = c(2, m)) + s(blk, bs = "re"), data = d, method = "REML")
    ref <- predict(gp, nd, exclude = "s(blk)", se.fit = TRUE)
    fu <- q(semireg(y ~ g + s(x, bs = "user", xt = list(basis = bfun, penalty = P)) + (1 | blk), data = d))
    expect_equal("x" %in% names(lme4::fixef(fu$semer)), m == 2)
    sp <- q(semipred(fu, "g", "x", at = xs, plot = FALSE))$means
    sp <- sp[sp$g == "a", ]
    expect_equal(sp$estimate, as.vector(ref$fit), tolerance = 1e-6)
    expect_equal(sp$std.error, as.vector(ref$se.fit), tolerance = 1e-6)
    ft <- q(semireg_tmb(y ~ g + s(x, bs = "user", xt = list(basis = bfun, penalty = P)) + (1 | blk), data = d))
    expect_equal(as.vector(predict(ft, newdata = nd, re.form = NA)), as.vector(ref$fit), tolerance = 1e-6)
  }
  P <- crossprod(diff(diag(k), differences = 2))
  fu <- q(semireg(y ~ g + s(x, bs = "user", xt = list(basis = bfun, penalty = P)) + (1 | blk), data = d))
  h <- 1e-5
  dref <- (predict(gp <- mgcv::gam(y ~ g + s(x, bs = "ps", k = k) + s(blk, bs = "re"), data = d, method = "REML"),
                   transform(nd, x = x + h), exclude = "s(blk)") -
             predict(gp, transform(nd, x = x - h), exclude = "s(blk)"))/(2*h)
  sl <- q(semipred(fu, "g", "x", at = xs, deriv = 1, plot = FALSE))$slopes
  expect_equal(sl$estimate[sl$g == "a"], as.vector(dref), tolerance = 1e-5)
})

test_that("xt$penalty: refusals with a message", {
  skip_on_cran()
  d <- user_pen_data()
  k <- 6
  bfun <- function(x) splines::bs(x, df = k, Boundary.knots = c(0, 3), knots = c(0.75, 1.5, 2.25), intercept = TRUE)[, 1:k]
  P <- crossprod(diff(diag(k), differences = 2))
  fit <- function(xt) semireg(y ~ s(x, bs = "user", xt = xt), data = d)
  expect_error(fit(list(basis = bfun, penalty = P, null = "linear")), "leave out xt[$]null")
  expect_error(fit(list(basis = bfun, penalty = P[-1, ])), "square matrix")
  expect_error(fit(list(basis = bfun, penalty = P[-1, -1])), "is 5 x 5 but the basis has 6 columns")
  expect_error(fit(list(basis = bfun, penalty = P + upper.tri(P))), "symmetric")
  expect_error(fit(list(basis = bfun, penalty = -P)), "positive semi-definite")
  expect_error(fit(list(basis = bfun, penalty = diag(c(1, rep(0, k - 1))))), "fewer than 2 directions")
  # a null space beyond the quadratic: no polynomial fixed part found; the message names the penalty
  expect_error(suppressWarnings(semireg(y ~ s(x, bs = "user", xt = list(basis = function(x) splines::splineDesign(
    seq(-0.75, 3.75, by = 0.25), x, ord = 4, outer.ok = TRUE), penalty = crossprod(diff(diag(15), differences = 4)))),
    data = d)), "null space of its xt.penalty")
})

test_that("an empty index in a formula's expression (x[, -1]) no longer breaks the formula walkers", {
  set.seed(1)
  d <- data.frame(x = runif(80))
  d$y <- sin(3*d$x) + rnorm(80, sd = 0.2)
  fit <- suppressWarnings(suppressMessages(
    semireg(y ~ s(x, bs = "user", xt = list(basis = function(x) cbind(x^2, x^3, x^4)[, -1])), data = d)))
  expect_s3_class(fit, "semireg")
  expect_equal(pm_special_terms(y ~ f(x[, 1]) + (1 | g)), list())
})

test_that("xt$penalty with third differences (quadratic fixed part), a factor 'by' and a sparse penalty", {
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  d <- user_pen_data()
  k <- 12
  kn <- mgcv::smoothCon(mgcv::s(x, bs = "ps", k = k), data = d, absorb.cons = FALSE)[[1]]$knots
  bfun <- function(x) splines::splineDesign(kn, x, ord = 4, outer.ok = TRUE)
  nd <- data.frame(g = factor(c("a", "b")), x = 1.37, blk = d$blk[1])
  P3 <- crossprod(diff(diag(k), differences = 3))
  f3 <- q(semireg(y ~ g + s(x, bs = "user", xt = list(basis = bfun, penalty = P3)), data = d))
  expect_true("I(x^2)" %in% names(lme4::fixef(f3$semer)))
  g3 <- mgcv::gam(y ~ g + s(x, bs = "ps", k = k, m = c(2, 3)), data = d, method = "REML")
  expect_equal(q(predictmeans(f3, "g", covariate = c(x = 1.37)))$means$estimate, as.vector(predict(g3, nd)),
               tolerance = 1e-6)
  P2 <- crossprod(diff(diag(k), differences = 2))
  fb <- q(semireg(y ~ g + s(x, by = g, bs = "user", xt = list(basis = bfun, penalty = P2)), data = d))
  gb <- mgcv::gam(y ~ g + s(x, by = g, bs = "ps", k = k), data = d, method = "REML")
  expect_equal(q(predictmeans(fb, "g", covariate = c(x = 1.37)))$means$estimate, as.vector(predict(gb, nd)),
               tolerance = 1e-5)
  fs <- q(semireg(y ~ g + s(x, bs = "user", xt = list(basis = bfun, penalty = Matrix::Matrix(P2, sparse = TRUE))),
                  data = d))
  fd <- q(semireg(y ~ g + s(x, bs = "user", xt = list(basis = bfun, penalty = P2)), data = d))
  expect_equal(as.numeric(logLik(fs$semer)), as.numeric(logLik(fd$semer)), tolerance = 1e-8)
})
