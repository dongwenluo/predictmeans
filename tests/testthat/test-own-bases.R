## predictmeans' own spline bases (bs = "os", "ztps", "user") in other fitters: with mgcv's sum-to-zero
## constraint (pm_sm_constraint()) gam, bam, gamm and gamm4 fit the model semireg() fits, and brms gets the
## intercept once (dev/review-splines-other-classes.md). semireg() builds them without the constraint.

own_bases_1d <- function() {
  set.seed(1)
  d <- data.frame(x = runif(150), f = gl(2, 1, 150))
  d$y <- sin(2 * pi * d$x) + (d$f == "2") + rnorm(150, sd = 0.3)
  d
}
own_bases_2d <- function() {
  set.seed(2)
  d <- cbind(expand.grid(col = 1:12, row = 1:10), trt = factor(sample(rep(1:6, 20))))
  d$y <- as.numeric(d$trt) / 2 + sin(d$col / 3) + cos(d$row / 4) + rnorm(120, sd = 0.3)
  d
}
own_curve <- function(m) {
  suppressMessages(covariatemeans(m, "f", covariate = "x", at = list(x = c(0.1, 0.3, 0.5, 0.7, 0.9))))$means
}
own_pairs <- function(m, cv) suppressMessages(predictmeans(m, "trt", adj = "none", covariate = cv))$pairs

test_that("gam and bam with bs = \"os\" fit semireg()'s model; semireg() keeps the unconstrained basis", {
  skip_on_cran()
  d <- own_bases_1d()
  sr <- suppressMessages(semireg(y ~ f + s(x, bs = "os"), data = d))
  ref <- own_curve(sr)
  g <- mgcv::gam(y ~ f + s(x, bs = "os"), data = d, method = "REML")
  expect_equal(g$rank, length(coef(g)))
  expect_equal(own_curve(g)$estimate, ref$estimate, tolerance = 1e-6)
  expect_equal(own_curve(g)$std.error, ref$std.error, tolerance = 1e-3)
  b <- mgcv::bam(y ~ f + s(x, bs = "os"), data = d, method = "REML")
  expect_equal(own_curve(b)$estimate, ref$estimate, tolerance = 1e-5)
  # semireg: the constant and x stay in the basis, no constraint absorbed
  sm <- sr$smooths$sms[[1]]
  expect_equal(nrow(sm$C), 0)
  expect_null(sm$qrc)
})

test_that("bs = \"ztps\" and bs = \"user\" in gam give semireg()'s treatment differences", {
  skip_on_cran()
  d <- own_bases_2d()
  fo <- list(y ~ trt + s(col, row, bs = "ztps"),
             y ~ trt + s(col, bs = "user", xt = list(basis = function(x) sapply(c(3, 6, 9), function(k) pmax(x - k, 0)^3))))
  cv <- list(c(col = 6.5, row = 5.5), c(col = 6.5))
  for (i in seq_along(fo)) {
    ref <- own_pairs(suppressMessages(semireg(fo[[i]], data = d)), cv[[i]])
    g <- mgcv::gam(fo[[i]], data = d, method = "REML")
    expect_equal(own_pairs(g, cv[[i]])$estimate, ref$estimate, tolerance = 1e-6)
  }
})

test_that("gamm and gamm4 fit models with bs = \"os\"", {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  d <- own_bases_1d()
  ref <- own_curve(suppressMessages(semireg(y ~ f + s(x, bs = "os"), data = d)))
  g4 <- gamm4::gamm4(y ~ f + s(x, bs = "os"), data = d, REML = TRUE)
  expect_equal(own_curve(g4$gam)$estimate, ref$estimate, tolerance = 1e-6)
  gm <- mgcv::gamm(y ~ f + s(x, bs = "os"), data = d)
  expect_equal(own_curve(gm$gam)$estimate, ref$estimate, tolerance = 1e-3)
})

test_that("brms gets the intercept once with bs = \"os\"", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- own_bases_1d()
  sd <- brms::make_standata(y ~ f + s(x, bs = "os"), data = d)
  expect_equal(ncol(sd$Xs), 1)
  expect_gt(stats::sd(sd$Xs[, 1]), 0)
})
