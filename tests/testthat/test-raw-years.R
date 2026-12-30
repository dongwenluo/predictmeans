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
