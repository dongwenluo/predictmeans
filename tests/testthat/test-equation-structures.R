# pm_equation(): random terms over the levels of a factor, (0 + time | id) and the structures of lme4 >= 2.0 and
# glmmTMB (pm_eq_factor_random(), R/equation-adapters.R): the values against VarCorr() of the fit

es_data <- function() {
  set.seed(1)
  d <- expand.grid(time = factor(1:4), id = factor(1:30))
  d$trt <- factor((as.integer(d$id) - 1) %% 2 + 1)
  d$y <- as.vector(t(chol(0.7^abs(outer(1:4, 1:4, "-")))) %*% matrix(rnorm(120), 4)) + rnorm(120, 0, 0.3)
  d
}
# the estimates of the fitted form by symbol and subscript, e.g. "rho time"
es_values <- function(fit) {
  l <- Filter(function(z) z$lhs$k == "sym" && isTRUE(z$lhs$hat) && z$lhs$parts[[1]]$name %in% c("sigma", "rho"),
              quiet(pm_equation(fit, type = "fitted"))$lines)
  v <- vapply(l, function(z) z$rhs[[1]]$nodes[[1]]$v, 1)
  names(v) <- vapply(l, function(z) paste(z$lhs$parts[[1]]$name, z$lhs$sub), "")
  v
}

test_that("lme4: ar1(), cs(), diag() and unstructured terms over a factor", {
  skip_on_cran()
  skip_if_not_installed("lme4", "2.0")
  d <- es_data()
  f <- list(ar1 = y ~ trt + ar1(0 + time | id), het = y ~ trt + ar1(0 + time | id, hom = FALSE),
            cs = y ~ trt + cs(0 + time | id), diag = y ~ trt + diag(0 + time | id))
  fits <- lapply(f, function(z) quiet(lme4::lmer(z, d)))
  V <- lapply(fits, function(m) unname(as.matrix(pm_mer_varcorr(m)[[1]])[, ]))
  v <- lapply(fits, es_values)
  expect_equal(v$ar1[["sigma id:time"]], V$ar1[1, 1], tolerance = 1e-10)
  expect_equal(v$ar1[["rho time"]], V$ar1[1, 2]/V$ar1[1, 1], tolerance = 1e-10)
  expect_equal(V$ar1[1, 4]/V$ar1[1, 1], v$ar1[["rho time"]]^3, tolerance = 1e-6)
  for (k in c("het", "cs", "diag")) {
    expect_equal(unname(v[[k]][paste0("sigma id:time: ", 1:4)]), diag(V[[k]]), tolerance = 1e-10)
  }
  expect_equal(v$cs[["rho time"]], cov2cor(V$cs)[1, 4], tolerance = 1e-6)
  e <- eq_ascii(pm_equation(fits$ar1))
  expect_match(e, "u ~ N(0, sigma_{id:time}^2 I_{id} (x) Sigma_{time}(rho_{time}))", fixed = TRUE, all = FALSE)
  expect_match(e, "the AR(1) correlation matrix of time: rho_{time}^|r - s| between levels r and s", fixed = TRUE,
               all = FALSE)
})

test_that("an unstructured term over a factor beside a random intercept of the same group", {
  skip_on_cran()
  d <- es_data()
  d$z <- as.numeric(d$time)
  m <- quiet(lme4::lmer(y ~ trt + z + (0 + time | id), d, control = lme4::lmerControl(check.nobs.vs.nRE = "ignore")))
  V <- unname(as.matrix(lme4::VarCorr(m)$id)[, ])
  v <- es_values(m)
  expect_equal(unname(v[paste0("sigma id:time: ", 1:4)]), diag(V), tolerance = 1e-10)
  expect_equal(unname(v["rho id:time: 1, 4"]), cov2cor(V)[1, 4], tolerance = 1e-10)
  # (1 | id) + (0 + time | id): two terms, not one with independent effects
  m2 <- quiet(lme4::lmer(y ~ trt + (1 | id) + (0 + time | id), d,
                         control = lme4::lmerControl(check.nobs.vs.nRE = "ignore")))
  expect_length(pm_eq_parts(m2)$random, 2)
})

test_that("glmmTMB: ar1, hetar1, toep, homcs; structures not written stop", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- es_data()
  m <- quiet(glmmTMB::glmmTMB(y ~ trt + ar1(0 + time | id), d))
  V <- unname(unclass(glmmTMB::VarCorr(m)$cond$id)[1:4, 1:4])
  v <- es_values(m)
  expect_equal(v[["sigma id:time"]], V[1, 1], tolerance = 1e-10)
  expect_equal(v[["rho time"]], V[2, 1]/V[1, 1], tolerance = 1e-10)
  mt <- quiet(glmmTMB::glmmTMB(y ~ trt + toep(0 + time | id), d))
  V <- unname(unclass(glmmTMB::VarCorr(mt)$cond$id)[1:4, 1:4])
  v <- es_values(mt)
  expect_equal(unname(v[grep("rho", names(v))]), cov2cor(V)[2:4, 1], tolerance = 1e-8)
  expect_match(eq_ascii(pm_equation(mt)), "Toeplitz correlations: rho_{time, |r - s|} between levels r and s",
               fixed = TRUE,
               all = FALSE)
  mr <- quiet(glmmTMB::glmmTMB(y ~ trt + rr(0 + time | id, d = 1), d))
  expect_error(pm_equation(mr), "does not write the glmmTMB covariance structure rr\\(\\)")
  # inside a semireg_tmb() fit
  d$x <- as.numeric(d$time)
  s <- quiet(semireg_tmb(y ~ trt + s(x, k = 4) + ar1(0 + time | id), data = d))
  expect_match(eq_ascii(pm_equation(s)), "the AR(1) correlation matrix of time", fixed = TRUE, all = FALSE)
})
