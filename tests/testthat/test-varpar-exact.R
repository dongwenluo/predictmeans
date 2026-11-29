test_that("exact Hessian and Jacobian in (theta, sigma) equal numDeriv's; other fits fall back (R/varpar-exact.R)", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = runif(200), z = runif(200), f = gl(3, 1, 200), g = gl(20, 10), w = runif(200, 0.5, 2))
  d$y <- sin(3 * d$x) + 0.3 * d$z + rnorm(20, sd = 0.4)[d$g] + rnorm(200, sd = 0.3)
  num <- function(m) {
    devfun <- if (methods::is(m, "semerMod")) predictmeans:::pm_sr_devfun(m) else stats::update(m, devFunOnly = TRUE)
    vp <- unname(c(lme4::getME(m, "theta"), stats::sigma(m)))
    h <- numDeriv::hessian(predictmeans:::devfun_vp, vp, devfun = devfun, reml = TRUE)
    j <- numDeriv::jacobian(predictmeans:::get_covbeta, vp, devfun = devfun)
    devfun(vp[-length(vp)])
    list(H = h, Jac = j)
  }
  fits <- list(
    s_re = semireg(y ~ s(x) + (1 | g), data = d)$semer,
    by_zero = semireg(y ~ f + s(x, by = f) + s(z), data = d)$semer,          # a variance at 0
    t2_weights = semireg(y ~ t2(x, z, k = 4) + (1 | g), data = d, weights = w)$semer,
    lmer = lme4::lmer(y ~ f + (1 | g), data = d))
  for (nm in names(fits)) {
    ex <- predictmeans:::pm_lmer_varpar_exact(fits[[nm]])
    nu <- num(fits[[nm]])
    expect_equal(ex$H, nu$H, tolerance = 1e-5, label = nm)
    expect_equal(ex$Jac, nu$Jac, tolerance = 1e-6, label = nm)
  }
  # ML fits and terms with several variances keep numDeriv
  expect_null(predictmeans:::pm_lmer_varpar_exact(lme4::lmer(y ~ f + (1 | g), data = d, REML = FALSE)))
  expect_null(predictmeans:::pm_lmer_varpar_exact(lme4::lmer(y ~ f + (1 + x | g), data = d)))
})
