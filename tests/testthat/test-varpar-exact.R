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
    # Satterthwaite df of every coefficient: exact parts against numDeriv's
    m <- fits[[nm]]
    p <- length(lme4::fixef(m))
    L <- diag(p)
    parts <- structure(list(vcov_beta = as.matrix(stats::vcov(m)), vcov_varpar = 2 * predictmeans:::pm_vc_inv(nu$H),
                            Jac_list = lapply(seq_len(ncol(nu$Jac)), function(i) array(nu$Jac[, i], dim = c(p, p)))),
                       class = "pm_satt")
    expect_equal(predictmeans:::pm_satt_ddf(L, predictmeans:::pm_satt_parts(m)), predictmeans:::pm_satt_ddf(L, parts),
                 tolerance = 1e-6, label = nm)
  }
  # ML fits and terms with several variances keep numDeriv
  expect_null(predictmeans:::pm_lmer_varpar_exact(lme4::lmer(y ~ f + (1 | g), data = d, REML = FALSE)))
  expect_null(predictmeans:::pm_lmer_varpar_exact(lme4::lmer(y ~ f + (1 + x | g), data = d)))
  # many random columns with a sparse factor L, or above max_q: numDeriv (the exact path forms a dense q x q matrix)
  expect_null(predictmeans:::pm_lmer_varpar_exact(fits$lmer, limits = list(max_q = 10L, small_q = 5L, min_fill = 0)))
  expect_null(predictmeans:::pm_lmer_varpar_exact(fits$lmer, limits = list(max_q = 100L, small_q = 5L, min_fill = 0.5)))
  # na.exclude: the same result, no recycling warnings (residuals from resp$mu)
  d2 <- d
  d2$y[c(3, 50)] <- NA
  m2 <- lme4::lmer(y ~ f + (1 | g), data = d2, na.action = na.exclude)
  expect_no_warning(ex2 <- predictmeans:::pm_lmer_varpar_exact(m2))
  expect_equal(ex2$H, num(m2)$H, tolerance = 1e-5)
})
