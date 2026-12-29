## glmmTMB covariance structures (ar1(), ou(), cs(), diag(), ...) next to
## smooths in semireg_tmb(): kept as written (findbars() returns only the
## bar inside them, and a formula rebuilt from it had turned ar1() into an
## unstructured term without a message).

ar1_data <- function(seed = 7, ns = 20, nt = 8) {
  set.seed(seed)
  d <- expand.grid(time = 1:nt, id = factor(1:ns))
  d$trt <- factor(rep(c("a", "b"), each = nt*ns/2))
  e <- unlist(lapply(seq_len(ns), function(i) as.numeric(stats::arima.sim(list(ar = 0.7), nt, sd = 0.3))))
  d$y <- sin(d$time/3) + (d$trt == "b")*0.05*d$time + e + rnorm(nrow(d), 0, 0.2)
  d$tf <- factor(d$time)
  d$times <- glmmTMB::numFactor(d$time)
  d
}
struct_codes <- function(m) vapply(glmmTMB::VarCorr(m)$cond, function(v) names(attr(v, "blockCode")), "")

test_that("semireg_tmb() keeps ar1(), ou(), cs(), diag() terms: fit, refit for anova(), the same model as smoothZ", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- ar1_data()
  for (st in c("ar1", "cs", "diag", "ou")) {
    term <- if (st == "ou") "ou(times + 0 | id)" else paste0(st, "(tf + 0 | id)")
    f1 <- stats::as.formula(paste("y ~ s(time, by = trt, bs = 'os', k = 4) +", term))
    # dispformula = ~0: the structure is the residual covariance (with a
    # nugget, cs() is not identified and glmmTMB flags the Hessian)
    a <- quiet(semireg_tmb(f1, dispformula = ~0, data = d))
    expect_true(st %in% struct_codes(a$semer), label = paste(st, "formula form"))
    # anova()'s refit without a smooth block keeps the structure
    red <- quiet(pm_sr_refit(a, drop = names(a$refit$smoothZ)[1]))
    expect_true(st %in% struct_codes(red), label = paste(st, "refit"))
  }
  # ou() with equally spaced times is ar1()
  a <- quiet(semireg_tmb(y ~ s(time, by = trt, bs = "os", k = 4) + ar1(tf + 0 | id), dispformula = ~0, data = d))
  o <- quiet(semireg_tmb(y ~ s(time, by = trt, bs = "os", k = 4) + ou(times + 0 | id), dispformula = ~0, data = d))
  expect_equal(a$semer$fit$objective, o$semer$fit$objective, tolerance = 1e-6)
})

test_that("pure AR1 residuals (dispformula = ~0): curves and means with finite SEs", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- ar1_data()
  fit <- quiet(semireg_tmb(y ~ s(time, by = trt, bs = "os", k = 4) + ar1(tf + 0 | id), dispformula = ~0, data = d))
  expect_true("ar1" %in% struct_codes(fit$semer))
  cur <- quiet(semipred(fit, "trt", "time"))$pred_df
  expect_true(all(is.finite(cur$SE) & cur$SE > 0))
  pm <- quiet(predictmeans(fit, "trt", covariate = c(time = 6), adj = "none"))
  expect_true(all(is.finite(pm$means$std.error) & pm$means$std.error > 0))
})

test_that("semireg() (lme4) refuses covariance structures; bootmodels() keeps them in its null model", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- ar1_data()
  expect_error(semireg(y ~ s(time) + ar1(tf + 0 | id), data = d), "semireg_tmb")
  m <- quiet(glmmTMB::glmmTMB(y ~ trt + ar1(tf + 0 | id), data = d))
  expect_true("ar1" %in% struct_codes(pm_boot_parts(m)$null_fit))
  expect_equal(pm_random_terms(y ~ x + (1 | g) + ar1(tf + 0 | id)), c("(1 | g)", "ar1(tf + 0 | id)"))
  expect_equal(deparse(pm_nobars(y ~ x + (1 | g) + ar1(tf + 0 | id))), "y ~ x")
})

test_that("propto() term: Satterthwaite df from the free parameters' covariance (vcov(full = TRUE) lists the mapped matrix)", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- read.csv(system.file("extdata", "slatehall.csv", package = "predictmeans"))
  d$variety <- factor(d$variety)
  d$rowf <- factor(d$fieldrow)
  d$plot <- factor(seq_len(nrow(d)))
  d$field <- factor(1)
  # the same quantity: on an ordinary fit, cov.fixed's variance block = vcov(full = TRUE)'s
  m <- quiet(semireg_tmb(yield ~ variety + s(fieldcolumn, k = 6) + (1 | rowf), data = d))$semer
  pn <- names(m$fit$parfull)[!names(m$fit$parfull) %in% c("b", "bzi")]
  u <- pn %in% c("theta", "betad", "betadisp")
  k <- names(m$fit$par) %in% c("theta", "betad", "betadisp")
  expect_equal(unname(stats::vcov(m, full = TRUE)[u, u]), unname(m$sdr$cov.fixed[k, k]), tolerance = 1e-8)
  # an AR1 x AR1 plot effect with supplied correlations: finite df (were Inf), invariant to the scale of C
  C <- 0.5^abs(outer(d$fieldrow, d$fieldrow, "-")) * 0.8^abs(outer(d$fieldcolumn, d$fieldcolumn, "-"))
  dimnames(C) <- list(levels(d$plot), levels(d$plot))
  C2 <- 2 * C
  f1 <- quiet(semireg_tmb(yield ~ variety + s(fieldcolumn, k = 6) + propto(0 + plot | field, C), data = d))
  f2 <- quiet(semireg_tmb(yield ~ variety + s(fieldcolumn, k = 6) + propto(0 + plot | field, C2), data = d))
  df1 <- quiet(predictmeans(f1, "variety"))$pairs$df
  expect_true(all(is.finite(df1) & df1 > 1))
  expect_equal(df1, quiet(predictmeans(f2, "variety"))$pairs$df, tolerance = 1e-4)
  # varcomp(): one row for the multiplier of C (VarCorr = exp(theta) C), tested as one variance on its boundary
  g <- f1$semer
  expect_error(varcomp(g, test = TRUE), "inside a semireg_tmb")
  vt <- quiet(varcomp(f1, test = TRUE))
  expect_equal(vt["field.scale", "vcov"], glmmTMB::VarCorr(g)$cond$field[1, 1] / C[1, 1], tolerance = 1e-3)
  expect_true(vt["field.scale", "p.value"] < 0.05)
  expect_false(any(grepl("^field\\.plot", rownames(vt))))
  # the real Slate Hall yields with a spline and AR1 x AR1 (the spatial article): a non-positive-definite
  Cs <- 0.6827^abs(outer(d$fieldrow, d$fieldrow, "-")) * 0.8438^abs(outer(d$fieldcolumn, d$fieldcolumn, "-"))
  dimnames(Cs) <- list(levels(d$plot), levels(d$plot))
  fs <- quiet(semireg_tmb(yield ~ variety + s(fieldcolumn, fieldrow, bs = "pspline2d", xt = list(nseg = c(6, 4))) +
                        propto(0 + plot | field, Cs), data = d))
  # Hessian (spline variances near zero, held at their smoothing ratios for the df): the df use the free
  # variances only (the propto() scale and the residual, positive definite); the fit's convergence caution
  # is carried into the means
  expect_false(fs$semer$sdr$pdHess)
  ps <- quiet(predictmeans(fs, "variety"))
  expect_true(all(is.finite(ps$pairs$df)))
  expect_true("not_converged" %in% advice(ps)$id)
})

test_that("propto() Satterthwaite df = lmerTest's on the same model (lmer with Z L, L = chol(C)')", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  skip_if_not_installed("lmerTest")
  set.seed(3)
  d <- expand.grid(r = 1:6, c = 1:6)
  d$variety <- factor((d$r + 2 * d$c) %% 6 + 1)
  d$rf <- factor(d$r)
  d$plot <- factor(seq_len(36))
  d$field <- factor(1)
  C <- 0.6^abs(outer(d$r, d$r, "-")) * 0.5^abs(outer(d$c, d$c, "-"))
  dimnames(C) <- list(levels(d$plot), levels(d$plot))
  d <- rbind(d, d)                                  # two observations per plot
  d$y <- as.numeric(d$variety) / 3 + rnorm(6)[d$rf] + drop(t(chol(C)) %*% rnorm(36))[d$plot] + rnorm(72, sd = 0.5)
  g <- quiet(glmmTMB::glmmTMB(y ~ variety + (1 | rf) + propto(0 + plot | field, C), data = d, REML = TRUE))
  L <- matrix(0, 1, 6)
  L[2] <- -1
  lf <- lme4::lFormula(y ~ variety + (1 | rf) + (1 | plot), data = d)
  ip <- which(rep(names(lf$reTrms$cnms), diff(lf$reTrms$Gp)) == "plot")
  Zt <- lf$reTrms$Zt
  Zt[ip, ] <- Matrix::Matrix(t(as.matrix(Matrix::t(Zt[ip, ]) %*% t(chol(C)))), sparse = TRUE)
  lf$reTrms$Zt <- Zt
  dfun <- do.call(lme4::mkLmerDevfun, lf)
  fm <- lme4::mkMerMod(environment(dfun), lme4::optimizeLmer(dfun), lf$reTrms, fr = lf$fr)
  ref <- lmerTest::contest(lmerTest:::as_lmerModLT(fm, dfun), L, joint = FALSE)$df
  expect_equal(pm_sr_satt_ddf(list(semer = g), L, 1:6), ref, tolerance = 0.02)
})

test_that("propto() fit whose glmmTMB covariance has NaN (Hessian not positive definite): z tests, labelled, no error", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  # simulated Slate Hall trial of dev/sim-spatial-models.R (seed 107): the spline's variances go to zero
  d <- read.csv(system.file("extdata", "slatehall.csv", package = "predictmeans"))
  d$variety <- factor(d$variety); d$plot <- factor(seq_len(150)); d$field <- factor(1)
  ar <- function(a, b) a^abs(outer(d$fieldrow, d$fieldrow, "-")) * b^abs(outer(d$fieldcolumn, d$fieldcolumn, "-"))
  set.seed(107)
  eff <- rnorm(25, sd = 0.6)
  d$y <- 12 + eff[as.integer(d$variety)] + 0.8 * sin(d$fieldcolumn / 3) + 0.6 * cos(d$fieldrow / 2) +
    0.7 * drop(t(chol(ar(0.84, 0.9))) %*% rnorm(150)) + rnorm(150, sd = 0.25)
  g <- nlme::gls(y ~ variety, d, correlation = corAR1xAR1(form = ~ fieldrow + fieldcolumn, nugget = TRUE))
  ph <- coef(g$modelStruct$corStruct, unconstrained = FALSE)
  C <- ar(ph[["phi_row"]], ph[["phi_col"]])
  dimnames(C) <- list(levels(d$plot), levels(d$plot))
  f <- suppressWarnings(suppressMessages(semireg_tmb(y ~ variety + s(fieldcolumn, fieldrow, bs = "pspline2d",
                                                      xt = list(nseg = c(6, 4))) + propto(0 + plot | field, C), data = d)))
  skip_if(isTRUE(f$semer$sdr$pdHess), "this glmmTMB version found a positive-definite Hessian")
  p <- suppressWarnings(suppressMessages(predictmeans(f, "variety")))
  # whether Satterthwaite can be computed from the NaN covariance depends on the platform's numerics (macOS: it can);
  # either way no error, and the label says which df were used
  if (all(is.infinite(p$means$df))) {
    expect_match(p$settings$df_method, "Satterthwaite not available|normal \\(semireg\\)")
  } else {
    expect_match(p$settings$df_method, "^Satterthwaite|normal at")
  }
})
