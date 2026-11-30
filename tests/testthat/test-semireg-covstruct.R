## glmmTMB covariance structures (ar1(), ou(), cs(), diag(), ...) next to
## smooths in semireg_tmb(): kept as written (findbars() returns only the
## bar inside them, and a formula rebuilt from it had turned ar1() into an
## unstructured term without a message).

q <- function(e) suppressWarnings(suppressMessages(e))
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
  skip_on_cran()
  d <- ar1_data()
  for (st in c("ar1", "cs", "diag", "ou")) {
    term <- if (st == "ou") "ou(times + 0 | id)" else paste0(st, "(tf + 0 | id)")
    f1 <- stats::as.formula(paste("y ~ s(time, by = trt, bs = 'os', k = 4) +", term))
    # dispformula = ~0: the structure is the residual covariance (with a
    # nugget, cs() is not identified and glmmTMB flags the Hessian)
    a <- q(semireg_tmb(f1, dispformula = ~0, data = d))
    expect_true(st %in% struct_codes(a$semer), label = paste(st, "formula form"))
    # anova()'s refit without a smooth block keeps the structure
    red <- q(pm_sr_refit(a, drop = names(a$refit$smoothZ)[1]))
    expect_true(st %in% struct_codes(red), label = paste(st, "refit"))
  }
  # ou() with equally spaced times is ar1()
  a <- q(semireg_tmb(y ~ s(time, by = trt, bs = "os", k = 4) + ar1(tf + 0 | id), dispformula = ~0, data = d))
  o <- q(semireg_tmb(y ~ s(time, by = trt, bs = "os", k = 4) + ou(times + 0 | id), dispformula = ~0, data = d))
  expect_equal(a$semer$fit$objective, o$semer$fit$objective, tolerance = 1e-6)
})

test_that("pure AR1 residuals (dispformula = ~0): curves and means with finite SEs", {
  skip_on_cran()
  d <- ar1_data()
  fit <- q(semireg_tmb(y ~ s(time, by = trt, bs = "os", k = 4) + ar1(tf + 0 | id), dispformula = ~0, data = d))
  expect_true("ar1" %in% struct_codes(fit$semer))
  cur <- q(semipred(fit, "trt", "time"))$pred_df
  expect_true(all(is.finite(cur$SE) & cur$SE > 0))
  pm <- q(predictmeans(fit, "trt", covariate = c(time = 6), pairwise = TRUE))
  expect_true(all(is.finite(pm$means$std.error) & pm$means$std.error > 0))
})

test_that("semireg() (lme4) refuses covariance structures; bootmodels() keeps them in its null model", {
  skip_on_cran()
  d <- ar1_data()
  expect_error(semireg(y ~ s(time) + ar1(tf + 0 | id), data = d), "semireg_tmb")
  m <- q(glmmTMB::glmmTMB(y ~ trt + ar1(tf + 0 | id), data = d))
  expect_true("ar1" %in% struct_codes(pm_boot_parts(m)$null_fit))
  expect_equal(pm_random_terms(y ~ x + (1 | g) + ar1(tf + 0 | id)), c("(1 | g)", "ar1(tf + 0 | id)"))
  expect_equal(deparse(pm_nobars(y ~ x + (1 | g) + ar1(tf + 0 | id))), "y ~ x")
})

test_that("propto() term: Satterthwaite df from the free parameters' covariance (vcov(full = TRUE) lists the mapped matrix)", {
  skip_on_cran()
  d <- read.csv(system.file("extdata", "slatehall.csv", package = "predictmeans"))
  d$variety <- factor(d$variety)
  d$rowf <- factor(d$fieldrow)
  d$plot <- factor(seq_len(nrow(d)))
  d$field <- factor(1)
  # the same quantity: on an ordinary fit, cov.fixed's variance block = vcov(full = TRUE)'s
  m <- q(semireg_tmb(yield ~ variety + s(fieldcolumn, k = 6) + (1 | rowf), data = d))$semer
  pn <- names(m$fit$parfull)[!names(m$fit$parfull) %in% c("b", "bzi")]
  u <- pn %in% c("theta", "betad", "betadisp")
  k <- names(m$fit$par) %in% c("theta", "betad", "betadisp")
  expect_equal(unname(stats::vcov(m, full = TRUE)[u, u]), unname(m$sdr$cov.fixed[k, k]), tolerance = 1e-8)
  # an AR1 x AR1 plot effect with supplied correlations: finite df (were Inf), invariant to the scale of C
  C <- 0.5^abs(outer(d$fieldrow, d$fieldrow, "-")) * 0.8^abs(outer(d$fieldcolumn, d$fieldcolumn, "-"))
  dimnames(C) <- list(levels(d$plot), levels(d$plot))
  C2 <- 2 * C
  f1 <- q(semireg_tmb(yield ~ variety + s(fieldcolumn, k = 6) + propto(0 + plot | field, C), data = d))
  f2 <- q(semireg_tmb(yield ~ variety + s(fieldcolumn, k = 6) + propto(0 + plot | field, C2), data = d))
  df1 <- q(predictmeans(f1, "variety"))$pairs$df
  expect_true(all(is.finite(df1) & df1 > 1))
  expect_equal(df1, q(predictmeans(f2, "variety"))$pairs$df, tolerance = 1e-4)
})
