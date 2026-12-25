# Kenward-Roger adjusted covariance and F test, ported from pbkrtest.

test_that("pm_vcov_kr(information = \"expected\") and pm_kr_ftest() equal pbkrtest", {
  skip_if_not_installed("pbkrtest")
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  set.seed(7)
  Ou <- Oats[-sample(nrow(Oats), 9), ]
  data("sleepstudy", package = "lme4", envir = environment())
  models <- list(
    nested = lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Ou),
    slopes = lmer(Reaction ~ Days + (Days|Subject), data = sleepstudy))
  for (nm in names(models)) {
    m <- models[[nm]]
    ref <- pbkrtest::vcovAdj(m)
    new <- predictmeans:::pm_vcov_kr(m, "expected")
    expect_equal(unclass(new)[, ], as.matrix(ref), ignore_attr = TRUE, tolerance = 1e-10, label = nm)
    expect_equal(attr(new, "W"), as.matrix(attr(ref, "W")), ignore_attr = TRUE, tolerance = 1e-10)
    for (k in seq_along(attr(ref, "P"))) {
      expect_equal(attr(new, "P")[[k]], as.matrix(attr(ref, "P")[[k]]), ignore_attr = TRUE, tolerance = 1e-10)
    }
    L <- diag(length(lme4::fixef(m)))[-1, , drop = FALSE]
    kr_ref <- unlist(pbkrtest::KRmodcomp(m, L)$test["Ftest", c("stat", "ddf", "F.scaling", "p.value")])
    kr_new <- predictmeans:::pm_kr_ftest(m, L, PhiA = new)[c("stat", "ddf", "F.scaling", "p.value")]
    expect_equal(kr_new, kr_ref, ignore_attr = TRUE, tolerance = 1e-10)
  }
})

test_that("Kenward-Roger df and SEs in predictmeans() don't need pbkrtest", {
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
  pm <- predictmeans(fm, "nitro", vcov_adjust = TRUE, plot = FALSE)
  expect_equal(pm$settings$df_method, "Kenward-Roger")
  expect_true(all(pm$means$df > 0))
  # balanced: the observed and the expected information give the same df
  pe <- predictmeans(fm, "nitro", df_method = "KR-expected", plot = FALSE)
  expect_equal(pe$pairs$df, pm$pairs$df, tolerance = 1e-4)
  expect_equal(pe$settings$df_method, "KR-expected")
})

test_that("Kenward-Roger uses the prior weights of lmer fits", {
  set.seed(4817)
  d <- data.frame(g = gl(10, 6), x = rnorm(60), w = runif(60, 0.3, 3))
  d$y <- 1 + 0.5 * d$x + rnorm(10)[d$g] + rnorm(60)/sqrt(d$w)
  d$iw <- 1/d$w
  L <- matrix(c(0, 1), 1)
  kr <- function(m, info = "expected") predictmeans:::pm_kr_ftest(m, L, predictmeans:::pm_vcov_kr(m, info))
  # constant weights only rescale sigma: same adjusted F test as no weights
  # (pbkrtest and lmerTest ignore the weights here and give other df)
  f1 <- lmer(y ~ x + (1 | g), d)
  f2 <- lmer(y ~ x + (1 | g), d, weights = rep(2, 60))
  for (info in c("expected", "observed")) {
    expect_equal(kr(f2, info), kr(f1, info), tolerance = 1e-6, label = info)
  }
  # unequal weights: as lme() with varFixed(~ 1/w), the same model
  fw <- lmer(y ~ x + (1 | g), d, weights = w)
  lw <- nlme::lme(y ~ x, random = ~ 1 | g, data = d, weights = nlme::varFixed(~ iw))
  expect_equal(unclass(predictmeans:::pm_vcov_kr(fw, "expected"))[, ],
               unclass(predictmeans:::pm_vcov_kr_nlme(lw, "expected"))[, ], ignore_attr = TRUE, tolerance = 1e-4)
  expect_equal(kr(fw)[c("stat", "ddf")],
               predictmeans:::pm_kr_ftest(lw, L, predictmeans:::pm_vcov_kr_nlme(lw, "expected"))[c("stat", "ddf")],
               tolerance = 1e-4)
  expect_gt(kr(fw, "observed")[["ddf"]], 0)
})

test_that("Kenward-Roger with an offset equals the fit to y - offset (and pbkrtest)", {
  set.seed(9133)
  d <- data.frame(g = gl(10, 6), x = rnorm(60), o = rnorm(60))
  d$y <- 1 + 0.5 * d$x + rnorm(10)[d$g] + rnorm(60) + d$o
  L <- matrix(c(0, 1), 1)
  fo <- lmer(y ~ x + (1 | g), d, offset = o)
  fy <- lmer(I(y - o) ~ x + (1 | g), d)
  for (info in c("expected", "observed", "average")) {
    expect_equal(predictmeans:::pm_kr_ftest(fo, L, predictmeans:::pm_vcov_kr(fo, info)),
                 predictmeans:::pm_kr_ftest(fy, L, predictmeans:::pm_vcov_kr(fy, info)),
                 tolerance = 1e-6, label = info)
  }
  skip_if_not_installed("pbkrtest")
  expect_equal(predictmeans:::pm_kr_ftest(fo, L, predictmeans:::pm_vcov_kr(fo, "expected"))[["ddf"]],
               pbkrtest::KRmodcomp(fo, L)$test["Ftest", "ddf"], tolerance = 1e-8)
})

test_that("an invalid Kenward-Roger df stops, and a failed adjustment falls back to Satterthwaite with a message", {
  expect_snapshot(predictmeans:::pm_kr_ddf_formula(A1 = 0.85, A2 = 0.1, q = 1), error = TRUE)
  expect_equal(predictmeans:::pm_kr_ddf_formula(c(0.1, NA), c(0.1, NA), 1)$ddf[2], NA_real_)
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  fm <- lmer(yield ~ nitro + Variety + (1 | Block/Variety), data = Oats)
  local_mocked_bindings(pm_vcov_kr = function(...) stop("simulated failure"), .package = "predictmeans")
  expect_snapshot(dfm <- predictmeans:::pm_df_method(fm, "auto"))
  expect_identical(dfm$df_type, "Satterthwaite")
  expect_s3_class(dfm$vcov_adj, "pm_satt")
})

test_that("KR: observed information that is not positive definite falls back to the expected one, with a message", {
  expect_true(predictmeans:::pm_kr_info_check(diag(c(2, 1)), "observed"))
  expect_snapshot(ok <- predictmeans:::pm_kr_info_check(matrix(c(1, 2, 2, 1), 2), "observed"))
  expect_false(ok)
  expect_false(suppressMessages(predictmeans:::pm_kr_info_check(diag(c(1, 0)), "average")))   # singular
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  set.seed(7)
  Ou <- Oats[-sample(nrow(Oats), 9), ]        # unbalanced: observed and expected information differ
  fits <- list(
    lmer = list(m = lmer(yield ~ nitro + Variety + (1 | Block/Variety), data = Ou),
                kr = function(m, i) predictmeans:::pm_vcov_kr(m, i)),
    lme = list(m = nlme::lme(yield ~ nitro + Variety, random = ~ 1 | Block/Variety, data = Ou),
               kr = function(m, i) predictmeans:::pm_vcov_kr_nlme(m, i)))
  for (nm in names(fits)) {
    f <- fits[[nm]]
    expected <- f$kr(f$m, "expected")
    observed <- f$kr(f$m, "observed")
    expect_identical(attr(observed, "information"), "observed")
    expect_false(isTRUE(all.equal(unclass(observed)[, ], unclass(expected)[, ])))
    for (info in c("observed", "average")) {
      fb <- with_mocked_bindings(f$kr(f$m, info), pm_kr_info_check = function(I, information) FALSE,
                                 .package = "predictmeans")
      expect_identical(attr(fb, "information"), "expected", label = paste(nm, info))
      expect_equal(unclass(fb)[, ], unclass(expected)[, ], ignore_attr = TRUE, tolerance = 1e-10)
      expect_equal(attr(fb, "W"), attr(expected, "W"), ignore_attr = TRUE, tolerance = 1e-10)
    }
  }
})

test_that("a quadratic of the year gives the SEs and df of the centred year", {
  skip_on_cran()
  # (rounding: the SEs of the lmer means were 34 instead of 0.39, the df 0.004 instead of 4.8, and those of lme and gls
  # fell back to other df)
  set.seed(2)
  d <- expand.grid(r = 1:6, t = 1:8)
  d$A <- gl(3, 1, 48)
  d$g <- factor(d$r)
  d$z <- rnorm(48)
  d$y <- rnorm(48) + rnorm(6)[d$g] + rnorm(6)[d$g] * d$z
  d$cen <- d$t - 4.5
  d$year <- d$t + 2000
  # lmer: both fits at the variance parameters of the centred one ('start', one evaluation), so that the results of
  # the formulas are compared, not lme4's estimates, which differ by up to some % with a raw year (it warns)
  hold <- function(f, re) {
    re <- as.formula(paste(". ~ . +", re))
    th <- lme4::getME(quiet(lme4::lmer(update(y ~ A + cen + I(cen^2), re), d)), "theta")
    ctl <- lme4::lmerControl(optCtrl = list(maxeval = 1), calc.derivs = FALSE)
    lme4::lmer(update(f, re), d, start = th, control = ctl)
  }
  fits <- list(
    lmer = function(f) hold(f, "(1 | g)"),                                                   # (exact derivatives)
    slope = function(f) hold(f, "(1 + z | g)"),                                              # (numerical ones)
    lme = function(f) do.call(nlme::lme, list(f, random = ~ 1 | g, data = d)),
    gls = function(f) do.call(nlme::gls, list(f, data = d, correlation = nlme::corAR1(form = ~ 1 | g))))
  res <- function(m, ...) {
    p <- quiet(predictmeans(m, "A", adj = "tukey", ...))
    j <- as.data.frame(quiet(pm_joint(m, "A", ...)))
    cc <- as.data.frame(tidy(quiet(contrastmeans(p, ctrmatrix = rbind(c(1, -0.5, -0.5))))))  # (from the kept pieces)
    c(p$means$std.error, p$means$df, p$pairs$std.error, p$pairs$df, cc$std.error, cc$df, unlist(Filter(is.numeric, j)))
  }
  for (k in names(fits)) {
    a <- quiet(fits[[k]](y ~ A + year + I(year^2)))
    b <- quiet(fits[[k]](y ~ A + cen + I(cen^2)))
    for (dm in c("auto", "Satterthwaite")) {
      expect_equal(res(a, df_method = dm), res(b, df_method = dm), tolerance = 1e-3, label = paste(k, dm))
    }
    if (k == "lme") expect_equal(quiet(se_ranef(a))$std.error, quiet(se_ranef(b))$std.error, tolerance = 1e-3)
  }
  expect_null(pm_x_basis(model.matrix(~ A + cen + I(cen^2), d)))         # (the usual formulas)
  X <- model.matrix(~ A + year + I(year^2), d)
  b <- pm_x_basis(X)
  expect_equal(b$Q %*% b$R, X, ignore_attr = TRUE, tolerance = 1e-10)
  expect_equal(crossprod(b$Q), diag(5), ignore_attr = TRUE, tolerance = 1e-10)
})

test_that("semireg() with a quadratic of the year: SEs and df of the centred year; the advice says to centre", {
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(r = 1:8, t = 1:10)
  d$A <- gl(2, 1, 80)
  d$g <- factor(d$r)
  d$x <- runif(80)
  d$z <- rnorm(80)
  d$y <- sin(6 * d$x) + rnorm(80) + rnorm(8)[d$g]
  d$n <- rpois(80, exp(1 + 0.8 * sin(6 * d$x) + 0.4 * rnorm(8)[d$g]))
  d$cen <- d$t - 5.5
  d$year <- d$t + 2000
  d$day <- d$t + 195
  num <- function(m, ...) {
    p <- quiet(predictmeans(m, "A"))$means
    s <- tidy(quiet(semipred(m, "A", "x", at = c(0.3, 0.7), plot = FALSE, ...)))
    list(se = c(p$std.error, s$std.error), df = c(p$df, s$df))
  }
  # gaussian: the df were 63 instead of 12 (exact derivatives), or 0.01 instead of 7 (numerical ones)
  for (re in c("(1 | g)", "(1 + z | g)")) {
    # (both at the same variance parameters, as above)
    fit <- function(v, ...) {
      quiet(semireg(as.formula(paste0("y ~ A + ", v, " + I(", v, "^2) + s(x) + ", re)), data = d, ...))
    }
    th <- lme4::getME(fit("cen")$semer, "theta")
    hold <- lme4::lmerControl(optCtrl = list(maxeval = 1), calc.derivs = FALSE)
    a <- fit("year", start = th, control = hold)
    b <- fit("cen", start = th, control = hold)
    expect_equal(num(a), num(b), tolerance = 1e-3, label = re)
    expect_equal(num(a, unconditional = TRUE), num(b, unconditional = TRUE), tolerance = 1e-3, label = re)
  }
  expect_true("collinear_covariate" %in% ids_of(quiet(predictmeans(a, "A"))))
  expect_false("collinear_covariate" %in% ids_of(quiet(predictmeans(b, "A"))))
  # poisson: the smoothing-parameter correction gave SEs of 1.0 instead of 0.13
  a <- quiet(semireg(n ~ A + day + I(day^2) + s(x) + (1 | g), data = d, family = poisson))
  b <- quiet(semireg(n ~ A + cen + I(cen^2) + s(x) + (1 | g), data = d, family = poisson))
  expect_equal(num(a), num(b), tolerance = 0.03)                          # (lme4's estimates differ a little)
})

test_that("pm_x_basis(): the quick test of the pivots agrees with the QR, sparse designs too", {
  d <- expand.grid(f = factor(1:30), t = 1:6)
  for (shift in c(0, 20, 100, 2000)) {
    d$v <- d$t + shift
    for (f in list(~ v + I(v^2), ~ f + v + I(v^2))) {
      X <- model.matrix(f, d)
      r <- abs(diag(qr.R(qr(sweep(X, 2, sqrt(colSums(X^2)), "/"), tol = 1e-11))))
      expect_identical(is.null(pm_x_basis(X)), min(r) > 1e-3 * max(r))
    }
  }
})

test_that("many levels in nested terms: the sparse matrices of pm_kr_woodbury() give the dense numbers", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(g = gl(130, 4), x = 1:4, w = c(0.5, 1, 2, 1.5))
  d$s <- factor(ceiling(as.integer(d$g)/5))
  d$y <- rnorm(26)[d$s] + rnorm(130)[d$g] + rnorm(130, 0, 0.4)[d$g] * d$x + rnorm(520)
  for (m in list(lme4::lmer(y ~ x + (x | g), d, weights = w), lme4::lmer(y ~ x + (x || s/g), d))) {
    expect_true(pm_kr_woodbury(lme4::getME(m, "Z") %*% lme4::getME(m, "Lambda"))$sparse)
    a <- pm_vcov_kr(m)
    b <- with_mocked_bindings(pm_vcov_kr(m), pm_kr_woodbury = function(Ut) {
      K <- as.matrix(Matrix::crossprod(Ut))
      list(K = K, M = solve(diag(ncol(K)) + K), sparse = FALSE)
    }, .package = "predictmeans")
    expect_equal(a, b, tolerance = 1e-8)
  }
  # crossed terms: the inverse is full
  d$h <- rep_len(1:250, 520)
  m <- quiet(lme4::lmer(y ~ x + (1 | g) + (1 | h), d))
  expect_false(pm_kr_woodbury(lme4::getME(m, "Z") %*% (lme4::getME(m, "Lambda") + Matrix::Diagonal(380)))$sparse)
})
