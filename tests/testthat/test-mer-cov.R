## Structured random terms of lme4 >= 2.0 (diag(), cs(), ar1(); R/mer-cov.R) against the same models written in other
## ways: plain bars for lmer(), corExp() with a nugget for gls().

mer_cov_data <- function(reps = 2) {
  set.seed(11)
  d <- expand.grid(rep = seq_len(reps), t = 1:5, id = factor(1:18))
  d$trt <- factor(as.integer(d$id) %% 3)
  d$T <- factor(d$t)
  d$x <- d$t - 1
  R <- t(chol(0.75^abs(outer(1:5, 1:5, "-"))))
  d$y <- (R %*% matrix(rnorm(90), 5) * 1.5)[cbind(d$t, as.integer(d$id))] + rnorm(nrow(d))
  d[-c(3, 17, 55, 56, 81, 90), ]
}
tight <- function() {
  lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-9), check.nobs.vs.nRE = "ignore",
                    calc.derivs = FALSE)
}
pair_table <- function(m, method, term = "trt") {
  as.matrix(quiet(predictmeans(m, term, adj = "none", df_method = method))$pairs[, c("estimate", "std.error", "df")])
}

test_that("diag(), cs() and ar1() terms of lmer(): df, SEs and varcomp() of the same model written otherwise", {
  skip_on_cran()
  skip_if_not_installed("lme4", "2.0")
  d <- mer_cov_data()
  fit <- function(f) quiet(lme4::lmer(f, d, control = tight()))
  same <- list(
    list(fit(y ~ trt * x + diag(x | id)), fit(y ~ trt * x + (x || id))),
    list(fit(y ~ trt * T + diag(0 + T | id, hom = TRUE)), fit(y ~ trt * T + (1 | id:T))),
    list(fit(y ~ trt * T + cs(0 + T | id, hom = TRUE)), fit(y ~ trt * T + (1 | id) + (1 | id:T))))
  for (s in same) {
    expect_equal(lme4::REMLcrit(s[[1]]), lme4::REMLcrit(s[[2]]), tolerance = 1e-8)
    for (k in c("Kenward-Roger", "Satterthwaite")) {
      expect_equal(pair_table(s[[1]], k), pair_table(s[[2]], k), tolerance = 1e-4)
    }
  }
  v <- quiet(varcomp(same[[1]][[1]]))
  r <- quiet(varcomp(same[[1]][[2]]))
  expect_equal(v$SE, r$SE, tolerance = 1e-4)
  v <- quiet(varcomp(same[[2]][[1]]))
  r <- quiet(varcomp(same[[2]][[2]]))
  expect_identical(rownames(v), c("id.var", "residual"))
  expect_equal(unname(as.matrix(v[1:2])), unname(as.matrix(r[1:2])), tolerance = 1e-4)
  # equal covariance: the variance is the sum of the two, the correlation the first one's share
  v <- quiet(varcomp(same[[3]][[1]]))
  r <- quiet(varcomp(same[[3]][[2]]))
  expect_identical(rownames(v), c("id.var", "cor.id", "residual"))
  a <- r["id.(Intercept)", "vcov"]
  b <- r["id:T.(Intercept)", "vcov"]
  expect_equal(v$vcov, c(a + b, a / (a + b), r["residual", "vcov"]), tolerance = 1e-4)
  expect_equal(v["residual", "SE"], r["residual", "SE"], tolerance = 1e-4)
  # their tests: the reduced models are lme4's own terms
  p <- quiet(varcomp(same[[3]][[1]], test = TRUE))
  r0 <- quiet(varcomp(same[[3]][[2]], test = TRUE))
  expect_equal(p["cor.id", "LRT"], r0["id.(Intercept)", "LRT"], tolerance = 1e-4)
})

test_that("ar1() terms of lmer(): df, SEs and tests of gls() with corExp() and a nugget", {
  skip_on_cran()
  skip_if_not_installed("lme4", "2.0")
  d <- mer_cov_data(1)
  m <- quiet(lme4::lmer(y ~ trt * T + ar1(0 + T | id), d, control = tight()))
  g <- nlme::gls(y ~ trt * T, d, correlation = nlme::corExp(c(4, 0.4), form = ~ t | id, nugget = TRUE),
                 control = nlme::glsControl(tolerance = 1e-12, msTol = 1e-14, maxIter = 500, msMaxIter = 500))
  expect_equal(lme4::REMLcrit(m), -2 * as.numeric(logLik(g)), tolerance = 1e-8)
  for (k in c("Kenward-Roger", "Satterthwaite")) for (term in c("trt", "trt:T")) {
    expect_equal(pair_table(m, k, term), pair_table(g, k, term), tolerance = 1e-4)
  }
  v <- quiet(varcomp(m))
  phi <- coef(g$modelStruct$corStruct, unconstrained = FALSE)
  expect_equal(v$vcov, unname(c(sigma(g)^2 * (1 - phi[2]), exp(-1 / phi[1]), sigma(g)^2 * phi[2])), tolerance = 1e-4)
  # Kenward-Roger's information is that of varcomp()'s numerical derivatives
  expect_equal(sqrt(diag(attr(quiet(pm_vcov_kr(m)), "W"))), v$SE, tolerance = 1e-4)
})

test_that("cs() and ar1() terms with one SD per component: the information by formula and by derivatives agree", {
  skip_on_cran()
  skip_if_not_installed("lme4", "2.0")
  d <- mer_cov_data()
  d$w <- rep(c(1, 2, 1.5), length.out = nrow(d))
  for (f in list(y ~ trt + T + ar1(0 + T | id, hom = FALSE), y ~ trt + T + cs(0 + T | id),
                 y ~ trt + T + (1 | id) + ar1(0 + T | id))) {
    m <- quiet(lme4::lmer(f, d, weights = w, control = tight()))
    PhiA <- quiet(pm_vcov_kr(m))
    v <- quiet(varcomp(m))
    known <- c(!(pm_mer_known(m) %in% FALSE), FALSE)
    expect_identical(attr(PhiA, "information"), "observed")
    expect_equal(sqrt(diag(attr(PhiA, "W")))[!known], v$SE[!known], tolerance = 1e-3)
    expect_equal(pm_mer_theta_fun(m)(pm_mer_par(m)), unname(lme4::getME(m, "theta")), tolerance = 1e-10)
  }
})

test_that("a correlation or variance of a structured term at its bound is taken as known", {
  skip_on_cran()
  skip_if_not_installed("lme4", "2.0")
  d <- mer_cov_data()
  set.seed(4)
  # the same effect at all times: ar1() with correlation 1 is (1 | id)
  d$y <- rnorm(18)[d$id] * 2 + rnorm(nrow(d))
  m <- quiet(lme4::lmer(y ~ trt * T + ar1(0 + T | id), d, control = tight()))
  r <- quiet(lme4::lmer(y ~ trt * T + (1 | id), d, control = tight()))
  skip_if(lme4::REMLcrit(r) - lme4::REMLcrit(m) > 1e-6)
  expect_true(pm_singular(m))
  for (k in c("Kenward-Roger", "Satterthwaite")) {
    expect_equal(pair_table(m, k), pair_table(r, k), tolerance = 1e-3)
  }
  v <- quiet(varcomp(m))
  expect_true(is.na(v["cor.id", "SE"]))
  # no variation between groups: the term is out, its correlation has no value
  set.seed(9)
  d$y <- rnorm(nrow(d)) - ave(rnorm(nrow(d)), d$id)
  d$y <- d$y - ave(d$y, d$id, d$T) * 0.8
  m <- quiet(lme4::lmer(y ~ trt * T + ar1(0 + T | id), d, control = tight()))
  skip_if_not(all(lme4::getME(m, "theta") < 1e-8))
  k <- pair_table(m, "Kenward-Roger")
  expect_equal(k[, "df"], rep(nrow(d) - 15, 3), tolerance = 1e-6, ignore_attr = TRUE)
  v <- quiet(varcomp(m))
  expect_identical(v["id.var", "vcov"], 0)
  expect_true(is.na(v["cor.id", "vcov"]))
})

test_that("an lme4 fit without estimates (NaN) stops with what to do", {
  skip_if_not_installed("lme4", "2.0")
  m <- quiet(lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy))
  m@beta[] <- NaN
  expect_error(pm_slopes(m, "Days"), "no estimates (NaN)", fixed = TRUE)
  expect_error(varcomp(m), "no estimates (NaN)", fixed = TRUE)
})

test_that("permlmer() with structured terms: nesting by the covariances a term can give, V of the null model", {
  skip_on_cran()
  skip_if_not_installed("lme4", "2.0")
  d <- mer_cov_data()
  fit <- function(f) quiet(lme4::lmer(f, d, control = tight()))
  m <- list(int = fit(y ~ trt * T + (1 | id)), ar1 = fit(y ~ trt * T + ar1(0 + T | id)),
            het = fit(y ~ trt * T + ar1(0 + T | id, hom = FALSE)), us = fit(y ~ trt * T + (0 + T | id)),
            two = fit(y ~ trt * T + (x || id)), slope = fit(y ~ trt * T + (x | id)))
  nested <- outer(names(m), names(m), Vectorize(function(a, b) pm_mer_nested(m[[a]], m[[b]])))
  expect_identical(nested, rbind(rep(TRUE, 6),                                       # (1 | id) in every one
                                 c(FALSE, TRUE, TRUE, TRUE, FALSE, FALSE),           # ar1
                                 c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE),          # ar1, one SD per time
                                 c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),         # unstructured
                                 c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE),           # (x || id)
                                 c(FALSE, FALSE, FALSE, TRUE, FALSE, TRUE)))         # (x | id)
  ar1 <- m$ar1
  us <- m$us
  int <- m$int
  # the identity permutation gives the data back, so its LRT is the observed one: p = 1
  p <- quiet(permlmer(ar1, us, perms = cbind(seq_len(nrow(d)))))
  expect_equal(p[["Perm-p"]][2], 1)
  expect_error(permlmer(us, ar1, nperm = 9), "must be nested")
  # cs() with one SD is (1 | id) + (1 | id:T): the same permutation test
  cs <- fit(y ~ trt * T + cs(0 + T | id, hom = TRUE))
  sp <- fit(y ~ trt * T + (1 | id) + (1 | id:T))
  a <- quiet(permlmer(int, cs, nperm = 19, seed = 3))
  b <- quiet(permlmer(int, sp, nperm = 19, seed = 3))
  expect_equal(a$Chisq[2], b$Chisq[2], tolerance = 1e-4)
  expect_equal(a[["Perm-p"]][2], b[["Perm-p"]][2], tolerance = 0.11)
})

test_that("pm_equation(): structured lme4 terms by their structure, as glmmTMB", {
  skip_on_cran()
  skip_if_not_installed("lme4", "2.0")
  d <- mer_cov_data()
  fit <- function(f) quiet(lme4::lmer(f, d, control = tight()))
  tex <- function(m) paste(format(quiet(pm_equation(m)), "latex"), collapse = " ")
  expect_no_error(cs <- tex(fit(y ~ trt * x + cs(x | id))))
  expect_no_error(us <- tex(fit(y ~ trt * x + (x | id))))
  expect_false(identical(cs, us))
  expect_error(quiet(pm_equation(fit(y ~ trt * x + ar1(x | id)))), "lme4 covariance structure ar1()", fixed = TRUE)
})

## Unstructured terms at a bound: (x | id) with correlation +-1, or with one of its variances at 0.
slope_data <- function(seed, a, b) {
  set.seed(seed)
  d <- expand.grid(x = 0:4, id = factor(1:12))
  d$trt <- factor(as.integer(d$id) %% 2)
  d$y <- (a + b * d$x) * rnorm(12)[d$id] + rnorm(60)
  d
}
kr_df <- function(m, L) vapply(seq_len(nrow(L)), function(i) {
  unname(pm_kr_ddf(L[i, , drop = FALSE], as.matrix(vcov(m)), quiet(pm_vcov_kr(m))))
}, numeric(1))
slope_L <- rbind(c(0, 1, 0, 0), c(0, 0, 1, 0), c(0, 1, 0, 2))

test_that("(x | id) with correlation +-1: Kenward-Roger df are those of lmerTest, never near 0", {
  skip_on_cran()
  skip_if_not_installed("lmerTest")
  n <- 0
  for (s in 1:12) {
    d <- slope_data(s, 1.2, -0.6)
    m <- quiet(lme4::lmer(y ~ trt * x + (x | id), d, control = tight()))
    sing <- pm_mer_singular(m)[[1]]
    if (is.null(sing)) next
    n <- n + 1
    r <- quiet(lmerTest::as_lmerModLmerTest(m))
    ref <- vapply(1:3, function(i) lmerTest::contest1D(r, slope_L[i, ])$df, numeric(1))
    expect_equal(kr_df(m, slope_L), ref, tolerance = 1e-3)     # (0.005 in the worst case before 2026-12-24)
    expect_equal(unname(pm_satt_ddf(slope_L, pm_satt_parts(m))), ref, tolerance = 1e-3)
    # the information by varcomp()'s rows is that of its numerical derivatives; no interval for the covariance
    v <- quiet(varcomp(m))
    J <- pm_mer_deriv(m)$rows
    W <- attr(quiet(pm_vcov_kr(m)), "W")
    expect_equal(sqrt(diag(J %*% W[1:3, 1:3] %*% t(J))), v$SE[1:3], tolerance = 1e-3)
    expect_true(all(is.na(v[2, 3:4])))
  }
  expect_gt(n, 3)
})

test_that("(x | id) with the intercept variance at 0 has the results of (0 + x | id)", {
  skip_on_cran()
  n <- 0
  for (s in c(2, 16, 18)) {
    d <- slope_data(s, 0, 1)
    for (reml in c(TRUE, FALSE)) {
      m <- quiet(lme4::lmer(y ~ trt * x + (x | id), d, REML = reml, control = tight()))
      if (!identical(unname(pm_re_zero(m)), c(TRUE, FALSE))) next
      n <- n + 1
      r <- quiet(lme4::lmer(y ~ trt * x + (0 + x | id), d, REML = reml, control = tight()))
      if (reml) expect_equal(kr_df(m, slope_L), kr_df(r, slope_L), tolerance = 1e-4)
      expect_equal(pm_satt_ddf(slope_L, pm_satt_parts(m)), pm_satt_ddf(slope_L, pm_satt_parts(r)), tolerance = 1e-4)
      expect_equal(quiet(varcomp(m))[c("id.x", "residual"), "SE"], quiet(varcomp(r))$SE, tolerance = 1e-4)
    }
  }
  expect_gt(n, 2)
})

test_that("varcomp() of singular glmer() fits: SEs of the fit without what is at its bound", {
  skip_on_cran()
  # (lme4 2.1 keeps no Hessian of a singular fit)
  d <- expand.grid(i = 1:12, g = factor(1:15))
  fit <- function(f) {
    quiet(lme4::glmer(f, d, family = poisson, control = lme4::glmerControl(optimizer = "bobyqa",
                                                                          optCtrl = list(rhoend = 1e-8))))
  }
  set.seed(3)
  d$x <- rnorm(180)
  d$y <- rpois(180, exp(0.5 + 0.8 * d$x * rnorm(15)[d$g]))
  m <- fit(y ~ x + (x | g))
  r <- fit(y ~ x + (0 + x | g))
  skip_if_not(identical(unname(pm_re_zero(m)), c(TRUE, FALSE)))
  expect_equal(quiet(varcomp(m))["g.x", "SE"], quiet(varcomp(r))["g.x", "SE"], tolerance = 1e-3)
  set.seed(1)
  d$x <- rnorm(180)
  z <- rnorm(15)
  d$y <- rpois(180, exp(0.5 + (0.5 + 0.5 * d$x) * z[d$g]))
  m <- fit(y ~ x + (x | g))
  th <- lme4::getME(m, "theta")
  skip_if_not(th[3] < 1e-6)
  f <- quiet(update(m, devFunOnly = TRUE))
  H <- numDeriv::hessian(function(p) f(c(p[1:2], 0, p[3:4])), c(th[1:2], lme4::fixef(m)))
  J <- rbind(c(2 * th[1], 0), c(th[2], th[1]), c(0, 2 * th[2]))
  expect_equal(quiet(varcomp(m))$SE, sqrt(diag(J %*% (2 * solve(H))[1:2, 1:2] %*% t(J))), tolerance = 1e-3)
})
