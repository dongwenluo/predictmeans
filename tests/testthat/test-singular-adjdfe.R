## Singular fits are noted and recorded; adjusted p-values use each pair's df (SAS ADJDFE=ROW)

test_that("a singular lmer fit gives the singular_fit advice (one line, no message) and settings$singular", {
  set.seed(4)
  d <- expand.grid(A = factor(1:3), rep = 1:4, block = factor(1:5))
  d$y <- as.integer(d$A) + rnorm(nrow(d))              # no block effect: the block variance is 0
  m <- suppressMessages(lme4::lmer(y ~ A + (1 | block), data = d))
  skip_if_not(lme4::isSingular(m))
  expect_silent(pm <- predictmeans(m, "A", plot = FALSE))
  expect_true("singular_fit" %in% advice(pm)$id)
  expect_true(pm$settings$singular)
  expect_true("singular_fit" %in% advice(contrastmeans(m, "A", ctrmatrix = rbind(c(-1, 1, 0))))$id)
  Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
  m2 <- lme4::lmer(yield ~ nitro + (1 | Block), data = Oats)
  expect_false(predictmeans(m2, "nitro", plot = FALSE)$settings$singular)
  expect_true(is.na(predictmeans(lm(yield ~ nitro, data = Oats), "nitro", plot = FALSE)$settings$singular))
})

test_that("Tukey and Scheffe adjustments use each pair's own df (SAS ADJDFE=ROW)", {
  Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
  Ou <- Oats[-c(1, 2, 30), ]                          # unbalanced: the pairs' KR df differ
  m <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Ou)
  pr <- predictmeans(m, "Variety", adj = "tukey", plot = FALSE)$pairs
  expect_gt(diff(range(pr$df)), 0.01)
  expect_equal(pr$p.adj, ptukey(sqrt(2) * abs(pr$statistic), 3, pr$df, lower.tail = FALSE))
  ps <- predictmeans(m, "Variety", adj = "scheffe", plot = FALSE)$pairs
  expect_equal(ps$p.adj, pf(ps$statistic^2 / 2, 2, ps$df, lower.tail = FALSE))
})

test_that("a small group SD of a Poisson fit with very large counts is not singular (link scale: lme4's tolerance)", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(g = gl(12, 10), t = gl(2, 1, 120))
  d$y <- rpois(120, exp(18 + 8e-4 * rnorm(12)[d$g]))
  m <- suppressMessages(suppressWarnings(lme4::glmer(y ~ t + (1 | g), d, family = poisson)))
  expect_lt(attr(lme4::VarCorr(m)$g, "stddev"), 1e-3)
  expect_false(pm_singular(m))
})

## lme4's default optimiser can stop short of a variance's REML estimate of 0 (9 df instead of 51 between whole plots):
## fits stopped on purpose at theta = 'th'.
stop_at <- function(th) lme4::lmerControl(optimizer = function(fn, par, lower, upper, control) {
  list(par = th, fval = fn(th), convergence = 0)
}, calc.derivs = FALSE)

test_that("a very small variance is zero when the criterion at 0 is at least as good, for every function", {
  skip_on_cran()
  O <- as.data.frame(nlme::Oats)
  O$N <- factor(O$nitro)
  b <- c(I = 0.6, II = -0.4, III = -0.2, IV = 0.1, V = -0.3, VI = 0.2)
  # (the blocks differ, their whole plots do not)
  O$z <- unname(resid(lm(cos(seq_len(72)) ~ Block:Variety, O)) + b[as.character(O$Block)])
  for (reml in c(TRUE, FALSE)) {
    fit <- function(...) suppressMessages(suppressWarnings(
      lme4::lmer(z ~ Variety * N + (1 | Block/Variety), O, REML = reml, ...)))
    exact <- fit(control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-9)))
    th <- unname(lme4::getME(exact, "theta"))
    expect_lt(th[1], 1e-6)
    expect_gt(th[2], 0.1)
    near <- fit(control = stop_at(c(0.0034, th[2])))                   # (1.2e-5 of the residual variance)
    expect_identical(unname(pm_re_zero(near)), c(TRUE, FALSE))
    expect_identical(pm_theta_zero(near), c(TRUE, FALSE))
    expect_identical(unname(lme4::getME(near, "theta")), c(0.0034, th[2]))      # (the fit is not touched)
    a <- predictmeans(near, "Variety", adj = "none")
    e <- predictmeans(exact, "Variety", adj = "none")
    expect_equal(a$pairs$df, e$pairs$df, tolerance = 1e-3)
    expect_equal(a$pairs$std.error, e$pairs$std.error, tolerance = 1e-3)
    expect_true(a$settings$singular)
    expect_true("singular_fit" %in% advice(a)$id)
    expect_equal(as.data.frame(varcomp(near)), as.data.frame(varcomp(exact)), tolerance = 1e-3)
    expect_equal(varcomp(near)$vcov[1], 0)
    expect_true("variance_at_zero" %in% advice(se_ranef(near))$id)
  }
  # an estimate as small that the data want larger is estimated, not zero
  low <- fit(control = stop_at(c(0, 0.0034)))
  expect_identical(unname(pm_re_zero(low)), c(TRUE, FALSE))
})

test_that("the deviance function made from a fit is the fit's own; components and their theta", {
  skip_on_cran()
  O <- as.data.frame(nlme::Oats)
  O$w <- rep(1:3, 24)
  O$o <- cos(seq_len(72))
  fits <- suppressMessages(suppressWarnings(list(
    lme4::lmer(log(yield) ~ Variety + (1 | Block/Variety), O, weights = w, subset = nitro > 0),
    lme4::lmer(yield ~ Variety + offset(o) + (nitro | Block), O, REML = FALSE),
    lme4::lmer(yield ~ nitro + (nitro || Block), O, offset = o))))
  for (m in fits) {
    f <- pm_lmm_devfun(m)
    g <- suppressMessages(update(m, devFunOnly = TRUE))
    th <- unname(lme4::getME(m, "theta"))
    expect_equal(f(th), if (lme4::isREML(m)) lme4::REMLcrit(m) else -2 * c(logLik(m)), tolerance = 1e-10,
                 ignore_attr = TRUE)
    expect_equal(f(th/2), g(th/2), tolerance = 1e-10)
  }
  expect_named(pm_re_zero(fits[[2]]), c("Block.(Intercept)", "Block.nitro"))
  expect_identical(vapply(pm_mer_cov(fits[[2]]), `[[`, "", "code"), "us")
  expect_identical(lapply(pm_mer_cov(fits[[3]]), `[[`, "par"), list(1L, 2L))
  skip_if_not_installed("lme4", "2.0")
  m <- quiet(lme4::lmer(yield ~ Variety + ar1(0 + factor(nitro) | Block), O, REML = FALSE))
  expect_identical(pm_mer_cov(m)[[1]][c("code", "nc", "par", "rho")], list(code = "ar1", nc = 4L, par = 1:2, rho = 2L))
  expect_equal(pm_lmm_devfun(m)(pm_mer_par(m)), -2 * c(logLik(m)), tolerance = 1e-10, ignore_attr = TRUE)
})
