# fit$semer, the mixed model inside a semireg() fit, in the front ends: its smooths are held at 0 and the advice says so

se_data <- function() {
  set.seed(7)
  d <- expand.grid(x = 1:8, A = factor(c("a1", "a2", "a3")), B = factor(c("u", "v")), Block = factor(1:4))
  d$y <- 5 + sin(d$x/2)*(1 + (d$A == "a3")) + rnorm(4, 0, 0.4)[d$Block] + rnorm(nrow(d), 0, 0.5)
  d$n <- rpois(nrow(d), exp(1 + 0.5*sin(d$x/2)*(1 + (d$A == "a3")) + rnorm(4, 0, 0.2)[d$Block]))
  d$AB <- interaction(d$A, d$B)
  d
}
lev <- function(r) {
  a <- advice(r)
  a$level[a$id == "smooths_left_out"]
}

test_that("curves of their own: a caution in every front end on fit$semer, none on the fit", {
  skip_on_cran()
  f <- quiet(semireg(y ~ A + s(x, by = A, k = 5) + (1 | Block), data = se_data()))
  s <- f$semer
  pm <- quiet(predictmeans(s, "A"))
  k <- quiet(contrastmeans(s, "A", "trt.vs.ctrl", joint = TRUE))
  for (r in list(pm, k, quiet(contrastmeans(pm, "pairwise")), quiet(pm_joint(s, "A")), quiet(pm_joint(pm)),
                 quiet(covariatemeans(s, "A", "x")), quiet(pm_slopes(s, "x", "A")))) expect_equal(lev(r), "caution")
  expect_match(advice(k)$text[1], "s\\(x\\):Aa1.*between levels of A leave out.*contrastmeans\\(fit")
  expect_output(print(k), "held at 0")
  # the numbers it warns of: the fixed part only, against the means on the curves
  fk <- quiet(contrastmeans(f, "A", "trt.vs.ctrl", joint = TRUE))
  expect_false(isTRUE(all.equal(k$contrasts$estimate, fk$contrasts$estimate, tolerance = 0.05)))
  for (r in list(fk, quiet(predictmeans(f, "A")), quiet(pm_joint(f, "A")), quiet(semipred(f, "A", "x")))) {
    expect_length(lev(r), 0)
  }
  # its smooth blocks are not random factors with few levels (Block, 4 levels, is)
  for (r in list(pm, k, quiet(varcomp(f)), quiet(se_ranef(f)))) {
    few <- advice(r)$text[advice(r)$id == "few_re_levels"]
    expect_match(few, "Few levels for Block \\(4\\):")
  }
})

test_that("a common smooth: a note for the means, nothing for contrasts and tests, which are those of the fit", {
  skip_on_cran()
  f <- quiet(semireg(y ~ A + s(x, k = 5) + (1 | Block), data = se_data()))
  s <- f$semer
  pm <- quiet(predictmeans(s, "A"))
  expect_equal(lev(pm), "note")
  k <- quiet(contrastmeans(s, "A", "pairwise"))
  expect_length(lev(k), 0)
  expect_length(lev(quiet(pm_joint(s, "A"))), 0)
  expect_length(lev(quiet(contrastmeans(pm, "pairwise"))), 0)
  v <- c("estimate", "std.error", "df", "p.value")
  expect_equal(k$contrasts[v], quiet(contrastmeans(f, "A", "pairwise"))$contrasts[v], tolerance = 1e-5)
  expect_equal(lev(quiet(covariatemeans(s, "A", "x"))), "caution")
})

test_that("which differences leave a smooth out: other factors, cells of two factors, weights, random curves", {
  skip_on_cran()
  d <- se_data()
  fb <- quiet(semireg(y ~ A*B + s(x, by = B, k = 5) + (1 | Block), data = d))$semer
  expect_length(lev(quiet(contrastmeans(fb, "A", "pairwise"))), 0)          # (the same average over B for every A)
  expect_equal(lev(quiet(contrastmeans(fb, "B", "pairwise"))), "caution")
  expect_equal(lev(quiet(predictmeans(fb, "A", weights = "cells"))), "caution")
  fc <- quiet(semireg(y ~ A*B + s(x, by = AB, k = 5) + (1 | Block), data = d))      # (AB: A and B in one)
  expect_true(all(c("A", "B", "AB") %in% attr(fc$semer, "semireg_smooths")$smooths[[1]]$vars))
  expect_equal(lev(quiet(contrastmeans(fc$semer, "A", "pairwise"))), "caution")
  fd <- quiet(semireg(y ~ s(x, A:B, bs = "os", k = 5) + (1 | Block), data = d))
  expect_equal(lev(quiet(contrastmeans(fd$semer, "A", "pairwise"))), "caution")
  # random curves are deviations of the groups, rightly at 0 in a mean
  fr <- quiet(semireg(y ~ A*x + (s(x, k = 4) | Block), data = d))
  expect_length(attr(fr$semer, "semireg_smooths")$smooths, 0)
  expect_length(lev(quiet(predictmeans(fr$semer, "A"))), 0)
  # an lmer() fit has none of this
  expect_null(pm_advice_semer(lme4::lmer(y ~ A + (1 | Block), d), "means", "A"))
  expect_length(pm_smooth_blocks(lme4::lmer(y ~ A + (1 | Block), d)), 0)
})

test_that("the same for generalized fits, lme4 and glmmTMB", {
  skip_on_cran()
  d <- se_data()
  f <- quiet(semireg(n ~ A + s(x, by = A, k = 5) + (1 | Block), family = poisson, data = d))
  expect_equal(lev(quiet(contrastmeans(f$semer, "A", "pairwise"))), "caution")
  expect_length(lev(quiet(contrastmeans(f, "A", "pairwise"))), 0)
  skip_if_not_installed("glmmTMB")
  g <- quiet(semireg_tmb(n ~ A + s(x, by = A, k = 5) + (1 | Block), family = poisson, data = d))
  expect_equal(lev(quiet(predictmeans(g$semer, "A"))), "caution")
  expect_length(lev(quiet(predictmeans(g, "A"))), 0)
})
