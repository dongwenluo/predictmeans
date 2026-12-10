## Outside review F03 (2026-12-10): data read again from the call or the environment must be those of the fit;
## a data frame changed after the fit stops instead of giving other means (pm_check_refit_data(), R/refgrid.R).

q <- function(e) suppressWarnings(suppressMessages(e))
make_d <- function() {
  set.seed(1)
  data.frame(g = factor(rep(c("a", "b", "c"), each = 6)), x = rnorm(18), y = rnorm(18, 8))
}

test_that("changed values or rows after an lm fit stop; reordered, subset and NA rows keep the fit's means", {
  d <- make_d()
  fit <- lm(y ~ g + x, data = d)
  r0 <- q(predictmeans(fit, "g"))$means$estimate
  d$x <- d$x * 10
  expect_error(q(predictmeans(fit, "g")), "data of the fit have changed")
  d <- make_d()[1:12, ]
  expect_error(q(predictmeans(fit, "g")), "12 rows now, 18 in the fit")
  # the data given in 'data' are used as before
  expect_equal(q(predictmeans(fit, "g", data = make_d()))$means$estimate, r0)
  # unchanged data: reordered rows, a subset and rows with NA give the means of the fit (emmeans as reference)
  d <- make_d()[sample(18), ]
  fr <- lm(y ~ g + x, data = d)
  expect_equal(q(predictmeans(fr, "g"))$means$estimate, r0)
  d <- make_d()
  d$y[2] <- NA
  fs <- lm(y ~ g + x, data = d, subset = x > -1)
  skip_if_not_installed("emmeans")
  expect_equal(q(predictmeans(fs, "g"))$means$estimate, summary(emmeans::emmeans(fs, ~ g))$emmean, tolerance = 1e-10)
})

test_that("an lmer fit whose data changed stops", {
  skip_on_cran()
  d <- make_d()
  d$b <- factor(rep(1:6, 3))
  fit <- q(lme4::lmer(y ~ g + x + (1 | b), data = d))
  expect_silent(q(predictmeans(fit, "g")))
  d$x <- rev(d$x)
  expect_error(q(predictmeans(fit, "g")), "data of the fit have changed")
})

test_that("a changed variable inside a function of the formula stops too (Rule 1 review 2026-12-10)", {
  d <- make_d()
  d$x <- abs(d$x) + 1
  d$b <- factor(rep(1:6, 3))
  fits <- list(lm(y ~ g + log(x), data = d), lm(y ~ g + factor(b), data = d), lm(y ~ g + poly(x, 2), data = d),
               lm(y ~ g + splines::ns(x, 3), data = d))
  for (f in fits) expect_silent(q(predictmeans(f, "g")))
  d$x <- d$x * 3
  d$b[1:3] <- "6"
  for (f in fits) expect_error(q(predictmeans(f, "g")), "data of the fit have changed")
})
