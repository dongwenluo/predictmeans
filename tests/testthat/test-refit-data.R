## Outside review F03 (2026-12-10): data read again from the call or the environment must be those of the fit;
## a data frame changed after the fit stops instead of giving other means (pm_check_refit_data(), R/refgrid.R).

make_d <- function() {
  set.seed(1)
  data.frame(g = factor(rep(c("a", "b", "c"), each = 6)), x = rnorm(18), y = rnorm(18, 8))
}

test_that("changed values or rows after an lm fit stop; reordered, subset and NA rows keep the fit's means", {
  d <- make_d()
  fit <- lm(y ~ g + x, data = d)
  r0 <- quiet(predictmeans(fit, "g"))$means$estimate
  d$x <- d$x * 10
  expect_error(quiet(predictmeans(fit, "g")), "data of the fit have changed")
  d <- make_d()[1:12, ]
  expect_error(quiet(predictmeans(fit, "g")), "12 rows now, 18 in the fit")
  # the data given in 'data' are used as before
  expect_equal(quiet(predictmeans(fit, "g", data = make_d()))$means$estimate, r0)
  # unchanged data: reordered rows, a subset and rows with NA give the means of the fit (emmeans as reference)
  d <- make_d()[sample(18), ]
  fr <- lm(y ~ g + x, data = d)
  expect_equal(quiet(predictmeans(fr, "g"))$means$estimate, r0)
  d <- make_d()
  d$y[2] <- NA
  fs <- lm(y ~ g + x, data = d, subset = x > -1)
  skip_if_not_installed("emmeans")
  expect_equal(quiet(predictmeans(fs, "g"))$means$estimate, summary(emmeans::emmeans(fs, ~ g))$emmean, tolerance = 1e-10)
})

test_that("an lmer fit whose data changed stops", {
  skip_on_cran()
  d <- make_d()
  d$b <- factor(rep(1:6, 3))
  fit <- quiet(lme4::lmer(y ~ g + x + (1 | b), data = d))
  expect_silent(quiet(predictmeans(fit, "g")))
  d$x <- rev(d$x)
  expect_error(quiet(predictmeans(fit, "g")), "data of the fit have changed")
})

test_that("a changed variable inside a function of the formula stops too (Rule 1 review 2026-12-10)", {
  d <- make_d()
  d$x <- abs(d$x) + 1
  d$b <- factor(rep(1:6, 3))
  fits <- list(lm(y ~ g + log(x), data = d), lm(y ~ g + factor(b), data = d), lm(y ~ g + poly(x, 2), data = d),
               lm(y ~ g + splines::ns(x, 3), data = d))
  for (f in fits) expect_silent(quiet(predictmeans(f, "g")))
  d$x <- d$x * 3
  d$b[1:3] <- "6"
  for (f in fits) expect_error(quiet(predictmeans(f, "g")), "data of the fit have changed")
})

## Outside review 2026-12-21, item 2: the user's data first for every class; gls and lme data checked against the fit
## (no model frame: the fixed part rebuilt from the data must give the fit's fitted values, and the response its
## fitted values plus residuals).
test_that("gls and lme: changed data stop or are not used; the user's data come first; lmer takes the right data", {
  skip_on_cran()
  d <- make_d()
  d$b <- factor(rep(1:6, 3))
  saved <- d
  fg <- nlme::gls(y ~ g + x, data = d)
  fl <- nlme::lme(y ~ g + x, random = ~ 1 | b, data = d)
  fm <- quiet(lme4::lmer(y ~ g + x + (1 | b), data = d))
  m_g <- quiet(predictmeans(fg, "g"))$means$estimate
  m_l <- quiet(predictmeans(fl, "g"))$means$estimate
  m_m <- quiet(predictmeans(fm, "g"))$means$estimate
  d$x <- d$x + 1                                         # the data change after the fits
  expect_error(quiet(predictmeans(fg, "g")), "not those it was fitted to \\(the fixed part")
  expect_equal(quiet(predictmeans(fl, "g"))$means$estimate, m_l)          # lme keeps the data it was fitted to
  expect_error(quiet(predictmeans(fm, "g")), "data of the fit have changed")
  # the right data given: the fit's means (before, gls ignored them and lmer stopped)
  expect_equal(quiet(predictmeans(fg, "g", data = saved))$means$estimate, m_g)
  expect_equal(quiet(predictmeans(fm, "g", data = saved))$means$estimate, m_m)
  expect_equal(quiet(covariatemeans(fg, covariate = "x", data = saved))$means$estimate,
               quiet(covariatemeans(nlme::gls(y ~ g + x, data = saved), covariate = "x"))$means$estimate)
  # the wrong data given stop too, for every class
  expect_error(quiet(predictmeans(fg, "g", data = d)), "not those it was fitted to")
  expect_error(quiet(predictmeans(fm, "g", data = d)), "data of the fit have changed")
  expect_error(quiet(predictmeans(lm(y ~ g + x, data = saved), "g", data = d)), "data of the fit have changed")
  # the response changed only: the data are still not the fit's
  d2 <- saved
  d2$y <- d2$y + 1
  expect_error(quiet(predictmeans(fg, "g", data = d2)), "their response differs")
  # after serialisation, with the data changed
  f2 <- unserialize(serialize(fg, NULL))
  expect_error(quiet(predictmeans(f2, "g")), "not those it was fitted to")
  expect_equal(quiet(predictmeans(f2, "g", data = saved))$means$estimate, m_g)
})

test_that("gls and lme: subset, rows with NA (na.omit, na.exclude) and variance weights keep the fit's rows", {
  skip_on_cran()
  d <- make_d()
  d$b <- factor(rep(1:6, 3))
  d$w <- rep(1:3, 6)
  d$y[4] <- NA
  fits <- list(nlme::gls(y ~ g + x, data = d, na.action = na.omit, subset = x > -1.5),
               nlme::gls(y ~ g + poly(x, 2), data = d, na.action = na.exclude, weights = nlme::varFixed(~ w)),
               nlme::lme(y ~ g + x, random = ~ 1 | b, data = d, na.action = na.exclude, subset = x > -1.5),
               nlme::lme(y ~ g + x, random = ~ 1 | b, data = d, na.action = na.omit, weights = nlme::varFixed(~ w)))
  keep <- list(d$x > -1.5 & !is.na(d$y), !is.na(d$y), d$x > -1.5 & !is.na(d$y), !is.na(d$y))
  for (k in seq_along(fits)) {
    f <- fits[[k]]
    expect_identical(nrow(pm_get_data(f)), sum(keep[[k]]))          # the fit's rows, checked against it
    # by hand: x at its mean over the fit's rows (poly: its basis there, from the fit's rows)
    b <- if (inherits(f, "lme")) nlme::fixef(f) else coef(f)
    xm <- mean(d$x[keep[[k]]])
    zx <- if (k == 2) predict(poly(d$x[keep[[k]]], 2), xm) else xm
    ref <- unname(b[1] + c(0, b["gb"], b["gc"]) + sum(zx * b[grep("x", names(b))]))
    expect_equal(quiet(predictmeans(f, "g", vcov_adjust = FALSE))$means$estimate, ref, tolerance = 1e-10)
  }
})

test_that("gls and lme: data that already lack the NA rows; one check per call; Kmatrix() names the mismatch (review)", {
  skip_on_cran()
  d <- make_d()
  d$b <- factor(rep(1:6, 3))
  d$y[c(4, 11)] <- NA
  dc <- na.omit(d)
  rownames(dc) <- NULL                                   # (renumbered: the fit's NA row names are rows of dc too)
  for (f in list(nlme::gls(y ~ g + x, data = d, na.action = na.omit),
                 nlme::lme(y ~ g + x, random = ~ 1 | b, data = d, na.action = na.omit))) {
    ref <- quiet(predictmeans(f, "g"))$means
    expect_equal(quiet(predictmeans(f, "g", data = dc))$means, ref, tolerance = 0)
    expect_equal(quiet(predictmeans(f, "g", data = d))$means, ref, tolerance = 0)
  }
  n <- 0
  check <- pm_check_nlme_data
  local_mocked_bindings(pm_check_nlme_data = function(d, model) { n <<- n + 1; check(d, model) })
  quiet(predictmeans(nlme::gls(y ~ g + x, data = d, na.action = na.omit), "g", pairwise = TRUE))
  expect_identical(n, 1)
  d2 <- dc
  d2$y <- d2$y + 1
  expect_error(Kmatrix(nlme::gls(y ~ g + x, data = dc), "g", data = d2), "their response differs")
})

test_that("a vector in the formula's environment, such as knots, is a constant, not a missing variable", {
  set.seed(3)
  d <- data.frame(x = runif(60), f = factor(rep(1:2, 30)), g = gl(6, 10))
  d$y <- sin(5 * d$x) + (d$f == "2") * 0.4 + rnorm(60, 0, 0.3)
  KN <- c(0.3, 0.6)
  means <- function(m, ...) quiet(predictmeans(m, "f", adj = "none", ...))$means
  ref <- means(lm(y ~ f + splines::ns(x, knots = c(0.3, 0.6)), d))
  m <- lm(y ~ f + splines::ns(x, knots = KN), d)
  expect_equal(means(m)[c("estimate", "std.error")], ref[c("estimate", "std.error")], tolerance = 1e-10)
  expect_equal(means(m, data = d)$estimate, ref$estimate, tolerance = 1e-10)
  # a variable that the user's data lack is still missing, also when another object has its name
  z <- 1:7
  d2 <- d
  d2$z <- rnorm(60)
  for (fo in list(y ~ f + z, y ~ f + exp(z))) {
    expect_error(means(lm(fo, d2), data = d), "Can't find the variable(s)", fixed = TRUE)
  }
  # mgcv's predict() cannot use such a vector
  g <- mgcv::gam(y ~ f + splines::ns(x, knots = KN), data = d)
  expect_error(quiet(predictmeans(g, "f", adj = "none", data = d)), "mgcv cannot predict from such a gam")
  # (a variable that the data lack keeps the message about the data)
  g <- mgcv::gam(y ~ f + z, data = d2)
  expect_error(quiet(predictmeans(g, "f", adj = "none", data = d)), "Can't find the variable(s)", fixed = TRUE)
})

test_that("a constant of the formula changed after the fit stops, never means of another model (Rule 1 review)", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(x = runif(60), f = gl(2, 1, 60), id = gl(10, 6))
  d$y <- sin(5 * d$x) + 0.4 * (d$f == "2") + rnorm(60, 0, 0.3)
  B <- c(0, 0.3, 0.6, 1)
  TH <- 0.5
  fits <- list(lm(y ~ f + cut(x, B), d), lm(y ~ f + pmax(x - TH, 0), d),
               quiet(lme4::lmer(y ~ f + pmax(x - TH, 0) + (1 | id), d)))
  before <- lapply(fits, function(m) quiet(predictmeans(m, "f", adj = "none"))$means$estimate)
  same <- quiet(predictmeans(lm(y ~ f + pmax(x - 0.5, 0), d), "f", adj = "none"))$means$estimate
  expect_equal(before[[2]], same)
  B <- c(0, 0.1, 0.2, 1)
  TH <- 0.2
  for (m in fits) expect_error(quiet(predictmeans(m, "f", adj = "none")), "'(B|TH)', or the data, have changed")
})

test_that("a gam: a covariate missing from 'data' is asked for, not taken for knots only (Rule 1 review)", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(x = runif(60), z = runif(60), f = gl(2, 1, 60))
  d$y <- d$x + rnorm(60)
  g <- mgcv::gam(y ~ f + log(z) + s(x, k = 4), data = d)
  expect_error(quiet(predictmeans(g, "f", adj = "none", data = d[c("x", "f", "y")])), "supply the data set used")
})
