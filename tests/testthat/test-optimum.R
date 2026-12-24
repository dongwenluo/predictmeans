## lmer() fits that stopped short of their REML or ML optimum (advice optimum_not_reached, pm_lmm_short()) and
## semireg() fits, which search on (pm_sr_search_again()). dev/sim-lmer-optimum.R

short_text <- function(x) {
  a <- advice(x)
  a$text[a$id == "optimum_not_reached"]
}

slope_data <- function() {
  set.seed(31)
  d <- expand.grid(t = 1:8, id = factor(1:12))
  d$x <- rnorm(96)
  d$z <- rnorm(96)
  d$f <- factor(rep(1:2, length.out = 96))
  b <- rnorm(12)
  d$y <- b[d$id] + 0.7 * b[d$id] * d$x + rnorm(12, sd = 0.4)[d$id] * d$z + sin(d$t) + rnorm(96)
  d$x1000 <- 1000 * d$x
  d
}

test_that("a random slope in large units: the advice names the optimum of the same model in units of 1", {
  skip_on_cran()
  d <- slope_data()
  small <- quiet(lme4::lmer(y ~ f + x + z + (x + z | id), d, REML = FALSE))
  large <- quiet(lme4::lmer(y ~ f + x1000 + z + (x1000 + z | id), d, REML = FALSE))
  # the ML log-likelihood does not depend on the units; lmer()'s does
  best <- predictmeans:::pm_lmm_short(small)
  best <- if (is.null(best)) as.numeric(logLik(small)) else best$best
  expect_lt(as.numeric(logLik(large)), best - 0.1)
  pm <- quiet(predictmeans(large, "f", adj = "none"))
  txt <- short_text(pm)
  expect_match(txt, "stopped short of the maximum likelihood optimum")
  expect_match(txt, format(round(best, 3), nsmall = 3), fixed = TRUE)
  # the call in the text reaches it, and then nothing is said
  start <- eval(parse(text = sub(".*start = (c\\([^)]*\\)).*", "\\1", txt)))
  again <- quiet(update(large, start = start))
  expect_equal(as.numeric(logLik(again)), best, tolerance = 1e-5)
  expect_length(short_text(quiet(predictmeans(again, "f", adj = "none"))), 0)
  # the results are those of the fit as given, and every front end says it
  expect_equal(diff(pm$means$estimate), unname(lme4::fixef(large)[["f2"]]), tolerance = 1e-8)
  for (x in list(quiet(contrastmeans(large, "f", ctrmatrix = rbind(c(1, -1)))), quiet(pm_slopes(large, "x1000")),
                 quiet(varcomp(large)), quiet(se_ranef(large)), quiet(R2_model(large)))) {
    expect_length(short_text(x), 1)
  }
})

test_that("a correlation of +-1 where lmer() stops short, against random starts; fits at their optimum say nothing", {
  skip_on_cran()
  short_by <- function(m) {
    f <- predictmeans:::pm_lmm_devfun(m)
    lo <- lme4::getME(m, "lower")
    set.seed(1)
    dev <- replicate(12, nlminb(ifelse(lo == 0, abs(rnorm(length(lo))), rnorm(length(lo))), f, lower = lo)$objective)
    th <- unname(lme4::getME(m, "theta"))
    (f(th) - min(f(th), dev)) / 2
  }
  gap <- found <- singular <- numeric()
  # (with lme4 2.0 lmer() stops short for the last four)
  for (s in c("1", "2", "3", "21", "32", "35", "39")) {
    set.seed(as.integer(s))
    d <- data.frame(id = gl(15, 6), x = rnorm(90), z = rnorm(90))
    b <- tcrossprod(rnorm(3), rnorm(15))
    d$y <- b[1, d$id] + b[2, d$id] * d$x + b[3, d$id] * d$z + rnorm(90)
    m <- quiet(lme4::lmer(y ~ x + z + (x + z | id), d))
    sh <- predictmeans:::pm_lmm_short(m)
    gap[s] <- short_by(m)
    found[s] <- if (is.null(sh)) 0 else sh$best - sh$fit
    singular[s] <- lme4::isSingular(m)
    if (!is.null(sh)) expect_equal(as.numeric(logLik(quiet(update(m, start = sh$start)))), sh$best, tolerance = 1e-5)
  }
  expect_true(any(gap > 0.005))                                       # (cases of both kinds)
  expect_true(any(gap < 1e-4 & singular))
  expect_true(all(abs(gap - found) < 0.01))
  oats <- lme4::lmer(yield ~ Variety + (1 | Block), nlme::Oats)
  expect_length(short_text(quiet(predictmeans(oats, "Variety", adj = "none"))), 0)
})

test_that("the search in lme4's structured terms and rescaled columns", {
  skip_on_cran()
  d <- slope_data()
  if (packageVersion("lme4") >= "2.0.0") {
    m <- quiet(lme4::lmer(y ~ f + x + cs(x | id), d))
    expect_null(predictmeans:::pm_lmm_short(m))
    m2 <- quiet(lme4::lmer(y ~ f + x1000 + z + (x1000 + z | id), d, control = lme4::lmerControl(autoscale = TRUE)))
    # (the start belongs to the user's fit, on its rescaled columns)
    sh <- predictmeans:::pm_lmm_short(predictmeans:::pm_unpad(m2))
    if (is.null(sh)) sh <- list(fit = as.numeric(logLik(m2)), start = unname(lme4::getME(m2, "theta")))
    expect_equal(sh$fit, as.numeric(logLik(m2)), tolerance = 1e-8)
    expect_gte(as.numeric(logLik(quiet(update(m2, start = sh$start)))), sh$fit - 1e-3)
  }
  b <- predictmeans:::pm_mer_bounds(list(list(code = "us", nc = 3, par = 1:6),
                                         list(code = "cs", nc = 2, par = 7:9, sd = 7:8, rho = 9L, lower = -1)))
  expect_identical(b$lower, c(0, -Inf, -Inf, 0, -Inf, 0, 0, 0, -1))
  expect_identical(b$upper, rep(c(Inf, 1), c(8, 1)))
})

test_that("semireg() reaches the same optimum in any units of a random slope's covariate", {
  skip_on_cran()
  d <- slope_data()
  a <- quiet(semireg(y ~ f + x + z + s(t, k = 5) + (x + z | id), data = d))
  b <- quiet(semireg(y ~ f + x1000 + z + s(t, k = 5) + (x1000 + z | id), data = d))
  # (REML in units of x / 1000: less log(1000))
  expect_equal(as.numeric(logLik(b$semer)), as.numeric(logLik(a$semer)) - log(1000), tolerance = 1e-5)
  expect_true("reml_restart" %in% advice(b)$id)
  pa <- quiet(predictmeans(a, "f", adj = "none"))$pairs
  pb <- quiet(predictmeans(b, "f", adj = "none"))$pairs
  expect_equal(pb$estimate, pa$estimate, tolerance = 1e-3)
  expect_equal(pb$std.error, pa$std.error, tolerance = 1e-3)
  # the refits to a new response search the same way
  y <- rev(d$y)
  ra <- predictmeans:::pm_mer_refit(a$semer, y)
  rb <- predictmeans:::pm_mer_refit(b$semer, y)
  expect_equal(as.numeric(logLik(rb)), as.numeric(logLik(ra)) - log(1000), tolerance = 1e-4)
})

test_that("no function moves the parameters of a fit (lme4 shares their memory with its deviance function)", {
  skip_on_cran()
  set.seed(5)
  d <- expand.grid(t = 1:8, id = factor(1:14))
  d$f <- factor(rep(1:2, length.out = 112))
  d$k <- rpois(112, exp(0.5 + 0.4 * sin(d$t) + rnorm(14, 0, 0.3)[d$id]))
  d$y <- rnorm(14)[d$id] + sin(d$t) + rnorm(112)
  for (fit in list(quiet(semireg(k ~ f + s(t, k = 5) + (1 | id), data = d, family = poisson)),
                   quiet(semireg(y ~ f + s(t, k = 5) + (1 | id), data = d)))) {
    th <- lme4::getME(fit$semer, "theta") + 0
    fit$cache <- NULL                                                 # (nothing kept: computed at each call)
    first <- quiet(semipred(fit, covariate = "t", unconditional = TRUE))$pred_df
    quiet(predictmeans(fit, "f", adj = "none"))
    quiet(varcomp(fit$semer))
    expect_identical(lme4::getME(fit$semer, "theta") + 0, th)
    expect_equal(quiet(semipred(fit, covariate = "t", unconditional = TRUE))$pred_df, first, tolerance = 1e-10)
  }
})
