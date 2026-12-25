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

test_that("the call in the advice works as printed for cs() terms and for other optimisers", {
  skip_on_cran()
  skip_if_not_installed("lme4", "2.0")
  set.seed(97)
  d <- expand.grid(t = 1:5, id = factor(1:14))
  d$b <- sample(1:6, 70, TRUE)
  d$x <- rnorm(70)
  d$z <- rnorm(70)
  b <- rnorm(14)
  d$y <- b[d$id] * (1 + 0.8 * d$x) + rnorm(70)
  d$x <- 1000 * d$x
  d$f <- factor(rep(1:2, length.out = 70))
  reached <- function(fit, txt) {
    best <- as.numeric(sub(".*but (-?[0-9.]+) is reached.*", "\\1", txt))
    again <- quiet(eval(parse(text = sub(" \\(lme4 then.*|\\.$", "", sub(".*refit it: ", "", txt)))))
    c(as.numeric(logLik(again)) - best, length(short_text(quiet(R2_model(again)))))
  }
  # the optimum has a correlation of 1: lme4 gives NaN from there
  fit <- quiet(lme4::lmer(y ~ f + x + z + cs(x + z | id), d, REML = FALSE))
  txt <- short_text(quiet(R2_model(fit)))
  expect_match(txt, "0.9999), control = lmerControl(optimizer = \"nlminbwrap\", optCtrl = list(iter.max = 0))",
               fixed = TRUE)
  expect_equal(reached(fit, sub("lmerControl", "lme4::lmerControl", txt)), c(0, 0), tolerance = 0.005)
  # (the user's other settings are kept)
  k <- predictmeans:::pm_nlminb_control(quote(lme4::lmerControl("bobyqa", calc.derivs = FALSE,
                                                                optCtrl = list(maxfun = 9))))
  expect_identical(k, quote(lme4::lmerControl(optimizer = "nlminbwrap", calc.derivs = FALSE)))
  expect_identical(predictmeans:::pm_nlminb_control(NULL), quote(lmerControl(optimizer = "nlminbwrap")))
  # ... also when they are in a variable
  my <- lme4::lmerControl("bobyqa", calc.derivs = FALSE, check.nobs.vs.nRE = "ignore")
  k <- eval(predictmeans:::pm_nlminb_control(quote(my), stay = TRUE))
  expect_equal(k, lme4::lmerControl("nlminbwrap", calc.derivs = FALSE, check.nobs.vs.nRE = "ignore",
                                    optCtrl = list(iter.max = 0)))
  set.seed(1)                                            # (3 effects for 3 rows per id: lmer() stops without 'my')
  d <- expand.grid(t = 1:3, id = factor(1:20))
  d$x <- rnorm(60) * 1000
  d$z <- rnorm(60)
  b <- rnorm(20)
  d$y <- b[d$id] * (1 + d$x / 1000) + rnorm(60)
  fit <- quiet(lme4::lmer(y ~ x + z + (x + z | id), d, control = my))
  txt <- short_text(quiet(R2_model(fit)))
  expect_match(txt, "control = replace(my, ", fixed = TRUE)
  expect_equal(reached(fit, txt), c(0, 0), tolerance = 0.005)
})

test_that("semireg() does not stop at a saddle point just off a correlation of 1 (review of 40c2069..418e693)", {
  skip_on_cran()
  set.seed(138)
  d <- expand.grid(t = 1:8, id = factor(1:12))
  d$x <- rnorm(96)
  d$z <- rnorm(96)
  b <- rnorm(12)
  d$f <- factor(rep(1:2, length.out = 96))
  d$y <- b[d$id] * (1 + 0.7 * d$x) + sin(d$t) + rnorm(96)
  invisible(runif(96))
  d$o <- rnorm(96, 5)
  ll <- vapply(c(1, 1000, 0.001), function(k) {
    d$x <- d$x * k
    fit <- quiet(semireg(y ~ f + x + z + s(t, k = 5) + (x + z | id) + offset(o), data = d))
    as.numeric(logLik(fit$semer)) + log(k)
  }, 1)
  expect_equal(ll, rep(max(ll), 3), tolerance = 1e-5)
})

test_that("heritability(), permutation and bootstrap tests, permlmer() and pm_check() say it too", {
  skip_on_cran()
  d <- slope_data()
  m0 <- quiet(lme4::lmer(y ~ f + x1000 + z + (1 | id), d))
  m1 <- quiet(lme4::lmer(y ~ f + x1000 + z + (x1000 + z | id), d))
  skip_if(is.null(predictmeans:::pm_lmm_short(m1)))
  expect_length(short_text(quiet(permmodels(m1, nperm = 9, seed = 1, refit = FALSE))), 1)
  expect_length(short_text(quiet(bootmodels(m1, nsim = 3, seed = 1))), 1)
  # (heritability() needs a random intercept of its own)
  set.seed(40)
  h <- expand.grid(t = 1:8, id = factor(1:12))
  h$x <- rnorm(96)
  h$z <- rnorm(96)
  b <- rnorm(12)
  h$f <- factor(rep(1:2, length.out = 96))
  h$y <- b[h$id] * (1 + 0.7 * h$x) + rnorm(96)
  # (the same model with x in units of 1, at its optimum, is the reference: how far lmer() stops short in the large
  # units depends on the platform)
  ref <- quiet(lme4::lmer(y ~ f + (1 | id) + (0 + x | id), h))
  expect_null(predictmeans:::pm_lmm_short(ref))
  ref <- quiet(heritability(ref, "id"))
  h$x <- 1000 * h$x
  mh <- quiet(lme4::lmer(y ~ f + (1 | id) + (0 + x | id), h))
  h2 <- quiet(heritability(mh, "id"))
  best <- quiet(heritability(update(mh, start = predictmeans:::pm_lmm_short(mh)$start), "id"))
  expect_equal(best$estimate, ref$estimate, tolerance = 1e-4)
  expect_gt(abs(h2$estimate - ref$estimate), 0.01)
  expect_length(short_text(h2), 1)
  expect_length(short_text(best), 0)
  p <- quiet(permlmer(m0, m1, nperm = 3, seed = 1))
  expect_match(short_text(p), "update(m1, start = c(", fixed = TRUE)
  expect_match(paste(capture.output(print(p)), collapse = " "), "Perm-p.*stopped short of the REML optimum")
  # (different fixed effects: the ML refits are compared)
  m2 <- quiet(lme4::lmer(y ~ x1000 + z + (x1000 + z | id), d))
  p <- quiet(permlmer(m2, m1, nperm = 3, seed = 1))
  expect_true(all(grepl("REML = FALSE, start = c(", short_text(p), fixed = TRUE)))
  k <- quiet(pm_check(m1))
  expect_match(k$note[k$check == "Optimum"], "update(fit, start = c(", fixed = TRUE)
  expect_false("Optimum" %in% quiet(pm_check(m0))$check)
  expect_false(any(grepl("\n", k$result)))
})

test_that("a fit without residual variation has no finite optimum: nothing is suggested", {
  skip_on_cran()
  set.seed(4)
  d <- expand.grid(t = 1:5, id = factor(1:15))
  mu <- rnorm(15)[d$id] + rnorm(15)[d$id] * d$t
  d$y <- mu
  # (at given parameters: the likelihood rises without end, and on some platforms lmer() itself stops with an error; a
  # point the search passed on its way was suggested before 2026-12-25)
  for (k in c(1, 10, 100, 1e4, 1e6)) {
    m <- quiet(lme4::lmer(y ~ t + (t | id), d, start = c(k, 0, k), control = lme4::lmerControl(optimizer = NULL)))
    expect_null(predictmeans:::pm_lmm_short(m))
  }
  # (a small residual variance is an optimum like any other, also from far away)
  d$y <- mu + 1e-4 * rnorm(75)
  m <- quiet(lme4::lmer(y ~ t + (t | id), d))
  sh <- predictmeans:::pm_lmm_short(m)
  best <- if (is.null(sh)) as.numeric(logLik(m)) else sh$best
  # (nlme on the same data times 1e4, where the residual SD is 1: the log-likelihood moves by 73 log(1e4))
  d$y4 <- d$y * 1e4
  g <- nlme::lme(y4 ~ t, random = ~ t | id, data = d, control = nlme::lmeControl(opt = "optim"))
  expect_equal(best, as.numeric(logLik(g)) + 73 * log(1e4), tolerance = 1e-5)
  # from far away (within the 0.01 in the deviance that pm_lmm_short() leaves)
  d$y <- mu + 1e-3 * rnorm(75)
  d$y4 <- d$y * 1e3
  ref <- as.numeric(logLik(update(g))) + 73 * log(1e3)
  for (k in c(1, 100)) {
    m <- quiet(lme4::lmer(y ~ t + (t | id), d, start = c(k, 0, k), control = lme4::lmerControl(optimizer = NULL)))
    expect_lt(abs(predictmeans:::pm_lmm_short(m)$best - ref), 0.005)
  }
})

test_that("a slope on years or dates: the optimum of the centred covariate (Rule 1 review)", {
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(t = 1:8, id = factor(1:12))
  d$x <- 19700 + (d$t - 1) * 7 + sample(0:3, 96, TRUE)
  d$xc <- d$x - 19725
  d$z <- rnorm(96)
  d$y <- 20 + rnorm(12)[d$id] * 3 + rnorm(12)[d$id] * d$xc + rnorm(96)
  mc <- quiet(lme4::lmer(y ~ xc + (xc | id), d))
  expect_null(predictmeans:::pm_lmm_short(mc))
  m <- quiet(lme4::lmer(y ~ x + (x | id), d))
  sh <- predictmeans:::pm_lmm_short(m)
  best <- if (is.null(sh)) as.numeric(logLik(m)) else sh$best
  expect_equal(best, as.numeric(logLik(mc)), tolerance = 1e-5)
  s1 <- quiet(semireg(y ~ x + s(z, k = 4) + (x | id), data = d))$semer
  s2 <- quiet(semireg(y ~ xc + s(z, k = 4) + (xc | id), data = d))$semer
  expect_equal(as.numeric(logLik(s1)), as.numeric(logLik(s2)), tolerance = 1e-5)
  expect_equal(sqrt(vcov(s1)["x", "x"]), sqrt(vcov(s2)["xc", "xc"]), tolerance = 1e-3)
})

test_that("an optimiser given as a function is reported too; permlmer() names the models by argument", {
  skip_on_cran()
  set.seed(2)
  d <- expand.grid(t = 1:5, id = factor(1:15))
  d$x <- d$t * 1000
  d$y <- rnorm(15)[d$id] + rnorm(15)[d$id] * d$t + rnorm(75)
  # an optimiser that does nothing: the fit stays at the start
  stay <- function(fn, par, lower, upper, control) list(par = par, fval = fn(par), conv = 0, message = "", feval = 1)
  m <- quiet(lme4::lmer(y ~ x + (x | id), d, control = lme4::lmerControl(optimizer = stay, calc.derivs = FALSE)))
  sh <- predictmeans:::pm_lmm_short(m)
  expect_gt(sh$best, as.numeric(logLik(m)) + 0.1)
  small <- lme4::lmer(y ~ t + (1 | id), d)
  large <- quiet(lme4::lmer(y ~ t + (t | id), d))
  expect_error(permlmer(model1 = small, model0 = large, nperm = 9), "model large must be nested within the model small")
})
