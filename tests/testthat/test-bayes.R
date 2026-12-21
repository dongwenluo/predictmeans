## Bayesian fits (R/bayes.R; dev/review-bayes.md, D1-D3): means, pairs and contrasts from the posterior draws.
## References: emmeans' draws of the same fits (as.mcmc()), bayestestR (eti(), p_direction(), rope()), integrate()
## for the population means, and, as a check of sense, lm() for a flat-prior fit with many observations.
## brms fit: tests/testthat/_data/brms-cbpp.rds (dev/bayes/make-test-fits.R); rstanarm fits are made here (~1 s).

q <- function(e) suppressWarnings(suppressMessages(e))
# The saved brms fits are not in the CRAN tarball (size); the tests that use them skip when a file is absent
read_fit <- function(name) {
  path <- test_path("_data", name)
  skip_if_not(file.exists(path), paste("saved fit", name, "is not installed"))
  readRDS(path)
}
brms_fit <- function() {
  skip_if_not_installed("brms")
  read_fit("brms-cbpp.rds")
}
stan_fit <- function() {
  skip_if_not_installed("rstanarm")
  q(rstanarm::stan_glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), data = lme4::cbpp,
                         family = stats::binomial, chains = 2, iter = 1000, refresh = 0, seed = 1))
}

test_that("means and pairs are the summaries of emmeans' draws (brms and rstanarm)", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  skip_if_not_installed("coda")
  skip_if_not_installed("bayestestR")
  for (fit in list(brms_fit(), stan_fit())) {
    r <- q(predictmeans(fit, "period", adj = "none"))
    e <- q(emmeans::emmeans(fit, ~ period, data = lme4::cbpp))
    E <- as.matrix(coda::as.mcmc(e))
    expect_equal(r$means$estimate, unname(apply(E, 2, stats::median)), tolerance = 1e-12)
    expect_equal(r$means$posterior.sd, unname(apply(E, 2, stats::sd)), tolerance = 1e-10)
    expect_equal(r$means$conf.low, unname(apply(E, 2, stats::quantile, 0.025)), tolerance = 1e-12)
    expect_equal(r$means$conf.high, unname(apply(E, 2, stats::quantile, 0.975)), tolerance = 1e-12)
    expect_false(any(c("std.error", "df", "p.value") %in% c(names(r$means), names(r$pairs))))
    # pairs: level1 - level2 (1 - 2, 1 - 3, 2 - 3, ...), emmeans' pairs() gives 1 - 2, 1 - 3, 1 - 4, 2 - 3, ...
    P <- as.matrix(coda::as.mcmc(graphics::pairs(e)))
    o <- match(paste0("contrast period", r$pairs$level1, " - period", r$pairs$level2), colnames(P))
    expect_equal(r$pairs$estimate, unname(apply(P[, o], 2, stats::median)), tolerance = 1e-12)
    expect_equal(r$pairs$pd, vapply(o, function(j) as.numeric(bayestestR::p_direction(P[, j])), 0), tolerance = 1e-12)
    expect_equal(r$pairs$conf.low, vapply(o, function(j) bayestestR::eti(P[, j])$CI_low, 0), tolerance = 1e-12)
    expect_equal(r$pairs$odds.ratio, exp(r$pairs$estimate))
    expect_identical(r$settings$inference, "Bayesian")
    expect_identical(r$settings$df_method, "none (posterior draws)")
  }
})

test_that("back-transformation per draw; bias_adjust = the population mean of each draw (integrate())", {
  skip_on_cran()
  fit <- brms_fit()
  r0 <- q(predictmeans(fit, "period"))
  expect_equal(r0$means$response, stats::plogis(r0$means$estimate), tolerance = 1e-6)   # (median of plogis = plogis of median; even S)
  expect_match(r0$settings$back_transform$estimate, "typical cluster")
  r1 <- q(predictmeans(fit, "period", bias_adjust = TRUE))
  A <- as.matrix(fit)
  s <- A[, "sd_herd__Intercept"]
  eta <- A[, "b_Intercept"]
  pm <- vapply(seq_along(s), function(i) stats::integrate(function(u) stats::plogis(eta[i] + u) * stats::dnorm(u, 0, s[i]),
                                                          -Inf, Inf, rel.tol = 1e-12)$value, 0)
  expect_equal(r1$means$response[1], stats::median(pm), tolerance = 1e-8)
  expect_equal(r1$means$response.conf.high[1], unname(stats::quantile(pm, 0.975)), tolerance = 1e-8)
  expect_match(r1$settings$back_transform$estimate, "population mean")
  expect_warning(predictmeans(fit, "period", sigma = 1), "does not apply")
})

test_that("simultaneous bands hold jointly, ROPE equals bayestestR, letters only from bands", {
  skip_on_cran()
  skip_if_not_installed("bayestestR")
  fit <- brms_fit()
  r <- q(predictmeans(fit, "period", adj = "tukey", equivalence = 0.5))
  D <- attr(r, "draws")$pairs
  inside <- rowSums(sweep(D, 2, r$pairs$adj.conf.low, ">=") & sweep(D, 2, r$pairs$adj.conf.high, "<=")) == ncol(D)
  expect_gte(mean(inside), 0.95)
  expect_lt(mean(inside), 0.95 + 4 * ncol(D) / nrow(D))           # (the smallest band with that coverage)
  expect_true(all(r$pairs$adj.conf.low <= r$pairs$conf.low & r$pairs$adj.conf.high >= r$pairs$conf.high))
  rope <- vapply(seq_len(ncol(D)), function(j) as.numeric(bayestestR::rope(D[, j], range = c(-0.5, 0.5), ci = 1)$ROPE_Percentage), 0)
  expect_equal(r$pairs$p.rope, rope, tolerance = 1e-12)
  expect_true("group" %in% names(r$means))
  expect_false("group" %in% names(q(predictmeans(fit, "period", adj = "none"))$means))
  expect_identical(r$settings$adjust, "simultaneous (Besag et al. 1995)")
})

test_that("contrastmeans() of a Bayesian fit; joint tests and other functions refuse it", {
  skip_on_cran()
  fit <- brms_fit()
  L <- rbind(`1 vs rest` = c(1, -1/3, -1/3, -1/3), `2 vs 4` = c(0, 1, 0, -1))
  cm <- q(contrastmeans(fit, "period", ctrmatrix = L))
  M <- attr(q(predictmeans(fit, "period")), "draws")$means
  expect_equal(cm$contrasts$estimate, unname(apply(M %*% t(L), 2, stats::median)), tolerance = 1e-12)
  expect_equal(cm$contrasts$contrast, rownames(L))
  expect_true(all(c("d2", "p.contour") %in% names(q(contrastmeans(fit, "period", ctrmatrix = L, joint = TRUE))$joint)))
  for (f in list(function(m) permmodels(m, nperm = 5), function(m) CookD(m),
                 function(m) bootmodels(m, nsim = 5))) {
    expect_error(f(fit), "not available for Bayesian fits")
  }
  expect_error(q(predictmeans(fit, "period", permlist = list())), "do not apply to a Bayesian fit")
})

test_that("a flat-prior fit with many observations agrees with lm (check of sense)", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  set.seed(4)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), each = 200)))
  d$y <- c(1, 1.5, 3)[d$A] + stats::rnorm(600)
  fb <- q(rstanarm::stan_glm(y ~ A, data = d, prior = NULL, prior_intercept = NULL, prior_aux = NULL, chains = 2,
                             iter = 2000, refresh = 0, seed = 1))
  rb <- q(predictmeans(fb, "A"))
  rl <- q(predictmeans(lm(y ~ A, d), "A"))
  expect_equal(rb$means$estimate, rl$means$estimate, tolerance = 0.1 * max(rl$means$std.error) / max(abs(rl$means$estimate)))
  expect_equal(rb$means$posterior.sd, rl$means$std.error, tolerance = 0.1)
})

test_that("advice: few draws", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  fit <- q(rstanarm::stan_glm(weight ~ group, data = PlantGrowth, chains = 1, iter = 600, refresh = 0, seed = 1))
  expect_true("posterior_few_draws" %in% advice(q(predictmeans(fit, "group")))$id)
})

test_that("varcomp() and R2_model() from the draws (D4): brms VarCorr(), lmer as a check of sense", {
  skip_on_cran()
  fit <- brms_fit()
  v <- varcomp(fit)
  vc <- brms::VarCorr(fit)$herd$sd
  # (a quantile interpolates between two draws, so that of sd^2 and the square of that of sd differ slightly)
  expect_equal(v[["2.5 %"]], unname(vc[, "Q2.5"]^2), tolerance = 1e-6)
  expect_equal(v[["97.5 %"]], unname(vc[, "Q97.5"]^2), tolerance = 1e-6)
  expect_identical(rownames(v), "herd.(Intercept)")
  expect_error(varcomp(fit, test = TRUE), "do not apply to a Bayesian fit")
  r2 <- R2_model(fit)
  expect_s3_class(r2, "pm_bayes_r2")
  expect_true(all(r2$conf.low < r2$estimate & r2$estimate < r2$conf.high))
  # by hand for one draw
  A <- as.matrix(fit)
  X <- stats::model.matrix(~ period, lme4::cbpp)
  vf <- stats::var(drop(X %*% A[1, c("b_Intercept", "b_period2", "b_period3", "b_period4")]))
  vr <- A[1, "sd_herd__Intercept"]^2
  expect_equal(unname(attr(r2, "draws")[1, ]), c(vf, vf + vr) / (vf + vr + pi^2 / 3), tolerance = 1e-12)
  skip_if_not_installed("rstanarm")
  s <- q(rstanarm::stan_glmer(Reaction ~ Days + (1 | Subject), data = lme4::sleepstudy, chains = 2, iter = 1500,
                              refresh = 0, seed = 1))
  vb <- varcomp(s)
  vl <- varcomp(lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy), ci = FALSE)
  expect_identical(rownames(vb), rownames(vl))
  expect_equal(vb$vcov, vl$vcov, tolerance = 0.25)                  # (weak priors, 18 subjects)
  expect_equal(R2_model(s)$estimate, as.numeric(unclass(R2_model(lme4::lmer(Reaction ~ Days + (1 | Subject),
                                                                        lme4::sleepstudy), method = "nakagawa"))),
               tolerance = 0.05)
})

test_that("pm_check() and residplot() of a Bayesian fit: convergence of the draws, trace and density plots (D5)", {
  skip_on_cran()
  skip_if_not_installed("posterior")
  fit <- brms_fit()
  ch <- pm_check(fit)
  s <- posterior::summarise_draws(posterior::as_draws_array(as.array(fit)[, , c("b_Intercept", "b_period2", "b_period3",
                                                                                 "b_period4")]), "rhat", "ess_bulk")
  expect_match(ch$result[ch$check == "Convergence (Rhat)"], format(round(max(s$rhat), 3)), fixed = TRUE)
  expect_match(ch$result[ch$check == "Effective sample size"], paste("bulk", round(min(s$ess_bulk))), fixed = TRUE)
  expect_identical(attr(ch, "n"), nrow(lme4::cbpp))
  p <- residplot(fit, plot = FALSE)
  expect_length(p, 2)
  expect_identical(levels(p[[1]]$data$parameter), c("(Intercept)", "period2", "period3", "period4"))
  r <- q(predictmeans(fit, "period", adj = "none"))
  for (tp in c("means", "pairs", "draws")) expect_s3_class(ggplot2::autoplot(r, type = tp), "ggplot")
  expect_s3_class(ggplot2::autoplot(r, type = "draws", what = "pairs"), "ggplot")
})

## D6: brms Weibull fits of the lung data (dev/bayes/make-test-fits.R): ecog 0-2, censoring cens = status == 1
lung_bayes <- function() {
  l <- survival::lung
  l <- l[stats::complete.cases(l[, c("time", "status", "ph.ecog", "sex", "age", "inst")]) & l$ph.ecog < 3, ]
  data.frame(time = l$time, status = l$status, ecog = factor(l$ph.ecog), sex = factor(l$sex), age = l$age,
             inst = factor(l$inst))
}

test_that("Weibull (brms): time and hazard ratios per draw agree with survreg (flat priors, D6)", {
  skip_on_cran()
  skip_if_not_installed("brms")
  w0 <- read_fit("brms-weibull.rds")
  r <- q(predictmeans(w0, "ecog", adj = "none"))
  expect_match(r$settings$back_transform$estimate, "mean survival time")
  expect_true(all(c("time.ratio", "hazard.ratio") %in% names(r$pairs)))
  sr <- survival::survreg(survival::Surv(time, status) ~ ecog + sex + age, data = lung_bayes(), dist = "weibull")
  ps <- q(predictmeans(sr, "ecog", adj = "none"))$pairs
  expect_equal(r$pairs$estimate, ps$estimate, tolerance = 0.05)                 # log time ratios
  expect_equal(r$pairs$posterior.sd, ps$std.error, tolerance = 0.1)
  expect_equal(r$pairs$hazard.ratio, exp(-ps$estimate / sr$scale), tolerance = 0.05)
  # the hazard ratio of each draw: exp(-shape x difference)
  A <- as.matrix(w0)
  d1 <- -A[, "b_ecog1"]                                                         # level 0 - level 1
  expect_equal(r$pairs$hazard.ratio[1], stats::median(exp(-A[, "shape"] * d1)), tolerance = 1e-12)
})

test_that("survmeans() of brms Weibull fits: S(t) and medians per draw; marginal curves (integrate()) (D6)", {
  skip_on_cran()
  skip_if_not_installed("brms")
  w0 <- read_fit("brms-weibull.rds")
  sm <- q(survmeans(w0, "ecog", at = list(sex = "2"), times = c(0, 200, 400)))
  A <- as.matrix(w0)
  age <- mean(lung_bayes()$age)
  eta <- A[, "b_Intercept"] + A[, "b_sex2"] + A[, "b_age"] * age                # ecog 0, sex 2
  k <- A[, "shape"]
  lam <- exp(eta) / gamma(1 + 1 / k)
  expect_equal(sm$medians$median[1], stats::median(lam * log(2)^(1 / k)), tolerance = 1e-10)
  expect_equal(sm$curves$surv[sm$curves$ecog == "0" & sm$curves$time == 200],
               stats::median(exp(-(200 / lam)^k)), tolerance = 1e-10)
  # close to survreg's curve and median (flat priors)
  sr <- survival::survreg(survival::Surv(time, status) ~ ecog + sex + age, data = lung_bayes(), dist = "weibull")
  ss <- q(survmeans(sr, "ecog", at = list(sex = "2"), times = c(0, 200, 400)))
  expect_equal(sm$curves$surv, ss$curves$surv, tolerance = 0.03)
  expect_equal(sm$medians$median, ss$medians$median, tolerance = 0.05)
  expect_error(survmeans(sr, "ecog", marginal = TRUE), "for Bayesian fits")
  expect_error(survmeans(w0, "ecog", marginal = TRUE), "needs random effects")
  # with a random institution effect: the marginal curve of each draw is the integral over it
  w1 <- read_fit("brms-weibull-inst.rds")
  mg <- q(survmeans(w1, "ecog", at = list(sex = "2"), times = c(0, 300), marginal = TRUE))
  B <- as.matrix(w1)
  e1 <- B[, "b_Intercept"] + B[, "b_sex2"] + B[, "b_age"] * age
  k1 <- B[, "shape"]
  su <- B[, "sd_inst__Intercept"]
  # (on the standard normal scale: some draws have an SD near 0, whose narrow density integrate() misses on the raw one)
  Sm <- vapply(seq_along(e1), function(i) stats::integrate(function(z) exp(-(300 * gamma(1 + 1 / k1[i]) /
                                                                               exp(e1[i] + su[i] * z))^k1[i]) *
                                                              stats::dnorm(z), -12, 12, rel.tol = 1e-12)$value, 0)
  expect_equal(mg$curves$surv[mg$curves$ecog == "0" & mg$curves$time == 300], stats::median(Sm), tolerance = 1e-7)
  expect_true(mg$settings$marginal)
  cd <- q(survmeans(w1, "ecog", at = list(sex = "2"), times = c(0, 300)))
  expect_match(cd$settings$method, "typical cluster")
  expect_s3_class(ggplot2::autoplot(mg), "ggplot")
})

## Rule no. 1 review of the Bayesian block (2026-12-01): each finding's failing case
test_that("review: nested rstanarm effects, rows used, fit-time predvars, transformed responses (findings 1-3, 6)", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  set.seed(2)
  d <- data.frame(g1 = factor(rep(1:6, each = 20)), g2 = factor(rep(1:4, 30)), A = factor(rep(c("a", "b"), 60)),
                  x = stats::runif(120, 0, 10))
  u1 <- stats::rnorm(6)
  u2 <- stats::rnorm(24, 0, 1.2)
  d$cnt <- stats::rpois(120, exp(0.5 + 0.3 * (d$A == "b") + u1[d$g1] + u2[as.integer(interaction(d$g1, d$g2))]))
  f1 <- q(rstanarm::stan_glmer(cnt ~ A + (1 | g1/g2), data = d, family = stats::poisson, chains = 2, iter = 1000,
                               refresh = 0, seed = 1))
  vl <- varcomp(q(lme4::glmer(cnt ~ A + (1 | g1/g2), d, family = stats::poisson)), ci = FALSE)
  expect_identical(rownames(varcomp(f1)), rownames(vl))
  expect_equal(as.vector(pm_bayes_zvar(pm_bayes_wrap(f1), cbind("(Intercept)" = 1))),
               unname(rowSums(as.matrix(f1, regex_pars = "^Sigma"))))
  # rows with a missing response are not the fit's; scale() as the fit computed it (all rows, as lm)
  d$y <- 2 + (d$A == "b") + 0.3 * d$x + stats::rnorm(120)
  d$y[d$x > 7] <- NA
  fit_flat <- function(f) q(rstanarm::stan_glm(f, data = d, chains = 2, iter = 2000, refresh = 0, seed = 1,
                                                prior = NULL, prior_intercept = NULL))
  f2 <- fit_flat(y ~ A + x)
  expect_identical(nrow(pm_bayes_wrap(f2)$data), sum(!is.na(d$y)))
  for (f in list(y ~ A + x, y ~ A + scale(x), y ~ A + poly(x, 2))) {
    rb <- q(predictmeans(fit_flat(f), "A"))$means
    rl <- q(predictmeans(lm(f, d), "A"))$means
    expect_equal(rb$estimate, rl$estimate, tolerance = 0.05)
  }
  expect_s3_class(R2_model(fit_flat(y ~ A + log(x))), "pm_bayes_r2")
  # a log response: detected, back-transformed and labelled as the median of the original scale
  d$z <- exp(d$y / 3)
  f4 <- q(rstanarm::stan_glmer(log(z) ~ A + (1 | g1), data = d, chains = 2, iter = 1000, refresh = 0, seed = 1))
  expect_message(r4 <- predictmeans(f4, "A"), "The response is log\\(z\\)")
  expect_match(r4$settings$back_transform$estimate, "median of the response for one observation")
  expect_match(q(predictmeans(f4, "A", bias_adjust = TRUE))$settings$back_transform$estimate, "the mean")
})

test_that("review: refused families and structures, plot labels, ratios only on the exp scale (findings 4, 5, 9-11)", {
  skip_on_cran()
  fit <- brms_fit()
  zi <- fit
  zi$family <- zi$formula$family <- brms::zero_inflated_beta_binomial()
  expect_error(predictmeans(zi, "period"), "is not one of them")
  nl <- fit
  nl$formula <- brms::bf(incidence | trials(size) ~ a * exp(b), a + b ~ 1, nl = TRUE, family = stats::binomial())
  expect_error(predictmeans(nl, "period"), "non-linear")
  expect_error(permlmer(fit, fit), "not available for Bayesian fits")
  expect_error(df_term(fit, "period"), "not available for Bayesian fits")
  w0 <- read_fit("brms-weibull.rds")
  r <- q(predictmeans(w0, "ecog", adj = "none"))
  p <- ggplot2::autoplot(r, type = "pairs")
  expect_equal(sort(p$data$est), sort(r$pairs$time.ratio), tolerance = 1e-12)
  expect_match(p$labels$x, "time ratio")
  expect_match(ggplot2::autoplot(r, type = "draws", what = "pairs")$labels$x, "time ratio")
  ri <- q(predictmeans(w0, "ecog", adj = "none", trans = I))
  expect_false(any(c("time.ratio", "hazard.ratio") %in% names(ri$pairs)))
})

test_that("review: population means are fast and exact for wide random effects (finding 7)", {
  set.seed(3)
  M <- matrix(stats::rnorm(8000, -2, 1), 2000)
  el <- system.time(P <- pm_bayes_popmean(stats::plogis, M, rep(16, 2000)))[["elapsed"]]
  expect_lt(el, 10)
  ref <- vapply(1:5, function(i) stats::integrate(function(z) stats::plogis(M[i, 2] + 4 * z) * stats::dnorm(z), -12, 12,
                                                  rel.tol = 1e-12)$value, 0)
  expect_equal(P[1:5, 2], ref, tolerance = 1e-10)
})

test_that("review: R2 and survival curves carry the advice on the draws (finding 12)", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  fit <- q(rstanarm::stan_glm(weight ~ group, data = PlantGrowth, chains = 1, iter = 600, refresh = 0, seed = 1))
  expect_true("posterior_few_draws" %in% advice(R2_model(fit))$id)
})

test_that("covariatemeans() and pm_slopes() of a Bayesian fit equal emmeans' and emtrends' draws", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  skip_if_not_installed("emmeans")
  skip_if_not_installed("coda")
  set.seed(5)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), 40)), x = stats::runif(120, 0, 4), g = factor(rep(1:8, 15)))
  d$cnt <- stats::rpois(120, exp(0.2 + 0.3 * as.numeric(d$A) + (0.1 + 0.15 * (d$A == "c")) * d$x +
                                   stats::rnorm(8, 0, 0.3)[d$g]))
  f <- q(rstanarm::stan_glmer(cnt ~ A * x + (1 | g), data = d, family = stats::poisson, chains = 2, iter = 1000,
                              refresh = 0, seed = 1))
  cm <- q(covariatemeans(f, "A", covariate = "x", at = list(x = c(1, 3))))
  E <- as.matrix(coda::as.mcmc(emmeans::emmeans(f, ~ A | x, at = list(x = c(1, 3)), data = d)))
  expect_equal(sort(cm$means$estimate), sort(unname(apply(E, 2, stats::median))), tolerance = 1e-12)
  expect_equal(cm$means$response, exp(cm$means$estimate), tolerance = 1e-6)
  expect_identical(cm$settings$inference, "Bayesian")
  tc <- paste(format(pm_publish(cm), "markdown"), collapse = "\n")        # (posterior summaries, not normal limits)
  expect_match(tc, "Posterior SD", fixed = TRUE)
  expect_match(tc, "credible intervals of 1000 draws", fixed = TRUE)
  expect_false(grepl("normal reference|SE on the model scale", tc))
  # the difference of two curves: the draws of their difference; a simultaneous band holds jointly
  cd <- q(covariatemeans(f, "A", covariate = "x", contr = c("c", "a"), at = list(x = c(0, 2, 4)),
                         band = "simultaneous"))
  D <- attr(cd, "draws")
  inside <- rowSums(sweep(D, 2, cd$pairs$adj.conf.low, ">=") & sweep(D, 2, cd$pairs$adj.conf.high, "<=")) == ncol(D)
  expect_gte(mean(inside), 0.95)
  expect_s3_class(ggplot2::autoplot(q(covariatemeans(f, "A", covariate = "x"))), "ggplot")
  sl <- q(pm_slopes(f, "x", "A", adj = "tukey"))
  Tr <- as.matrix(coda::as.mcmc(emmeans::emtrends(f, ~ A, var = "x", data = d)))
  expect_equal(sl$slopes$estimate, unname(apply(Tr, 2, stats::median)), tolerance = 1e-8)
  expect_true(all(c("pd", "adj.conf.low") %in% names(sl$pairs)))
  # published (and knitted): posterior summaries on the link scale, not z tests
  tx <- paste(unlist(lapply(pm_knit_tables(sl), format, "markdown")), collapse = "\n")
  expect_match(tx, "| Posterior SD |", fixed = TRUE)
  expect_match(tx, "Slopes of log(mean of cnt) per unit of x", fixed = TRUE)
  expect_match(tx, "simultaneous credible band", fixed = TRUE)
  expect_false(grepl("z tests|Adjusted p", tx))
})

## E1: the joint posterior region through 0 (pm_joint(), contrastmeans(joint = TRUE))
test_that("pm_joint() of a Bayesian fit: the contour probability, by hand and near the F test with a flat prior", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  set.seed(4)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), each = 200)), B = factor(rep(c("x", "y"), 300)))
  d$y <- c(1, 1.15, 1.3)[d$A] + 0.2 * (d$B == "y") + stats::rnorm(600)
  fb <- q(rstanarm::stan_glm(y ~ A * B, data = d, prior = NULL, prior_intercept = NULL, prior_aux = NULL, chains = 4,
                             iter = 4000, refresh = 0, seed = 1))
  j <- q(pm_joint(fb, "A"))
  # by hand: the draws of the two contrasts a - c, b - c (pm_joint()'s basis: each level against the last)
  M <- attr(q(predictmeans(fb, "A")), "draws")$means
  D <- cbind(M[, 1] - M[, 3], M[, 2] - M[, 3])
  m <- colMeans(D)
  V <- stats::cov(D)
  Dc <- sweep(D, 2, m)
  d0 <- drop(m %*% solve(V, m))
  expect_equal(j$d2, d0, tolerance = 1e-10)
  expect_equal(j$p.contour, (sum(rowSums((Dc %*% solve(V)) * Dc) >= d0) + 1) / (nrow(Dc) + 1), tolerance = 1e-12)
  fq <- pm_joint(lm(y ~ A * B, d), "A")
  # (flat priors, normal model: near the F test's p-value, within 3 Monte Carlo SEs and 0.005 for the t scale)
  expect_lt(abs(j$p.contour - fq$p.value), 3 * sqrt(fq$p.value * (1 - fq$p.value) / nrow(M)) + 0.005)
  expect_equal(j$d2 / j$df1, fq$F.ratio, tolerance = 0.1)
  cm <- q(contrastmeans(fb, "A", ctrmatrix = rbind(c(1, 0, -1), c(0, 1, -1)), joint = TRUE))
  expect_equal(cm$joint$p.contour, j$p.contour, tolerance = 1e-12)
})

## E3: random slopes in bias_adjust, R2 (and survmeans(marginal = TRUE), same code: pm_bayes_zvar())
test_that("random slopes: the variance at each row is z' Sigma z for each draw (bias_adjust, R2)", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  set.seed(7)
  d <- data.frame(g = factor(rep(1:12, each = 15)), A = factor(rep(c("a", "b", "c"), 60)), x = stats::runif(180, 0, 2))
  u <- cbind(stats::rnorm(12, 0, 0.5), stats::rnorm(12, 0, 0.4))
  d$cnt <- stats::rpois(180, exp(0.3 + 0.2 * as.numeric(d$A) + 0.4 * d$x + u[d$g, 1] + u[d$g, 2] * d$x))
  f <- q(rstanarm::stan_glmer(cnt ~ A + x + (1 + x | g), data = d, family = stats::poisson, chains = 2, iter = 1000,
                              refresh = 0, seed = 1))
  r <- q(predictmeans(f, "A", bias_adjust = TRUE))
  A <- as.matrix(f)
  xb <- mean(d$x)
  s2 <- A[, "Sigma[g:(Intercept),(Intercept)]"] + 2 * xb * A[, "Sigma[g:x,(Intercept)]"] + xb^2 * A[, "Sigma[g:x,x]"]
  expect_equal(r$means$response[1], stats::median(exp(A[, "(Intercept)"] + A[, "x"] * xb + s2 / 2)), tolerance = 1e-8)
})

## E4: outside reference for Nakagawa's R2 of each draw: glmmTMB with every parameter held at the draw's values, and
## performance::r2_nakagawa() of it (another implementation of the same formula); random slopes and binomial
test_that("R2 of each draw equals performance::r2_nakagawa() of glmmTMB held at that draw", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  skip_if_not_installed("performance")
  skip_if_not_installed("glmmTMB")
  fl <- q(rstanarm::stan_glmer(Reaction ~ Days + (Days | Subject), data = lme4::sleepstudy, chains = 2, iter = 600,
                               refresh = 0, seed = 1))
  R <- attr(R2_model(fl), "draws")
  A <- as.matrix(fl)
  for (s in c(1, 300)) {
    sd1 <- sqrt(A[s, "Sigma[Subject:(Intercept),(Intercept)]"])
    sd2 <- sqrt(A[s, "Sigma[Subject:Days,Days]"])
    rho <- A[s, "Sigma[Subject:Days,(Intercept)]"] / (sd1 * sd2)
    m <- q(glmmTMB::glmmTMB(Reaction ~ Days + (Days | Subject), data = lme4::sleepstudy,
                            start = list(beta = unname(A[s, c("(Intercept)", "Days")]),
                                         theta = c(log(sd1), log(sd2), rho / sqrt(1 - rho^2)), betadisp = log(A[s, "sigma"])),
                            map = list(beta = factor(c(NA, NA)), theta = factor(rep(NA, 3)), betadisp = factor(NA))))
    p <- performance::r2_nakagawa(m)
    expect_equal(unname(R[s, ]), unname(c(p$R2_marginal, p$R2_conditional)), tolerance = 1e-8)
  }
  # binomial (logit) with a 0/1 response; for an aggregated binomial (cbind()) performance uses another
  # observation-level variance, where predictmeans uses the latent pi^2/3 of Nakagawa and Schielzeth (2013)
  set.seed(1)
  d <- data.frame(g = factor(rep(1:20, each = 20)), x = stats::rnorm(400))
  d$y <- stats::rbinom(400, 1, stats::plogis(-0.5 + 0.8 * d$x + stats::rnorm(20, 0, 0.8)[d$g]))
  fb <- q(rstanarm::stan_glmer(y ~ x + (1 | g), data = d, family = stats::binomial, chains = 2, iter = 600,
                               refresh = 0, seed = 1))
  Rb <- attr(R2_model(fb), "draws")
  B <- as.matrix(fb)
  s <- 10
  mb <- q(glmmTMB::glmmTMB(y ~ x + (1 | g), data = d, family = stats::binomial,
                           start = list(beta = unname(B[s, c("(Intercept)", "x")]),
                                        theta = log(sqrt(B[s, "Sigma[g:(Intercept),(Intercept)]"]))),
                           map = list(beta = factor(rep(NA, 2)), theta = factor(NA))))
  pb <- performance::r2_nakagawa(mb)
  expect_equal(unname(Rb[s, ]), unname(c(pb$R2_marginal, pb$R2_conditional)), tolerance = 1e-8)
})

## E2: more brms families; reference: brms' posterior_epred() (the family's mean, or class probabilities), coxph()
test_that("zero-inflated and hurdle Poisson: conditional and overall means; overall = posterior_epred()", {
  skip_on_cran()
  skip_if_not_installed("brms")
  nd <- data.frame(A = factor(c("a", "b", "c")))
  for (f in c("zero_inflated", "hurdle")) {
    z <- read_fit(paste0("brms-", f, ".rds"))
    r <- q(predictmeans(z, "A", adj = "none"))
    expect_match(r$settings$back_transform$estimate, "mean_type = \"overall\"")
    ro <- q(predictmeans(z, "A", adj = "none", mean_type = "overall"))
    E <- brms::posterior_epred(z, newdata = nd, re_formula = NA)
    expect_equal(ro$means$response, unname(apply(E, 2, stats::median)), tolerance = 1e-10)
    expect_equal(ro$pairs$ratio[1], stats::median(E[, 1] / E[, 2]), tolerance = 1e-6)          # (even S: exp(median log ratio))
  }
  # the overall mean over the groups (bias_adjust): (1 - zi) exp(eta + s^2 / 2) for a zero-inflated Poisson
  z <- read_fit("brms-zero_inflated.rds")
  A <- as.matrix(z)
  rb <- q(predictmeans(z, "A", mean_type = "overall", bias_adjust = TRUE))
  expect_equal(rb$means$response[1], stats::median((1 - A[, "zi"]) * exp(A[, "b_Intercept"] + A[, "sd_g__Intercept"]^2 / 2)),
               tolerance = 1e-8)
  expect_error(predictmeans(brms_fit(), "period", mean_type = "overall"), "zero-inflated and hurdle")
})

test_that("cumulative (ordinal): latent means, class probabilities and the mean class = posterior_epred()", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("ordinal")
  co <- read_fit("brms-cumulative.rds")
  r <- q(predictmeans(co, "temp:contact", adj = "none", mean_type = "prob"))
  data("wine", package = "ordinal", envir = environment())
  nd <- data.frame(temp = factor(c("cold", "warm", "cold", "warm"), levels = levels(wine$temp)),
                   contact = factor(c("no", "no", "yes", "yes"), levels = levels(wine$contact)))
  E <- brms::posterior_epred(co, newdata = nd, re_formula = NA)
  ref <- apply(E, c(2, 3), stats::median)
  key <- match(paste(r$probs$temp, r$probs$contact), paste(nd$temp, nd$contact))
  expect_equal(r$probs$estimate, ref[cbind(key, as.integer(r$probs$class))], tolerance = 1e-10)
  expect_true("odds.ratio" %in% names(r$pairs))
  rm <- q(predictmeans(co, "temp:contact", mean_type = "mean_class"))
  mc <- apply(E, 2, function(P) stats::median(P %*% seq_len(ncol(P))))
  expect_equal(rm$probs$estimate, unname(mc[match(paste(rm$probs$temp, rm$probs$contact), paste(nd$temp, nd$contact))]),
               tolerance = 1e-10)
})

test_that("class probabilities: a note when the posterior medians of a mean do not sum to 1", {
  skip_on_cran()
  skip_if_not_installed("brms")
  co <- read_fit("brms-cumulative.rds")
  r <- q(predictmeans(co, "temp:contact", mean_type = "prob"))
  s <- tapply(r$probs$estimate, paste(r$probs$temp, r$probs$contact), sum)
  a <- advice(r)
  expect_true("bayes_prob_medians" %in% a$id)
  expect_match(a$text[a$id == "bayes_prob_medians"], format(signif(min(s), 4)), fixed = TRUE)
  expect_false("bayes_prob_medians" %in% advice(q(predictmeans(co, "temp:contact", mean_type = "mean_class")))$id)
  # medians that sum to 1 within the printed digits: no note
  p <- structure(data.frame(A = rep(c("a", "b"), each = 3), class = rep(1:3, 2), estimate = c(.2, .3, .5, .1, .4, .5005)),
                 what = "prob")
  expect_null(pm_advice_bayes_prob_sum(p))
  p$estimate[6] <- .48
  expect_match(pm_advice_bayes_prob_sum(p)$text, "sum to 0.98 to 1")
})

test_that("cumulative with an empty cell: probabilities average the observed cells = posterior_epred()", {
  skip_on_cran()
  skip_if_not_installed("brms")
  # wine without warm:yes; the interaction coefficient is not identified (large Rhat) and unused by the means
  co <- read_fit("brms-cumulative-empty.rds")
  expect_warning(r <- predictmeans(co, "temp", mean_type = "prob"), "No data for temp:contact warm:yes")
  lv <- function(v, x) factor(x, levels = levels(co$data[[v]]))
  nd <- data.frame(temp = lv("temp", c("cold", "cold", "warm")), contact = lv("contact", c("no", "yes", "no")))
  E <- brms::posterior_epred(co, newdata = nd, re_formula = NA)
  P <- list(cold = (E[, 1, ] + E[, 2, ]) / 2, warm = E[, 3, ])                  # (warm: its one observed cell)
  ref <- t(sapply(P, function(p) apply(p, 2, stats::median)))
  expect_equal(r$probs$estimate, ref[cbind(as.character(r$probs$temp), as.integer(r$probs$class))], tolerance = 1e-10)
  m <- q(predictmeans(co, "temp", mean_type = "mean_class"))$probs
  expect_equal(m$estimate, unname(sapply(P, function(p) stats::median(p %*% 1:5)))[match(m$temp, names(P))],
               tolerance = 1e-10)
})

test_that("cox(): hazard ratios per draw, close to coxph(); no survival curves", {
  skip_on_cran()
  skip_if_not_installed("brms")
  cx <- read_fit("brms-cox.rds")
  r <- q(predictmeans(cx, "ecog", adj = "none"))
  A <- as.matrix(cx)
  expect_equal(r$pairs$hazard.ratio[1], stats::median(exp(-A[, "b_ecog1"])), tolerance = 1e-8)   # (even S: median)
  cp <- q(predictmeans(survival::coxph(survival::Surv(time, status) ~ ecog + sex + age, data = lung_bayes()), "ecog",
                       adj = "none"))$pairs
  expect_equal(r$pairs$hazard.ratio, cp$hazard.ratio, tolerance = 0.05)
  # E8: survival curves: S(t) = exp(-H0(t) exp(eta)), H0 the I-spline of brms' baseline basis times the draw's
  # weights (the construction reproduces brms' log_lik(): dev check); by hand for ecog 0, women of mean age, t = 200
  skip_if_not_installed("splines2")
  sm <- q(survmeans(cx, "ecog", at = list(sex = "2"), times = c(0, 200)))
  b <- cx$basis$dpars$mu$bhaz$basis_matrix
  I <- splines2::iSpline(200, knots = attr(b, "knots"), Boundary.knots = attr(b, "Boundary.knots"),
                         degree = attr(b, "degree"), intercept = attr(b, "intercept"))
  H0 <- drop(A[, grep("^sbhaz", colnames(A))] %*% t(unclass(I)[, , drop = FALSE]))
  eta <- A[, "b_Intercept"] + A[, "b_sex2"] + A[, "b_age"] * mean(cx$data$age)
  expect_equal(sm$curves$surv[sm$curves$ecog == "0" & sm$curves$time == 200], stats::median(exp(-H0 * exp(eta))),
               tolerance = 1e-10)
  fq <- q(survmeans(survival::coxph(survival::Surv(time, status) ~ ecog + sex + age, data = lung_bayes()), "ecog",
                    at = list(sex = "2"), times = c(0, 200)))
  expect_equal(sm$curves$surv, fq$curves$surv, tolerance = 0.03)
  expect_true(all(is.na(q(survmeans(cx, "ecog", times = 5000))$curves$surv[-(1:3)])))   # (beyond the spline)
})

## E6: the other brms ordinal families (sratio, cratio, acat): class probabilities = posterior_epred()
test_that("sratio, cratio and acat: class probabilities per draw equal posterior_epred()", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("ordinal")
  data("wine", package = "ordinal", envir = environment())
  nd <- data.frame(temp = factor(c("cold", "warm", "cold", "warm"), levels = levels(wine$temp)),
                   contact = factor(c("no", "no", "yes", "yes"), levels = levels(wine$contact)))
  for (f in c("sratio", "cratio", "acat")) {
    co <- read_fit(paste0("brms-", f, ".rds"))
    r <- q(predictmeans(co, "temp:contact", mean_type = "prob"))
    E <- brms::posterior_epred(co, newdata = nd, re_formula = NA)
    ref <- apply(E, c(2, 3), stats::median)
    key <- match(paste(r$probs$temp, r$probs$contact), paste(nd$temp, nd$contact))
    expect_equal(r$probs$estimate, ref[cbind(key, as.integer(r$probs$class))], tolerance = 1e-10, label = f)
    expect_match(r$settings$scale, f)
    expect_false("odds.ratio" %in% names(q(predictmeans(co, "temp", adj = "none"))$pairs))
    # over contact: each cell's probabilities averaged (the maintainer's decision of 2026-12-01)
    rt <- q(predictmeans(co, "temp", mean_type = "prob"))
    Et <- (E[, nd$temp == "cold" & nd$contact == "no", ] + E[, nd$temp == "cold" & nd$contact == "yes", ]) / 2
    expect_equal(rt$probs$estimate[rt$probs$temp == "cold"], unname(apply(Et, 2, stats::median)), tolerance = 1e-10,
                 label = f)
  }
})

## E7: zi / hu modelled by a factor of its own (B, not in the mean): the part's linear predictor averaged over B
test_that("overall means with zi / hu modelled by predictors: by hand from the draws", {
  skip_on_cran()
  skip_if_not_installed("brms")
  for (f in c("zero_inflated", "hurdle")) {
    z <- read_fit(paste0("brms-", f, "-modelled.rds"))
    ra <- q(predictmeans(z, "A", mean_type = "overall"))
    A <- as.matrix(z)
    pz <- if (f == "hurdle") "hu" else "zi"
    # (B: x and y equally, zi / hu averaged as a probability: the mean of the response over B)
    p <- (stats::plogis(A[, paste0("b_", pz, "_Intercept")]) +
            stats::plogis(A[, paste0("b_", pz, "_Intercept")] + A[, paste0("b_", pz, "_By")])) / 2
    mu <- exp(A[, "b_Intercept"])
    ov <- if (f == "hurdle") (1 - p) * mu / (-expm1(-mu)) else (1 - p) * mu
    expect_equal(ra$means$response[1], stats::median(ov), tolerance = 1e-10, label = f)
    nd <- expand.grid(A = levels(z$data$A), B = levels(factor(z$data$B)))
    E <- brms::posterior_epred(z, newdata = nd, re_formula = NA)
    expect_equal(ra$means$response, unname(apply((E[, nd$B == "x"] + E[, nd$B == "y"]) / 2, 2, stats::median)),
                 tolerance = 1e-10, label = f)
  }
})

## E5 (review of E1-E4): overall means with a non-default link, averaged over another factor, and with a zero-truncated
## negative binomial: posterior_epred() of each cell averaged over B, per draw
test_that("overall means = posterior_epred() averaged over the other factor (softplus link; hurdle negative binomial)", {
  skip_on_cran()
  skip_if_not_installed("brms")
  for (f in c("zip-softplus", "hurdle-nb")) {
    z <- read_fit(paste0("brms-", f, ".rds"))
    expect_lt(pm_bayes_diag(pm_bayes_wrap(z))$rhat, 1.01)          # (a reference needs converged draws)
    r <- q(predictmeans(z, "A", adj = "none", mean_type = "overall"))
    nd <- expand.grid(A = levels(z$data$A), B = levels(z$data$B))
    E <- brms::posterior_epred(z, newdata = nd, re_formula = NA)
    H <- (E[, nd$B == "x"] + E[, nd$B == "y"]) / 2
    expect_equal(r$means$response, unname(apply(H, 2, stats::median)), tolerance = 1e-10, label = f)
    ij <- match(c(r$pairs$level1[1], r$pairs$level2[1]), levels(z$data$A))
    expect_equal(r$pairs$ratio[1], stats::median(H[, ij[1]] / H[, ij[2]]), tolerance = 1e-6, label = f)   # (even S)
    expect_match(r$settings$pairs_scale, "log of the ratio of the overall means")
    expect_equal(r$pairs$estimate, log(r$pairs$ratio), tolerance = 1e-10)        # (pd, band, letters: on the log)
  }
  # a modelled shape of a hurdle negative binomial: no overall mean (the truncation needs one shape)
  m <- list(zih = list(type = "hu", dist = "negbinomial", aux = NULL))
  expect_error(pm_bayes_mean_type(m, "overall"), "needs one shape")
})

test_that("ordinal: latent means x'b - mean(thresholds); population-average class probabilities", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("ordinal")
  co <- read_fit("brms-cumulative.rds")
  r <- q(predictmeans(co, "temp:contact", mean_type = "prob", bias_adjust = TRUE))
  A <- as.matrix(co)
  thr <- rowMeans(A[, grep("^b_Intercept\\[", colnames(A))])
  # warm, yes: x'b = b_tempwarm + b_contactyes
  eta <- A[, "b_tempwarm"] + A[, "b_contactyes"]
  i <- which(r$means$temp == "warm" & r$means$contact == "yes")
  expect_equal(r$means$estimate[i], stats::median(eta - thr), tolerance = 1e-10)
  # the native clm latent mean (same centring), close for this data
  data("wine", package = "ordinal", envir = environment())
  cl <- q(predictmeans(ordinal::clmm(rating ~ temp + contact + (1 | judge), data = wine), "temp:contact"))
  expect_equal(r$means$estimate, cl$means$estimate, tolerance = 0.1)
  # population-average P(Y = 1) at warm, yes: E_u F(tau_1 - eta - u), u ~ N(0, sd^2), by a fine grid per draw
  sd <- A[, "sd_judge__Intercept"]
  z <- seq(-8, 8, by = 0.01)
  w <- stats::dnorm(z) * 0.01
  p1 <- vapply(seq_len(nrow(A)), function(k) sum(w * stats::plogis(A[k, "b_Intercept[1]"] - eta[k] - sd[k] * z)), 0)
  expect_equal(r$probs$estimate[r$probs$temp == "warm" & r$probs$contact == "yes" & r$probs$class == "1"],
               stats::median(p1), tolerance = 1e-7)
  expect_true(r$settings$bias_adjust)
  expect_null(r$means$response)                                  # (no inverse link of a latent mean)
})

test_that("brms ordinal models with a modelled disc stop", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("ordinal")
  data("wine", package = "ordinal", envir = environment())
  f <- q(brms::brm(brms::bf(rating ~ temp + contact, disc ~ temp), data = wine, family = brms::cumulative(),
                   empty = TRUE))                                # (no sampling: the check comes first)
  expect_error(pm_bayes_wrap(f), "disc = 1")
})

## E9: MCMCglmm through its draws (Sol); data stored in the fit or given
test_that("MCMCglmm: means = emmeans' draws; bias_adjust includes the units variance; data needed", {
  skip_on_cran()
  skip_if_not_installed("MCMCglmm")
  skip_if_not_installed("emmeans")
  skip_if_not_installed("coda")
  d <- lme4::cbpp
  set.seed(1)
  m <- MCMCglmm::MCMCglmm(incidence ~ period, random = ~ herd, family = "poisson", data = d, verbose = FALSE,
                          nitt = 13000, burnin = 3000, thin = 10)
  expect_error(predictmeans(m, "period"), "keeps no data")
  r <- q(predictmeans(m, "period", data = d, adj = "none"))
  E <- as.matrix(coda::as.mcmc(emmeans::emmeans(m, ~ period, data = d)))
  expect_equal(r$means$estimate, unname(apply(E, 2, stats::median)), tolerance = 1e-12)
  m$data <- d
  rb <- q(predictmeans(m, "period", bias_adjust = TRUE))
  V <- as.matrix(m$VCV)
  B <- as.matrix(m$Sol)
  expect_equal(rb$means$response[1], stats::median(exp(B[, 1] + (V[, "herd"] + V[, "units"]) / 2)), tolerance = 1e-8)
  expect_identical(rownames(predictmeans::varcomp(m)), "herd.(Intercept)")
  expect_match(pm_check(m)$result[1], "1 chains")
  expect_error(R2_model(m), "gaussian models")
})

## Review of E5-E9: zi with its own random effect, an empty cell (c:y)
test_that("overall means: zi random effects integrated with bias_adjust; pairs as ratios on the common cells", {
  skip_on_cran()
  skip_if_not_installed("brms")
  f <- read_fit("brms-zi-re.rds")
  A <- as.matrix(f)
  # population mean of A = a: (1 - E_v plogis(zi + v)) E_u exp(eta + u), averaged over B (x, y), per draw
  z <- seq(-8, 8, by = 0.01)
  w <- stats::dnorm(z) * 0.01
  pzi <- vapply(seq_len(nrow(A)), function(k) sum(w * stats::plogis(A[k, "b_zi_Intercept"] +
                                                                        A[k, "sd_g__zi_Intercept"] * z)), 0)
  mu <- exp(A[, "b_Intercept"] + A[, "sd_g__Intercept"]^2 / 2)
  mux <- exp(A[, "b_Intercept"] + A[, "b_By"] + A[, "sd_g__Intercept"]^2 / 2)
  rb <- q(predictmeans(f, "A", mean_type = "overall", bias_adjust = TRUE))
  expect_equal(rb$means$response[1], stats::median((1 - pzi) * (mu + mux) / 2), tolerance = 1e-7)
  expect_match(rb$settings$back_transform$estimate, "random effects of each draw \\(mu and zi\\)")
  # pairs: log ratios of the overall means; a vs c on the cell they share (B = x), random effects at zero
  r <- q(predictmeans(f, "A", mean_type = "overall", adj = "bonferroni"))
  ha <- (1 - stats::plogis(A[, "b_zi_Intercept"])) * exp(A[, "b_Intercept"])
  hc <- (1 - stats::plogis(A[, "b_zi_Intercept"] + A[, "b_zi_Ac"])) * exp(A[, "b_Intercept"] + A[, "b_Ac"])
  k <- which(r$pairs$level1 == "a" & r$pairs$level2 == "c")
  expect_false(is.na(r$pairs$over[k]))
  expect_equal(r$pairs$ratio[k], stats::median(ha / hc), tolerance = 1e-6)        # (even S: exp(median log))
  D <- attr(r, "draws")$pairs[, k]
  expect_equal(r$pairs$pd[k], max(mean(D > 0), mean(D < 0)), tolerance = 1e-12)
  expect_match(r$settings$back_transform$estimate, "random effects at zero")
})

test_that("cox(): the baseline construction reproduces brms' log_lik() of the censored rows", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("splines2")
  cx <- read_fit("brms-cox.rds")
  w <- pm_bayes_wrap(cx)
  cb <- pm_bayes_cox_base(w)
  d <- cx$data
  X <- stats::model.matrix(~ ecog + sex + age, d)[, colnames(w$draws), drop = FALSE]
  eta <- cb$int + w$draws %*% t(X)                                  # S x n, the full linear predictor
  H0 <- cb$sb %*% t(cb$I(d$time))                                   # S x n
  cens <- d$cens == 1
  expect_equal(unname(brms::log_lik(cx)[, cens]), unname((-H0 * exp(eta))[, cens]), tolerance = 1e-10)
})

test_that("MCMCglmm: two-class categorical fits (stored as multinomial); means at units = 0 say so", {
  skip_on_cran()
  skip_if_not_installed("MCMCglmm")
  skip_if_not_installed("emmeans")
  d <- lme4::cbpp
  d$y <- factor(ifelse(d$incidence > 1, "yes", "no"))
  set.seed(1)
  m <- q(MCMCglmm::MCMCglmm(y ~ period, family = "categorical", data = d, verbose = FALSE, nitt = 6000,
                            prior = list(R = list(V = 1, fix = 1))))
  r <- q(predictmeans(m, "period", data = d))
  E <- as.matrix(emmeans::as.mcmc.emmGrid(emmeans::emmeans(m, ~ period, data = d)))
  expect_equal(r$means$estimate, unname(apply(E, 2, stats::median)), tolerance = 1e-10)
  expect_match(r$settings$back_transform$estimate, "'units' at zero: not the mean")
  expect_equal(pm_draws(m), as.matrix(m$Sol)[, 1:4])
})

## E4: SAS reference (dev/sas/survival-bayes.sas, run by the maintainer on 2026-12-01; results PDF
## dev/sas/survival-bayes-results-2026-12-01.pdf): posterior medians of SAS's own Bayesian fits of the same data against
## predictmeans on the brms fits. Different samplers and priors (SAS uniform coefficients, gamma / inverse gamma scale,
## uniform institution SD; brms flat coefficients, Student t intercept, shape and SD), so agreement within Monte Carlo
## error and the priors' effect: 0.02 on the log scale for LIFEREG, 3% for PHREG hazard ratios (brms' cox() uses a
## spline baseline hazard, PHREG the partial likelihood), 5% for PROC MCMC (its intercept had an ESS of 14).
test_that("Bayesian survival quantities agree with SAS LIFEREG, PHREG and MCMC (BAYES)", {
  skip_on_cran()
  skip_if_not_installed("brms")
  sas <- read.csv(test_path("_data", "sas", "survival-bayes-results.csv"), stringsAsFactors = FALSE)
  v <- function(run, what, stat = "median") {
    vapply(what, function(w) sas$value[sas$run == run & sas$quantity == w & sas$statistic == stat], 0, USE.NAMES = FALSE)
  }
  # LIFEREG Weibull: SAS's ecog0, ecog1 are the log time ratios of 0 and 1 against 2
  w0 <- read_fit("brms-weibull.rds")
  p <- q(predictmeans(w0, "ecog", adj = "none"))$pairs
  k02 <- which(p$level1 == "0" & p$level2 == "2")
  k12 <- which(p$level1 == "1" & p$level2 == "2")
  expect_lt(abs(p$estimate[k02] - v("lifereg", "ecog0")), 0.02)
  expect_lt(abs(p$estimate[k12] - v("lifereg", "ecog1")), 0.02)
  expect_lt(abs(p$conf.low[k02] - v("lifereg", "ecog0", "low")), 0.03)
  expect_lt(abs(p$conf.high[k02] - v("lifereg", "ecog0", "high")), 0.03)
  # PHREG Cox: hazard ratios of ecog
  cx <- read_fit("brms-cox.rds")
  h <- q(predictmeans(cx, "ecog", adj = "none"))$pairs
  hr <- function(a, b) h$hazard.ratio[h$level1 == a & h$level2 == b]
  expect_equal(c(hr("0", "1"), hr("0", "2"), hr("1", "2")),
               c(v("phreg", "hr_0_vs_1"), v("phreg", "hr_0_vs_2"), v("phreg", "hr_1_vs_2")), tolerance = 0.03)
  # PROC MCMC Weibull with a normal institution effect: time ratios (1 vs 0, 2 vs 0), S(t) of women of mean age at
  # ecog 0, 1, 2 for a typical institution (t = 200, 400) and averaged over institutions (t = 200), median survival
  wi <- read_fit("brms-weibull-inst.rds")
  pi <- q(predictmeans(wi, "ecog", adj = "none"))$pairs
  tr <- function(a, b) 1 / pi$time.ratio[pi$level1 == b & pi$level2 == a]        # (time ratio of a against b)
  expect_equal(c(tr("1", "0"), tr("2", "0")), c(v("mcmc", "tr1"), v("mcmc", "tr2")), tolerance = 0.05)
  s <- q(survmeans(wi, "ecog", at = list(sex = "2"), times = c(200, 400)))
  expect_equal(s$curves$surv[s$curves$time == 200], v("mcmc", paste0("s200_", 0:2)), tolerance = 0.05)
  expect_equal(s$curves$surv[s$curves$time == 400], v("mcmc", paste0("s400_", 0:2)), tolerance = 0.05)
  expect_equal(s$medians$median, v("mcmc", paste0("med_", 0:2)), tolerance = 0.05)
  sm <- q(survmeans(wi, "ecog", at = list(sex = "2"), times = 200, marginal = TRUE))
  expect_equal(sm$curves$surv, v("mcmc", paste0("m200_", 0:2)), tolerance = 0.05)
})

test_that("SAS same draws: predictmeans' survival formulas on SAS's draws reproduce SAS's own summaries", {
  skip_on_cran()
  # dev/sas/survival-bayes.sas, run by the maintainer 2026-12-02: PROC MCMC Weibull with a random institution effect
  # (draws b0..b4, sigma, sd_inst) and its DATA-step summaries (PROC UNIVARIATE, PCTLDEF=5 = quantile type 2);
  # PROC PHREG BAYES draws. SAS: log T = b0 + x'b + sigma W; brms (predictmeans): log mean time
  # E = b0 + lgamma(1 + sigma) + x'b, shape k = 1 / sigma.
  mc <- utils::read.csv(test_path("_data", "sas", "bayes-mcmc-draws.csv.gz"))
  ph <- utils::read.csv(test_path("_data", "sas", "bayes-phreg-draws.csv.gz"))
  sm <- utils::read.csv(test_path("_data", "sas", "bayes-mcmc-summaries.csv"))
  q2 <- function(x) stats::quantile(x, c(0.025, 0.5, 0.975), type = 2, names = FALSE)
  lung <- survival::lung
  ab <- mean(lung$age[!is.na(lung$ph.ecog) & lung$ph.ecog < 3])
  k <- 1 / mc$sigma
  E <- sapply(0:2, function(j) mc$b0 + lgamma(1 + mc$sigma) + mc$b1 * (j == 1) + mc$b2 * (j == 2) + mc$b3 +
                mc$b4 * ab)
  pm <- list(tr1 = exp(E[, 2] - E[, 1]), tr2 = exp(E[, 3] - E[, 1]), sd_inst = mc$sd_inst)
  for (j in 0:2) {
    pm[[paste0("s200_", j)]] <- pm_bayes_surv_s("weibull", log(200), E[, j + 1], k)
    pm[[paste0("s400_", j)]] <- pm_bayes_surv_s("weibull", log(400), E[, j + 1], k)
    pm[[paste0("med_", j)]] <- exp(E[, j + 1]) / gamma(1 + 1 / k) * log(2)^(1 / k)
    h <- structure(function(x, idx) pm_bayes_surv_s("weibull", log(200), x, k[idx]), cells = TRUE)
    pm[[paste0("m200_", j)]] <- as.numeric(pm_bayes_popmean(h, matrix(E[, j + 1]), mc$sd_inst^2))
  }
  # hazard ratios exp(-k d) per draw, as pm_bayes_hr()
  pm$hr1 <- exp(-k * (E[, 2] - E[, 1]))
  pm$hr2 <- exp(-k * (E[, 3] - E[, 1]))
  res <- t(vapply(sm$quantity, function(q) q2(pm[[q]]), numeric(3)))
  # SAS's CSV keeps 10 significant digits; the draws 4-6 (rounded by OUTPOST): 1e-3 relative (sd_inst, read as is: 3e-3)
  expect_equal(unname(res), unname(as.matrix(sm[, c("p_2_5", "p_50", "p_97_5")])), tolerance = 3e-3)
  # PHREG hazard ratios (HAZARDRATIO statement, printed to 4 decimals): 0 vs 1, 0 vs 2, 1 vs 2
  ref <- utils::read.csv(test_path("_data", "sas", "survival-bayes-results.csv"))
  ref <- ref[ref$run == "phreg", ]
  d <- list(hr_0_vs_1 = exp(-ph$ecog1), hr_0_vs_2 = exp(-ph$ecog2), hr_1_vs_2 = exp(ph$ecog1 - ph$ecog2))
  got <- vapply(seq_len(nrow(ref)), function(i) {
    q2(d[[ref$quantity[i]]])[match(ref$statistic[i], c("low", "median", "high"))]
  }, 0)
  expect_equal(got, ref$value, tolerance = 1e-3)
})

test_that("brms categorical(): class probabilities = posterior_epred() averaged over the cells; pairs within class", {
  skip_on_cran()
  skip_if_not_installed("brms")
  # MASS::housing, Sat unordered (dev/bayes/make-test-fits.R, block F1)
  ca <- read_fit("brms-categorical.rds")
  r <- predictmeans(ca, "Infl", adj = "none")
  nd <- expand.grid(Infl = levels(ca$data$Infl), Cont = levels(ca$data$Cont))
  E <- brms::posterior_epred(ca, newdata = nd)                         # S x rows x classes
  P <- sapply(levels(ca$data$Infl), function(l) apply(E[, nd$Infl == l, , drop = FALSE], c(1, 3), mean),
              simplify = "array")                                       # S x classes x Infl
  expect_equal(r$means$response, as.vector(apply(P, c(3, 2), stats::median)), tolerance = 1e-10)
  expect_equal(levels(r$means$Sat), c("Low", "Medium", "High"))
  # pairs within a class: log odds ratios of the class
  lo <- stats::qlogis(P[, "Low", "Low"]) - stats::qlogis(P[, "Low", "Medium"])
  expect_equal(r$pairs$estimate[1], stats::median(lo), tolerance = 1e-10)
  expect_true(all(c("by", "odds.ratio") %in% names(r$pairs)))
  # prob_diff and link
  d <- predictmeans(ca, "Infl", mean_type = "prob_diff", adj = "none")
  expect_equal(d$means$estimate, r$means$response, tolerance = 1e-12)
  expect_equal(d$pairs$estimate[1], stats::median(P[, "Low", "Low"] - P[, "Low", "Medium"]), tolerance = 1e-10)
  l <- predictmeans(ca, "Infl", mean_type = "link")
  A <- as.matrix(ca, variable = c("b_muMedium_Intercept", "b_muMedium_ContHigh"))
  expect_equal(l$means$estimate[1], stats::median(A[, 1] + A[, 2] / 2), tolerance = 1e-10)
  # flat priors: close to nnet::multinom of the same model (Monte Carlo error)
  skip_if_not_installed("nnet")
  data(housing, package = "MASS", envir = environment())
  hs <- transform(housing, Sat = factor(Sat, ordered = FALSE))
  m <- nnet::multinom(Sat ~ Infl + Cont, weights = Freq, data = hs, trace = FALSE)
  expect_equal(r$means$response, predictmeans(m, "Infl")$means$response, tolerance = 0.01)
  expect_error(predictmeans(ca, "Infl", mean_type = "mean_class"), "does not apply to a brms categorical")
})

test_that("MCMCglmm us() and idh() random structures: varcomp() and the variance at a row z' Sigma z", {
  skip_on_cran()
  skip_if_not_installed("MCMCglmm")
  d <- lme4::sleepstudy
  pr <- list(G = list(G1 = list(V = diag(2), nu = 2)), R = list(V = 1, nu = 0.002))
  set.seed(4411)
  fit <- function(r) {
    m <- q(MCMCglmm::MCMCglmm(Reaction ~ Days, random = r, data = d, prior = pr, verbose = FALSE, nitt = 6000,
                              burnin = 1000, thin = 5))
    m$data <- d
    m
  }
  mu <- fit(~ us(1 + Days):Subject)
  mi <- fit(~ idh(1 + Days):Subject)
  V <- mu$VCV
  vu <- predictmeans::varcomp(mu)
  expect_equal(rownames(vu), c("Subject.(Intercept)", "Subject.Days.(Intercept)", "Subject.Days", "residual"))
  expect_equal(vu[1:3, "vcov"], c(stats::median(V[, "(Intercept):(Intercept).Subject"]),
                                  stats::median(V[, "(Intercept):Days.Subject"]),
                                  stats::median(V[, "Days:Days.Subject"])), tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(rownames(predictmeans::varcomp(mi)), c("Subject.(Intercept)", "Subject.Days", "residual"))
  K <- cbind("(Intercept)" = 1, Days = c(0, 4.5, 9))
  zv <- pm_bayes_zvar(pm_bayes_wrap(mu), K)
  hand <- sapply(K[, 2], function(x) V[, "(Intercept):(Intercept).Subject"] + 2 * x * V[, "(Intercept):Days.Subject"] +
                   x^2 * V[, "Days:Days.Subject"])
  expect_equal(zv, unname(hand), tolerance = 1e-12, ignore_attr = TRUE)
  expect_s3_class(R2_model(mu), "pm_bayes_r2")
  # outside reference: lme4 of the same model (weak priors; a posterior median of a variance is skewed: 35%)
  lv <- as.data.frame(lme4::VarCorr(lme4::lmer(Reaction ~ Days + (Days | Subject), d)))
  expect_equal(vu["Subject.Days", "vcov"], lv$vcov[2], tolerance = 0.35)
  expect_error(predictmeans::varcomp(fit(~ corg(1 + Days):Subject)), "this fit uses corg()", fixed = TRUE)
})

test_that("MCMCglmm ordinal: class probabilities on the latent sd sqrt(1 + units) (= predict.MCMCglmm's formula)", {
  skip_on_cran()
  skip_if_not_installed("MCMCglmm")
  data(wine, package = "ordinal", envir = environment())
  pr <- list(R = list(V = 1, fix = 1), G = list(G1 = list(V = 1, nu = 0.002)))
  set.seed(4411)
  m <- q(MCMCglmm::MCMCglmm(rating ~ temp * contact, random = ~ judge, family = "ordinal", data = wine, prior = pr,
                            verbose = FALSE, nitt = 8000, burnin = 2000, thin = 6))
  m$data <- wine
  r <- q(predictmeans(m, "temp:contact", mean_type = "prob"))
  rp <- q(predictmeans(m, "temp:contact", mean_type = "mean_class", bias_adjust = TRUE))
  i <- match(paste(r$means$temp, r$means$contact), paste(wine$temp, wine$contact))
  X <- stats::model.matrix(~ temp * contact, wine)[i, ]
  eta <- m$Sol[, 1:4] %*% t(X)
  cp <- cbind(-Inf, 0, m$CP, Inf)
  pcl <- function(s) lapply(1:5, function(k) stats::pnorm(cp[, k + 1] - eta, sd = s) - stats::pnorm(cp[, k] - eta, sd = s))
  Pt <- pcl(sqrt(1 + m$VCV[, "units"]))                                 # (a typical judge)
  ref <- unlist(lapply(seq_len(4), function(j) vapply(Pt, function(p) stats::median(p[, j]), 0)))
  expect_equal(r$probs$estimate, ref, tolerance = 1e-10)
  Pp <- pcl(sqrt(1 + rowSums(m$VCV)))                                   # (averaged over judges: predict(marginal = ))
  E <- Reduce(`+`, Map(`*`, Pp, 1:5))
  expect_equal(rp$probs$estimate, apply(E, 2, stats::median), tolerance = 1e-6, ignore_attr = TRUE)
  expect_match(r$settings$scale, "sqrt(1 + units)", fixed = TRUE)
  # outside references: predict.MCMCglmm(type = "response", marginal = ~ judge) (the mean class scored 0, ..., K - 1,
  # averaged over judges) and the latent difference on the probit scale against ordinal::clm(link = "probit")
  mp <- q(MCMCglmm::MCMCglmm(rating ~ temp * contact, random = ~ judge, family = "ordinal", data = wine, prior = pr,
                             verbose = FALSE, nitt = 8000, burnin = 2000, thin = 6, pr = TRUE))
  pe <- stats::predict(mp, type = "response", marginal = ~ judge)
  cp <- cbind(-Inf, 0, mp$CP, Inf)
  eta <- mp$Sol[, 1:4] %*% t(X)
  s <- sqrt(1 + rowSums(mp$VCV))
  Em <- Reduce(`+`, lapply(1:5, function(k) {
    (k - 1) * (stats::pnorm(cp[, k + 1] - eta, sd = s) - stats::pnorm(cp[, k] - eta, sd = s))
  }))
  expect_equal(unname(colMeans(Em)), unname(pe[i, 1]), tolerance = 1e-10)
  set.seed(4411)
  m0 <- q(MCMCglmm::MCMCglmm(rating ~ temp + contact, family = "ordinal", data = wine,
                             prior = list(R = list(V = 1, fix = 1)), verbose = FALSE, nitt = 13000, burnin = 3000,
                             thin = 10))
  m0$data <- wine
  d0 <- q(predictmeans(m0, "temp", adj = "none"))$pairs$estimate
  dc <- stats::coef(ordinal::clm(rating ~ temp + contact, data = wine, link = "probit"))[["tempwarm"]]
  expect_equal(abs(d0), dc, tolerance = 0.1)
  # 'units' not fixed: the latent scale is not identified
  mu0 <- q(MCMCglmm::MCMCglmm(rating ~ temp, family = "ordinal", data = wine, verbose = FALSE, nitt = 1500,
                              burnin = 500))
  mu0$data <- wine
  expect_error(q(predictmeans(mu0, "temp")), "not fixed")
})

test_that("brms categorical(): front ends other than predictmeans() stop (one probability per class)", {
  skip_on_cran()
  skip_if_not_installed("brms")
  ca <- read_fit("brms-categorical.rds")
  expect_error(contrastmeans(ca, "Infl", ctrmatrix = rbind(c(1, -1, 0))), "not available for brms categorical")
  expect_error(pm_joint(ca, "Infl"), "not available for brms categorical")
})

test_that("brms categorical() with random effects: typical cluster = posterior_epred(re_formula = NA); bias_adjust", {
  skip_on_cran()
  skip_if_not_installed("brms")
  # simulated, 3 classes, (1 | g) on each class predictor (dev/bayes/make-test-fits.R, block F1 follow-up)
  cr <- read_fit("brms-categorical-re.rds")
  nd <- expand.grid(A = levels(cr$data$A), B = levels(cr$data$B))
  avg <- function(E, A) sapply(levels(nd$A), function(l) apply(E[, A == l, , drop = FALSE], c(1, 3), mean),
                               simplify = "array")
  r0 <- predictmeans(cr, "A")
  E0 <- brms::posterior_epred(cr, newdata = nd, re_formula = NA)
  expect_equal(r0$means$response, as.vector(apply(avg(E0, nd$A), c(3, 2), stats::median)), tolerance = 1e-10)
  expect_match(r0$settings$scale, "random effects at zero")
  # population of clusters: per draw, the quadrature against the mean over a fixed draw of 0 random effects done by
  # hand for one draw and cell (integrate() over the two independent random intercepts)
  r1 <- predictmeans(cr, "A", bias_adjust = TRUE)
  expect_match(r1$settings$scale, "random effects of each draw")
  w <- pm_bayes_wrap(cr)
  sdv <- as.matrix(cr, variable = c("sd_g__muc2_Intercept", "sd_g__muc3_Intercept"))
  X <- cbind(1, 0, 0, 0)                                             # (a1, b1)
  e2 <- drop(w$cat$draws[[1]][1, ] %*% X[1, ])
  e3 <- drop(w$cat$draws[[2]][1, ] %*% X[1, ])
  f1 <- function(u2) vapply(u2, function(a) stats::integrate(function(u3) {
    1 / (1 + exp(e2 + a) + exp(e3 + u3)) * stats::dnorm(u3, 0, sdv[1, 2])
  }, -Inf, Inf, rel.tol = 1e-10)$value, 0) * stats::dnorm(u2, 0, sdv[1, 1])
  p1 <- stats::integrate(f1, -Inf, Inf, rel.tol = 1e-10)$value
  Xg <- matrix(c(1, 0, 0, 0), 1, dimnames = list(NULL, colnames(w$cat$draws[[1]])))
  pp <- pm_bayes_cat_popprob(w, lapply(w$cat$draws, function(d) d[1, , drop = FALSE] %*% t(Xg)), Xg, rows = 1)
  expect_equal(pp[[1]][1, 1], p1, tolerance = 1e-8)
  # flat-ish priors: close to brms' simulation of new groups (Monte Carlo error of 400 groups)
  set.seed(1)
  G <- 400
  ndg <- nd[rep(seq_len(nrow(nd)), G), ]
  ndg$g <- factor(rep(paste0("new", 1:G), each = nrow(nd)))
  E1 <- brms::posterior_epred(cr, newdata = ndg, allow_new_levels = TRUE, sample_new_levels = "gaussian")
  expect_equal(r1$means$response, as.vector(apply(avg(E1, ndg$A), c(3, 2), stats::median)), tolerance = 0.01)
  expect_error(predictmeans(cr, "A", mean_type = "link", bias_adjust = TRUE), "applies to the class probabilities")
})

test_that("brms mixture(): overall mean = posterior_epred(); component means only for ordered components", {
  skip_on_cran()
  skip_if_not_installed("brms")
  # two gaussian components, y ~ A in both (dev/bayes/make-test-fits.R, block F5); simulated means 1 + (0, .5, -.5)
  # and 6 + (0, 1.5, 3), proportions .65 / .35
  mx <- read_fit("brms-mixture.rds")
  r <- predictmeans(mx, "A", adj = "none")
  E <- brms::posterior_epred(mx, newdata = data.frame(A = levels(mx$data$A)))
  expect_equal(r$means$estimate, apply(E, 2, stats::median), tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(r$pairs$estimate[1], stats::median(E[, 1] - E[, 2]), tolerance = 1e-10)
  expect_match(r$settings$scale, "overall mean of the mixture")
  rc <- predictmeans(mx, "A", mean_type = "conditional")
  A <- as.matrix(mx, variable = c("b_mu1_Intercept", "b_mu2_Intercept"))
  expect_equal(rc$means$estimate[c(1, 4)], apply(A, 2, stats::median), tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(rc$means$estimate, c(1, 1.5, 0.5, 6, 7.5, 9), tolerance = 0.1)        # (the simulated truth)
  # every cell of each component against posterior_epred(dpar = "mu1" / "mu2")
  nd <- data.frame(A = levels(mx$data$A))
  Em <- cbind(brms::posterior_epred(mx, newdata = nd, dpar = "mu1"), brms::posterior_epred(mx, newdata = nd, dpar = "mu2"))
  expect_equal(rc$means$estimate, apply(Em, 2, stats::median), tolerance = 1e-10, ignore_attr = TRUE)
  # with a random intercept in both components: a typical cluster = posterior_epred(re_formula = NA)
  mr <- read_fit("brms-mixture-re.rds")
  rr <- predictmeans(mr, "A")
  Er <- brms::posterior_epred(mr, newdata = nd, re_formula = NA)
  expect_equal(rr$means$estimate, apply(Er, 2, stats::median), tolerance = 1e-10, ignore_attr = TRUE)
  expect_match(rr$settings$scale, "random effects at zero")
  # other functions stop clearly
  for (fn in list(function() R2_model(mx), function() predictmeans::varcomp(mx), function() pm_check(mx),
                  function() residplot(mx))) {
    expect_error(fn(), "not available for brms mixture")
  }
  # unordered components: the component means are not identified
  w <- pm_bayes_wrap(mx)
  w$cat$mixture$ordered <- FALSE
  expect_error(pm_bayes_mix_means(list(model = w, mean_type = "conditional", mean_type_default = FALSE), list()),
               "not ordered")
  expect_error(contrastmeans(mx, "A", ctrmatrix = rbind(c(1, -1, 0))), "not available for brms mixture")
})

## Outside review F02 (2026-12-10): average = "response" is refused, not ignored, for the link-scale means of draws
test_that("average = \"response\" stops for Bayesian means averaged on the link scale", {
  skip_on_cran()
  fit <- brms_fit()
  expect_error(q(predictmeans(fit, "period", average = "response")), "not yet available for Bayesian fits")
})

test_that("Bayesian curves record the covariates held fixed (settings$covariates)", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  set.seed(5)
  d <- data.frame(A = factor(rep(c("a", "b"), 30)), x = stats::runif(60, 0, 4), z = stats::rnorm(60, 10))
  d$y <- stats::rnorm(60, 1 + d$x * (d$A == "b") + 0.2 * d$z)
  f <- q(rstanarm::stan_glm(y ~ A * x + z, data = d, chains = 1, iter = 400, refresh = 0, seed = 1))
  cm <- q(covariatemeans(f, "A", covariate = "x", at = list(x = c(1, 3))))
  expect_equal(cm$settings$covariates$z, mean(d$z))
  cd <- q(covariatemeans(f, "A", covariate = "x", contr = c("b", "a"), at = list(x = c(1, 3))))
  expect_equal(cd$settings$covariates$z, mean(d$z))
  expect_true(any(grepl("z = ", pm_publish(cm)$notes$text)))
})
