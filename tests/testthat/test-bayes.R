## Bayesian fits (R/bayes-core.R, R/bayes-means.R; dev/review-bayes.md, D1-D3): means, pairs and contrasts from the posterior draws.
## References: emmeans' draws of the same fits (as.mcmc()), bayestestR (eti(), p_direction(), rope()), integrate()
## for the population means, and, as a check of sense, lm() for a flat-prior fit with many observations.
## brms fit: tests/testthat/_data/brms-cbpp.rds (dev/bayes/make-test-fits.R); rstanarm fits are made here (~1 s).
## Other topics: test-bayes-classes.R, -mcmcglmm.R, -survival.R, -zi-mixture.R; the saved fits: helper-bayes.R.

test_that("means and pairs are the summaries of emmeans' draws (brms and rstanarm)", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  skip_if_not_installed("coda")
  skip_if_not_installed("bayestestR")
  for (fit in list(brms_fit(), stan_fit())) {
    r <- quiet(predictmeans(fit, "period", adj = "none"))
    e <- quiet(emmeans::emmeans(fit, ~ period, data = lme4::cbpp))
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
  r0 <- quiet(predictmeans(fit, "period"))
  expect_equal(r0$means$response, stats::plogis(r0$means$estimate), tolerance = 1e-6)   # (median of plogis = plogis of median; even S)
  expect_match(r0$settings$back_transform$estimate, "typical cluster")
  r1 <- quiet(predictmeans(fit, "period", bias_adjust = TRUE))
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
  r <- quiet(predictmeans(fit, "period", adj = "tukey", equivalence = 0.5))
  D <- attr(r, "draws")$pairs
  inside <- rowSums(sweep(D, 2, r$pairs$adj.conf.low, ">=") & sweep(D, 2, r$pairs$adj.conf.high, "<=")) == ncol(D)
  expect_gte(mean(inside), 0.95)
  expect_lt(mean(inside), 0.95 + 4 * ncol(D) / nrow(D))           # (the smallest band with that coverage)
  expect_true(all(r$pairs$adj.conf.low <= r$pairs$conf.low & r$pairs$adj.conf.high >= r$pairs$conf.high))
  rope <- vapply(seq_len(ncol(D)), function(j) as.numeric(bayestestR::rope(D[, j], range = c(-0.5, 0.5), ci = 1)$ROPE_Percentage), 0)
  expect_equal(r$pairs$p.rope, rope, tolerance = 1e-12)
  expect_true("group" %in% names(r$means))
  expect_false("group" %in% names(quiet(predictmeans(fit, "period", adj = "none"))$means))
  expect_identical(r$settings$adjust, "simultaneous (Besag et al. 1995)")
})

test_that("contrastmeans() of a Bayesian fit; joint tests and other functions refuse it", {
  skip_on_cran()
  fit <- brms_fit()
  L <- rbind(`1 vs rest` = c(1, -1/3, -1/3, -1/3), `2 vs 4` = c(0, 1, 0, -1))
  cm <- quiet(contrastmeans(fit, "period", ctrmatrix = L))
  M <- attr(quiet(predictmeans(fit, "period")), "draws")$means
  expect_equal(cm$contrasts$estimate, unname(apply(M %*% t(L), 2, stats::median)), tolerance = 1e-12)
  expect_equal(cm$contrasts$contrast, rownames(L))
  expect_true(all(c("d2", "p.contour") %in% names(quiet(contrastmeans(fit, "period", ctrmatrix = L, joint = TRUE))$joint)))
  for (f in list(function(m) permmodels(m, nperm = 5), function(m) CookD(m),
                 function(m) bootmodels(m, nsim = 5))) {
    expect_error(f(fit), "not available for Bayesian fits")
  }
  expect_error(quiet(predictmeans(fit, "period", permlist = list())), "do not apply to a Bayesian fit")
})

test_that("a flat-prior fit with many observations agrees with lm (check of sense)", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  set.seed(4)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), each = 200)))
  d$y <- c(1, 1.5, 3)[d$A] + stats::rnorm(600)
  fb <- quiet(rstanarm::stan_glm(y ~ A, data = d, prior = NULL, prior_intercept = NULL, prior_aux = NULL, chains = 2,
                             iter = 2000, refresh = 0, seed = 1))
  rb <- quiet(predictmeans(fb, "A"))
  rl <- quiet(predictmeans(lm(y ~ A, d), "A"))
  expect_equal(rb$means$estimate, rl$means$estimate, tolerance = 0.1 * max(rl$means$std.error) / max(abs(rl$means$estimate)))
  expect_equal(rb$means$posterior.sd, rl$means$std.error, tolerance = 0.1)
})

test_that("advice: few draws", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  fit <- quiet(rstanarm::stan_glm(weight ~ group, data = PlantGrowth, chains = 1, iter = 600, refresh = 0, seed = 1))
  expect_true("posterior_few_draws" %in% advice(quiet(predictmeans(fit, "group")))$id)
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
  s <- quiet(rstanarm::stan_glmer(Reaction ~ Days + (1 | Subject), data = lme4::sleepstudy, chains = 2, iter = 1500,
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
  r <- quiet(predictmeans(fit, "period", adj = "none"))
  for (tp in c("means", "pairs", "draws")) expect_s3_class(ggplot2::autoplot(r, type = tp), "ggplot")
  expect_s3_class(ggplot2::autoplot(r, type = "draws", what = "pairs"), "ggplot")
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
  f1 <- quiet(rstanarm::stan_glmer(cnt ~ A + (1 | g1/g2), data = d, family = stats::poisson, chains = 2, iter = 1000,
                               refresh = 0, seed = 1))
  vl <- varcomp(quiet(lme4::glmer(cnt ~ A + (1 | g1/g2), d, family = stats::poisson)), ci = FALSE)
  expect_identical(rownames(varcomp(f1)), rownames(vl))
  expect_equal(as.vector(pm_bayes_zvar(pm_bayes_wrap(f1), cbind("(Intercept)" = 1))),
               unname(rowSums(as.matrix(f1, regex_pars = "^Sigma"))))
  # rows with a missing response are not the fit's; scale() as the fit computed it (all rows, as lm)
  d$y <- 2 + (d$A == "b") + 0.3 * d$x + stats::rnorm(120)
  d$y[d$x > 7] <- NA
  fit_flat <- function(f) quiet(rstanarm::stan_glm(f, data = d, chains = 2, iter = 2000, refresh = 0, seed = 1,
                                                prior = NULL, prior_intercept = NULL))
  f2 <- fit_flat(y ~ A + x)
  expect_identical(nrow(pm_bayes_wrap(f2)$data), sum(!is.na(d$y)))
  for (f in list(y ~ A + x, y ~ A + scale(x), y ~ A + poly(x, 2))) {
    rb <- quiet(predictmeans(fit_flat(f), "A"))$means
    rl <- quiet(predictmeans(lm(f, d), "A"))$means
    expect_equal(rb$estimate, rl$estimate, tolerance = 0.05)
  }
  expect_s3_class(R2_model(fit_flat(y ~ A + log(x))), "pm_bayes_r2")
  # a log response: detected, back-transformed and labelled as the median of the original scale
  d$z <- exp(d$y / 3)
  f4 <- quiet(rstanarm::stan_glmer(log(z) ~ A + (1 | g1), data = d, chains = 2, iter = 1000, refresh = 0, seed = 1))
  expect_message(r4 <- predictmeans(f4, "A"), "The response is log\\(z\\)")
  expect_match(r4$settings$back_transform$estimate, "median of the response for one observation")
  expect_match(quiet(predictmeans(f4, "A", bias_adjust = TRUE))$settings$back_transform$estimate, "the mean")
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
  r <- quiet(predictmeans(w0, "ecog", adj = "none"))
  p <- ggplot2::autoplot(r, type = "pairs")
  expect_equal(sort(p$data$est), sort(r$pairs$time.ratio), tolerance = 1e-12)
  expect_match(p$labels$x, "time ratio")
  expect_match(ggplot2::autoplot(r, type = "draws", what = "pairs")$labels$x, "time ratio")
  ri <- quiet(predictmeans(w0, "ecog", adj = "none", trans = I))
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

test_that("covariatemeans() and pm_slopes() of a Bayesian fit equal emmeans' and emtrends' draws", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  skip_if_not_installed("emmeans")
  skip_if_not_installed("coda")
  set.seed(5)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), 40)), x = stats::runif(120, 0, 4), g = factor(rep(1:8, 15)))
  d$cnt <- stats::rpois(120, exp(0.2 + 0.3 * as.numeric(d$A) + (0.1 + 0.15 * (d$A == "c")) * d$x +
                                   stats::rnorm(8, 0, 0.3)[d$g]))
  f <- quiet(rstanarm::stan_glmer(cnt ~ A * x + (1 | g), data = d, family = stats::poisson, chains = 2, iter = 1000,
                              refresh = 0, seed = 1))
  cm <- quiet(covariatemeans(f, "A", covariate = "x", at = list(x = c(1, 3))))
  E <- as.matrix(coda::as.mcmc(emmeans::emmeans(f, ~ A | x, at = list(x = c(1, 3)), data = d)))
  expect_equal(sort(cm$means$estimate), sort(unname(apply(E, 2, stats::median))), tolerance = 1e-12)
  expect_equal(cm$means$response, exp(cm$means$estimate), tolerance = 1e-6)
  expect_identical(cm$settings$inference, "Bayesian")
  tc <- paste(format(pm_publish(cm), "markdown"), collapse = "\n")        # (posterior summaries, not normal limits)
  expect_match(tc, "Posterior SD", fixed = TRUE)
  expect_match(tc, "credible intervals of 1000 draws", fixed = TRUE)
  expect_false(grepl("normal reference|SE on the model scale", tc))
  # the difference of two curves: the draws of their difference; a simultaneous band holds jointly
  cd <- quiet(covariatemeans(f, "A", covariate = "x", contr = c("c", "a"), at = list(x = c(0, 2, 4)),
                         band = "simultaneous"))
  D <- attr(cd, "draws")
  inside <- rowSums(sweep(D, 2, cd$pairs$adj.conf.low, ">=") & sweep(D, 2, cd$pairs$adj.conf.high, "<=")) == ncol(D)
  expect_gte(mean(inside), 0.95)
  expect_s3_class(ggplot2::autoplot(quiet(covariatemeans(f, "A", covariate = "x"))), "ggplot")
  sl <- quiet(pm_slopes(f, "x", "A", adj = "tukey"))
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
  fb <- quiet(rstanarm::stan_glm(y ~ A * B, data = d, prior = NULL, prior_intercept = NULL, prior_aux = NULL, chains = 4,
                             iter = 4000, refresh = 0, seed = 1))
  j <- quiet(pm_joint(fb, "A"))
  # by hand: the draws of the two contrasts a - c, b - c (pm_joint()'s basis: each level against the last)
  M <- attr(quiet(predictmeans(fb, "A")), "draws")$means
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
  cm <- quiet(contrastmeans(fb, "A", ctrmatrix = rbind(c(1, 0, -1), c(0, 1, -1)), joint = TRUE))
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
  f <- quiet(rstanarm::stan_glmer(cnt ~ A + x + (1 + x | g), data = d, family = stats::poisson, chains = 2, iter = 1000,
                              refresh = 0, seed = 1))
  r <- quiet(predictmeans(f, "A", bias_adjust = TRUE))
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
  fl <- quiet(rstanarm::stan_glmer(Reaction ~ Days + (Days | Subject), data = lme4::sleepstudy, chains = 2, iter = 600,
                               refresh = 0, seed = 1))
  R <- attr(R2_model(fl), "draws")
  A <- as.matrix(fl)
  for (s in c(1, 300)) {
    sd1 <- sqrt(A[s, "Sigma[Subject:(Intercept),(Intercept)]"])
    sd2 <- sqrt(A[s, "Sigma[Subject:Days,Days]"])
    rho <- A[s, "Sigma[Subject:Days,(Intercept)]"] / (sd1 * sd2)
    m <- quiet(glmmTMB::glmmTMB(Reaction ~ Days + (Days | Subject), data = lme4::sleepstudy,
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
  fb <- quiet(rstanarm::stan_glmer(y ~ x + (1 | g), data = d, family = stats::binomial, chains = 2, iter = 600,
                               refresh = 0, seed = 1))
  Rb <- attr(R2_model(fb), "draws")
  B <- as.matrix(fb)
  s <- 10
  mb <- quiet(glmmTMB::glmmTMB(y ~ x + (1 | g), data = d, family = stats::binomial,
                           start = list(beta = unname(B[s, c("(Intercept)", "x")]),
                                        theta = log(sqrt(B[s, "Sigma[g:(Intercept),(Intercept)]"]))),
                           map = list(beta = factor(rep(NA, 2)), theta = factor(NA))))
  pb <- performance::r2_nakagawa(mb)
  expect_equal(unname(Rb[s, ]), unname(c(pb$R2_marginal, pb$R2_conditional)), tolerance = 1e-8)
})

## Outside review F02 (2026-12-10): average = "response" is refused, not ignored, for the link-scale means of draws
test_that("average = \"response\" stops for Bayesian means averaged on the link scale", {
  skip_on_cran()
  fit <- brms_fit()
  expect_error(quiet(predictmeans(fit, "period", average = "response")), "not yet available for Bayesian fits")
})

test_that("Bayesian curves record the covariates held fixed (settings$covariates)", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  set.seed(5)
  d <- data.frame(A = factor(rep(c("a", "b"), 30)), x = stats::runif(60, 0, 4), z = stats::rnorm(60, 10))
  d$y <- stats::rnorm(60, 1 + d$x * (d$A == "b") + 0.2 * d$z)
  f <- quiet(rstanarm::stan_glm(y ~ A * x + z, data = d, chains = 1, iter = 400, refresh = 0, seed = 1))
  cm <- quiet(covariatemeans(f, "A", covariate = "x", at = list(x = c(1, 3))))
  expect_equal(cm$settings$covariates$z, mean(d$z))
  cd <- quiet(covariatemeans(f, "A", covariate = "x", contr = c("b", "a"), at = list(x = c(1, 3))))
  expect_equal(cd$settings$covariates$z, mean(d$z))
  expect_true(any(grepl("z = ", pm_publish(cm)$notes$text)))
})
