## Bayesian fits (R/bayes.R; dev/review-bayes.md, D1-D3): means, pairs and contrasts from the posterior draws.
## References: emmeans' draws of the same fits (as.mcmc()), bayestestR (eti(), p_direction(), rope()), integrate()
## for the population means, and, as a check of sense, lm() for a flat-prior fit with many observations.
## brms fit: tests/testthat/_data/brms-cbpp.rds (dev/bayes/make-test-fits.R); rstanarm fits are made here (~1 s).

q <- function(e) suppressWarnings(suppressMessages(e))
brms_fit <- function() {
  skip_if_not_installed("brms")
  readRDS(test_path("_data", "brms-cbpp.rds"))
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
  for (fit in list(brms_fit(), stan_fit())) {
    r <- q(predictmeans(fit, "period", pairwise = TRUE))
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
  fit <- brms_fit()
  r <- q(predictmeans(fit, "period", pairwise = TRUE, adj = "tukey", equivalence = 0.5))
  D <- attr(r, "draws")$pairs
  inside <- rowSums(sweep(D, 2, r$pairs$adj.conf.low, ">=") & sweep(D, 2, r$pairs$adj.conf.high, "<=")) == ncol(D)
  expect_gte(mean(inside), 0.95)
  expect_lt(mean(inside), 0.95 + 4 * ncol(D) / nrow(D))           # (the smallest band with that coverage)
  expect_true(all(r$pairs$adj.conf.low <= r$pairs$conf.low & r$pairs$adj.conf.high >= r$pairs$conf.high))
  rope <- vapply(seq_len(ncol(D)), function(j) as.numeric(bayestestR::rope(D[, j], range = c(-0.5, 0.5), ci = 1)$ROPE_Percentage), 0)
  expect_equal(r$pairs$p.rope, rope, tolerance = 1e-12)
  expect_true("group" %in% names(r$means))
  expect_false("group" %in% names(q(predictmeans(fit, "period", pairwise = TRUE))$means))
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
  expect_error(contrastmeans(fit, "period", ctrmatrix = L, joint = TRUE), "Joint F tests do not apply")
  for (f in list(function(m) covariatemeans(m, "period", covariate = "size"), function(m) pm_joint(m, "period"),
                 function(m) permmodels(m, nperm = 5), function(m) CookD(m),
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
  r <- q(predictmeans(fit, "period", pairwise = TRUE))
  for (tp in c("means", "pairs", "draws")) expect_s3_class(ggplot2::autoplot(r, type = tp), "ggplot")
  expect_s3_class(ggplot2::autoplot(r, type = "draws", what = "pairs"), "ggplot")
})
