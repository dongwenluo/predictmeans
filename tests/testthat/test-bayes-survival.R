## Bayesian survival fits (R/bayes-survival.R): brms Weibull and cox() fits of the lung data
## (dev/bayes/make-test-fits.R) against survreg(), coxph(), integrate() and SAS.

test_that("Weibull (brms): time and hazard ratios per draw agree with survreg (flat priors, D6)", {
  skip_on_cran()
  skip_if_not_installed("brms")
  w0 <- read_fit("brms-weibull.rds")
  r <- quiet(predictmeans(w0, "ecog", adj = "none"))
  expect_match(r$settings$back_transform$estimate, "mean survival time")
  expect_true(all(c("time.ratio", "hazard.ratio") %in% names(r$pairs)))
  sr <- survival::survreg(survival::Surv(time, status) ~ ecog + sex + age, data = lung_bayes(), dist = "weibull")
  ps <- quiet(predictmeans(sr, "ecog", adj = "none"))$pairs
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
  sm <- quiet(survmeans(w0, "ecog", at = list(sex = "2"), times = c(0, 200, 400)))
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
  ss <- quiet(survmeans(sr, "ecog", at = list(sex = "2"), times = c(0, 200, 400)))
  expect_equal(sm$curves$surv, ss$curves$surv, tolerance = 0.03)
  expect_equal(sm$medians$median, ss$medians$median, tolerance = 0.05)
  expect_error(survmeans(sr, "ecog", marginal = TRUE), "for Bayesian fits")
  expect_error(survmeans(w0, "ecog", marginal = TRUE), "needs random effects")
  # with a random institution effect: the marginal curve of each draw is the integral over it
  w1 <- read_fit("brms-weibull-inst.rds")
  mg <- quiet(survmeans(w1, "ecog", at = list(sex = "2"), times = c(0, 300), marginal = TRUE))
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
  cd <- quiet(survmeans(w1, "ecog", at = list(sex = "2"), times = c(0, 300)))
  expect_match(cd$settings$method, "typical cluster")
  expect_s3_class(ggplot2::autoplot(mg), "ggplot")
})

test_that("review: R2 and survival curves carry the advice on the draws (finding 12)", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  fit <- quiet(rstanarm::stan_glm(weight ~ group, data = PlantGrowth, chains = 1, iter = 600, refresh = 0, seed = 1))
  expect_true("posterior_few_draws" %in% advice(R2_model(fit))$id)
})

test_that("cox(): hazard ratios per draw, close to coxph(); no survival curves", {
  skip_on_cran()
  skip_if_not_installed("brms")
  cx <- read_fit("brms-cox.rds")
  r <- quiet(predictmeans(cx, "ecog", adj = "none"))
  A <- as.matrix(cx)
  expect_equal(r$pairs$hazard.ratio[1], stats::median(exp(-A[, "b_ecog1"])), tolerance = 1e-8)   # (even S: median)
  cp <- quiet(predictmeans(survival::coxph(survival::Surv(time, status) ~ ecog + sex + age, data = lung_bayes()), "ecog",
                       adj = "none"))$pairs
  expect_equal(r$pairs$hazard.ratio, cp$hazard.ratio, tolerance = 0.05)
  # E8: survival curves: S(t) = exp(-H0(t) exp(eta)), H0 the I-spline of brms' baseline basis times the draw's
  # weights (the construction reproduces brms' log_lik(): dev check); by hand for ecog 0, women of mean age, t = 200
  skip_if_not_installed("splines2")
  sm <- quiet(survmeans(cx, "ecog", at = list(sex = "2"), times = c(0, 200)))
  b <- cx$basis$dpars$mu$bhaz$basis_matrix
  I <- splines2::iSpline(200, knots = attr(b, "knots"), Boundary.knots = attr(b, "Boundary.knots"),
                         degree = attr(b, "degree"), intercept = attr(b, "intercept"))
  H0 <- drop(A[, grep("^sbhaz", colnames(A))] %*% t(unclass(I)[, , drop = FALSE]))
  eta <- A[, "b_Intercept"] + A[, "b_sex2"] + A[, "b_age"] * mean(cx$data$age)
  expect_equal(sm$curves$surv[sm$curves$ecog == "0" & sm$curves$time == 200], stats::median(exp(-H0 * exp(eta))),
               tolerance = 1e-10)
  fq <- quiet(survmeans(survival::coxph(survival::Surv(time, status) ~ ecog + sex + age, data = lung_bayes()), "ecog",
                    at = list(sex = "2"), times = c(0, 200)))
  expect_equal(sm$curves$surv, fq$curves$surv, tolerance = 0.03)
  expect_true(all(is.na(quiet(survmeans(cx, "ecog", times = 5000))$curves$surv[-(1:3)])))   # (beyond the spline)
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
  p <- quiet(predictmeans(w0, "ecog", adj = "none"))$pairs
  k02 <- which(p$level1 == "0" & p$level2 == "2")
  k12 <- which(p$level1 == "1" & p$level2 == "2")
  expect_lt(abs(p$estimate[k02] - v("lifereg", "ecog0")), 0.02)
  expect_lt(abs(p$estimate[k12] - v("lifereg", "ecog1")), 0.02)
  expect_lt(abs(p$conf.low[k02] - v("lifereg", "ecog0", "low")), 0.03)
  expect_lt(abs(p$conf.high[k02] - v("lifereg", "ecog0", "high")), 0.03)
  # PHREG Cox: hazard ratios of ecog
  cx <- read_fit("brms-cox.rds")
  h <- quiet(predictmeans(cx, "ecog", adj = "none"))$pairs
  hr <- function(a, b) h$hazard.ratio[h$level1 == a & h$level2 == b]
  expect_equal(c(hr("0", "1"), hr("0", "2"), hr("1", "2")),
               c(v("phreg", "hr_0_vs_1"), v("phreg", "hr_0_vs_2"), v("phreg", "hr_1_vs_2")), tolerance = 0.03)
  # PROC MCMC Weibull with a normal institution effect: time ratios (1 vs 0, 2 vs 0), S(t) of women of mean age at
  # ecog 0, 1, 2 for a typical institution (t = 200, 400) and averaged over institutions (t = 200), median survival
  wi <- read_fit("brms-weibull-inst.rds")
  pi <- quiet(predictmeans(wi, "ecog", adj = "none"))$pairs
  tr <- function(a, b) 1 / pi$time.ratio[pi$level1 == b & pi$level2 == a]        # (time ratio of a against b)
  expect_equal(c(tr("1", "0"), tr("2", "0")), c(v("mcmc", "tr1"), v("mcmc", "tr2")), tolerance = 0.05)
  s <- quiet(survmeans(wi, "ecog", at = list(sex = "2"), times = c(200, 400)))
  expect_equal(s$curves$surv[s$curves$time == 200], v("mcmc", paste0("s200_", 0:2)), tolerance = 0.05)
  expect_equal(s$curves$surv[s$curves$time == 400], v("mcmc", paste0("s400_", 0:2)), tolerance = 0.05)
  expect_equal(s$medians$median, v("mcmc", paste0("med_", 0:2)), tolerance = 0.05)
  sm <- quiet(survmeans(wi, "ecog", at = list(sex = "2"), times = 200, marginal = TRUE))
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
