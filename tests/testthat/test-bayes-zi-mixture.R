## Zero-inflated, hurdle and mixture brms fits (R/bayes-families.R): conditional and overall means against
## posterior_epred().

## E2: more brms families; reference: brms' posterior_epred() (the family's mean, or class probabilities), coxph()
test_that("zero-inflated and hurdle Poisson: conditional and overall means; overall = posterior_epred()", {
  skip_on_cran()
  skip_if_not_installed("brms")
  nd <- data.frame(A = factor(c("a", "b", "c")))
  for (f in c("zero_inflated", "hurdle")) {
    z <- read_fit(paste0("brms-", f, ".rds"))
    r <- quiet(predictmeans(z, "A", adj = "none"))
    expect_match(r$settings$back_transform$estimate, "mean_type = \"overall\"")
    ro <- quiet(predictmeans(z, "A", adj = "none", mean_type = "overall"))
    E <- brms::posterior_epred(z, newdata = nd, re_formula = NA)
    expect_equal(ro$means$response, unname(apply(E, 2, stats::median)), tolerance = 1e-10)
    expect_equal(ro$pairs$ratio[1], stats::median(E[, 1] / E[, 2]), tolerance = 1e-6)          # (even S: exp(median log ratio))
  }
  # the overall mean over the groups (bias_adjust): (1 - zi) exp(eta + s^2 / 2) for a zero-inflated Poisson
  z <- read_fit("brms-zero_inflated.rds")
  A <- as.matrix(z)
  rb <- quiet(predictmeans(z, "A", mean_type = "overall", bias_adjust = TRUE))
  expect_equal(rb$means$response[1], stats::median((1 - A[, "zi"]) * exp(A[, "b_Intercept"] + A[, "sd_g__Intercept"]^2 / 2)),
               tolerance = 1e-8)
  expect_error(predictmeans(brms_fit(), "period", mean_type = "overall"), "zero-inflated and hurdle")
})

## E7: zi / hu modelled by a factor of its own (B, not in the mean): the part's linear predictor averaged over B
test_that("overall means with zi / hu modelled by predictors: by hand from the draws", {
  skip_on_cran()
  skip_if_not_installed("brms")
  for (f in c("zero_inflated", "hurdle")) {
    z <- read_fit(paste0("brms-", f, "-modelled.rds"))
    ra <- quiet(predictmeans(z, "A", mean_type = "overall"))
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
    r <- quiet(predictmeans(z, "A", adj = "none", mean_type = "overall"))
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
  rb <- quiet(predictmeans(f, "A", mean_type = "overall", bias_adjust = TRUE))
  expect_equal(rb$means$response[1], stats::median((1 - pzi) * (mu + mux) / 2), tolerance = 1e-7)
  expect_match(rb$settings$back_transform$estimate, "random effects of each draw \\(mu and zi\\)")
  # pairs: log ratios of the overall means; a vs c on the cell they share (B = x), random effects at zero
  r <- quiet(predictmeans(f, "A", mean_type = "overall", adj = "bonferroni"))
  ha <- (1 - stats::plogis(A[, "b_zi_Intercept"])) * exp(A[, "b_Intercept"])
  hc <- (1 - stats::plogis(A[, "b_zi_Intercept"] + A[, "b_zi_Ac"])) * exp(A[, "b_Intercept"] + A[, "b_Ac"])
  k <- which(r$pairs$level1 == "a" & r$pairs$level2 == "c")
  expect_false(is.na(r$pairs$over[k]))
  expect_equal(r$pairs$ratio[k], stats::median(ha / hc), tolerance = 1e-6)        # (even S: exp(median log))
  D <- attr(r, "draws")$pairs[, k]
  expect_equal(r$pairs$pd[k], max(mean(D > 0), mean(D < 0)), tolerance = 1e-12)
  expect_match(r$settings$back_transform$estimate, "random effects at zero")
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
