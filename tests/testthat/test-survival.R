## Survival models (R/adapter-survival.R) against SAS PROC PHREG and PROC LIFEREG: dev/sas/survival.sas, run in
## SAS OnDemand on 2026-11-30 (dev/sas/survival-results-2026-11-30.pdf; values below from its tables). Data: the
## lung data of the survival package, 226 complete cases (dev/sas/lung.txt). Differences are ecog level1 - level2.

surv_lung <- function() {
  l <- survival::lung
  l <- l[stats::complete.cases(l[, c("time", "status", "sex", "ph.ecog", "age", "inst")]), ]
  data.frame(time = l$time, status = l$status, sex = factor(l$sex), ecog = factor(l$ph.ecog), age = l$age,
             inst = factor(l$inst))
}
## the pairs of a result in SAS's order (0-1, 0-2, 0-3, 1-2, 1-3, 2-3)
sas_order <- function(p) p[order(as.character(p$level1), as.character(p$level2)), ]
## within one unit of SAS's last printed digit, or 3e-4 relative: contrasts with ecog 3 (one patient) sit on a flat
## likelihood where SAS stops at GCONV = 1e-8 (coxph's estimates do not move with eps = 1e-12); they differ by up to
## 1.5e-4 relative, every other value to the printed digit
expect_sas <- function(r, s, digits) {
  expect_true(all(abs(r - s) <= 10^(-digits) * 1.01 | abs(r - s) <= 3e-4 * abs(s)),
              label = paste(round(r, digits + 1), collapse = " "))
}

test_that("coxph equals SAS PHREG: Efron and Breslow ties, strata, robust SEs by cluster", {
  skip_on_cran()
  skip_if_not_installed("survival")
  d <- surv_lung()
  S <- survival::Surv(d$time, d$status)
  chk <- function(fit, est, se) {
    p <- sas_order(quiet(predictmeans(fit, "ecog", adj = "none"))$pairs)
    expect_sas(p$estimate, est, 4)
    expect_sas(p$std.error, se, 4)
    expect_true(all(p$df == Inf))
  }
  f <- survival::coxph(S ~ ecog + sex + age, data = d)
  chk(f, c(-0.4091, -0.9144, -1.9455, -0.5053, -1.5364, -1.0311), c(0.1996, 0.2292, 1.0297, 0.1909, 1.0209, 1.0238))
  chk(survival::coxph(S ~ ecog + sex + age, data = d, ties = "breslow"),
      c(-0.4087, -0.9126, -1.9470, -0.5039, -1.5383, -1.0343), c(0.1996, 0.2292, 1.0297, 0.1910, 1.0209, 1.0238))
  chk(survival::coxph(S ~ ecog + age + strata(sex), data = d),
      c(-0.3630, -0.9136, -1.8385, -0.5506, -1.4755, -0.9249), c(0.2011, 0.2295, 1.0329, 0.1937, 1.0234, 1.0271))
  fr <- survival::coxph(S ~ ecog + sex + age, data = d, cluster = inst)
  chk(fr, c(-0.4091, -0.9144, -1.9455, -0.5053, -1.5364, -1.0311), c(0.1049, 0.2345, 0.1527, 0.2109, 0.1605, 0.2903))
  # hazard ratios: ecog 1 vs 0 1.505 (1.018, 2.226)
  r <- quiet(predictmeans(f, "ecog", adj = "none"))
  expect_equal(r$settings$back_transform$estimate, "hazard relative to the data's average linear predictor")
  expect_sas(exp(-sas_order(r$pairs)$estimate[1]), 1.505, 3)
  expect_true("survival_model" %in% advice(quiet(predictmeans(fr, "ecog")))$id)
  expect_false("survival_model" %in% advice(r)$id)
})

test_that("coxph frailty equals SAS PHREG RANDOM at SAS's frailty variance (gamma, log-normal); labelled conditional", {
  skip_if_not_installed("survival")
  d <- surv_lung()
  S <- survival::Surv(d$time, d$status)
  fg <- survival::coxph(S ~ ecog + sex + age + frailty(inst, distribution = "gamma", theta = 0.01229), data = d)
  p <- sas_order(quiet(predictmeans(fg, "ecog", adj = "none"))$pairs)
  expect_sas(p$estimate, c(-0.4149, -0.9466, -1.9972, -0.5317, -1.5823, -1.0506), 4)
  expect_sas(p$std.error, c(0.2009, 0.2320, 1.0349, 0.1938, 1.0264, 1.0292), 4)
  fl <- survival::coxph(S ~ ecog + sex + age + frailty(inst, distribution = "gaussian", theta = 0.02641), data = d)
  p <- sas_order(quiet(predictmeans(fl, "ecog", adj = "none"))$pairs)
  expect_sas(p$estimate, c(-0.4188, -0.9734, -2.0421, -0.5547, -1.6233, -1.0686), 4)
  # (SEs within 0.1%: SAS's log-normal frailty is REML-based and its variance is printed rounded; coxph's
  # var2 is further away, so the difference is not the choice of covariance)
  expect_equal(p$std.error, c(0.2022, 0.2343, 1.0391, 0.1962, 1.0309, 1.0335), tolerance = 1e-3)
  r <- quiet(predictmeans(fg, "ecog"))
  expect_match(r$settings$back_transform$estimate, "for a typical inst")
  expect_match(advice(r)$text[advice(r)$id == "survival_model"], "conditional")
})

test_that("survreg equals SAS LIFEREG (Weibull, log-normal, exponential): means, differences, z tests", {
  skip_if_not_installed("survival")
  d <- surv_lung()
  S <- survival::Surv(d$time, d$status)
  chk <- function(dist, m, mse, est, se, label) {
    r <- quiet(predictmeans(survival::survreg(S ~ ecog + sex + age, data = d, dist = dist), "ecog", adj = "none"))
    expect_sas(r$means$estimate, m, 4)
    expect_sas(r$means$std.error, mse, 4)
    p <- sas_order(r$pairs)
    expect_sas(p$estimate, est, 4)
    expect_sas(p$std.error, se, 4)
    expect_true(all(r$means$df == Inf))
    expect_equal(r$settings$back_transform$estimate, label)
    expect_false("bias_adjust" %in% advice(r)$id)
  }
  chk("weibull", c(6.3807, 6.0896, 5.7083, 5.0272), c(0.1246, 0.08329, 0.1161, 0.7373),
      c(0.2911, 0.6724, 1.3535, 0.3813, 1.0624, 0.6811), c(0.1459, 0.1688, 0.7455, 0.1405, 0.7402, 0.7437),
      "characteristic survival time (63% have had the event; exp of the location)")
  chk("lognormal", c(6.0007, 5.8088, 5.2543, 5.1741), c(0.1475, 0.1059, 0.1531, 1.0290),
      c(0.1919, 0.7464, 0.8266, 0.5545, 0.6347, 0.08025), c(0.1766, 0.2106, 1.0378, 0.1853, 1.0332, 1.0378),
      "median survival time")
  chk("exponential", c(6.4631, 6.1250, 5.6527, 5.1036), c(0.1686, 0.1142, 0.1570, 1.0059),
      c(0.3382, 0.8104, 1.3596, 0.4723, 1.0214, 0.5491), c(0.1984, 0.2278, 1.0174, 0.1905, 1.0098, 1.0142),
      "mean survival time")
  expect_error(quiet(predictmeans(survival::survreg(S ~ ecog + sex + age, data = d), "ecog", bias_adjust = TRUE)),
               "characteristic survival time")
})

test_that("coxme: differences equal its fixed effects; conditional on the random effect", {
  skip_on_cran()
  skip_if_not_installed("coxme")
  d <- surv_lung()
  m <- coxme::coxme(survival::Surv(time, status) ~ ecog + sex + age + (1 | inst), data = d)
  r <- quiet(predictmeans(m, "ecog", adj = "none"))
  b <- coxme::fixef(m)
  V <- as.matrix(stats::vcov(m))
  L <- rbind(c(-1, 0, 0, 0, 0), c(0, -1, 0, 0, 0), c(1, -1, 0, 0, 0))        # 0-1, 0-2, 1-2
  p <- r$pairs[match(c("0 1", "0 2", "1 2"), paste(r$pairs$level1, r$pairs$level2)), ]
  expect_equal(p$estimate, drop(L %*% b), tolerance = 1e-10)
  expect_equal(p$std.error, sqrt(diag(L %*% V %*% t(L))), tolerance = 1e-10)
  expect_equal(r$settings$source, "model")
  expect_match(r$settings$back_transform$estimate, "for a typical inst")
})

test_that("P1: autoplot(type = \"pairs\") draws hazard ratios on a log axis; differences otherwise", {
  skip_if_not_installed("survival")
  d <- surv_lung()
  r <- quiet(predictmeans(survival::coxph(survival::Surv(time, status) ~ ecog + sex + age, data = d), "ecog",
                      adj = "tukey"))
  expect_equal(r$pairs$hazard.ratio, exp(r$pairs$estimate))
  p <- ggplot2::autoplot(r, type = "pairs")
  ld <- ggplot2::layer_data(p, 3)                                 # the points (log10 scale)
  expect_equal(sort(10^ld$x), sort(r$pairs$hazard.ratio), tolerance = 1e-10)
  expect_equal(sum(ld$shape == 16), sum(r$pairs$p.adj < 0.05))     # filled: significant after adjustment
  expect_match(gsub("\n", " ", p$labels$title), "hazard ratios.*95% simultaneous limits \\(tukey\\)")
  l <- quiet(predictmeans(lm(breaks ~ wool + tension, data = warpbreaks), "tension", adj = "none"))
  pl <- ggplot2::autoplot(l, type = "pairs")
  expect_equal(sort(ggplot2::layer_data(pl, 3)$x), sort(l$pairs$estimate))
  expect_equal(ggplot2::layer_data(pl, 1)$xintercept, 0)
  expect_error(ggplot2::autoplot(l, type = "pairs", scale = "response"), "no ratio scale")
})

test_that("P2: survmeans() equals survfit() (coxph) and predict()/psurvreg() (survreg)", {
  skip_if_not_installed("survival")
  d <- surv_lung()
  S <- survival::Surv(d$time, d$status)
  nd <- data.frame(ecog = factor(0:3, levels = 0:3), sex = factor("2", levels = c("1", "2")), age = mean(d$age))
  for (dist in c("weibull", "lognormal", "exponential")) {
    m <- survival::survreg(S ~ ecog + sex + age, data = d, dist = dist)
    sm <- survmeans(m, "ecog", at = list(sex = "2"), times = 200)
    pq <- stats::predict(m, nd, type = "quantile", p = 0.5, se.fit = TRUE)
    expect_equal(sm$medians$median, unname(pq$fit), tolerance = 1e-10)
    se <- (log(sm$medians$conf.high) - log(sm$medians$median)) / stats::qnorm(0.975) * sm$medians$median
    expect_equal(se, unname(pq$se.fit), tolerance = 1e-8)
    s200 <- sm$curves$surv[sm$curves$time == 200]
    expect_equal(s200, 1 - unname(survival::psurvreg(200, stats::predict(m, nd, type = "lp"), m$scale, dist)), tolerance = 1e-10)
  }
  mc <- survival::coxph(S ~ ecog + sex + age, data = d)
  sc <- survmeans(mc, "ecog", at = list(sex = "2"))
  sf <- survival::survfit(mc, newdata = nd)
  expect_equal(sc$medians$median, unname(stats::quantile(sf, 0.5)$quantile[, 1]))
  expect_s3_class(ggplot2::autoplot(sc), "ggplot")
  expect_message(survmeans(mc, "ecog"), "sex = 1")
  expect_error(survmeans(mc, "age"), "factors")
})

test_that("P3: pm_check() and residplot() of survival fits: PH tests of cox.zph, Cox-Snell residuals", {
  skip_on_cran()
  skip_if_not_installed("survival")
  d <- surv_lung()
  S <- survival::Surv(d$time, d$status)
  m <- survival::coxph(S ~ ecog + sex + age, data = d)
  ck <- pm_check(m)
  z <- survival::cox.zph(m)$table
  ph <- ck[ck$section == "Proportional hazards", ]
  expect_equal(ph$p.value, unname(z[, "p"]))
  expect_false(any(grepl("Normality|Spread", ck$check)))           # no normal-model checks
  rp <- residplot(m, plot = FALSE)
  expect_length(rp, 2)
  s <- survival::survreg(S ~ ecog + sex + age, data = d)
  cs <- predictmeans:::pm_surv_coxsnell(s)
  r <- -log(1 - survival::psurvreg(d$time, stats::predict(s, type = "lp"), s$scale, "weibull"))
  expect_equal(sort(unique(cs$r)), sort(unique(r)), tolerance = 1e-10)
  expect_length(residplot(s, plot = FALSE), 2)
  expect_true("Distribution" %in% pm_check(s)$section)
})

test_that("Cox means do not depend on the coding of the factors (centred at the data's average)", {
  skip_if_not_installed("survival")
  d <- surv_lung()
  S <- survival::Surv(d$time, d$status)
  a <- quiet(predictmeans(survival::coxph(S ~ ecog + sex + age, data = d), "ecog"))$means
  d2 <- d
  d2$ecog <- stats::relevel(d2$ecog, "2")
  b <- quiet(predictmeans(survival::coxph(S ~ ecog + sex + age, data = d2), "ecog"))$means
  b <- b[match(a$ecog, b$ecog), ]
  op <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(op))
  cs <- quiet(predictmeans(survival::coxph(S ~ ecog + sex + age, data = d), "ecog"))$means
  expect_equal(unname(b$estimate), a$estimate, tolerance = 1e-8)
  expect_equal(cs$estimate, a$estimate, tolerance = 1e-8)
  expect_equal(unname(b$std.error), a$std.error, tolerance = 1e-8)
})

test_that("Cox terms without a mean (tt, pspline, ridge, strata interactions, non-sparse frailty) stop by name", {
  skip_on_cran()
  skip_if_not_installed("survival")
  d <- surv_lung()
  S <- survival::Surv(d$time, d$status)
  msg <- "cannot build means from"
  expect_error(quiet(predictmeans(survival::coxph(S ~ ecog + age * strata(sex), data = d), "ecog")), msg)
  expect_error(quiet(predictmeans(survival::coxph(S ~ ecog + survival::pspline(age), data = d), "ecog")), "pspline\\(age\\)")
  expect_error(quiet(predictmeans(survival::coxph(S ~ ecog + tt(age), data = d, tt = function(x, t, ...) x * log(t)),
                              "ecog")), "the term tt\\(age\\)")
  # named from the formula before the data are read (survival 3.8-3 gave the expanded risk sets as changed data)
  expect_error(pm_surv_terms_check(survival::coxph(S ~ ecog + tt(age), data = d, tt = function(x, t, ...) x * log(t))),
               "the term tt\\(age\\)")
  expect_true(pm_surv_terms_check(survival::coxph(S ~ ecog + age + strata(sex), data = d)))
  expect_error(quiet(survmeans(survival::coxph(S ~ ecog + survival::pspline(age), data = d), "ecog")), msg)
  # frailty.gaussian() is a frailty: means work, labelled conditional on inst
  g <- quiet(predictmeans(survival::coxph(S ~ ecog + age + survival::frailty.gaussian(inst), data = d), "ecog"))
  expect_true(all(is.finite(g$means$estimate)))
  expect_match(g$settings$back_transform$estimate, "for a typical inst")
})

test_that("survmeans(): stratified Cox curves equal survfit(); NA after follow-up; checks of 'at' and strata", {
  skip_on_cran()
  skip_if_not_installed("survival")
  d <- surv_lung()
  S <- survival::Surv(d$time, d$status)
  f <- survival::coxph(S ~ ecog + age + strata(sex), data = d)
  sm <- quiet(survmeans(f, "ecog:sex"))
  nd <- data.frame(ecog = factor("1", levels(d$ecog)), sex = factor("2", levels(d$sex)), age = mean(d$age))
  sf <- survival::survfit(f, newdata = nd)
  med <- sm$medians[sm$medians$ecog == "1" & sm$medians$sex == "2", ]
  expect_equal(med$median, as.numeric(stats::quantile(sf, 0.5, conf.int = FALSE)), tolerance = 1e-10)
  cv <- sm$curves[sm$curves$ecog == "1" & sm$curves$sex == "2" & sm$curves$time %in% sf$time, ]
  expect_equal(cv$surv, sf$surv[match(cv$time, sf$time)], tolerance = 1e-10)
  # beyond the last follow-up time: not estimated
  sm2 <- quiet(survmeans(survival::coxph(S ~ ecog + age, data = d), "ecog", times = c(100, 5000)))
  expect_true(all(is.na(sm2$curves$surv[sm2$curves$time == 5000])))
  expect_error(survmeans(survival::coxph(S ~ ecog + age, data = d), "ecog", at = list(agee = 50)), "agee")
  expect_error(survmeans(survival::survreg(S ~ ecog + strata(sex), data = d), "ecog"), "scale per stratum")
})

test_that("labels, advice and pairs plot of survival fits", {
  skip_on_cran()
  skip_if_not_installed("survival")
  d <- surv_lung()
  S <- survival::Surv(d$time, d$status)
  f <- survival::coxph(S ~ ecog + age, data = d)
  r <- quiet(predictmeans(f, "ecog", adj = "none", trans = exp))
  expect_true("hazard.ratio" %in% names(r$pairs))
  expect_false("ratio" %in% names(r$pairs))
  expect_equal(pm_scale_label(quiet(predictmeans(f, "ecog"))$settings, "response"), "Relative hazard")
  ln <- quiet(predictmeans(survival::survreg(S ~ ecog + age, data = d, dist = "lognormal"), "ecog"))
  expect_equal(pm_scale_label(ln$settings, "response"), "Median survival time")
  # a gaussian survreg (on the time scale given) has no ratios and no survival-time name
  gf <- survival::survreg(survival::Surv(log(time), status) ~ ecog, data = d, dist = "gaussian")
  g <- quiet(predictmeans(gf, "ecog", adj = "none"))
  expect_null(pm_scale_name(gf))
  expect_false(any(c("time.ratio", "ratio") %in% names(g$pairs)))
  # advice: robust without a cluster, cluster() in the formula, survreg robust
  adv <- function(m) advice(quiet(predictmeans(m, "ecog")))$text
  expect_match(adv(survival::coxph(S ~ ecog + age, data = d, robust = TRUE)), "per observation", all = FALSE)
  expect_match(adv(survival::coxph(S ~ ecog + age + cluster(inst), data = d)), "by inst: the hazard ratios are marginal", all = FALSE)
  expect_match(adv(survival::survreg(S ~ ecog + age, data = d, cluster = inst)), "by inst: the time ratios are marginal", all = FALSE)
  # pairs plot: with atvar, only the pairs within a level, with their own limits
  d$grp <- factor(rep(c("a", "b"), length.out = nrow(d)))
  d3 <- droplevels(d[d$ecog != "3", , drop = FALSE])
  pa <- quiet(predictmeans(survival::coxph(survival::Surv(time, status) ~ ecog * grp, data = d3),
                       "ecog:grp", atvar = "grp", adj = "none"))
  p <- autoplot(pa, type = "pairs")
  w <- pa$pairs[!is.na(pa$pairs$by), ]
  expect_equal(sort(p$data$hi), sort(exp(w$conf.high)), tolerance = 1e-10)
})

test_that("survival diagnostics: na.exclude rows, a survreg with a scale per stratum, frailty Schoenfeld panels", {
  skip_on_cran()
  skip_if_not_installed("survival")
  d <- surv_lung()
  d$age[3] <- NA
  S <- survival::Surv(d$time, d$status)
  s <- survival::survreg(S ~ ecog + age, data = d, na.action = na.exclude)
  expect_equal(nrow(pm_surv_resid(s)), nrow(d) - 1)
  expect_true(all(is.finite(pm_surv_resid(s)$lp)))
  st <- quiet(pm_check(survival::survreg(S ~ ecog + strata(sex), data = d)))
  expect_match(st$result[st$section == "Distribution"], "scale per stratum")
  expect_length(quiet(residplot(survival::survreg(S ~ ecog + strata(sex), data = d), plot = FALSE)), 1)
  fr <- survival::coxph(S ~ ecog + age + frailty(inst), data = d)
  expect_length(quiet(residplot(fr, plot = FALSE)), 2)
})

test_that("survmeans() takes a logical as a factor", {
  skip_if_not_installed("survival")
  set.seed(1)
  d <- data.frame(A = factor(rep(1:3, 40)), L = runif(120) > 0.5, x = rnorm(120))
  d$F <- factor(d$L)
  d$time <- rexp(120, exp(d$L*0.5 + 0.3*d$x))
  d$status <- rbinom(120, 1, 0.8)
  S <- survival::Surv
  fits <- list(list(survival::coxph(S(time, status) ~ A + L + x, d), survival::coxph(S(time, status) ~ A + F + x, d)),
               list(survival::survreg(S(time, status) ~ A*L + x, d), survival::survreg(S(time, status) ~ A*F + x, d)))
  cur <- function(m, term, at = NULL) {
    r <- suppressMessages(survmeans(m, term, at = at, times = c(0.2, 0.8)))
    unname(r$curves[c("surv", "conf.low", "conf.high")])
  }
  for (m in fits) {
    for (k in list(c("A", "A"), c("L", "F"), c("A:L", "A:F"))) expect_equal(cur(m[[1]], k[1]), cur(m[[2]], k[2]))
    expect_equal(cur(m[[1]], "A", list(L = TRUE)), cur(m[[2]], "A", list(F = "TRUE")))
  }
})
