oats_slopes <- function() {
  d <- as.data.frame(nlme::Oats)
  set.seed(7)
  d[-sample(nrow(d), 9), ]
}

test_that("pm_slopes() equals emmeans::emtrends() for lmer (Kenward-Roger), with Tukey pairs", {
  skip_if_not_installed("emmeans")
  d <- oats_slopes()
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = d)
  s <- pm_slopes(fm, "nitro", "Variety", adj = "tukey", df_method = "KR-expected")
  et <- emmeans::emtrends(fm, ~Variety, var = "nitro", lmer.df = "kenward-roger")
  e <- summary(et)
  i <- match(as.character(s$slopes$Variety), as.character(e$Variety))
  expect_equal(s$slopes$estimate, e$nitro.trend[i], tolerance = 1e-6)
  expect_equal(s$slopes$std.error, e$SE[i], tolerance = 1e-6)
  expect_equal(s$slopes$df, e$df[i], tolerance = 1e-6)
  ep <- summary(pairs(et))
  j <- match(paste(s$pairs$level1, "-", s$pairs$level2), as.character(ep$contrast))
  expect_equal(s$pairs$estimate, ep$estimate[j], tolerance = 1e-6)
  expect_equal(s$pairs$p.adj, ep$p.value[j], tolerance = 1e-6)
})

test_that("pm_slopes() with poly(): the slope at 'at' (central difference, exact for a quadratic)", {
  skip_if_not_installed("emmeans")
  d <- oats_slopes()
  fp <- lm(yield ~ poly(nitro, 2)*Variety + Block, data = d)
  s <- pm_slopes(fp, "nitro", "Variety", at = 0.2)
  e <- summary(emmeans::emtrends(fp, ~Variety, var = "nitro", at = list(nitro = 0.2), delta.var = 1e-7))
  i <- match(as.character(s$slopes$Variety), as.character(e$Variety))
  expect_equal(s$slopes$estimate, e$nitro.trend[i], tolerance = 1e-5)
  expect_equal(s$slopes$std.error, e$SE[i], tolerance = 1e-5)
  expect_equal(unique(s$slopes$df), df.residual(fp))
})

test_that("pm_slopes() for lme: containment uses nlme's df of the covariate terms; default Kenward-Roger as lmer", {
  d <- oats_slopes()
  fl <- nlme::lme(yield ~ nitro*Variety, random = ~1|Block/Variety, data = d)
  fm <- lme4::lmer(yield ~ nitro*Variety + (1|Block/Variety), data = d)
  expect_equal(pm_slopes(fl, "nitro", "Variety")$slopes[, c("std.error", "df")],
               pm_slopes(fm, "nitro", "Variety")$slopes[, c("std.error", "df")], tolerance = 1e-4)
  s <- pm_slopes(fl, "nitro", "Variety", df_method = "containment")
  tdf <- terms(fl$fixDF)
  expect_equal(unique(s$slopes$df), min(tdf[c("nitro", "nitro:Variety")]))
  expect_equal(nrow(s$pairs), 3)
  expect_error(pm_slopes(fl, "Variety", "Variety"), "numeric variable")
})

test_that("a slope that is not estimable is NA with advice; differences of slopes are kept", {
  data(DataExam5.2, package = "predictmeans")
  m <- lm(ht ~ site + sitemean*seedlot, DataExam5.2)        # sitemean is constant within site
  sl <- pm_slopes(m, "sitemean", "seedlot")
  expect_true(all(is.na(sl$slopes$estimate)) && !any(sl$slopes$estimable))
  expect_true("nonestimable_slopes" %in% advice(sl)$id)
  lv <- levels(DataExam5.2$seedlot)
  b <- coef(m)[paste0("sitemean:seedlot", lv[2])]                  # slope of level 2 minus level 1
  p <- sl$pairs[sl$pairs$level1 == lv[1] & sl$pairs$level2 == lv[2], ]
  expect_equal(p$estimate, -unname(b), tolerance = 1e-6)
  expect_false(anyNA(sl$pairs$estimate))
  full <- pm_slopes(lm(ht ~ sitemean*seedlot, DataExam5.2), "sitemean", "seedlot")
  expect_true(all(full$slopes$estimable) && !anyNA(full$slopes$estimate))
})

test_that("estimability of slopes does not depend on the units of the covariate; no pairs when slopes are equal by the model", {
  skip_on_cran()
  data(DataExam5.2, package = "predictmeans")
  d <- DataExam5.2
  ref <- NULL
  for (k in c(1e-3, 1, 1e4, 1e6)) {
    d$smk <- d$sitemean * k
    s <- suppressMessages(pm_slopes(lm(ht ~ site + smk*seedlot, d), "smk", "seedlot"))
    expect_false(any(s$slopes$estimable))
    if (is.null(ref)) ref <- s$pairs$estimate * k else expect_equal(s$pairs$estimate * k, ref, tolerance = 1e-6)
  }
  s0 <- suppressMessages(pm_slopes(lm(ht ~ site + sitemean + seedlot, DataExam5.2), "sitemean", "seedlot"))
  expect_null(s0$pairs)
  expect_true("slopes_equal_by_model" %in% advice(s0)$id)
})

test_that("pm_slopes(scale = 'response'): slopes of the mean equal mu * b (Poisson), p(1-p) b (logit), delta-method SEs", {
  set.seed(87)
  d <- data.frame(g = factor(rep(c("A", "B"), each = 30)), x = runif(60, 10, 30))
  d$y <- rpois(60, exp(0.5 + c(0.06, 0.10)[d$g] * d$x))
  fit <- glm(y ~ g * x, family = poisson, data = d)
  s <- pm_slopes(fit, "x", "g", at = 20, scale = "response")
  X <- model.matrix(~ g * x, data.frame(g = factor(c("A", "B")), x = 20))
  mu <- exp(drop(X %*% coef(fit)))
  S <- rbind(c(0, 0, 1, 0), c(0, 0, 1, 1))
  b <- drop(S %*% coef(fit))
  J <- mu * b * X + mu * S                                   # (exact gradient of mu(x) * slope)
  expect_equal(s$slopes$estimate, unname(mu * b), tolerance = 1e-8)
  expect_equal(s$slopes$std.error, unname(sqrt(rowSums((J %*% vcov(fit)) * J))), tolerance = 1e-6)
  Jd <- J[1, ] - J[2, ]
  expect_equal(s$pairs$estimate, unname(mu[1] * b[1] - mu[2] * b[2]), tolerance = 1e-8)
  expect_equal(s$pairs$std.error, sqrt(drop(Jd %*% vcov(fit) %*% Jd)), tolerance = 1e-6)
  expect_equal(s$settings$scale, "response")
  expect_equal(pm_slopes(fit, "x", "g")$slopes$estimate, unname(b), tolerance = 1e-8)   # (default: link scale)
  dl <- data.frame(g = d$g, x = d$x, z = rbinom(60, 1, plogis(-3 + c(0.1, 0.2)[d$g] * d$x)))
  fl <- glm(z ~ g * x, family = binomial, data = dl)
  sl <- pm_slopes(fl, "x", "g", at = 15, scale = "response")
  p <- plogis(drop(X %*% coef(fl) - 5 * S %*% coef(fl)))     # (X at x = 15)
  expect_equal(sl$slopes$estimate, unname(p * (1 - p) * drop(S %*% coef(fl))), tolerance = 1e-8)
  skip_if_not_installed("emmeans")
  e <- summary(emmeans::emtrends(fit, ~ g, var = "x", at = list(x = 20), regrid = "response"))
  expect_equal(s$slopes$estimate, e$x.trend, tolerance = 5e-3)    # (emtrends: a forward difference, ~2e-3 off)
  expect_equal(s$slopes$std.error, e$SE, tolerance = 5e-3)
})

test_that("pm_slopes(scale = 'response'): transformed response, KR df kept, identity, refusals and advice", {
  d <- oats_slopes()
  fm <- lmer(log(yield) ~ nitro * Variety + (1 | Block/Variety), data = d)
  sk <- suppressMessages(pm_slopes(fm, "nitro", "Variety", at = 0.3))
  sr <- suppressMessages(pm_slopes(fm, "nitro", "Variety", at = 0.3, scale = "response"))
  eta <- log(sr$slopes$estimate / sk$slopes$estimate)        # (h = exp: slope = exp(eta) * s)
  K <- Kmatrix(fm, "Variety", "nitro", at = 0.3)$K
  expect_equal(eta, unname(drop(K %*% fixef(fm))), tolerance = 1e-8)
  expect_equal(sr$slopes$df, sk$slopes$df)                  # (the link-scale slopes' KR df, as back-transformed means)
  expect_equal(sr$pairs$df, sk$pairs$df)
  expect_match(subset(advice(sr), id == "slopes_at_value")$text, "response scale")
  fl <- lm(yield ~ nitro * Variety, data = d)
  expect_equal(pm_slopes(fl, "nitro", "Variety", scale = "response")$slopes,
               pm_slopes(fl, "nitro", "Variety")$slopes)
  g <- glm(round(yield) ~ nitro * Variety, family = poisson, data = d)
  expect_match(subset(advice(pm_slopes(g, "nitro", "Variety")), id == "slopes_at_value")$text, "scale = \"response\"")
  skip_if_not_installed("MASS")
  d$o <- cut(d$yield, 3)
  po <- MASS::polr(o ~ nitro * Variety, data = d, Hess = TRUE)
  expect_error(pm_slopes(po, "nitro", "Variety", scale = "response"), "one response scale")
})

test_that("pm_slopes(scale = 'response') after the review: NA where the mean level is not usable, no pairs then", {
  data(DataExam5.2, package = "predictmeans")
  m <- lm(log(ht) ~ site + sitemean*seedlot, DataExam5.2)    # (slopes not estimable; on the link scale their
  s <- suppressMessages(pm_slopes(m, "sitemean", "seedlot", scale = "response"))   # differences are)
  expect_true(all(is.na(s$slopes$estimate)) && all(is.na(s$pairs$estimate)) && all(is.na(s$pairs$std.error)))
  expect_match(subset(advice(s), id == "nonestimable_slopes")$text, "none on the response scale")
  expect_equal(unique(s$slopes$scale), "response")
  expect_null(suppressMessages(pm_slopes(m, "sitemean", "seedlot"))$slopes$scale)
  # separation through the level of the mean (group A all 0), additive model: NA, and no pairs (no interaction)
  set.seed(3)
  d <- data.frame(g = factor(rep(c("A", "B", "C"), each = 30)), x = runif(90, 10, 30))
  d$z <- ifelse(d$g == "A", 0, rbinom(90, 1, plogis(-2 + 0.1 * d$x)))
  sb <- suppressWarnings(pm_slopes(glm(z ~ g + x, binomial, d), "x", "g", at = 20, scale = "response"))
  expect_true(is.na(sb$slopes$estimate[sb$slopes$g == "A"]) && all(!is.na(sb$slopes$estimate[sb$slopes$g != "A"])))
  expect_null(sb$pairs)
  expect_match(subset(advice(sb), id == "slopes_equal_by_model")$text, "level of the mean")
  # outside the back-transformation's domain: sqrt(y) with eta < 0
  d$y <- (2 + c(0.1, 0.2, 0.3)[d$g] * d$x + rnorm(90, sd = 0.3))^2
  so <- suppressMessages(pm_slopes(lm(sqrt(y) ~ g * x, d), "x", "g", at = -40, scale = "response"))
  expect_true(all(is.na(so$slopes$estimate)))
  expect_setequal(so$settings$outside_domain, c("A", "B", "C"))
  expect_match(subset(advice(so), id == "slopes_at_value")$text, "outside the values")
  expect_error(pm_slopes(lm(sqrt(y) ~ g * x, d), "x", "g", at = c(15, 20)), "one value")
})

test_that("pm_slopes(scale = 'response'): the advice says which mean (offset, typical cluster)", {
  set.seed(5)
  d <- data.frame(g = factor(rep(c("A", "B"), each = 40)), x = runif(80, 10, 30), t = runif(80, 1, 5),
                  b = factor(rep(1:8, 10)))
  d$y <- rpois(80, d$t * exp(-1 + c(0.05, 0.08)[d$g] * d$x))
  so <- pm_slopes(glm(y ~ g * x + offset(log(t)), poisson, d), "x", "g", scale = "response")
  expect_match(subset(advice(so), id == "slopes_at_value")$text, "offset at 0")
  skip_on_cran()
  sm <- suppressMessages(pm_slopes(lme4::glmer(y ~ g * x + (1 | b), family = poisson, data = d), "x", "g", scale = "response"))
  expect_match(subset(advice(sm), id == "slopes_at_value")$text, "typical cluster")
})

test_that("without a term: one slope, averaged over the factors with the weights", {
  # one covariate: its coefficient, in every output form
  f1 <- lm(dist ~ speed, cars)
  s1 <- pm_slopes(f1, "speed")
  expect_equal(unlist(s1$slopes[c("estimate", "std.error")], use.names = FALSE), coef(summary(f1))["speed", 1:2],
               tolerance = 1e-8, ignore_attr = TRUE)
  expect_null(s1$pairs)
  expect_null(s1$settings$modelterm)
  expect_output(print(s1), "Slope of 'speed'", fixed = TRUE)
  expect_match(paste(format(pm_publish(s1), "markdown"), collapse = "\n"), "speed", fixed = TRUE)
  expect_s3_class(ggplot2::autoplot(s1), "ggplot")
  expect_equal(nrow(as.data.frame(s1)), 1)
  # an interaction: the average of the groups' slopes, and the output says so
  Oats <- as.data.frame(nlme::Oats)
  fi <- lm(yield ~ nitro * Variety + Block, Oats)
  si <- pm_slopes(fi, "nitro")
  expect_equal(si$slopes$estimate, mean(pm_slopes(fi, "nitro", "Variety")$slopes$estimate), tolerance = 1e-8)
  expect_true("slopes_averaged" %in% advice(si)$id)
  expect_false("slopes_averaged" %in% advice(pm_slopes(fi, "nitro", "Variety"))$id)
  skip_if_not_installed("emmeans")
  em <- as.data.frame(suppressMessages(emmeans::emtrends(fi, ~ 1, var = "nitro")))
  expect_equal(unlist(si$slopes[c("estimate", "std.error", "df")], use.names = FALSE), unlist(em[c(2, 3, 4)], use.names = FALSE),
               tolerance = 1e-6)
})
