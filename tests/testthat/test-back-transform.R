## Back-transformation (R/back-transform.R): the response transformation in
## the formula, Box-Cox and Yeo-Johnson, the mean of the back-transformed
## response, and the Box-Cox check of pm_check().

bt_oats <- function() transform(as.data.frame(nlme::Oats), nitro = factor(nitro))

test_that("the transformation of the response in the formula is found, with its inverse", {
  y <- c(0.5, 2, 7, 30)
  chk <- function(expr, fwd) {
    inv <- pm_parse_trans(expr)
    expect_false(is.null(inv), label = deparse(expr))
    expect_equal(inv(fwd(y)), y, tolerance = 1e-10, label = deparse(expr))
  }
  chk(quote(log(y)), log)
  expect_identical(pm_parse_trans(quote(log(y))), exp)               # exp itself: ratios in the pairs
  chk(quote(log(y + 1)), function(y) log(y + 1))
  chk(quote(log(1 + y)), log1p)
  chk(quote(log(y - 0.1)), function(y) log(y - 0.1))
  chk(quote(log(y, 2)), log2)
  chk(quote(log10(y)), log10)
  chk(quote(log2(y)), log2)
  chk(quote(log1p(y)), log1p)
  chk(quote(sqrt(y)), sqrt)
  chk(quote(sqrt(y + 0.5)), function(y) sqrt(y + 0.5))
  chk(quote(y^0.25), function(y) y^0.25)
  chk(quote(I(y^2)), function(y) y^2)
  chk(quote(1/y), function(y) 1/y)
  chk(quote(100/(y + 1)), function(y) 100/(y + 1))
  chk(quote(pm_boxcox(y, 0.3)), function(y) pm_boxcox(y, 0.3))
  chk(quote(pm_boxcox(y, 0)), log)
  chk(quote(predictmeans::pm_yeojohnson(y, -0.5)), function(y) pm_yeojohnson(y, -0.5))
  p <- c(0.1, 0.4, 0.9)
  expect_equal(pm_parse_trans(quote(qlogis(p)))(qlogis(p)), p)
  expect_equal(pm_parse_trans(quote(asin(sqrt(p))))(asin(sqrt(p))), p)
  # not transformations of one response
  for (e in list(quote(y), quote(cbind(a, b)), quote(log(y/x)), quote(y^x), quote(scale(y)), quote(log(y) + 1)))
    expect_null(pm_parse_trans(e), label = deparse(e))
  # Yeo-Johnson takes zero and negative values
  v <- c(-3, -0.5, 0, 0.5, 4)
  for (l in c(-1, 0, 0.5, 1, 2, 2.5)) expect_equal(pm_yeojohnson_inv(l)(pm_yeojohnson(v, l)), v, tolerance = 1e-10)
  expect_equal(pm_yeojohnson(v, 1), v)
  expect_error(pm_boxcox(c(1, 0), 0.5), "positive")
})

test_that("predictmeans() back-transforms a transformed response by default; trans = I keeps the model scale", {
  O <- bt_oats()
  m <- lm(log(yield) ~ Block + nitro, data = O)
  expect_message(r <- predictmeans(m, "nitro", adj = "none"), "The response is log\\(yield\\)")
  expect_equal(r$means$response, exp(r$means$estimate))
  expect_true("Bk_Mean" %in% names(r$mean_table$Table))
  expect_true("ratio" %in% names(r$pairs))                              # differences of logs as ratios
  expect_identical(r$settings$back_transform$estimate,
                   "median of yield for one observation (also the geometric mean); bias_adjust = TRUE gives the mean")
  expect_match(r$settings$back_transform$by, "inverse of log\\(yield\\)")
  # the same as giving trans
  r2 <- predictmeans(m, "nitro", adj = "none", trans = exp)
  expect_equal(r$means, r2$means)
  expect_silent(r0 <- predictmeans(m, "nitro", trans = I))
  expect_null(r0$means$response)
  expect_null(r0$settings$back_transform)
  # an offset in the formula; other transformations
  r1 <- suppressMessages(predictmeans(lm(log(yield + 10) ~ Block + nitro, data = O), "nitro"))
  expect_equal(r1$means$response, exp(r1$means$estimate) - 10)
  rs <- suppressMessages(predictmeans(lm(sqrt(yield) ~ Block + nitro, data = O), "nitro"))
  expect_equal(rs$means$response, rs$means$estimate^2)
  rb <- suppressMessages(predictmeans(lm(pm_boxcox(yield, 0.3) ~ Block + nitro, data = O), "nitro"))
  expect_equal(rb$means$response, (0.3*rb$means$estimate + 1)^(1/0.3))
  # an untransformed response, and a link: as before
  expect_silent(ru <- predictmeans(lm(yield ~ Block + nitro, data = O), "nitro"))
  expect_null(ru$means$response)
  # mixed model, and covariatemeans()
  rl <- suppressMessages(predictmeans(lme4::lmer(log(yield) ~ nitro + (1 | Block), data = O), "nitro"))
  expect_equal(rl$means$response, exp(rl$means$estimate))
  O$nit <- as.numeric(as.character(O$nitro))
  expect_message(cm <- covariatemeans(lm(log(yield) ~ nit * Variety, data = O), "Variety", covariate = "nit", plot = FALSE),
                 "back-transformed")
  # the back-transformed fitted values (1.x: exp(fitted + SE/2)): between the limits, at their geometric mean
  mfit <- lm(log(yield) ~ nit * Variety, data = O)
  nd <- data.frame(nit = cm$pred_df$xvar, Variety = cm$pred_df$Variety)
  expect_equal(cm$pred_df$Mean, unname(exp(predict(mfit, nd))), tolerance = 1e-8)
  expect_equal(cm$pred_df$Mean, sqrt(cm$pred_df$LL*cm$pred_df$UL), tolerance = 1e-8)
})

test_that("bias_adjust gives the mean of the back-transformed response: exact for log and sqrt", {
  O <- bt_oats()
  ml <- lm(log(yield) ~ Block + nitro, data = O)
  s2 <- sigma(ml)^2
  r <- suppressMessages(predictmeans(ml, "nitro", bias_adjust = TRUE))
  expect_equal(r$means$response, exp(r$means$estimate + s2/2), tolerance = 1e-9)
  expect_equal(r$means$response.std.error, exp(r$means$estimate + s2/2)*r$means$std.error, tolerance = 1e-9)
  expect_identical(r$settings$back_transform$estimate, "mean (bias adjusted)")
  ms <- lm(sqrt(yield) ~ Block + nitro, data = O)
  rs <- suppressMessages(predictmeans(ms, "nitro", bias_adjust = TRUE))
  expect_equal(rs$means$response, rs$means$estimate^2 + sigma(ms)^2, tolerance = 1e-9)
  # Gauss-Hermite: E f(Z) for a standard normal Z
  gh <- pm_gauss_hermite()
  expect_equal(sum(gh$w), 1)
  expect_equal(sum(gh$w*gh$z^4), 3, tolerance = 1e-10)
  expect_equal(sum(gh$w*exp(1.5*gh$z)), exp(1.5^2/2), tolerance = 1e-10)
  # a logit with a large random effect: the integral, where the second-order formula is off
  eta <- c(-1, 0.3); s <- 1.2
  bf <- pm_back_funs(stats::plogis, stats::plogis, NULL, FALSE)
  exact <- pm_bias_funs(bf, s^2)$h(eta)
  truth <- sapply(eta, function(e) integrate(function(z) plogis(e + s*z)*dnorm(z), -Inf, Inf)$value)
  expect_equal(exact, truth, tolerance = 1e-6)
  expect_gt(max(abs(pm_bias_funs(bf, s^2, "taylor")$h(eta) - truth)), 0.005)
  # a reciprocal near zero has no finite mean: a stop (the second-order formula only when asked)
  bfr <- pm_back_funs(function(x) 1/x, function(x) 1/x, NULL, FALSE)
  expect_error(pm_bias_funs(bfr, 4)$h(0.5), "does not exist")
  expect_true(is.finite(pm_bias_funs(bfr, 4, "taylor")$h(0.5)))
})

test_that("summary() says what the back-transformed means are", {
  O <- bt_oats()
  out <- function(m, ...) capture.output(print(summary(suppressMessages(predictmeans(m, "nitro", ...)))))
  o <- out(lm(log(yield) ~ Block + nitro, data = O))
  expect_true(any(grepl("'response' is the median of yield for one observation (also the geometric mean)", o, fixed = TRUE)))
  # the median is that of a cell; the means over Block average the cells on the log scale (said in one line)
  expect_true(any(grepl("Over Block: the cells are averaged on the log(yield) scale, then back-transformed", o, fixed = TRUE)))
  O$cnt <- round(O$yield/10)
  expect_true(any(grepl("the inverse link: 'response' is the mean\\.", out(glm(cnt ~ Block + nitro, poisson, data = O)))))
  gm <- suppressMessages(lme4::glmer(cnt ~ nitro + (1 | Block), poisson, data = O))
  expect_true(any(grepl("'response' is the typical cluster", out(gm))))
  expect_true(any(grepl("'response' is the mean \\(bias adjusted\\)", out(gm, bias_adjust = TRUE))))
})

test_that("pm_check() gives the Box-Cox power the residuals suggest", {
  skip_on_cran()
  set.seed(2)
  d <- data.frame(A = factor(rep(1:4, each = 15)))
  d$y <- exp(1 + 0.3*as.numeric(d$A) + rnorm(60, sd = 0.5))
  m <- lm(y ~ A, d)
  bc <- pm_boxcox_profile(m)
  ref <- MASS::boxcox(y ~ A, data = d, lambda = seq(-3, 3, 0.01), plotit = FALSE)
  expect_equal(bc$lambda, ref$x[which.max(ref$y)])
  expect_equal(c(bc$lower, bc$upper), range(ref$x[ref$y > max(ref$y) - qchisq(0.95, 1)/2]), tolerance = 0.011)
  expect_identical(bc$name, "log(y)")
  pc <- pm_check(m)
  row <- pc[pc$check == "Transformation of the response (Box-Cox)", ]
  expect_true(row$look)
  expect_match(row$note, "log\\(y\\) is within the interval")
  # no transformation needed, a transformed response, a glm: no flag or no row
  O <- bt_oats()
  p0 <- pm_check(lm(yield ~ Block + nitro, data = O))
  expect_false(p0$look[p0$check == "Transformation of the response (Box-Cox)"])
  expect_null(pm_boxcox_profile(lm(log(yield) ~ Block + nitro, data = O)))
  expect_null(pm_boxcox_profile(glm(round(yield) ~ nitro, poisson, data = O)))
})

test_that("covariatemeans(contr = ): the difference between two lines with its own band", {
  O <- as.data.frame(nlme::Oats)
  fm <- lm(yield ~ Block + nitro * Variety, data = O)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  r <- covariatemeans(fm, "Variety", covariate = "nitro", contr = c("Golden Rain", "Victory"), at = c(0, 0.3, 0.6))
  expect_s3_class(r$plt, "ggplot")
  b <- coef(fm)
  # Golden Rain is the first level: the difference is -(Victory + nitro x Variety Victory)
  expect_equal(r$pred_df$diff, -(b[["VarietyVictory"]] + c(0, 0.3, 0.6)*b[["nitro:VarietyVictory"]]), tolerance = 1e-10)
  L <- matrix(0, 3, length(b), dimnames = list(NULL, names(b)))
  L[, "VarietyVictory"] <- -1; L[, "nitro:VarietyVictory"] <- -c(0, 0.3, 0.6)
  expect_equal(r$pred_df$ses, sqrt(diag(L %*% vcov(fm) %*% t(L))), tolerance = 1e-10)
  expect_equal(r$pred_df$UL - r$pred_df$diff, qt(0.975, df.residual(fm))*r$pred_df$ses, tolerance = 1e-10)
  # by number, and a log response gives ratios
  r2 <- covariatemeans(fm, "Variety", covariate = "nitro", contr = c(1, 3), at = c(0, 0.3, 0.6))
  expect_equal(r2$pred_df, r$pred_df)
  rl <- covariatemeans(lm(log(yield) ~ Block + nitro * Variety, data = O), "Variety", covariate = "nitro", contr = c(1, 3),
                       at = c(0, 0.6))
  expect_equal(rl$pred_df$ratio, exp(rl$pred_df$diff))
  expect_error(covariatemeans(fm, "Variety", covariate = "nitro", contr = c(1, 1)), "two different levels")
  expect_error(covariatemeans(fm, "Variety", covariate = "nitro", contr = "Golden"), "two levels")
})

test_that("covariatemeans(contr = ) for GLMs and GLMMs: both scales equal emmeans; no aov with Error()", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  skip_if_not_installed("emmeans")
  set.seed(1)
  d <- expand.grid(A = factor(c("a1", "a2", "a3")), Blk = factor(1:8), r = 1:4)
  d$x <- runif(nrow(d), 0, 2); u <- rnorm(8, sd = 0.5)
  d$cnt <- rpois(nrow(d), exp(0.2 + 0.3*as.numeric(d$A) + 0.4*d$x + u[d$Blk]))
  d$bin <- rbinom(nrow(d), 1, plogis(-1 + 0.5*as.numeric(d$A) + 0.6*d$x + u[d$Blk]))
  d$y <- rnorm(nrow(d)) + u[d$Blk]
  # (overdispersed for nbinom2: in Poisson counts its dispersion ends at its limit, where glmmTMB's vcov(), so emmeans,
  # holds rounding error that predictmeans leaves out)
  d$nb <- rnbinom(nrow(d), mu = exp(0.2 + 0.3*as.numeric(d$A) + 0.4*d$x + u[d$Blk]), size = 2)
  xs <- c(0.2, 1, 1.8)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  mods <- list(glm(cnt ~ A * x, poisson, d), glm(bin ~ A * x, binomial, d),
               suppressMessages(lme4::glmer(cnt ~ A * x + (1 | Blk), d, family = poisson)),
               suppressMessages(lme4::glmer(bin ~ A * x + (1 | Blk), d, family = binomial)),
               glmmTMB::glmmTMB(nb ~ A * x + (1 | Blk), d, family = glmmTMB::nbinom2))
  expect_false(pm_tmb_disp_limit(mods[[5]])$reached)
  for (m in mods) {
    r <- suppressMessages(covariatemeans(m, "A", covariate = "x", contr = c(1, 3), at = xs))
    p <- r$pred_df
    rownames(p) <- NULL
    eg <- emmeans::emmeans(m, ~ A | x, at = list(x = xs), data = d)
    el <- as.data.frame(pairs(eg)); el <- el[el$contrast == "a1 - a3", ]
    er <- as.data.frame(pairs(emmeans::regrid(eg, transform = "response"))); er <- er[er$contrast == "a1 - a3", ]
    lab <- class(m)[1]
    expect_equal(p$diff, el$estimate, tolerance = 1e-8, label = lab)
    expect_equal(p$ses, el$SE, tolerance = 1e-6, label = lab)
    expect_equal(p$response.diff, er$estimate, tolerance = 1e-8, label = lab)
    expect_equal(p$response.ses, er$SE, tolerance = 1e-6, label = lab)
    # the limits: not emmeans' estimate +- t SE, but the extremes over the confidence region of the two curves
    K <- Kmatrix(m, "A", covariate = c(x = xs[2]))$K[c(1, 3), ]
    V <- vcov(m)
    b <- if (is.list(V)) fixef(m)$cond else if (isS4(m)) fixef(m) else coef(m)
    if (is.list(V)) V <- V$cond
    expect_equal(unlist(p[2, c("response.LL", "response.UL")], use.names = FALSE),
                 ellipse_limits(K, b, V, stats::family(m)$linkinv, qt(0.975, p$Df[2])), tolerance = 1e-6, label = lab)
    expect_equal(p$response.includes0, p$includes0)
    # a log link: ratios; a logit link: odds ratios; never the back-transformed limits of the difference
    if (stats::family(m)$link == "log") expect_equal(p$ratio.UL, exp(p$UL)) else expect_equal(p$odds.ratio, exp(p$diff))
    # the plot: the model scale as a ratio or an odds ratio (default); the response scale when asked
    expect_equal(ggplot2::layer_data(r$plt, 3)$y, log10(exp(p$diff)))
    rr <- suppressMessages(covariatemeans(m, "A", covariate = "x", contr = c(1, 3), at = xs, contr_scale = "response"))
    expect_equal(ggplot2::layer_data(rr$plt, 3)$y, p$response.diff)
    expect_equal(rr$pred_df[names(p)], p, ignore_attr = TRUE)
  }
  # trans = I: the model scale only
  pI <- suppressMessages(covariatemeans(mods[[3]], "A", covariate = "x", contr = c(1, 3), at = xs, trans = I))
  expect_null(pI$pred_df$response.diff)
  expect_equal(ggplot2::layer_data(pI$plt, 3)$y, pI$pred_df$diff)
})

test_that("an aov model with Error() and a covariate: covariatemeans() by strata equals the mixed model", {
  skip_on_cran()
  # repeated measures over time, one baseline covariate per subject
  set.seed(4)
  my <- expand.grid(time = factor(1:4), subject = factor(1:24))
  my$group <- factor(rep(c("ctl", "trt"), each = 48))
  my$baseline <- rnorm(24, 10, 2)[my$subject]
  my$y <- 5 + 0.6*my$baseline + (my$group == "trt")*as.numeric(my$time)*0.4 + rnorm(24)[my$subject] + rnorm(96, sd = 0.7)
  ma <- aov(y ~ baseline + group * time + Error(subject / time), data = my)
  ml <- lme4::lmer(y ~ baseline + group * time + (1 | subject), data = my)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  xs <- c(8, 10, 12)
  f <- function(m, ...) suppressWarnings(suppressMessages(covariatemeans(m, "group", covariate = "baseline", at = xs, ...)))$pred_df
  a <- f(ma); l <- f(ml)
  expect_equal(a[c("Mean", "ses", "LL", "UL")], l[c("Mean", "ses", "LL", "UL")], tolerance = 1e-4)
  ac <- f(ma, contr = c(1, 2)); lc <- f(ml, contr = c(1, 2))
  expect_equal(ac[c("diff", "ses", "Df", "LL", "UL")], lc[c("diff", "ses", "Df", "LL", "UL")], tolerance = 1e-4)
  expect_equal(unique(round(ac$Df)), 21)                       # the subject stratum: 24 - 2 groups - 1 covariate
  # predictmeans() at a chosen baseline
  pa <- suppressMessages(predictmeans(ma, "group", covariate = list(baseline = 12)))$means
  pl <- suppressMessages(predictmeans(ml, "group", covariate = list(baseline = 12)))$means
  expect_equal(pa[c("estimate", "std.error")], pl[c("estimate", "std.error")], tolerance = 1e-4)
})

test_that("covariatemeans(contr = ): simultaneous band, joint test and the range where the lines differ", {
  set.seed(1)
  d <- data.frame(A = gl(3, 40, labels = c("a1", "a2", "a3")), x = runif(120, 0, 2))
  d$cnt <- rpois(120, exp(1 + 0.6*d$x*(d$A == "a3") + 0.2*d$x))
  g <- glm(cnt ~ A*x, poisson, d)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  xs <- seq(0, 2, 0.02)
  rp <- covariatemeans(g, "A", covariate = "x", contr = c(3, 1), at = xs)
  expect_output(print(rp), "Difference a3 - a1")
  expect_output(print(rp), "They differ (pointwise limits) for x: ", fixed = TRUE)
  rs <- suppressMessages(covariatemeans(g, "A", covariate = "x", contr = c(3, 1), at = xs, band = "simultaneous"))
  # pointwise: z; simultaneous: Scheffe with rank 2 (Working-Hotelling), wider
  expect_equal((rp$pred_df$UL - rp$pred_df$diff)/rp$pred_df$ses, rep(qnorm(0.975), length(xs)), tolerance = 1e-8)
  expect_equal((rs$pred_df$UL - rs$pred_df$diff)/rs$pred_df$ses, rep(sqrt(qchisq(0.95, 2)), length(xs)), tolerance = 1e-8)
  # the significant values are those whose band leaves out zero; fewer with the simultaneous band
  expect_equal(rs$pred_df$significant, rs$pred_df$LL > 0 | rs$pred_df$UL < 0)
  expect_true(all(rp$pred_df$significant[rs$pred_df$significant]))
  expect_lt(sum(rs$pred_df$significant), sum(rp$pred_df$significant))
  expect_equal(rs$significant$from, min(xs[rs$pred_df$significant]))
  expect_equal(rs$significant$direction, ">")
  # the ratio limits leave out 1 exactly where the difference's leave out 0
  expect_equal(rs$pred_df$ratio.LL > 1 | rs$pred_df$ratio.UL < 1, rs$pred_df$significant)
  # indicator columns: each set of limits includes no difference (0, or 1 for a ratio) or not
  expect_equal(rs$pred_df$includes0, rs$pred_df$LL <= 0 & rs$pred_df$UL >= 0)
  expect_equal(rs$pred_df$ratio.includes1, rs$pred_df$ratio.LL <= 1 & rs$pred_df$ratio.UL >= 1)
  expect_equal(rs$pred_df$response.includes0, rs$pred_df$response.LL <= 0 & rs$pred_df$response.UL >= 0)
  expect_equal(rs$pred_df$significant, !rs$pred_df$includes0)
  # the joint test: the Wald test that level and slope differences are both zero
  b <- coef(g); L <- rbind(c(0, 0, 1, 0, 0, 0), c(0, 0, 0, 0, 0, 1))
  w <- drop(t(L %*% b) %*% solve(L %*% vcov(g) %*% t(L)) %*% (L %*% b))
  expect_equal(rp$test[["F"]], w/2, tolerance = 1e-8)
  expect_equal(rp$test[["numDF"]], 2)
  expect_equal(rp$test[["p.value"]], pchisq(w, 2, lower.tail = FALSE), tolerance = 1e-6)
  # the Scheffe band and the joint test agree: no significant value when the test is not significant
  O <- as.data.frame(nlme::Oats)
  fm <- lm(yield ~ Block + nitro*Variety, data = O)
  ro <- covariatemeans(fm, "Variety", covariate = "nitro", contr = c(1, 3), band = "simultaneous")
  expect_output(print(ro), "simultaneous band include 0 \\(no difference\\)")
  expect_gt(ro$test[["p.value"]], 0.05)
  expect_equal(nrow(ro$significant), 0)
  expect_equal(anova(lm(yield ~ Block + nitro + I(Variety == "Marvellous") + I(Variety == "Marvellous"):nitro, O), fm)$F[2],
               ro$test[["F"]], tolerance = 1e-8)
})

test_that("covariatemeans(bias_adjust = ): the mean of the response, as predictmeans()", {
  skip_on_cran()
  O <- as.data.frame(nlme::Oats)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  cm <- function(...) suppressMessages(covariatemeans(...))
  # a log response: the factor exp(sigma^2/2), on the line and on its limits
  ml <- lm(log(yield) ~ Block + nitro*Variety, O)
  a <- cm(ml, "Variety", covariate = "nitro", at = c(0, 0.3))$pred_df
  b <- cm(ml, "Variety", covariate = "nitro", at = c(0, 0.3), bias_adjust = TRUE)$pred_df
  f <- exp(sigma(ml)^2/2)
  expect_equal(b$Mean, a$Mean*f, tolerance = 1e-8)
  expect_equal(b$LL, a$LL*f, tolerance = 1e-8)
  pm <- suppressMessages(predictmeans(ml, "Variety", covariate = c(nitro = 0.3), bias_adjust = TRUE, plot = FALSE))
  expect_equal(b$Mean[b$xvar == 0.3], pm$means$response, tolerance = 1e-8)
  # a square root in a mixed model: + the total variance; "taylor" is exact for a square
  mm <- lme4::lmer(sqrt(yield) ~ nitro*Variety + (1 | Block), O)
  a <- cm(mm, "Variety", covariate = "nitro", at = 0.3)$pred_df
  b <- cm(mm, "Variety", covariate = "nitro", at = 0.3, bias_adjust = TRUE)$pred_df
  v <- sum(as.data.frame(lme4::VarCorr(mm))$vcov)
  expect_equal(b$Mean - a$Mean, rep(v, 3), tolerance = 1e-6)
  expect_equal(cm(mm, "Variety", covariate = "nitro", at = 0.3, bias_adjust = "taylor")$pred_df$Mean, b$Mean,
               tolerance = 1e-5)
  # 'sigma' given
  expect_equal(cm(ml, "Variety", covariate = "nitro", at = 0.3, bias_adjust = TRUE, sigma = 0.5)$pred_df$Mean,
               a0 <- cm(ml, "Variety", covariate = "nitro", at = 0.3)$pred_df$Mean*exp(0.125), tolerance = 1e-8)
  # a Poisson GLMM: the population mean, exp(random-intercept variance/2) above the typical cluster;
  # the response-scale difference of contr is that of the adjusted lines
  set.seed(2)
  d <- data.frame(A = gl(2, 60), x = runif(120, 0, 2), g = gl(12, 10))
  d$y <- rpois(120, exp(1 + 0.4*d$x*(d$A == 2) + rnorm(12, 0, 0.5)[d$g]))
  gm <- lme4::glmer(y ~ A*x + (1 | g), d, family = poisson)
  a <- cm(gm, "A", covariate = "x", at = c(0.5, 1))$pred_df
  b <- cm(gm, "A", covariate = "x", at = c(0.5, 1), bias_adjust = TRUE)$pred_df
  expect_equal(b$Mean/a$Mean, rep(exp(as.data.frame(lme4::VarCorr(gm))$vcov/2), 4), tolerance = 1e-6)
  r <- cm(gm, "A", covariate = "x", at = c(0.5, 1), contr = c(2, 1), bias_adjust = TRUE)$pred_df
  expect_equal(r$response.diff, b$Mean[3:4] - b$Mean[1:2], tolerance = 1e-8)
  r0 <- cm(gm, "A", covariate = "x", at = c(0.5, 1), contr = c(2, 1))$pred_df
  expect_equal(r$ratio, r0$ratio)                       # the ratio and the test do not change
  expect_equal(r$significant, r0$significant)
  # nothing to adjust: a warning; a wrong value: an error
  expect_warning(cm(lm(yield ~ nitro*Variety, O), "Variety", covariate = "nitro", bias_adjust = TRUE), "ignored")
  expect_error(cm(ml, "Variety", covariate = "nitro", bias_adjust = "yes"), "TRUE, FALSE")
  # aov with Error(): the stratum variance components
  fa <- aov(log(yield) ~ nitro*Variety + Error(Block/Variety), O)
  ba <- cm(fa, "Variety", covariate = "nitro", at = 0.3, bias_adjust = TRUE)$pred_df$Mean
  bl <- cm(lme4::lmer(log(yield) ~ nitro*Variety + (1 | Block/Variety), O), "Variety", covariate = "nitro",
           at = 0.3, bias_adjust = TRUE)$pred_df$Mean
  expect_equal(ba, bl, tolerance = 1e-3)
})

test_that("covariatemeans(contr = ) for lmer: the Kenward-Roger covariance and df of the contrast, as emmeans", {
  skip_if_not_installed("emmeans")
  skip_if_not_installed("pbkrtest")
  O <- as.data.frame(nlme::Oats)
  fm <- lme4::lmer(yield ~ nitro*Variety + (1 | Block/Variety), O)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  xs <- c(0, 0.3, 0.6)
  r <- suppressMessages(covariatemeans(fm, "Variety", covariate = "nitro", contr = c("Golden Rain", "Victory"),
                                       at = xs))$pred_df
  e <- as.data.frame(pairs(emmeans::emmeans(fm, ~ Variety | nitro, at = list(nitro = xs))))
  e <- e[e$contrast == "Golden Rain - Victory", ]
  expect_equal(r$diff, e$estimate, tolerance = 1e-8)
  expect_equal(r$ses, e$SE, tolerance = 1e-5)
  expect_equal(r$Df, e$df, tolerance = 1e-3)
  expect_equal(r$UL - r$diff, qt(0.975, r$Df)*r$ses, tolerance = 1e-10)
  # the SE of the difference is not sqrt(SE_a^2 + SE_b^2): the lines share the block effects
  m <- suppressMessages(covariatemeans(fm, "Variety", covariate = "nitro", at = xs))$pred_df
  sa <- m$ses[m$Variety == "Golden Rain"]; sb <- m$ses[m$Variety == "Victory"]
  expect_true(all(r$ses < sqrt(sa^2 + sb^2)))
})

test_that("a user's trans is used for models with a link (as covariatemeans()), with a message; trans = I keeps the link scale", {
  set.seed(3307)
  d <- data.frame(g = gl(3, 20))
  d$y <- rpois(60, c(3, 2.8, 3)[d$g])
  fp <- glm(y ~ g, poisson, d)
  r0 <- predictmeans(fp, "g")
  expect_equal(r0$means$response, exp(r0$means$estimate))
  expect_snapshot(r1 <- predictmeans(fp, "g", trans = function(x) x^2))
  expect_equal(r1$means$response, r0$means$estimate^2)
  expect_equal(r1$means$response.std.error, abs(2 * r0$means$estimate) * r0$means$std.error, tolerance = 1e-5)
  expect_match(r1$settings$back_transform$estimate, "user's 'trans'")
  rI <- predictmeans(fp, "g", trans = I)
  expect_null(rI$means$response)
  expect_equal(rI$means$estimate, r0$means$estimate)
  # the same rule as covariatemeans()
  expect_identical(predictmeans:::pm_cov_back(fp, I)$h, NULL)
})

test_that("bias_adjust: one rule for predictmeans() and covariatemeans() (pm_bias_setup())", {
  expect_snapshot(predictmeans:::pm_bias_setup("yes", NULL, NULL, TRUE), error = TRUE)
  expect_identical(predictmeans:::pm_bias_setup(FALSE, NULL, NULL, TRUE)$s2, 0)
  expect_identical(predictmeans:::pm_bias_setup(TRUE, 0.3, NULL, TRUE), list(on = TRUE, method = "exact", s2 = 0.09, terms = NULL))
  expect_identical(predictmeans:::pm_bias_setup("taylor", 0.3, NULL, TRUE)$method, "taylor")
  # aov() with Error(), unbalanced: the sum of the stratum components, unrounded
  # (before 2.0.0 predictmeans() used the carrier lm's residual variance, 0.0427 here)
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  set.seed(9071)
  O2 <- Oats[-sample(nrow(Oats), 6), ]
  fa <- aov(log(yield) ~ nitro * Variety + Error(Block/Variety), O2)
  vc <- predictmeans:::pm_vc_aov_est(fa)
  s2 <- sum(pmax(vc$est, 0))
  expect_equal(s2, sum(pmax(suppressMessages(varcomp(fa))$vcov, 0)), tolerance = 1e-3)
  p <- suppressMessages(predictmeans(fa, "nitro", bias_adjust = TRUE))
  expect_equal(p$settings$bias_adjust^2, s2)
  car <- predictmeans:::pm_aov_carrier(fa)
  cb <- predictmeans:::pm_cov_back(car, NULL, bias_adjust = TRUE)
  eta <- p$means$estimate
  expect_equal(cb$h(eta), p$means$response, tolerance = 1e-8)
})

test_that("bias_adjust: the exact mean is found for any SD and stays a probability (review-semireg-2 B)", {
  ref <- function(h, x, s) vapply(x, function(e) stats::integrate(function(z) h(e + s*z) * stats::dnorm(z),
                                                                  -Inf, Inf, rel.tol = 1e-12)$value, 0)
  x <- c(-3, 0, 0.86, 3)
  for (s in c(0.3, 5, 20)) {                      # (two Gauss-Hermite rules disagree for s = 5, 20: integrate())
    m <- pm_normal_mean(stats::plogis, s, "mean")(x)
    expect_equal(m, ref(stats::plogis, x, s), tolerance = 1e-10)
    expect_true(all(m > 0 & m < 1))
  }
  expect_equal(pm_normal_mean(stats::pnorm, 5, "mean")(x), stats::pnorm(x/sqrt(26)), tolerance = 1e-10)
  expect_equal(pm_normal_mean(exp, 1, "mean")(x), exp(x + 0.5), tolerance = 1e-10)
  expect_identical(pm_normal_mean(exp, 1, "mean")(c(NA, 0))[1], NA_real_)
  # no mean: a pole or a domain left within the random variation; the approximation only when asked
  expect_error(pm_normal_mean(function(e) 1/e, 1, "mean")(0.5), "does not exist.*bias_adjust = \"taylor\"")
  # however far the pole (before: numbers at 2 and 5 SDs), also an even pole; a domain left
  for (e in c(2, 5)) expect_error(pm_normal_mean(function(v) 1/v, 1, "mean")(e), "does not exist")
  expect_error(pm_normal_mean(function(v) 1/v^2, 0.5, "mean")(3), "does not exist")
  expect_error(pm_normal_mean(sqrt, 1, "mean")(2), "does not exist")
  # a wide SD on the log scale: the mass near z = s (before: "does not exist" from s = 6, 10^x from s = 3)
  for (s in c(6, 8, 12)) expect_equal(pm_normal_mean(exp, s, "mean")(0), exp(s^2/2), tolerance = 1e-10)
  expect_equal(pm_normal_mean(function(v) 10^v, 3, "mean")(0), exp((3*log(10))^2/2), tolerance = 1e-10)
  # the reported case: a binomial smooth, sigma = 5 gave -0.36 (the second-order formula used silently)
  skip_on_cran()
  set.seed(3)
  d <- data.frame(x = seq(0, 1, length = 120))
  d$z <- rbinom(120, 1, plogis(sin(3*d$x)))
  fb <- suppressMessages(semireg(z ~ s(x), family = binomial, data = d))
  r <- semipred(fb, covariate = "x", at = c(.2, .5, .8), bias_adjust = TRUE, sigma = 5, unconditional = FALSE)
  expect_equal(r$means$response, ref(stats::plogis, r$means$estimate, 5), tolerance = 1e-8)
  expect_true(all(r$means$response > 0 & r$means$response < 1))
})

## Outside review of 2026-12-10, F04: the transformation is known by what it is, its limits are the image of
## the model-scale interval (clipped to the domain, ordered, none through a pole), the same in every table.
test_that("sqrt(y) with means at the fixed point 1 is still back-transformed, with bias_adjust", {
  d <- data.frame(group = factor(rep(c("a", "b"), each = 4)), y = rep(c(0.25, 2.25), 4))
  m <- lm(sqrt(y) ~ group, data = d)
  pm <- suppressMessages(predictmeans(m, "group", bias_adjust = TRUE))
  expect_equal(pm$means$response, rep(1 + sigma(m)^2, 2), tolerance = 1e-10)       # E (eta + e)^2
  expect_equal(pm$means$response.conf.low, pm$means$conf.low^2 + sigma(m)^2, tolerance = 1e-10)
  expect_true("Bk_Mean" %in% names(pm$mean_table))                                  # (the legacy table too)
})

test_that("a sqrt-scale interval through 0 is clipped at 0 before squaring", {
  d <- data.frame(group = factor(rep(c("a", "b"), each = 2)), y = rep(c(0.01, 4), 2))
  pm <- suppressMessages(predictmeans(lm(sqrt(y) ~ group, data = d), "group"))
  mm <- pm$means
  expect_true(all(mm$conf.low < 0))
  expect_equal(mm$response.conf.low, c(0, 0))
  expect_equal(mm$response.conf.high, mm$conf.high^2, tolerance = 1e-10)
  expect_true(all(mm$response >= mm$response.conf.low & mm$response <= mm$response.conf.high))
  bk <- pm$mean_table[, grep("^Bk_", names(pm$mean_table))]
  expect_equal(unname(bk[, 2]), round(mm$response.conf.low, 4))
  expect_equal(unname(bk[, 3]), round(mm$response.conf.high, 4))
})

test_that("1/y: the legacy table and $means give the same ordered limits; none through the pole", {
  d <- data.frame(group = factor(rep(c("a", "b"), each = 4)), y = 1/c(1.8, 1.9, 2.1, 2.2, 2.8, 2.9, 3.1, 3.2))
  pm <- suppressMessages(predictmeans(lm(I(1/y) ~ group, data = d), "group"))
  bk <- pm$mean_table[, grep("^Bk_", names(pm$mean_table))]
  expect_true(all(bk[, 2] <= bk[, 3]))
  expect_equal(unname(bk[, 2]), round(pm$means$response.conf.low, 4))
  expect_equal(unname(bk[, 3]), round(pm$means$response.conf.high, 4))
  # an interval of 1/y through 0: the response-scale set is not an interval
  d2 <- data.frame(group = factor(rep(c("a", "b"), each = 4)), y = c(-1, 2, -0.5, 4, 1, 1.2, 0.9, 1.1))
  suppressMessages(expect_message(pm2 <- predictmeans(lm(I(1/y) ~ group, data = d2), "group"),
                                  "not monotone over their interval"))
  i <- pm2$means$conf.low < 0 & pm2$means$conf.high > 0
  expect_true(any(i))
  expect_true(all(is.na(pm2$means$response.conf.low[i])))
  expect_true(all(!is.na(pm2$means$response.conf.low[!i])))
})

test_that("pm_back_ci(): ordered, clipped to the domain, NA through a pole or around a turning point", {
  sq <- pm_parse_trans(quote(sqrt(y)))
  expect_equal(pm_back_ci(sq, c(-1, 1), c(2, 3)), list(low = c(0, 1), high = c(4, 9)))
  rc <- pm_parse_trans(quote(1/y))
  expect_equal(pm_back_ci(rc, 2, 4), list(low = 0.25, high = 0.5))
  expect_message(r <- pm_back_ci(rc, -1, 4), "monotone")
  expect_true(is.na(r$low) && is.na(r$high))
  # a user's trans that turns inside the interval: the estimate is outside h of the limits
  expect_message(r <- pm_back_ci(function(x) x^2, -2, 3, est = 0), "monotone")
  expect_true(is.na(r$low))
  # y^0.5 is sqrt(y): the same inverse and limits
  p5 <- pm_parse_trans(quote(y^0.5))
  expect_equal(pm_back_ci(p5, c(-1, 1), c(2, 3)), pm_back_ci(sq, c(-1, 1), c(2, 3)))
})

test_that("covariatemeans(): sqrt-scale limits of a line through 0 are clipped the same way", {
  set.seed(4)
  d <- data.frame(x = rep(1:8, 2), g = factor(rep(c("a", "b"), each = 8)))
  d$y <- pmax(2 - 0.25*d$x + rnorm(16, sd = 0.3), 0)^2
  cm <- suppressMessages(covariatemeans(lm(sqrt(y) ~ g + x, data = d), "g", covariate = "x", plot = FALSE))
  cd <- as.data.frame(cm)
  i <- cd$conf.low < 0
  expect_true(any(i))
  expect_equal(cd$response.conf.low[i], rep(0, sum(i)))
  expect_true(all(cd$response.conf.low <= cd$response & cd$response <= cd$response.conf.high))
})

## Rule 1 review 2026-12-10: one rule for the response scale in every route and for every spelling of a model
test_that("odd powers, Box-Cox with an integer 1/lambda, link domains and intervals outside the domain", {
  set.seed(1)
  # y^-1 and 1/y are the same model, also with a negative group (no crash on infinite limits)
  d <- data.frame(A = factor(rep(c("a", "b"), each = 6)), y = c(rnorm(6, -2, 0.2), rnorm(6, 3, 0.3)))
  r1 <- quiet(predictmeans(lm(I(y^-1) ~ A, d), "A"))$means
  r2 <- quiet(predictmeans(lm(I(1/y) ~ A, d), "A"))$means
  cols <- c("response", "response.conf.low", "response.conf.high")
  expect_equal(r1[cols], r2[cols], tolerance = 1e-10)
  expect_true(r1$response[1] < 0)
  # an interval wholly outside the domain has no response-scale limits (Box-Cox lambda = -1: values below 1)
  bc <- pm_parse_trans(quote(pm_boxcox(y, -1)))
  expect_equal(quiet(pm_back_ci(bc, 1.5, 2)), list(low = NA_real_, high = NA_real_))
  expect_equal(quiet(pm_back_ci(function(x) x^2, 1, 2, est = Inf)), list(low = NA_real_, high = NA_real_))
  # Box-Cox 0.5 with bias_adjust = sqrt(y) with bias_adjust (the same model)
  d4 <- data.frame(A = factor(rep(c("a", "b"), each = 6)), y = c(abs(rnorm(6, 0.3, 0.3)) + 0.01, rnorm(6, 3, 0.4)^2))
  p1 <- quiet(predictmeans(lm(pm_boxcox(y, 0.5) ~ A, d4), "A", bias_adjust = TRUE))$means
  p2 <- quiet(predictmeans(lm(sqrt(y) ~ A, d4), "A", bias_adjust = TRUE))$means
  expect_equal(p1[cols], p2[cols], tolerance = 1e-8)
  # a sqrt link: a lower limit below 0 is 0 on the response scale (the exact image), as for sqrt(y)
  d3 <- data.frame(A = factor(rep(c("a", "b"), each = 8)), y = c(0, 0, 0, 0.01, 0, 0, 0.02, 0, rpois(8, 5)))
  g <- glm(y ~ A, quasi(link = "sqrt", variance = "mu"), d3, start = c(0.5, 1))
  m <- quiet(predictmeans(g, "A"))$means
  expect_true(m$conf.low[1] < 0)
  expect_equal(m$response.conf.low[1], 0)
  # a curve outside the domain: no SE and no limits (as predictmeans())
  d5 <- data.frame(x = seq(0, 3, length = 20))
  d5$y <- (d5$x + rnorm(20, 0, 0.1))^2
  cm <- quiet(covariatemeans(lm(sqrt(y) ~ x, d5), covariate = "x", at = list(x = c(-0.5, 1)), plot = FALSE))$means
  expect_equal(cm$response[1], 0)
  expect_true(is.na(cm$response.std.error[1]) && is.na(cm$response.conf.low[1]))
  expect_false(is.na(cm$response.std.error[2]))
})

test_that("mean_table follows bias_adjust; semireg means use the domain of the transformation", {
  set.seed(1)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), each = 6)), x = runif(18))
  d$y <- rnorm(18, rep(c(0.5, 2, 3), each = 6), 0.4)^2
  p <- quiet(predictmeans(lm(sqrt(y) ~ A, d), "A", bias_adjust = TRUE))
  expect_equal(p$mean_table$Bk_Mean, round(p$means$response, 4))
  expect_equal(p$mean_table[["Bk_LL(95%)"]], round(p$means$response.conf.low, 4))
  pc <- quiet(predictmeans(lm(sqrt(y) ~ A, d), "A", bias_adjust = TRUE, adj = "tukey", letter_ci = TRUE))
  expect_equal(pc$mean_table$Table$Bk_Mean, round(pc$means$response, 4))
  expect_true(all(is.na(pc$mean_table$Table[["Bk_LL(84.7%)"]])))      # (comparison intervals: model scale only)
  skip_on_cran()
  set.seed(1)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), each = 6)), x = runif(18))
  d$y <- c(abs(rnorm(6, 0.1, 0.3)) + 0.001, rnorm(12, 4, 1)^2)
  s <- quiet(predictmeans(semireg(sqrt(y) ~ A + s(x, bs = "os"), data = d), "A"))$means
  expect_true(s$conf.low[1] < 0)
  expect_equal(s$response.conf.low[1], 0)
})

test_that("the back-transformation note says what the median is: geometric mean for a log, averaged cells, taylor", {
  O <- bt_oats()
  lab <- function(m, term = "nitro", ...) suppressMessages(predictmeans(m, term, ...))$settings$back_transform
  b <- lab(lm(sqrt(yield) ~ nitro, data = O))
  expect_identical(b$estimate, "median of yield for one observation; bias_adjust = TRUE gives the mean")
  expect_null(b$note)
  expect_identical(lab(lm(I((yield + 1)^0.5) ~ nitro, data = O))$estimate, b$estimate)
  expect_identical(lab(lm(log10(yield) ~ nitro, data = O))$estimate,
                   "median of yield for one observation (also the geometric mean); bias_adjust = TRUE gives the mean")
  expect_false(grepl("geometric", lab(lm(log(yield + 1) ~ nitro, data = O))$estimate))   # (exp(m) - 1: not one)
  expect_identical(lab(lm(log(yield) ~ nitro, data = O), bias_adjust = TRUE)$estimate, "mean (bias adjusted)")
  expect_match(lab(lm(log(yield) ~ nitro, data = O), bias_adjust = "taylor")$estimate, "^approximate mean")
  fm <- lm(log(yield) ~ Variety * nitro, data = O)
  expect_identical(lab(fm, "Variety")$note, paste0("Over nitro: the cells are averaged on the log(yield) scale, then ",
                                                   "back-transformed (average = \"response\" averages the back-transformed cells)."))
  expect_identical(lab(fm, "Variety", average = "response")$note, "Over nitro: the back-transformed cells are averaged.")
  expect_null(lab(fm, "Variety:nitro")$note)
})

test_that("a 'trans' that is not the inverse of the formula's transformation warns, and is used", {
  set.seed(1)
  d <- data.frame(g = gl(2, 20), x = runif(40))
  d$y <- exp(1 + (d$g == "2") + d$x + rnorm(40, sd = 0.5))
  f <- lm(log(y + 2) ~ g + x, d)
  expect_warning(r <- suppressMessages(predictmeans(f, "g", trans = exp)),
                 "'trans' is not the inverse of log(y + 2)", fixed = TRUE)
  expect_equal(r$means$response, exp(r$means$estimate))                      # used as given
  r0 <- suppressMessages(predictmeans(f, "g"))                               # found: exp(x) - 2
  expect_equal(r0$means$response, exp(r0$means$estimate) - 2)
  expect_no_warning(suppressMessages(predictmeans(f, "g", trans = function(x) exp(x) - 2)))
  expect_no_warning(predictmeans(f, "g", trans = I))
  expect_warning(suppressMessages(covariatemeans(f, "g", covariate = "x", trans = exp)), "is not the inverse of log")
  expect_message(predictmeans(f, "g"), "(trans = I: no back-transformation)", fixed = TRUE)
  gm <- glm(round(y) ~ g, poisson, d)
  expect_no_warning(suppressMessages(predictmeans(gm, "g", trans = exp)))   # a link: 'trans' replaces it (message)
})

test_that("labels follow what is used: a contradicting 'trans', a pole, a clipped inverse, gam random smooths", {
  data(npk, package = "datasets")
  fa <- lm(log(yield) ~ N * P, npk)
  p <- suppressWarnings(suppressMessages(predictmeans(fa, "N", trans = sqrt)))
  expect_match(p$settings$back_transform$estimate, "not the inverse of log(yield), so not a median", fixed = TRUE)
  set.seed(1)
  d <- data.frame(g = gl(2, 30))
  d$y <- 1 / (0.33 + rnorm(60, sd = 0.5))
  r <- suppressMessages(predictmeans(lm(1 / y ~ g, d), "g"))
  expect_match(r$settings$back_transform$estimate, "while 1/y keeps one sign", fixed = TRUE)
  set.seed(2)
  d2 <- data.frame(g = gl(2, 30), x = runif(60))
  d2$y <- (0.2 + d2$x - 0.6 * (d2$g == "2") + rnorm(60, sd = 0.1))^2
  f2 <- lm(sqrt(y) ~ g + x, d2)
  expect_no_warning(suppressMessages(predictmeans(f2, "g", trans = function(x) pmax(x, 0)^2)))
  g <- mgcv::gam(log(yield) ~ N + s(block, bs = "re"), data = npk)
  expect_null(suppressMessages(predictmeans(g, "N"))$settings$back_transform$note)   # block is random: no "Over"
})
