## mgcv gam smooths through predictmeans() and covariatemeans() (splines block 3): means, SEs, curves and curve
## SEs equal predict.gam() on new covariate values for each smooth type; random-effect smooths ("re", "fs") are
## left out by default, as predict.gam(exclude = ).

gam_data <- function() {
  set.seed(4471)
  n <- 240
  d <- data.frame(g = factor(rep(c("a", "b", "c"), n/3)), x = runif(n, 0, 4), z = runif(n, 0, 2),
                  blk = factor(rep(1:12, each = n/12)))
  d$y <- with(d, sin(x) + cos(z) + as.numeric(g)/2 + rnorm(12, sd = 0.3)[blk] + rnorm(n, sd = 0.3))
  d
}

test_that("each mgcv smooth type gives predict.gam()'s means, SEs, curves and curve SEs", {
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  d <- gam_data()
  lv <- levels(d$g)
  forms <- list(y ~ g + s(x, bs = "tp"), y ~ g + s(x, bs = "ts"), y ~ g + s(x, bs = "cr"),
                y ~ g + s(x, bs = "cs"), y ~ g + s(x, bs = "cc"), y ~ g + s(x, bs = "ps"),
                y ~ g + s(x, bs = "cp"), y ~ g + s(x, bs = "ds"), y ~ g + s(x, bs = "bs"),
                y ~ g + s(x, bs = "ad"), y ~ g + s(x, bs = "gp"), y ~ g + s(x, by = g, bs = "cr"),
                y ~ g + te(x, z), y ~ g + s(x) + s(z) + ti(x, z), y ~ g + t2(x, z), y ~ g + s(x, z),
                y ~ g + s(x) + s(blk, bs = "re"), y ~ g + s(x) + s(x, blk, bs = "fs", k = 5))
  x0 <- 1.37
  xs <- c(0.3, 2, 3.7)
  for (f in forms) {
    fit <- q(mgcv::gam(f, data = d, method = "REML"))
    lab <- deparse1(f[[3]])
    has_z <- "z" %in% all.vars(f)
    labs <- vapply(fit$smooth, `[[`, "", "label")
    ex <- grep("blk", labs, value = TRUE)
    if (!length(ex)) ex <- NULL
    nd <- data.frame(g = factor(lv, lv), x = x0, z = 0.81, blk = d$blk[1])
    ref <- predict(fit, nd, se.fit = TRUE, exclude = ex)
    pm <- q(predictmeans(fit, "g", covariate = if (has_z) c(x = x0, z = 0.81) else c(x = x0)))
    expect_equal(pm$means$estimate, as.vector(ref$fit), tolerance = 1e-8, label = lab)
    expect_equal(pm$means$std.error, as.vector(ref$se.fit), tolerance = 1e-8, label = lab)
    cm <- q(covariatemeans(fit, "g", covariate = "x", at = xs, plot = FALSE))$means
    cm <- cm[order(cm$g, cm$x), ]
    refc <- predict(fit, data.frame(g = factor(rep(lv, each = 3), lv), x = rep(xs, 3), z = mean(d$z),
                                    blk = d$blk[1]), se.fit = TRUE, exclude = ex)
    expect_equal(cm$estimate, as.vector(refc$fit), tolerance = 1e-8, label = lab)
    expect_equal(cm$std.error, as.vector(refc$se.fit), tolerance = 1e-8, label = lab)
  }
})

test_that("binomial gam: link means and SEs equal predict.gam(); response-scale means its inverse link", {
  d <- gam_data()
  set.seed(4471)
  d$yb <- rbinom(nrow(d), 1, plogis(d$y - 2))
  fit <- mgcv::gam(yb ~ g + s(x, bs = "cr"), family = binomial, data = d, method = "REML")
  lv <- levels(d$g)
  # default for non-gaussian gam fits: the covariance corrected for the smoothing parameters, as predict.gam(unconditional = TRUE)
  ref <- predict(fit, data.frame(g = factor(lv, lv), x = 1.37), se.fit = TRUE, unconditional = TRUE)
  pm <- suppressMessages(predictmeans(fit, "g", covariate = c(x = 1.37)))
  expect_equal(pm$means$estimate, as.vector(ref$fit), tolerance = 1e-8)
  expect_equal(pm$means$std.error, as.vector(ref$se.fit), tolerance = 1e-8)
  expect_equal(pm$means$response, as.vector(plogis(ref$fit)), tolerance = 1e-8)
  # delta method: d plogis / d eta = p (1 - p)
  p <- plogis(ref$fit)
  expect_equal(pm$means$response.std.error, as.vector(p*(1 - p)*ref$se.fit), tolerance = 1e-8)
  expect_equal(pm$settings$vcov, "unconditional (smoothing parameters)")
  # plain covariance by the option or by vcov = vcov(fit)
  ref0 <- predict(fit, data.frame(g = factor(lv, lv), x = 1.37), se.fit = TRUE)
  op <- options(predictmeans.semi_unconditional = FALSE)
  on.exit(options(op), add = TRUE)
  expect_equal(suppressMessages(predictmeans(fit, "g", covariate = c(x = 1.37)))$means$std.error,
               as.vector(ref0$se.fit), tolerance = 1e-8)
  options(op)
  expect_equal(suppressMessages(predictmeans(fit, "g", covariate = c(x = 1.37), vcov = stats::vcov(fit)))$means$std.error,
               as.vector(ref0$se.fit), tolerance = 1e-8)
})

test_that("vcov = vcov(fit, unconditional = TRUE) is used by predictmeans(), covariatemeans() and pm_slopes()", {
  set.seed(4471)
  d <- data.frame(g = factor(rep(c("a", "b", "c"), 30)), x = runif(90, 0, 3))
  d$y <- with(d, sin(2*x) + as.numeric(g)/2 + rnorm(90, sd = 0.5))
  fit <- mgcv::gam(y ~ g + s(x, bs = "cr"), data = d, method = "REML")
  Vu <- mgcv::vcov.gam(fit, unconditional = TRUE)
  lv <- levels(d$g)
  se_ref <- function(nd) { X <- predict(fit, nd, type = "lpmatrix"); sqrt(rowSums((X %*% Vu) * X)) }
  pm <- suppressMessages(predictmeans(fit, "g", covariate = c(x = 1.2), vcov = Vu))
  expect_equal(pm$means$std.error, unname(se_ref(data.frame(g = factor(lv, lv), x = 1.2))), tolerance = 1e-8)
  expect_equal(pm$settings$vcov, "user matrix")
  cm <- suppressMessages(covariatemeans(fit, "g", covariate = "x", at = c(0.5, 2), vcov = Vu, plot = FALSE))
  expect_equal(cm$means$std.error[cm$means$g == "a"],
               unname(se_ref(data.frame(g = factor("a", lv), x = c(0.5, 2)))), tolerance = 1e-8)
  expect_equal(cm$settings$vcov, "user matrix")
})

test_that("the gam default covariance: gamm()$gam, bam() and several linear predictors keep vcov(fit)", {
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(3391)
  d <- data.frame(f = factor(rep(c("a", "b", "c"), 50)), x = runif(150, 0, 3))
  d$yp <- rpois(150, exp(sin(2*d$x) + as.numeric(d$f)/3))
  d$y <- sin(2*d$x) + rnorm(150)
  gm <- mgcv::gamm(yp ~ f + s(x), family = poisson, data = d, verbosePQL = FALSE)$gam   # (no family() method)
  expect_equal(q(predictmeans(gm, "f", covariate = c(x = 1)))$settings$vcov, "model")
  bm <- mgcv::bam(yp ~ f + s(x), family = poisson, data = d)
  expect_equal(q(predictmeans(bm, "f", covariate = c(x = 1)))$settings$vcov, "model")
  gl <- mgcv::gam(list(y ~ f + s(x), ~ s(x)), family = mgcv::gaulss(), data = d)
  expect_equal(q(predictmeans(gl, "f", covariate = c(x = 1)))$settings$vcov, "model")
})

test_that("several linear predictors (gaulss): means of the first equal predict.gam()[, 1], and glmmTMB", {
  q <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(3391)
  d <- data.frame(f = factor(rep(c("a", "b", "c"), 50)), x = runif(150, 0, 3))
  d$y <- sin(2*d$x) + as.numeric(d$f)/3 + rnorm(150, sd = exp(-1 + 0.3*d$x))
  lv <- levels(d$f)
  nd <- data.frame(f = factor(lv, lv), x = 1)
  gl <- mgcv::gam(list(y ~ f + s(x), ~ s(x)), family = mgcv::gaulss(), data = d)
  ref <- predict(gl, nd, se.fit = TRUE)
  pm <- q(predictmeans(gl, "f", covariate = c(x = 1), pairwise = TRUE))
  # (before: the scale predictor's columns were added in, a silently wrong mean)
  expect_equal(pm$means$estimate, as.vector(ref$fit[, 1]), tolerance = 1e-8)
  expect_equal(pm$means$std.error, as.vector(ref$se.fit[, 1]), tolerance = 1e-8)
  X <- predict(gl, nd, type = "lpmatrix")
  i1 <- attr(X, "lpi")[[1]]
  L <- (X[2, ] - X[1, ])[i1]
  expect_equal(pm$pairs$std.error[1], sqrt(drop(L %*% stats::vcov(gl)[i1, i1] %*% L)), tolerance = 1e-8)
  expect_true("gam_first_predictor" %in% advice(pm)$id)
  # another program, the same parametric location-scale model: glmmTMB with dispformula (ML both)
  gp <- mgcv::gam(list(y ~ f + x, ~ x), family = mgcv::gaulss(), data = d)
  tm <- glmmTMB::glmmTMB(y ~ f + x, dispformula = ~ x, data = d)
  a <- q(predictmeans(gp, "f", covariate = c(x = 1)))$means
  b <- q(predictmeans(tm, "f", covariate = c(x = 1)))$means
  expect_equal(a$estimate, b$estimate, tolerance = 1e-4)
  expect_equal(a$std.error, b$std.error, tolerance = 1e-3)
})
