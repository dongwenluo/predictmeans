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
  skip_on_cran()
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
  skip_if_not_installed("glmmTMB")
  q <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(3391)
  d <- data.frame(f = factor(rep(c("a", "b", "c"), 50)), x = runif(150, 0, 3))
  d$y <- sin(2*d$x) + as.numeric(d$f)/3 + rnorm(150, sd = exp(-1 + 0.3*d$x))
  lv <- levels(d$f)
  nd <- data.frame(f = factor(lv, lv), x = 1)
  gl <- mgcv::gam(list(y ~ f + s(x), ~ s(x)), family = mgcv::gaulss(), data = d)
  ref <- predict(gl, nd, se.fit = TRUE)
  pm <- q(predictmeans(gl, "f", covariate = c(x = 1), adj = "none"))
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

test_that("response-scale means of twlss, gammals and ziplss (mean_type = \"overall\") equal predict(type = \"response\")", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(11)
  n <- 300
  d <- data.frame(f = factor(rep(c("a", "b", "c"), 100)), x = runif(n, 0, 3), h = factor(rep(c("u", "v"), each = 150)))
  d$y <- rpois(n, exp(0.5 + sin(d$x) + as.numeric(d$f)/4)) * rbinom(n, 1, 0.7)
  d$yg <- rgamma(n, shape = 3, rate = 3/exp(0.5 + sin(d$x)))
  lv <- levels(d$f)
  nd <- data.frame(f = factor(lv, lv), x = 1)
  # twlss: exp of the first predictor; SEs as predict.gam(type = "response", se.fit = TRUE)
  # (twlss() calls ldTweedie() unqualified: mgcv must be attached to fit it)
  tw <- local({ suppressPackageStartupMessages(require(mgcv)); gam(list(y ~ f + s(x), ~ 1, ~ 1), family = twlss(), data = d) })
  rt <- predict(tw, nd, type = "response", se.fit = TRUE)
  pt <- q(predictmeans(tw, "f", covariate = c(x = 1)))
  expect_equal(pt$means$response, as.vector(rt$fit[, 1]), tolerance = 1e-8)
  expect_equal(pt$means$response.std.error, as.vector(rt$se.fit[, 1]), tolerance = 1e-8)
  gml <- mgcv::gam(list(yg ~ f + s(x), ~ 1), family = mgcv::gammals(), data = d)
  rg <- as.matrix(predict(gml, nd, type = "response"))
  expect_equal(q(predictmeans(gml, "f", covariate = c(x = 1)))$means$response, as.vector(rg[, 1]), tolerance = 1e-8)
  # ziplss overall: the hurdle mean; SEs = delta method on all coefficients (mgcv's own response SEs leave out the
  # variance of the presence predictor: they use the location block twice in mgcv 1.9-5, so not the reference)
  z <- mgcv::gam(list(y ~ f + s(x), ~ s(x)), family = mgcv::ziplss(), data = d)
  pz <- q(predictmeans(z, "f", covariate = c(x = 1), mean_type = "overall", adj = "none"))
  expect_equal(pz$means$response, as.vector(predict(z, nd, type = "response")), tolerance = 1e-8)
  X <- predict(z, nd, type = "lpmatrix")
  lpi <- attr(X, "lpi")
  hm <- function(b) {
    lam <- exp(X[, lpi[[1]]] %*% b[lpi[[1]]])
    drop((1 - exp(-exp(X[, lpi[[2]]] %*% b[lpi[[2]]]))) * lam/(1 - exp(-lam)))
  }
  J <- numDeriv::jacobian(hm, stats::coef(z))
  expect_equal(pz$means$response.std.error, sqrt(rowSums((J %*% stats::vcov(z)) * J)), tolerance = 1e-6)
  lr <- function(b) { m <- hm(b); log(m[2]/m[1]) }
  g <- numDeriv::grad(lr, stats::coef(z))
  expect_equal(abs(pz$pairs$estimate[1]), abs(unname(lr(stats::coef(z)))), tolerance = 1e-8)
  expect_equal(pz$pairs$std.error[1], sqrt(drop(g %*% stats::vcov(z) %*% g)), tolerance = 1e-6)
  expect_equal(pz$settings$component, "overall")
  # averaged over another factor: the mean of the cells' response means
  z2 <- mgcv::gam(list(y ~ f + h + s(x), ~ h), family = mgcv::ziplss(), data = d)
  g2 <- expand.grid(f = factor(lv, lv), h = factor(levels(d$h)), x = 1)
  expect_equal(q(predictmeans(z2, "f", covariate = c(x = 1), mean_type = "overall"))$means$response,
               as.vector(tapply(predict(z2, g2, type = "response"), g2$f, mean)), tolerance = 1e-8)
  # a second program: the same parametric hurdle model in glmmTMB (truncated Poisson + ziformula)
  zp <- mgcv::gam(list(y ~ f + x, ~ x), family = mgcv::ziplss(), data = d)
  tm <- glmmTMB::glmmTMB(y ~ f + x, ziformula = ~ x, family = glmmTMB::truncated_poisson(), data = d)
  pp <- q(predictmeans(zp, "f", covariate = c(x = 1), mean_type = "overall"))$means
  rp <- predict(tm, nd, type = "response", se.fit = TRUE)
  expect_equal(pp$response, as.vector(rp$fit), tolerance = 1e-3)
  expect_equal(pp$response.std.error, as.vector(rp$se.fit), tolerance = 0.01)
})

test_that("covariatemeans(mean_type = \"overall\") for ziplss and mean_type = \"lp2\" for other predictors", {
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(11)
  d <- data.frame(f = factor(rep(c("a", "b", "c"), 100)), x = runif(300, 0, 3))
  d$y <- rpois(300, exp(0.5 + sin(d$x) + as.numeric(d$f)/4)) * rbinom(300, 1, 0.7)
  lv <- levels(d$f)
  z <- mgcv::gam(list(y ~ f + s(x), ~ s(x)), family = mgcv::ziplss(), data = d)
  xs <- c(0.5, 1.5, 2.5)
  cm <- q(covariatemeans(z, "f", covariate = "x", at = xs, mean_type = "overall", plot = FALSE))
  m <- cm$means[order(cm$means$f, cm$means$x), ]
  nd <- data.frame(f = factor(rep(lv, each = 3), lv), x = rep(xs, 3))
  X <- predict(z, nd, type = "lpmatrix")
  lpi <- attr(X, "lpi")
  hm <- function(b) {
    lam <- exp(X[, lpi[[1]]] %*% b[lpi[[1]]])
    drop((1 - exp(-exp(X[, lpi[[2]]] %*% b[lpi[[2]]]))) * lam/(1 - exp(-lam)))
  }
  J <- numDeriv::jacobian(hm, stats::coef(z))
  expect_equal(m$response, as.vector(predict(z, nd, type = "response")), tolerance = 1e-8)
  expect_equal(m$response.std.error, sqrt(rowSums((J %*% stats::vcov(z)) * J)), tolerance = 1e-6)
  expect_equal(cm$settings$component, "overall")
  dd <- q(covariatemeans(z, "f", covariate = "x", at = xs, mean_type = "overall", contr = c("b", "a"),
                         plot = FALSE))$pairs
  lr <- function(b) { v <- hm(b); log(v[4:6]/v[1:3]) }
  Jr <- numDeriv::jacobian(lr, stats::coef(z))
  expect_equal(dd$estimate, unname(lr(stats::coef(z))), tolerance = 1e-8)
  expect_equal(dd$std.error, sqrt(rowSums((Jr %*% stats::vcov(z)) * Jr)), tolerance = 1e-6)
  # the second predictor of gaulss (log sd): means and curves as predict.gam()[, 2]
  set.seed(5)
  d$yn <- sin(d$x) + rnorm(300, sd = exp(-0.5 + 0.3*as.numeric(d$f)))
  gl <- mgcv::gam(list(yn ~ f + s(x), ~ f + s(x)), family = mgcv::gaulss(), data = d)
  ref <- predict(gl, data.frame(f = factor(lv, lv), x = 1), se.fit = TRUE)
  p2 <- q(predictmeans(gl, "f", covariate = c(x = 1), mean_type = "lp2"))
  expect_equal(p2$means$estimate, as.vector(ref$fit[, 2]), tolerance = 1e-8)
  expect_equal(p2$means$std.error, as.vector(ref$se.fit[, 2]), tolerance = 1e-8)
  expect_false("response" %in% names(p2$means))
  c2 <- q(covariatemeans(gl, "f", covariate = "x", at = c(1, 2), mean_type = "lp2", plot = FALSE))$means
  r2 <- predict(gl, data.frame(f = factor("a", lv), x = c(1, 2)), se.fit = TRUE)
  expect_equal(c2$estimate[c2$f == "a"], as.vector(r2$fit[, 2]), tolerance = 1e-8)
  expect_error(predictmeans(gl, "f", mean_type = "lp3"), "has 2 linear predictors")
  expect_error(predictmeans(lm(yn ~ f, d), "f", mean_type = "lp2"), "this model has one")
  # contrastmeans(), pm_slopes() and pm_joint() take the same predictor (2026-12-09)
  X2 <- predict(gl, data.frame(f = factor(lv, lv), x = 1), type = "lpmatrix")
  X2[, -attr(X2, "lpi")[[2]]] <- 0
  L <- X2[2, ] - X2[1, ]
  cm2 <- q(contrastmeans(gl, "f", ctrmatrix = c(a = -1, b = 1), mean_type = "lp2"))$contrasts
  expect_equal(cm2$estimate, sum(L * stats::coef(gl)), tolerance = 1e-8)
  expect_equal(cm2$std.error, sqrt(drop(L %*% stats::vcov(gl) %*% L)), tolerance = 1e-8)
  expect_equal(q(contrastmeans(gl, "f", ctrmatrix = c(a = -1, b = 1)))$contrasts$estimate,
               as.vector(diff(ref$fit[1:2, 1])), tolerance = 1e-8)              # default: the first predictor
  sl2 <- q(pm_slopes(gl, "x", "f", at = 1, mean_type = "lp2"))$slopes
  h <- 1e-4
  fd <- (predict(gl, data.frame(f = factor(lv, lv), x = 1 + h))[, 2] -
           predict(gl, data.frame(f = factor(lv, lv), x = 1 - h))[, 2])/(2*h)
  expect_equal(sl2$estimate, as.vector(fd), tolerance = 1e-5)
  k <- intersect(grep("^f", names(stats::coef(gl))), attr(X2, "lpi")[[2]])
  b <- stats::coef(gl)[k]
  jt <- q(pm_joint(gl, "f", mean_type = "lp2"))
  expect_equal(jt$F.ratio, drop(b %*% solve(stats::vcov(gl)[k, k], b))/2, tolerance = 1e-8)
  expect_error(pm_joint(gl, "f", mean_type = "overall"), "only picks a linear predictor")
  expect_error(pm_slopes(lm(yn ~ f * x, d), "x", "f", mean_type = "lp2"), "this model has one")
})

test_that("multinom and mvn gam fits: means of the first linear predictor (before block 8 all were added)", {
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(4021)
  n <- 240
  d <- data.frame(f = factor(rep(c("a", "b", "c"), n/3)), x = runif(n, 0, 3))
  eta <- 0.3 + sin(d$x) + as.numeric(d$f)/4
  d$ym <- sample(0:2, n, replace = TRUE)
  d$y1 <- eta + rnorm(n)
  d$y2 <- -eta + rnorm(n)
  nd <- data.frame(f = factor(c("a", "b", "c")), x = 1)
  mn <- mgcv::gam(list(ym ~ f + s(x), ~ f + s(x)), family = mgcv::multinom(K = 2), data = d)
  mv <- mgcv::gam(list(y1 ~ f + s(x), y2 ~ f + s(x)), family = mgcv::mvn(d = 2), data = d)
  for (m in list(mn, mv)) {
    r <- predict(m, nd, se.fit = TRUE)
    p <- q(predictmeans(m, "f", covariate = c(x = 1)))
    expect_equal(p$means$estimate, as.vector(r$fit[, 1]), tolerance = 1e-8)
    expect_equal(p$means$std.error, as.vector(r$se.fit[, 1]), tolerance = 1e-8)
    p2 <- q(predictmeans(m, "f", covariate = c(x = 1), mean_type = "lp2"))
    expect_equal(p2$means$estimate, as.vector(r$fit[, 2]), tolerance = 1e-8)
  }
  expect_match(advice(q(predictmeans(mn, "f", covariate = c(x = 1))))$text, "log odds of class 1")
})

test_that("covariatemeans(): glmmTMB overall means refuse a user vcov (it would be dropped); multinom lp2 note", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(77)
  d <- data.frame(A = factor(rep(c("a", "b"), 60)), x = runif(120))
  d$y <- rpois(120, exp(0.5 + d$x)) * rbinom(120, 1, 0.7)
  m <- glmmTMB::glmmTMB(y ~ A + x, ziformula = ~ 1, family = poisson, data = d)
  expect_error(q(covariatemeans(m, "A", covariate = "x", at = c(0.2, 0.8), mean_type = "overall",
                                vcov = 4 * stats::vcov(m)$cond, plot = FALSE)), "cannot be combined with 'vcov'")
  d$cl <- sample(0:3, 120, replace = TRUE)
  g <- mgcv::gam(list(cl ~ A + s(x, k = 5), ~ A + s(x, k = 5), ~ A + s(x, k = 5)), family = mgcv::multinom(K = 3),
                 data = d)
  expect_match(advice(q(predictmeans(g, "A", covariate = c(x = 0.5), mean_type = "lp2")))$text,
               "log odds of class 2 against class 0")
})

test_that("mgcv smooths on the sphere (sos), Markov random fields (mrf) and soap films (so) give predict.gam()", {
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  # sos: means and curves equal predict.gam()
  set.seed(1)
  d <- data.frame(lat = runif(300, -60, 60), lon = runif(300, -180, 180), f = factor(sample(c("a", "b"), 300, TRUE)))
  d$y <- sin(d$lat/30) + cos(d$lon/60) + 0.5*(d$f == "b") + rnorm(300, sd = 0.3)
  m <- mgcv::gam(y ~ f + s(lat, lon, bs = "sos", k = 30), data = d)
  pm <- q(predictmeans(m, "f", covariate = c(lat = 10, lon = 20)))
  r <- predict(m, data.frame(f = factor(c("a", "b")), lat = 10, lon = 20), se.fit = TRUE)
  expect_equal(pm$means$estimate, as.vector(r$fit), tolerance = 1e-8)
  expect_equal(pm$means$std.error, as.vector(r$se.fit), tolerance = 1e-8)
  # mrf: the means average the districts with equal weights
  e <- new.env()
  utils::data("columb", "columb.polys", package = "mgcv", envir = e)
  columb <- e$columb; polys <- e$columb.polys
  columb$g <- factor(columb$open > stats::median(columb$open))
  mm <- mgcv::gam(crime ~ g + s(district, bs = "mrf", xt = list(polys = polys)), data = columb, method = "REML")
  nd <- expand.grid(g = levels(columb$g), district = levels(columb$district))
  K <- rowsum(predict(mm, nd, type = "lpmatrix"), nd$g)/nlevels(columb$district)
  pm <- q(predictmeans(mm, "g"))
  expect_equal(pm$means$estimate, as.vector(K %*% stats::coef(mm)), tolerance = 1e-8)
  expect_equal(pm$means$std.error, unname(sqrt(rowSums((K %*% stats::vcov(mm)) * K))), tolerance = 1e-8)
  # soap film: NA outside the boundary, said so; inside equal to predict.gam(); one outside point leaves the
  # others (the groups' reference row was outside and made every mean NA)
  fsb <- list(mgcv::fs.boundary()); names(fsb[[1]]) <- c("v", "w")
  set.seed(0)
  v <- runif(400)*5 - 1; w <- runif(400)*2 - 1
  ins <- mgcv::inSide(fsb, x = v, y = w)
  dat <- data.frame(v = v[ins], w = w[ins])
  dat$f <- factor(sample(c("a", "b"), nrow(dat), TRUE))
  dat$y <- mgcv::fs.test(dat$v, dat$w) + (dat$f == "b") + rnorm(nrow(dat), sd = 0.3)
  kn <- data.frame(v = rep(seq(-.5, 3, by = .5), 4), w = rep(c(-.6, -.3, .3, .6), rep(8, 4)))
  b <- mgcv::gam(y ~ f + s(v, w, k = 30, bs = "so", xt = list(bnd = fsb)), knots = kn, data = dat)
  p0 <- q(predictmeans(b, "f"))                                  # the means of v and w: in the horseshoe's gap
  expect_true(all(is.na(p0$means$estimate)) && !any(p0$means$estimable))
  expect_match(advice(p0)$text, "soap-film smooth \\(s\\(v,w\\)\\) is NA outside its boundary")
  p1 <- q(predictmeans(b, "f", covariate = c(v = 1, w = 0.8)))
  r <- predict(b, data.frame(f = factor(c("a", "b")), v = 1, w = 0.8), se.fit = TRUE)
  expect_equal(p1$means$estimate, as.vector(r$fit), tolerance = 1e-8)
  expect_equal(p1$means$std.error, as.vector(r$se.fit), tolerance = 1e-8)
  at <- seq(-1, 3.5, by = 0.5)
  cv <- q(covariatemeans(b, "f", covariate = "v", at = at, cov_reduce = function(x) 0.8))
  ref <- predict(b, data.frame(f = factor("a", c("a", "b")), v = at, w = 0.8))
  expect_equal(cv$means$estimate[cv$means$f == "a"], as.vector(ref), tolerance = 1e-8)
  expect_true(anyNA(ref) && !all(is.na(ref)))
  expect_match(advice(cv)$text, "soap-film", all = FALSE)
  expect_match(ggplot2::autoplot(cv)$labels$caption, "gaps in the curves")
  expect_error(q(covariatemeans(b, "f", covariate = "v", at = c(1, 2))), "No point of the curves can be predicted")
  # the difference of two curves: NA outside, the others = predict.gam(); the joint test over the points inside
  cd <- q(covariatemeans(b, "f", covariate = "v", at = at, cov_reduce = function(x) 0.8, contr = c("b", "a")))
  Xd <- predict(b, data.frame(f = factor(c("b", "a"), c("a", "b")), v = 1, w = 0.8), type = "lpmatrix")
  Ld <- Xd[1, ] - Xd[2, ]
  expect_equal(is.na(cd$pairs$estimate), as.vector(is.na(ref)))
  expect_equal(cd$pairs$estimate[at == 1], sum(Ld * stats::coef(b)), tolerance = 1e-8)
  expect_equal(cd$pairs$std.error[at == 1], sqrt(drop(Ld %*% stats::vcov(b) %*% Ld)), tolerance = 1e-8)
  expect_equal(cd$settings$test$df1, 1)
  expect_match(advice(cd)$text, "soap-film", all = FALSE)
})
