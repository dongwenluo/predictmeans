# Supporting a new model class through the adapter generics (?pm_coef).
# The made-up classes below wrap lm()/glm() fits and provide only a few
# methods; predictmeans() must then give the same results as for the fits.

oats_fac <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  d
}
reg <- function(generic, cls, fn, ns = "stats") registerS3method(generic, cls, fn, envir = asNamespace(ns))

test_that("a class with only coef, vcov, terms and df.residual works", {
  skip_on_cran()
  fit_toylm <- function(formula, data) {
    structure(list(fit = lm(formula, data), call = match.call()), class = "toylm")
  }
  reg("coef", "toylm", function(object, ...) coef(object$fit))
  reg("vcov", "toylm", function(object, ...) vcov(object$fit))
  reg("terms", "toylm", function(x, ...) terms(x$fit))
  reg("df.residual", "toylm", function(object, ...) object$fit$df.residual)

  Oats <- oats_fac()
  toy <- fit_toylm(yield ~ Block + nitro*Variety, data = Oats)
  ref <- lm(yield ~ Block + nitro*Variety, data = Oats)
  expect_error(model.frame(toy))
  expect_equal(Kmatrix(toy, "nitro:Variety")$K, Kmatrix(ref, "nitro:Variety")$K)
  a <- predictmeans(toy, "nitro:Variety", adj = "tukey", plot = FALSE)
  b <- predictmeans(ref, "nitro:Variety", adj = "tukey", plot = FALSE)
  expect_equal(a$means[c("estimate", "std.error", "df", "conf.low", "conf.high", "group", "n")],
               b$means[c("estimate", "std.error", "df", "conf.low", "conf.high", "group", "n")])
  expect_equal(a$pairs, b$pairs)
  expect_equal(a$mean_table, b$mean_table)
  cm <- specify_contrast(Kmatrix(toy, "nitro"), lin = `0.6` - `0`)
  ct_toy <- contrastmeans(toy, "nitro", ctrmatrix = cm)
  ct_ref <- contrastmeans(ref, "nitro", ctrmatrix = cm)
  expect_equal(ct_toy[c(1, 2)], ct_ref[c(1, 2)])
  expect_equal(ct_toy$contrasts, ct_ref$contrasts)
})

test_that("pm_data() and pm_df() methods are used", {
  dat <- oats_fac()
  fit_toyz <- function(formula, data) {
    structure(list(fit = lm(formula, data), call = quote(toyz()), stored = data), class = "toyz")
  }
  reg("coef", "toyz", function(object, ...) coef(object$fit))
  reg("vcov", "toyz", function(object, ...) vcov(object$fit))
  reg("terms", "toyz", function(x, ...) terms(x$fit))
  reg("pm_data", "toyz", function(model, ...) model$stored, ns = "predictmeans")
  reg("pm_df", "toyz", function(model, L, ...) rep(Inf, nrow(L)), ns = "predictmeans")
  toy <- fit_toyz(yield ~ nitro + Variety, dat)
  pm <- predictmeans(toy, "nitro", plot = FALSE)
  expect_true(all(is.infinite(pm$means$df)))
  expect_equal(pm$means$conf.high - pm$means$estimate, qnorm(0.975) * pm$means$std.error)
  expect_true(all(is.infinite(pm$pairs$df)))
  expect_identical(pm$settings$df_method, "model (pm_df)")
})

test_that("a pm_linkinv() method back-transforms the means", {
  set.seed(1)
  d <- data.frame(A = factor(rep(c("a1", "a2", "a3"), each = 20)), x = runif(60))
  d$y <- rpois(60, exp(1 + as.numeric(d$A)/3 + d$x))
  fit_toypois <- function(formula, data) {
    structure(list(fit = glm(formula, poisson, data), call = match.call()), class = "toypois")
  }
  reg("coef", "toypois", function(object, ...) coef(object$fit))
  reg("vcov", "toypois", function(object, ...) vcov(object$fit))
  reg("terms", "toypois", function(x, ...) terms(x$fit))
  reg("df.residual", "toypois", function(object, ...) object$fit$df.residual)
  reg("pm_linkinv", "toypois", function(model, ...) exp, ns = "predictmeans")
  toy <- fit_toypois(y ~ A + x, d)
  pm <- predictmeans(toy, "A", plot = FALSE)
  ref <- predictmeans(glm(y ~ A + x, poisson, d), "A", plot = FALSE)
  expect_equal(pm$means$response, exp(pm$means$estimate))
  expect_equal(pm$means$response, ref$means$response)
})

test_that("an object without estimates gives a clear message", {
  bad <- structure(list(call = quote(f(y ~ x)), terms = terms(y ~ x)), class = "nocoef")
  reg("terms", "nocoef", function(x, ...) x$terms)
  expect_error(Kmatrix(bad, "x"), "pm_coef")
})

test_that("pm_coef() of an aov fit keeps its aliased coefficients as NA; one reader for every class", {
  d <- expand.grid(A = factor(1:3), B = factor(1:2), r = 1:3)
  d <- d[!(d$A == "3" & d$B == "2"), ]
  d$y <- seq_len(nrow(d)) %% 5
  fa <- aov(y ~ A * B, data = d)
  b <- pm_coef(fa)
  expect_identical(names(b), colnames(model.matrix(fa)))
  expect_true(anyNA(b))
  mp <- predictmeans:::pm_model_parm(fa)
  expect_identical(mp$estimable, !is.na(b))
  expect_equal(mp$coef, stats::coef(fa))          # coef() of aov leaves the aliased one out
})

test_that("a class with the required methods only: means work, every other function stops and says why", {
  skip_on_cran()
  d <- oats_fac()
  fit <- structure(list(fit = lm(yield ~ nitro + Variety, d), call = quote(lm(yield ~ nitro + Variety, d))),
                   class = "toyonly")
  reg("coef", "toyonly", function(object, ...) coef(object$fit))
  reg("vcov", "toyonly", function(object, ...) vcov(object$fit))
  reg("terms", "toyonly", function(x, ...) terms(x$fit))
  expect_equal(predictmeans(fit, "nitro", data = d, plot = FALSE)$means$estimate,
               predictmeans(fit$fit, "nitro", plot = FALSE)$means$estimate)
  q <- function(e) tryCatch({force(e); "ok"}, error = function(err) conditionMessage(err))
  expect_match(q(residplot(fit, plot = FALSE)), "need fitted\\(\\) and residuals\\(\\)")
  expect_match(q(pm_check(fit)), "need fitted\\(\\) and residuals\\(\\)")
  for (f in list(CookD = function(m) CookD(m, plot = FALSE), R2_model = R2_model, varcomp = varcomp,
                 se_ranef = se_ranef, bootmodels = function(m) bootmodels(m, nsim = 9))) {
    expect_match(q(f(fit)), "handles|random effects|class")
  }
  # with fitted() and residuals() the residual plots work
  reg("fitted", "toyonly", function(object, ...) fitted(object$fit))
  reg("residuals", "toyonly", function(object, ...) residuals(object$fit))
  expect_s3_class(residplot(fit, plot = FALSE), "pm_residplot")
})

test_that("poly() terms keep the fit's basis when the data have missing responses (terms' predvars)", {
  skip_if_not_installed("lme4")
  set.seed(3)
  d <- data.frame(A = factor(rep(c("a", "b"), 30)), x = runif(60), g = factor(rep(1:6, each = 10)))
  d$y <- 1 + d$x + d$x^2 + rnorm(60, sd = 0.3)
  d$y[c(2, 9, 40)] <- NA
  m <- lme4::lmer(y ~ A + poly(x, 2) + (1 | g), data = d)
  r <- suppressMessages(predictmeans(m, "A"))$means
  nd <- data.frame(A = factor(c("a", "b")), x = mean(d$x[!is.na(d$y)]))
  expect_equal(r$estimate, unname(predict(m, newdata = nd, re.form = NA)), tolerance = 1e-8)
})
