## The fitting engine of semireg() and semireg_tmb() (R/semireg-engine.R):
## one fit, the fit's own deviance function, covariance without inverting
## Lambda, the data kept out of the caller's frame.

test_that("semireg(): Satterthwaite df and variance components equal the same model fitted by lme", {
  skip_on_cran()
  skip_if_not_installed("HRW")
  data("WarsawApts", package = "HRW", envir = environment())
  fit <- semireg(areaPerMzloty ~ s(construction.date, bs = "os", k = 25), data = WarsawApts)
  # the same mixed model in nlme, as Harezlak, Ruppert and Wand write it (O'Sullivan
  # basis with 25 interior knots at quantiles of the unique values, the range widened by 1%)
  d <- fit$data
  cd <- d$construction.date
  kn <- stats::quantile(unique(cd), seq(0, 1, length = 27)[-c(1, 27)])
  d$Z <- ZOSull(cd, intKnots = kn, range.x = c(1.01*min(cd) - 0.01*max(cd), 1.01*max(cd) - 0.01*min(cd)))
  d$one <- factor(1)
  fl <- nlme::lme(areaPerMzloty ~ construction.date, random = list(one = nlme::pdIdent(~ -1 + Z)), data = d,
                  method = "REML")
  expect_equal(as.numeric(logLik(fit$semer)), as.numeric(logLik(fl)), tolerance = 1e-6)
  # Satterthwaite and Kenward-Roger df with the deviance of the fitted model
  # (before 2.0 lmerTest's used that of the placeholder model: 1871 df instead of 150)
  L1 <- matrix(c(0, 1), 1)
  ddf_lme <- pm_inference(fl, df_method = "Satterthwaite", vcov_adjust = FALSE)$df(L1, "construction.date")
  expect_equal(anova(fit$semer, ddf = "Satterthwaite")["construction.date", "Df.res"], ddf_lme, tolerance = 1e-3)
  kr_lme <- pm_inference(fl, df_method = "Kenward-Roger")$df(L1, "construction.date")
  expect_equal(anova(fit$semer)["construction.date", "Df.res"], kr_lme, tolerance = 1e-3)
  # varcomp(): the SEs of the variance components (before 2.0: SE 7.7 for 1.45)
  v1 <- varcomp(fit)
  v2 <- varcomp(fl)
  expect_equal(v1["residual", "vcov"], v2["residual", "vcov"], tolerance = 1e-4)
  expect_equal(v1["residual", "SE"], v2["residual", "SE"], tolerance = 1e-3)
  # (the smooth's variance is on the scale of the formula block, a constant times nlme's:
  # the SE relative to the estimate is the same)
  expect_equal(v1[1, "SE"]/v1[1, "vcov"], v2[1, "SE"]/v2[1, "vcov"], tolerance = 1e-3)
})

test_that("semireg(): a smooth with its variance at zero (a straight line) and a negative binomial fit", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(3)
  n <- 300
  d <- data.frame(x = runif(n, 0, 3), g = gl(2, n/2, labels = c("a", "b")), id = gl(20, 1, n))
  eta <- 0.3*sin(2*d$x) + 0.5*(d$g == "b")*d$x/3 + rnorm(20, 0, 0.3)[d$id]
  d$yp <- rpois(n, exp(0.5 + eta))
  d$yb <- rbinom(n, 1, plogis(-1 + 2*eta))
  d$ynb <- MASS::rnegbin(n, exp(1 + eta), 2)
  # before 2.0: "Matrix seems negative semi-definite"
  fit <- suppressWarnings(semireg(yp ~ s(x, by = g, bs = "os", k = 8, id = 1), data = d, family = poisson))
  expect_s3_class(fit, "semireg")
  expect_true(all(is.finite(as.matrix(fit$CovMat))))
  sp <- semipred(fit, "g", "x")$pred_df
  expect_true(all(is.finite(sp$SE_mu)))
  # negative binomial: semireg_tmb(family = nbinom2), the maximum-likelihood fit (1.x ngbinomial removed)
  expect_error(semireg(ynb ~ x*g, data = d, ngbinomial = TRUE), "use semireg_tmb(family = glmmTMB::nbinom2)",
               fixed = TRUE)
  fnb <- suppressWarnings(semireg_tmb(ynb ~ s(x, by = g, bs = "os", k = 8), family = glmmTMB::nbinom2, data = d))
  expect_true(all(is.finite(as.matrix(fnb$CovMat))))
  expect_true(all(is.finite(semipred(fnb, "g", "x")$pred_df$SE_mu)))
  # a variance estimated as zero: its coefficients have zero covariance
  th <- lme4::getME(fit$semer, "theta")
  if (any(th == 0)) {
    cs <- as.matrix(fit$cov_lst$sm_Cov)
    expect_true(all(abs(cs[-(1:4), -(1:4)]) < 1e-10))
  }
})

test_that("semireg(): the covariance of the coefficients is (C'WC + D)^-1 when Lambda is invertible", {
  skip_if_not_installed("HRW")
  data("WarsawApts", package = "HRW", envir = environment())
  fit <- semireg(areaPerMzloty ~ s(construction.date, bs = "os", k = 10), data = WarsawApts)
  s <- fit$semer
  C <- cbind(lme4::getME(s, "X"), lme4::getME(s, "Z"))
  L <- lme4::getME(s, "Lambda")
  p <- ncol(lme4::getME(s, "X"))
  D <- Matrix::.bdiag(list(Matrix::Matrix(0, p, p), solve(Matrix::tcrossprod(L))))
  expect_equal(as.matrix(fit$CovMat), as.matrix(solve(crossprod(C) + D)), tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("semireg(): cbind() responses, data as an expression, nothing written into the caller's frame", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  data(cbpp, package = "lme4", envir = environment())
  set.seed(1)
  cbpp$x <- runif(nrow(cbpp))
  # before 2.0 the second column of cbind() was centred: "Response is constant"
  b <- semireg(cbind(incidence, size - incidence) ~ period + s(x, bs = "os", k = 5) + (1 | herd),
               family = binomial, data = cbpp)
  expect_s3_class(b, "semireg")
  expect_equal(unname(lme4::fixef(b$semer)[2:4]),
               unname(lme4::fixef(lme4::glmer(cbind(incidence, size - incidence) ~ period + x + (1 | herd),
                                              family = binomial, data = cbpp))[2:4]), tolerance = 0.05)
  skip_if_not_installed("HRW")
  data("WarsawApts", package = "HRW", envir = environment())
  f <- function() {
    before <- ls()
    m <- semireg(areaPerMzloty ~ s(construction.date, bs = "os", k = 10), data = subset(WarsawApts, surface > 30))
    list(m = m, new = setdiff(ls(), c(before, "before", "m")))
  }
  r <- f()
  expect_s3_class(r$m, "semireg")
  expect_length(r$new, 0)
  expect_equal(nrow(r$m$data), sum(WarsawApts$surface > 30))
  t1 <- semireg_tmb(areaPerMzloty ~ s(construction.date, bs = "os", k = 10), data = subset(WarsawApts, surface > 30))
  expect_equal(as.numeric(logLik(t1$semer)), as.numeric(logLik(r$m$semer)), tolerance = 1e-3)
})

test_that("unconditional = TRUE: the smoothing-parameter correction, close to mgcv's; lme4 and glmmTMB agree", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(1)
  n <- 200
  d <- data.frame(x = runif(n, 0, 3), f = gl(2, n/2, labels = c("a", "b")))
  d$y <- sin(2*d$x) + 0.6*(d$f == "b")*d$x + rnorm(n, 0, 0.4)
  fit <- quiet(semireg(y ~ s(x, by = f), data = d))
  g <- mgcv::gam(y ~ f + s(x, by = f), data = d, method = "REML")
  xs <- c(0.2, 1.5, 2.8)
  nd <- expand.grid(x = xs, f = levels(d$f))
  a <- semipred(fit, "f", "x", at = xs)$pred_df
  b <- semipred(fit, "f", "x", at = xs, unconditional = TRUE)$pred_df
  a <- a[order(a$f, a$x), ]
  b <- b[order(b$f, b$x), ]
  pu <- as.numeric(predict(g, nd, se.fit = TRUE, unconditional = TRUE)$se.fit)
  expect_true(all(b$SE >= a$SE))
  # first-order correction (mgcv adds a second-order term too): within 1%
  expect_equal(b$SE, unname(pu), tolerance = 0.01)
  # the option turns it on for predictmeans() too
  op <- options(predictmeans.semi_unconditional = TRUE)
  on.exit(options(op))
  pm <- predictmeans(fit, "f", covariate = c(x = 1.5))
  expect_equal(pm$means$std.error, b$SE[c(2, 5)], tolerance = 1e-8)
  options(op)
  # Poisson: the lme4 correction (stage-1 deviance) and glmmTMB's joint precision agree
  d$cnt <- rpois(n, exp(0.5 + sin(2*d$x)))
  p <- quiet(semireg(cnt ~ s(x), family = poisson, data = d))
  t1 <- quiet(semireg_tmb(cnt ~ s(x), family = poisson, data = d))
  pb <- quiet(semipred(p, NULL, "x", at = xs, unconditional = TRUE))$pred_df
  tb <- quiet(semipred(t1, NULL, "x", at = xs, unconditional = TRUE))$pred_df
  pa <- semipred(p, NULL, "x", at = xs)$pred_df
  expect_true(all(pb$SE_mu >= pa$SE_mu))
  expect_equal(pb$SE_mu, tb$SE_mu, tolerance = 0.01)
})

test_that("anova() of a semireg fit: Kenward-Roger with a smooth variance at zero, smooth LRTs, no lmerTest", {
  skip_on_cran()
  data(Dialyzer, package = "nlme", envir = environment())
  fit <- quiet(semireg(rate ~ s(pressure, QB, k = 6) + (1 | Subject), data = Dialyzer))
  expect_false(methods::is(fit$semer, "lmerModLmerTest"))
  a <- quiet(anova(fit))
  expect_equal(a$smooth$variance[a$smooth$term == "s_pressure_QB"], 0, tolerance = 1e-8)
  # the deviation block is estimated at zero: KR leaves it out, so the df are those of the
  # model without it (before: 0.54 and 0.04 df for QB and pressure:QB)
  b <- quiet(semireg(rate ~ s(pressure, k = 6) + QB + pressure:QB + (1 | Subject), data = Dialyzer))
  ab <- anova(b$semer)
  expect_equal(a$fixed["QB", "Df.res"], ab["QB", "Df.res"], tolerance = 1e-4)
  expect_equal(a$fixed["pressure:QB", "Df.res"], ab["QB:pressure", "Df.res"], tolerance = 1e-4)
  expect_gt(a$fixed["QB", "Df.res"], 10)
  # no random term left: the REML log-likelihood of the linear model
  set.seed(7)
  d <- data.frame(x = runif(200, 0, 3), f = gl(2, 100))
  d$y <- sin(2*d$x) + rnorm(200, 0, 0.3)
  f1 <- quiet(semireg(y ~ f + s(x, k = 8), data = d))
  s1 <- anova(f1)$smooth
  expect_equal(s1$LRT, 2*(as.numeric(logLik(f1$semer)) - as.numeric(logLik(lm(y ~ f + x, d), REML = TRUE))),
               tolerance = 1e-6)
  expect_output(print(anova(f1)), "Smooth terms")
})

test_that("semireg_tmb(): a glmmTMB family named without glmmTMB attached (family = nbinom1), as in 1.x", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(4)
  d <- data.frame(x = runif(120, 0, 3), g = gl(6, 20))
  d$y <- rnbinom(120, mu = exp(1 + sin(d$x)), size = 3)
  # stats and the packages after it on the search path, not glmmTMB (load_all() puts imports earlier on it)
  e <- new.env(parent = as.environment("package:stats"))
  e$d <- d
  fit <- suppressWarnings(suppressMessages(evalq(
    predictmeans::semireg_tmb(y ~ s(x, bs = "os", k = 5) + (1 | g), family = nbinom1, data = d), e)))
  expect_equal(fit$semer$modelInfo$family$family, "nbinom1")
})

test_that("semireg(): the deviance function cannot move the fitted model (df, varcomp() repeat)", {
  # lme4 maps the model's theta into the deviance function; before the fix,
  # each Satterthwaite or varcomp() call left the fit at the last point of
  # its numerical derivative (Block's theta 1.66 -> 1.60 -> 1.56)
  set.seed(11)
  sp <- expand.grid(t = 0:10, A = factor(c("a1", "a2", "a3")), Block = factor(1:6))
  sp$y <- 2 + sin(sp$t/2) + rnorm(6, 0, 0.5)[sp$Block] + rnorm(18, 0, 0.4)[interaction(sp$Block, sp$A)] +
    rnorm(nrow(sp), 0, 0.3)
  f <- suppressWarnings(semireg(y ~ s(t, by = A, bs = "os", k = 6) + (1 | Block) + (1 | Block:A), data = sp))
  th <- lme4::getME(f$semer, "theta")
  V <- as.matrix(vcov(f$semer))
  d1 <- predictmeans(f, "A", covariate = c(t = 5))$means$df
  v1 <- varcomp(f)
  p1 <- semipred(f, "A", "t")$pred_df$df
  expect_equal(predictmeans(f, "A", covariate = c(t = 5))$means$df, d1)
  expect_equal(varcomp(f), v1)
  expect_equal(semipred(f, "A", "t")$pred_df$df, p1)
  expect_equal(lme4::getME(f$semer, "theta"), th)
  expect_equal(as.matrix(vcov(f$semer)), V)
})

test_that("semireg_tmb() refits keep the prior weights and offset (anova(), varcomp() LRTs)", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(8812)
  d <- data.frame(x = runif(120), g = gl(12, 10), w = runif(120, 0.3, 3), o = rnorm(120, sd = 0.5))
  d$y <- sin(2 * pi * d$x) + rnorm(12, sd = 0.5)[d$g] + rnorm(120)/sqrt(d$w) + d$o
  fits <- list(
    weights = semireg_tmb(y ~ s(x, bs = "os") + (1 | g), data = d, weights = w),
    offset = semireg_tmb(y ~ s(x, bs = "os") + (1 | g), data = d, offset = o),
    both = semireg_tmb(y ~ s(x, bs = "os") + (1 | g), data = d, weights = w, offset = o),
    offset_term = semireg_tmb(y ~ s(x, bs = "os") + (1 | g) + offset(o), data = d))
  expect_equal(fits$offset$refit$offset, d$o)      # once, not twice (glmmTMB's frame holds it twice)
  for (nm in names(fits)) {
    m <- fits[[nm]]
    # a refit with nothing dropped is the fit itself (before 2.0.0 weights and offset were lost)
    expect_equal(as.numeric(logLik(predictmeans:::pm_sr_refit(m))), as.numeric(logLik(m$semer)),
                 tolerance = 1e-6, label = nm)
  }
  # the LRT of the smooth: the null model is the weighted fit without the smooth
  null <- glmmTMB::glmmTMB(y ~ x + (1 | g), data = d, weights = w, offset = o, REML = TRUE)
  sm <- predictmeans:::pm_sr_smooth_tests(fits$both)
  expect_equal(sm$logLik.without, as.numeric(logLik(null)), tolerance = 1e-5)
  expect_equal(sm$logLik, as.numeric(logLik(fits$both$semer)), tolerance = 1e-6)
  # Type III Wald tests with an offset (the rebuilt design leaves it out)
  expect_s3_class(anova(fits$offset_term), "pm_semi_anova")
})

test_that("semireg_tmb(): a quick fit and its curve (runs on CRAN)", {
  skip_if_not_installed("glmmTMB")
  fit <- semireg_tmb(rate ~ s(pressure, bs = "os", k = 4) + (1 | Subject), data = nlme::Dialyzer)
  expect_s3_class(fit, "semireg")
  cur <- semipred(fit, covariate = "pressure", at = c(0.5, 1.5, 2.5))
  expect_equal(nrow(cur$means), 3)
  expect_true(all(is.finite(cur$means$std.error)))
})

test_that("subset, weights and offset choose the rows once: = the fit on prefiltered data (review-semireg-2 C1)", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = runif(60), g = factor(rep(1:6, 10)))
  d$y <- sin(3*d$x) + rnorm(6)[d$g]*0.3 + rnorm(60, sd = 0.2)
  d$w <- runif(60, 0.5, 2); d$o <- rnorm(60, sd = 0.1); d$cnt <- rpois(60, exp(1 + sin(3*d$x)))
  same <- function(a, b) {
    expect_equal(nobs(a), nobs(b))
    expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)), tolerance = 1e-8)
    expect_equal(unlist(coef(a)), unlist(coef(b)), tolerance = 1e-8)
  }
  b <- quiet(semireg(y ~ s(x) + (1 | g), data = d[d$x > 0.2, ], weights = w))
  # (before: "all(dim(Zt[rowsi, ]) == dim(smoothZt[[i]])) is not TRUE", the basis built on all rows)
  same(quiet(semireg(y ~ s(x) + (1 | g), data = d, subset = x > 0.2, weights = w)), b)
  ww <- d$w                                                   # a weights vector outside the data
  same(quiet(semireg(y ~ s(x) + (1 | g), data = d, subset = x > 0.2, weights = ww)), b)
  same(quiet(semireg(cnt ~ s(x), family = poisson, data = d, subset = g != "3", offset = o)),
       quiet(semireg(cnt ~ s(x), family = poisson, data = d[d$g != "3", ], offset = o)))
  oo <- d$o; d2 <- d; d2$x[5] <- NA                           # an offset vector and a missing covariate
  same(quiet(semireg_tmb(cnt ~ s(x), family = poisson, data = d2, offset = oo)),
       quiet(semireg_tmb(cnt ~ s(x), family = poisson, data = d2[-5, ], offset = o)))
  expect_error(semireg(y ~ s(x), data = d, weights = ww[-1]), "one value per row of 'data' \\(60\\), not 59")
  # negative indices and row names, as lm()'s subset (before: every row dropped)
  same(quiet(semireg(y ~ s(x) + (1 | g), data = d, subset = -(1:20))), quiet(semireg(y ~ s(x) + (1 | g), data = d[-(1:20), ])))
  same(quiet(semireg(y ~ s(x) + (1 | g), data = d, subset = as.character(21:60))), quiet(semireg(y ~ s(x) + (1 | g), data = d[21:60, ])))
  expect_error(semireg(y ~ s(x), data = d, subset = c(1:30, 1)), "a row twice")
})

test_that("wide smooth blocks: lme4's checks stay for the model's own terms; a plot-lookup block stops (review of block 1)", {
  skip_on_cran()
  set.seed(5)
  d <- expand.grid(col = 1:6, row = 1:5)
  d$trt <- factor(rep(1:3, 10)); d$x <- rnorm(30); d$y <- as.numeric(d$trt) + rnorm(30)
  d <- d[-c(4, 17, 25), ]
  # one column per plot: Z Z' = I, the variance is the residual's (lmer(y ~ trt + (1 | plot)) stops too)
  plotZ <- function(col, row) { M <- matrix(0, length(col), 30); M[cbind(seq_along(col), (row - 1)*6 + col)] <- 1; M }
  expect_error(semireg(y ~ trt + s(col, row, bs = "user", xt = list(basis = plotZ, null = "none")), data = d),
               "cannot be told apart from the residual variance")
  # (1 + x | id2) has 28 random effects for 28 observations: lme4's stop, also next to a wide block
  d2 <- expand.grid(col = 1:6, row = 1:5)[-c(3, 9), ]
  d2$x <- rnorm(28); d2$y <- rnorm(28); d2$id2 <- factor(rep(1:14, 2))
  expect_error(suppressMessages(semireg(y ~ x + (1 + x | id2) + s(col, row, bs = "lvis",
                                        xt = list(grid = list(col = 1:6, row = 1:5))), data = d2)),
               "number of random effects \\(=28\\)")
})

test_that("lme4's convergence check is run and stored; generalized fits default to bobyqa (review-semireg-2 F1)", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(1)
  n <- 240
  d <- data.frame(x = runif(n, 0, 3), z = runif(n, 0, 2), f = factor(rep(c("a", "b"), each = n/2)),
                  g = factor(rep(1:12, length.out = n)))
  d$y <- sin(2*d$x) + d$z + rnorm(12)[d$g]*0.3 + rnorm(n, sd = 0.3)
  d$r <- rbinom(n, 5, plogis(sin(d$x)))
  f <- semireg(y ~ f + s(x, by = f) + s(z) + (1 | g), data = d)
  expect_identical(f$semer@optinfo$conv$lme4, list())        # checked, passed
  # stopped after 3 evaluations: lme4's warning, stored, read by pm_check() and advice()
  w <- character()
  f3 <- withCallingHandlers(semireg(y ~ f + s(x, by = f) + s(z) + (1 | g), data = d,
                                    control = lme4::lmerControl(optimizer = "nloptwrap", optCtrl = list(maxeval = 3))),
                            warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("failed to converge", w)))
  expect_true(length(f3$semer@optinfo$conv$lme4$messages) > 0)
  expect_match(pm_check_fit(f3$semer), "convergence")
  expect_true("not_converged" %in% advice(f3)$id)
  a3 <- advice(f3)$text[advice(f3)$id == "not_converged"]
  expect_match(a3, "lmerControl(optimizer = \"bobyqa\")", fixed = TRUE)   # not the optimizer that failed
  expect_false(grepl("check (convergence", a3, fixed = TRUE))
  # glmmTMB: a Hessian not positive definite with a smooth variance at zero is expected at the boundary (no line);
  # without it, the remedy is glmmTMB's control
  set.seed(9)
  dt <- data.frame(x = runif(100), z = runif(100), g = factor(rep(1:10, length.out = 100)))
  dt$y <- 1 + 2 * dt$x + 0.5 * dt$z + rnorm(100, sd = 0.3)
  ft <- suppressWarnings(semireg_tmb(y ~ s(x) + s(z) + (1 | g), data = dt))
  skip_if(isTRUE(ft$semer$sdr$pdHess))
  expect_false("not_converged" %in% advice(ft)$id)
  expect_true("smooth_linear" %in% advice(ft)$id)
  ft$semer$sdr$pdHess <- FALSE
  expect_match(predictmeans:::pm_sr_conv_advice(ft, boundary = FALSE)$text, "glmmTMBControl", fixed = TRUE)
  # binomial: nloptwrap stopped 6e-6 short of the optimum and failed the check; the default (bobyqa) passes
  fb <- semireg(cbind(r, 5 - r) ~ f + s(x, by = f), data = d, family = binomial())
  expect_identical(fb$semer@optinfo$optimizer, "bobyqa")
  expect_length(fb$semer@optinfo$conv$lme4$messages, 0)
  fn <- suppressWarnings(semireg(cbind(r, 5 - r) ~ f + s(x, by = f), data = d, family = binomial(),
                                 control = lme4::lmerControl(optimizer = "nloptwrap")))
  expect_gte(as.numeric(logLik(fb)), as.numeric(logLik(fn)) - 1e-8)
  # a singular fit is semireg's own advice (smooth_linear), not lme4's message
  expect_no_message(semireg(y ~ s(x) + s(z, bs = "cr", k = 5), data = transform(d, y = x + z + rnorm(n, sd = 0.3))))
})

test_that("a fit read back from a file: deviance function rebuilt from R data (review-semireg-2 F3)", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = runif(60), g = factor(rep(1:6, 10)), f = factor(rep(c("a", "b"), 30)))
  d$y <- sin(3*d$x) + rnorm(6)[d$g] + rnorm(60, sd = 0.3)
  d$w <- runif(60, 0.5, 2); d$o <- rnorm(60, sd = 0.1)
  fit <- semireg(y ~ f + s(x) + (1 | g), data = d, weights = w, offset = o)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  saveRDS(fit, path)                                  # saved before anything is cached
  back <- readRDS(path)                               # its C++ objects are gone ("NULL value passed as symbol address")
  v0 <- varcomp(fit)
  expect_equal(as.data.frame(varcomp(back)), as.data.frame(v0), tolerance = 0)
  s0 <- semipred(fit, covariate = "x", at = c(0.2, 0.7), unconditional = TRUE)$means
  expect_equal(semipred(back, covariate = "x", at = c(0.2, 0.7), unconditional = TRUE)$means, s0, tolerance = 0)
  p0 <- predictmeans(fit, "f")$means
  expect_equal(predictmeans(back, "f")$means, p0, tolerance = 0)
  # saved after the cache was filled (the cached Hessian keeps a deviance function too)
  saveRDS(fit, path)
  back2 <- readRDS(path)
  expect_equal(predictmeans(back2, "f")$means, p0, tolerance = 0)
  expect_equal(as.data.frame(varcomp(back2)), as.data.frame(v0), tolerance = 0)
})

test_that("update() of a gaussian fit keeps weights, offset and the smooth bases (before: dropped)", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = runif(80), g = factor(rep(1:8, 10)), h = factor(rep(1:4, 20)))
  d$y <- sin(3*d$x) + rnorm(8)[d$g]*0.5 + rnorm(80, sd = 0.3)
  d$w <- runif(80, 0.5, 2); d$o <- rnorm(80, sd = 0.1)
  f <- quiet(semireg(y ~ s(x) + (1 | g) + (1 | h), data = d, weights = w, offset = o))
  ll <- function(m) as.numeric(logLik(m))
  ref <- quiet(semireg(y ~ s(x) + (1 | g), data = d, weights = w, offset = o))
  expect_equal(ll(quiet(update(f$semer, ~ . - (1 | h)))), ll(ref), tolerance = 1e-6)              # was -48.2 vs -25.9
  expect_equal(ll(quiet(update(f$semer, y ~ x + (1 | s_x) + (1 | g)))), ll(ref), tolerance = 1e-6)  # written in full
  expect_equal(ll(quiet(update(f$semer, ~ . - (1 | s_x)))),
               ll(quiet(lme4::lmer(y ~ x + (1 | g) + (1 | h), data = d, weights = w, offset = o))), tolerance = 1e-6)
})

test_that("semireg() refits count an offset() term once (anova(), varcomp(), update())", {
  skip_on_cran()
  set.seed(9)
  d <- data.frame(x = runif(80), g = gl(8, 10), h = gl(4, 1, 80), o = rnorm(80), o2 = rnorm(80))
  d$y <- sin(3 * d$x) + d$o + 0.5 * d$o2 + rnorm(8, sd = 0.5)[d$g] + rnorm(80, sd = 0.3)
  d$k <- rpois(80, exp(0.5 + d$x + 0.3 * d$o + 0.2 * d$o2 + rnorm(8, sd = 0.3)[d$g]))
  ll <- function(m) as.numeric(logLik(m))
  fits <- list(
    term = semireg(y ~ s(x) + offset(o) + (1 | g) + (1 | h), data = d),
    both = semireg(y ~ s(x) + offset(o) + (1 | g), data = d, offset = 0.5 * o2),
    pois = semireg(k ~ s(x) + offset(0.3 * o) + (1 | g), data = d, family = poisson, offset = 0.2 * o2))
  for (nm in names(fits)) {
    m <- fits[[nm]]
    expect_equal(ll(predictmeans:::pm_sr_refit(m)), ll(m$semer), tolerance = 1e-6, label = nm)
  }
  # the null model of the smooth test, fitted directly
  m <- fits$term
  red <- predictmeans:::pm_sr_refit(m, drop = "s_x")
  expect_equal(ll(red), ll(lme4::lmer(y ~ x + offset(o) + (1 | g) + (1 | h), data = d)), tolerance = 1e-6)
  # no random term left (lm on the REML scale)
  lmr <- predictmeans:::pm_sr_refit(m, drop = "s_x", random = character(0))
  expect_equal(ll(lmr), as.numeric(logLik(lm(y ~ x + offset(o), data = d), REML = TRUE)), tolerance = 1e-8)
  # update(): dropping a random term, and '.' unchanged
  expect_equal(ll(update(m$semer, ~ . - (1 | h))),
               ll(semireg(y ~ s(x) + offset(o) + (1 | g), data = d)$semer), tolerance = 1e-6)
  expect_equal(ll(update(m$semer, ~ .)), ll(m$semer), tolerance = 1e-6)
  # only the random part may change (before: a new fixed part was ignored silently)
  expect_error(update(m$semer, ~ . - x), "only changes the random part")
  expect_error(update(m$semer, ~ . + o2), "only changes the random part")
  expect_error(update(m$semer, o2 ~ .), "only changes the random part")
  expect_error(update(m$semer, ~ . - (1 | g) - (1 | h) - (1 | s_x)), "no random term")
})

test_that("semireg() GLMMs: convergence check with glmer's parameter count; glmerControl() taken", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(x = runif(200), f = gl(4, 50), g = gl(20, 10))
  d$r <- rbinom(200, 10, plogis(sin(3 * d$x) + as.numeric(d$f) / 4 + rnorm(20, sd = 0.4)[d$g]))
  # 5 variance parameters + 8 fixed effects: more than lmerControl()'s 10, so
  # before the check was skipped (NULL) after the derivatives were computed
  m <- semireg(cbind(r, 10 - r) ~ f + s(x, by = f) + (1 | g), data = d, family = binomial)
  expect_identical(m$semer@optinfo$conv$lme4, list())
  expect_s3_class(m$refit$control, "glmerControl")
  # glmerControl()'s two optimizers (bobyqa, Nelder_Mead) reach the same fit
  m2 <- semireg(cbind(r, 10 - r) ~ f + s(x, by = f) + (1 | g), data = d, family = binomial,
                control = lme4::glmerControl())
  expect_equal(as.numeric(logLik(m2$semer)), as.numeric(logLik(m$semer)), tolerance = 1e-6)
  expect_error(semireg(cbind(r, 10 - r) ~ s(x) + (1 | g), data = d, family = binomial, control = list()),
               "must come from lme4::lmerControl")
  expect_error(semireg(r ~ s(x) + (1 | g), data = d, control = lme4::glmerControl()), "gaussian fit takes")
})

test_that("anova.semireg(joint = ): all blocks of a smooth tested at once (review-semireg-joint)", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = runif(200), z = runif(200), f = gl(3, 1, 200))
  d$y <- sin(3 * d$x) * cos(2 * d$z) + rnorm(200, sd = 0.3)
  f <- semireg(y ~ t2(x, z, k = 4) + f + s(x, by = f, k = 6), data = d)
  a <- anova(f)$smooth
  jt <- a[grepl("jointly", a$term), ]
  expect_identical(jt$term, c("s(x):f (3 blocks jointly)", "t2(x,z) (3 blocks jointly)"))
  # the statistic: the fit against the model without the three t2 blocks, fitted directly
  r <- semireg(y ~ x + z + x:z + f + s(x, by = f, k = 6), data = d)
  t2r <- jt[2, ]
  expect_equal(t2r$logLik.without, as.numeric(logLik(r$semer)), tolerance = 1e-6)
  expect_equal(t2r$LRT, 2 * (as.numeric(logLik(f$semer)) - as.numeric(logLik(r$semer))), tolerance = 1e-6)
  # the binomial(3, 1/2) mixture of chi2(0), ..., chi2(3)
  expect_equal(t2r$p.value, sum(stats::dbinom(1:3, 3, 0.5) * stats::pchisq(t2r$LRT, 1:3, lower.tail = FALSE)))
  # none, a set of one's own, and the stops
  expect_false(any(grepl("jointly", anova(f, joint = FALSE)$smooth$term)))
  own <- anova(f, joint = list(mine = c("t2_x_z_3", "s_x_f1")))$smooth
  expect_identical(own$term[grepl("jointly", own$term)], "mine (2 blocks jointly)")
  expect_error(anova(f, joint = list(a = c("t2_x_z_3", "nope"))), "Unknown smooth block")
  expect_error(anova(f, joint = list(a = "t2_x_z_3")), "two or more blocks")
  expect_error(anova(f, joint = list(c("t2_x_z_3", "s_x_f1"))), "named list")
  # the parametric bootstrap of varcomp(test = TRUE)
  b <- anova(f, joint = list(mine = c("t2_x_z_3", "s_x_f1")), joint_method = "bootstrap", nboot = 39)$smooth
  b <- b[grepl("jointly", b$term), ]
  expect_match(b$test, "parametric bootstrap")
  expect_true(b$p.value > 0 && b$p.value <= 1)
  # random curves have no joint row and do not stop anova(); by levels with ':' keep their joint row
  set.seed(3)
  dr <- data.frame(x = runif(150), z = runif(150), g = gl(5, 30), h = factor(rep(c("a:1", "b:2", "c:3"), 50)))
  dr$y <- sin(2 * pi * dr$x) + rnorm(5)[dr$g] + rnorm(150, sd = 0.3)
  fr <- semireg(y ~ s(x, k = 6) + (s(z, k = 5) | g), data = dr)
  expect_identical(anova(fr)$smooth$term, c("s_x", "s_z_g"))
  expect_identical(names(pm_sr_joint_sets(semireg(y ~ h + s(x, by = h, k = 6), data = dr), TRUE)), "s(x):h")
  # semireg_tmb()
  ft <- semireg_tmb(y ~ t2(x, z, k = 4), data = d)
  at <- anova(ft)$smooth
  expect_true(any(at$term == "t2(x,z) (3 blocks jointly)"))
})

test_that("advice joint_mixture: only for mixture joint rows with p in (0.05, 0.2]", {
  sm <- data.frame(term = c("t2(x,z) (3 blocks jointly)", "s(x):f (3 blocks jointly)", "t2_x_z_1"),
                   p.value = c(0.08, 0.5, 0.1),
                   test = c("binomial mixture of chi2(0..3)", "binomial mixture of chi2(0..3)", "0.5 chi2(0) + 0.5 chi2(1)"),
                   stringsAsFactors = FALSE)
  a <- pm_advice_joint_mixture(sm)
  expect_identical(a$id, "joint_mixture")
  expect_match(a$text, "t2(x,z) (p 0.08) uses", fixed = TRUE)
  expect_match(a$text, "joint_method = \"bootstrap\"", fixed = TRUE)
  expect_null(pm_advice_joint_mixture(transform(sm, p.value = c(0.03, 0.5, 0.1))))
  sm$test[1] <- "parametric bootstrap (99 draws)"
  expect_null(pm_advice_joint_mixture(sm))
  # Poisson fits: the mixture's 5% point is higher (up to 0.6)
  sm$test[1] <- "binomial mixture of chi2(0..3)"
  sm$p.value[1] <- 0.45
  expect_null(pm_advice_joint_mixture(sm))
  expect_match(pm_advice_joint_mixture(sm, gaussian = FALSE)$text, "Poisson")
  x <- pm_add_advice(structure(list(fixed = NULL, smooth = NULL), class = "pm_semi_anova"), pm_advice_joint_mixture(NULL))
  expect_identical(nrow(advice(x)), 0L)
})

test_that("a second REML start leaves a local optimum with variances at 0 (P5)", {
  skip_on_cran()
  set.seed(2)
  d <- cbind(expand.grid(col = 1:12, row = 1:10), trt = factor(sample(rep(1:6, 20))))
  d$y <- as.numeric(d$trt) / 2 + sin(d$col / 3) + cos(d$row / 4) + rnorm(120, sd = 0.3)
  fo <- y ~ trt + s(col, row, bs = "pspline2d", xt = list(grid = list(col = 1:12, row = 1:10), nseg = c(6, 4)))
  sr <- suppressMessages(semireg(fo, data = d))
  g <- mgcv::gam(fo, data = d, method = "REML")
  # lme4 alone stopped at -57.066; gam, gamm4 and 30 random starts of the same deviance function reach -56.958
  expect_equal(as.numeric(logLik(sr$semer)), -as.numeric(g$gcv.ubre), tolerance = 1e-6)
  a <- advice(sr)
  expect_true("reml_restart" %in% a$id)
  expect_match(a$text[a$id == "reml_restart"], "-57.066.*-56.958")
  # ... whatever the rounding (from the zeros set to 1 alone this y, or Windows, kept -57.066)
  y <- d$y
  for (k in 1:3) {
    set.seed(k)
    d$y <- y*(1 + 1e-7*rnorm(120))
    expect_equal(as.numeric(logLik(suppressMessages(semireg(fo, data = d))$semer)), -56.9582, tolerance = 1e-5)
  }
  d$y <- y
  # anova's refits start from the full fit too: a variance estimated at 0 gets LRT 0 (review of 2026-12-23: 0.21
  # when the reduced fit stopped at the local optimum the full fit had left)
  sm <- anova(sr)$smooth
  v0 <- !is.na(sm$variance) & sm$variance < 1e-8
  expect_true(any(v0))
  expect_equal(sm$LRT[v0], rep(0, sum(v0)), tolerance = 1e-6)
  # a fit whose restart finds nothing better keeps the first fit and says nothing
  set.seed(1)
  d$y <- as.numeric(d$trt) / 2 + sin(d$col / 3) + cos(d$row / 4) + rnorm(120, sd = 0.3)
  expect_false("reml_restart" %in% advice(suppressMessages(semireg(fo, data = d)))$id)
})
