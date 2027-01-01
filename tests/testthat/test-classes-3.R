# Less common fits against the same model from another package (dev/review-classes-3.md, A1-A13)

cl3_data <- function() {
  d <- pm_conf_data()
  d$t4 <- factor((stats::ave(seq_len(nrow(d)), d$Blk, FUN = seq_along) - 1) %% 4 + 1)
  d
}
cl3_in <- function(f) { environment(f) <- asNamespace("predictmeans"); f }
cl3_check <- function(m, what) { x <- quiet(pm_check(m)); x[grepl(what, x$check), , drop = FALSE] }

test_that("R2_model() of glmmTMB families agrees with the related model", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- cl3_data()
  r2 <- function(m) unlist(quiet(R2_model(m)))[1:2]
  gauss <- r2(quiet(glmmTMB::glmmTMB(y ~ A + x + (1 | Blk), d)))
  # a t or skew normal fit of normal data; the dispersion model with one value
  expect_equal(r2(quiet(glmmTMB::glmmTMB(y ~ A + x + (1 | Blk), d, family = glmmTMB::t_family(),
                                         start = list(psi = log(200)), map = list(psi = factor(NA))))), gauss,
               tolerance = 0.02)
  nb <- r2(quiet(glmmTMB::glmmTMB(cnt ~ A + x + (1 | Blk), d, family = glmmTMB::nbinom2)))
  zi <- r2(quiet(glmmTMB::glmmTMB(cnt ~ A + x + (1 | Blk), d, family = glmmTMB::nbinom2, ziformula = ~1)))
  expect_equal(zi, nb, tolerance = 0.02)                                 # (it was 0)
  expect_gt(zi[[1]], 0.3)
  bb <- r2(quiet(glmmTMB::glmmTMB(prop ~ A + x + (1 | Blk), d, family = glmmTMB::beta_family())))
  lg <- r2(quiet(glmmTMB::glmmTMB(stats::qlogis(prop) ~ A + x + (1 | Blk), d)))
  expect_equal(bb, lg, tolerance = 0.15)
  m <- quiet(glmmTMB::glmmTMB(ord ~ A + x + (1 | Blk), d, family = glmmTMB::ordinal()))
  expect_error(R2_model(m), "ordinal\\(\\) fit of glmmTMB")
  d$pr <- pmin(pmax(round(d$prop, 1), 0), 1)
  d$pr[1:3] <- 0
  m <- quiet(glmmTMB::glmmTMB(pr ~ A + x + (1 | Blk), d, family = glmmTMB::ordbeta()))
  expect_error(R2_model(m), "does not handle the glmmTMB family 'ordbeta'")
})

test_that("glmmPQL: the working lme fit, SEs of summary(), inner-outer df, back-transformed means", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- cl3_data()
  m <- MASS::glmmPQL(cnt ~ A * x + B, random = ~ 1 | Blk, family = poisson, data = d, verbose = FALSE)
  p <- quiet(predictmeans(m, "A"))
  # summary(fit): its SEs and df
  s <- summary(m)$tTable
  k <- quiet(contrastmeans(m, "B", ctrmatrix = c(-1, 1)))$contrasts
  expect_equal(c(k$estimate, k$std.error, k$df), unname(s["Bb2", 1:3]), tolerance = 1e-6)
  expect_equal(p$settings$df_method, "inner-outer")
  expect_equal(p$means$response, exp(p$means$estimate))
  g <- quiet(predictmeans(lme4::glmer(cnt ~ A * x + B + (1 | Blk), d, family = poisson), "A"))
  expect_equal(p$means$estimate, g$means$estimate, tolerance = 0.02)
  expect_equal(p$pairs$df, g$pairs$df)
  # the working model itself, fitted by lme
  w <- m$data
  l <- nlme::lme(zz ~ A * x + B, random = ~ 1 | Blk, data = w, weights = nlme::varFixed(~invwt), method = "ML")
  a <- quiet(varcomp(m))
  b <- quiet(varcomp(l))
  expect_equal(a$vcov, b$vcov, tolerance = 1e-3)
  expect_equal(a$SE, b$SE, tolerance = 1e-2)
  expect_equal(unlist(quiet(R2_model(m))), unlist(quiet(R2_model(l))), tolerance = 1e-3)
  for (f in list(CookD, permmodels, bootmodels)) expect_error(f(m), "penalized quasi-likelihood")
  expect_match(cl3_check(m, "Normality of residuals")$result, "not tested")
  expect_false("loglik_na" %in% advice(p)$id)
  # an offset and trials
  d$off <- log(d$x + 1)
  m <- MASS::glmmPQL(cnt ~ A + offset(off), random = ~ 1 | Blk, family = poisson, data = d, verbose = FALSE)
  g <- lme4::glmer(cnt ~ A + offset(off) + (1 | Blk), d, family = poisson)
  expect_equal(quiet(predictmeans(m, "A"))$means$estimate, quiet(predictmeans(g, "A"))$means$estimate, tolerance = 0.02)
  d$k <- stats::rbinom(nrow(d), 10, 0.4)
  m <- MASS::glmmPQL(cbind(k, 10 - k) ~ A, random = ~ 1 | Blk, family = binomial, data = d, verbose = FALSE)
  expect_equal(quiet(predictmeans(m, "A"))$means$response, as.vector(tapply(d$k, d$A, mean)) / 10, tolerance = 0.02)
})

test_that("rlm and the gam part of gamm(): clear stops, and pm_check() works", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  skip_if_not_installed("mgcv")
  d <- cl3_data()
  m <- MASS::rlm(y ~ A * B + x, d)
  for (f in list(CookD, permmodels, bootmodels, varcomp, R2_model)) expect_error(f(m), "robust fit")
  x <- cl3_check(m, "Interaction")
  expect_gt(x$p.value, 0)
  r <- cl3_in(function(m) pm_resid_data(m)$resid)(m)
  expect_equal(unname(r), unname(residuals(m) / m$s))
  g <- quiet(mgcv::gamm(y ~ A + s(x), random = list(Blk = ~1), data = d))
  for (f in list(permmodels, varcomp, R2_model, pm_equation)) expect_error(f(g$gam), "\\$lme \\(gamm\\)")
  expect_s3_class(quiet(predictmeans(g$gam, "A")), "predictmeans")
})

test_that("ordinal() fits of glmmTMB give what clmm() and clm() give", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  skip_if_not_installed("ordinal")
  d <- cl3_data()
  for (lk in c("logit", "probit")) {
    a <- quiet(glmmTMB::glmmTMB(ord ~ A * B + x + (1 | Blk), d, family = glmmTMB::ordinal(lk)))
    b <- quiet(ordinal::clmm(ord ~ A * B + x + (1 | Blk), data = d, link = lk))
    pa <- quiet(predictmeans(a, "A", mean_type = "prob"))
    pb <- quiet(predictmeans(b, "A", mean_type = "prob"))
    cols <- c("estimate", "std.error", "df", "p.value")
    expect_equal(pa$pairs[cols], pb$pairs[cols], tolerance = 1e-3)
    expect_equal(pa$means[c("estimate", "std.error")], pb$means[c("estimate", "std.error")], tolerance = 1e-3)
    num <- c("estimate", "std.error", "conf.low", "conf.high")
    expect_equal(pa$probs[num], pb$probs[num], tolerance = 1e-3)
    expect_equal(as.data.frame(pm_joint(a, "A"))$p.value, as.data.frame(pm_joint(b, "A"))$p.value, tolerance = 1e-2)
  }
  a <- quiet(glmmTMB::glmmTMB(ord ~ A + x, d, family = glmmTMB::ordinal()))
  expect_silent(pa <- predictmeans(a, "A"))
  pb <- quiet(predictmeans(ordinal::clm(ord ~ A + x, data = d), "A"))
  expect_equal(pa$pairs[c("estimate", "std.error", "df")], pb$pairs[c("estimate", "std.error", "df")], tolerance = 1e-4)
  for (f in list(CookD, permmodels, bootmodels, pm_check, residplot)) expect_error(f(a), "ordinal\\(\\) fit of glmmTMB")
})

test_that("clmm(): the class probabilities are those of the link it fitted", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  skip_if_not_installed("glmmTMB")
  d <- cl3_data()
  # (ordinal 2026.7.26 swaps cloglog and loglog with one random intercept; right or not, the observed shares decide)
  share <- as.vector(t(prop.table(table(d$A, d$ord), 1)))
  for (lk in c("cloglog", "loglog")) {
    b <- quiet(ordinal::clmm(ord ~ A + (1 | Blk), data = d, link = lk))
    p <- quiet(predictmeans(b, "A", mean_type = "prob"))
    c1 <- quiet(predictmeans(ordinal::clm(ord ~ A, data = d, link = p$settings$response$link), "A", mean_type = "prob"))
    expect_equal(p$probs$estimate, c1$probs$estimate, tolerance = 0.1)
    expect_equal(p$probs$estimate, share, tolerance = 0.15)
    expect_equal("clmm_link_swapped" %in% advice(p)$id, p$settings$response$link != lk)
    if (p$settings$response$link == "cloglog") {
      a <- quiet(glmmTMB::glmmTMB(ord ~ A + (1 | Blk), d, family = glmmTMB::ordinal("cloglog")))
      expect_equal(quiet(predictmeans(a, "A", mean_type = "prob"))$probs$estimate, p$probs$estimate, tolerance = 1e-3)
    }
  }
  # two random terms: fitted as asked
  d$g <- factor(rep(1:12, 8))
  b <- quiet(ordinal::clmm(ord ~ A + (1 | Blk) + (1 | g), data = d, link = "loglog"))
  expect_equal(quiet(predictmeans(b, "A"))$settings$response$link, "loglog")
})

test_that("pm_check(): interactions of classes without a Type III table = the Type III test of lm()", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  d <- cl3_data()
  f <- y ~ A * B + x + A:x
  a <- cl3_check(mgcv::gam(f, data = d), "Interaction")
  b <- cl3_check(lm(f, d), "Interaction")
  expect_equal(a$p.value, b$p.value, tolerance = 1e-8)
  # three factors and a covariate by covariate term
  d$C <- factor(d$r)
  f <- y ~ A * B * C + x
  a <- cl3_check(mgcv::gam(f, data = d), "Interaction")
  b <- cl3_check(lm(f, d), "Interaction")
  expect_equal(a$p.value, b$p.value, tolerance = 1e-8)
  d$z <- d$cnt
  a <- cl3_check(mgcv::gam(y ~ A + x * z, data = d), "Interaction")
  b <- cl3_check(lm(y ~ A + x * z, d), "Interaction")
  expect_equal(a$p.value, b$p.value, tolerance = 1e-8)
  skip_if_not_installed("quantreg")
  a <- cl3_check(quantreg::rq(y ~ A * x, data = d), "Interaction")
  expect_true(a$p.value > 0 && a$p.value < 1)
})

test_that("quantile residuals: gam nb(), nbinom1, nbinom12, zero inflation and a dispersion model", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  skip_if_not_installed("mgcv")
  set.seed(1)
  n <- 3000
  e <- data.frame(x = stats::rnorm(n), g = gl(3, 1, n))
  mu <- exp(0.8 + 0.3 * e$x)
  zero <- stats::runif(n) < 0.3
  e$zinb <- ifelse(zero, 0, stats::rnbinom(n, size = 2, mu = mu))
  e$zip <- ifelse(zero, 0, stats::rpois(n, mu))
  e$nb12 <- stats::rnbinom(n, size = mu^2 / (mu * 0.5 + mu^2 / 4), mu = mu)
  e$nb1 <- stats::rnbinom(n, size = mu / 0.5, mu = mu)
  e$nbg <- stats::rnbinom(n, size = c(1, 3, 9)[e$g], mu = mu)
  tmb <- function(...) quiet(glmmTMB::glmmTMB(..., data = e))
  fits <- list(tmb(zinb ~ x, family = glmmTMB::nbinom2, ziformula = ~1), tmb(zip ~ x, family = poisson, ziformula = ~1),
               tmb(nb12 ~ x, family = glmmTMB::nbinom12), tmb(nb1 ~ x, family = glmmTMB::nbinom1),
               tmb(nbg ~ x, family = glmmTMB::nbinom2, dispformula = ~g),
               mgcv::gam(nb1 ~ x, data = e, family = mgcv::nb()))
  res <- cl3_in(function(m) pm_resid_data(m)$resid)
  for (m in fits) expect_gt(suppressWarnings(stats::ks.test(res(m), "pnorm"))$p.value, 0.01)
  expect_s3_class(quiet(pm_check(fits[[6]])), "pm_check")
})

test_that("counts without quantile residuals: no test of normality", {
  skip_on_cran()
  d <- cl3_data()
  expect_match(cl3_check(glm(cnt ~ A + x, quasipoisson, d), "Normality")$result, "not tested")
  expect_match(cl3_check(glm(cnt ~ A + x, poisson, d), "Normality")$result, "Shapiro")
  skip_if_not_installed("geepack")
  o <- d[order(d$Blk), ]
  m <- geepack::geeglm(cnt ~ A + x, family = poisson, id = Blk, data = o)
  expect_match(cl3_check(m, "Normality")$result, "not tested")
})

test_that("gee::gee fits: slopes and data; permmodels() names a structure lmer does not have", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- cl3_data()
  m <- quiet(glmmTMB::glmmTMB(y ~ A + x + toep(t4 + 0 | Blk), d))
  expect_error(permmodels(m, nperm = 5, ncore = 1), "toep\\(t4 \\+ 0 \\| Blk\\)")
  expect_no_error(quiet(permmodels(m, nperm = 5, ncore = 1, refit = FALSE)))
  skip_if_not_installed("gee")
  o <- d[order(d$Blk), ]
  m <- NULL
  utils::capture.output(m <- quiet(gee::gee(y ~ A + x, id = Blk, data = o, corstr = "independence")))
  s <- quiet(pm_slopes(m, "x"))$slopes
  expect_equal(s$estimate, unname(coef(m)["x"]))
  expect_equal(s$std.error, sqrt(m$robust.variance["x", "x"]), tolerance = 1e-6)
  expect_equal(nrow(quiet(pm_data(m))), nrow(o))
})
