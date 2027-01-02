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

## ---- the Rule 1 review of 2027-01-01 (dev/review-classes-3.md, "Review") ----

test_that("clmm: the link fitted is found with an offset and with model = FALSE; else the advice says so", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  d <- cl3_data()
  d$o <- d$x / 2
  d$ord <- cut(as.numeric(d$x) + stats::qlogis((seq_len(nrow(d)) * 7 %% 97 + 1) %% 89 / 90 + 0.005),
               c(-Inf, -1, 0.5, 2, Inf), labels = 1:4, ordered_result = TRUE)
  a <- quiet(ordinal::clmm(ord ~ A + (1 | Blk), data = d, link = "cloglog"))
  ref <- pm_clmm_link(a)$link                                       # (ordinal may correct the swap one day)
  expect_null(pm_clmm_link(a)$pm_link_unknown)
  for (m in list(quiet(ordinal::clmm(ord ~ A + offset(o) + (1 | Blk), data = d, link = "cloglog")),
                 quiet(ordinal::clmm(ord ~ A + (1 | Blk), data = d, link = "cloglog", model = FALSE)))) {
    expect_identical(pm_clmm_link(m)$link, ref)
    expect_null(pm_clmm_link(m)$pm_link_unknown)
  }
  # the data changed since: it cannot be told
  dd <- d
  m <- quiet(ordinal::clmm(ord ~ A + (1 | Blk), data = dd, link = "cloglog", model = FALSE))
  dd$ord <- rev(dd$ord)
  expect_match(advice(quiet(predictmeans(m, "A")))$text, "could not be checked", all = FALSE)
  # random slopes are fitted with the link named: left alone
  m <- quiet(ordinal::clmm(ord ~ A + x + (1 + x | Blk), data = d, link = "loglog"))
  expect_null(pm_clmm_link(m)$pm_link_unknown)
  expect_identical(pm_clmm_link(m)$link, "loglog")
  m <- quiet(ordinal::clmm(ord ~ A + offset(o) + (1 | Blk), data = d))
  expect_error(quiet(bootmodels(m, nsim = 2)), "offsets")
})

test_that("R2_model() and variances of glmer fits with a dispersion = glmmTMB", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(1)
  d <- data.frame(g = gl(40, 15))
  d$x <- rnorm(600)
  d$y <- rgamma(600, 4, 4 / exp(1 + 0.3 * d$x + rnorm(40, 0, 0.5)[d$g] + rnorm(40, 0, 0.2)[d$g] * d$x))
  a <- quiet(lme4::glmer(y ~ x + (1 | g), d, family = Gamma("log")))
  b <- quiet(glmmTMB::glmmTMB(y ~ x + (1 | g), d, family = Gamma("log")))
  ra <- unlist(quiet(R2_model(a)))
  expect_equal(ra, unlist(quiet(R2_model(b))), tolerance = 0.03)
  expect_equal(ra[["Random"]], ra[["g"]], tolerance = 1e-8)
  expect_equal(mean(pm_working(a)$resvar), sigma(a)^2, tolerance = 1e-8)
  # a term with lme4's own structure: not multiplied by sigma^2
  skip_if_not(utils::packageVersion("lme4") >= "2.0")
  m <- quiet(lme4::glmer(y ~ x + cs(x | g), d, family = Gamma("log")))
  v <- as.matrix(lme4::VarCorr(m)$g)
  expect_equal(as.numeric(diag(as.matrix(pm_mer_varcorr(m)$g))), as.numeric(diag(v)), tolerance = 1e-6)
})

test_that("glmmTMB dispersion models: random effects, an offset, a covariate alone, by row", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(11)
  n <- 480
  d <- data.frame(g = gl(16, 30), h = gl(12, 1, n), x = rnorm(n), o = log(rep(c(0.3, 3), n / 2)))
  d$y <- 1 + 0.5 * d$x + rnorm(16, 0, 0.5)[d$g] + rnorm(n) * exp(d$o)
  d$z <- 1 + 0.5 * d$x + rnorm(16, 0, 0.5)[d$g] + rnorm(n) * exp(rnorm(12)[d$h])
  for (m in list(quiet(glmmTMB::glmmTMB(z ~ x + (1 | g), d, dispformula = ~ 1 + (1 | h))),
                 quiet(glmmTMB::glmmTMB(y ~ x + (1 | g), d, dispformula = ~ offset(o))),
                 quiet(glmmTMB::glmmTMB(y ~ x + (1 | g), d, dispformula = ~ 0 + o)))) {
    expect_equal(pm_tmb_moments(m)$resvar, as.vector(predict(m, type = "disp"))^2, tolerance = 1e-5)
  }
})

test_that("glmmPQL: plots on one scale, log(x) and cbind(), pm_data() with an offset, residual df", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- cl3_data()
  d$off <- log(d$x - min(d$x) + 1)
  m <- quiet(MASS::glmmPQL(cnt ~ A * B + log(x - min(x) + 1) + offset(off), ~ 1 | Blk, poisson, d, verbose = FALSE))
  r <- pm_resid_data(m)
  expect_equal(r$x, as.vector(fitted(m)), tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(r$observed, d$cnt)
  expect_equal(r$fitted, exp(r$x))
  expect_true(all(is.finite(quiet(R2_model(m)))))
  expect_false(anyNA(quiet(varcomp(m))$SE))
  expect_equal(nrow(pm_data(m)), nrow(d))
  expect_equal(nrow(pm_data(m, data = d)), nrow(d))
  m <- quiet(MASS::glmmPQL(cnt ~ A * B + x, ~ 1 | Blk, poisson, d, verbose = FALSE))
  g <- quiet(lme4::glmer(cnt ~ A * B + x + (1 | Blk), d, poisson))
  expect_equal(quiet(predictmeans(m, "A", df_method = "residual"))$pairs$df,
               quiet(predictmeans(g, "A", df_method = "residual"))$pairs$df)
})

test_that("pm_check(): a wild count is flagged, skewed counts are not", {
  skip_on_cran()
  skip_if_not_installed("geepack")
  set.seed(3)
  d <- data.frame(A = gl(3, 1, 180), k = gl(18, 10), x = rnorm(180))
  d$y <- rpois(180, exp(0.2 + 0.3 * d$x + rnorm(18, 0, 0.5)[d$k]))
  look <- function(m) {
    r <- as.data.frame(quiet(pm_check(m)))
    r$look[grepl("^Outliers", r$check)]
  }
  expect_false(look(glm(y ~ A + x, quasipoisson, d)))
  expect_false(look(geepack::geeglm(y ~ A + x, family = poisson, id = k, data = d)))
  d$y[20] <- 90
  expect_true(look(glm(y ~ A + x, quasipoisson, d)))
  expect_true(look(geepack::geeglm(y ~ A + x, family = poisson, id = k, data = d)))
  d$s <- rbinom(180, 10, 0.1)
  d$s[7] <- 10
  expect_true(look(suppressWarnings(glm(cbind(s, 10 - s) ~ A + x, quasibinomial, d))))
})

test_that("pm_check(): interactions with covariates = the Type III test of lm(), whatever the coding", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  d <- cl3_data()
  d$z <- d$cnt - mean(d$cnt) + d$x^2
  d$w <- d$x - min(d$x) + 1
  d3 <- transform(d, A = relevel(A, nlevels(A)))
  for (f in list(y ~ A * x * z, y ~ A * B * x, y ~ A + A:x, y ~ A * log(w), y ~ A * poly(x, 2))) {
    b <- cl3_check(lm(f, d), "Interaction")$p.value
    expect_false(anyNA(b))
    expect_equal(cl3_check(mgcv::gam(f, data = d), "Interaction")$p.value, b, tolerance = 1e-8)
    expect_equal(cl3_check(mgcv::gam(f, data = d3), "Interaction")$p.value, b, tolerance = 1e-8)
  }
  de <- droplevels(d[!(d$A == levels(d$A)[2] & d$B == levels(d$B)[2]), ])                # (an empty cell)
  expect_equal(cl3_check(mgcv::gam(y ~ A * B + x, data = de), "Interaction")$p.value,
               cl3_check(lm(y ~ A * B + x, de), "Interaction")$p.value, tolerance = 1e-6)
})

test_that("negative binomial with theta given, gaulss rows, rlm plots, gee rows", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  skip_if_not_installed("MASS")
  d <- cl3_data()
  a <- pm_resid_data(quiet(mgcv::gam(cnt ~ A + x, data = d, family = mgcv::negbin(2))))
  b <- pm_resid_data(quiet(glm(cnt ~ A + x, MASS::negative.binomial(2), d)))
  expect_equal(a$resid, b$resid, tolerance = 1e-4)
  g <- quiet(mgcv::gam(list(y ~ A + x, ~ 1), data = d, family = mgcv::gaulss()))
  expect_equal(nrow(pm_resid_data(g)), nrow(d))
  p <- quiet(residplot(quiet(MASS::rlm(y ~ A + x, d)), plot = FALSE))
  expect_false(identical(p[[4]]$labels$title, "Cook's distance"))
  skip_if_not_installed("gee")
  dn <- d
  dn$x[4] <- NA
  utils::capture.output(m <- quiet(gee::gee(cnt ~ A + x, id = Blk, data = dn, family = poisson)))
  expect_identical(rownames(pm_data(m)), rownames(dn)[-4])
})

## ---- the Rule 1 review of 2027-01-02 ----

test_that("glmmTMB dispersion models: no function takes sigma() for the variance of every row", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(11)
  n <- 480
  d <- data.frame(g = gl(16, 30), h = gl(12, 1, n), A = gl(3, 1, n), x = rnorm(n), o = log(rep(c(0.3, 3), n / 2)))
  d$x2 <- d$x
  d$y <- 1 + 0.5 * d$x + rnorm(16, 0, 0.5)[d$g] + rnorm(n) * exp(d$o)
  for (f in list(~ 0 + o, ~ offset(o), ~ 1 + (1 | h), ~ 0 + (1 | h), ~ x + x2)) {
    m <- quiet(glmmTMB::glmmTMB(y ~ A + x + (1 | g), d, dispformula = f))
    v <- mean(predict(m, type = "disp")^2)
    expect_equal(mean(pm_tmb_moments(m)$resvar), v, tolerance = 1e-5)
    expect_equal(attr(quiet(R2_model(m, method = "nakagawa")), "variances")[["observation"]], v, tolerance = 1e-5)
    expect_lt(unlist(quiet(R2_model(m)))[["Total"]], 0.5)
    tab <- quiet(varcomp(m))
    expect_identical(rownames(tab), "g.(Intercept)")
    expect_output(print(tab), "differs by row")
    expect_true(any(grepl("differs by row", pm_publish(tab)$notes$text)))
    expect_true(is.na(pm_sigma2(m)))
  }
  d$z <- exp(d$y / 4)
  m <- quiet(glmmTMB::glmmTMB(log(z) ~ A + (1 | g), d, dispformula = ~ 0 + o))
  expect_error(quiet(predictmeans(m, "A", bias_adjust = TRUE)), "differs by row.*'sigma'")
  # without a dispersion model as before
  m <- quiet(glmmTMB::glmmTMB(y ~ x + (1 | g), d))
  expect_equal(attr(quiet(R2_model(m, method = "nakagawa")), "variances")[["observation"]], sigma(m)^2)
  expect_equal(quiet(varcomp(m))["residual", "vcov"], sigma(m)^2, tolerance = 1e-6)
  # counts: random effects alone in the dispersion model
  set.seed(3)
  d <- data.frame(g = gl(20, 20), x = rnorm(400))
  d$y <- rnbinom(400, mu = exp(1 + 0.3 * d$x + rnorm(20, 0, 0.4)[d$g]), size = 3)
  m <- quiet(glmmTMB::glmmTMB(y ~ x + (1 | g), d, glmmTMB::nbinom2, dispformula = ~ 0 + (1 | g)))
  expect_lt(unlist(quiet(R2_model(m)))[["Total"]], 0.5)
  expect_equal(nrow(quiet(pm_resid_data(m))), 400)
})

test_that("gaussian fits with a log link: the residual variance of both R2 methods is on the log scale", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(2)
  d <- data.frame(g = gl(30, 10), x = rnorm(300))
  d$y <- exp(1.5 + 0.2 * d$x + rnorm(30, 0, 0.3)[d$g]) + rnorm(300, 0, 1.2)
  d$y <- pmax(d$y, 0.1)
  a <- quiet(lme4::glmer(y ~ x + (1 | g), d, family = gaussian("log"), start = list(fixef = c(1.5, 0), theta = 0.3)))
  b <- quiet(glmmTMB::glmmTMB(y ~ x + (1 | g), d, family = gaussian("log")))
  na <- quiet(R2_model(a, method = "nakagawa"))
  expect_equal(attr(na, "variances")[["observation"]], mean(sigma(a)^2 / fitted(a)^2), tolerance = 1e-8)
  expect_equal(unlist(na)[["Conditional"]], unlist(quiet(R2_model(b, method = "nakagawa")))[["Conditional"]],
               tolerance = 0.02)
})

test_that("rare counts: one event among zeros is no outlier, a wild count is", {
  skip_on_cran()
  skip_if_not_installed("geepack")
  look <- function(m) {
    r <- as.data.frame(quiet(pm_check(m)))
    r$look[grepl("^Outliers", r$check)]
  }
  d <- data.frame(y = replace(numeric(100), 7, 1), x = rep(c(-1, 1, 0, 0), 25), k = gl(20, 5))
  expect_false(look(geepack::geeglm(y ~ x, family = poisson, id = k, data = d)))
  expect_false(look(glm(y ~ x, quasipoisson, d)))
  d$y[c(20, 50, 80)] <- 1
  d$y[7] <- 15                                                       # (its residual is 2.9: it inflates the dispersion)
  expect_true(look(glm(y ~ x, quasipoisson, d)))
  expect_match(quiet(pm_check(glm(y ~ x, quasipoisson, d)))$note, "how unlikely such a count is", all = FALSE)
})

test_that("se_ranef() of a Gamma glmer fit solves the mixed model equations, however lme4 scales its weights", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(g = gl(40, 15), x = rnorm(600))
  d$y <- rgamma(600, 4, 4 / exp(1 + 0.3 * d$x + rnorm(40, 0, 0.5)[d$g]))
  ways <- if ("disp_method" %in% names(formals(lme4::glmerControl))) c("moment", "old/buggy") else ""
  for (w in ways) {
    ctl <- if (nzchar(w)) lme4::glmerControl(disp_method = w) else lme4::glmerControl()
    m <- quiet(lme4::glmer(y ~ x + (1 | g), d, family = Gamma("log"), control = ctl))
    C <- cbind(as.matrix(lme4::getME(m, "X")), as.matrix(lme4::getME(m, "Z")))
    P <- crossprod(C) / sigma(m)^2                                    # (Gamma, log link: each weight is 1/sigma^2)
    i <- 2 + seq_len(40)
    P[i, i] <- P[i, i] + diag(1 / lme4::VarCorr(m)$g[1], 40)
    expect_equal(quiet(se_ranef(m))$std.error, sqrt(diag(solve(P)))[i], tolerance = 1e-5, ignore_attr = TRUE)
  }
})
