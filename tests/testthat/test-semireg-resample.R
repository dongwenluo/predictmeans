# simulate(), bootmodels(), permmodels() and CookD() of semireg() fits (R/semireg-resample.R): every refit and every
# simulation has the smooths' own design

rs_data <- function() {
  d <- expand.grid(time = 1:8, A = factor(c("a1", "a2", "a3")), Block = factor(1:6))
  set.seed(4)
  d$wp <- interaction(d$Block, d$A)
  d$y <- sin(d$time/2) + 0.3*(d$A == "a2") + rnorm(6, 0, 0.5)[d$Block] + rnorm(18, 0, 0.3)[d$wp] + rnorm(144, 0, 0.4)
  d$n <- rpois(144, exp(1 + d$y/2))
  d$b <- rbinom(144, 8, plogis(d$y))
  d$o <- runif(144)
  d$w <- rep(c(0.1, 10), 72)
  d
}

# the design of the fit's one smooth, with its name in the refit
rs_Z <- function(fit) as.matrix(fit$refit$smoothZ[[1]])

test_that("a refit to the fit's own response is the fit, for both engines, with weights and offsets", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- rs_data()
  fits <- list(quiet(semireg(y ~ A + s(time, k = 5) + offset(o) + (1 | Block), data = d, weights = w)),
               quiet(semireg(n ~ A + s(time, k = 5) + offset(o) + (1 | Block), data = d, family = poisson)),
               quiet(semireg(cbind(b, 8 - b) ~ A + s(time, k = 5) + (1 | Block), data = d, family = binomial)),
               quiet(semireg_tmb(y ~ A + s(time, k = 5) + offset(o) + (1 | Block), data = d, weights = w)),
               quiet(semireg_tmb(n ~ A + s(time, k = 5) + offset(o) + (1 | Block), data = d, family = poisson)))
  own <- list(d$y, d$n, cbind(d$b, 8 - d$b), d$y, d$n)
  for (i in seq_along(fits)) {
    bp <- pm_boot_parts(pm_semer_for_refits(fits[[i]]))
    r <- bp$refit(own[[i]])
    expect_equal(as.numeric(logLik(r)), as.numeric(logLik(fits[[i]]$semer)), tolerance = 1e-6)
    expect_equal(unname(pm_fixef(r)), unname(pm_fixef(fits[[i]]$semer)), tolerance = 1e-4)
    # the null model keeps the smooth and the blocks, without the fixed terms
    expect_named(pm_fixef(bp$null_fit), "(Intercept)")
    expect_identical(sort(vapply(pm_re_terms(bp$null_fit), `[[`, "", "group")), c("Block", "s_time"))
  }
})

test_that("simulate() draws from the fitted model: mean, covariance, weights, estimated or new curves", {
  skip_on_cran()
  d <- rs_data()
  N <- 3000
  fit <- quiet(semireg(y ~ A + s(time, k = 5) + offset(o) + (1 | Block), data = d, weights = w))
  m <- fit$semer
  Z <- rs_Z(fit)
  B <- model.matrix(~ 0 + Block, d)
  v <- pm_mer_varcorr(m)
  b <- as.vector(as.matrix(lme4::getME(m, "Z")) %*% lme4::getME(m, "b")) - B %*% lme4::ranef(m)$Block[[1]]
  eta <- as.vector(lme4::getME(m, "X") %*% lme4::fixef(m)) + d$o
  V0 <- v$Block[1]*tcrossprod(B) + diag(sigma(m)^2/d$w)
  check <- function(y, mu, V) {
    z <- (rowMeans(y) - mu)/sqrt(diag(V)/N)
    expect_lt(max(abs(z)), 4.5)
    C <- cov(t(y))
    expect_equal(unname(coef(lm(as.vector(C) ~ as.vector(V)))[2]), 1, tolerance = 0.05)
    expect_equal(unname(tapply(diag(C)/diag(V), d$w, mean)), array(c(1, 1)), tolerance = 0.03, ignore_attr = TRUE)
  }
  check(as.matrix(simulate(fit, N, seed = 1)), eta + as.vector(b), V0)
  V1 <- V0 + v$s_time[1]*tcrossprod(Z)
  check(as.matrix(simulate(fit, N, seed = 2, smooths = "new")), eta, V1)
  check(as.matrix(simulate(m, N, seed = 3)), eta, V1)
  # counts: the marginal mean exp(eta + v/2); the fit itself is not changed
  g <- quiet(semireg(n ~ A + s(time, k = 5) + (1 | Block), data = d, family = poisson))
  mu0 <- fitted(g$semer) + 0
  y <- as.matrix(simulate(g, 1000, seed = 1))
  mg <- g$semer
  bg <- as.vector(as.matrix(lme4::getME(mg, "Z")) %*% lme4::getME(mg, "b")) - B %*% lme4::ranef(mg)$Block[[1]]
  vb <- lme4::VarCorr(mg)$Block[1]
  mu <- exp(as.vector(lme4::getME(mg, "X") %*% lme4::fixef(mg)) + as.vector(bg) + vb/2)
  expect_lt(max(abs(rowMeans(y) - mu)/sqrt((mu + mu^2*(exp(vb) - 1))/1000)), 4.5)
  expect_identical(fitted(g$semer), mu0)
})

test_that("simulate(): reproducible, the shape of the response, the state of the random numbers restored", {
  d <- rs_data()
  fit <- quiet(semireg(y ~ A + s(time, k = 5) + (1 | Block), data = d))
  set.seed(9)
  s0 <- .Random.seed
  a <- simulate(fit, 2, seed = 5)
  expect_identical(.Random.seed, s0)
  expect_identical(a, simulate(fit, 2, seed = 5))
  expect_identical(dim(a), c(144L, 2L))
  expect_named(a, c("sim_1", "sim_2"))
  expect_error(simulate(fit, 1, smooth = "old"), "should be one of")
  expect_error(simulate(fit, 0), "nsim")
})

test_that("binomial fits: simulated cbind() responses", {
  skip_on_cran()
  d <- rs_data()
  b <- quiet(semireg(cbind(b, 8 - b) ~ A + s(time, k = 5) + (1 | Block), data = d, family = binomial))
  y <- simulate(b, 2, seed = 1)$sim_2
  expect_identical(dim(y), c(144L, 2L))
  expect_true(all(rowSums(y) == 8))
})

test_that("semireg_tmb(): simulate() holds the curve or draws it anew", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- rs_data()
  h <- semireg_tmb(n ~ A + s(time, k = 5) + (1 | Block), data = d, family = poisson)
  g <- quiet(semireg(n ~ A + s(time, k = 5) + (1 | Block), data = d, family = poisson))
  m1 <- rowMeans(as.matrix(simulate(h, 2000, seed = 1)))
  m2 <- rowMeans(as.matrix(simulate(g, 2000, seed = 1)))
  expect_equal(m1, m2, tolerance = 0.05, ignore_attr = TRUE)
  # with new curves the data sets differ more, about the straight line
  s <- function(how) mean(apply(as.matrix(simulate(h, 500, seed = 1, smooths = how)), 1, sd))
  expect_gt(s("new"), 1.1*s("estimated"))
  # the fit is as before
  expect_equal(simulate(h, 1, seed = 1), simulate(h, 1, seed = 1))
})

test_that("weights of an lmer fit count in the parametric bootstrap (lme4's simulate() ignores them)", {
  skip_on_cran()
  d <- rs_data()
  l <- quiet(lme4::lmer(y ~ A + (1 | Block), d, weights = w))
  y <- as.matrix(pm_simulate(l, 3000))
  v <- tapply(apply(y, 1, var), d$w, mean)
  expect_equal(as.vector(v), sigma(l)^2/c(0.1, 10) + lme4::VarCorr(l)$Block[1], tolerance = 0.05)
  # without weights: lme4's, as before
  l1 <- quiet(lme4::lmer(y ~ A + (1 | Block), d))
  set.seed(1)
  a <- pm_simulate(l1, 2)
  set.seed(1)
  expect_identical(a, simulate(l1, 2))
})

test_that("CookD() refits with the smooth's design: equal to lme() with the same design", {
  skip_on_cran()
  d <- rs_data()
  fit <- quiet(semireg(y ~ A + s(time, k = 5) + (1 | Block), data = d))
  X <- lme4::getME(fit$semer, "X")
  d$Zs <- rs_Z(fit)
  d$tl <- X[, "time"]
  d$one <- factor(rep(1, 144))
  ml <- function(k) nlme::lme(y ~ A + tl, random = list(one = nlme::pdIdent(~ Zs - 1), Block = ~ 1),
                              data = d[k, ], method = "ML", control = nlme::lmeControl(msTol = 1e-10, tolerance = 1e-9))
  m <- ml(1:144)
  b <- nlme::fixef(m)
  ref <- vapply(levels(d$Block), function(g) {
    r <- nlme::fixef(ml(d$Block != g)) - b
    sum(r * solve(vcov(m), r))/4
  }, 1)
  # (vcov() of an ML lme fit has the ML variances, as lmer)
  expect_equal(CookD(fit, group = "Block", plot = FALSE), ref, tolerance = 1e-3, ignore_attr = TRUE)
})

test_that("permmodels(): the identity gives p = 1 and the F tests are those of the model; seeds and cores", {
  skip_on_cran()
  d <- rs_data()
  fit <- quiet(semireg(y ~ A + s(time, k = 5) + (1 | Block) + (1 | wp), data = d))
  for (m in c("freedman-lane", "raw")) {
    z <- quiet(permmodels(fit, perms = cbind(1:144), method = m))
    expect_equal(z$ANOVA[["Perm_p_value"]], c(1, 1))
  }
  # (balanced: the KR F of anova() for the treatments, on whole plots)
  z <- quiet(permmodels(fit, nperm = 19, seed = 1))
  expect_equal(z$ANOVA["A", "F value"], anova(fit)$fixed["A", "F"], tolerance = 1e-3)
  expect_equal(quiet(permmodels(fit, nperm = 19, seed = 1, ncore = 2))$ANOVA, z$ANOVA)
  g <- quiet(semireg(n ~ A + s(time, k = 5) + (1 | Block), data = d, family = poisson))
  z <- quiet(permmodels(g, perms = cbind(1:144)))
  expect_equal(z$ANOVA[["Perm_p_value"]], c(1, 1))
  expect_error(permmodels(g, nperm = 9, method = "raw"), "freedman-lane")
})

test_that("bootmodels() of semireg fits", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- rs_data()
  d$y <- d$y + 2*(d$A == "a2")
  fit <- quiet(semireg(y ~ A + s(time, k = 5) + (1 | Block) + (1 | wp), data = d))
  z <- quiet(bootmodels(fit, nsim = 39, seed = 1))
  expect_equal(z$ANOVA["A", "Boot_p_value"], 1/40)
  expect_identical(z$ANOVA, quiet(bootmodels(fit, nsim = 39, seed = 1, ncore = 2))$ANOVA)
  h <- semireg_tmb(y ~ A + s(time, k = 5) + (1 | Block) + (1 | wp), data = d)
  expect_equal(quiet(bootmodels(h, nsim = 19, seed = 1))$ANOVA["A", "Boot_p_value"], 1/20)
})

test_that("fit$semer, whose formula has only the names of the smooths, is not refitted from it", {
  d <- rs_data()
  fit <- quiet(semireg(y ~ A + s(time, k = 5) + (1 | Block), data = d))
  f0 <- quiet(semireg(y ~ s(time, k = 5) + (1 | Block), data = d))
  for (f in list(CookD, permmodels, bootmodels)) expect_error(f(fit$semer),
                                                              "s_time\\) would be lost.*semireg\\(\\) fit itself")
  expect_error(permlmer(f0$semer, fit$semer), "Use anova\\(fit\\) or permmodels\\(fit\\)")
  expect_error(permlmer(f0, fit), "does not compare semireg\\(\\) fits")
  expect_error(predictmeans(fit, "A", permlist = list(1)), "permmodels\\(fit\\) itself")
})

test_that("varcomp() of a glmer-type semireg fit with a variance at 0 has the SEs of the glmmTMB fit", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- rs_data()
  g <- quiet(semireg(n ~ A + s(time, k = 5) + (1 | Block) + (1 | wp), data = d, family = poisson))
  h <- quiet(semireg_tmb(n ~ A + s(time, k = 5) + (1 | Block) + (1 | wp), data = d, family = poisson))
  k <- c("Block.(Intercept)", "s_time.(Intercept)")
  a <- quiet(varcomp(g))[k, ]
  b <- quiet(varcomp(h))[k, ]
  expect_equal(a$SE, b$SE, tolerance = 0.01)
  expect_equal(a[["97.5 %"]], b[["97.5 %"]], tolerance = 0.02)
  # the deviance function is the fit's
  x <- c(lme4::getME(g$semer, "theta"), lme4::fixef(g$semer))
  expect_equal(pm_glmm_devfun(g$semer)(x), -2*as.numeric(logLik(g$semer)), tolerance = 1e-8)
})

test_that("binomial fits: a refit counts the trials once, given as cbind() or as weights", {
  skip_on_cran()
  set.seed(14)
  d <- expand.grid(r = 1:6, A = factor(1:2), B = factor(1:8))
  d$x <- runif(96)
  d$n <- rep(c(4, 6, 9), 32)
  d$k <- rbinom(96, d$n, plogis(sin(4*d$x) + rnorm(8, 0, 0.4)[d$B]))
  fits <- list(cbind = quiet(semireg(cbind(k, n - k) ~ A + s(x, k = 5) + (1 | B), data = d, family = binomial)),
               prop = quiet(semireg(k/n ~ A + s(x, k = 5) + (1 | B), data = d, weights = n, family = binomial)))
  if (requireNamespace("glmmTMB", quietly = TRUE)) {
    fits$tcbind <- quiet(semireg_tmb(cbind(k, n - k) ~ A + s(x, k = 5) + (1 | B), data = d, family = binomial))
    fits$tprop <- quiet(semireg_tmb(k/n ~ A + s(x, k = 5) + (1 | B), data = d, weights = n, family = binomial))
  }
  ll <- function(m) as.numeric(logLik(m))
  for (f in fits) {
    expect_equal(ll(quiet(pm_sr_refit(f))), ll(f$semer), tolerance = 1e-5)
    # to a new response in the fit's own form (a proportion or successes and failures)
    y <- simulate(f, 1, seed = 3)[[1]]
    s <- if (is.matrix(y)) y[, 1] else y*d$n
    expect_identical(is.matrix(y), is.matrix(model.response(model.frame(f$semer))))
    ref <- lme4::glmer(cbind(s, d$n - s) ~ A + x + (1 | B), data = d, family = binomial)
    r <- quiet(pm_sr_refit(f, y = y, drop = names(f$refit$smoothZ)))
    expect_equal(ll(r), ll(ref), tolerance = 1e-5)
  }
  # so the test of the smooth and Cook's distances are the same in every form
  lrt <- vapply(fits, function(f) quiet(anova(f))$smooth$LRT, 1)
  expect_equal(unname(lrt), rep(lrt[[1]], length(lrt)), tolerance = 1e-3)
  D <- lapply(fits[1:2], CookD, group = "B", plot = FALSE)
  expect_equal(D[[1]], D[[2]], tolerance = 1e-4)
})

test_that("bootmodels() of a glmmTMB fit of proportions counts the trials once", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(14)
  d <- expand.grid(r = 1:5, A = factor(1:2), B = factor(1:6))
  d$n <- 6
  d$k <- rbinom(60, 6, plogis(rnorm(6, 0, 0.4)[d$B]))
  a <- quiet(bootmodels(glmmTMB::glmmTMB(cbind(k, n - k) ~ A + (1 | B), d, family = binomial), nsim = 9, seed = 1))
  b <- quiet(bootmodels(glmmTMB::glmmTMB(k/n ~ A + (1 | B), d, weights = n, family = binomial), nsim = 9, seed = 1))
  expect_equal(a$permlist, b$permlist, tolerance = 1e-5)
})

test_that("permmodels(): an offset in the formula is taken out once", {
  skip_on_cran()
  set.seed(6)
  d <- expand.grid(r = 1:4, A = factor(1:3), B = factor(1:5))
  d$x <- runif(60)
  d$o <- rnorm(60)/2
  d$y <- sin(5*d$x) + rnorm(5, 0, 0.5)[d$B] + rnorm(60, 0, 0.4)
  d$yo <- d$y + d$o
  d$n <- rpois(60, exp(1 + d$y/2 + d$o))
  an <- function(f) quiet(permmodels(f, nperm = 9, seed = 1))$ANOVA
  a <- an(quiet(semireg(n ~ A + s(x, k = 5) + offset(o) + (1 | B), data = d, family = poisson)))
  b <- an(quiet(semireg(n ~ A + s(x, k = 5) + (1 | B), data = d, family = poisson, offset = o)))
  expect_equal(a, b, tolerance = 1e-3)
  skip_if_not_installed("glmmTMB")
  a <- an(quiet(semireg_tmb(yo ~ A + s(x, k = 5) + offset(o) + (1 | B), data = d)))
  b <- an(quiet(semireg_tmb(y ~ A + s(x, k = 5) + (1 | B), data = d)))
  expect_equal(a, b, tolerance = 1e-3)
})

test_that("simulate(): random curves (s(x) | g) are drawn anew, the smooths' curves held", {
  skip_on_cran()
  set.seed(14)
  d <- expand.grid(r = 1:10, P = factor(1:12))
  d$x <- runif(120)
  d$y <- sin(4*d$x) + rnorm(12, 0, 0.8)[d$P]*sin(5*d$x) + rnorm(120, 0, 0.2)
  f <- quiet(semireg(y ~ s(x, k = 6) + (s(x, k = 4) | P), data = d))
  s <- as.matrix(simulate(f, 3000, seed = 1))
  m <- f$semer
  part <- function(g) for (t in pm_re_terms(m)) if (t$group == g) {
    return(as.vector(lme4::getME(m, "Z")[, t$cols] %*% lme4::getME(m, "b")[t$cols]))
  }
  curve <- as.vector(lme4::getME(m, "X") %*% lme4::fixef(m)) + part("s_x")
  expect_gt(sd(part("s_x_P")), 0.1)
  z <- (rowMeans(s) - curve)/(apply(s, 1, sd)/sqrt(3000))
  expect_lt(max(abs(z)), 4.5)
})
