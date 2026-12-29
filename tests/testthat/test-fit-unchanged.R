## Every front end leaves the user's fit and data as they were (lme4 writes into the memory of the vectors it is given;
## found 2026-12-29: varcomp() overwrote the offset of a poisson semireg() fit with a variance at 0, and permmodels()
## then gave F = 1e-4 in place of 7.5), and the ways to write one model give one answer.

fu_state <- function(m) {
  M <- if (inherits(m, "semireg")) m$semer else m
  r <- M@resp
  p <- M@pp
  cp <- function(z) as.numeric(z) + 0
  c(list(frame = cp(unlist(lapply(M@frame, as.numeric))), offset = cp(r$offset), mu = cp(r$mu), wtres = cp(r$wtres),
         sqrtXwt = cp(r$sqrtXwt), beta0 = cp(p$beta0), delb = cp(p$delb), u0 = cp(p$u0), delu = cp(p$delu),
         theta = cp(p$theta), Lambdat = cp(p$Lambdat@x), RX = cp(p$RX()), vcov = cp(as.matrix(stats::vcov(M)))),
    if (inherits(m, "semireg")) list(CovMat = cp(m$CovMat), refit = cp(m$refit$offset)))
}

test_that("front ends leave the fit and the data unchanged", {
  skip_on_cran()
  set.seed(11)
  d <- expand.grid(r = 1:4, A = factor(1:3), B = factor(1:6))
  d$x <- runif(72)
  d$o <- rnorm(72)/3
  d$w <- rep(1:2, 36) + 0
  d$c <- rpois(72, exp(1 + d$o))
  e <- rnorm(72)
  d$y <- e - ave(e, d$B) + d$x + d$o                                     # block variance 0
  d$cc <- round(exp(1 + d$x))                                            # less variable than Poisson: variance 0
  d0 <- unserialize(serialize(d, NULL))
  fits <- quiet(list(
    glmer = lme4::glmer(cc ~ A + x + (1 | B), data = d, family = poisson, offset = o),
    lmer = lme4::lmer(y ~ A + x + (1 | B), data = d, weights = w, offset = o),
    semireg = semireg(y ~ A + s(x, k = 5) + (1 | B), data = d, weights = w, offset = o),
    semireg_pois = semireg(c ~ A + s(x, k = 5) + (1 | B), data = d, family = poisson, offset = o)))
  expect_equal(unname(lme4::getME(fits$glmer, "theta")), 0)
  expect_equal(min(lme4::getME(fits$semireg_pois$semer, "theta")), 0)
  calls <- list(
    means = function(m) predictmeans(m, "A"), joint = function(m) pm_joint(m, "A"),
    varcomp = function(m) varcomp(m, test = TRUE), ranef = function(m) se_ranef(m), check = function(m) pm_check(m),
    anova = function(m) anova(m), CookD = function(m) CookD(m, group = "B", plot = FALSE),
    curve = function(m) if (inherits(m, "semireg")) semipred(m, "A", "x", plot = FALSE) else
      covariatemeans(m, "A", "x", plot = FALSE),
    perm = function(m) permmodels(m, nperm = 5, seed = 1), boot = function(m) bootmodels(m, nsim = 3, seed = 1))
  for (k in names(fits)) for (g in names(calls)) {
    before <- fu_state(fits[[k]])
    quiet(calls[[g]](fits[[k]]))
    expect_equal(fu_state(fits[[k]]), before, tolerance = 1e-12, info = paste(k, g))
  }
  expect_identical(d, d0)
})

test_that("counts, proportions with trials, and the two ways to give an offset: one answer", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(3)
  d <- expand.grid(r = 1:4, A = factor(1:3), B = factor(1:6))
  d$x <- runif(72)
  d$n <- rep(c(4, 6, 9), 24)
  d$o <- rnorm(72)/3
  d$k <- rbinom(72, d$n, plogis(.5*(d$A == 2) + d$x + rnorm(6, 0, .5)[d$B]))
  d$c <- rpois(72, exp(1 + .3*(d$A == 2) + d$o + rnorm(6, 0, .4)[d$B]))
  answers <- function(m) {
    ck <- quiet(pm_check(m))
    list(pairs = quiet(predictmeans(m, "A", adj = "none"))$pairs[c("estimate", "std.error", "p.value")],
         varcomp = as.data.frame(quiet(varcomp(m, test = TRUE)))[c("vcov", "LRT")],
         check = ck$p.value, perm = quiet(permmodels(m, nperm = 5, seed = 1))$ANOVA,
         boot = quiet(bootmodels(m, nsim = 3, seed = 1))$ANOVA)
  }
  same <- function(a, b, what) expect_equal(answers(a), answers(b), tolerance = 1e-3, ignore_attr = TRUE, info = what)
  quiet({
    same(glmmTMB::glmmTMB(cbind(k, n - k) ~ A + x + (1 | B), data = d, family = binomial),
         glmmTMB::glmmTMB(k/n ~ A + x + (1 | B), data = d, family = binomial, weights = n), "glmmTMB trials")
    same(semireg(cbind(k, n - k) ~ A + s(x, k = 5) + (1 | B), data = d, family = binomial),
         semireg(k/n ~ A + s(x, k = 5) + (1 | B), data = d, family = binomial, weights = n), "semireg trials")
    same(semireg(c ~ A + s(x, k = 5) + (1 | B) + offset(o), data = d, family = poisson),
         semireg(c ~ A + s(x, k = 5) + (1 | B), data = d, family = poisson, offset = o), "semireg offset")
  })
})

test_that("randomized quantile residuals of glmmTMB binomial fits equal glm's, however the response is written", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(5)
  d <- data.frame(x = runif(60), n = rep(1:4, 15))
  d$k <- rbinom(60, d$n, .4)
  d$b <- rbinom(60, 1, .4)
  d$f <- factor(c("no", "yes")[d$b + 1])
  res <- function(m) unname(pm_qresid(m, "binomial", as.vector(fitted(m))))
  tmb <- function(f, ...) glmmTMB::glmmTMB(f, data = d, family = binomial, ...)
  ref <- res(glm(cbind(k, n - k) ~ x, data = d, family = binomial))
  expect_equal(res(tmb(cbind(k, n - k) ~ x)), ref, tolerance = 1e-5)
  expect_equal(res(tmb(k/n ~ x, weights = d$n)), ref, tolerance = 1e-5)
  ref <- res(glm(b ~ x, data = d, family = binomial))
  expect_equal(res(tmb(b ~ x)), ref, tolerance = 1e-5)
  expect_equal(res(tmb(f ~ x)), ref, tolerance = 1e-5)
})

test_that("the deviance function kept in a semireg() fit holds an X that R cannot move", {
  skip_on_cran()
  # lme4's C++ code keeps the address of X. R (seen in 4.4) moves a matrix held as a wrapper around shared data when
  # the data are asked for; the function then read the memory of another object: SEs of 5.9 instead of 0.85
  set.seed(1)
  d <- expand.grid(r = 1:8, t = 1:10)
  d$A <- gl(2, 1, 80)
  d$g <- factor(d$r)
  d$x <- runif(80)
  d$y <- sin(6*d$x) + rnorm(80) + rnorm(8)[d$g]
  l <- quiet(lme4::lmer(y ~ A + t + I(t^2) + (1 | g), d))
  devs <- list(semireg = quiet(semireg(y ~ A + t + I(t^2) + s(x) + (1 | g), data = d))$semer@semireg_info$devfun,
               lmer = pm_lmm_devfun(l))
  for (k in names(devs)) {
    f <- devs[[k]]
    pp <- environment(f)$pp
    th <- pp$theta + 0
    before <- f(th)
    X <- pp$X
    attr(X, "a") <- 1                                          # (shares the data of pp$X, then asks for them)
    invisible(crossprod(pp$X))
    rm(X)
    for (i in 1:20) {
      gc()
      z <- lapply(1:200, function(i) runif(length(pp$X)))
    }
    expect_identical(f(th), before, label = k)
  }
})
