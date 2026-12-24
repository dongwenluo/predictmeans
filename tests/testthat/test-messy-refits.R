## Refits with missing values: the rows of the full fit (2026-12-24)

test_that("a reduced model is fitted to the rows of the full fit (missing values in the term left out)", {
  skip_on_cran()
  d <- pm_conf_data()
  d$g <- factor(rep(1:12, 8))
  d$g[c(5, 9, 30, 31)] <- NA
  fits <- list(
    lmer = function(d) lme4::lmer(y ~ A + (1 | Blk) + (1 | g), d),
    exclude = function(d) lme4::lmer(y ~ A + (1 | Blk) + (1 | g), d, na.action = na.exclude),
    glmmTMB = function(d) glmmTMB::glmmTMB(y ~ A + (1 | Blk) + (1 | g), d))
  if (!requireNamespace("glmmTMB", quietly = TRUE)) fits$glmmTMB <- NULL
  for (f in fits) {
    v <- quiet(as.data.frame(varcomp(f(d), test = TRUE)))
    w <- quiet(as.data.frame(varcomp(f(d[!is.na(d$g), ]), test = TRUE)))
    expect_equal(v, w, tolerance = 1e-4)
    # (a variance estimated at 0: LRT 0 and p 1; from the refit on all rows it was 6.1 and 0.007)
    expect_equal(v["g.(Intercept)", "p.value"], 1, tolerance = 1e-3)
  }
})

test_that("permutations and refits use the rows of the fit: missing values, subset by position, unused columns", {
  skip_on_cran()
  d <- pm_conf_data()
  d$x[c(5, 9)] <- NA
  d$cnt[60] <- NA
  cl <- d[-c(5, 9, 60), ]
  tab <- function(m, ...) quiet(permmodels(m, nperm = 19, method = "raw", seed = 1, ...))[c("COEFFICENTS", "ANOVA")]
  m <- glm(cnt ~ A + x, poisson, d)
  ref <- tab(glm(cnt ~ A + x, poisson, cl))
  expect_equal(tab(m), ref)
  expect_equal(tab(m, data = d), ref)
  # subset by position: the data of a refit are the rows used, so the subset is not applied again
  d <- pm_conf_data()
  s <- nlme::lme(y ~ A * x, random = ~ 1 | Blk, data = d, subset = -(1:10))
  r <- nlme::lme(y ~ A * x, random = ~ 1 | Blk, data = d[-(1:10), ])
  expect_equal(quiet(CookD(s, plot = FALSE)), quiet(CookD(r, plot = FALSE)), tolerance = 1e-5)
  expect_equal(tab(s), tab(r), tolerance = 1e-5)
  # a missing value in a column the model does not use drops no row
  d$note <- NA
  expect_equal(tab(nlme::lme(y ~ A * x, random = ~ 1 | Blk, data = d)),
               tab(nlme::lme(y ~ A * x, random = ~ 1 | Blk, data = pm_conf_data())), tolerance = 1e-5)
})

test_that("weights and offsets that are not in the data stay with their rows in refits", {
  skip_on_cran()
  d <- pm_conf_data()
  set.seed(5)
  d$w <- runif(96, 0.5, 2)
  d$off <- runif(96, 0, 0.5)
  d$g <- factor(rep(1:12, 8))
  d$g[c(5, 9, 30, 31)] <- NA
  W <- d$w
  O <- d$off
  # (each pair: the vectors as columns of the data, and outside them)
  vt <- function(m) quiet(as.data.frame(varcomp(m, test = TRUE)))
  a <- vt(lme4::lmer(y ~ A + x + (1 | Blk) + (1 | g), d, weights = w, offset = off))
  expect_equal(vt(lme4::lmer(y ~ A + x + (1 | Blk) + (1 | g), d, weights = d$w, offset = O)), a)
  expect_false(anyNA(a[c("g.(Intercept)", "Blk.(Intercept)"), "p.value"]))
  d$x[c(3, 8)] <- NA
  cf <- function(r) quiet(r)$COEFFICENTS
  expect_equal(cf(bootmodels(lme4::lmer(y ~ A + x + (1 | Blk), d, weights = W), nsim = 9, seed = 1)),
               cf(bootmodels(lme4::lmer(y ~ A + x + (1 | Blk), d, weights = w), nsim = 9, seed = 1)))
  col <- glm(cnt ~ A + x, poisson, d, offset = off, subset = x < 1.6)
  out <- glm(cnt ~ A + x, poisson, d, offset = O, subset = x < 1.6)
  expect_equal(cf(bootmodels(out, nsim = 9, seed = 1)), cf(bootmodels(col, nsim = 9, seed = 1)))
  expect_equal(cf(permmodels(out, method = "raw", nperm = 9, seed = 1)),
               cf(permmodels(col, method = "raw", nperm = 9, seed = 1)))
  ck <- quiet(CookD(col, group = "Blk", plot = FALSE))
  expect_false(anyNA(ck))
  expect_equal(quiet(CookD(out, group = "Blk", plot = FALSE)), ck)
  skip_if_not_installed("glmmTMB")
  col <- glmmTMB::glmmTMB(cnt ~ A + x + (1 | Blk), d, family = poisson, weights = w, offset = off)
  out <- glmmTMB::glmmTMB(cnt ~ A + x + (1 | Blk), d, family = poisson, weights = W, offset = O)
  expect_equal(cf(bootmodels(out, nsim = 5, seed = 1)), cf(bootmodels(col, nsim = 5, seed = 1)), tolerance = 1e-5)
  expect_equal(quiet(CookD(out, group = "Blk", plot = FALSE)), quiet(CookD(col, group = "Blk", plot = FALSE)),
               tolerance = 1e-5)
})

test_that("varcomp(test = TRUE): a variance at 0 has p = 1, and a row without a test says why", {
  skip_on_cran()
  expect_identical(pm_lrt(c(5, 5, 5), c(5 - 2.5e-10, 5 + 1e-9, 4)), c(0, 0, 2))
  expect_true(is.na(pm_lrt(5, NA)))
  d <- pm_conf_data()
  d$g <- factor(rep(1:12, 8))
  m <- lme4::lmer(y ~ A + (1 | Blk) + (1 | g), d)
  testthat::local_mocked_bindings(pm_vc_refit_call = function(...) stop("no refit today"))
  expect_warning(suppressMessages(varcomp(m, test = TRUE)), "No test for .*no refit today")
})

test_that("the parametric bootstrap of a variance keeps the offset when no random term is left", {
  skip_on_cran()
  d <- pm_conf_data()
  set.seed(5)
  d$off <- 3*rnorm(96)
  d$yo <- d$y + d$off
  set.seed(9)
  d$g <- factor(sample(rep(1:8, 12)))
  p <- function(m) quiet(as.data.frame(varcomp(m, test = TRUE, test_method = "bootstrap", nboot = 99)))[1, "p.value"]
  expect_equal(p(lme4::lmer(yo ~ x + (1 | Blk), d, offset = off)), p(lme4::lmer(y ~ x + (1 | Blk), d)))
  expect_equal(p(lme4::lmer(yo ~ x + (1 | g), d, offset = off)), p(lme4::lmer(y ~ x + (1 | g), d)))
})

test_that("CookD() of lmer fits: weights, transformed variables and offsets; a failed refit says why", {
  skip_on_cran()
  d <- pm_conf_data()
  set.seed(5)
  d$w <- runif(96, 0.5, 2)
  d$ly <- log(d$y + 5)
  d$lx <- log(d$x + 1)
  d$z <- d$y - d$x
  ck <- function(m) quiet(CookD(m, group = "Blk", plot = FALSE))
  a <- ck(lme4::lmer(log(y + 5) ~ A + log(x + 1) + (1 | Blk), d, weights = w))
  expect_false(anyNA(a))
  expect_equal(a, ck(lme4::lmer(ly ~ A + lx + (1 | Blk), d, weights = w)), tolerance = 1e-5)
  b <- ck(lme4::lmer(y ~ A + offset(x) + (1 | Blk), d))
  expect_false(anyNA(b))
  expect_equal(b, ck(lme4::lmer(z ~ A + (1 | Blk), d)), tolerance = 1e-5)
  m <- glm(cnt ~ A, poisson, d)
  testthat::local_mocked_bindings(pm_refit = function(...) stop("no refit today"))
  expect_error(CookD(m, group = "Blk", plot = FALSE), "every refit without one of the groups failed .no refit today")
})

test_that("raw permutations: rows, weights and a transformed response", {
  skip_on_cran()
  d <- pm_conf_data()
  set.seed(5)
  d$w <- runif(96, 0.5, 2)
  d$ly <- log(d$y + 5)
  tab <- function(m, ...) {
    r <- quiet(permmodels(m, method = "raw", seed = 1, ...))
    list(unname(r$COEFFICENTS), unname(as.matrix(r$ANOVA)))
  }
  # lm with weights, without 'data' (a 'w' in the workspace must not be used)
  m <- lm(y ~ A + x, d, weights = w)
  w <- rev(d$w)^4
  expect_equal(tab(m, nperm = 19), tab(m, nperm = 19, data = d))
  s <- glm(cnt ~ A + x, poisson, d, subset = -(1:10))
  expect_equal(tab(s, nperm = 19, data = d[-(1:10), ]), tab(s, nperm = 19, data = d))
  # lme sorts the rows by group: a variable that is not in the data keeps the order of the data
  # (nlme looks for it in the workspace only)
  assign("pm_test_x", d$x, envir = globalenv())
  on.exit(rm("pm_test_x", envir = globalenv()))
  P <- cbind(1:96, c(2:1, 3:96))
  r <- quiet(permmodels(nlme::lme(y ~ B + pm_test_x, random = ~ 1 | Blk, data = d), method = "raw", perms = P))
  ref <- quiet(permmodels(nlme::lme(y ~ B + x, random = ~ 1 | Blk, data = d), method = "raw", perms = P))
  expect_equal(unname(r$COEFFICENTS), unname(ref$COEFFICENTS))
  # the response as modelled: with log(y + 5) every p-value was 1 (the permuted values were never used)
  for (f in list(function(f) nlme::lme(f, random = ~ 1 | Blk, data = d), function(f) nlme::gls(f, data = d))) {
    a <- tab(eval(bquote(.(f)(log(y + 5) ~ B + r))), nperm = 39)
    b <- tab(eval(bquote(.(f)(ly ~ B + r))), nperm = 39)
    expect_equal(a, b)
    expect_true(any(a[[1]][-1, ncol(a[[1]])] < 1))
  }
})

test_that("permlmer() and permmodels() say what is wrong", {
  skip_on_cran()
  d <- pm_conf_data()
  d$g <- factor(rep(1:12, 8))
  d$g[5] <- NA
  m0 <- lme4::lmer(y ~ A + (1 | Blk), d)
  expect_error(permlmer(m0, quiet(lme4::lmer(y ~ A + (1 | Blk) + (1 | g), d)), nperm = 9), "use 96 and 95 rows")
  expect_error(pm_same_response(1e6 + (1:9)/100, 1e6 + (9:1)/100), "different responses")   # (a large mean)
  expect_silent(pm_same_response(exp(log(d$y + 50)), d$y + 50))
  d$z <- rev(d$y)
  expect_error(permlmer(m0, quiet(lme4::lmer(z ~ A + B + (1 | Blk), d)), nperm = 9), "different responses")
  m <- glm(cnt ~ A + x, poisson, d)
  testthat::local_mocked_bindings(pm_refit = function(...) stop("no refit today"))
  expect_error(permmodels(m, method = "raw", nperm = 9), "the first one: no refit today")
})

## (references of the next tests: the rows a fit used, given as its data, or refits written out by hand)

test_that("a subset that repeats or reorders rows: refits use the rows of the fit in its order", {
  skip_on_cran()
  d <- pm_conf_data()
  set.seed(5)
  d$w <- runif(96, 0.5, 2)
  d$g <- factor(sample(rep(1:12, 8)))
  d$g[c(5, 9)] <- NA
  W <- d$w
  Z <- d$x
  ck <- function(m) {
    r <- quiet(CookD(m, group = "Blk", plot = FALSE))
    r[order(names(r))]
  }
  cf <- function(r) quiet(r)$COEFFICENTS
  set.seed(3)
  subs <- list(again = sample(96, replace = TRUE), order = sample(96), names = rev(rownames(d)))
  for (s in subs) {
    used <- d[s, ]
    a <- lme4::lmer(y ~ A + x + (1 | Blk), used, weights = w)
    b <- lme4::lmer(y ~ A + x + (1 | Blk), d, weights = W, subset = s)
    expect_equal(ck(b), ck(a), tolerance = 1e-5)
    a <- lm(y ~ A + x, used, weights = w)
    b <- lm(y ~ A + Z, d, weights = W, subset = s)                   # (weights and covariate outside the data)
    expect_equal(unname(ck(b)), unname(ck(a)))
    expect_equal(unname(cf(permmodels(b, method = "raw", nperm = 19, seed = 1))),
                 unname(cf(permmodels(a, method = "raw", nperm = 19, seed = 1))))
    expect_equal(quiet(predictmeans(lm(y ~ A + x, d, weights = w, subset = s), "A", adj = "none"))$means,
                 quiet(predictmeans(a, "A", adj = "none"))$means)
    a <- nlme::gls(y ~ A + x, used)
    assign("pm_test_s", s, envir = globalenv())                      # (nlme looks for it in the workspace only)
    b <- nlme::gls(y ~ A + x, d, subset = pm_test_s)
    expect_equal(cf(permmodels(b, method = "raw", nperm = 9, seed = 1)),
                 cf(permmodels(a, method = "raw", nperm = 9, seed = 1)))
  }
  rm("pm_test_s", envir = globalenv())
  s <- subs$again
  a <- quiet(varcomp(lme4::lmer(y ~ A + x + (1 | Blk) + (1 | g), d[s, ]), test = TRUE))
  b <- quiet(varcomp(lme4::lmer(y ~ A + x + (1 | Blk) + (1 | g), d, subset = s), test = TRUE))
  expect_equal(as.data.frame(b), as.data.frame(a), tolerance = 1e-5)
  skip_if_not_installed("glmmTMB")
  s <- subs$order
  a <- glmmTMB::glmmTMB(cnt ~ A + x + (1 | Blk), d[s, ], family = poisson, weights = w)
  b <- glmmTMB::glmmTMB(cnt ~ A + x + (1 | Blk), d, family = poisson, weights = W, subset = s)
  expect_equal(ck(b), ck(a), tolerance = 1e-5)
  expect_equal(cf(bootmodels(b, nsim = 9, seed = 1)), cf(bootmodels(a, nsim = 9, seed = 1)), tolerance = 1e-5)
})

test_that("refits after the data have changed: the fit's own values, or a stop", {
  skip_on_cran()
  d0 <- pm_conf_data()
  set.seed(5)
  w0 <- runif(96, 0.5, 2)
  P <- replicate(39, sample(96))
  tv <- function(yp, w) abs(summary(lm(yp ~ A + x, d0, weights = w))$coefficients[-1, "t value"])
  obs <- tv(d0$y, w0)
  hand <- (rowSums(apply(P, 2, function(p) tv(d0$y[p], w0)) >= obs - 1e-8) + 1)/40
  p <- function(m) {
    r <- quiet(permmodels(m, method = "raw", perms = P))$COEFFICENTS
    unname(r[-1, ncol(r)])
  }
  ck <- function(m) unname(quiet(CookD(m, group = "Blk", plot = FALSE)))
  d <- d0
  d$w <- w0
  m <- lm(y ~ A + x, d, weights = w)
  expect_equal(p(m), unname(round(hand, 4)))
  dist <- ck(m)
  d$w <- rev(d$w)^6                                                  # (weights changed: those of the fit are used)
  expect_equal(p(m), unname(round(hand, 4)))
  expect_equal(ck(m), dist)
  d$y[1] <- 99                                                       # (other data: the model frame has every variable)
  expect_equal(p(m), unname(round(hand, 4)))
  # a variable that the model frame does not hold: never another one of that name
  d <- d0
  m <- lm(y ~ A + log(x + 1), d)
  d$x[1] <- 99
  x <- rnorm(96)^2
  expect_error(p(m), "data of the fit have changed since it was made .*log\\(x \\+ 1\\)")
  expect_error(ck(m), "data of the fit have changed")
  d <- d0
  r <- lme4::lmer(y ~ A + log(x + 1) + (1 | Blk), d)
  d$x <- rev(d$x)
  expect_error(ck(r), "data of the fit have changed")
  # variables outside the data, inside a function: right with all rows, a stop when rows were left out
  Z <- d0$x
  expect_equal(p(lm(y ~ A + log(Z + 1), d0)), p(lm(y ~ A + log(x + 1), d0)))
  expect_error(p(lm(y ~ A + log(Z + 1), d0, subset = 1:60)), "not in its data .*log\\(Z \\+ 1\\)")
})

test_that("raw permutations of lme: p-values of a permutation written by hand", {
  skip_on_cran()
  d <- pm_conf_data()
  set.seed(7)
  d <- d[sample(96), ]                                               # (the groups are not in order)
  P <- replicate(19, sample(96))
  m <- nlme::lme(log(y + 5) ~ A + x, random = ~ 1 | Blk, data = d)
  X <- model.matrix(~ A + x, d)
  Z <- model.matrix(~ 0 + Blk, d)
  s2 <- as.numeric(nlme::VarCorr(m)[, "Variance"])
  e <- eigen(s2[1]*tcrossprod(Z) + s2[2]*diag(96), symmetric = TRUE)
  half <- function(k) e$vectors %*% (e$values^k*t(e$vectors))
  mu <- drop(X %*% nlme::fixef(m))
  r <- drop(half(-0.5) %*% (log(d$y + 5) - mu))
  tv <- function(m) abs(summary(m)$tTable[-1, "t-value"])
  T <- apply(P, 2, function(p) {
    d$v <- mu[p] + drop(half(0.5) %*% r[p])
    tv(nlme::lme(v ~ A + x, random = ~ 1 | Blk, data = d))
  })
  a <- quiet(permmodels(m, method = "raw", perms = P))$COEFFICENTS
  expect_equal(unname(a[-1, ncol(a)]), unname(round((rowSums(T >= tv(m) - 1e-8) + 1)/20, 4)))
})
