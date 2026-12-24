## bs = "user": a basis function of the user's own in the formula of semireg()

user_data <- function() {
  set.seed(11)
  sp <- expand.grid(t = 0:10, A = factor(c("a1", "a2", "a3")), Block = factor(1:6))
  sp$y <- 2 + sin(sp$t/2) + 0.08*(sp$A == "a2")*sp$t + rnorm(6, 0, 0.5)[sp$Block] + rnorm(nrow(sp), 0, 0.3)
  sp
}
kn <- c(2, 4, 6, 8)
rg <- c(-0.1, 10.1)
ob <- function(x) ZOSull(x, intKnots = kn, range.x = rg)

test_that("bs = \"user\" with the O'Sullivan basis is the bs = \"os\" fit (curves, slopes, means, fixed terms)", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  sp <- user_data()
  fo <- quiet(semireg(y ~ s(t, by = A, bs = "os", xt = list(knots = kn, range = rg)) + (1 | Block), data = sp))
  fu <- quiet(semireg(y ~ s(t, by = A, bs = "user", xt = list(basis = ob)) + (1 | Block), data = sp))
  expect_equal(as.numeric(logLik(fu$semer)), as.numeric(logLik(fo$semer)), tolerance = 1e-8)
  expect_true(all(c("A", "A:t") %in% attr(terms(fu$semer, fixed.only = TRUE), "term.labels")))
  for (dv in 0:1) {
    po <- semipred(fo, "A", "t", deriv = dv)$pred_df
    pu <- semipred(fu, "A", "t", deriv = dv)$pred_df
    expect_equal(pu$y, po$y, tolerance = 1e-8)
    expect_equal(pu$SE, po$SE, tolerance = 1e-8)
  }
  expect_equal(predictmeans(fu, "A", covariate = c(t = 5))$means, predictmeans(fo, "A", covariate = c(t = 5))$means,
               tolerance = 1e-8)
  # xt as the function itself; the crossed-factor syntax
  fx <- quiet(semireg(y ~ s(t, A, bs = "user", xt = ob) + (1 | Block), data = sp))
  expect_setequal(names(fx$u_lst), c("s_t", "s_t_A"))
  # the glmmTMB engine
  a <- quiet(semireg_tmb(y ~ s(t, bs = "user", xt = ob) + (1 | Block), data = sp))
  b <- quiet(semireg_tmb(y ~ s(t, bs = "os", xt = list(knots = kn, range = rg)) + (1 | Block), data = sp))
  expect_equal(a$semer$fit$objective, b$semer$fit$objective, tolerance = 1e-8)
})

test_that("bs = \"user\" with two covariates: the Ztps basis gives the bs = \"ztps\" fit", {
  set.seed(3)
  s2 <- data.frame(u = runif(200), v = runif(200), g = gl(2, 100, labels = c("a", "b")))
  s2$w <- sin(3*s2$u) + cos(3*s2$v) + 0.4*(s2$g == "b") + rnorm(200, sd = 0.2)
  kk <- as.matrix(expand.grid(u = seq(0.1, 0.9, length = 4), v = seq(0.1, 0.9, length = 4)))
  zb <- function(u, v) unclass(as.matrix(Ztps(cbind(u, v), knots = kk)))
  fz <- quiet(semireg(w ~ g + s(u, v, bs = "ztps", xt = list(knots = kk)), data = s2))
  fu <- quiet(semireg(w ~ g + s(u, v, bs = "user", xt = list(basis = zb)), data = s2))
  expect_equal(as.numeric(logLik(fu$semer)), as.numeric(logLik(fz$semer)), tolerance = 1e-8)
  pts <- cbind(u = c(0.2, 0.5, 0.8), v = c(0.3, 0.5, 0.7))
  expect_equal(semipred(fu, "g", c("u", "v"), at = pts)$pred_df$w,
               semipred(fz, "g", c("u", "v"), at = pts)$pred_df$w, tolerance = 1e-8)
})

test_that("bs = \"user\": the basis function is checked before the fit", {
  sp <- user_data()
  fit <- function(xt) semireg(y ~ s(t, bs = "user", xt = xt) + (1 | Block), data = sp)
  one_row <- function(f) function(x) f(matrix(ob(x), length(x)), x)
  expect_error(fit(list(basis = 3)), "needs the basis function")
  expect_error(fit(list(basis = ob, null = "quadratic")), "must be \"linear\", \"constant\" or \"none\"")
  expect_error(fit(function(x) stop("no basis here")), "failed on the data: no basis here")
  expect_error(fit(function(x) ob(x)[-1, ]), "a row per value \\(198 rows\\), not 197")
  expect_error(fit(function(x) { B <- ob(x); B[x == 3, 1] <- NA; B }), "NA or infinite values \\(first at t = 3\\)")
  expect_error(fit(function(x) ob(x) + stats::rnorm(length(x), 0, 1e-3)), "different values on two calls")
  # knots from the data: prediction would use other ones
  expect_error(fit(function(x) ZOSull(x, intKnots = stats::quantile(x, 1:4/5), range.x = range(x) + c(-0.1, 0.1))),
               "depends on the data it is given")
  # a single value must give one row (prediction at one covariate value)
  # (a column instead of a row for one value; before 2.0.0 ZOSull() itself gave a wrong shape here)
  expect_error(fit(function(x) { B <- ob(x); if (length(x) == 1) t(B) else B }), "for 1 value it returned")
  expect_error(fit(function(x) { if (length(x) < 20) stop("needs 20 values"); ob(x) }),
               "failed on a single value \\(as at prediction\\): needs 20 values")
  # dependent columns are allowed (the penalty keeps the fit defined; review-semireg-2 J)
  expect_s3_class(quiet(fit(one_row(function(B, x) cbind(B, B[, 1] + B[, 2])))), "semireg")
  expect_error(fit(one_row(function(B, x) cbind(1, B))), "span of the fixed part \\(the constant\\).*null = \"none\"")
  expect_error(fit(one_row(function(B, x) cbind(x, B))), "a linear function of t; the constant is not.*null = \"constant\"")
  expect_s3_class(quiet(fit(list(basis = one_row(function(B, x) cbind(x, B)), null = "constant"))), "semireg")
  # with dependent columns the message still names the column really in the span (before: "the constant")
  expect_error(fit(one_row(function(B, x) cbind(x, B, B[, 1] + B[, 2]))),
               "a linear function of t; the constant is not.*null = \"constant\"")
  expect_error(fit(one_row(function(B, x) cbind(1, B, B[, 1] + B[, 2]))), "span of the fixed part \\(the constant\\)")
  # no fixed part: a periodic basis
  fr <- function(x) cbind(sin(2*pi*x/10), cos(2*pi*x/10), sin(4*pi*x/10), cos(4*pi*x/10))
  f0 <- quiet(fit(list(basis = fr, null = "none")))
  expect_false("t" %in% attr(terms(f0$semer, fixed.only = TRUE), "term.labels"))
  # failing just beyond the ends of the data (a grid lookup): fitted quietly; slopes stop with the reason
  inside <- function(x) { if (any(x < 0 | x > 10)) stop("outside [0, 10]"); ob(x) }
  expect_no_warning(fi <- suppressMessages(fit(inside)))
  expect_error(semipred(fi, covariate = "t", deriv = 1), "fails there \\(defined only at the data's points")
})

test_that("smooths written alike keep their own blocks and labels; sm_term picks each (review-semireg-2 A)", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(u = runif(120), v = runif(120))
  d$y <- sin(3*d$u) + cos(3*d$v) + rnorm(120, sd = 0.2)
  b1 <- function(u, v) cbind(sin(pi*u), sin(2*pi*u), sin(3*pi*u))
  b2 <- function(u, v) cbind(sin(pi*v), sin(2*pi*v), sin(3*pi*v))
  b3 <- function(u, v) cbind(sin(pi*u)*sin(pi*v), sin(2*pi*u)*sin(pi*v))
  f3 <- y ~ s(u, v, bs = "user", xt = list(basis = b1, null = "none")) +
    s(u, v, bs = "user", xt = list(basis = b2, null = "none")) + s(u, v, bs = "user", xt = list(basis = b3, null = "none"))
  f <- quiet(semireg(f3, data = d))
  # three blocks (3 + 3 + 2 random effects), named by the basis functions (before: one block of 2)
  expect_identical(names(f$u_lst), c("s_u_v_b1", "s_u_v_b2", "s_u_v_b3"))
  expect_identical(f$smooths$labels, c("s(u,v)[b1]", "s(u,v)[b2]", "s(u,v)[b3]"))
  expect_equal(nrow(f$semer@pp$Zt), 8)
  # reference: gam() with the same three bases (REML)
  g <- mgcv::gam(f3, data = d, method = "REML")
  expect_equal(as.numeric(logLik(f$semer)), -g$gcv.ubre, tolerance = 1e-5, ignore_attr = TRUE)
  expect_equal(unname(fitted(f)), unname(fitted(g)), tolerance = 1e-4)
  # sm_term: the term as written (its basis), the label, the block, a covariate (all)
  expect_identical(pm_sm_resolve(f, 's(u, v, bs = "user", xt = list(basis = b2, null = "none"))'), "s_u_v_b2")
  expect_identical(pm_sm_resolve(f, "s(u,v)[b3]"), "s_u_v_b3")
  expect_identical(pm_sm_resolve(f, "s_u_v_b1"), "s_u_v_b1")
  # the basis given as xt = b1 (the function itself; before: "closure is not subsettable")
  fx <- quiet(semireg(y ~ s(u, v, bs = "user", xt = b1) + s(u, v, bs = "user", xt = b2), data = d))
  expect_identical(fx$smooths$labels, c("s(u,v)[b1]", "s(u,v)[b2]"))
  expect_identical(pm_sm_resolve(fx, 's(u, v, bs = "user", xt = b2)'), "s_u_v_b2")
  expect_length(pm_sm_resolve(f, "u"), 3)
  expect_identical(pm_sr_smooth_table(f)$smooth, c("s(u,v)[b1]", "s(u,v)[b2]", "s(u,v)[b3]"))
  # one smooth in the prediction = the curve of that block alone
  p2 <- semipred(f, covariate = c("u", "v"), at = cbind(u = c(.2, .7), v = c(.3, .9)), sm_term = "s(u,v)[b2]")
  expect_identical(p2$settings$sm_term, "s_u_v_b2")
  # two smooths of the same covariate (not user bases): not identified, a stop (mgcv only warns)
  expect_error(semireg(y ~ s(u) + s(u, k = 5) + v, data = d), "same covariate")
  expect_error(semireg(y ~ s(u, v) + t2(u, v) , data = d), "same covariate")
  # two user bases without a name: tagged by position; a written term is ambiguous
  f2 <- quiet(semireg(y ~ s(u, bs = "user", xt = list(basis = function(x) cbind(sin(pi*x), sin(2*pi*x)), null = "none")) +
                    s(u, k = 5, bs = "user", xt = list(basis = function(x) cbind(cos(pi*x), cos(3*pi*x)), null = "none")) +
                    v, data = d))
  expect_identical(f2$smooths$labels, c("s(u)[1]", "s(u)[2]"))
  expect_identical(names(f2$u_lst), c("s_u_1", "s_u_2"))
  expect_identical(pm_sm_resolve(f2, "s(u)[2]"), "s_u_2")
  expect_error(pm_sm_resolve(f2, "s(u, k = 5)"), "several smooths written alike")
})

test_that("null = \"constant\" adds the constant only, not the covariate's line (review-semireg-2 C2)", {
  set.seed(1)
  d <- data.frame(u = runif(120), f = factor(rep(c("a", "b"), 60)))
  d$y <- sin(3*d$u) + rnorm(120, sd = 0.2)
  bc <- function(x) cbind(sin(pi*x), cos(pi*x))
  f1 <- quiet(semireg(y ~ s(u, bs = "user", xt = list(basis = bc, null = "constant")), data = d))
  expect_identical(names(lme4::fixef(f1$semer)), "(Intercept)")            # (before: "(Intercept)", "u")
  f2 <- quiet(semireg(y ~ s(u, by = f, bs = "user", xt = list(basis = bc, null = "constant")), data = d))
  expect_identical(names(lme4::fixef(f2$semer)), c("(Intercept)", "fb"))    # a constant per level of f
  expect_true("u" %in% names(lme4::fixef(quiet(semireg(y ~ s(u, bs = "os"), data = d))$semer)))   # the line stays
})

test_that("the formula keeps its environment: a basis local to the function that made it (review-semireg-2 F2)", {
  skip_if_not_installed("glmmTMB")
  set.seed(1)
  d <- data.frame(u = runif(100))
  d$y <- sin(3*d$u) + rnorm(100, sd = 0.2)
  make <- function() {
    bb <- function(x) cbind(sin(pi*x), sin(2*pi*x), sin(3*pi*x))
    y ~ s(u, bs = "user", xt = list(basis = bb, null = "linear"))
  }
  fo <- make()
  expect_false(exists("bb"))
  f <- suppressMessages(semireg(fo, data = d))                # before: "object 'bb' not found"
  g <- mgcv::gam(fo, data = d, method = "REML")
  expect_equal(unname(fitted(f)), unname(fitted(g)), tolerance = 1e-4)
  skip_on_cran()
  ft <- suppressMessages(semireg_tmb(fo, data = d))
  expect_equal(as.numeric(logLik(ft)), as.numeric(logLik(f)), tolerance = 1e-6)
  # the smooth is predicted from the fit (the basis is kept with it)
  expect_equal(semipred(f, covariate = "u", at = d$u[1:5])$means$estimate, unname(fitted(f))[1:5], tolerance = 1e-8)
  # a formula given as a string: the caller's environment
  expect_equal(as.numeric(logLik(suppressMessages(semireg("y ~ s(u)", data = d)))),
               as.numeric(logLik(suppressMessages(semireg(y ~ s(u), data = d)))))
})

test_that("bs = \"user\" with dependent columns: the fit of mgcv::gam() with the same basis (review-semireg-bases J)", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = runif(150, 0, 10))
  d$y <- sin(d$x) + rnorm(150, sd = 0.3)
  ob1 <- function(x) matrix(ZOSull(x, range.x = c(0, 10), intKnots = 1:9), nrow = length(x))
  dep <- function(x) { B <- ob1(x); cbind(B, B[, 1] + B[, 2]) }
  f1 <- semireg(y ~ s(x, bs = "user", xt = list(basis = dep)), data = d)
  g1 <- mgcv::gam(y ~ s(x, bs = "user", xt = list(basis = dep)), data = d, method = "REML")
  # (both at the REML optimum; the gap is the optimisers)
  expect_equal(unname(fitted(f1)), unname(fitted(g1)), tolerance = 1e-3)
  expect_equal(stats::sigma(f1$semer)^2, g1$sig2, tolerance = 1e-3)
  # a direct REML fit of y = X b + B u + e, u ~ N(0, s2_s I): profile over lambda = s2_s / s2 (an outside
  # check of the engine; gam's optimiser stops 1e-4 away)
  X <- cbind(1, d$x)
  n <- nrow(X); p <- ncol(X)
  fit_direct <- function(Bm) {
    reml <- function(ll) {
      V <- diag(n) + exp(ll) * tcrossprod(Bm)
      R <- chol(V)
      Xs <- backsolve(R, X, transpose = TRUE); ys <- backsolve(R, d$y, transpose = TRUE)
      b <- qr.coef(qr(Xs), ys); r2 <- sum((ys - Xs %*% b)^2)
      2 * sum(log(diag(R))) + 2 * sum(log(abs(diag(qr.R(qr(Xs)))))) + (n - p) * log(r2 / (n - p))
    }
    ll <- stats::optimize(reml, c(-15, 10), tol = 1e-12)$minimum
    V <- diag(n) + exp(ll) * tcrossprod(Bm)
    b <- solve(crossprod(X, solve(V, X)), crossprod(X, solve(V, d$y)))
    drop(X %*% b + exp(ll) * tcrossprod(Bm) %*% solve(V, d$y - X %*% b))
  }
  fit_ref <- fit_direct(dep(d$x))
  expect_equal(unname(fitted(f1)), fit_ref, tolerance = 1e-6)
  # the extra column changes the penalty, so the fit (it is not neutral): the two direct REML fits differ, and
  # semireg reproduces each (the size of the change is a property of the models, not of an optimiser)
  f0 <- semireg(y ~ s(x, bs = "user", xt = list(basis = ob1)), data = d)
  fit_ref0 <- fit_direct(ob1(d$x))
  expect_equal(unname(fitted(f0)), fit_ref0, tolerance = 1e-6)
  expect_gt(max(abs(fit_ref - fit_ref0)), 1e-4)
})
