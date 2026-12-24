# dwreml fits (ASReml-R syntax, any variance structure; R/adapter-dwreml.R). dwreml is not on CRAN, so it is found by
# name and these tests run where it is installed; the last ones replay a stored run and need no dwreml.
# References: lmer() of the same model; the real SAS run of an AR(1) model; a hand calculation from Sigma(theta) that
# shares no code with the package (dense matrices, the Hessian of the REML likelihood by numDeriv); nlme::gls().

dw_fit <- function(...) {                             # tight convergence, so that references agree to 1e-4 or better
  opt <- getExportedValue("dwreml", "dwreml.options")
  op <- opt()
  on.exit(utils::capture.output(do.call(opt, op[c("trace", "maxit", "ll.tol", "vp.tol", "mumps")])))
  utils::capture.output(opt(trace = FALSE, maxit = 300, ll.tol = 1e-12, vp.tol = 1e-9, icntl4 = 0))
  cl <- sys.call()                                    # (the call as written: a fit keeps the names of its data)
  cl[[1]] <- getExportedValue("dwreml", "dwreml")
  out <- NULL
  utils::capture.output(out <- suppressWarnings(eval(cl, parent.frame())))
  out
}
dw_na <- function(x = "fail") getExportedValue("dwreml", "na.method")(y = "include", x = x)
dw_oats <- function() {
  d <- as.data.frame(nlme::Oats)
  data.frame(Block = factor(as.character(d$Block)), Variety = factor(as.character(d$Variety)), nitro = d$nitro,
             N = factor(d$nitro), y = d$yield)
}
dw_lmer <- function(f, d) {
  ctl <- lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-9))
  suppressMessages(do.call(lme4::lmer, list(f, d, control = ctl)))              # (the data in the call: found again)
}
## the numbers of two results of the same call: estimates, SEs, df, p-values, n
dw_same <- function(a, b, tolerance = 1e-4) {
  a <- as.data.frame(tidy(a))
  b <- as.data.frame(tidy(b))
  expect_equal(nrow(a), nrow(b))
  k <- intersect(c("estimate", "std.error", "df", "statistic", "p.value", "n", "conf.low", "conf.high"),
                 intersect(names(a), names(b)))
  expect_true(length(k) >= 2)
  for (v in k) expect_equal(a[[v]], b[[v]], tolerance = tolerance, label = v)
}
## By hand: SEs and df of the rows of L with first-order Kenward-Roger (Kenward and Roger 1997 without the
## second-derivative term; one-row df = 2 v^2 / (g' W g)), W the inverse of the observed REML information of theta.
dw_hand <- function(Sigma, theta, X, y, L) {
  reml <- function(t) {
    S <- Sigma(t)
    XS <- solve(S, X)
    r <- y - X %*% solve(crossprod(X, XS), crossprod(XS, y))
    -0.5 * (determinant(S)$modulus + determinant(crossprod(X, XS))$modulus + sum(r * solve(S, r)))
  }
  expect_lt(max(abs(numDeriv::grad(reml, theta) * pmax(abs(theta), 0.1))), 1e-3)          # (theta is at the maximum)
  W <- solve(-numDeriv::hessian(reml, theta))
  S0 <- Sigma(theta)
  U <- solve(S0, X)
  Phi <- solve(crossprod(X, U))
  dS <- lapply(seq_along(theta), function(i) {
    matrix(numDeriv::jacobian(function(z) as.vector(Sigma(replace(theta, i, z))), theta[i]), nrow(S0))
  })
  P <- lapply(dS, function(D) -t(U) %*% D %*% U)
  M <- 0 * Phi
  for (i in seq_along(theta)) for (j in seq_along(theta)) {
    M <- M + W[i, j] * (t(U) %*% dS[[i]] %*% solve(S0, dS[[j]] %*% U) - P[[i]] %*% Phi %*% P[[j]])
  }
  PhiA <- Phi + 2 * Phi %*% M %*% Phi
  v <- diag(L %*% Phi %*% t(L))
  g <- vapply(P, function(p) diag(L %*% Phi %*% p %*% Phi %*% t(L)), v)
  list(estimate = drop(L %*% Phi %*% crossprod(U, y)), se = sqrt(diag(L %*% PhiA %*% t(L))), se0 = sqrt(v),
       df = 2 * v^2/diag(g %*% W %*% t(g)))
}
dw_ar <- function(r, n) r^abs(outer(seq_len(n), seq_len(n), "-"))

test_that("dwreml split plot equals lmer with Kenward-Roger: balanced, then missing plots and an empty cell", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  m <- dw_fit(y ~ Variety * N, random = ~ Block + Block:Variety, data = O)
  l <- dw_lmer(y ~ Variety * N + (1 | Block/Variety), O)
  p <- predictmeans(m, "Variety", adj = "none")
  expect_equal(p$settings$df_method, "Kenward-Roger")
  expect_equal(p$pairs$df, rep(10, 3), tolerance = 1e-5)          # (not the 60 residual df)
  dw_same(p, predictmeans(l, "Variety", adj = "none"))
  dw_same(pm_joint(m, "Variety:N"), pm_joint(l, "Variety:N"))

  U <- O
  U$y[c(3, 17, 40, 41)] <- NA
  U$y[U$Variety == "Victory" & U$N == "0.6"] <- NA                # a cell with no data, its rows kept
  m <- dw_fit(y ~ Variety * N, random = ~ Block + Block:Variety, data = U)
  l <- dw_lmer(y ~ Variety * N + (1 | Block/Variety), U)
  quietly <- function(e) suppressWarnings(suppressMessages(e))
  a <- quietly(predictmeans(m, "Variety:N", adj = "none"))
  b <- quietly(predictmeans(l, "Variety:N", adj = "none"))
  expect_equal(a$means$n, b$means$n)                              # observed plots, not the missing ones
  dw_same(a, b)
  expect_equal(a$pairs$std.error, b$pairs$std.error, tolerance = 1e-5)
  expect_equal(a$pairs$df, b$pairs$df, tolerance = 1e-4)
  K <- c("0" = -1, "0.2" = 1)
  dw_same(quietly(contrastmeans(m, "N", ctrmatrix = K)), quietly(contrastmeans(l, "N", ctrmatrix = K)))
})

test_that("dwreml AR(1) repeated measures with missing values equal SAS DDFM=KR(FIRSTORDER)", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- ar1_data()
  d <- merge(expand.grid(Time = levels(d$Time), Subj = levels(d$Subj)), d[c("Subj", "Time", "Y")], all.x = TRUE)
  d$Group <- factor(unique(ar1_data()[c("Subj", "Group")])$Group[match(d$Subj, unique(ar1_data()$Subj))])
  d <- d[order(d$Subj, d$Time), ]
  m <- dw_fit(Y ~ Group * Time, residual = ~ Subj:ar1(Time), data = d, na.action = dw_na())
  ref <- ar1_ref()
  S <- ref[ref$ddfm == "KR(FIRSTORDER)", ]
  cp <- S[S$table == "covparms", ]
  expect_equal(m$vparameters[[1]], as.numeric(cp$est[cp$effect == "AR(1)"]), tolerance = 2e-4)
  res <- ar1_compare(m, S, "Kenward-Roger")
  expect_gt(nrow(res), 100)
  ar1_check(res, "KR(FIRSTORDER), dwreml")
  ar1_check(ar1_compare(m, ref[ref$ddfm == "SATTERTHWAITE", ], "Satterthwaite"), "SATTERTHWAITE, dwreml")
})

test_that("dwreml field trial, AR1 x AR1 with a nugget and missing plots, equals the hand calculation", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  set.seed(4)
  d <- expand.grid(Col = factor(1:6), Row = factor(1:10))
  d$trt <- factor(unlist(lapply(1:10, function(i) sample(1:6))))
  d$plot <- factor(1:60)
  field <- t(chol(kronecker(dw_ar(0.8, 10), dw_ar(0.6, 6)))) %*% rnorm(60)
  d$y <- 20 + as.integer(d$trt)/2 + drop(field) + rnorm(60, 0, 0.7)
  d$y[c(7, 21, 44)] <- NA
  m <- dw_fit(y ~ trt, random = ~ plot, residual = ~ ar1(Row):ar1(Col), data = d, na.action = dw_na())
  v <- m$vparameters
  expect_true(all(m$vparameters.con != "B"))
  g <- grep("plot", names(v))
  r <- setdiff(seq_along(v), g)
  ok <- !is.na(d$y)
  Sig <- function(t) (t[4] * (t[3] * diag(60) + kronecker(dw_ar(t[1], 10), dw_ar(t[2], 6))))[ok, ok]
  X <- model.matrix(~ trt, d)[ok, ]
  L <- cbind(0, diag(5))
  h <- dw_hand(Sig, unname(c(v[r], v[g], m$sigma2)), X, d$y[ok], L)
  p <- predictmeans(m, "trt", adj = "none")
  i <- which(p$pairs$level1 == "1" | p$pairs$level2 == "1")
  expect_equal(abs(p$pairs$estimate[i]), abs(h$estimate), tolerance = 1e-6)
  expect_equal(p$pairs$std.error[i], h$se, tolerance = 1e-4)
  expect_equal(p$pairs$df[i], h$df, tolerance = 1e-3)
  expect_gt(max(h$se/h$se0), 1.01)                                # the adjustment is not nothing here
  s <- predictmeans(m, "trt", adj = "none", df_method = "Satterthwaite")
  expect_equal(s$pairs$std.error[i], h$se0, tolerance = 1e-6)
  expect_equal(s$pairs$df[i], h$df, tolerance = 1e-3)
  # the units of the response change the estimates and SEs, not the df
  d$y <- d$y * 1000
  k <- predictmeans(dw_fit(y ~ trt, random = ~ plot, residual = ~ ar1(Row):ar1(Col), data = d, na.action = dw_na()),
                    "trt", adj = "none")
  expect_equal(k$pairs$std.error/1000, p$pairs$std.error, tolerance = 1e-4)
  expect_equal(k$pairs$df, p$pairs$df, tolerance = 1e-3)
})

test_that("dwreml multi-site trial, AR1 x AR1 and a variance per site, equals the hand calculation; us = corgh", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  set.seed(11)
  d <- expand.grid(Row = factor(1:8), Col = factor(1:5), Site = factor(paste0("S", 1:2)))
  d$Geno <- factor(c(sample(rep(1:10, 4)), sample(rep(1:10, 4))))
  d$trt <- factor(sample(rep(1:4, 20)))
  u <- matrix(rnorm(20), 2) * c(1, 1.5) + rep(rnorm(10), each = 2)
  e <- c(t(chol(kronecker(dw_ar(0.4, 5), dw_ar(0.6, 8)))) %*% rnorm(40),
         1.4 * t(chol(kronecker(dw_ar(0.5, 5), dw_ar(0.3, 8)))) %*% rnorm(40))
  d$y <- 10 + as.integer(d$Site) + as.integer(d$trt)/2 + u[cbind(as.integer(d$Site), as.integer(d$Geno))] + e
  m <- dw_fit(y ~ Site + trt, random = ~ diag(Site):Geno, residual = ~ dsum(~ ar1(Col):ar1(Row) | Site), data = d)
  Z <- model.matrix(~ Geno - 1, d)
  one <- function(g, r, i) g * tcrossprod(Z[i, ]) + r[1] * kronecker(dw_ar(r[2], 5), dw_ar(r[3], 8))
  Sig <- function(t) {
    S <- matrix(0, 80, 80)
    S[1:40, 1:40] <- one(t[1], t[3:5], 1:40)
    S[41:80, 41:80] <- one(t[2], t[6:8], 41:80)
    S
  }
  expect_true(all(m$vparameters.con != "B"))
  h <- dw_hand(Sig, unname(m$vparameters), model.matrix(~ Site + trt, d), d$y,
               rbind(c(0, 1, 0, 0, 0), cbind(0, 0, diag(3))))
  pt <- predictmeans(m, "trt", adj = "none")$pairs
  p <- rbind(predictmeans(m, "Site", adj = "none")$pairs[c("estimate", "std.error", "df")],
             pt[pt$level1 == "1" | pt$level2 == "1", c("estimate", "std.error", "df")])
  expect_equal(abs(p$estimate), abs(h$estimate), tolerance = 1e-5)
  expect_equal(p$std.error, h$se, tolerance = 1e-3)
  expect_equal(p$df, h$df, tolerance = 2e-3)
  # one structure written in three ways: the same means, SEs and df (nothing depends on the parameters used)
  R <- expand.grid(Time = factor(1:3), Subj = factor(1:14))
  R$trt <- factor(rep(1:2, each = 3, length.out = 42))
  V <- matrix(c(1, 0.7, 0.4, 0.7, 1.6, 0.8, 0.4, 0.8, 2.2), 3)
  R$y <- as.vector(t(chol(V)) %*% matrix(rnorm(42), 3)) + as.integer(R$Time)
  z <- lapply(list(~ id(Subj):us(Time), ~ id(Subj):chol(Time), ~ id(Subj):corgh(Time)), function(r) {
    predictmeans(dw_fit(y ~ trt * Time, residual = r, data = R), "trt:Time", adj = "none")
  })
  for (k in 2:3) for (v in c("estimate", "std.error", "df")) {
    expect_equal(z[[k]]$pairs[[v]], z[[1]]$pairs[[v]], tolerance = 1e-3, label = paste(k, v))
  }
  # the same unstructured model in nlme
  R$t <- as.integer(R$Time)
  G <- nlme::gls(y ~ trt * Time, R, correlation = nlme::corSymm(form = ~ t | Subj),
                 weights = nlme::varIdent(form = ~ 1 | Time),
                 control = nlme::glsControl(tolerance = 1e-9, msTol = 1e-11))
  g <- predictmeans(G, "trt:Time", adj = "none")
  expect_equal(z[[1]]$pairs$std.error, g$pairs$std.error, tolerance = 1e-3)
  expect_equal(z[[1]]$pairs$df, g$pairs$df, tolerance = 1e-3)
})

test_that("dwreml: covariates in poly(), splines, lin(), pol() and at(); data the fit does not keep", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  fit <- function(f, data) {                          # (fitted inside a function, its data gone from the workspace)
    d_here <- data
    dw_fit(f, random = ~ Block + Block:Variety, residual = ~ id(units), data = d_here)
  }
  run <- function(m) list(covariatemeans(m, "Variety", covariate = "nitro", at = c(0, 0.1, 0.6), plot = FALSE),
                          pm_slopes(m, "nitro", "Variety", at = 0.3), pm_joint(m, "Variety"))
  for (f in list(y ~ Variety * poly(nitro, 2), y ~ Variety * splines::ns(nitro, 2))) {
    a <- run(fit(f, O))
    b <- run(dw_lmer(stats::update(f, . ~ . + (1 | Block/Variety)), O))
    for (i in seq_along(a)) dw_same(a[[i]], b[[i]])
  }
  at2 <- function(m) predictmeans(m, "Variety", adj = "none", covariate = 0.2)
  dw_same(at2(fit(y ~ Variety * lin(nitro), O)), at2(dw_lmer(y ~ Variety * nitro + (1 | Block/Variety), O)))
  dw_same(at2(fit(y ~ Variety + pol(nitro, 2), O)),
          at2(dw_lmer(y ~ Variety + poly(nitro, 2) + (1 | Block/Variety), O)))
  dw_same(at2(fit(y ~ Variety + at(Variety):nitro, O)),
          at2(dw_lmer(y ~ Variety + Variety:nitro + (1 | Block/Variety), O)))
  # dwreml fits pol() crossed with a factor with more effects than the polynomial has; at() of one level
  expect_error(at2(fit(y ~ Variety * pol(nitro, 2), O)), "not those of its formula in R: 12 estimable .* against 9")
  expect_error(at2(fit(y ~ Variety + at(Variety, "Victory"):nitro, O)), "cannot rebuild the fixed term at\\(\\)")
  # data changed after the fit: a stop, not other means
  m <- fit(y ~ Variety * poly(nitro, 2), O)
  assign("d_here", transform(O, y = y + 1), environment(m$formulae$random))
  expect_error(at2(m), "does not keep 'nitro'.*not found as they were")
  m <- fit(y ~ Variety * poly(nitro, 2, raw = TRUE), O)
  assign("d_here", transform(O, nitro = 2 * nitro), environment(m$formulae$random))
  expect_error(at2(m), "does not keep 'nitro'.*not found as they were")
  # with missing plots kept in the data; the same advice as lmer
  O$y[c(1, 14, 41)] <- NA
  a <- fit(y ~ Variety * poly(nitro, 2), O)
  b <- dw_lmer(y ~ Variety * poly(nitro, 2) + (1 | Block/Variety), O)
  dw_same(at2(a), at2(b))
  a <- pm_slopes(a, "nitro", "Variety", at = 0.2)
  b <- pm_slopes(b, "nitro", "Variety", at = 0.2)
  dw_same(a, b)
  expect_identical(advice(a)$id, advice(b)$id)
})

test_that("dwreml: a given sigma^2 (dispersion =) is in the covariance once; z tests when nothing is estimated in it", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  ids <- function(x) advice(x)$id
  # balanced: the variance of a difference is 2 x 300/24, known
  m <- dw_fit(y ~ Variety, random = ~ Block, dispersion = 300, data = O)
  for (k in c("auto", "Satterthwaite")) {
    p <- predictmeans(m, "Variety", adj = "none", df_method = k)
    expect_equal(p$pairs$std.error, rep(5, 3), tolerance = 1e-8)
    expect_equal(p$pairs$df, rep(Inf, 3))
    expect_false("dwreml_df" %in% ids(p))
    j <- pm_joint(m, "Variety", df_method = k)
    est <- p$means$estimate
    expect_equal(j$statistic, sum(24 * (est - mean(est))^2)/300/2, tolerance = 1e-6)
    expect_equal(j$p.value, pchisq(2 * j$statistic, 2, lower.tail = FALSE), tolerance = 1e-6)
  }
  expect_message(p <- predictmeans(m, "Variety", adj = "none", df_method = "residual"), "no residual df")
  expect_equal(p$pairs$df, rep(Inf, 3))
  O$y[c(1, 5, 9, 14, 22, 33, 41, 50, 66)] <- NA
  m <- dw_fit(y ~ Variety, random = ~ Block, dispersion = 300, data = O)
  d <- O[!is.na(O$y), ]
  X <- model.matrix(~ Variety, d)
  S <- m$vparameters[[1]] * tcrossprod(model.matrix(~ 0 + Block, d)) + 300 * diag(nrow(d))
  expect_equal(unname(pm_vcov(m)), unname(solve(crossprod(X, solve(S, X)))), tolerance = 1e-8)
  # sigma^2 given at its own estimate: the covariance of the free fit; correlated residuals too
  O$plot <- factor(rep(1:12, 6))
  for (r in list(~ id(units), ~ Block:ar1(plot))) {
    a <- dw_fit(y ~ Variety, random = ~ Variety:Block, residual = r, data = O)
    s2 <- a$sigma2
    b <- dw_fit(y ~ Variety, random = ~ Variety:Block, residual = r, data = O, dispersion = s2)
    expect_equal(pm_vcov(b), pm_vcov(a), tolerance = 1e-5)
  }
})

test_that("dwreml: contrasts set on a factor or in the options do not matter; columns called mv, grp() columns", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  levels(O$Variety) <- 1:3
  O$y[c(1, 14, 41)] <- NA
  ref <- predictmeans(dw_lmer(y ~ Variety * N + (1 | Block), O), "Variety", adj = "none")
  own <- contr.treatment(3, base = 3)
  colnames(own) <- c("2", "3")                       # (the names of the default coding, another coding)
  for (ctr in list(contr.sum(3), own)) for (op in c("contr.treatment", "contr.helmert")) {
    d <- O
    contrasts(d$Variety) <- ctr
    old <- options(contrasts = c(op, "contr.poly"))
    m <- dw_fit(y ~ Variety * N, random = ~ Block, data = d)
    p <- predictmeans(m, "Variety", adj = "none")
    options(old)
    dw_same(p, ref)
  }
  A <- dw_oats()                                     # (with missing plots dwreml itself stops at a column 'mv')
  A$mv <- cos(seq_len(72))
  dw_same(predictmeans(dw_fit(y ~ Variety + mv, random = ~ Block, data = A), "Variety", adj = "none"),
          predictmeans(dw_lmer(y ~ Variety + mv + (1 | Block), A), "Variety", adj = "none"))
  Z <- model.matrix(~ 0 + Block, O)
  colnames(Z) <- paste0("z", 1:6)
  d <- data.frame(first = 1, O, Z)
  m <- dw_fit(y ~ Variety, random = ~ grp(b), group = list(b = 7:12), data = d)
  expect_identical(names(d)[7:12], colnames(Z))
  dw_same(predictmeans(m, "Variety", adj = "none"),
          predictmeans(dw_fit(y ~ Variety, random = ~ Block, data = O), "Variety", adj = "none"), tolerance = 1e-6)
  d <- d[12:1]
  m$call$data <- quote(d[seq_len(72), ])              # (another call: nothing is taken from the cache)
  expect_error(predictmeans(m, "Variety"), "columns of grp\\(\\) in the dwreml fit are not found")
})

test_that("dwreml: a relationship matrix, by hand; changed after the fit it stops", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  set.seed(41)
  K <- 0.5^abs(outer(1:12, 1:12, "-"))
  d <- expand.grid(Geno = factor(1:12), trt = factor(1:3))
  dimnames(K) <- list(levels(d$Geno), levels(d$Geno))
  d$Grp <- factor(rep(c("a", "b"), each = 6)[d$Geno])
  d$y <- drop(t(chol(K)) %*% rnorm(12))[d$Geno] + rnorm(36)
  assign("dw_K", K, envir = globalenv())             # (dwreml looks for it there)
  on.exit(rm("dw_K", envir = globalenv()))
  m <- dw_fit(y ~ Grp + trt, random = ~ vm(Geno, dw_K), data = d)
  X <- model.matrix(~ Grp + trt, d)
  Z <- model.matrix(~ 0 + Geno, d)
  h <- dw_hand(function(t) t[1] * Z %*% K %*% t(Z) + t[2] * diag(36), c(m$vparameters[[1]], 1) * m$sigma2, X, d$y,
               rbind(c(0, -1, 0, 0), c(0, 0, 1, -1)))
  p <- predictmeans(m, "Grp", adj = "none")
  expect_equal(p$pairs$std.error, h$se[1], tolerance = 1e-4)
  expect_equal(p$pairs$df, h$df[1], tolerance = 1e-3)
  assign("dw_K", 4 * K, envir = globalenv())          # (the design is balanced: the estimates hardly move)
  m$call$data <- quote(d[1:36, ])                     # (another call: nothing is taken from the cache)
  expect_error(predictmeans(m, "Grp"), "got other coefficients or variances")
})

test_that("dwreml: fits it silently changes stop (weights, family, offset), and several responses", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  O$w <- rep(1:2, 36)
  O$cnt <- round(O$y)
  pm <- function(m) predictmeans(m, "Variety", adj = "none")
  expect_error(pm(dw_fit(y ~ Variety, random = ~ Block, weights = w, data = O)), "dwreml ignores 'weights'")
  expect_error(pm(dw_fit(cnt ~ Variety, random = ~ Block, family = poisson(), data = O)), "dwreml ignores 'family'")
  expect_error(pm(dw_fit(y ~ Variety + offset(nitro), random = ~ Block, data = O)), "dwreml ignores offset\\(\\)")
  # an offset seen only by evaluating the call, and one that cannot be ruled out
  forms <- list(y ~ Variety + offset(nitro), y ~ Variety)
  expect_error(pm(dw_fit(forms[[1]], random = ~ Block, data = O)), "dwreml ignores offset\\(\\)")
  w1 <- function(fo) dw_fit(fo, random = ~ Block, data = O)
  expect_error(pm(w1(forms[[1]])), "dwreml ignores offset\\(\\)")
  dw_same(pm(w1(forms[[2]])), pm(dw_fit(y ~ Variety, random = ~ Block, data = O)))
  w2 <- function(fo) dw_fit(fo, data = O)                        # (no other formula: its environment is not known)
  expect_error(pm(w2(forms[[2]])), "'fo', is not found.*cannot be ruled out")
  O$w <- 1                                                       # (equal weights: the same model)
  expect_equal(pm(dw_fit(y ~ Variety, random = ~ Block, weights = w, data = O))$means,
               pm(dw_fit(y ~ Variety, random = ~ Block, data = O))$means)
  x <- O
  x$x <- c(NA, seq_len(71))
  m <- dw_fit(y ~ Variety + x, random = ~ Block, data = x, na.action = dw_na(x = "include"))
  expect_error(predictmeans(m, "Variety"), "missing values in 'x'")
  m <- dw_fit(y ~ Variety, random = ~ Block, data = O)
  expect_error(predictmeans(replace(m, "formulae", list(list(fixed = cbind(y, w) ~ trait))), "Variety"), "one response")
  m$converge[[1]] <- 0
  expect_error(predictmeans(m, "Variety"), "had not converged")
  expect_error(residplot(m, plot = FALSE), "For class 'dwreml' \\(a dwreml mixed model\\) predictmeans gives means")
})

test_that("dwreml: df methods, their labels and advice; dwreml's options are left as they were", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  opt <- getExportedValue("dwreml", "dwreml.options")
  m <- dw_fit(y ~ Variety * N, random = ~ Block + Block:Variety, data = O)
  before <- opt()
  p <- function(...) predictmeans(m, "Variety", adj = "none", ...)
  ids <- function(x) advice(x)$id
  expect_false("dwreml_df" %in% ids(p()))
  expect_equal(p(df_method = "KR-average")$settings$df_method, "KR-average")
  expect_warning(e <- p(df_method = "KR-expected"), "average information")
  expect_equal(e$settings$df_method, "KR-average")
  expect_warning(e <- p(df_method = "containment"), "not available for dwreml")
  expect_equal(e$settings$df_method, "Kenward-Roger")
  r <- p(df_method = "residual")
  expect_equal(r$pairs$df, rep(60, 3))
  expect_true("dwreml_df" %in% ids(r))
  m2 <- m
  m2$converge[[2]] <- 0                                          # (flagged, but no step left: no advice)
  expect_false("not_converged" %in% ids(predictmeans(m2, "Variety", adj = "none")))
  m2$score[1] <- 0.1/sqrt(m2$ai[1, 1])                           # a step of a tenth of a standard error left
  m2$converge[[2]] <- 0L
  expect_true("not_converged" %in% ids(predictmeans(m2, "Variety", adj = "none")))
  expect_identical(opt()[names(before) != "mumps"], before[names(before) != "mumps"])
  # only sigma^2: the residual df are right, no advice, and = lm
  m0 <- dw_fit(y ~ Variety * N, data = O)
  dw_same(predictmeans(m0, "Variety", adj = "none"), predictmeans(lm(y ~ Variety * N, O), "Variety", adj = "none"),
          tolerance = 1e-6)
  expect_false("dwreml_df" %in% ids(predictmeans(m0, "Variety", adj = "none", df_method = "residual")))
  # few levels of a random term: as lmer
  few <- droplevels(O[O$Block %in% c("I", "II", "III"), ])
  expect_identical(ids(predictmeans(dw_fit(y ~ Variety, random = ~ Block, data = few), "Variety", adj = "none")),
                   ids(predictmeans(dw_lmer(y ~ Variety + (1 | Block), few), "Variety", adj = "none")))
  expect_error(predictmeans(m, "Variety", trans = function(x) x^2, bias_adjust = TRUE), "give 'sigma'")
  # a variance at its bound is left out, as lmer's zero variance
  O$z <- as.integer(O$Variety) + stats::ave(rep(c(-1, 1), 36) * seq_len(72)/72, O$Block, FUN = function(v) v - mean(v))
  mb <- dw_fit(z ~ Variety, random = ~ Block, data = O)
  expect_true(any(mb$vparameters.con == "B"))
  pb <- predictmeans(mb, "Variety", adj = "none")
  expect_true("singular_fit" %in% ids(pb))
  dw_same(pb, predictmeans(dw_lmer(z ~ Variety + (1 | Block), O), "Variety", adj = "none"))
})

test_that("dwreml: one missing plot; a variance near its bound (code b) is left out, as lmer's zero variance", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  O$y[5] <- NA                                       # (dwreml calls the effect of a single missing plot "mv")
  dw_same(predictmeans(dw_fit(y ~ Variety * N, random = ~ Block/Variety, data = O), "Variety", adj = "none"),
          predictmeans(dw_lmer(y ~ Variety * N + (1 | Block/Variety), O), "Variety", adj = "none"))
  # with these seeds dwreml 1.0.95 ends with the Row or the Col variance at code "b"
  opt <- getExportedValue("dwreml", "dwreml.options")
  op <- opt()
  on.exit(utils::capture.output(do.call(opt, op[c("trace", "maxit", "mumps")])))
  utils::capture.output(opt(trace = FALSE, maxit = 60, icntl4 = 0))      # (icntl4: no log file in the folder)
  for (s in c(2882, 2892)) {
    set.seed(7000 + s)
    g <- expand.grid(Col = factor(1:6), Row = factor(1:8))
    g$trt <- factor(sample(rep(1:8, 6)))
    g$bl <- factor((as.integer(g$Row) - 1) %/% 2)
    k <- sample(c(0, 0, 0.3, 0.6), 3)
    g$y <- rnorm(48) + rnorm(4)[g$bl] * k[1] + rnorm(8)[g$Row] * k[2] + rnorm(6)[g$Col] * k[3]
    utils::capture.output(m <- suppressWarnings(getExportedValue("dwreml", "dwreml")(
      y ~ trt, random = ~ bl + Row + Col, data = g)))
    p <- predictmeans(m, "trt", adj = "none")
    dw_same(p, predictmeans(dw_lmer(y ~ trt + (1 | bl) + (1 | Row) + (1 | Col), g), "trt", adj = "none"),
            tolerance = 2e-3)
    expect_true(p$settings$singular)
  }
})

test_that("dwreml: fits from a loop over responses, a formula changed since, a column called offset", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  O$z <- O$y + 5 * cos(seq_len(72))
  pm <- function(m) predictmeans(m, "Variety", adj = "none")
  fits <- list()
  for (v in c("y", "z")) {
    fo <- reformulate("Variety * N", v)
    fits[[v]] <- dw_fit(fo, random = ~ Block, data = O)
  }
  dw_same(pm(fits$y), pm(dw_lmer(y ~ Variety * N + (1 | Block), O)))
  dw_same(pm(fits$z), pm(dw_lmer(z ~ Variety * N + (1 | Block), O)))
  fo <- y ~ Variety
  m <- fits$y
  m$call$data <- quote(O[1:72, ])                    # (another call: nothing is taken from the cache)
  expect_error(pm(m), "'fo', is now another formula than the one fitted.*cannot be ruled out")
  O$offset <- cos(seq_len(72))
  dw_same(pm(dw_fit(y ~ Variety + offset, random = ~ Block, data = O)),
          pm(dw_lmer(y ~ Variety + offset + (1 | Block), setNames(O, names(O)))))
})

test_that("dwreml: what a fit stores one step behind its parameters is no other fit; a larger difference stops", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  m <- dw_fit(y ~ Variety * N, random = ~ Block/Variety, data = O)
  ref <- predictmeans(m, "Variety", adj = "none")
  m$call$data <- quote(O[1:72, ])
  m$vcoeff$fixed <- 1.002 * m$vcoeff$fixed
  m$loglik <- m$loglik + 0.002
  dw_same(predictmeans(m, "Variety", adj = "none"), ref, tolerance = 1e-8)
  m$call$data <- quote(O[seq_len(72), ])
  m$vcoeff$fixed <- 1.03 * m$vcoeff$fixed
  expect_error(predictmeans(m, "Variety"), "got other coefficients or variances.*update\\(fit\\)")
})

test_that("dwreml: poly(), ns() and scale() belong to all rows of the data, also those left out of the fit (as lmer)", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  O$x <- O$nitro + rep(c(0, 0.03), 36) + seq_len(72)/900
  P <- O
  P$y[c(1, 3, 30, 70)] <- NA
  Q <- O
  Q$x[c(3, 40)] <- NA
  Q$y[30] <- NA
  at <- function(m) predictmeans(m, "Variety", adj = "none", covariate = c(x = 0.35))
  omit <- dw_na("omit")
  omit$y <- "omit"
  assign("dw_k", 3, envir = globalenv())             # (a constant in the term; dwreml looks for it there)
  on.exit(rm("dw_k", envir = globalenv()))
  for (tx in c("splines::ns(x, dw_k)", "poly(x, 2)", "scale(x)")) {
    f <- stats::reformulate(paste("Variety *", tx), "y")
    g <- stats::update(f, . ~ . + (1 | Block/Variety))
    environment(f) <- environment(g) <- environment()
    l <- function(d, keep = rep(TRUE, 72)) suppressMessages(do.call(lme4::lmer, list(g, d, subset = keep)))
    dw_same(at(dw_fit(f, random = ~ Block/Variety, data = O, subset = Block != "I")), at(l(O, O$Block != "I")),
            tolerance = 1e-3)
    dw_same(at(dw_fit(f, random = ~ Block/Variety, data = P)), at(l(P)), tolerance = 1e-3)
    dw_same(at(dw_fit(f, random = ~ Block/Variety, data = P, na.action = omit)), at(l(P)), tolerance = 1e-3)
    if (tx != "poly(x, 2)") {                        # (poly() takes no missing x)
      dw_same(at(dw_fit(f, random = ~ Block/Variety, data = Q, na.action = dw_na("omit"))), at(l(Q)), tolerance = 1e-3)
    }
  }
})

test_that("dwreml: a correlation at dwreml's bound has its own caution", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  set.seed(3)
  d <- expand.grid(Time = factor(1:4), Subj = factor(1:10))
  d$Group <- factor(rep(c("A", "B"), each = 4, length.out = 40))
  d$y <- rep(rnorm(10), each = 4) + rnorm(40, 0, 0.05)
  m <- dw_fit(y ~ Group * Time, residual = ~ Subj:ar1(Time), data = d)
  expect_identical(unname(m$vparameters.con), "B")
  a <- advice(predictmeans(m, "Group", adj = "none"))
  expect_true("correlation_at_bound" %in% a$id)
  expect_false("singular_fit" %in% a$id)
})

# A stored run (dev/dwreml-probe/make-stored-run.R): the fit and dwreml's answers to each evaluation, so the arithmetic
# (Omega from the coefficient matrix, GLS, observed information, Kenward-Roger, Satterthwaite) is tested without dwreml.
dw_replay <- function(r, frame = parent.frame()) {
  eval_stored <- function(m, type = c("C", "score"), row_term = NULL, fixed = NULL, start = FALSE) {
    what <- paste(match.arg(type), !is.null(row_term), start)
    hit <- vapply(r$runs, function(z) z$what == what && max(abs(z$par - m$vparameters)) < 1e-9, NA)
    if (sum(hit) != 1) stop("not in the stored run: ", what)
    r$runs[[which(hit)]]$value
  }
  local_mocked_bindings(pm_dw_eval = eval_stored, pm_need = function(...) invisible(TRUE), .package = "predictmeans",
                        .env = frame)
}
test_that("the dwreml arithmetic on a stored run equals gls with the same AR(1) model", {
  r <- readRDS(test_path("_data", "dwreml-ar1.rds"))
  dw_replay(r)
  d <- r$data
  d$t <- as.integer(d$Time)
  g <- nlme::gls(y ~ Group * Time, d, correlation = nlme::corAR1(form = ~ t | Subj), na.action = na.omit,
                 control = nlme::glsControl(tolerance = 1e-10, msTol = 1e-12))
  expect_equal(r$fit$vparameters[[1]], coef(g$modelStruct$corStruct, unconstrained = FALSE)[[1]], tolerance = 1e-4)
  for (k in c("auto", "Satterthwaite")) {
    a <- predictmeans(r$fit, "Group:Time", adj = "none", df_method = k)
    b <- predictmeans(g, "Group:Time", adj = "none", df_method = k)
    dw_same(a, b)
    expect_equal(a$pairs$std.error, b$pairs$std.error, tolerance = 1e-4)
    expect_equal(a$pairs$df, b$pairs$df, tolerance = 1e-3)
    expect_equal(sum(a$means$n), 37)
  }
  dw_same(pm_joint(r$fit, "Group:Time"), pm_joint(g, "Group:Time"))
  expect_error(varcomp(r$fit), "For class 'dwreml'")
})
