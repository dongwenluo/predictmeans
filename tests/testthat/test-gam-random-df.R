# gam fits with random effects as smooths, s(g, bs = "re"): Satterthwaite df by default (R/gam-random-df.R), the
# residual df on request with the advice gam_residual_df

gr_data <- function(nb = 4, seed = 3) {
  set.seed(seed)
  d <- expand.grid(time = 1:10, A = factor(c("a1", "a2", "a3")), Block = factor(seq_len(nb)))
  d$wp <- interaction(d$Block, d$A)
  d$N <- factor(d$time %% 2)
  d$y <- sin(d$time/2) + rnorm(nb, 0, 0.5)[d$Block] + rnorm(3*nb, 0, 0.4)[d$wp] + rnorm(nrow(d), 0, 0.4)
  d
}
gr_row <- function(r) {
  a <- advice(r)
  a[a$id == "gam_residual_df", ]
}

# the df from scratch: the dense covariance of y from the fit's variances, and their expected REML information. For
# fits whose smooths are all random effects; L: rows of the coefficients that are no smooths'
gr_dense_df <- function(m, L) {
  X <- predict(m, type = "lpmatrix")
  n <- nrow(X)
  dV <- list()
  random <- integer(0)
  for (s in m$smooth) {
    i <- s$first.para:s$last.para
    random <- c(random, i)
    for (S in s$S) dV <- c(dV, list(m$sig2/m$sp[length(dV) + 1]*X[, i] %*% MASS::ginv(S) %*% t(X[, i])))
  }
  dV <- c(dV, list(m$sig2*diag(n)))
  X0 <- X[, -random, drop = FALSE]
  Vi <- solve(Reduce(`+`, dV))
  Phi <- solve(t(X0) %*% Vi %*% X0)
  P <- Vi - Vi %*% X0 %*% Phi %*% t(X0) %*% Vi
  PD <- lapply(dV, function(D) P %*% D)
  I <- sapply(PD, function(a) sapply(PD, function(b) sum(a*t(b))/2))
  A <- L %*% Phi %*% t(X0) %*% Vi
  G <- sapply(dV, function(D) rowSums((A %*% D)*A))
  2*rowSums((L %*% Phi)*L)^2/rowSums((G %*% solve(I))*G)
}
gr_df <- function(m, L, pairs = FALSE) {
  if (pairs) L <- pm_pair_matrix(nrow(L)) %*% L
  unname(pm_satt_ddf(as.matrix(L), pm_gam_satt_parts(m)))
}

test_that("the df are those of lmer with the expected information, for means and pairs, REML and GCV", {
  skip_on_cran()
  # unbalanced, so the df differ between the means
  d <- gr_data()
  d <- d[-c(1:7, 15:18, 33, 60:66, 90), ]
  l <- lme4::lmer(y ~ A + time + (1 | Block) + (1 | wp), d)
  g <- mgcv::gam(y ~ A + time + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  r <- quiet(predictmeans(l, "A", df_method = "KR-expected", vcov_adjust = FALSE))
  p <- quiet(predictmeans(g, "A"))
  expect_equal(p$settings$df_method, "Satterthwaite")
  for (k in c("estimate", "std.error", "df", "conf.low")) {
    expect_equal(p$means[[k]], r$means[[k]], tolerance = 1e-3)
    expect_equal(p$pairs[[k]], r$pairs[[k]], tolerance = 1e-3)
  }
  # the units of y do not matter
  g2 <- mgcv::gam(I(1000*y) ~ A + time + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  expect_equal(quiet(predictmeans(g2, "A", trans = I))$pairs$df, p$pairs$df, tolerance = 1e-3)
  # balanced data and GCV: 6 df, the whole plots within blocks, and the joint test
  b <- mgcv::gam(y ~ A + time + s(Block, bs = "re") + s(wp, bs = "re"), data = gr_data())
  expect_equal(quiet(predictmeans(b, "A"))$pairs$df, rep(6, 3), tolerance = 1e-6)
  j <- quiet(pm_joint(b, "A"))
  a <- quiet(summary(stats::aov(y ~ A + time + Error(Block/wp), gr_data())))[["Error: Block:wp"]][[1]]
  # (gam() stops near the optimum: p 0.725631 for 0.725642 on Windows)
  expect_equal(c(j$df2, j$p.value), c(6, a[["Pr(>F)"]][1]), tolerance = 1e-4)
})

test_that("with a smooth besides, the df are near those of the semireg() fit", {
  skip_on_cran()
  d <- gr_data()
  g <- mgcv::gam(y ~ A + s(time, by = A, k = 6) + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  f <- quiet(semireg(y ~ A + s(time, by = A, k = 6) + (1 | Block) + (1 | wp), data = d))
  p <- quiet(predictmeans(f, "A", covariate = c(time = 5)))
  expect_equal(quiet(predictmeans(g, "A", covariate = 5))$pairs$df, p$pairs$df, tolerance = 0.005)
})

test_that("every front end uses them, and a saved result gives the tests of its fit", {
  skip_on_cran()
  d <- gr_data()
  set.seed(1)
  d$n <- rpois(nrow(d), exp(1 + d$y/2))
  g <- mgcv::gam(y ~ A*N + s(time, by = A, k = 5) + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  p <- mgcv::gam(n ~ A + s(time, k = 5) + s(wp, bs = "re"), data = d, family = poisson, method = "REML")
  for (m in list(g, p)) {
    pm <- quiet(predictmeans(m, "A"))
    ct <- quiet(contrastmeans(m, "A", "pairwise"))
    expect_equal(ct$contrasts$p.value, quiet(contrastmeans(pm, "pairwise"))$contrasts$p.value, tolerance = 1e-8)
    expect_equal(ct$contrasts$df, pm$pairs$df, tolerance = 1e-8)
    j <- quiet(pm_joint(m, "A"))
    expect_equal(j$p.value, quiet(pm_joint(pm))$p.value, tolerance = 1e-8)
    expect_true(j$df2 < 10)
    cv <- quiet(covariatemeans(m, "A", "time", contr = 1:2))
    expect_true(min(cv$pairs$df) < 10)
    for (r in list(pm, ct, j, cv, quiet(pm_slopes(m, "time", "A", at = 3)))) expect_equal(nrow(gr_row(r)), 0)
  }
  # N varies within the whole plots: the residual df of these tests, near enough; the means have few
  n <- quiet(predictmeans(g, "N"))
  expect_true(n$pairs$df > 80 && max(n$means$df) < 7)
  # rows of the coefficients and of the saved means give the same derivatives
  parts <- pm_gam_satt_parts(g)
  K <- as.matrix(Kmatrix(g, "A")$K)
  expect_equal(lapply(pm_gam_satt_dv(parts, K, full = TRUE), function(M) unname(diag(M))),
               asplit(pm_gam_satt_dv(parts, K), 2), ignore_attr = TRUE)
})

test_that("other df_method, a covariance of the user's, and gam fits without random effects", {
  skip_on_cran()
  d <- gr_data()
  g <- mgcv::gam(y ~ A*N + s(time, by = A, k = 5) + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  df_of <- function(...) unique(round(quiet(predictmeans(...))$pairs$df, 6))
  expect_equal(df_of(g, "A", df_method = "residual"), round(g$df.residual, 6))
  expect_equal(df_of(g, "A", df_method = 8), 8)
  expect_equal(df_of(g, "A", vcov = vcov(g)), round(g$df.residual, 6))
  expect_true(max(df_of(g, "A", vcov = vcov(g), df_method = "Satterthwaite")) < 9)
  expect_warning(predictmeans(g, "A", df_method = "Kenward-Roger"), "not available for gam fits with random effects")
  n <- mgcv::gam(y ~ A + s(time), data = d)
  expect_equal(df_of(n, "A"), round(n$df.residual, 6))
  # smooths that share a smoothing parameter ('id'): with the shared parameter counted once, 9 df
  s <- mgcv::gam(y ~ A + s(time, by = A, k = 5, id = 1) + s(wp, bs = "re"), data = d)
  expect_equal(quiet(predictmeans(s, "A", covariate = 5.5))$settings$df_method, "Satterthwaite")
  # a penalty outside the smooths: said, with the residual df
  q <- mgcv::gam(y ~ A + N + s(wp, bs = "re"), data = d, paraPen = list(N = list(diag(1))))
  expect_message(r <- predictmeans(q, "A"), "Satterthwaite df are not available for this fit.*residual df")
  expect_equal(r$settings$df_method, "residual")
})

test_that("the residual df asked for: a caution where comparisons rest on the random effects, a note for means only", {
  skip_on_cran()
  d <- gr_data()
  g <- mgcv::gam(y ~ A*N + s(time, by = A, k = 5) + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  k <- "residual"
  pm <- quiet(predictmeans(g, "A", df_method = k))
  for (r in list(pm, quiet(contrastmeans(g, "A", "pairwise", df_method = k)), quiet(contrastmeans(pm, "pairwise")),
                 quiet(pm_joint(g, "A", df_method = k)), quiet(pm_joint(pm)),
                 quiet(covariatemeans(g, "A", "time", contr = 1:2, df_method = k)))) {
    expect_equal(gr_row(r)$level, "caution")
  }
  a <- gr_row(quiet(contrastmeans(g, "A", "pairwise", df_method = k)))$text
  expect_match(a, "residual df \\(95.6\\) but rest on the random effects s\\(wp\\): as few as 8.8 df")
  expect_match(a, "rejects about 8%.*df_method = \"auto\" uses the right df")
  n <- gr_row(quiet(predictmeans(g, "N", df_method = k)))
  expect_equal(n$level, "note")
  expect_match(n$text, "Their differences are not affected")
  expect_equal(gr_row(quiet(covariatemeans(g, "A", "time", df_method = k)))$level, "note")
  for (r in list(quiet(contrastmeans(g, "N", "pairwise", df_method = k)), quiet(pm_joint(g, "N", df_method = k)),
                 quiet(pm_slopes(g, "time", "A", at = 3, df_method = k)),
                 quiet(predictmeans(mgcv::gam(y ~ A + s(time), data = d), "A", df_method = k)))) {
    expect_equal(nrow(gr_row(r)), 0)
  }
  # 40 blocks: enough of them for the residual df not to matter
  m <- mgcv::gam(y ~ A + time + s(Block, bs = "re") + s(wp, bs = "re"), data = gr_data(40), method = "REML")
  expect_equal(nrow(gr_row(quiet(predictmeans(m, "A", df_method = k)))), 0)
})

test_that("random slopes, a curve per plot, bam and scam", {
  skip_on_cran()
  d <- gr_data()
  set.seed(5)
  d$y2 <- d$y + rnorm(12, 0, 0.2)[d$wp]*d$time
  s <- mgcv::gam(y2 ~ A*time + s(wp, bs = "re") + s(wp, time, bs = "re"), data = d, method = "REML")
  l <- quiet(lme4::lmer(y2 ~ A*time + (1 | wp) + (0 + time | wp), d))
  expect_equal(quiet(pm_slopes(s, "time", "A"))$pairs$df,
               quiet(pm_slopes(l, "time", "A", df_method = "KR-expected"))$pairs$df, tolerance = 1e-3)
  # (which part of a plot's level and slope has which variance follows from equal eigenvalues in mgcv, so the fit
  # depends on the row order and the machine: 9.0, 11.7, on macOS 9.9 df; each time those of that fit's variances)
  for (i in 0:2) {
    set.seed(i)
    di <- if (i) d[sample(nrow(d)), ] else d
    f <- mgcv::gam(y ~ A + s(time, wp, bs = "fs", k = 4), data = di, method = "REML")
    L <- cbind(0, rbind(c(1, 0), c(0, 1), c(-1, 1)))
    expect_equal(quiet(predictmeans(f, "A", data = di))$pairs$df, gr_dense_df(f, L), tolerance = 1e-5)
  }
  b <- mgcv::bam(y ~ A + s(time, k = 5) + s(wp, bs = "re"), data = d, discrete = TRUE)
  expect_equal(quiet(predictmeans(b, "A"))$pairs$df, rep(9, 3), tolerance = 0.01)
  skip_if_not_installed("scam")
  s <- scam::scam(y ~ A + s(time, bs = "cr", k = 5) + s(wp, bs = "re"), data = d)
  expect_equal(quiet(predictmeans(s, "A"))$pairs$df, rep(9, 3), tolerance = 0.01)
})

test_that("a Poisson fit whose random effects are all estimated at 0 has z tests, joint tests of its result too", {
  set.seed(1)
  d <- expand.grid(rep = 1:6, A = factor(c("a1", "a2", "a3")), Block = factor(1:4))
  # (the same total in every block: no variance between blocks)
  d$n <- as.vector(outer(c(3, 5, 4, 6, 2, 7), c(0, 2, 1), "+"))[(seq_len(nrow(d)) - 1) %% 18 + 1]
  g <- mgcv::gam(n ~ A + s(Block, bs = "re"), data = d, family = poisson, method = "REML")
  p <- quiet(predictmeans(g, "A"))
  expect_true(all(is.infinite(p$pairs$df)))
  j <- pm_joint(p)
  b <- coef(g)[2:3]
  W <- sum(b * solve(vcov(g, unconditional = TRUE)[2:3, 2:3], b))
  expect_equal(j$statistic, W/2, tolerance = 1e-6)
  expect_equal(j$p.value, pchisq(W, 2, lower.tail = FALSE), tolerance = 1e-6)
})

test_that("a scale that is a family parameter: no more df than the residual ones", {
  skip_on_cran()
  set.seed(12)
  d <- expand.grid(A = factor(1:4), B = factor(1:5))
  d$y <- rnorm(5)[d$B] + rnorm(20)
  fits <- list(mgcv::gam(y ~ A + s(B, bs = "re"), data = d, family = mgcv::scat, method = "REML"),
               mgcv::gam(list(y ~ A + s(B, bs = "re"), ~ 1), data = d, family = mgcv::gaulss))
  for (g in fits) {
    p <- suppressMessages(predictmeans(g, "A", data = d))
    expect_true(all(p$pairs$df <= g$df.residual + 1e-8))
    expect_equal(p$pairs$df[1], g$df.residual, tolerance = 1e-6)      # (the blocks cancel in the pairs)
    expect_lt(p$means$df[1], g$df.residual)                           # (not in the means)
    j <- suppressMessages(pm_joint(p))
    expect_equal(j$df2, g$df.residual, tolerance = 1e-6)
  }
})

test_that("a mean fixed at 0 (the first level of a Cox gam) has df and limits, no NaN", {
  skip_on_cran()
  set.seed(2)
  d <- expand.grid(rep = 1:3, W = factor(1:3), B = factor(1:4))
  d$time <- rexp(36, exp(rnorm(4)[d$B]))
  d$cens <- 1
  g <- mgcv::gam(time ~ W + s(B, bs = "re"), data = d, weights = cens, family = mgcv::cox.ph, method = "REML")
  m <- suppressMessages(predictmeans(g, "W"))$means[1, ]
  expect_identical(c(m$estimate, m$std.error, m$conf.low, m$conf.high), c(0, 0, 0, 0))
  expect_false(is.nan(m$df))
})
