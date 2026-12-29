# gam fits with random effects as smooths, s(g, bs = "re"): the df their residual df leave out (R/gam-random-df.R) and
# the advice gam_residual_df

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

test_that("the df are those of lmer with the expected information, for means and pairs, REML and GCV", {
  skip_on_cran()
  # unbalanced, so the df differ between the means
  d <- gr_data()
  d <- d[-c(1:7, 15:18, 33, 60:66, 90), ]
  l <- lme4::lmer(y ~ A + time + (1 | Block) + (1 | wp), d)
  ref <- pm_inference(l, df_method = "KR-expected")
  P <- pm_pair_matrix(3)
  g <- mgcv::gam(y ~ A + time + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  K <- Kmatrix(g, "A")$K
  L <- K[, names(lme4::fixef(l))]
  p <- pm_gam_re_parts(g)
  expect_equal(unname(pm_gam_re_df(p, K)$df), unname(ref$df(L, "A")), tolerance = 1e-3)
  expect_equal(unname(pm_gam_re_df(p, K, pairs = TRUE)$df), unname(ref$df(P %*% L, "A")), tolerance = 1e-3)
  # pairs = TRUE is the same as giving the differences
  expect_equal(unname(pm_gam_re_df(p, K, pairs = TRUE)$df), unname(pm_gam_re_df(p, P %*% K)$df), tolerance = 1e-10)
  # the units of y do not matter
  g2 <- mgcv::gam(I(1000*y) ~ A + time + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  expect_equal(pm_gam_re_df(pm_gam_re_parts(g2), K)$df, pm_gam_re_df(p, K)$df, tolerance = 1e-3)
  # balanced data and GCV: the same variances, so the same df (6, the whole plots within blocks)
  b <- mgcv::gam(y ~ A + time + s(Block, bs = "re") + s(wp, bs = "re"), data = gr_data())
  expect_equal(unname(pm_gam_re_df(pm_gam_re_parts(b), Kmatrix(b, "A")$K, TRUE)$df), rep(6, 3), tolerance = 1e-6)
})

test_that("with a smooth besides, the df are near those of the semireg() fit", {
  skip_on_cran()
  d <- gr_data()
  g <- mgcv::gam(y ~ A + s(time, by = A, k = 6) + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  f <- quiet(semireg(y ~ A + s(time, by = A, k = 6) + (1 | Block) + (1 | wp), data = d))
  K <- quiet(Kmatrix(g, "A", covariate = 5))$K
  p <- quiet(predictmeans(f, "A", covariate = c(time = 5)))
  expect_equal(unname(pm_gam_re_df(pm_gam_re_parts(g), K, TRUE)$df), p$pairs$df, tolerance = 0.02)
})

test_that("a caution where comparisons rest on the random effects, a note for means only, else nothing", {
  skip_on_cran()
  d <- gr_data()
  g <- mgcv::gam(y ~ A*N + s(time, by = A, k = 5) + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  pm <- quiet(predictmeans(g, "A"))
  for (r in list(pm, quiet(contrastmeans(g, "A", "pairwise")), quiet(contrastmeans(pm, "pairwise")),
                 quiet(pm_joint(g, "A")), quiet(pm_joint(pm)), quiet(covariatemeans(g, "A", "time", contr = 1:2)))) {
    expect_equal(gr_row(r)$level, "caution")
  }
  a <- gr_row(quiet(contrastmeans(g, "A", "pairwise")))$text
  expect_match(a, "residual df \\(95.6\\) but rest on the random effects s\\(wp\\): as few as 8.7 df")
  expect_match(a, "rejects about 8%.*semireg\\(\\).*df_method = 8.7")
  # the numbers stay those of the residual df (mgcv, emmeans)
  expect_equal(unique(pm$pairs$df), g$df.residual)
  # N varies within the whole plots: its tests are right, the limits of its means are not (and no df for both)
  n <- gr_row(quiet(predictmeans(g, "N")))
  expect_equal(n$level, "note")
  expect_match(n$text, "Their differences are not affected")
  expect_no_match(n$text, "df_method =")
  expect_equal(gr_row(quiet(covariatemeans(g, "A", "time")))$level, "note")
  for (r in list(quiet(contrastmeans(g, "N", "pairwise")), quiet(pm_joint(g, "N")),
                 quiet(pm_slopes(g, "time", "A", at = 3)), quiet(predictmeans(g, "A", df_method = 8)),
                 quiet(predictmeans(g, "A", vcov = vcov(g))),
                 quiet(predictmeans(mgcv::gam(y ~ A + s(time), data = d), "A")))) expect_equal(nrow(gr_row(r)), 0)
})

test_that("random slopes, counts, bam and many levels", {
  skip_on_cran()
  d <- gr_data()
  set.seed(5)
  d$y2 <- d$y + rnorm(12, 0, 0.2)[d$wp]*d$time
  s <- mgcv::gam(y2 ~ A*time + s(wp, bs = "re") + s(wp, time, bs = "re"), data = d, method = "REML")
  a <- gr_row(quiet(pm_slopes(s, "time", "A")))
  expect_equal(a$level, "caution")
  expect_match(a$text, "random effects s\\(wp,time\\)")
  d$n <- rpois(nrow(d), exp(1 + d$y))
  p <- mgcv::gam(n ~ A + time + s(wp, bs = "re"), data = d, family = poisson, method = "REML")
  expect_match(gr_row(quiet(predictmeans(p, "A")))$text, "normal quantiles \\(z\\)")
  b <- mgcv::bam(y ~ A + s(time, k = 5) + s(wp, bs = "re"), data = d)
  expect_equal(gr_row(quiet(predictmeans(b, "A")))$level, "caution")
  # 40 blocks: enough of them for the residual df not to matter
  m <- mgcv::gam(y ~ A + time + s(Block, bs = "re") + s(wp, bs = "re"), data = gr_data(40), method = "REML")
  expect_equal(nrow(gr_row(quiet(predictmeans(m, "A")))), 0)
})

test_that("scam fits: the advice without semireg(), which has no shape constraints", {
  skip_on_cran()
  skip_if_not_installed("scam")
  d <- gr_data()
  f <- y ~ A + s(time, bs = "cr", k = 5) + s(wp, bs = "re")
  s <- scam::scam(f, data = d)
  g <- mgcv::gam(f, data = d)
  df_of <- function(m) unname(pm_gam_re_df(pm_gam_re_parts(m), Kmatrix(m, "A")$K, TRUE)$df)
  expect_equal(df_of(s), df_of(g), tolerance = 0.01)
  a <- gr_row(quiet(predictmeans(s, "A")))$text
  expect_match(a, "df_method = 9")
  expect_no_match(a, "semireg")
})
