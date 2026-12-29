## Differences of the back-transformed means in the pairs (A1, dev/review-competitive-2026-12-22.md).
## Reference: emmeans' regrid() then pairs() (estimates and SEs; matched by contrast label); limits by
## ellipse_limits() (helper-common.R).
pm_rd_ref <- function(p, e, var) {
  e <- as.data.frame(summary(e))
  k <- match(p$pairs$contrast, gsub(var, "", e$contrast))
  list(est = e$estimate[k], se = e$SE[k])
}
# limits of pair i at critical value q, from the model-scale means and their covariance
pair_limits <- function(p, i, h, q) {
  k <- match(unlist(p$pairs[i, c("level1", "level2")]), p$means[[1]])
  ellipse_limits(diag(nrow(p$means))[k, ], p$means$estimate, vcov(p), h, q)
}

test_that("probability differences of a logistic glm equal emmeans regrid() pairs, both averaging rules", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  set.seed(1)
  d <- data.frame(g = factor(rep(c("a", "b", "c"), each = 40)), h = factor(rep(1:2, 60)))
  d$y <- rbinom(120, 1, plogis(-0.5 + 0.8*(d$g == "b") + 1.2*(d$g == "c") + 0.3*(d$h == 2)))
  f <- glm(y ~ g + h, binomial, d)
  p <- predictmeans(f, "g", adj = "none")
  r <- pm_rd_ref(p, emmeans::regrid(emmeans::emmeans(f, "g")) |> pairs(adjust = "none"), "g")
  expect_equal(p$pairs$response, r$est, tolerance = 1e-10)
  expect_equal(p$pairs$response.std.error, r$se, tolerance = 1e-10)
  # the difference of the means shown, limits with the pair's critical value (z here), not estimate +- z SE
  m <- setNames(p$means$response, p$means$g)
  expect_equal(p$pairs$response, unname(m[p$pairs$level1] - m[p$pairs$level2]), tolerance = 1e-12)
  for (i in 1:3) expect_equal(unlist(p$pairs[i, c("response.conf.low", "response.conf.high")], use.names = FALSE),
                              pair_limits(p, i, plogis, qnorm(0.975)), tolerance = 1e-8)
  pa <- predictmeans(f, "g", adj = "none", average = "response")
  ra <- pm_rd_ref(pa, pairs(emmeans::emmeans(emmeans::regrid(emmeans::ref_grid(f)), "g"), adjust = "none"), "g")
  expect_equal(pa$pairs$response, ra$est, tolerance = 1e-10)
  expect_equal(pa$pairs$response.std.error, ra$se, tolerance = 1e-10)
})

test_that("response differences: KR lmer with a log response, Taylor bias adjustment, Tukey limits", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  f <- lmer(log(yield) ~ nitro * Variety + (1 | Block / Variety), data = Oats)
  p <- suppressMessages(predictmeans(f, "nitro", adj = "tukey", df_method = "KR-expected"))
  r <- pm_rd_ref(p, pairs(emmeans::regrid(emmeans::emmeans(f, "nitro")), adjust = "none"), "nitro")
  expect_equal(p$pairs$response, r$est, tolerance = 1e-10)
  expect_equal(p$pairs$response.std.error, r$se, tolerance = 1e-10)
  # no Tukey limits on the response scale (the studentized range is that of the model-scale pairs); pointwise
  # limits with the response differences' own df
  expect_null(p$pairs$response.adj.conf.high)
  d <- if (is.null(p$pairs$response.df)) p$pairs$df else p$pairs$response.df
  for (i in c(1, 6)) expect_equal(unlist(p$pairs[i, c("response.conf.low", "response.conf.high")], use.names = FALSE),
                                  pair_limits(p, i, exp, qt(0.975, d[i])), tolerance = 1e-8)

  data(grouseticks, package = "lme4", envir = environment())
  grouseticks$YEAR <- factor(grouseticks$YEAR)
  g <- glmer(TICKS ~ YEAR + (1 | BROOD), family = poisson, data = grouseticks)
  s <- sqrt(VarCorr(g)$BROOD[1])
  pb <- suppressMessages(predictmeans(g, "YEAR", adj = "none", bias_adjust = "taylor"))
  em <- emmeans::emmeans(g, "YEAR", bias.adjust = TRUE, sigma = s)
  rb <- pm_rd_ref(pb, pairs(emmeans::regrid(em, bias.adjust = TRUE), adjust = "none"), "YEAR")
  expect_equal(pb$pairs$response, rb$est, tolerance = 1e-6)        # (emmeans differentiates numerically)
  expect_equal(pb$pairs$response.std.error, rb$se, tolerance = 1e-6)
})

test_that("response differences: none for common-cell pairs, no limits with a permlist, none without back-transformation", {
  w2 <- warpbreaks[!(warpbreaks$wool == "B" & warpbreaks$tension == "H"), ]
  f2 <- glm(breaks ~ wool * tension, family = poisson, data = w2)
  pe <- suppressWarnings(predictmeans(f2, "tension", adj = "none"))
  expect_true(all(is.na(pe$pairs$response[!is.na(pe$pairs$over)])))
  expect_false(anyNA(pe$pairs$response[is.na(pe$pairs$over)]))
  expect_null(predictmeans(lm(breaks ~ tension, warpbreaks), "tension", adj = "none")$pairs$response)
  skip_on_cran()
  f <- glm(breaks ~ wool + tension, family = poisson, data = warpbreaks)
  pl <- suppressMessages(permmodels(f, nperm = 19, seed = 1, ncore = 1))
  pp <- suppressMessages(predictmeans(f, "tension", permlist = pl))
  expect_false(is.null(pp$pairs$response.std.error))
  expect_null(pp$pairs$response.conf.low)
})

test_that("response differences have their own df (Kenward-Roger of the response gradient), not the pairs' df", {
  skip_on_cran()
  set.seed(7)
  d <- expand.grid(T = factor(c("lo", "hi")), blk = factor(1:5), rep = 1:4)
  d$y <- exp(1 + 1.5 * (d$T == "hi") + rnorm(5, 0, 0.6)[d$blk] + rnorm(nrow(d), 0, 0.2))
  fm <- lme4::lmer(log(y) ~ T + (1 | blk), data = d)
  r <- predictmeans(fm, "T", adj = "none")
  bs <- attr(r, "df_basis")
  J <- exp(drop(bs$K %*% bs$beta)) * bs$K
  D <- J[1, , drop = FALSE] - J[2, , drop = FALSE]
  dfD <- unname(pm_kr_ddf(D, bs$Phi, bs$PhiA))
  expect_equal(r$pairs$response.df, dfD, tolerance = 1e-10)
  expect_lt(dfD, 6)
  expect_equal(r$pairs$response.conf.low, pair_limits(r, 1, exp, qt(0.975, dfD))[1], tolerance = 1e-8)
  # one df for everything: no response.df column; Bonferroni simultaneous limits on the response scale, none for Tukey
  g <- glm(breaks ~ wool + tension, family = poisson, data = warpbreaks)
  pb <- predictmeans(g, "tension", adj = "bonferroni")
  expect_null(pb$pairs$response.df)
  expect_equal(pb$pairs$response.adj.conf.low[1], pair_limits(pb, 1, exp, qnorm(1 - 0.05 / 6))[1], tolerance = 1e-8)
  expect_null(predictmeans(g, "tension", adj = "tukey")$pairs$response.adj.conf.low)
})

test_that("GLMM (inner-outer df): a response-scale difference has the df of the model-scale one, whatever the coding", {
  skip_on_cran()
  set.seed(12)
  d <- expand.grid(k = 1:10, B = factor(c("u", "v")), id = factor(1:30))
  d$A <- factor(c("a", "b", "c"))[as.integer(d$id) %% 3 + 1]
  d$y <- rpois(nrow(d), exp(0.8 + 0.5*(d$A == "b") + 0.3*(d$B == "v") + rnorm(30, 0, 0.4)[d$id]))
  d2 <- d
  contrasts(d2$A) <- contr.sum(3)
  contrasts(d2$B) <- contr.helmert(2)
  m <- lme4::glmer(y ~ A*B + (1 | id), family = poisson, data = d)
  m2 <- lme4::glmer(y ~ A*B + (1 | id), family = poisson, data = d2)
  pm <- predictmeans(m, "A:B", adj = "none")
  p <- pm$pairs
  # A changes between the 30 clusters (27 df), B within them: the limits were computed with the within df for every pair
  expect_equal(p$df[p$contrast == "a:u - b:u"], 27)
  expect_gt(p$df[p$contrast == "a:u - a:v"], 500)
  expect_null(p$response.df)
  # so they leave out 0 exactly when the model-scale test is significant
  expect_equal(p$response.conf.low > 0 | p$response.conf.high < 0, p$p.value < 0.05)
  lim <- c("response", "response.conf.low", "response.conf.high")
  expect_equal(predictmeans(m2, "A:B", adj = "none")$pairs[lim], p[lim], tolerance = 1e-3, ignore_attr = TRUE)
  # by hand: the extremes over the region of the two means with qt(0.975, 27), independent-clusters pair
  i <- match("a:u - b:u", p$contrast)
  a <- pm$means[pm$means$B == "u" & pm$means$A %in% c("a", "b"), ]
  th <- seq(0, 2*pi, length.out = 20001)
  r <- (a$std.error[1]^2 + a$std.error[2]^2 - p$std.error[i]^2)/(2*prod(a$std.error))
  q <- qt(0.975, 27)
  g <- exp(a$estimate[1] + q*a$std.error[1]*cos(th)) -
    exp(a$estimate[2] + q*a$std.error[2]*(r*cos(th) + sqrt(1 - r^2)*sin(th)))
  expect_equal(c(p$response.conf.low[i], p$response.conf.high[i]), range(g), tolerance = 1e-5)
  # contrastmeans() from the fit and from the result, and the curves of a line
  k <- contrastmeans(m, "A:B", "pairwise", adj = "none")$contrasts
  expect_null(k$response.df)
  k2 <- contrastmeans(pm, "pairwise", adj = "none")$contrasts
  o <- match(p$contrast, k$contrast)                       # (the other order of the pairs)
  expect_equal(k[o, lim], p[lim], tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(k2[o, lim], p[lim], tolerance = 1e-6, ignore_attr = TRUE)
  mk <- lme4::glmer(y ~ A*k + (1 | id), family = poisson, data = d)
  cv <- covariatemeans(mk, "A", "k", contr = c("b", "a"))$pairs
  expect_null(cv$response.df)
  expect_equal(cv$response.conf.low > 0 | cv$response.conf.high < 0, cv$p.value < 0.05)
})
