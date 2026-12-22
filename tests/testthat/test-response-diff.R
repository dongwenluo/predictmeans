## Differences of the back-transformed means in the pairs (A1, dev/review-competitive-2026-12-22.md).
## Reference: emmeans' regrid() then pairs() (estimates and SEs; matched by contrast label).
pm_rd_ref <- function(p, e, var) {
  e <- as.data.frame(summary(e))
  k <- match(p$pairs$contrast, gsub(var, "", e$contrast))
  list(est = e$estimate[k], se = e$SE[k])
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
  # the difference of the means shown, limits with the pair's critical value (z here)
  m <- setNames(p$means$response, p$means$g)
  expect_equal(p$pairs$response, unname(m[p$pairs$level1] - m[p$pairs$level2]), tolerance = 1e-12)
  expect_equal(p$pairs$response.conf.high - p$pairs$response, qnorm(0.975)*p$pairs$response.std.error,
               tolerance = 1e-10)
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
  # simultaneous limits: the Tukey critical value of the model-scale pairs
  cadj <- (p$pairs$adj.conf.high - p$pairs$estimate)/p$pairs$std.error
  expect_equal(p$pairs$response.adj.conf.high - p$pairs$response, cadj*p$pairs$response.std.error, tolerance = 1e-10)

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
