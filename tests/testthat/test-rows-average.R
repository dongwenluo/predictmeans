## weights = "rows": average over the data rows (G-computation; B2, dev/review-competitive-2026-12-22.md).
rows_data <- function() {
  set.seed(1)
  d <- data.frame(trt = factor(rep(c("a", "b", "c"), 40)),
                  site = factor(sample(c("s1", "s2", "s3", "s4"), 120, TRUE, prob = c(.4, .3, .2, .1))),
                  x = rnorm(120))
  d$x <- d$x + as.numeric(d$site)                       # a covariate that goes with site
  d$y <- rbinom(120, 1, plogis(-1 + 0.5*as.numeric(d$trt) + 0.3*d$x + 0.2*as.numeric(d$site)))
  d
}
rows_cf <- function(d, l) { nd <- d; nd$trt <- factor(l, levels(d$trt)); nd }

test_that("link scale: K = column means of the counterfactual design; response: mean of the rows' predictions", {
  d <- rows_data()
  fm <- glm(y ~ trt * x + site, binomial, data = d)
  km <- Kmatrix(fm, "trt", weights = "rows")
  Kh <- t(sapply(levels(d$trt), function(l) colMeans(model.matrix(formula(fm), cbind(rows_cf(d, l), y = 0)))))
  expect_equal(unname(km$K), unname(Kh[, colnames(km$K)]), tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(km$weights_by, "each data row once")
  p <- predictmeans(fm, "trt", weights = "rows", average = "response")
  mu <- sapply(levels(d$trt), function(l) mean(predict(fm, rows_cf(d, l), type = "response")))
  expect_equal(p$means$response, unname(mu), tolerance = 1e-10)
  expect_equal(p$settings$weights, "rows")
  expect_equal(p$settings$cov_reduce, "rows")
  out <- capture.output(print(p))
  expect_true(any(grepl("Over the data rows: the back-transformed rows are averaged.", out, fixed = TRUE)))
  expect_true(any(grepl("Covariates averaged over their observed values (mean): x", out, fixed = TRUE)))
  # no covariates and no interaction with the other factors: rows = "proportional"
  f2 <- glm(y ~ trt + site, binomial, data = d)
  expect_equal(predictmeans(f2, "trt", weights = "rows")$means$estimate,
               predictmeans(f2, "trt", weights = "proportional")$means$estimate, tolerance = 1e-12)
})

test_that("weights = 'rows' equals marginaleffects avg_predictions / avg_comparisons and emmeans counterfactuals", {
  skip_on_cran()
  skip_if_not_installed("marginaleffects")
  skip_if_not_installed("emmeans")
  d <- rows_data()
  fm <- glm(y ~ trt * x + site, binomial, data = d)
  p <- predictmeans(fm, "trt", weights = "rows", average = "response", adj = "none")
  am <- as.data.frame(marginaleffects::avg_predictions(fm, variables = list(trt = levels(d$trt)), by = "trt"))
  expect_equal(p$means$response, am$estimate[match(p$means$trt, am$trt)], tolerance = 1e-10)
  expect_equal(p$means$response.std.error, am$std.error[match(p$means$trt, am$trt)], tolerance = 1e-8)
  # response-scale differences of the pairs (level1 - level2)
  ac <- as.data.frame(marginaleffects::avg_comparisons(fm, variables = list(trt = "pairwise")))
  key <- paste(p$pairs$level1, "-", p$pairs$level2)
  i <- match(key, ac$contrast)
  sgn <- 1
  if (anyNA(i)) { i <- match(paste(p$pairs$level2, "-", p$pairs$level1), ac$contrast); sgn <- -1 }
  expect_equal(p$pairs$response, sgn*ac$estimate[i], tolerance = 1e-10)
  expect_equal(p$pairs$response.std.error, ac$std.error[i], tolerance = 1e-8)
  # emmeans' counterfactuals (2.0.4: response-scale means of the rows, column 'prob')
  rg <- do.call(emmeans::ref_grid, list(fm, counterfactuals = "trt", data = d))   # (emmeans re-evaluates its call)
  em <- as.data.frame(emmeans::emmeans(rg, "trt"))
  expect_equal(p$means$response, em$prob[match(p$means$trt, em$trt)], tolerance = 1e-8)
  expect_equal(p$means$response.std.error, em$SE[match(p$means$trt, em$trt)], tolerance = 1e-8)
})

test_that("lmer: rows averaged with Kenward-Roger df; covariatemeans sets the covariate, rows keep the rest", {
  skip_on_cran()
  d <- rows_data()
  d$z <- d$x + rnorm(120)
  d$blk <- factor(rep(1:12, each = 10))
  fm <- lme4::lmer(z ~ trt + site + x + (1 | blk), data = d)
  p <- predictmeans(fm, "trt", weights = "rows")
  Kh <- t(sapply(levels(d$trt), function(l) colMeans(model.matrix(~ trt + site + x, rows_cf(d, l)))))
  expect_equal(p$means$estimate, unname(drop(Kh %*% lme4::fixef(fm))), tolerance = 1e-10)
  expect_match(p$settings$df_method, "Kenward-Roger")
  cv <- covariatemeans(fm, "trt", covariate = "x", at = c(0, 2), weights = "rows", plot = FALSE)$means
  Kx <- t(sapply(levels(d$trt), function(l) { nd <- rows_cf(d, l); nd$x <- 2; colMeans(model.matrix(~ trt + site + x, nd)) }))
  expect_equal(cv$estimate[cv$x == 2], unname(drop(Kx %*% lme4::fixef(fm))), tolerance = 1e-10)
})

test_that("the estimand line says whose mean each row is (B3)", {
  fm <- lm(breaks ~ wool * tension, data = warpbreaks)
  expect_equal(predictmeans(fm, "wool")$settings$estimand, "Each mean: averaged over tension with equal weights.")
  expect_equal(predictmeans(fm, "wool", weights = "proportional")$settings$estimand,
               "Each mean: averaged over tension with weights proportional to their frequencies.")
  expect_null(predictmeans(fm, "wool:tension")$settings$estimand)
  expect_true(any(capture.output(print(predictmeans(fm, "wool"))) == "Each mean: averaged over tension with equal weights."))
  d <- warpbreaks
  d$x <- seq_len(nrow(d))
  f4 <- lm(breaks ~ wool + tension + x, data = d)
  expect_equal(predictmeans(f4, "wool")$settings$estimand,
               "Each mean: averaged over tension with equal weights; covariates at their mean.")
  expect_equal(predictmeans(f4, "wool", weights = "rows")$settings$estimand,
               "Each mean: averaged over the data rows, each keeping its values of the variables not in the term.")
  expect_equal(predictmeans(f4, "wool", weights = "rows", covariate = c(x = 1))$settings$estimand,
               "Each mean: averaged over the data rows, each keeping its values of the variables not in the term (x as given).")
  skip_on_cran()
  g <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), lme4::cbpp, binomial)
  expect_equal(predictmeans(g, "period")$settings$estimand, "Each mean: for a typical herd (random effects at 0).")
  expect_equal(predictmeans(g, "period", bias_adjust = TRUE)$settings$estimand,
               "Each mean: averaged over the random effects of herd.")
  # random slopes with average = "response": settings$bias_adjust is NA, the means still average over them
  set.seed(12)
  d <- expand.grid(g = factor(1:20), A = factor(c("a", "b")), rep = 1:4)
  d$z <- rbinom(nrow(d), 1, plogis(-0.5 + (d$A == "b") + rnorm(20)[d$g] + rnorm(20, 0, 0.5)[d$g] * (d$A == "b")))
  gs <- suppressMessages(lme4::glmer(z ~ A + (A | g), data = d, family = binomial))
  expect_match(suppressMessages(predictmeans(gs, "A", bias_adjust = TRUE, average = "response"))$settings$estimand,
               "averaged over the random effects of g")
})

test_that("additive model: equal, proportional and rows weights give the same link-scale differences and SEs", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(trt = factor(rep(c("A", "B"), each = 50)),
                  site = factor(c(rep(c("s1", "s2"), c(40, 10)), rep(c("s1", "s2"), c(15, 35)))))
  d$y <- rpois(100, exp(0.5 + (d$trt == "B") * 0.6 + (d$site == "s2") * 0.8))
  fm <- glm(y ~ trt + site, family = poisson, data = d)
  pp <- lapply(c("equal", "proportional", "rows", "cells"), function(w) predictmeans(fm, "trt", weights = w))
  for (k in 2:3) {
    expect_equal(pp[[k]]$pairs$estimate, pp[[1]]$pairs$estimate, tolerance = 1e-10)
    expect_equal(pp[[k]]$pairs$std.error, pp[[1]]$pairs$std.error, tolerance = 1e-10)
    expect_false(isTRUE(all.equal(pp[[k]]$pairs$response, pp[[1]]$pairs$response)))   # response scale: differ
    expect_equal(pp[[k]]$pairs$ratio, pp[[1]]$pairs$ratio, tolerance = 1e-10)          # log link: ratios do not
  }
  expect_false(isTRUE(all.equal(pp[[3]]$means$estimate, pp[[1]]$means$estimate)))      # the means differ
  expect_false(isTRUE(all.equal(pp[[4]]$pairs$estimate, pp[[1]]$pairs$estimate)))     # each level its own sites
})

test_that("weights = 'rows' counts cases and trials (aggregated = one row per case) and survey weights", {
  skip_on_cran()
  set.seed(21)
  agg <- data.frame(A = factor(rep(c("a", "b"), each = 3)), B = factor(rep(c("u", "v", "w"), 2)),
                    n = c(5, 50, 5, 20, 20, 20))
  agg$s <- rbinom(6, agg$n, plogis(c(-1, 0, 1, -0.5, 0.5, 1.5)))
  fa <- glm(cbind(s, n - s) ~ A + B, family = binomial, data = agg)
  long <- do.call(rbind, lapply(seq_len(6), function(i)
    data.frame(A = agg$A[i], B = agg$B[i], z = rep(c(1, 0), c(agg$s[i], agg$n[i] - agg$s[i])))))
  fl <- glm(z ~ A + B, family = binomial, data = long)
  ra <- predictmeans(fa, "A", weights = "rows", average = "response")
  rl <- predictmeans(fl, "A", weights = "rows", average = "response")
  expect_equal(ra$means$response, rl$means$response, tolerance = 1e-8)
  expect_equal(ra$means$response.std.error, rl$means$response.std.error, tolerance = 1e-6)
  expect_equal(ra$settings$weights_by, "each data row by its cases or trials")
  skip_if_not_installed("survey")
  data(api, package = "survey")
  ds <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc)
  f <- survey::svyglm(api00 ~ stype + sch.wide + api99, design = ds)
  p <- predictmeans(f, "sch.wide", weights = "rows")
  nd <- apistrat
  m <- vapply(levels(apistrat$sch.wide), function(l) {
    nd$sch.wide <- factor(l, levels = levels(apistrat$sch.wide))
    sum(apistrat$pw * predict(f, nd, type = "response")) / sum(apistrat$pw)
  }, 0)
  expect_equal(p$means$estimate, unname(m), tolerance = 1e-10)
  expect_equal(p$settings$weights_by, "each data row by its survey weight")
})

test_that("the estimand line knows an unnamed covariate value", {
  d <- warpbreaks
  d$x <- seq_len(nrow(d))
  f <- lm(breaks ~ wool + tension + x, data = d)
  expect_equal(predictmeans(f, "wool", covariate = 3)$settings$estimand,
               "Each mean: averaged over tension with equal weights.")
  expect_equal(predictmeans(f, "wool", covariate = c(x = 3))$settings$estimand,
               "Each mean: averaged over tension with equal weights.")
})
