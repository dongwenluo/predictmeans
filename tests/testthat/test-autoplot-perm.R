# autoplot() of slopes, random effects (forest plots, R/autoplot-forest.R) and of permutation and bootstrap results
# (R/autoplot-perm.R): the figures draw the result's own numbers.

ap_oats <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  d$n <- as.numeric(as.character(d$nitro))
  d
}

test_that("autoplot() of pm_slopes draws the slopes and the simultaneous limits of their differences", {
  skip_on_cran()
  d <- ap_oats()
  fs <- lme4::lmer(yield ~ n * Variety + (1 | Block/Variety), data = d)
  s <- pm_slopes(fs, "n", "Variety", adj = "tukey")
  g <- ggplot2::autoplot(s)
  pt <- ggplot2::layer_data(g, 3)
  eb <- ggplot2::layer_data(g, 2)
  expect_equal(sort(pt$x), sort(s$slopes$estimate))
  expect_equal(sort(eb$xmin), sort(s$slopes$conf.low))
  expect_match(g$labels$title, "Slopes of 'n' by 'Variety'")
  gp <- ggplot2::autoplot(s, what = "pairs")
  eb <- ggplot2::layer_data(gp, 2)
  expect_equal(sort(eb$xmin), sort(s$pairs$adj.conf.low))         # simultaneous (tukey) limits
  expect_equal(sort(eb$xmax), sort(s$pairs$adj.conf.high))
  expect_match(gp$labels$caption, "simultaneous")
  s0 <- pm_slopes(lme4::lmer(yield ~ n + Variety + (1 | Block/Variety), data = d), "n", "Variety")
  expect_error(ggplot2::autoplot(s0, what = "pairs"), "no interaction")
})

test_that("autoplot() of se_ranef() draws each random effect with its limits, one panel per group", {
  skip_on_cran()
  d <- ap_oats()
  fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = d)
  r <- se_ranef(fm)
  g <- ggplot2::autoplot(r)
  pt <- ggplot2::layer_data(g, 3)
  eb <- ggplot2::layer_data(g, 2)
  tab <- as.data.frame(r)
  expect_equal(sort(pt$x), sort(tab$estimate))
  expect_equal(sort(eb$xmin), sort(tab$conf.low))
  expect_equal(length(unique(pt$PANEL)), length(unique(tab$group)))
  expect_match(g$labels$caption, "prediction")
})

test_that("autoplot() of permmodels() draws the kept permuted statistics, the observed value and the table's p", {
  skip_on_cran()
  d <- ap_oats()
  fm <- lm(yield ~ Block + nitro * Variety, data = d)
  for (method in c("auto", "raw")) {
    pr <- permmodels(fm, nperm = 49, seed = 1, method = method)
    g <- ggplot2::autoplot(pr)
    dist <- pm_perm_dist_of(pr)
    terms <- c("Block", "nitro", "Variety", "nitro:Variety")
    k <- match(terms, dist$names)
    expect_equal(dist$obs[k], unname(as.numeric(pr$ANOVA[terms, "F value"])), tolerance = 1e-4)
    expect_equal(dist$p[k], unname(as.numeric(pr$ANOVA[terms, "Perm_p_value"])), tolerance = 1e-4)
    # the p-values from the kept statistics are those of the table
    expect_equal(vapply(k, function(i) (sum(dist$T[i, ] >= dist$obs[i] - 1e-8) + 1)/(ncol(dist$T) + 1), 1),
                 dist$p[k], tolerance = 1e-4)
    vl <- ggplot2::layer_data(g, 2)
    expect_equal(vl$xintercept, dist$obs[k])
    expect_equal(sum(ggplot2::layer_data(g, 1)$count), length(terms) * 49)
    expect_equal(levels(g$data$test)[2], paste0("nitro: F, p = ", format(signif(dist$p[k[2]], 3))))
    gc <- ggplot2::autoplot(pr, which = "coefficients")
    expect_false("(Intercept)" %in% sub(":.*", "", levels(gc$data$test)))
    expect_equal(nlevels(ggplot2::autoplot(pr, which = c("nitro", "Variety"))$data$test), 2)
  }
  expect_error(ggplot2::autoplot(pr, which = "N"), "No test named N")
  old <- pr; old$dist <- NULL
  expect_error(ggplot2::autoplot(old), "keeps no resampled statistics: cluster randomisation of clmm")
  # failed refits (NA columns) are not counted in the caption
  pr$dist$T[, 1:3] <- NA
  expect_match(ggplot2::autoplot(pr)$labels$caption, "^46 permutations")
})

test_that("autoplot() of bootmodels() and permlmer() draws their kept statistics", {
  skip_on_cran()
  d <- ap_oats()
  f1 <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = d)
  f0 <- lme4::lmer(yield ~ nitro + Variety + (1 | Block/Variety), data = d)
  pb <- suppressMessages(bootmodels(f1, nsim = 19, seed = 1))
  g <- ggplot2::autoplot(pb)
  dist <- pm_perm_dist_of(pb)
  expect_equal(dist$resample, "bootstrap")
  expect_equal(ggplot2::layer_data(g, 2)$xintercept, unname(as.numeric(pb$ANOVA[, "F value"])), tolerance = 1e-4)
  expect_match(g$labels$title, "Bootstrap")
  pl <- suppressMessages(permlmer(f0, f1, nperm = 19, seed = 1))
  expect_s3_class(pl, c("pm_permlmer", "anova"))
  g <- ggplot2::autoplot(pl)
  expect_equal(ggplot2::layer_data(g, 2)$xintercept, round(pl$Chisq[2], 4))
  expect_match(levels(g$data$test), paste0("p = ", format(signif(pl$`Perm-p`[2], 3))), fixed = TRUE)
  expect_equal(sum(ggplot2::layer_data(g, 1)$count), 19 - (if (is.null(attr(pl, "failures"))) 0 else
    attr(pl, "failures")))
})

test_that("autoplot() of Bayesian slopes: credible intervals, filled where they exclude 0", {
  sl <- structure(list(slopes = data.frame(Variety = c("a", "b"), estimate = c(1, 0.2), posterior.sd = c(0.2, 0.3),
                                           conf.low = c(0.6, -0.4), conf.high = c(1.4, 0.8), pd = c(1, 0.7),
                                           estimable = TRUE),
                       pairs = NULL, settings = list(modelterm = "Variety", covariate = "n", at = 0.3, level = 0.05,
                                                     adjust = "none")),
                  class = c("pm_bayesslopes", "pm_slopes"))
  g <- ggplot2::autoplot(sl)
  expect_match(g$labels$title, "credible\\s+intervals")
  expect_match(g$labels$caption, "interval excludes 0")
  expect_setequal(as.character(g$data$row), c("a", "b"))
  expect_equal(g$data$sig[order(g$data$est)], c("FALSE", "TRUE"))
})

test_that("autoplot() of permlmer() on a GLMM names the statistic it permuted (not the table's Chisq)", {
  skip_on_cran()
  cb <- lme4::cbpp
  g1 <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial, data = cb)
  g0 <- lme4::glmer(cbind(incidence, size - incidence) ~ 1 + (1 | herd), family = binomial, data = cb)
  pl <- suppressMessages(suppressWarnings(permlmer(g0, g1, nperm = 19, seed = 1)))
  expect_match(levels(ggplot2::autoplot(pl)$data$test), "LRT of the working-scale LMMs")
})
