## Singular fits are noted and recorded; adjusted p-values use each pair's df (SAS ADJDFE=ROW)

test_that("a singular lmer fit gives the singular_fit advice (one line, no message) and settings$singular", {
  set.seed(4)
  d <- expand.grid(A = factor(1:3), rep = 1:4, block = factor(1:5))
  d$y <- as.integer(d$A) + rnorm(nrow(d))              # no block effect: the block variance is 0
  m <- suppressMessages(lme4::lmer(y ~ A + (1 | block), data = d))
  skip_if_not(lme4::isSingular(m))
  expect_silent(pm <- predictmeans(m, "A", plot = FALSE))
  expect_true("singular_fit" %in% advice(pm)$id)
  expect_true(pm$settings$singular)
  expect_true("singular_fit" %in% advice(contrastmeans(m, "A", ctrmatrix = rbind(c(-1, 1, 0))))$id)
  Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
  m2 <- lme4::lmer(yield ~ nitro + (1 | Block), data = Oats)
  expect_false(predictmeans(m2, "nitro", plot = FALSE)$settings$singular)
  expect_true(is.na(predictmeans(lm(yield ~ nitro, data = Oats), "nitro", plot = FALSE)$settings$singular))
})

test_that("Tukey and Scheffe adjustments use each pair's own df (SAS ADJDFE=ROW)", {
  Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
  Ou <- Oats[-c(1, 2, 30), ]                          # unbalanced: the pairs' KR df differ
  m <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Ou)
  pr <- predictmeans(m, "Variety", adj = "tukey", plot = FALSE)$pairs
  expect_gt(diff(range(pr$df)), 0.01)
  expect_equal(pr$p.adj, ptukey(sqrt(2) * abs(pr$statistic), 3, pr$df, lower.tail = FALSE))
  ps <- predictmeans(m, "Variety", adj = "scheffe", plot = FALSE)$pairs
  expect_equal(ps$p.adj, pf(ps$statistic^2 / 2, 2, ps$df, lower.tail = FALSE))
})

test_that("a small group SD of a Poisson fit with very large counts is not singular (link scale: lme4's tolerance)", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(g = gl(12, 10), t = gl(2, 1, 120))
  d$y <- rpois(120, exp(18 + 8e-4 * rnorm(12)[d$g]))
  m <- suppressMessages(suppressWarnings(lme4::glmer(y ~ t + (1 | g), d, family = poisson)))
  expect_lt(attr(lme4::VarCorr(m)$g, "stddev"), 1e-3)
  expect_false(pm_singular(m))
})
