## Real data copied from agridat 1.27 (data sets yates_missing, harvey_lsmeans, john_alpha), against SAS PROC MIXED (REML, DDFM=KR) runs of
## dev/sas/pm-reference-agridat.sas (output: dev/sas/pm-reference-agridat-sas
## Results.pdf, 2026-12-02). Values as SAS prints them.

test_that("yates.missing (missing plots, no empty cell) = SAS", {
  data("yates_missing", package = "predictmeans", envir = environment())
  d <- yates_missing
  m <- lme4::lmer(y ~ n * p * k + (1 | block), data = d)
  a <- suppressMessages(anova(m))
  expect_equal(a[c("n", "n:k", "p:k", "n:p:k"), "F"], c(1.62, 4.21, 6.48, 3.80), tolerance = 0.01)
  expect_equal(a[c("n", "n:k"), "Df.res"], c(54.3, 54.5), tolerance = 0.002)
  pm <- predictmeans(m, "n:p", pairwise = TRUE)
  expect_equal(pm$means$estimate, c(3.1796, 2.9790, 3.3238, 3.1839), tolerance = 1e-4)
  expect_equal(pm$means$std.error, c(0.1711, 0.1638, 0.1638, 0.1607), tolerance = 1e-3)
  expect_equal(pm$means$df, c(34.6, 31, 31, 29.5), tolerance = 0.003)
  p <- pm$pairs[pm$pairs$level1 == "0:1" & pm$pairs$level2 == "1:0", ]
  expect_equal(c(p$estimate, p$std.error, p$df, p$p.value), c(-0.3448, 0.1924, 54.5, 0.0786),
               tolerance = 1e-3)
})

test_that("harvey.lsmeans (unbalanced sires in lines, covariate) = SAS", {
  data("harvey_lsmeans", package = "predictmeans", envir = environment())
  m <- lme4::lmer(adg ~ line + damage + weanage + (1 | line:sire), data = harvey_lsmeans)
  a <- suppressMessages(anova(m))
  expect_equal(a[c("line", "damage", "weanage"), "F"], c(0.22, 1.02, 3.00), tolerance = 0.02)
  expect_equal(a[c("line", "damage"), "Df.res"], c(6.91, 55.8), tolerance = 0.002)
  pl <- predictmeans(m, "line", pairwise = TRUE)
  expect_equal(pl$means$estimate, c(2.4360, 2.4976, 2.4029), tolerance = 1e-4)
  expect_equal(pl$means$std.error, c(0.08922, 0.1121, 0.07891), tolerance = 1e-3)
  expect_equal(pl$means$df, c(6.67, 7.37, 7.13), tolerance = 0.002)
  expect_equal(pl$pairs$df, c(6.9, 6.23, 8.09), tolerance = 0.003)
  expect_equal(pl$pairs$p.value, c(0.6775, 0.7853, 0.5221), tolerance = 1e-3)
  pd <- predictmeans(m, "damage")
  expect_equal(pd$means$estimate, c(2.4949, 2.4575, 2.3840), tolerance = 1e-4)
  expect_equal(pd$means$df, c(29.8, 22.6, 9.81), tolerance = 0.003)
})

test_that("john.alpha (alpha lattice, incomplete blocks) = SAS", {
  data("john_alpha", package = "predictmeans", envir = environment())
  m <- lme4::lmer(yield ~ rep + gen + (1 | rep:block), data = john_alpha)
  vc <- as.data.frame(lme4::VarCorr(m))
  expect_equal(vc$vcov, c(0.06194, 0.08523), tolerance = 1e-3)
  a <- suppressMessages(anova(m))
  expect_equal(a["gen", c("F", "Df.res")], data.frame(F = 5.35, Df.res = 34.3, row.names = "gen"),
               tolerance = 0.002, ignore_attr = TRUE)
  pm <- predictmeans(m, "gen", pairwise = TRUE)
  expect_equal(pm$means$estimate[1:3], c(5.1077, 4.4785, 3.4992), tolerance = 1e-4)
  expect_equal(c(mean(pm$pairs$std.error), range(pm$pairs$std.error)),
               c(0.2707963, 0.2617851, 0.2772618), tolerance = 1e-5)
  p <- pm$pairs[pm$pairs$level1 == "G01" & pm$pairs$level2 == "G02", ]
  expect_equal(c(p$estimate, p$std.error, p$df, p$p.value), c(0.6292, 0.2763, 38.2, 0.0285),
               tolerance = 1e-3)
})
