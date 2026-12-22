## Non-inferiority and non-superiority with one infinite margin (A2, dev/review-competitive-2026-12-22.md).
test_that("equivalence = c(-d, Inf) is one one-sided t test, labelled non-inferiority", {
  fm <- lm(breaks ~ wool + tension, data = warpbreaks)
  p <- predictmeans(fm, "tension", equivalence = c(-5, Inf))
  pr <- p$pairs
  # by hand: H0 difference <= -5, p = P(T > (est + 5)/SE)
  expect_equal(pr$p.equiv, pt((pr$estimate + 5)/pr$std.error, pr$df, lower.tail = FALSE), tolerance = 1e-12)
  ps <- predictmeans(fm, "tension", equivalence = c(-Inf, 5))
  expect_equal(ps$pairs$p.equiv, pt((ps$pairs$estimate - 5)/ps$pairs$std.error, ps$pairs$df), tolerance = 1e-12)
  out <- capture.output(print(p))
  expect_true(any(grepl("Non-inferiority of the first level to the second (one-sided test, H0: difference <= -5)", out,
                        fixed = TRUE)))
  expect_true(any(grepl("pairs non-inferior", out, fixed = TRUE)))
  expect_true(any(grepl("Non-superiority", capture.output(print(ps)), fixed = TRUE)))
  # with comparisons asked for, print() says what p.equiv tests too
  pa <- predictmeans(fm, "tension", adj = "tukey", equivalence = c(-5, Inf))
  expect_true(any(grepl("Non-inferiority", capture.output(print(pa)), fixed = TRUE)))
  # two finite margins: equivalence as before
  expect_true(any(grepl("Equivalence (two one-sided tests", capture.output(print(
    predictmeans(fm, "tension", equivalence = 5))), fixed = TRUE)))
  expect_error(predictmeans(fm, "tension", equivalence = c(-Inf, Inf)), "one of them finite")
  pub <- paste(capture.output(print(pm_publish(pa, table = "pairs"))), collapse = " ")
  expect_true(grepl("Non-inferiority", pub, fixed = TRUE))
})

test_that("non-inferiority p-values equal emmeans test(side = '>', delta = d)", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  fm <- lm(breaks ~ wool + tension, data = warpbreaks)
  p <- predictmeans(fm, "tension", equivalence = c(-5, Inf))
  e <- as.data.frame(emmeans::test(pairs(emmeans::emmeans(fm, "tension"), adjust = "none"), delta = 5, side = ">",
                                   adjust = "none"))
  expect_equal(p$pairs$p.equiv, e$p.value[match(p$pairs$contrast, e$contrast)], tolerance = 1e-10)
  cm <- contrastmeans(fm, "tension", ctrmatrix = rbind("L - M" = c(1, -1, 0)), equivalence = c(-5, Inf))
  expect_equal(tidy(cm)$p.equiv, e$p.value[e$contrast == "L - M"], tolerance = 1e-10)
})
