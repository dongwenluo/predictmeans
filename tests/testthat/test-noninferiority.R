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

test_that("equivalence_scale: margins on the response scale and as ratios", {
  skip_on_cran()
  set.seed(4)
  d <- data.frame(trt = factor(rep(c("A", "B", "C"), each = 80)))
  d$y <- rbinom(240, 1, c(0.5, 0.47, 0.3)[d$trt])
  g <- glm(y ~ trt, family = binomial, data = d)
  # a risk difference non-inferiority margin: the response differences, their SEs and df
  p <- predictmeans(g, "trt", equivalence = c(-0.1, Inf), equivalence_scale = "response")
  expect_equal(p$pairs$p.equiv, pt((p$pairs$response + 0.1) / p$pairs$response.std.error, p$pairs$df,
                                   lower.tail = FALSE), tolerance = 1e-12)
  expect_true(any(grepl("H0: response difference <= -0.1", capture.output(print(p)), fixed = TRUE)))
  # odds ratio margins = their logs on the comparison scale
  po <- predictmeans(g, "trt", equivalence = c(0.8, 1.25), equivalence_scale = "ratio")
  expect_equal(po$pairs$p.equiv, predictmeans(g, "trt", equivalence = log(c(0.8, 1.25)))$pairs$p.equiv,
               tolerance = 1e-12)
  expect_equal(predictmeans(g, "trt", equivalence = 1.25, equivalence_scale = "ratio")$pairs$p.equiv,
               po$pairs$p.equiv, tolerance = 1e-12)
  expect_true(any(grepl("odds ratio margins 0.8 to 1.25", capture.output(print(po)), fixed = TRUE)))
  C <- rbind(c(1, -1, 0)); colnames(C) <- levels(d$trt)
  expect_equal(contrastmeans(g, "trt", ctrmatrix = C, equivalence = c(0.8, 1.25), equivalence_scale = "ratio")$contrasts$p.equiv,
               contrastmeans(g, "trt", ctrmatrix = C, equivalence = log(c(0.8, 1.25)))$contrasts$p.equiv, tolerance = 1e-12)
  # plain stops where the scale does not exist
  fm <- lm(breaks ~ tension, data = warpbreaks)
  expect_error(predictmeans(fm, "tension", equivalence = 1.25, equivalence_scale = "ratio"), "these are differences")
  expect_error(predictmeans(fm, "tension", equivalence = 5, equivalence_scale = "response"),
               "already on the scale of the means")
  pr <- predictmeans(g, "trt", equivalence = 0.1, equivalence_scale = "response")$pairs
  expect_equal(contrastmeans(g, "trt", ctrmatrix = C, equivalence = 0.1, equivalence_scale = "response")$contrasts$p.equiv,
               pr$p.equiv[1], tolerance = 1e-10)                 # (levels 1 and 2)
  expect_error(contrastmeans(g, "trt", ctrmatrix = rbind(c(1, 0, 0)), equivalence = 1.25, equivalence_scale = "ratio"),
               "these are differences")
  expect_error(predictmeans(g, "trt", equivalence = c(-1, 2), equivalence_scale = "ratio"), "0 <= lower < upper")
  expect_error(predictmeans(g, "trt", equivalence = c(1.25, 0.8), equivalence_scale = "ratio"), "0 <= lower < upper")
  expect_error(predictmeans(g, "trt", equivalence = c(0, Inf), equivalence_scale = "ratio"), "not c\\(0, Inf\\)")
  expect_error(predictmeans(g, "trt", trans = I, equivalence = 0.1, equivalence_scale = "response"),
               "trans = I keeps the means on the model scale")
  # semireg: ratios on a log link (its pairs' ratio columns); no response-scale differences
  set.seed(2)
  ds <- data.frame(trt = factor(rep(c("a", "b"), each = 60)), x = runif(120), grp = factor(rep(1:12, 10)))
  ds$c <- rpois(120, exp(1 + 0.2 * (ds$trt == "b") + sin(3 * ds$x)))
  sr <- suppressMessages(semireg(c ~ trt + s(x) + (1 | grp), data = ds, family = poisson))
  pr <- suppressMessages(predictmeans(sr, "trt", equivalence = c(0.8, 1.25), equivalence_scale = "ratio"))
  pc <- suppressMessages(predictmeans(sr, "trt", equivalence = log(c(0.8, 1.25))))
  expect_equal(pr$pairs$p.equiv, pc$pairs$p.equiv, tolerance = 1e-12)
  expect_error(suppressMessages(predictmeans(sr, "trt", equivalence = 0.1, equivalence_scale = "response")),
               "not available for semireg fits")
  # average = "response" with an interaction: the ratio margins test the model-scale ratios, and the advice says so
  set.seed(3)
  dd <- data.frame(A = factor(rep(1:2, each = 100)), B = factor(rep(1:2, 100)))
  dd$y <- rpois(200, exp(1 + 0.3 * (dd$A == 2) + 0.5 * (dd$B == 2) - 0.6 * (dd$A == 2) * (dd$B == 2)))
  gp <- glm(y ~ A * B, poisson, data = dd)
  ra <- suppressMessages(predictmeans(gp, "A", average = "response", adj = "none", equivalence = c(0.8, 1.25),
                                      equivalence_scale = "ratio"))
  expect_equal(ra$pairs$p.equiv, suppressMessages(predictmeans(gp, "A", adj = "none",
                                                             equivalence = log(c(0.8, 1.25))))$pairs$p.equiv)
  expect_match(advice(ra)$text[advice(ra)$id == "ratio_model_scale"], "ratio margins test the ratios")
})

test_that("risk-difference margins with few events: advice rd_wald_few_events (dev/sim-rd-wald/)", {
  skip_on_cran()
  d <- data.frame(trt = factor(rep(c("A", "B"), each = 60)), y = c(rep(1:0, c(3, 57)), rep(1:0, c(12, 48))))
  g <- glm(y ~ trt, family = binomial, data = d)
  a <- advice(predictmeans(g, "trt", adj = "none", equivalence = c(-0.1, Inf), equivalence_scale = "response"))
  expect_true("rd_wald_few_events" %in% a$id)
  expect_match(a$text[a$id == "rd_wald_few_events"], "in A \\(fewest: 3\\)")
  # the same counts as cbind(events, non-events): the trials count
  d2 <- data.frame(trt = factor(c("A", "B")), s = c(3, 12), f = c(57, 48))
  g2 <- glm(cbind(s, f) ~ trt, family = binomial, data = d2)
  a2 <- advice(predictmeans(g2, "trt", adj = "none", equivalence = c(-0.1, Inf), equivalence_scale = "response"))
  expect_match(a2$text[a2$id == "rd_wald_few_events"], "fewest: 3")
  # enough events, or margins on another scale: no advice
  d3 <- data.frame(trt = factor(c("A", "B")), s = c(30, 42), f = c(30, 18))
  g3 <- glm(cbind(s, f) ~ trt, family = binomial, data = d3)
  expect_false("rd_wald_few_events" %in% advice(predictmeans(g3, "trt", adj = "none", equivalence = c(-0.1, Inf),
                                                             equivalence_scale = "response"))$id)
  expect_false("rd_wald_few_events" %in% advice(predictmeans(g, "trt", adj = "none", equivalence = log(c(0.8, 1.25))))$id)
  # a continuous proportion (quasibinomial, no trials): no events to count, no advice
  set.seed(5)
  dq <- data.frame(trt = factor(rep(c("A", "B"), each = 10)), y = runif(20, 0.3, 0.7))
  gq <- glm(y ~ trt, family = quasibinomial, data = dq)
  expect_false("rd_wald_few_events" %in% advice(predictmeans(gq, "trt", adj = "none", equivalence = c(-0.1, Inf),
                                                             equivalence_scale = "response"))$id)
  # y ~ f * site: many events per level of f, few in a cell it averages over: the cell is named
  ds <- expand.grid(trt = c("A", "B"), site = c("s1", "s2"))
  ds$s <- c(80, 85, 2, 40)
  ds$f <- c(40, 35, 118, 80)
  gs <- glm(cbind(s, f) ~ trt * site, family = binomial, data = ds)
  as <- advice(predictmeans(gs, "trt", adj = "none", equivalence = c(-0.1, Inf), equivalence_scale = "response"))
  expect_match(as$text[as$id == "rd_wald_few_events"], "in A:s2 \\(fewest: 2\\)")
})
