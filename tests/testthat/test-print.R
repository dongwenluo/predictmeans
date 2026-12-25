## print(), summary() and knit_print() of predictmeans results (R/autoplot.R, R/publish-markdown.R)

test_that("print() shows the means and a pairs count; summary() adds the pairs table; legacy keeps 1.x", {
  fm <- lm(yield ~ nitro*Variety, data = oats_fac())
  pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
  out <- capture.output(print(pm))
  expect_true(any(grepl("^ +Variety nitro estimate std.error", out)))
  nsig <- sum(pm$pairs$p.adj < 0.05)
  expect_true(any(grepl(paste0("^18 pairwise comparisons within each level of Variety; ", nsig,
                               " with adjusted p < 0.05. summary\\(\\) lists them."), out)))
  expect_false(any(grepl("contrast", out)))
  expect_false(any(grepl("Predicted Means", out, fixed = TRUE)))
  s <- capture.output(summary(pm))
  expect_true(any(grepl("^ +by +contrast estimate std.error", s)))
  expect_true(any(grepl("adj.conf.low adj.conf.high", s, fixed = TRUE)))
  expect_true(any(grepl("SED: [0-9.]+ \\(equal for all pairs\\)", s)))
  expect_true(any(grepl("Predicted Means", capture.output(print(pm, legacy = TRUE)), fixed = TRUE)))
  op <- options(predictmeans.print = "legacy")
  on.exit(options(op), add = TRUE)
  expect_true(any(grepl("Predicted Means", capture.output(print(pm)), fixed = TRUE)))
})

test_that("digits: argument and option; long pairs tables are cut with a line", {
  fm <- lm(yield ~ nitro*Variety, data = oats_fac())
  pm <- predictmeans(fm, "nitro:Variety", adj = "holm")
  expect_true(any(grepl("^ +0 +Golden Rain +80\\.00 ", capture.output(print(pm)))))
  expect_true(any(grepl("^ +0 +Golden Rain +80\\.0000 ", capture.output(print(pm, digits = 6)))))
  op <- options(predictmeans.digits = 6)
  on.exit(options(op), add = TRUE)
  expect_true(any(grepl("^ +0 +Golden Rain +80\\.0000 ", capture.output(print(pm)))))
  s <- capture.output(summary(pm))
  expect_true(any(grepl("^\\.\\.\\. 16 more rows: the pairs element", s)))     # 66 pairs, 50 shown
  expect_true(any(grepl("p-values: t tests, adjusted by 'holm'.", s, fixed = TRUE)))
  expect_true(any(grepl("p-values: t tests, not adjusted.",
                        capture.output(summary(predictmeans(fm, "nitro", adj = "none"))), fixed = TRUE)))
})

test_that("knit_print() renders pm_publish(); options(predictmeans.knit = 'console') keeps the console view", {
  skip_if_not_installed("knitr")
  fm <- lm(yield ~ nitro*Variety, data = oats_fac())
  pm <- predictmeans(fm, "nitro", adj = "holm")
  k <- knitr::knit_print(pm)
  expect_s3_class(k, "knit_asis")
  expect_identical(unclass(k), unclass(knitr::knit_print(pm_publish(pm))))
  expect_identical(sum(grepl("step-wise", strsplit(k, "\n")[[1]])), 1L)
  r2 <- R2_model(fm)
  expect_identical(unclass(knitr::knit_print(r2)), unclass(knitr::knit_print(pm_publish(r2))))
  op <- options(predictmeans.knit = "console")
  on.exit(options(op), add = TRUE)
  out <- capture.output(knitr::knit_print(pm))
  expect_true(any(grepl("^Predicted means for 'nitro'", out)))
  # step-wise adjustment: the LSD is labelled not adjusted, with one line saying why
  expect_true(any(grepl("LSD (5%, not adjusted)", out, fixed = TRUE)))
  expect_identical(sum(grepl("step-wise", out)), 1L)
  expect_false(any(grepl("Comparison intervals", out, fixed = TRUE)))     # not used: no letter_ci
})

test_that("summary() shows p.adj only when it differs from p.value", {
  fm <- lm(yield ~ nitro*Variety, data = oats_fac())
  expect_false(any(grepl("p.adj", capture.output(summary(predictmeans(fm, "nitro"))), fixed = TRUE)))
  expect_true(any(grepl("p.adj", capture.output(summary(predictmeans(fm, "nitro", adj = "holm"))), fixed = TRUE)))
})

test_that("a factor named group or scale is not duplicated; tidy(scale =) keeps it", {
  d <- oats_fac()
  names(d)[names(d) == "Variety"] <- "group"
  fl <- lm(log(yield) ~ nitro * group, data = d)
  p <- predictmeans(fl, "group", adj = "tukey")
  expect_identical(sum(names(p$means) == "group"), 1L)
  expect_false(any(grepl("^group\\.", names(p$means))))
  expect_true(".group" %in% names(p$means))
  names(d)[names(d) == "group"] <- "scale"
  ps <- predictmeans(lm(log(yield) ~ nitro * scale, data = d), "scale", adj = "tukey")
  expect_identical(sum(names(ps$means) == "scale"), 1L)
  tr <- tidy(ps, scale = "response")
  expect_identical(as.character(tr$scale), as.character(ps$means$scale))
  expect_true(all(tr$.scale == "response"))
})

test_that("print methods take digits from the option", {
  fm <- lm(yield ~ nitro + Variety, data = oats_fac())
  j <- pm_joint(fm, "nitro")
  op <- options(predictmeans.digits = 7)
  on.exit(options(op), add = TRUE)
  expect_true(any(grepl(format(signif(j$statistic, 7)), capture.output(print(j)), fixed = TRUE)))
})

test_that("summary() of semireg means names the covariate held fixed (settings$covariates is a data frame)", {
  skip_on_cran()
  set.seed(1)
  sp <- expand.grid(t = 0:10, A = factor(c("a1", "a2", "a3")), Block = factor(1:6))
  sp$y <- 2 + sin(sp$t/2) + c(0, 0.5, 1)[sp$A]*sp$t/10 + rnorm(6, 0, 0.5)[sp$Block] + rnorm(nrow(sp), 0, 0.3)
  fsp <- semireg(y ~ s(t, by = A, bs = "os", k = 6) + (1 | Block), data = sp)
  pm <- predictmeans(fsp, "A", covariate = c(t = 5), adj = "none")
  expect_identical(pm$settings$covariates, data.frame(t = 5))
  expect_true(any(grepl("Covariates fixed at: t = 5", capture.output(summary(pm)), fixed = TRUE)))
})

test_that("without adj, print() and summary() report no tests (adj = \"none\" does)", {
  skip_on_cran()
  fm <- lm(yield ~ Variety + Block, data = Oats)
  p0 <- predictmeans(fm, "Variety")
  p1 <- predictmeans(fm, "Variety", adj = "none")
  expect_false(p0$settings$compare)
  expect_true(p1$settings$compare)
  expect_equal(p0$pairs, p1$pairs)                     # the pairs are still made (SED and LSD)
  o0 <- capture.output(print(summary(p0)))
  expect_false(any(grepl("p-values:|pairwise comparisons|Comparison intervals|p < ", o0)))
  expect_true(any(grepl("^No comparisons asked for", o0)))
  expect_true(any(grepl("^SED: ", o0)) && any(grepl("^LSD ", o0)))
  o1 <- capture.output(print(summary(p1)))
  expect_true(any(grepl("pairwise comparisons", o1)) && any(grepl("^p-values: t tests, not adjusted", o1)))
  expect_false(any(grepl("^No comparisons asked for", o1)))
})

test_that("the comparison-interval line is printed only with letter_ci = TRUE", {
  fm <- lm(yield ~ Variety + Block, data = Oats)
  o <- capture.output(print(predictmeans(fm, "Variety", adj = "tukey")))
  expect_false(any(grepl("^Comparison intervals", o)))
  o <- capture.output(print(predictmeans(fm, "Variety", letter_ci = TRUE)))
  expect_true(any(grepl("^Comparison intervals: mean \\+/- [0-9.]+ SE \\([0-9.]+% intervals\\); means differ at the 5% level when these do not overlap", o)))
})

test_that("a covariate held at one value is printed once, not as a column", {
  fm <- lm(yield ~ nitro + Variety + Block, data = Oats)
  pm <- predictmeans(fm, "Variety")
  expect_true("nitro" %in% names(pm$means))                 # tidy() keeps it
  o <- capture.output(print(pm))
  expect_false(any(grepl("nitro", o[grep("estimate", o)])))
  expect_true(any(grepl("^Covariates fixed at: nitro = 0.3", o)))
})

test_that("equivalence without adj prints the equivalence tests only; step-wise adj marks the plot subtitle", {
  data(npk, package = "datasets")
  fm <- lm(yield ~ block + N * P, npk)
  s <- summary(predictmeans(fm, "N:P", equivalence = 2))
  out <- capture.output(print(s))
  expect_true(any(grepl("^Equivalence \\(two one-sided tests, margins -2 to 2\\)", out)))
  expect_false(any(grepl("p.value|p.adj", out)))
  expect_true(any(grepl("p.equiv", out)))
  p2 <- predictmeans(lm(yield ~ block + N * P * K, npk), "N:P", adj = "holm")
  expect_match(ggplot2::autoplot(p2, interval = "comparison")$labels$subtitle, "not adjusted: no interval goes with 'holm'",
               fixed = TRUE)
})

test_that("semireg means without adj: no tests or letters, back-transformation named", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(g = gl(3, 40), x = runif(120))
  d$y <- exp(1 + as.numeric(d$g) / 3 + sin(3 * d$x) + rnorm(120, sd = 0.2))
  sr <- semireg(log(y) ~ g + s(x), data = d)
  p <- suppressMessages(predictmeans(sr, "g"))
  expect_false(p$settings$compare)
  out <- capture.output(print(summary(p)))
  expect_true(any(grepl("^No comparisons asked for", out)))
  expect_false(any(grepl("p.value|letters|Letters", out)))
  expect_match(p$settings$back_transform$estimate, "geometric mean")
})
