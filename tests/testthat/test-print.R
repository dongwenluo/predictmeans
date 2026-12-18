## print(), summary() and knit_print() of predictmeans results (R/autoplot.R, R/publish-markdown.R)

oats_fac <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  d
}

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
                        capture.output(summary(predictmeans(fm, "nitro"))), fixed = TRUE)))
})

test_that("knit_print() renders the pm_publish() table; print() and the option keep the console view", {
  skip_if_not_installed("knitr")
  fm <- lm(yield ~ nitro*Variety, data = oats_fac())
  pm <- predictmeans(fm, "nitro", adj = "holm")
  k <- knitr::knit_print(pm)
  expect_s3_class(k, "knit_asis")
  expect_identical(unclass(k), unclass(knitr::knit_print(pm_publish(pm))))
  # (one note on the step-wise LSD, not two)
  expect_identical(sum(grepl("step-wise", strsplit(k, "\n")[[1]])), 1L)
  op <- options(predictmeans.knit = "print")
  on.exit(options(op), add = TRUE)
  out <- capture.output(k2 <- knitr::knit_print(pm))
  expect_true(any(grepl("^Predicted means for 'nitro'", out)))
})

test_that("print methods take digits from the option", {
  fm <- lm(yield ~ nitro + Variety, data = oats_fac())
  j <- pm_joint(fm, "nitro")
  op <- options(predictmeans.digits = 7)
  on.exit(options(op), add = TRUE)
  expect_true(any(grepl(format(signif(j$statistic, 7)), capture.output(print(j)), fixed = TRUE)))
})
