## print() and tidy() of the smaller result classes: the printed text names what it is and shows the table's numbers;
## tidy() returns the table. (predictmeans(), contrastmeans(), curves, slopes: test-tidy.R, test-publish-views.R.)

# print() returns its argument invisibly and every string of 'want' is in the text
expect_prints <- function(x, want) {
  out <- capture.output(r <- withVisible(print(x)))
  expect_false(r$visible)
  expect_identical(r$value, x)
  for (w in want) expect_match(paste(out, collapse = "\n"), w, fixed = TRUE)
}

test_that("pm_eff_size() prints sigma, its df and the table", {
  fm <- lm(breaks ~ tension, warpbreaks)
  e <- pm_eff_size(quiet(predictmeans(fm, "tension", adj = "none")), sigma = sigma(fm), edf = df.residual(fm))
  expect_prints(e, c("Differences / sigma = 11.88 (edf = 51)", "95% limits, pointwise",
                     format(e$effect.size[1], digits = 4)))
})

test_that("survmeans() prints the medians, the reference values and where S(t) is", {
  skip_if_not_installed("survival")
  d <- lung_bayes()
  sm <- quiet(survmeans(survival::survreg(survival::Surv(time, status) ~ ecog + sex, d), "ecog", at = list(sex = "2")))
  expect_prints(sm, c("Survival curves of 'ecog'", "95% pointwise limits", "At: sex = 2", "Median survival time",
                      paste(nrow(sm$curves), "rows of S(t)")))
})

test_that("semireg: summary() prints the fixed effects and smooths; the extractors are those of the mixed model", {
  skip_on_cran()
  fit <- quiet(semireg(dist ~ s(speed), data = cars))
  expect_prints(summary(fit), c("Fixed effects", "Smooth terms", "speed"))
  expect_identical(family(fit), family(fit$semer))
  expect_identical(nlme::ranef(fit), lme4::ranef(fit$semer))
  expect_equal(nlme::fixef(fit), lme4::fixef(fit$semer))
})

test_that("Bayesian means and contrasts: print() names the interval, tidy() and as.data.frame() return the tables", {
  skip_on_cran()
  skip_if_not_installed("MCMCglmm")
  d <- warpbreaks
  set.seed(1)
  m <- MCMCglmm::MCMCglmm(breaks ~ wool + tension, data = d, verbose = FALSE, nitt = 1500, burnin = 500, thin = 5)
  m$data <- d
  pm <- quiet(predictmeans(m, "tension", adj = "none"))
  expect_s3_class(pm, "pm_bayesmeans")
  expect_prints(pm, c("95% equal-tailed credible interval", format(pm$means$estimate[1], digits = 4)))
  for (w in c("means", "pairs")) {
    expect_equal(tidy(pm, w), as.data.frame(pm, what = w), ignore_attr = TRUE)
    expect_equal(as.data.frame(pm, what = w), pm[[w]], ignore_attr = TRUE)
  }
  cm <- quiet(contrastmeans(m, "tension", list("M - L" = c(-1, 1, 0), "H - L" = c(-1, 0, 1))))
  expect_s3_class(cm, "pm_bayescontrasts")
  expect_equal(tidy(cm)$estimate, cm$contrasts$estimate)
  expect_equal(as.data.frame(cm), cm$contrasts, ignore_attr = TRUE)
  # the median of the draws of the coefficient, as the contrast is that coefficient
  expect_equal(cm$contrasts$estimate[1], stats::median(m$Sol[, "tensionM"]), tolerance = 1e-10)
  expect_prints(cm, c("M - L", format(cm$contrasts$estimate[1], digits = 4)))
})
