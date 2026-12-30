## The same-model test: units and origin, every class (helper-same-model.R)

test_that("a covariate at 300 (glmer still fits there): the same tests from every function, or a word", {
  skip_on_cran()
  pm_same_expect(pm_unit_classes("far"), function(cl) pm_unit_run(cl, "far"))
})

test_that("the guard sees wrong SEs of a fit that also says that it stopped short", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  # polr's own covariance with raw years: SEs hundreds of times too small
  d <- pm_unit_change(pm_conf_data(), "origin")
  b <- quiet(MASS::polr(ord ~ A * x + B, d, Hess = TRUE))
  a <- quiet(MASS::polr(ord ~ A * x + B, pm_conf_data(), Hess = TRUE))
  right <- quiet(pm_unit_se(a, "origin"))
  expect_equal(quiet(pm_unit_se(b, "origin")), right, tolerance = 0.25)
  j <- c("x", "Aa2:x")
  expect_gt(max(abs(sqrt(diag(quiet(vcov(b))))[j] / sqrt(diag(quiet(vcov(a))))[j] - 1)), 0.25)
})
