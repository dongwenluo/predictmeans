## The messy-data test: missing responses, covariate values and unused columns (helper-messy.R)

test_that("rows with missing values: every function on every class as on the rows used (2)", {
  skip_on_cran()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  pm_messy_expect("na", part = 2)
})
