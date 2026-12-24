## The messy-data test: a combination of two factors without responses (helper-messy.R)

test_that("an empty cell of rows with missing responses: as when the rows are left out", {
  skip_on_cran()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  pm_messy_expect("cell")
})
