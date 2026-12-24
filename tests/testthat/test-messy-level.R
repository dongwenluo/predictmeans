## The messy-data test: a factor level without responses (helper-messy.R)

test_that("a level without data: the results of the other levels, or a clear stop", {
  skip_on_cran()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  pm_messy_expect("level")
})
