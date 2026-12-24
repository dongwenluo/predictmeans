## The coding check (helper-messy.R): a fit with sum-to-zero contrasts, read after options("contrasts") has gone back to
## treatment contrasts, gives every function the results of the same fit with treatment contrasts. Unequal cells.
## Classes in two files, so that they run in parallel.

test_that("results do not depend on the contrasts of the fit, nor on options(contrasts = ) since (1)", {
  skip_on_cran()
  cls <- setdiff(pm_messy_installed(), pm_coding_no_class)
  bad <- unlist(lapply(cls[seq_along(cls) %% 2 == 1], pm_coding_run))
  expect_identical(as.character(bad), character(0))
})
