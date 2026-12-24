## The coding check, second half of the classes (see test-contrast-coding-1.R)

test_that("results do not depend on the contrasts of the fit, nor on options(contrasts = ) since (2)", {
  skip_on_cran()
  cls <- setdiff(pm_messy_installed(), pm_coding_no_class)
  bad <- unlist(lapply(cls[seq_along(cls) %% 2 == 0], pm_coding_run))
  expect_identical(as.character(bad), character(0))
})
