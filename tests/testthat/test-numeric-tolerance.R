testthat::test_that("numerical comparison uses an absolute floor and relative scale", {
  testthat::expect_true(numeric_tolerance_check(5e-9, 0, atol = 1e-8)$pass)
  testthat::expect_false(numeric_tolerance_check(2e-8, 0, atol = 1e-8)$pass)
  testthat::expect_true(numeric_tolerance_check(100.0005, 100,
                                              atol = 1e-8, rtol = 1e-5)$pass)
  testthat::expect_false(numeric_tolerance_check(100.002, 100,
                                               atol = 1e-8, rtol = 1e-5)$pass)
  # One bad entry cannot disappear in a vector-average comparison.
  testthat::expect_false(numeric_tolerance_check(c(rep(0, 999), 0.001),
                                                rep(0, 1000), atol = 1e-5)$pass)
})

testthat::test_that("numeric comparisons reject structural and missing-value changes", {
  testthat::expect_false(numeric_tolerance_check(c(1, 2), matrix(c(1, 2), 2))$pass)
  testthat::expect_false(numeric_tolerance_check(c(a = 1, b = 2),
                                                c(b = 1, a = 2))$pass)
  testthat::expect_false(numeric_tolerance_check(c(1, NA_real_), c(1, 2))$pass)
  testthat::expect_false(numeric_tolerance_check(c(1, NaN), c(1, NA_real_))$pass)
  testthat::expect_false(numeric_tolerance_check(c(1, -Inf), c(1, Inf))$pass)
  testthat::expect_true(numeric_tolerance_check(c(1, NA_real_, Inf),
                                               c(1, NA_real_, Inf))$pass)
})
