# Extracted from test-model-classes.R:29

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "predictmeans", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
skip_on_cran()
skip_if_not_installed("emmeans")
q <- function(e) suppressWarnings(suppressMessages(e))
