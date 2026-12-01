# Extracted from test-model-classes.R:18

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "predictmeans", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
skip_on_cran()
q <- function(e) suppressWarnings(suppressMessages(e))
mods <- pm_conf_fits()
grDevices::pdf(NULL)
on.exit(grDevices::dev.off())
for (f in names(pm_conf_functions)) for (nm in names(mods)) {
    r <- tryCatch(q(utils::capture.output(pm_conf_functions[[f]](mods[[nm]]))), error = function(e) e)
    key <- paste(f, nm, sep = ":")
    msg <- pm_conf_expect(f, nm)
    if (!is.na(msg)) {
      expect_s3_class(r, "error")
      if (inherits(r, "error")) expect_match(conditionMessage(r), msg, label = key)
    } else {
      expect_false(inherits(r, "error"), label = paste(key, if (inherits(r, "error")) conditionMessage(r)))
    }
  }
