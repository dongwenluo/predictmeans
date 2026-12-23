# Extracted from test-genstat-grid.R:334

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "predictmeans", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
for (model_name in c("lvis_separate", "lvis_common", "psanova")) {
  local({
    model <- model_name
    test_that(paste(model, "refits and predicts against frozen R and clean Genstat results"), {
      skip_on_cran()
      fixture <- pm_grid_fixture()
      spec <- fixture$models[[model]]
      run <- pm_grid_fit(fixture, model)
      fit <- run$fit
      expect_true(length(run$unexpected_warnings) == 0L,
                  info = paste(run$unexpected_warnings, collapse = "\n"))
      expect_equal(stats::nobs(fit), 147L)
      expect_true(lme4::isREML(fit$semer))
      X <- lme4::getME(fit$semer, "X")
      expect_identical(colnames(X), colnames(fixture$fixed$X_observed))
      expect_numeric_close(unname(X), unname(fixture$fixed$X_observed),
                           atol = 1e-12, rtol = 0,
                           label = paste(model, "fixed design"))
      expect_equal(length(fit$refit$smoothZ), length(spec$callback_Z))

      # A valid zero component is allowed; unexplained optimizer trouble is not.
      conv <- fit$semer@optinfo$conv
      expect_true(is.null(conv$opt) || all(unlist(conv$opt) == 0),
                  info = paste(model, "optimizer return code"))
      messages <- as.character(unlist(conv$lme4$messages))
      zero_case <- length(spec$declared_zero_components) > 0L
      allowed <- zero_case & grepl("boundary (singular) fit", messages, fixed = TRUE)
      expect_true(length(messages[!allowed]) == 0L,
                  info = paste(messages[!allowed], collapse = "\n"))
      expect_identical(lme4::isSingular(fit$semer), zero_case)
      if (!zero_case) expect_length(run$singular_messages, 0L)

      prediction <- pm_grid_predictions(fit, fixture)
      expect_false(prediction$surface$settings$unconditional)
      expect_false(prediction$treatment$settings$vcov_adjust)
      pm_grid_expect_reference(fit, prediction, fixture, model, spec$expected_R, "R")
      pm_grid_expect_reference(fit, prediction, fixture, model,
                               spec$expected_Genstat, "clean Genstat")
    })
  })
}

# test -------------------------------------------------------------------------
set.seed(541)
d <- expand.grid(a = 1:6, b = 1:5)
d$y <- sin(d$a) * cos(d$b) + rnorm(30, sd = 0.2)
g <- mgcv::gam(y ~ s(a, b, bs = "pspline2d", xt = list(nseg = c(3, 3))), data = d, method = "REML")
expect_equal(g$gcv.ubre[[1]], 17.26352, tolerance = 1e-5)
expect_true(is.matrix(g$smooth[[1]]$S[[1]]))
g2 <- mgcv::gam(y ~ s(a, bs = "lvis", xt = list(nseg = 3)), data = d, method = "REML")
expect_equal(g2$gcv.ubre[[1]], 24.50768, tolerance = 1e-5)
