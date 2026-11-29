# These are computational regression tests, not tests of a statistical null.
# Every expected value is frozen; this file never rebuilds or rewrites it.

test_that("the benchmark explicitly requests unadjusted covariance", {
  # The original pinned semireg implementation ignored vcov_adjust and always
  # returned FALSE. A numerical test on that build alone could not detect an
  # omitted argument. Exercise the public-call contract with a TRUE default.
  testthat::local_mocked_bindings(
    predictmeans = function(model, modelterm, covariate, adj,
                            vcov_adjust = TRUE, ...) {
      expect_false(missing(vcov_adjust))
      expect_identical(vcov_adjust, FALSE)
      list(settings = list(vcov_adjust = vcov_adjust))
    },
    semipred = function(model, ..., unconditional = TRUE) {
      expect_false(missing(unconditional))
      expect_identical(unconditional, FALSE)
      list(settings = list(unconditional = unconditional))
    },
    .package = "predictmeans"
  )
  pm_grid_predictions(NULL, list(data = data.frame(col = 8, row = 5)))
})

test_that("the frozen grid and lookup callbacks preserve observation identity", {
  fixture <- pm_grid_fixture()
  expect_equal(nrow(fixture$data), 150L)
  expect_identical(as.integer(fixture$observed_indices), which(!is.na(fixture$data$y)))
  expect_identical(which(is.na(fixture$data$y)), c(7L, 51L, 92L))
  expect_identical(levels(fixture$data$trt), sprintf("T%02d", 1:10))
  expect_identical(levels(fixture$data$block), as.character(1:3))
  expect_identical(dim(fixture$fixed$X_all), c(150L, 15L))
  expect_identical(dim(fixture$fixed$X_observed), c(147L, 15L))
  expect_equal(qr(fixture$fixed$X_observed)$rank, 15L)
  for (model in names(fixture$models)) {
    spec <- fixture$models[[model]]
    expect_identical(names(spec$callback_Z), names(spec$scale2))
    for (component in names(spec$callback_Z)) {
      B <- spec$callback_Z[[component]]
      expect_true(all(is.finite(B)))
      callback <- pm_grid_callback(B, fixture$data)
      at <- c(150L, 7L, 1L, 7L, 51L, 92L)
      expect_identical(callback(fixture$data$col[at], fixture$data$row[at]), B[at, , drop = FALSE])
      expect_identical(callback(fixture$data$col[7L], fixture$data$row[7L]), B[7L, , drop = FALSE])
      expect_error(callback(1.5, 1), "planned grid coordinates", fixed = TRUE)
      scale2 <- sum(B[fixture$observed_indices, , drop = FALSE]^2) /
        length(fixture$observed_indices)
      expect_numeric_close(unname(spec$scale2[[component]]), unname(scale2),
                           atol = 1e-12, rtol = 1e-12,
                           label = paste(model, component, "observed-row normalization"))
    }
  }
})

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

test_that("residvariogram reproduces frozen Genstat residual calculations", {
  skip_on_cran()
  fixture <- pm_grid_fixture()
  observed <- fixture$observed_indices
  for (model in names(fixture$models)) {
    ref <- fixture$models[[model]]$expected_Genstat
    plots <- ref$plots[order(ref$plots$plot_id), , drop = FALSE]
    expect_identical(as.integer(plots$plot_id), seq_len(nrow(fixture$data)))
    actual <- predictmeans::residvariogram(
      model = plots$residual[observed],
      row = plots$row[observed], col = plots$col[observed],
      max_lag = c(5, 7), min_pairs = 20,
      robust = FALSE, nsim = 0, plot = FALSE
    )
    expected <- pm_grid_pool_genstat_variogram(ref$variogram)
    key <- pm_grid_key(actual$lag_row, actual$lag_col)
    i <- pm_grid_align(key, expected$key, paste(model, "variogram bins"))
    expect_equal(nrow(actual), 47L)
    expect_identical(as.integer(actual$n_pairs[i]), expected$n_pairs)
    expect_numeric_close(unname(actual$gamma[i]), unname(expected$gamma),
                         atol = 1e-12, rtol = 1e-12,
                         label = paste(model, "same-residual variogram"))
  }
})

test_that("the unreduced bases fit directly (review-semireg-2 J): = the Genstat fits of the reduced ones", {
  # Blocks wider than the data (149, 150 columns on 147 plots) and blocks of dependent columns: no projection,
  # no SVD, no 'by' columns. REML, treatment means and SEs equal the Genstat references of the kit, so the
  # outside reduction was an exact reparameterisation and semireg() now fits SpATS's own matrices.
  skip_on_cran()
  fixture <- pm_grid_fixture()
  d <- fixture$data[fixture$observed_indices, , drop = FALSE]
  ctrl <- lme4::lmerControl(optimizer = "nloptwrap", optCtrl = list(xtol_abs = 1e-10, ftol_abs = 1e-10, maxeval = 20000))
  for (model in names(fixture$models)) {
    spec <- fixture$models[[model]]
    cb <- lapply(spec$raw_Z, pm_grid_callback, planned = fixture$data)
    terms <- vapply(names(cb), function(k)
      paste0("s(col, row, bs = 'user', xt = list(basis = cb[['", k, "']], null = 'none'))"), "")
    f <- stats::as.formula(paste("y ~ trt + block + col * row +", paste(terms, collapse = " + ")))
    fit <- suppressMessages(suppressWarnings(semireg(f, data = d, control = ctrl)))
    expect_length(fit$u_lst, length(cb))
    expect_equal(as.numeric(logLik(fit)), spec$expected_Genstat$fit$logLik_R, tolerance = 1e-6)
    tr <- predictmeans(fit, "trt", covariate = c(col = 8, row = 5), vcov_adjust = FALSE)
    g <- spec$expected_Genstat$means[order(spec$expected_Genstat$means$treatment_id), ]
    expect_numeric_close(tr$means$estimate, g$mean, atol = 1e-5, rtol = 1e-6, label = paste(model, "raw means"))
    expect_numeric_close(tr$means$std.error, g$se, atol = 1e-5, rtol = 1e-5, label = paste(model, "raw SEs"))
  }
  # a block wider than the data is for penalised bases only: the model's own grouping factors are still checked
  fixture$data$plot <- factor(seq_len(nrow(fixture$data)))
  d$plot <- fixture$data$plot[fixture$observed_indices]
  cb <- lapply(fixture$models$psanova$raw_Z, pm_grid_callback, planned = fixture$data)
  expect_error(semireg(y ~ trt + block + col * row + (1 | plot) +
                         s(col, row, bs = "user", xt = list(basis = cb[["f_col_f_row"]], null = "none")), data = d),
               "number of levels of each grouping factor")
  expect_error(semireg_tmb(y ~ trt + block + col * row +
                             s(col, row, bs = "user", xt = list(basis = cb[["f_col_f_row"]], null = "none")), data = d),
               "semireg_tmb\\(\\) cannot fit them yet")
})

test_that("built-in bases bs = \"lvis\" and \"pspline2d\" give the Genstat fits (review-semireg-2 O)", {
  skip_on_cran()
  fixture <- pm_grid_fixture()
  d <- fixture$data[fixture$observed_indices, , drop = FALSE]
  grid <- list(col = 1:15, row = 1:10)
  ctrl <- lme4::lmerControl(optimizer = "nloptwrap", optCtrl = list(xtol_abs = 1e-10, ftol_abs = 1e-10, maxeval = 20000))
  cases <- list(
    lvis_separate = list(y ~ trt + block + col * row + s(col, row, bs = "lvis", xt = list(grid = grid)), 3),
    lvis_common = list(y ~ trt + block + col * row +
                         s(col, row, bs = "lvis", xt = list(grid = grid, penalty = "isotropic")), 1),
    psanova = list(y ~ trt + block + s(col, row, bs = "pspline2d", xt = list(grid = grid, interaction = "sum")), 5))
  for (model in names(cases)) {
    ref <- fixture$models[[model]]$expected_Genstat
    fit <- suppressMessages(suppressWarnings(semireg(cases[[model]][[1]], data = d, control = ctrl)))
    expect_length(fit$u_lst, cases[[model]][[2]])
    expect_equal(as.numeric(logLik(fit)), ref$fit$logLik_R, tolerance = 1e-8)
    tr <- predictmeans(fit, "trt", covariate = c(col = 8, row = 5), vcov_adjust = FALSE)
    g <- ref$means[order(ref$means$treatment_id), ]
    expect_numeric_close(tr$means$estimate, g$mean, atol = 1e-5, rtol = 1e-6, label = paste(model, "built-in means"))
    expect_numeric_close(tr$means$std.error, g$se, atol = 1e-5, rtol = 1e-5, label = paste(model, "built-in SEs"))
    sp <- semipred(fit, covariate = c("col", "row"), at = as.matrix(fixture$data[c("col", "row")]),
                   unconditional = FALSE)
    pl <- ref$plots[order(ref$plots$plot_id), ]
    expect_numeric_close(sp$means$estimate, pl$surface_mean, atol = 1e-5, rtol = 1e-6, label = paste(model, "surface"))
    expect_numeric_close(sp$means$std.error, pl$surface_se, atol = 1e-5, rtol = 1e-5, label = paste(model, "surface SEs"))
  }
  expect_identical(unique(pm_sr_smooth_table(fit)$basis), "pspline2d")
  # the product interaction (Genstat's TENSORSPLINE) is another covariance model than the sum (SpATS)
  sm <- function(int) mgcv::smoothCon(mgcv::s(col, row, bs = "pspline2d", xt = list(grid = grid, interaction = int)),
                                      data = fixture$data, absorb.cons = FALSE)[[1]]
  zp <- mgcv::smooth2random(sm("product"), c("col", "row"), type = 2)$rand[[5]]
  zs <- mgcv::smooth2random(sm("sum"), c("col", "row"), type = 2)$rand[[5]]
  expect_gt(max(abs(tcrossprod(zp) - tcrossprod(zs))), 1e-3)
  # prediction outside the grid stops; k is not an option
  expect_error(semipred(fit, covariate = c("col", "row"), at = cbind(col = 16, row = 5)), "outside the declared")
  expect_error(semireg(y ~ s(col, row, bs = "lvis", k = 5), data = d), "k is not supported")
})

test_that("bs = \"pspline2d\" with one coordinate: a P-spline with the line as its fixed part", {
  set.seed(2)
  d <- data.frame(x = seq(0, 10, length = 80))
  d$y <- sin(d$x) + rnorm(80, sd = 0.3)
  f <- suppressMessages(semireg(y ~ s(x, bs = "pspline2d", xt = list(nseg = 10)), data = d))
  expect_true("x" %in% names(lme4::fixef(f$semer)))
  expect_length(f$u_lst, 1)
  expect_lt(max(abs(fitted(f) - sin(d$x))), 0.4)
  # slopes up to the ends of the domain: one-sided differences there (before: a stop outside the domain)
  sl <- semipred(f, covariate = "x", at = c(0, 1e-3, 10 - 1e-3, 10), deriv = 1)$slopes
  expect_equal(sl$estimate[1], sl$estimate[2], tolerance = 1e-3)
  expect_equal(sl$estimate[4], sl$estimate[3], tolerance = 1e-3)
  # lvis: no slopes (piecewise linear); semiconstrained only for pspline2d surfaces
  fl <- suppressMessages(semireg(y ~ s(x, bs = "lvis", xt = list(nseg = 10)), data = d))
  expect_error(semipred(fl, covariate = "x", deriv = 1), "piecewise linear")
  expect_error(semireg(y ~ s(x, bs = "lvis", xt = list(penalty = "semiconstrained")), data = d), "two-dimensional")
})
