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
  skip_if_not_installed("glmmTMB")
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

test_that("bs = \"pspline2d\", xt$center = FALSE: Genstat's TENSORSPLINE (product interaction)", {
  # Genstat 24.2 run of dev/genstat/pspline2d-product.gen (fit a, ORTHOGONALIZATION=none), output in
  # dev/genstat/spatial-grid-2026-11-29/pspline2d-product-output.txt. Genstat scales each component to
  # trace(Z Z') = 150 on the full grid; its components map onto semireg's blocks by that trace.
  skip_on_cran()
  fixture <- pm_grid_fixture()
  d0 <- fixture$data[order(fixture$data$plot_id), ]
  d <- d0[!is.na(d0$y), ]
  f <- suppressMessages(semireg(y ~ trt + block + col * row + s(col, row, bs = "pspline2d",
         xt = list(grid = list(col = 1:15, row = 1:10), center = FALSE)), data = d,
         control = lme4::lmerControl(optimizer = "nloptwrap",
                                     optCtrl = list(xtol_abs = 1e-10, ftol_abs = 1e-10, maxeval = 20000))))
  vc_g <- c(smooth_row = 0.22702, col_by_smooth_row = 0.0043929, smooth_col = 0.32481,
            row_by_smooth_col = 0.065748, smooth_col_row = 4.7301e-05)
  s2_g <- 0.3129328717
  sed_g <- matrix(0, 10, 10)
  sed_g[upper.tri(sed_g)] <- 0
  sed_g[lower.tri(sed_g)] <- NA
  low <- c(0.2194120904, 0.2072707014, 0.2162913214, 0.2176570775, 0.2261747825, 0.2181449945, 0.2093810376, 0.2134471109, 0.2085232659, 0.2182342321, 0.2182985267, 0.2128712006, 0.2167938617, 0.2204479540, 0.2096944016, 0.2127269085, 0.2191954187, 0.2154251691, 0.2208914882, 0.2095030961, 0.2155203543, 0.2144934860, 0.2248553910, 0.2165804104, 0.2198899449, 0.2100589746, 0.2173406405, 0.2086441902, 0.2139672995, 0.2178289676, 0.2165151663, 0.2183367218, 0.2123058634, 0.2147573967, 0.2108458597, 0.2109791105, 0.2158964476, 0.2199582565, 0.2164682480, 0.2236066810, 0.2112376811, 0.2169031053, 0.2143637175, 0.2127617931, 0.2153386032)
  k <- 0
  for (i in 2:10) for (j in 1:(i - 1)) { k <- k + 1; sed_g[i, j] <- low[k] }
  # semireg's blocks at Genstat's variance parameters
  blocks <- paste0("s_col_row_", names(vc_g))
  tr <- vapply(blocks, function(b) sum(pm_sm_predict(f$smooths, d0[c("col", "row")], b)[[1]]^2), 0)
  vc_r <- stats::setNames(vc_g * 150 / tr, blocks)
  Zt <- lme4::getME(f$semer, "Ztlist")[paste0(blocks, ".(Intercept)")]
  stopifnot(!any(vapply(Zt, is.null, TRUE)))
  # the optimum: Genstat stopped at cycle 12 with its deviance still falling by 1e-4 a cycle, so its estimates are
  # compared loosely; its printed SEDs agree with semireg's optimum to 3e-4 (relative), although recomputed at its
  # printed variance parameters they would be 0.4% larger (the REML surface is flat along sigma2)
  X <- lme4::getME(f$semer, "X")
  it <- grep("^trt", colnames(X))
  Vt <- rbind(0, cbind(0, as.matrix(stats::vcov(f$semer))[it, it]))   # T01 is the reference level
  sed <- sqrt(outer(diag(Vt), diag(Vt), "+") - 2 * Vt)
  expect_equal(sed[lower.tri(sed)], sed_g[lower.tri(sed_g)], tolerance = 1e-3)
  vc <- as.data.frame(lme4::VarCorr(f$semer))
  expect_lt(max(abs(vc$vcov[match(blocks, vc$grp)] * tr / 150 - vc_g)), 0.005)    # (0.2292 vs 0.2270 the largest)
  expect_equal(stats::sigma(f$semer)^2, s2_g, tolerance = 1e-2)
  # REML at Genstat's estimates: Genstat prints -2 log L 296.60 (with the 2 pi constant)
  th <- sqrt(vc_r / s2_g)[sub("\\.\\(Intercept\\)$", "", names(lme4::getME(f$semer, "theta")))]
  crit_g <- f$semer@semireg_info$devfun(unname(th))
  expect_lt(abs(crit_g - 296.60), 0.005)
  # semireg's optimum is no worse, and close (Genstat stopped with its deviance still falling by 1e-4 a cycle)
  expect_lte(lme4::REMLcrit(f$semer), crit_g + 1e-8)
  expect_lt(crit_g - lme4::REMLcrit(f$semer), 0.02)
  # centred (the default) is another model: its fit does not depend on the coordinates' origin
  d2 <- d; d2$col <- d2$col + 100; d2$row <- d2$row + 100
  fc <- function(dat, g, cen) suppressMessages(semireg(y ~ trt + block + col * row + s(col, row, bs = "pspline2d",
                                  xt = list(grid = g, center = cen)), data = dat))
  g2 <- list(col = 101:115, row = 101:110)
  expect_equal(lme4::REMLcrit(fc(d2, g2, TRUE)$semer), lme4::REMLcrit(fc(d, list(col = 1:15, row = 1:10), TRUE)$semer),
               tolerance = 1e-6)
  expect_error(semireg(y ~ s(col, bs = "pspline2d", xt = list(center = FALSE)), data = d), "two-dimensional")
})

test_that("off-grid surface SEs of a basis wider than the data equal universal kriging", {
  # (an idea of the maintainer's outside spline kit, 2026-11-29) The surface at a new point is x0'b + z0'u;
  # its prediction error variance, given the variance parameters, is that of universal kriging with
  # V = sigma^2 I + sum_k tau_k Z_k Z_k', computed here by hand from the fit
  skip_on_cran()
  set.seed(541)
  d <- expand.grid(a = 1:5, b = 1:4)
  d$response <- 2 + sin(1.2*d$a)*cos(0.9*d$b) + rnorm(nrow(d), sd = 0.1)
  d <- d[-c(3L, 8L, 14L), ]
  fit <- suppressMessages(semireg(response ~ a*b + s(a, b, bs = "pspline2d",
                                  xt = list(grid = list(a = 1:5, b = 1:4), penalty = "isotropic")), data = d))
  expect_gt(ncol(lme4::getME(fit$semer, "Z")), nrow(d))            # wider than the data
  nd <- data.frame(a = c(1.4, 2.7, 4.6), b = c(1.8, 3.2, 2.4))
  sp <- semipred(fit, covariate = c("a", "b"), at = nd, unconditional = FALSE)$means
  X <- lme4::getME(fit$semer, "X")
  Z <- as.matrix(lme4::getME(fit$semer, "Z"))
  vc <- as.data.frame(lme4::VarCorr(fit$semer))
  s2 <- stats::sigma(fit$semer)^2
  G <- vc$vcov[vc$grp == names(fit$u_lst)] * diag(ncol(Z))
  V <- s2 * diag(nrow(d)) + Z %*% G %*% t(Z)
  X0 <- cbind(1, nd$a, nd$b, nd$a * nd$b)
  Z0 <- as.matrix(pm_sm_predict(fit$smooths, nd)[[1]])
  Vi <- solve(V)
  C <- Z %*% G %*% t(Z0)                                           # cov(y, f(x0))
  A <- t(X0) - t(X) %*% Vi %*% C
  pev <- diag(Z0 %*% G %*% t(Z0)) - colSums(C * (Vi %*% C)) + colSums(A * solve(t(X) %*% Vi %*% X, A))
  expect_equal(sp$std.error, sqrt(pev), tolerance = 1e-8)
  # the point estimates are the universal kriging predictor too
  b <- solve(t(X) %*% Vi %*% X, t(X) %*% Vi %*% d$response)
  expect_equal(sp$estimate, as.vector(X0 %*% b + t(C) %*% Vi %*% (d$response - X %*% b)), tolerance = 1e-8)
})

test_that("coordinate units and degenerate smooths (cases from the outside spline kit, 2026-11-29)", {
  set.seed(1)
  d <- expand.grid(x = seq(-5e-5, 5e-5, length.out = 5), w = seq(-5e-5, 5e-5, length.out = 4), r = 1:3)
  d$y <- rnorm(nrow(d))
  fx <- function(dat) pm_sm_build(pm_sm_parse(y ~ s(x, w, bs = "pspline2d", xt = list(nseg = c(2, 2))), dat), dat)$fixed
  # tiny units: x:w is still part of the fixed part (before: left out, a different model)
  expect_setequal(fx(d), c("x", "w", "x:w"))
  d1 <- transform(d, x = x * 1e5, w = w * 1e5)
  expect_setequal(fx(d1), c("x", "w", "x:w"))
  skip_on_cran()
  q <- function(e) suppressMessages(e)
  f0 <- q(semireg(y ~ s(x, w, bs = "pspline2d", xt = list(nseg = c(2, 2))), data = d))
  f1 <- q(semireg(y ~ s(x, w, bs = "pspline2d", xt = list(nseg = c(2, 2))), data = d1))
  expect_equal(unname(fitted(f0)), unname(fitted(f1)), tolerance = 1e-5)   # the same model in other units
  # a covariate with one value; a block zero at every observation; a block of one coefficient
  expect_error(semireg(y ~ s(x, bs = "pspline2d", xt = list(grid = seq(0, 1, length.out = 5), nseg = 3)),
                       data = data.frame(x = rep(0.5, 12), y = rnorm(12))), "one value in the data")
  dz <- expand.grid(x = 0:2, rep = 1:12); dz$y <- rnorm(nrow(dz)); dz$g <- as.numeric(dz$x == 1)
  expect_error(semireg(y ~ s(x, bs = "lvis", by = g, xt = list(grid = 0:2, nseg = 1)), data = dz),
               "zero at every observation")
  expect_error(semireg(y ~ s(x, bs = "lvis", xt = list(grid = 0:2, nseg = 1)), data = dz), "single random coefficient")
  # coordinates far from 0: the message says to centre them
  dl <- expand.grid(x = 1:6 + 5e5, w = 1:5 + 5e6, r = 1:4); dl$y <- rnorm(nrow(dl))
  expect_error(semireg(y ~ s(x, w, bs = "pspline2d"), data = dl), "far from 0.*centre them")
})

test_that("lvis and pspline2d also work in a plain mgcv::gam() (dense penalties there, sparse in semireg)", {
  set.seed(541)
  d <- expand.grid(a = 1:6, b = 1:5)
  d$y <- sin(d$a) * cos(d$b) + rnorm(30, sd = 0.2)
  g <- mgcv::gam(y ~ s(a, b, bs = "pspline2d", xt = list(nseg = c(3, 3))), data = d, method = "REML")
  # gam's REML is semireg's (the basis's constant dropped outside semireg, pm_psp_constraint(); before it, the
  # constant doubled the intercept and gam's REML was 17.26352 here, not semireg's 16.39)
  sr <- suppressMessages(semireg(y ~ s(a, b, bs = "pspline2d", xt = list(nseg = c(3, 3))), data = d))
  expect_equal(-g$gcv.ubre[[1]], as.numeric(logLik(sr$semer)), tolerance = 1e-5)
  expect_true(is.matrix(g$smooth[[1]]$S[[1]]))
  g2 <- mgcv::gam(y ~ s(a, bs = "lvis", xt = list(nseg = 3)), data = d, method = "REML")
  sr2 <- suppressMessages(semireg(y ~ s(a, bs = "lvis", xt = list(nseg = 3)), data = d))
  expect_equal(-g2$gcv.ubre[[1]], as.numeric(logLik(sr2$semer)), tolerance = 1e-5)
  sp <- predictmeans:::pm_sm_parse(y ~ s(a, b, bs = "pspline2d", xt = list(nseg = c(3, 3))), d)
  expect_s4_class(predictmeans:::pm_sm_build(sp, d)$smooths$sms[[1]]$S[[1]], "diagonalMatrix")
  expect_false(predictmeans:::pm_psp_state$sparse)
  expect_false(predictmeans:::pm_psp_state$semireg)
})
