# The fixture contains numbers, not fitted objects or executable callbacks.
# Its reference values came from the reviewed R and actual Genstat runs.

# The CRAN tarball leaves this 0.7 MB file out (dev/build-cran.R): the tests skip when it is absent.
pm_grid_fixture <- function() {
  p <- testthat::test_path("fixtures", "genstat-grid-v1.rds")
  if (!file.exists(p)) testthat::skip("the Genstat grid fixture is not in this build")
  readRDS(p)
}

pm_grid_key <- function(col, row) paste(col, row, sep = ":")

pm_grid_callback <- function(B, planned) {
  stopifnot(is.matrix(B), is.numeric(B), nrow(B) == nrow(planned))
  keys <- pm_grid_key(planned$col, planned$row)
  if (anyDuplicated(keys)) stop("The planned grid has duplicate coordinates.")
  force(B)
  force(keys)
  function(col, row) {
    if (length(col) != length(row)) stop("col and row must have equal lengths.")
    if (anyNA(col) || anyNA(row)) stop("Coordinates must not be missing.")
    pos <- match(pm_grid_key(col, row), keys)
    if (anyNA(pos)) {
      stop("This frozen basis is defined only at the planned grid coordinates.")
    }
    B[pos, , drop = FALSE]
  }
}

pm_grid_align <- function(actual_keys, expected_keys, label) {
  if (anyNA(actual_keys) || anyNA(expected_keys) ||
      anyDuplicated(actual_keys) || anyDuplicated(expected_keys) ||
      length(actual_keys) != length(expected_keys) ||
      !setequal(actual_keys, expected_keys)) {
    stop(label, ": row keys are missing, duplicated or different.")
  }
  match(expected_keys, actual_keys)
}

pm_grid_fit <- function(fixture, model) {
  spec <- fixture$models[[model]]
  d <- fixture$data[fixture$observed_indices, , drop = FALSE]
  rownames(d) <- NULL
  callbacks <- lapply(spec$callback_Z, pm_grid_callback, planned = fixture$data)
  by_names <- spec$by_names
  if (length(by_names)) {
    stopifnot(identical(names(by_names), names(callbacks)))
    for (nm in unname(by_names)) d[[nm]] <- 1
  }
  terms <- vapply(names(callbacks), function(component) {
    by_text <- if (length(by_names)) paste0("by = ", by_names[[component]], ", ") else ""
    paste0("s(col, row, ", by_text,
           "bs = 'user', xt = list(basis = callbacks[['", component,
           "']], null = 'none'))")
  }, character(1))
  f <- stats::as.formula(
    paste("y ~ trt + block + col * row +", paste(terms, collapse = " + ")),
    env = environment()
  )
  ctrl <- lme4::lmerControl(
    optimizer = "nloptwrap",
    optCtrl = list(xtol_abs = 1e-10, ftol_abs = 1e-10, maxeval = 20000)
  )
  known_range <- '^The basis function of s\\(col, row, bs = "user"\\) fails just beyond the ends of the data;'
  expected_warnings <- unexpected_warnings <- singular_messages <- character()
  fit <- withCallingHandlers(
    predictmeans::semireg(
      f, data = d, REML = TRUE, control = ctrl,
      contrasts = list(trt = "contr.treatment", block = "contr.treatment")
    ),
    warning = function(w) {
      txt <- conditionMessage(w)
      if (grepl(known_range, txt)) {
        expected_warnings <<- c(expected_warnings, txt)
      } else {
        unexpected_warnings <<- c(unexpected_warnings, txt)
      }
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      txt <- conditionMessage(m)
      if (grepl("boundary (singular) fit", txt, fixed = TRUE)) {
        singular_messages <<- c(singular_messages, txt)
        invokeRestart("muffleMessage")
      }
    }
  )
  # The test checks unexpected_warnings; capturing is not silently accepting.
  list(fit = fit, data = d, expected_warnings = expected_warnings,
       unexpected_warnings = unexpected_warnings,
       singular_messages = singular_messages)
}

pm_grid_original_variances <- function(fit, spec) {
  blocks <- names(fit$refit$smoothZ)
  components <- names(spec$callback_Z)
  if (length(spec$by_names)) {
    terms <- vapply(spec$by_names, function(tag) {
      term <- blocks[endsWith(blocks, paste0("_", tag))]
      if (length(term) != 1L) stop("Cannot uniquely identify smooth block: ", tag)
      term
    }, character(1))
  } else {
    if (length(blocks) != 1L || length(components) != 1L) {
      stop("The common-variance model must contain one smooth block.")
    }
    terms <- stats::setNames(blocks, components)
  }
  vc <- as.data.frame(lme4::VarCorr(fit$semer))
  # Every smooth block has a single independent coefficient variance.
  tau <- vapply(components, function(component) {
    z <- vc$vcov[vc$grp == terms[[component]] & is.na(vc$var2)]
    if (length(z) != 1L || !is.finite(z)) {
      stop("Cannot identify the component variance for ", component)
    }
    z / spec$scale2[[component]]
  }, numeric(1))
  c(tau, residual = stats::sigma(fit$semer)^2)
}

pm_grid_predictions <- function(fit, fixture) {
  old <- options(predictmeans.semi_unconditional = FALSE)
  on.exit(options(old), add = TRUE)
  surface <- predictmeans::semipred(
    fit, covariate = c("col", "row"),
    at = as.matrix(fixture$data[c("col", "row")]),
    unconditional = FALSE, plot = FALSE
  )
  treatment <- predictmeans::predictmeans(
    fit, "trt", covariate = c(col = 8, row = 5), adj = "tukey",
    # The frozen R/Genstat reference uses unadjusted covariance. This must be
    # explicit: other semireg inference paths can apply KR adjustment by default.
    vcov_adjust = FALSE
  )
  list(surface = surface, treatment = treatment)
}

pm_grid_expect_reference <- function(fit, prediction, fixture, model,
                                     reference, source) {
  label <- paste(model, source)
  means <- prediction$treatment$means
  levels <- levels(fixture$data$trt)
  ref_means <- reference$means[order(reference$means$treatment_id), , drop = FALSE]
  testthat::expect_identical(as.character(ref_means$treatment), levels)
  i <- pm_grid_align(as.character(means$trt), levels, paste(label, "treatment means"))
  means <- means[i, , drop = FALSE]
  expect_numeric_close(unname(means$estimate), unname(ref_means$mean),
                       atol = 1e-5, rtol = 1e-7, label = paste(label, "means"))
  expect_numeric_close(unname(means$std.error), unname(ref_means$se),
                       atol = 1e-6, rtol = 1e-5, label = paste(label, "mean SEs"))

  pairs <- prediction$treatment$pairs
  rp <- reference$pairs
  expected_pair_keys <- paste(levels[rp$treatment1], levels[rp$treatment2], sep = ":")
  k <- pm_grid_align(paste(pairs$level1, pairs$level2, sep = ":"),
                     expected_pair_keys, paste(label, "pairs"))
  pairs <- pairs[k, , drop = FALSE]
  expect_numeric_close(unname(pairs$estimate), unname(rp$difference),
                       atol = 1e-5, rtol = 1e-7, label = paste(label, "differences"))
  expect_numeric_close(unname(pairs$std.error), unname(rp$sed),
                       atol = 1e-6, rtol = 1e-5, label = paste(label, "SEDs"))

  V <- attr(prediction$treatment, "vcov")
  testthat::expect_true(is.matrix(V))
  r <- pm_grid_align(rownames(V), levels, paste(label, "covariance rows"))
  c <- pm_grid_align(colnames(V), levels, paste(label, "covariance columns"))
  V <- V[r, c, drop = FALSE]
  rc <- reference$mean_covariance
  rv <- matrix(NA_real_, length(levels), length(levels), dimnames = list(levels, levels))
  rv[cbind(rc$treatment1, rc$treatment2)] <- rc$covariance
  expect_numeric_close(V, rv, atol = 1e-6, rtol = 1e-5,
                       label = paste(label, "mean covariance"))
  # These tight algebraic checks do not depend on an optimizer agreement.
  expect_numeric_close(unname(diag(V)), unname(means$std.error^2),
                       atol = 1e-12, rtol = 1e-10, label = paste(label, "SE covariance identity"))
  direct_sed <- sqrt(diag(V)[rp$treatment1] + diag(V)[rp$treatment2] -
                       2 * V[cbind(rp$treatment1, rp$treatment2)])
  expect_numeric_close(unname(pairs$std.error), unname(direct_sed),
                       atol = 1e-12, rtol = 1e-10, label = paste(label, "SED covariance identity"))

  surface <- prediction$surface$means
  ref_plots <- reference$plots[order(reference$plots$plot_id), , drop = FALSE]
  testthat::expect_identical(as.integer(ref_plots$plot_id), seq_len(nrow(fixture$data)))
  i <- pm_grid_align(pm_grid_key(surface$col, surface$row),
                     pm_grid_key(ref_plots$col, ref_plots$row), paste(label, "surface"))
  expect_numeric_close(unname(surface$estimate[i]), unname(ref_plots$surface_mean),
                       atol = 1e-5, rtol = 1e-7, label = paste(label, "surface means"))
  expect_numeric_close(unname(surface$std.error[i]), unname(ref_plots$surface_se),
                       atol = 1e-6, rtol = 1e-5, label = paste(label, "surface SEs"))
  observed <- fixture$observed_indices
  expect_numeric_close(unname(stats::fitted(fit)), unname(ref_plots$plot_mean[observed]),
                       atol = 1e-5, rtol = 1e-7, label = paste(label, "fitted observations"))
  expect_numeric_close(unname(stats::residuals(fit)), unname(ref_plots$residual[observed]),
                       atol = 1e-5, rtol = 1e-7, label = paste(label, "residuals"))
  ref_ll <- if ("REML_logLik" %in% names(reference$fit)) {
    reference$fit$REML_logLik
  } else reference$fit$logLik_R
  expect_numeric_close(as.numeric(stats::logLik(fit)), unname(ref_ll),
                       atol = 1e-6, rtol = 0, label = paste(label, "REML log likelihood"))
  actual_variance <- pm_grid_original_variances(fit, fixture$models[[model]])
  rv <- reference$variance
  i <- pm_grid_align(as.character(rv$component), names(actual_variance),
                     paste(label, "variance components"))
  expected_variance <- stats::setNames(rv$variance[i], names(actual_variance))
  positive <- expected_variance > 0
  expect_numeric_close(actual_variance[positive], expected_variance[positive],
                       atol = 5e-5, rtol = 1e-4, label = paste(label, "positive variances"))
  # Zero components are tested separately, without division by a zero reference.
  zeros <- fixture$models[[model]]$declared_zero_components
  testthat::expect_identical(names(expected_variance)[expected_variance == 0], zeros)
  if (length(zeros)) {
    gamma <- actual_variance[zeros] / actual_variance[["residual"]]
    testthat::expect_true(all(gamma >= 0 & gamma <= 1e-8),
                          info = paste(label, "zero-component variance/residual-variance ratios"))
  }
  invisible(NULL)
}

pm_grid_pool_genstat_variogram <- function(x) {
  # At column lag zero the two signs duplicate the same unordered plot pairs.
  keep <- is.finite(x$gamma) & x$n_pairs > 0 &
    (x$lag_col > 0 | x$signed_lag_row >= 0)
  x <- x[keep, , drop = FALSE]
  keys <- pm_grid_key(abs(x$signed_lag_row), x$lag_col)
  groups <- split(seq_len(nrow(x)), keys)
  do.call(rbind, lapply(names(groups), function(key) {
    z <- x[groups[[key]], , drop = FALSE]
    data.frame(key = key, gamma = sum(z$gamma * z$n_pairs) / sum(z$n_pairs),
               n_pairs = as.integer(sum(z$n_pairs)), stringsAsFactors = FALSE)
  }))
}
