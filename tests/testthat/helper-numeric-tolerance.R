# Every finite element must satisfy abs(actual - expected) <=
# atol + rtol * abs(expected). The expected value defines the relative scale.
# Shapes and labels are part of the contract; align them explicitly upstream.
numeric_tolerance_check <- function(actual, expected, atol = 0, rtol = 0,
                                    label = "numeric result") {
  good_tol <- function(x) is.numeric(x) && length(x) == 1L &&
    is.finite(x) && x >= 0
  if (!good_tol(atol) || !good_tol(rtol))
    stop("atol and rtol must be finite, non-negative numeric scalars.")
  fail <- function(reason) list(pass = FALSE, message = paste0(label, ": ", reason))
  if (!is.numeric(actual) || !is.numeric(expected) ||
      is.complex(actual) || is.complex(expected))
    return(fail("both objects must be real numeric vectors or arrays."))
  if (length(actual) != length(expected)) return(fail("lengths differ."))
  if (!identical(dim(actual), dim(expected))) return(fail("dimensions differ."))
  if (!identical(names(actual), names(expected))) return(fail("names/order differ."))
  if (!identical(dimnames(actual), dimnames(expected)))
    return(fail("dimension labels/order differ."))

  a <- as.vector(actual)
  e <- as.vector(expected)
  if (!identical(is.na(a), is.na(e)) || !identical(is.nan(a), is.nan(e)))
    return(fail("NA/NaN patterns differ; missing values are never discarded."))
  if (!identical(is.infinite(a), is.infinite(e)))
    return(fail("infinite-value patterns differ."))
  ii <- is.infinite(e)
  if (any(ii) && !identical(sign(a[ii]), sign(e[ii])))
    return(fail("infinite-value signs differ."))

  take <- which(is.finite(e))
  err <- abs(a[take] - e[take])
  allowed <- atol + rtol * abs(e[take])
  if (any(!is.finite(allowed)))
    stop("Tolerance calculation overflowed; choose finite meaningful tolerances.")
  ratio <- ifelse(allowed > 0, err / allowed, ifelse(err == 0, 0, Inf))
  bad <- which(err > allowed)
  if (length(bad)) {
    j <- bad[which.max(ratio[bad])]
    return(list(pass = FALSE,
      message = sprintf(paste0("%s: %d/%d finite entries exceed tolerance; ",
        "worst index %d: actual=%.12g, expected=%.12g, ",
        "absolute error=%.6g, allowed=%.6g (%.3g times the limit)."),
        label, length(bad), length(take), take[j], a[take[j]], e[take[j]],
        err[j], allowed[j], ratio[j]),
      max_abs_error = max(err), max_error_ratio = max(ratio)))
  }
  list(pass = TRUE, message = paste0(label, ": within tolerance."),
       max_abs_error = if (length(err)) max(err) else 0,
       max_error_ratio = if (length(ratio)) max(ratio) else 0)
}

expect_numeric_close <- function(actual, expected, atol = 0, rtol = 0,
                                 label = "numeric result") {
  result <- numeric_tolerance_check(actual, expected, atol, rtol, label)
  testthat::expect(result$pass, result$message)
  invisible(actual)
}
