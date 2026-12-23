## Spatial and 1-D P-spline bases for semireg(): bs = "lvis" (linear B-splines, first differences; Genstat's
## LVIS) and bs = "pspline2d" (cubic B-splines, second differences; Genstat's TENSORSPLINE, or SpATS's PSANOVA
## with xt$interaction = "sum"). Each random component is its own block (one variance, or grouped by
## xt$penalty); the full penalised basis is kept, so blocks may be wider than the data (pm_sr_fit_lme4()).
## Adapted from code supplied by the maintainer (an outside AI's kit, 2026-11-29), checked against the
## maintainer's Genstat 24 runs (test-genstat-grid.R).

#' Spatial P-Spline Bases: LVIS and Cubic Tensor P-Splines
#'
#' Smooth bases for \code{\link{semireg}} formulas, written \code{s(x, bs = "lvis")} or
#' \code{s(col, row, bs = "pspline2d")}: the spline models of field-trial spatial analysis.
#'
#' \describe{
#'   \item{\code{bs = "lvis"}}{Linear variance with interaction splines (Piepho, Boer and Williams 2022; Genstat's
#'     LVIS): linear B-splines and first differences. Unpenalised part: the constant only; write \code{col + row}
#'     or \code{col * row} in the formula for a fixed trend. Two coordinates: three components (column smooth, row
#'     smooth, their product-penalty interaction).}
#'   \item{\code{bs = "pspline2d"}}{Cubic B-splines and second differences (P-splines). Unpenalised part
#'     \code{1, x} (one coordinate) or \code{1, col, row, col:row} (two), added by \code{semireg()}. Two
#'     coordinates: five components (two marginal smooths, each smooth times the other coordinate's line, and the
#'     smooth-by-smooth interaction).}
#' }
#'
#' Options, in \code{xt = list(...)}:
#' \describe{
#'   \item{\code{grid}}{The planned grid: an equally spaced vector (one coordinate) or a list named by the
#'     coordinates, e.g. \code{list(col = 1:15, row = 1:10)}. Give it when whole rows or columns have no data, so
#'     knots keep the field's spacing. Default: the distinct values of the data (equally spaced), or their range
#'     with \code{nseg}.}
#'   \item{\code{nseg}}{Equal intervals per coordinate (default: one per grid step; fewer gives a smaller basis).}
#'   \item{\code{penalty}}{\code{"unconstrained"} (default): one variance per component;
#'     \code{"semiconstrained"} (pspline2d surfaces): each marginal smooth shares its variance with its linear
#'     interaction; \code{"isotropic"}: one variance for all components.}
#'   \item{\code{interaction}}{pspline2d surfaces: \code{"product"} (default; the tensor product of the whitened
#'     marginal bases, as Genstat's TENSORSPLINE) or \code{"sum"} (each tensor column scaled by the sum of its
#'     marginal penalty eigenvalues, as SpATS's PSANOVA).}
#'   \item{\code{center}}{pspline2d surfaces: \code{TRUE} (default) multiplies the marginal smooths by the
#'     coordinates centred at the grid's midpoint, so the fit does not depend on where the coordinates start;
#'     \code{FALSE} uses the coordinates as they are, as Genstat's TENSORSPLINE (with
#'     \code{ORTHOGONALIZATION=none}; its default orthogonalised basis gave the same SEDs to 1e-6), whose fit
#'     changes when the grid is numbered from another origin.}
#' }
#'
#' The knots, eigenvectors and coordinate origins are stored with the fit and used for prediction; prediction
#' outside the grid's range stops. The bases are not orthogonalised against their fixed part, and components that
#' share a variance keep their relative scales. \code{k}, \code{m}, \code{fx = TRUE}, \code{id} and random
#' curves \code{(s(...) | g)} are not available; factors go in \code{by}. Blocks with more columns than
#' observations (a full grid with missing plots) are fitted by \code{semireg()}; \code{semireg_tmb()} stops for
#' them (use a smaller \code{nseg}). In \code{s()} of \code{mgcv::gam()}, \code{bam()}, \code{gamm()}, \pkg{gamm4}
#' or \pkg{brms} the constant column is dropped, so \code{gam(method = "REML")} and \pkg{gamm4} fit the same model
#' as \code{semireg()} (REML to 1e-6). \code{gamm()} and \code{bam()} can stop well below the REML optimum of these
#' many-variance bases (2-D \code{lvis}: 0.56 in log-likelihood with \code{gamm()}); use \code{gam()} or
#' \pkg{gamm4}.
#'
#' Checked on a 15 x 10 trial with 3 missing plots against Genstat 24 runs with the same bases (LVIS with three
#' variances and with one, cubic with the sum interaction): REML to 1e-8, treatment means, SEs and the surface to
#' about 1e-6
#' (\href{https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-genstat-grid.R}{\code{tests/testthat/test-genstat-grid.R}}).
#' The product interaction with \code{center = FALSE} is
#' Genstat's TENSORSPLINE: its REML likelihood at Genstat's estimates equals Genstat's to 0.005, and the SEDs at
#' the optimum agree to 3e-4 (Genstat 24.2); the default centred form differs from it only in the
#' origin of the linear-by-smooth terms.
#'
#' @references
#' Piepho, H.-P., Boer, M. P. and Williams, E. R. (2022). Two-dimensional P-spline smoothing for spatial
#' analysis of plant breeding trials. \emph{Biometrical Journal}, 64(5), 835--857. \doi{10.1002/bimj.202100212}
#'
#' Rodriguez-Alvarez, M. X., Boer, M. P., van Eeuwijk, F. A. and Eilers, P. H. C. (2018). Correcting for spatial
#' heterogeneity in plant breeding experiments with P-splines. \emph{Spatial Statistics}, 23, 52--71.
#' \doi{10.1016/j.spasta.2017.10.003}
#' @seealso \code{\link{semireg}}, \code{\link{semipred}}, \code{\link{residvariogram}}
#' @name spatial_splines
#' @aliases lvis pspline2d
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- expand.grid(col = 1:12, row = 1:8)
#' d$trt <- factor(sample(rep(1:8, 12)))
#' d$y <- sin(d$col/3) + cos(d$row/2) + as.numeric(d$trt)/4 + rnorm(nrow(d), sd = 0.3)
#' d$y[c(5, 40)] <- NA
#' grid <- list(col = 1:12, row = 1:8)
#' fl <- semireg(y ~ trt + col * row + s(col, row, bs = "lvis", xt = list(grid = grid)), data = d)
#' fp <- semireg(y ~ trt + s(col, row, bs = "pspline2d", xt = list(grid = grid, nseg = c(6, 4))),
#'               data = d)
#' predictmeans(fl, "trt", covariate = c(col = 6, row = 4))$means
#' }
NULL

pm_psp_coordinates <- function(data, terms, allow_empty = FALSE) {
  if (!length(terms) %in% 1:2 || anyDuplicated(terms)) {
    stop("A lvis or pspline2d basis needs one or two distinct numeric coordinates.", call. = FALSE)
  }
  x <- lapply(terms, function(v) data[[v]])
  names(x) <- terms
  ok <- vapply(x, function(z) is.numeric(z) && is.null(dim(z)) &&
                 all(is.finite(z)), logical(1))
  if (!all(ok) || length(unique(lengths(x))) != 1L ||
      (!allow_empty && !length(x[[1L]]))) {
    stop("Spatial spline (lvis, pspline2d) coordinates must be equally long, finite numeric vectors.", call. = FALSE)
  }
  x
}

pm_psp_grid <- function(x, name) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) < 2L ||
      any(!is.finite(x)) || any(diff(x) <= 0)) {
    stop("The declared grid for '", name, "' must contain at least two finite, strictly increasing values.",
         call. = FALSE)
  }
  h <- diff(x)
  if (max(abs(h - mean(h))) > 1e-8 * max(abs(h))) {
    stop("The declared grid for '", name, "' must be equally spaced. ",
         "Supply the complete planned grid in xt$grid; do not close missing field gaps.", call. = FALSE)
  }
  as.numeric(x)
}

pm_psp_range_check <- function(x, margin, name) {
  outside <- x < margin$domain[1L] | x > margin$domain[2L]
  if (any(outside)) {
    stop("'", name, "' = ", format(x[which(outside)[1L]], digits = 8),
         " is outside the declared spline domain [",
         paste(format(margin$domain, digits = 8), collapse = ", "),
         "]. Predict inside this domain or refit with an extended xt$grid.", call. = FALSE)
  }
  invisible(TRUE)
}

pm_psp_margin <- function(grid, nseg, degree, diff_order, center = TRUE) {
  domain <- range(grid)
  h <- diff(domain) / nseg
  knots <- domain[1L] + seq.int(-degree, nseg + degree) * h
  # Multiplication can round an endpoint inward (e.g. 49 intervals on
  # [0, 1]); splineDesign then rejects the supplied domain boundary.
  knots[c(degree + 1L, nseg + degree + 1L)] <- domain
  q <- nseg + degree
  D <- diff(diag(q), differences = diff_order)
  ee <- eigen(crossprod(D), symmetric = TRUE)
  keep <- seq_len(q - diff_order)
  d <- ee$values[keep]
  if (any(!is.finite(d)) || any(d <= 0)) {
    stop("The spline penalty is numerically singular; reduce xt$nseg.", call. = FALSE)
  }
  U <- ee$vectors[, keep, drop = FALSE]
  # A reproducible sign convention, without relying on it for covariance tests.
  for (j in seq_len(ncol(U))) {
    if (U[which.max(abs(U[, j])), j] < 0) U[, j] <- -U[, j]
  }
  list(grid = grid, domain = domain, knots = knots, nseg = nseg,
       degree = degree, diff_order = diff_order, center = if (center) mean(domain) else 0, scale = 1,
       eigenvalues = d, U = U, W = sweep(U, 2L, sqrt(d), "/"))
}

pm_psp_margin_eval <- function(margin, x, name) {
  pm_psp_range_check(x, margin, name)
  B <- if (length(x)) splines::splineDesign(margin$knots, x, ord = margin$degree + 1L) else
    matrix(numeric(0), 0L, nrow(margin$U))
  R <- B %*% margin$U
  list(Z = sweep(R, 2L, sqrt(margin$eigenvalues), "/"), R = R,
       linear = (x - margin$center) / margin$scale)
}

## Row tensor with the first coordinate's coefficient index varying fastest.
pm_psp_tensor <- function(A, B) {
  do.call(cbind, lapply(seq_len(ncol(B)), function(j) A * B[, j]))
}

pm_psp_evaluate <- function(basis, x) {
  m <- lapply(seq_along(x), function(j) pm_psp_margin_eval(basis$margins[[j]], x[[j]], basis$terms[j]))
  n <- length(x[[1L]])
  N <- matrix(1, n, 1L, dimnames = list(NULL, "(Intercept)"))
  Z <- list(m[[1L]]$Z)
  if (length(x) == 1L) {
    if (basis$diff_order == 2L) N <- cbind(N, m[[1L]]$linear)
  } else {
    Z <- c(Z, list(m[[2L]]$Z))
    if (basis$diff_order == 2L) {
      N <- cbind(N, m[[1L]]$linear, m[[2L]]$linear, m[[1L]]$linear * m[[2L]]$linear)
      Z <- c(Z, list(m[[1L]]$Z * m[[2L]]$linear, m[[2L]]$Z * m[[1L]]$linear))
    }
    interaction <- if (basis$interaction == "product") {
      pm_psp_tensor(m[[1L]]$Z, m[[2L]]$Z)
    } else {
      d <- as.vector(outer(basis$margins[[1L]]$eigenvalues,
                           basis$margins[[2L]]$eigenvalues, "+"))
      sweep(pm_psp_tensor(m[[1L]]$R, m[[2L]]$R), 2L, sqrt(d), "/")
    }
    Z <- c(Z, list(interaction))
  }
  colnames(N) <- basis$null_names
  names(Z) <- basis$component_names
  grouped <- lapply(basis$groups, function(idx) do.call(cbind, Z[idx]))
  for (nm in names(grouped)) colnames(grouped[[nm]]) <- paste0(nm, "_", seq_len(ncol(grouped[[nm]])))
  list(N = N, Z = grouped)
}

pm_psp_construct <- function(object, data, knots, preset) {
  x <- pm_psp_coordinates(data, object$term)
  ndim <- length(x)
  if (length(object$bs.dim) != 1L || is.na(object$bs.dim) || object$bs.dim != -1) {
    stop("Use xt = list(nseg = ...) for a lvis or pspline2d basis; k is not supported.", call. = FALSE)
  }
  if (!is.null(object$p.order) && any(!is.na(object$p.order))) {
    stop("The degree and difference order are fixed by the lvis and pspline2d bases; m is not supported.",
         call. = FALSE)
  }
  if (isTRUE(object$fixed) || !is.null(object$id)) {
    stop("lvis and pspline2d do not support fx = TRUE or id; use xt$penalty to group their variances.",
         call. = FALSE)
  }
  if (any(vapply(object$term, function(v) !is.null(knots[[v]]), logical(1)))) {
    stop("Declare lvis/pspline2d knots with xt$grid and xt$nseg, not knots.", call. = FALSE)
  }
  xt <- object$xt
  if (is.null(xt)) xt <- list()
  if (!is.list(xt) || (length(xt) && (is.null(names(xt)) || anyNA(names(xt)) ||
      any(!nzchar(names(xt))) || anyDuplicated(names(xt))))) {
    stop("xt must be a named list of lvis/pspline2d options.", call. = FALSE)
  }
  unknown <- setdiff(names(xt), c("grid", "nseg", "penalty", "interaction", "center"))
  if (length(unknown)) stop("Unknown lvis/pspline2d option(s): ", paste(unknown, collapse = ", "), ".", call. = FALSE)
  choice <- function(z, choices, name) {
    if (is.null(z)) return(choices[1L])
    if (!is.character(z) || length(z) != 1L || is.na(z) || !z %in% choices) {
      stop("xt$", name, " must be one of: ", paste(shQuote(choices), collapse = ", "), ".", call. = FALSE)
    }
    z
  }
  penalty <- choice(xt$penalty, c("unconstrained", "semiconstrained", "isotropic"), "penalty")
  interaction <- choice(xt$interaction, c("product", "sum"), "interaction")
  center <- if (is.null(xt$center)) TRUE else xt$center
  if (!isTRUE(center) && !isFALSE(center)) stop("xt$center must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(xt$center) && (preset == "lvis" || ndim != 2L)) {
    stop("xt$center is for two-dimensional pspline2d surfaces (the only bases with linear-by-smooth terms).",
         call. = FALSE)
  }
  degree <- if (preset == "lvis") 1L else 3L
  diff_order <- if (preset == "lvis") 1L else 2L
  if (interaction == "sum" && (ndim != 2L || diff_order != 2L)) {
    stop("xt$interaction = 'sum' is available only for a two-dimensional pspline2d basis.", call. = FALSE)
  }
  grid <- xt$grid
  if (is.null(grid)) {
    grid <- if (is.null(xt$nseg)) lapply(x, function(z) sort(unique(z))) else lapply(x, range)
  } else if (ndim == 1L && is.numeric(grid)) {
    grid <- stats::setNames(list(grid), object$term)
  } else if (!is.list(grid) || length(grid) != ndim || is.null(names(grid)) ||
             anyDuplicated(names(grid)) || !setequal(names(grid), object$term)) {
    stop("xt$grid must be a numeric vector for one coordinate, or a list named by the spline coordinates.", call. = FALSE)
  }
  grid <- grid[object$term]
  grid <- stats::setNames(lapply(seq_along(grid), function(j) pm_psp_grid(grid[[j]], object$term[j])), object$term)
  nseg <- if (is.null(xt$nseg)) lengths(grid) - 1L else xt$nseg
  if (!is.numeric(nseg) || !is.null(dim(nseg)) || !length(nseg) %in% c(1L, ndim) || any(!is.finite(nseg)) ||
      any(nseg < 1L | nseg != floor(nseg) | nseg > .Machine$integer.max - degree)) {
    stop("xt$nseg must contain one positive integer or one per spline coordinate.", call. = FALSE)
  }
  nseg <- rep(as.integer(nseg), length.out = ndim)
  margins <- stats::setNames(lapply(seq_along(grid), function(j)
    pm_psp_margin(grid[[j]], nseg[j], degree, diff_order, center)), object$term)
  component_names <- paste0("smooth_", object$term)
  null_names <- "(Intercept)"
  if (diff_order == 2L) {
    null_names <- c(null_names, object$term)
    if (ndim == 2L) {
      null_names <- c(null_names, paste(object$term, collapse = ":"))
      component_names <- c(component_names, paste0(object$term[2L], "_by_smooth_", object$term[1L]),
                           paste0(object$term[1L], "_by_smooth_", object$term[2L]))
    }
  }
  if (ndim == 2L) component_names <- c(component_names, paste0("smooth_", paste(object$term, collapse = "_")))
  groups <- stats::setNames(as.list(seq_along(component_names)), component_names)
  if (penalty == "semiconstrained" && (ndim != 2L || diff_order != 2L)) {
    stop("xt$penalty = 'semiconstrained' is for two-dimensional pspline2d surfaces (it pairs each marginal ",
         "smooth with its linear-by-smooth part); use 'unconstrained' or 'isotropic'.", call. = FALSE)
  }
  if (ndim == 2L && diff_order == 2L && penalty == "semiconstrained") {
    groups <- stats::setNames(list(c(1L, 3L), c(2L, 4L), 5L),
                             c(paste0("marginal_", object$term), "interaction"))
  }
  if (penalty == "isotropic") groups <- list(spatial = seq_along(component_names))
  basis <- list(terms = object$term, preset = preset, degree = degree, diff_order = diff_order,
                grid = grid, nseg = nseg, margins = margins, interaction = interaction,
                penalty = penalty, component_names = component_names, groups = groups,
                null_names = null_names, orthogonalization = "none",
                scaling = "raw marginal penalty; normalize final groups in semireg")
  parts <- pm_psp_evaluate(basis, x)
  object$X <- do.call(cbind, c(list(parts$N), parts$Z))
  widths <- vapply(parts$Z, ncol, integer(1))
  ends <- ncol(parts$N) + cumsum(widths)
  indices <- Map(seq.int, ends - widths + 1L, ends)
  basis$null_columns <- seq_len(ncol(parts$N))
  basis$random_columns <- indices
  # penalties: selectors of each component's columns. Sparse diagonals in
  # semireg's own build (pm_sm_build(); a dense q x q matrix per component took
  # 69 MB on a 30 x 40 grid, 0.1 MB sparse); dense for a plain mgcv::gam(),
  # whose fitting code needs base matrices
  sparse <- isTRUE(pm_psp_state$sparse)
  object$S <- lapply(indices, function(idx) {
    d <- numeric(ncol(object$X))
    d[idx] <- 1
    if (sparse) Matrix::Diagonal(x = d) else diag(d)
  })
  object$rank <- unname(widths)
  object$null.space.dim <- ncol(parts$N)
  object$C <- pm_psp_constraint(ncol(object$X))
  object$bs.dim <- object$df <- ncol(object$X)
  object$no.rescale <- TRUE
  object$side.constrain <- FALSE
  object$repara <- FALSE
  object$pm_basis <- basis
  class(object) <- c("pm_pspline.smooth", "mgcv.smooth")
  object
}

#' @exportS3Method mgcv::smooth.construct lvis.smooth.spec
smooth.construct.lvis.smooth.spec <- function(object, data, knots) {
  pm_psp_construct(object, data, knots, "lvis")
}

#' @exportS3Method mgcv::smooth.construct pspline2d.smooth.spec
smooth.construct.pspline2d.smooth.spec <- function(object, data, knots) {
  pm_psp_construct(object, data, knots, "pspline")
}

#' @exportS3Method mgcv::Predict.matrix pm_pspline.smooth
Predict.matrix.pm_pspline.smooth <- function(object, data) {
  x <- pm_psp_coordinates(data, object$term, allow_empty = TRUE)
  parts <- pm_psp_evaluate(object$pm_basis, x)
  do.call(cbind, c(list(parts$N), parts$Z))
}

## The constraint of lvis/pspline2d outside semireg: the coefficient of the basis's constant (column 1 of N) is 0,
## so the constant does not double the model's intercept; absorbed by mgcv, it drops that column and the penalties
## stay disjoint diagonal selectors (smooth2random.pm_pspline.smooth()). semireg() takes N as fixed terms: none.
pm_psp_constraint <- function(p) {
  if (isTRUE(pm_psp_state$semireg)) return(matrix(0, 0, p))
  C <- matrix(0, 1, p)
  C[1, 1] <- 1
  C
}

## Whether lvis/pspline2d constructors return sparse penalties, and whether the
## own bases are set up without a constraint (pm_sm_constraint()): TRUE only
## while semireg builds its smooths (pm_sm_build()).
pm_psp_state <- new.env(parent = emptyenv())
pm_psp_state$sparse <- FALSE
pm_psp_state$semireg <- FALSE

#' @exportS3Method mgcv::smooth2random pm_pspline.smooth
smooth2random.pm_pspline.smooth <- function(object, vnames, type = 1) {
  # type 2: lme4 form (semireg(), gamm4()); type 1: nlme form, mgcv's default (gamm())
  if (!as.numeric(type) %in% 1:2) stop("smooth2random(): type must be 1 or 2.", call. = FALSE)
  q <- ncol(object$X)
  if (!length(object$S)) stop("The lvis/pspline2d basis has no penalty matrices.", call. = FALSE)
  diagonals <- lapply(object$S, function(S) {
    # Fitted smooths store these selectors as diagonal matrices. Read them
    # without expanding a saved O(q) representation into O(q^2) storage.
    if (inherits(S, "diagonalMatrix")) {
      d <- as.numeric(diag(S))
      if (!identical(dim(S), c(q, q)) || any(!is.finite(d)) || any(d < 0)) {
        stop("The lvis/pspline2d random-effect representation requires disjoint diagonal penalties.", call. = FALSE)
      }
      return(d)
    }
    S <- as.matrix(S)
    d <- diag(S)
    if (!identical(dim(S), c(q, q)) || any(!is.finite(S)) || any(d < 0) ||
        max(abs(S - diag(d, length(d)))) > 1e-12 * max(1, max(abs(d)))) {
      stop("The lvis/pspline2d random-effect representation requires disjoint diagonal penalties.", call. = FALSE)
    }
    d
  })
  idx <- lapply(diagonals, function(d) which(d > 0))
  penalized <- unlist(idx, use.names = FALSE)
  if (any(!lengths(idx)) || anyDuplicated(penalized)) {
    stop("The lvis/pspline2d random-effect penalties overlap or are empty.", call. = FALSE)
  }
  null <- setdiff(seq_len(q), penalized)
  rand <- trans.A <- vector("list", length(idx))
  nm <- names(object$S)
  if (is.null(nm)) nm <- names(object$pm_basis$groups)
  names(rand) <- names(trans.A) <- nm
  used <- vnames
  new_name <- function(base) {
    k <- base
    i <- 0L
    while (k %in% used) {
      i <- i + 1L
      k <- paste0(base, i)
    }
    used <<- c(used, k)
    k
  }
  for (j in seq_along(idx)) {
    ii <- idx[[j]]
    dd <- sqrt(diagonals[[j]][ii])
    Xr <- sweep(object$X[, ii, drop = FALSE], 2L, dd, "/")
    trans.A[[j]] <- Matrix::sparseMatrix(i = ii, j = seq_along(ii), x = 1/dd, dims = c(q, length(ii)))
    if (as.numeric(type) == 2) {
      rand[[j]] <- Xr
      attr(rand[[j]], "s.label") <- object$label
      # semireg() reads the component names (smooth_col, ...) as tags; gamm4() needs unique term names, as mgcv's own
      # smooth2random() gives (two levels of a factor 'by' would otherwise share them)
      if (!isTRUE(pm_psp_state$semireg)) names(rand)[j] <- new_name("Xr")
    } else {
      # as mgcv's smooth2random() of type 1: an identity pdMat on a term Xr in a one-level group
      term <- new_name("Xr")
      rand[[j]] <- mgcv::pdIdnot(stats::as.formula(paste0("~", term, "-1"), env = .GlobalEnv))
      names(rand)[j] <- new_name("g")
      attr(rand[[j]], "group") <- factor(rep(1, nrow(Xr)))
      attr(rand[[j]], "Xr.name") <- term
      attr(rand[[j]], "Xr") <- Xr
    }
  }
  # mgcv's form too (gamm(), gamm4(), brms): coefficients in the order [blocks, null part] back to the basis's order
  # by trans.U (a permutation) after scaling by trans.D; rind indexes the random coefficients of the blocks, and
  # pen.ind gives the block of each coefficient in that same order (gamm4's penalty, brms' s2rPred()).
  # semireg() reads trans.A (pm_sm_map()), so the dense q x q trans.U is made only outside it.
  pen.ind <- c(rep(seq_along(idx), lengths(idx)), integer(length(null)))
  ord <- c(penalized, null)
  trans.U <- NULL
  if (!isTRUE(pm_psp_state$semireg)) {
    trans.U <- matrix(0, q, q)
    trans.U[cbind(ord, seq_len(q))] <- 1
  }
  trans.D <- c(unlist(lapply(seq_along(idx), function(j) 1/sqrt(diagonals[[j]][idx[[j]]])), use.names = FALSE),
               rep(1, length(null)))
  list(rand = rand, trans.A = trans.A, trans.U = trans.U, trans.D = trans.D, Xf = object$X[, null, drop = FALSE],
       fixed = FALSE, pen.ind = pen.ind, rind = seq_along(penalized), rinc = rep(length(penalized), length(penalized)))
}
