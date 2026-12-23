#' Families of Contrasts among Means
#'
#' @description
#' Build a standard family of contrasts among the means of a model term, as a matrix for the \code{ctrmatrix} argument
#' of \code{\link{contrastmeans}}. The families are those of \pkg{emmeans}, with the same coefficients and names:
#' \describe{
#' \item{\code{"pairwise"}, \code{"revpairwise"}}{all pairs, earlier minus later level (or later minus earlier);}
#' \item{\code{"trt.vs.ctrl"}}{each level minus the reference level \code{ref} (Dunnett's comparisons; use
#'   \code{adj = "mvt"} in \code{contrastmeans} for the exact Dunnett adjustment);}
#' \item{\code{"consec"}}{each level minus the one before;}
#' \item{\code{"poly"}}{orthogonal polynomials (linear, quadratic, ...) with integer coefficients, for equally spaced
#'   levels;}
#' \item{\code{"eff"}}{each level minus the average of all levels;}
#' \item{\code{"del.eff"}}{each level minus the average of the other levels.}
#' }
#' With \code{by}, the family is built within each level (or combination of levels) of the \code{by} factor(s), as
#' \code{atvar} does for pairwise comparisons, and \code{contrastmeans} adjusts the p-values and simultaneous limits
#' within each level (one family per level, as emmeans' \code{by}): the matrix keeps each row's level in
#' \code{attr(, "family")}. To adjust all rows as one family, remove it (\code{attr(cf, "family") <- NULL}); a matrix
#' made by \code{rbind()} or by hand is one family.
#'
#' Interaction contrasts (\code{interaction}, one family per factor of the term, in the term's order): each contrast
#' is the product of one contrast of each factor, a comparison of comparisons such as "does the linear trend in
#' nitrogen differ between two varieties?" (\code{interaction = c("poly", "pairwise")}), as emmeans'
#' \code{contrast(interaction = )}. They need the mean of every combination; with \code{by}, the factors not in
#' \code{by}.
#' @usage
#' contrast_family(.x, family = c("pairwise", "revpairwise", "trt.vs.ctrl", "consec", "poly",
#'                 "eff", "del.eff"), ref = 1, by = NULL, max_degree = NULL,
#'                 interaction = NULL, ...)
#' @param .x A \code{\link{Kmatrix}} or \code{\link{predictmeans}} result for the model term, or a character vector of
#'   the level names (then \code{by} can't be used).
#' @param family The family of contrasts (see Description).
#' @param ref For \code{"trt.vs.ctrl"}: the reference level, by position or name (within each \code{by} group), the
#'   default is the first level.
#' @param by Optional name(s) of factor(s) of the term: build the family within each of their levels. For a result
#'   with class probabilities (\code{multinom}, non-parallel fits) the default is within each class.
#' @param max_degree For \code{"poly"}: the highest degree, the default is the number of levels - 1 (at most 6).
#' @param interaction Optional: one family name per factor of the term (those not in \code{by}), for interaction
#'   contrasts; \code{family} is then not used. Rows are named by their parts joined with " by ", e.g.
#'   \code{"linear by Golden Rain - Marvellous"}.
#' @param \dots Not used: \code{max.degree} (before 2.0) stops with its 2.0 spelling.
#' @return
#' A matrix with one row per contrast (named as in \pkg{emmeans}, e.g. \code{"0.2 - 0"}, \code{"linear"}; with
#' \code{by} the group comes first, e.g. \code{"Victory: 0.2 - 0"}) and one column per level of the term. Levels whose
#' means can't be estimated are left out of the families.
#' @seealso \code{\link{contrastmeans}}, \code{\link{specify_contrast}}, \code{\link{pm_joint}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#'   library(predictmeans)
#'   Oats$nitro <- factor(Oats$nitro)
#'   fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#'   # Dunnett: each nitrogen level against no nitrogen, exact adjustment
#'   K <- Kmatrix(fm, "nitro")
#'   if (requireNamespace("mvtnorm", quietly = TRUE)) {
#'     contrastmeans(fm, "nitro", ctrmatrix = contrast_family(K, "trt.vs.ctrl"),
#'                   adj = "mvt")
#'   }
#'   # linear and quadratic trends in nitrogen within each variety
#'   K2 <- Kmatrix(fm, "nitro:Variety")
#'   cf <- contrast_family(K2, "poly", by = "Variety", max_degree = 2)
#'   contrastmeans(fm, "nitro:Variety", ctrmatrix = cf)
#'   # do the linear and quadratic trends differ between the varieties?
#'   ci <- contrast_family(K2, interaction = c("poly", "pairwise"), max_degree = 2)
#'   contrastmeans(fm, "nitro:Variety", ctrmatrix = ci)
#' @name contrast_family
NULL

#' @export
contrast_family <- function(.x, family = c("pairwise", "revpairwise", "trt.vs.ctrl", "consec", "poly", "eff", "del.eff"),
                            ref = 1, by = NULL, max_degree = NULL, interaction = NULL, ...) {
  pm_defunct("contrast_family", match.call(), strict = TRUE, formals_of = formals(sys.function()))
  family <- match.arg(family)
  x <- .x
  if (is.list(x) && !is.null(x$K)) {                 # Kmatrix() result
    levs <- rownames(x$K)
    # (the factors that vary: a covariate held at one value is not part of the term, its value not of the names)
    fac <- x$fctnames
    fac <- fac[!vapply(fac, function(v) is.numeric(v) && length(unique(v)) == 1, logical(1))]
    estimable <- attr(x$K, "estimable")
    if (is.null(estimable)) estimable <- rep(TRUE, length(levs))
    estimable <- estimable & !apply(x$K, 1, function(r) any(is.na(r)))
  } else if (inherits(x, "predictmeans")) {
    fac <- pm_result_factors(x)
    levs <- do.call(paste, c(lapply(fac, as.character), sep = ":"))
    # class probabilities: within each class (those of two classes compare different things), as the result's pairs
    if (is.null(by)) by <- attr(fac, "class_var")
    estimable <- x$means$estimable
  } else if (is.character(x)) {
    levs <- x
    fac <- NULL
    estimable <- rep(TRUE, length(levs))
  } else {
    stop("'.x' must be a Kmatrix() or predictmeans() result, or a character vector of level names.")
  }
  if (anyDuplicated(levs)) stop("The level names are not unique.")

  if (!is.null(interaction)) {
    if (is.null(fac)) stop("'interaction' needs a Kmatrix() or predictmeans() result.", call. = FALSE)
    if (any(!estimable)) {
      stop("Interaction contrasts need the mean of every combination; not estimable: ",
           paste(levs[!estimable], collapse = ", "), ".", call. = FALSE)
    }
  }
  if (is.null(by)) {
    groups <- list(seq_along(levs))
    within <- levs
    gname <- ""
    rest <- names(fac)
  } else {
    if (is.null(fac)) stop("'by' needs a Kmatrix() or predictmeans() result.")
    if (!all(by %in% names(fac))) {
      stop("'by' must name factor(s) of the term: ", paste(sQuote(names(fac)), collapse = ", "))
    }
    rest <- setdiff(names(fac), by)
    if (length(rest) == 0) stop("'by' can't hold all the factors of the term.")
    gkey <- do.call(paste, c(lapply(fac[by], as.character), sep = ":"))
    within <- do.call(paste, c(lapply(fac[rest], as.character), sep = ":"))
    gname <- unique(gkey)
    groups <- lapply(gname, function(g) which(gkey == g))
  }
  if (any(!estimable)) {
    message("Left out of the contrasts (means not estimable): ", paste(levs[!estimable], collapse = ", "))
  }

  rows <- list()
  for (k in seq_along(groups)) {
    idx <- groups[[k]]
    idx <- idx[estimable[idx]]
    if (length(idx) < 2) next
    C <- if (is.null(interaction)) pm_family_coefs(family, within[idx], ref, max_degree) else    # levels x contrasts
      pm_interaction_coefs(interaction, fac[idx, rest, drop = FALSE], ref, max_degree)
    M <- matrix(0, ncol(C), length(levs), dimnames = list(colnames(C), levs))
    M[, idx] <- t(C)
    if (!is.null(by)) rownames(M) <- paste(gname[k], rownames(M), sep = ": ")
    rows[[k]] <- M
  }
  keep <- !vapply(rows, is.null, logical(1))
  fam <- gname[seq_along(rows)][keep]
  rows <- rows[keep]
  if (length(rows) == 0) {
    stop(if (is.character(x) && length(x) == 1 && x %in% eval(formals(sys.function())$family)) paste0(
      "\"", x, "\" is a family, not the means: contrast_family(K, \"", x, "\") with K a Kmatrix() or predictmeans() ",
      "result, or contrastmeans(model, modelterm, ctrmatrix = \"", x, "\").") else
      "There are no contrasts: each group needs at least two estimable means.", call. = FALSE)
  }
  out <- do.call(rbind, rows)
  # with 'by': each row's group, so contrastmeans() adjusts within each group (one family per group, as atvar)
  if (!is.null(by)) {
    attr(out, "family") <- rep(fam, vapply(rows, nrow, 1L))      # (not read back from the row names: levels may hold ": ")
    attr(out, "family_by") <- by
  }
  out
}

## Interaction contrasts (levels x contrasts) of the rows of 'f' (one column per factor, the rows: the means): for
## each factor its family's coefficients over its levels, then the row-wise products of one contrast of each factor
## (the Kronecker product on the grid, as emmeans' contrast(interaction = )); vectorised over the means.
pm_interaction_coefs <- function(families, f, ref = 1, max_degree = NULL) {
  if (length(families) != ncol(f)) {
    stop("'interaction' needs one family per factor of the term (", paste(sQuote(names(f)), collapse = ", "), ").",
         call. = FALSE)
  }
  fams <- c("pairwise", "revpairwise", "trt.vs.ctrl", "consec", "poly", "eff", "del.eff")
  families <- vapply(families, function(x) match.arg(x, fams), "")
  M <- matrix(1, nrow(f), 1, dimnames = list(NULL, ""))
  for (k in seq_along(families)) {
    v <- as.character(f[[k]])
    lk <- unique(v)
    if (length(lk) < 2) stop("Factor ", sQuote(names(f)[k]), " has one level here: no contrasts.", call. = FALSE)
    if (nrow(f) != length(lk) * (if (ncol(f) > 1) nrow(unique(f[-k])) else 1)) {   # (no column: 0 rows in R 4.4)
      stop("Interaction contrasts need the mean of every combination of ", paste(sQuote(names(f)), collapse = ", "),
           ".", call. = FALSE)
    }
    Ck <- pm_family_coefs(families[k], lk, ref, max_degree)
    Mk <- Ck[match(v, lk), , drop = FALSE]
    i <- rep(seq_len(ncol(M)), each = ncol(Mk))
    j <- rep(seq_len(ncol(Mk)), times = ncol(M))
    nm <- if (k == 1) colnames(Mk)[j] else paste(colnames(M)[i], colnames(Mk)[j], sep = " by ")
    M <- M[, i, drop = FALSE] * Mk[, j, drop = FALSE]
    colnames(M) <- nm
  }
  M
}

## Coefficients of one family for levels 'levs' (levels x contrasts), as
## emmeans' *.emmc functions.
pm_family_coefs <- function(family, levs, ref = 1, max_degree = NULL) {
  k <- length(levs)
  pair <- function(i, j) { v <- numeric(k); v[i] <- 1; v[j] <- -1; v }
  if (family %in% c("pairwise", "revpairwise")) {
    ij <- which(upper.tri(diag(k)), arr.ind = TRUE)
    ij <- ij[order(ij[, 1], ij[, 2]), , drop = FALSE]
    if (family == "revpairwise") ij <- ij[order(ij[, 2], ij[, 1]), c(2, 1), drop = FALSE]
    C <- vapply(seq_len(nrow(ij)), function(r) pair(ij[r, 1], ij[r, 2]), numeric(k))
    nm <- paste(levs[ij[, 1]], levs[ij[, 2]], sep = " - ")
  } else if (family == "trt.vs.ctrl") {
    r <- if (is.character(ref)) match(ref, levs) else as.integer(ref)
    if (length(r) != 1 || is.na(r) || r < 1 || r > k) {
      stop("'ref' must be one of the levels (by name or position): ", paste(levs, collapse = ", "))
    }
    others <- setdiff(seq_len(k), r)
    C <- vapply(others, function(i) pair(i, r), numeric(k))
    nm <- paste(levs[others], levs[r], sep = " - ")
  } else if (family == "consec") {
    C <- vapply(2:k, function(i) pair(i, i - 1), numeric(k))
    nm <- paste(levs[2:k], levs[1:(k - 1)], sep = " - ")
  } else if (family == "poly") {
    deg <- if (is.null(max_degree)) min(6, k - 1) else min(max_degree, k - 1)
    P <- stats::poly(seq_len(k), deg)
    C <- apply(P, 2, function(con) {     # integer coefficients, as emmeans
      con <- con/min(con[con > 0.01])
      z <- max(abs(con - round(con)))
      while (z > 0.05) {
        con <- con/z
        z <- max(abs(con - round(con)))
      }
      round(con)
    })
    nm <- c("linear", "quadratic", "cubic", "quartic", paste("degree", 5:20))[seq_len(deg)]
  } else {
    w <- if (family == "eff") 1/k else 1/(k - 1)
    C <- -w + diag(if (family == "eff") 1 else 1 + w, k)
    nm <- paste(levs, "effect")
  }
  C <- matrix(C, nrow = k)
  dimnames(C) <- list(levs, nm)
  C
}

## The factors of the means of a predictmeans() result, in the order of their names (names(coef(x))): those of the
## term and, for class probabilities, the factor of the classes (attribute 'class_var').
pm_result_factors <- function(x) {
  vars <- strsplit(x$settings$modelterm, ":", fixed = TRUE)[[1]]
  cls <- setdiff(x$settings$atvar, vars)
  structure(x$means[c(vars, cls)], class_var = if (length(cls)) cls)
}
