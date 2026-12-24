## Containment denominator df for lmer models (SAS PROC MIXED DDFM=CONTAIN).
##
## SAS rule: a random effect contains a fixed effect when it holds all the
## fixed effect's variables (and possibly more). The df of a fixed effect is
## the smallest rank contribution, to [X Z], of the random effects that
## contain it; when none does, the residual df N - rank([X Z]) is used.
## Rank contributions are sequential, as in SAS: the rank that a random
## effect adds to X and the random effects before it. Effects are ordered with
## fewer variables first (Block before Block*Variety, as one writes them in a
## RANDOM statement), then by their order in the formula (lme4 reorders them).
##
## Random effects follow SAS: in (1 + x | g) the intercept part is the effect
## g and the slope part is x*g, so (1 | Block/Variety) gives Block and
## Block*Variety.

## Random effects of an lmer model: list of (vars, Z column index).
pm_random_effects <- function(model) {
  bars <- pm_findbars(stats::formula(model))
  cnms <- lme4::getME(model, "cnms")
  Gp <- lme4::getME(model, "Gp")
  out <- list()
  # lme4 reorders the terms (most levels first): match each to its term in
  # the formula by the grouping variables, to get the slope variables and
  # the formula position
  bar_g <- lapply(bars, function(b) all.vars(b[[3]]))
  used <- logical(length(bars))
  for (i in seq_along(cnms)) {
    gvars <- unlist(strsplit(names(cnms)[i], ":", fixed = TRUE))
    hit <- which(!used & vapply(bar_g, function(g) setequal(g, gvars), logical(1)))[1]
    if (!is.na(hit)) used[hit] <- TRUE
    lhs_vars <- if (!is.na(hit)) all.vars(bars[[hit]][[2]]) else character(0)
    pos <- if (is.na(hit)) i else hit
    nc <- length(cnms[[i]])
    cols <- (Gp[i] + 1):Gp[i + 1]
    comp <- (seq_along(cols) - 1) %% nc + 1
    is_int <- cnms[[i]][comp] == "(Intercept)"
    if (any(is_int)) {
      out[[length(out) + 1]] <- list(name = names(cnms)[i], vars = gvars, cols = cols[is_int], pos = pos)
    }
    if (any(!is_int)) {
      out[[length(out) + 1]] <- list(name = paste(c(lhs_vars, names(cnms)[i]), collapse = ":"),
                                     vars = union(lhs_vars, gvars), cols = cols[!is_int], pos = pos)
    }
  }
  out
}

## Containment df of every fixed term (named, "(Intercept)" included), with
## attribute "residual" (N - rank([X Z])). lmer fits; sommer fits in R/adapter-sommer.R (the same rule from their
## fixed formula and random terms, pm_containment_core()).
pm_containment_df <- function(model) UseMethod("pm_containment_df")
#' @exportS3Method NULL
pm_containment_df.default <- function(model) {
  stopifnot(inherits(model, "merMod"))
  X0 <- lme4::getME(model, "X")
  Z <- methods::as(lme4::getME(model, "Z"), "CsparseMatrix")
  pm_containment_core(Matrix::Matrix(X0, sparse = TRUE), Z, pm_random_effects(model), stats::terms(model),
                      assign = attr(X0, "assign"))
}

## The rule itself: X (n x p) and Z (n x q) sparse, 're' the random effects (list of vars, cols of Z, pos: their
## order in the formula), 'tt' the terms of the fixed part, 'assign' the term of each column of X (0: intercept).
## A random effect contains a fixed term when it has the term's variables (SAS's syntactic rule) or, in the data,
## when the term's columns lie in the span of the effect's Z (2026-12-22, Rule 1 review: plots labelled 1..12
## rather than within treatment gave the treatment the residual df, 44 against Kenward-Roger's 8, with no warning;
## coding the plot as trt:rep gave 8, as the span rule now does for either coding).
pm_containment_core <- function(X, Z, re, tt, assign = attr(X, "assign")) {
  # rank(M) = rank(M'M): a (p+q) x (p+q) problem instead of n x (p+q)
  # (in the scale of the columns; a year and its square, not centred: the orthonormal basis of X, R/kr.R)
  rk <- function(M) {
    C <- as.matrix(Matrix::crossprod(M))
    s <- sqrt(diag(C))
    s[s == 0] <- 1
    qr(C / outer(s, s), tol = 1e-10)$rank
  }
  X0 <- X
  basis <- pm_x_basis(X)
  if (!is.null(basis)) X <- basis$Q
  r_full <- rk(cbind(X, Z))
  res_df <- nrow(X) - r_full
  re <- re[order(vapply(re, function(e) length(e$vars), integer(1)),
                 vapply(re, function(e) e$pos, numeric(1)))]
  contrib <- numeric(length(re))
  r_prev <- rk(X)
  M <- X
  for (k in seq_along(re)) {
    M <- cbind(M, Z[, re[[k]]$cols, drop = FALSE])
    r_now <- rk(M)
    contrib[k] <- r_now - r_prev
    r_prev <- r_now
  }
  re_vars <- lapply(re, `[[`, "vars")

  labs <- attr(tt, "term.labels")
  fac <- attr(tt, "factors")
  term_vars <- lapply(labs, function(l) rownames(fac)[fac[, l] > 0])
  # variable names as they appear in the random effects (e.g. factor(x) -> x)
  term_vars <- lapply(term_vars, function(v) unique(unlist(lapply(v, function(s) {
    av <- all.vars(str2lang(s)); if (length(av)) av else s
  }))))
  if (attr(tt, "intercept") == 1) {
    labs <- c("(Intercept)", labs)
    term_vars <- c(list(character(0)), term_vars)
  }
  # columns of each term (by 'assign'), for the span rule; without 'assign' only the names decide
  cols_of <- if (length(assign) == ncol(X)) {
    lapply(seq_along(labs), function(j) which(assign == (j - (attr(tt, "intercept") == 1))))
  }
  rk_Z <- lapply(re, function(e) NULL)
  spans <- function(k, j) {
    if (is.null(cols_of) || !length(cols_of[[j]]) || !length(re[[k]]$cols)) return(FALSE)
    Zk <- Z[, re[[k]]$cols, drop = FALSE]
    if (is.null(rk_Z[[k]])) rk_Z[[k]] <<- rk(Zk)
    rk(cbind(Zk, X0[, cols_of[[j]], drop = FALSE])) == rk_Z[[k]]
  }
  df <- vapply(seq_along(term_vars), function(j) {
    v <- term_vars[[j]]
    ok <- vapply(seq_along(re_vars), function(k) all(v %in% re_vars[[k]]) || spans(k, j), logical(1))
    if (any(ok)) min(contrib[ok]) else res_df
  }, numeric(1))
  names(df) <- labs
  attr(df, "residual") <- res_df
  df
}
