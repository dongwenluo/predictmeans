## Random-effect terms of a fitted lmer/glmer or glmmTMB model (conditional
## model), in the column order of Z. For each term: the grouping factor, the
## names of its components (e.g. "(Intercept)", "Days"), its number of levels,
## its covariance matrix (from VarCorr()) and its columns in Z. Within a term
## the columns run by level, then component, so component k of a term with nc
## components is every nc-th column.
pm_re_terms <- function(model) {
  if (inherits(model, "glmmTMB")) {
    vc <- VarCorr(model)$cond
    rs <- model$modelInfo$reStruc$condReStruc
    nl <- vapply(rs, function(r) as.numeric(r$blockReps), numeric(1))
    groups <- trimws(sub(".*\\|", "", names(rs)))
  } else {
    vc <- VarCorr(model)
    cnms <- getME(model, "cnms")
    nl <- diff(getME(model, "Gp")) / lengths(cnms)
    groups <- names(cnms)
  }
  start <- 0
  out <- vector("list", length(vc))
  for (j in seq_along(vc)) {
    v <- vc[[j]]
    v <- matrix(as.numeric(v), nrow(v), dimnames = list(rownames(v), colnames(v)))
    q <- nl[j] * nrow(v)
    out[[j]] <- list(group = groups[j], comps = rownames(v), nl = nl[j], vcov = v,
                     cols = start + seq_len(q))
    start <- start + q
  }
  out
}

## Lower-triangular L with L L' = v, for a covariance matrix v that may be
## singular (a zero variance, or a correlation of +-1): a column with no
## variance left is set to zero instead of failing as chol() does.
pm_chol_lower <- function(v) {
  k <- nrow(v)
  L <- matrix(0, k, k)
  tol <- 1e-12 * max(diag(v), 0)
  for (j in seq_len(k)) {
    p <- seq_len(j - 1)
    d <- v[j, j] - sum(L[j, p]^2)
    if (d > tol) {
      L[j, j] <- sqrt(d)
      for (i in seq_len(k - j) + j) {
        L[i, j] <- (v[i, j] - sum(L[i, p] * L[j, p])) / L[j, j]
      }
    }
  }
  L
}

## Relative covariance factor Lambda of the random effects of a glmmTMB fit
## (G = sigma^2 Lambda Lambda', as getME(<merMod>, "Lambda")), built from
## VarCorr(). glmmTMB's own theta can't be used: its correlation parameters
## are on another scale, and glmmTMB >= 1.1.12 no longer stores Lambdat.
pm_tmb_lambda <- function(model, terms = pm_re_terms(model)) {
  s <- sigma(model)
  blocks <- lapply(terms, function(tm) {
    L <- Matrix::Matrix(pm_chol_lower(tm$vcov) / s, sparse = TRUE)
    kronecker(Matrix::Diagonal(tm$nl), L)
  })
  Matrix::bdiag(blocks)
}

## ---- Random terms in formulas ----

## findbars() moved from lme4 to reformulas; use reformulas when installed.
pm_findbars <- function(f) {
  if (requireNamespace("reformulas", quietly = TRUE)) reformulas::findbars(f) else lme4::findbars(f)
}

pm_nobars <- function(f) {
  g <- if (requireNamespace("reformulas", quietly = TRUE)) reformulas::nobars(f) else lme4::nobars(f)
  # a covariance-structure term (ar1(x | g)) that nobars() left: dropped too
  if (inherits(g, "formula")) {
    tt <- stats::terms(g)
    bad <- grepl("|", attr(tt, "term.labels"), fixed = TRUE)
    if (any(bad)) {
      g2 <- stats::formula(stats::drop.terms(tt, which(bad), keep.response = length(g) == 3))
      environment(g2) <- environment(g)
      g <- g2
    }
  }
  g
}

## glmmTMB's covariance-structure terms: ar1(time + 0 | id), ou(), cs(),
## toep(), exp(), ... findbars() returns only the bar inside such a term, so
## a formula rebuilt from findbars() alone turns ar1() into an unstructured
## term. pm_special_terms(): these terms whole, as written;
## pm_plain_bars(): the other bars; pm_random_terms(): all random terms as
## text ("(1 | g)", "ar1(time + 0 | id)"), for rebuilding a formula.
pm_cov_structs <- c("diag", "us", "cs", "ar1", "ou", "exp", "gau", "mat", "toep", "rr", "homdiag", "hetar1",
                    "propto", "equalto")

pm_special_terms <- function(f) {
  out <- list()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    h <- as.character(e[[1]])[1]
    if (h %in% pm_cov_structs && length(e) >= 2 && is.call(e[[2]]) && as.character(e[[2]][[1]])[1] %in% c("|", "||")) {
      out[[length(out) + 1L]] <<- e
      return(invisible())
    }
    # (an empty argument, as in x[, 1], is the empty symbol: skipped, not passed on)
    args <- as.list(e)[-1]
    for (i in seq_along(args)) if (!identical(args[[i]], quote(expr = ))) walk(args[[i]])
  }
  walk(f[[length(f)]])
  out
}

pm_plain_bars <- function(f, specials = pm_special_terms(f)) {
  bars <- pm_findbars(f)
  if (!length(specials) || !length(bars)) return(bars)
  dp <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = " ")
  drop <- c(vapply(specials, function(s) dp(s[[2]]), ""), vapply(specials, dp, ""))
  bars[!vapply(bars, dp, "") %in% drop]
}

pm_random_terms <- function(f) {
  dp <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = " ")
  sp <- pm_special_terms(f)
  c(vapply(pm_plain_bars(f, sp), function(b) paste0("(", dp(b), ")"), ""), vapply(sp, dp, ""))
}
