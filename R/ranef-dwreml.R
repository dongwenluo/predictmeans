## Predicted random effects of dwreml fits: the joint covariance of (beta_hat, u_hat - u) for se_ranef() and
## heritability() (pm_ranef_cov(), R/ranef-cov.R).
##  * The equations: pm_dw_omega() holds A, the precision of (one effect per observed plot, random effects, missing
##    plots) given y. With the plot effects = X beta it is the mixed model equations for (beta, u) on R's own X, so beta
##    is pm_coef()'s and nothing is evaluated again. u_hat is checked against the fit's own (coefficients$random).
##  * The levels are read from the fit's G.param (factors, their levels and variance models) and checked against the
##    names dwreml gave its effects.
##  * rr(Site, k):Geno is held as scores of k factors, defined only up to rotation: the effects shown are those they
##    imply per level, Lambda f (as varcomp() shows Lambda Lambda').
##  * Effects of a variance at its bound are 0 with SE 0, as in lmer() (dwreml holds the variance at 1e-6, not 0).

## The parts of a term between ":" outside brackets
pm_dw_pieces <- function(term) {
  ch <- strsplit(term, "")[[1]]
  cut <- which(ch == ":" & cumsum((ch == "(") - (ch == ")")) == 0)
  substring(term, c(1, cut + 1), c(cut - 1, nchar(term)))
}

## Every combination of the pieces' levels, the last one fastest (dwreml's order), as an index matrix
pm_dw_grid <- function(n) {
  if (!length(n)) return(matrix(1L, 1, 0))
  g <- as.matrix(expand.grid(lapply(rev(n), seq_len)))
  unname(g[, rev(seq_along(n)), drop = FALSE])
}

## The factors of one G.param term by the name dwreml gives them: levels, variable, variance per level ('v' at the
## parameters x; 1 without variances) and, for rr(), the loadings (its levels are then those of the variable)
pm_dw_ranef_factors <- function(G, tm, m, x) {
  nm <- names(m$vparameters)
  lapply(G[names(G) != "variance"], function(z) {
    f <- list(model = unname(z$model), levels = z$levels, par = match(names(z$initial)[!is.na(z$initial)], nm))
    f$par <- f$par[!is.na(f$par)]
    V <- f$par[m$vparameters.type[f$par] == "V"]
    out <- list(name = z$facnam, var = names(z$model), model = f$model, levels = z$levels)
    n <- length(z$levels)
    if (f$model == "rr") {
      out$scores <- z$levels
      out$par <- f$par
      out$levels <- pm_dw_vc_levels(tm, f, nm)
      out$load <- matrix(x[f$par], length(out$levels))
      out$v <- rowSums(out$load^2)
    } else if (f$model %in% c("us", "chol", "ante")) {
      out$v <- diag(pm_dw_vc_matrix(f$model, x[f$par], n))
    } else out$v <- if (length(V) == n) x[V] else rep(if (length(V)) sum(x[V]) else 1, n)
    out
  })
}

## The variances of the effects of a term (pm_dw_ranef_factors()) at the parameters x
pm_dw_ranef_var <- function(F, tm, x, s2) {
  Reduce(function(a, b) as.vector(outer(b, a)), lapply(F, `[[`, "v"), 1) * s2 *
    (if (length(tm$var)) sum(x[tm$var]) else 1)
}

## The random effects of the fit: tab (group, level, term, variance), cells (the levels of the data's factors in each
## effect), set (effects of one set are independent with one variance; NA: correlated by the model), ms (mean square of
## each component's covariate, as pm_re_ms()), load, which turns dwreml's own effects (rownames 'own') into these, and
## terms and factors, the terms they were read from (pm_dw_vc_terms(), pm_dw_ranef_factors()).
pm_dw_ranef_terms <- function(m, data) {
  own <- rownames(m$coefficients$random)
  size <- attr(m$coefficients$random, "terms")
  start <- cumsum(c(0, size))
  x <- unname(m$vparameters)
  x[pm_dw_at_bound(m) & m$vparameters.type == "V"] <- 0
  s2 <- pm_dw_s2(m)
  tms <- pm_dw_vc_terms(m)$G
  frame <- as.data.frame(m$mf)
  out <- list()
  factors <- lapply(seq_along(tms), function(k) pm_dw_ranef_factors(m$G.param[[k]], tms[[k]], m, x))
  for (k in seq_along(tms)) {
    tm <- tms[[k]]
    F <- factors[[k]]
    v <- pm_dw_ranef_var(F, tm, x, s2)
    at <- match(tm$parts, names(size))
    if (anyNA(at)) pm_adapter_stop("The random effects of '", tm$term, "' were not found in the dwreml fit.")
    done <- 0
    for (j in seq_along(at)) {
      i <- start[at[j]] + seq_len(size[[at[j]]])
      e <- pm_dw_ranef_part(tm$parts[j], F, own[i], frame)
      n <- length(e$level)
      comp <- if (length(tm$parts) > 1 && length(unique(e$comp)) == 1) rep(tm$labels[j], n) else e$comp
      ms <- if (anyNA(e$cov)) NA else if (length(e$cov)) mean(Reduce(`*`, data[e$cov])^2, na.rm = TRUE) else 1
      out[[length(out) + 1]] <- list(
        tab = data.frame(group = tm$name, level = e$level, term = comp, variance = v[done + seq_len(n)],
                         stringsAsFactors = FALSE),
        cells = e$cells, set = if (is.null(e$set)) rep(NA_character_, n) else paste(comp, e$set),
        load = e$load, col = i,
        ms = stats::setNames(rep(ms, length(unique(comp))), paste(tm$name, unique(comp), sep = ".")))
      done <- done + n
    }
  }
  vars <- unique(unlist(lapply(out, function(e) names(e$cells))))
  cells <- lapply(out, function(e) {
    e$cells[setdiff(vars, names(e$cells))] <- NA_character_
    e$cells[vars]
  })
  L <- Matrix::bdiag(lapply(out, `[[`, "load"))
  list(tab = do.call(rbind, lapply(out, `[[`, "tab")), cells = do.call(rbind, cells),
       set = unlist(lapply(out, `[[`, "set")), own = own,
       load = L[, order(unlist(lapply(out, `[[`, "col"))), drop = FALSE], ms = unlist(lapply(out, `[[`, "ms")),
       terms = tms, factors = factors)
}

## One term of dwreml's effects (names 'own'): level labels, component ("(Intercept)", a covariate, a column of pol()),
## the data's factors in it and the matrix from dwreml's effects to those shown. A term whose names are not those its
## factors give keeps dwreml's names (component "effect"). set: the levels of the pieces whose levels are not
## independent with one variance (us(Site), at()), when the other pieces are.
pm_dw_ranef_part <- function(term, F, own, frame) {
  known <- vapply(F, `[[`, "", "name")
  P <- lapply(pm_dw_pieces(term), function(p) {
    f <- if (p %in% known) F[[match(p, known)]] else {                                   # (terms inside str())
      lev <- levels(frame[[p]])
      own <- vapply(F, function(z) if (length(z$levels) == length(lev)) z$model else "", "")
      own <- own[nzchar(own)]                                             # (its variance model, when only one can be)
      list(name = p, var = p, model = if (length(own) == 1) own else "unknown", levels = lev)
    }
    if (is.null(f$scores)) f$scores <- f$levels
    f$kind <- if (f$model == "at") "at" else if (f$model %in% c("grp", "mbf")) "set" else
      if (startsWith(f$name, "pol(")) "basis" else
        if (is.numeric(frame[[f$var]]) || f$model == "lin") "covariate" else "level"
    f
  })
  kind <- vapply(P, `[[`, "", "kind")
  open <- !kind %in% c("at", "covariate")                                               # (pieces with levels)
  label <- function(j, of, g) if (!open[j]) P[[j]]$name else
    paste0(P[[j]]$name, "_", P[[j]][[of]][g[, sum(open[seq_len(j)])]])
  all_of <- function(of) pm_dw_grid(lengths(lapply(P[open], `[[`, of)))
  join <- function(l) do.call(paste, c(unname(l), sep = ":"))
  g <- all_of("scores")
  if (!identical(rep_len(join(lapply(seq_along(P), label, "scores", g)), nrow(g)), own)) {
    return(list(level = own, comp = rep("effect", length(own)), load = Matrix::Diagonal(length(own)),
                cells = data.frame(row.names = seq_along(own)), cov = character(0)))
  }
  g <- all_of("levels")
  n <- nrow(g)
  lev <- lapply(which(kind %in% c("level", "set")), function(j) P[[j]]$levels[g[, sum(open[seq_len(j)])]])
  names(lev) <- vapply(P[kind %in% c("level", "set")], `[[`, "", "var")
  at <- lapply(P[kind == "at"], function(f) rep(sub("^[^,]*, *(.*)\\)$", "\\1", f$name), n))
  names(at) <- vapply(P[kind == "at"], `[[`, "", "var")
  slope <- lapply(which(kind %in% c("covariate", "basis")), label, "levels", g)
  free <- (kind == "level" & vapply(P, `[[`, "", "model") %in% c("id", "idv"))[kind %in% c("level", "set")]
  sets <- c(lev[!free], at)
  load <- lapply(P[open], function(f) {
    if (is.null(f$load)) Matrix::Diagonal(length(f$levels)) else Matrix::Matrix(f$load)
  })
  list(level = if (length(lev)) join(lev) else rep(term, n),
       comp = rep_len(if (length(slope)) join(slope) else if ("set" %in% kind) "effect" else "(Intercept)", n),
       set = if (any(free)) if (length(sets)) join(sets) else rep("", n),
       load = Reduce(Matrix::kronecker, load, Matrix::Diagonal(1)),
       cells = as.data.frame(c(lev[names(lev) %in% names(frame)], at), row.names = seq_len(n), optional = TRUE),
       cov = if ("basis" %in% kind) NA else vapply(P[kind == "covariate"], `[[`, "", "var"))
}

## The mixed model equations of beta, the random effects and the missing plots: the precision A of pm_dw_omega() with
## the plot effects = X beta. M: their matrix; rhs: their right-hand side for the response y; col: the rows of beta and
## dwreml's effects 'own'.
pm_dw_mme_eq <- function(omega, X, own, y = NULL) {
  A <- omega$A
  i <- seq_len(nrow(X))
  col <- c(seq_len(ncol(X)), ncol(X) + match(own, omega$other))
  if (anyNA(col)) pm_adapter_stop("The random effects of the dwreml fit could not be read from its equations.")
  AX <- A[, i, drop = FALSE] %*% X
  M <- rbind(cbind(Matrix::crossprod(X, AX[i, , drop = FALSE]), Matrix::t(AX[-i, , drop = FALSE])),
             cbind(AX[-i, , drop = FALSE], A[-i, -i, drop = FALSE]))
  if (!is.null(y)) {
    Ay <- A[, i, drop = FALSE] %*% y
    y <- as.matrix(rbind(Matrix::crossprod(X, Ay[i, , drop = FALSE]), Ay[-i, , drop = FALSE]))
  }
  list(M = Matrix::forceSymmetric(M), rhs = y, col = col, size = nrow(M))
}

## Their Cholesky factor 'chol' and, with y, all effects ('all') and those of beta and 'own' ('b')
pm_dw_mme_chol <- function(omega, X, own, y = NULL) {
  e <- pm_dw_mme_eq(omega, X, own, y)
  M <- Matrix::Cholesky(e$M, LDL = FALSE)
  all <- if (!is.null(y)) as.vector(Matrix::solve(M, e$rhs))
  list(chol = M, col = e$col, size = e$size, all = all, b = all[e$col])
}

## V: the joint covariance of beta_hat and u_hat - u for dwreml's effects 'own' (e: pm_dw_mme_chol())
pm_dw_mme_cov <- function(e, s2) {
  E <- Matrix::sparseMatrix(i = e$col, j = seq_along(e$col), x = 1, dims = c(e$size, length(e$col)))
  as.matrix(Matrix::solve(e$chol, E))[e$col, , drop = FALSE] * s2
}
pm_dw_mme <- function(omega, X, own, s2) list(V = pm_dw_mme_cov(pm_dw_mme_chol(omega, X, own), s2))

## The variances of the rows of L (columns: beta, dwreml's effects), diag(L V L'), a block of rows at a time, without V
pm_dw_mme_var <- function(e, L, s2) {
  to <- Matrix::sparseMatrix(i = e$col, j = seq_along(e$col), x = 1, dims = c(e$size, length(e$col)))
  unlist(lapply(pm_dw_columns(nrow(L)), function(r) {
    E <- methods::as(methods::as(Matrix::tcrossprod(to, L[r, , drop = FALSE]), "generalMatrix"), "CsparseMatrix")
    col <- rep(seq_along(r), diff(E@p))
    v <- E@x * as.matrix(Matrix::solve(e$chol, E))[cbind(E@i + 1, col)]        # (E * M^-1 E where E is not 0)
    vapply(split(v, factor(col, seq_along(r))), sum, 0, USE.NAMES = FALSE)
  })) * s2
}

## The derivatives of the mixed model equations of e (pm_dw_blup()) by each free variance parameter, matrix (dM) and
## right-hand side (dr), from two evaluations of the fit each; once per fit
pm_dw_mme_diff <- function(m, e) {
  store <- pm_dw_entry(m)
  if (!is.null(store$dmme)) return(store$dmme)
  free <- pm_dw_free(m)
  W <- is.null(store$W[["observed"]])
  secs <- 2 * length(free) * (2 + W) * e$p$time                  # (the equations take about twice the mean of the runs)
  if (secs > 30) {
    message("SEs that allow for the estimated variance parameters: ", 2 * length(free) * (1 + W), " evaluations of ",
            "the dwreml fit, about ", signif(secs, 1), " s, once per fit (vcov_adjust = FALSE skips them: SEs too ",
            "small).")
  }
  ready <- pm_dw_ready(m, e$base)
  store$dmme <- lapply(free, function(i) {
    d <- pm_dw_diff(ready, i, function(x) {
      q <- pm_dw_mme_eq(pm_dw_omega(x, e$p$row_term, e$p$obs), e$p$X, e$re$own, e$base$y)
      cbind(methods::as(q$M, "generalMatrix"), Matrix::Matrix(q$rhs, sparse = TRUE))
    })
    n <- nrow(d)
    d <- Matrix::drop0(d)
    dM <- d[, seq_len(n), drop = FALSE]
    list(rows = which(Matrix::colSums(dM != 0) > 0), dM = dM, dr = as.vector(d[, n + 1]))
  })
  store$dmme
}

## colSums(E * Y) for sparse E, from its non-zeros only
pm_dw_colsums <- function(E, Y) {
  E <- methods::as(methods::as(E, "generalMatrix"), "CsparseMatrix")
  E@x <- E@x * Y[cbind(E@i + 1L, rep(seq_len(ncol(E)), diff(E@p)))]
  Matrix::colSums(E)
}

## Predictions L (beta, u) of dwreml's effects (e: pm_dw_blup()), L a function of the fit when its weights depend on the
## variance parameters. var: their prediction-error variances, the parameters taken as known (C = M^-1 sigma^2: L C L').
## With adjust, mse = var + 2 g: g is the variance the estimated parameters add to the predictions, D W D' with D their
## derivatives and W the covariance of the parameters (Kackar and Harville 1984), and var, at the estimates, is too
## small by g on average (Prasad and Rao 1990; the first-order Kenward-Roger rule, as for the means). df: Satterthwaite,
## 2 mse^2/Var(mse), its variance that of var, at least 1 (a specific variance near 0). Simulated coverage:
## dev/dwreml-probe/sim-fa.R. A block of rows at a time: with Y = M^-1 L' the derivative of t = L b is
## dL b + Y' (dr - dM b), that of L M^-1 L' is 2 dL Y - Y' dM Y, and dM is 0 but for the rows of one site or term.
pm_dw_mse <- function(m, e, L, adjust = TRUE) {
  weights <- if (is.function(L)) L
  if (!is.null(weights)) L <- weights(m)
  if (!adjust) return(list(var = pmax(pm_dw_mme_var(e$mme, L, e$s2), 0)))
  W <- unclass(pm_dw_varpar_vcov(m))
  free <- pm_dw_free(m)
  D <- pm_dw_mme_diff(m, e)
  moves <- if (!is.null(weights)) lapply(free, function(i) {
    d <- Matrix::drop0(pm_dw_diff(m, i, weights))
    if (length(d@x)) d
  })
  to <- Matrix::sparseMatrix(i = e$mme$col, j = seq_along(e$mme$col), x = 1, dims = c(e$mme$size, length(e$mme$col)))
  db <- vapply(D, function(d) d$dr - as.vector(d$dM %*% e$mme$all), numeric(e$mme$size))
  part <- lapply(pm_dw_columns(nrow(L)), function(r) {
    E <- Matrix::tcrossprod(to, L[r, , drop = FALSE])
    Y <- as.matrix(Matrix::solve(e$mme$chol, E))
    var <- pm_dw_colsums(E, Y)
    dt <- crossprod(Y, db)
    dv <- matrix(0, length(r), length(free))
    for (i in seq_along(free)) {                                        # (a product per parameter)
      k <- D[[i]]$rows
      Yk <- Y[k, , drop = FALSE]
      dv[, i] <- -colSums(Yk * as.matrix(D[[i]]$dM[k, k, drop = FALSE] %*% Yk))
      if (!is.null(moves[[i]])) {
        dE <- Matrix::tcrossprod(to, moves[[i]][r, , drop = FALSE])
        dt[, i] <- dt[, i] + as.vector(Matrix::crossprod(dE, e$mme$all))
        dv[, i] <- dv[, i] + 2 * pm_dw_colsums(dE, Y)
      }
    }
    list(var = var, dt = dt, dv = dv)
  })
  bind <- function(what) do.call(rbind, lapply(part, `[[`, what))
  var <- pmax(unlist(lapply(part, `[[`, "var")), 0) * e$s2
  dt <- bind("dt")
  dv <- bind("dv") * e$s2
  if (pm_dw_has_s2(m)) {                                                  # (sigma^2 multiplies the variances only)
    dt <- cbind(dt, 0)
    dv <- cbind(dv, var/e$s2)
  }
  g <- rowSums((dt %*% W) * dt)
  mse <- var + 2 * g
  v <- rowSums((dv %*% W) * dv)
  list(var = var, mse = mse, df = ifelse(v > 0, pmax(2 * mse^2/v, 1), Inf))
}

## SEs and df of L (beta, u), with the estimated variance parameters allowed for (pm_dw_mse()) or, when that is not
## wanted or not possible ('why'), taken as known
pm_dw_blup_se <- function(m, e, L, adjust) {
  why <- NULL
  if (adjust) {
    r <- tryCatch(pm_dw_mse(m, e, L), error = function(e) e)
    if (!inherits(r, "error")) return(list(se = sqrt(r$mse), df = r$df, adjusted = TRUE))
    why <- conditionMessage(r)
  }
  se <- sqrt(pm_dw_mse(m, e, L, FALSE)$var)
  list(se = se, df = rep(Inf, length(se)), adjusted = FALSE, why = why)
}

pm_dw_unadjusted_advice <- function(why) if (length(why)) {
  pm_advice("blup_se_unadjusted", paste0(
    "The SEs take the variance parameters as known, so they and the limits are too small: their uncertainty could ",
    "not be computed (", sub("\\.$", "", why), ")."), "caution")
}

## se_ranef(vcov_adjust = TRUE): SEs and df of the effects shown in 'rows' (of pm_ranef_cov.dwreml(), whose equations
## are 'e'), plus K beta when given. The loadings of rr() are parameters: the weights then move with the fit.
pm_dw_ranef_se <- function(m, e, rows, K = NULL) {
  p <- ncol(e$p$X)
  if (is.null(K)) K <- Matrix::Matrix(0, length(rows), p, sparse = TRUE)
  zero <- e$re$tab$variance[rows] %in% 0
  L <- function(f) {
    load <- if (identical(f, m)) e$re$load else pm_dw_ranef_terms(f, e$base$data)$load
    cbind(K, load[rows, , drop = FALSE] * !zero)
  }
  rr <- any(vapply(unlist(e$re$factors, FALSE), function(z) identical(z$model, "rr"), NA))
  pm_dw_blup_se(m, e, if (rr) L else L(m), TRUE)
}

## What the equations say of the design and the covariances, relative to sigma^2: in A (pm_dw_omega()) the block of the
## plots (observed and missing) is the precision of the residuals and that between plots and effects is this times Z, so
## what A leaves for the effects when every plot is free is G^-1. residual: the Cholesky factor of the plots' block
## (observed plots first), 'correlated' when it is not diagonal; Z: of the observed plots, for dwreml's effects 'own';
## precision: G^-1. Rounding errors are taken out of Z and G^-1, which are sparse for all but relationship matrices.
pm_dw_split <- function(omega, n, own) {
  A <- omega$A
  plots <- c(seq_len(n), n + which(startsWith(omega$other, "mv_") | omega$other == "mv"))
  g <- n + match(own, omega$other)
  if (anyNA(g)) pm_adapter_stop("The random effects of the dwreml fit could not be read from its equations.")
  R <- Matrix::forceSymmetric(A[plots, plots])
  off <- max(0, abs((R - Matrix::Diagonal(x = Matrix::diag(R)))@x))
  out <- list(plots = length(plots), correlated = off > 1e-8 * max(Matrix::diag(R)))
  out$residual <- R <- Matrix::Cholesky(R, LDL = FALSE)
  if (!length(g)) return(out)
  B <- A[plots, g, drop = FALSE]
  Z <- do.call(cbind, lapply(pm_dw_columns(length(g)), function(k) {
    z <- methods::as(Matrix::solve(R, B[, k, drop = FALSE]), "CsparseMatrix")
    z <- methods::as(z, "generalMatrix")
    top <- vapply(split(abs(z@x), factor(rep(seq_along(k), diff(z@p)), seq_along(k))), max, 0, 0)
    z@x[abs(z@x) < 1e-9 * rep(top, diff(z@p))] <- 0
    Matrix::drop0(z)
  }))
  D <- Matrix::diag(A)[g]
  P <- methods::as(methods::as(A[g, g] - Matrix::crossprod(B, Z), "generalMatrix"), "TsparseMatrix")
  keep <- abs(P@x) > 1e-12 * sqrt(D[P@i + 1] * D[P@j + 1])
  P <- Matrix::sparseMatrix(i = P@i[keep] + 1, j = P@j[keep] + 1, x = P@x[keep], dims = dim(P))
  c(out, list(Z = Z[seq_len(n), , drop = FALSE], precision = Matrix::forceSymmetric((P + Matrix::t(P))/2)))
}
pm_dw_columns <- function(q, size = 500) unname(split(seq_len(q), (seq_len(q) - 1) %/% size))

## tr(M^-1 W) from the Cholesky factor of M, a block of columns at a time (never the whole inverse)
pm_dw_trace <- function(chol, W) {
  sum(vapply(pm_dw_columns(ncol(W)), function(k) {
    sum(Matrix::solve(chol, W[, k, drop = FALSE])[cbind(k, seq_along(k))])
  }, 0))
}

## The effects shown (pm_dw_ranef_terms()) and the equations they come from: 'load' turns dwreml's effects into them,
## those of a variance at its bound into 0. Used by se_ranef() and pm_fa(), 'fun'.
pm_dw_blup <- function(model, fun = "se_ranef()") {
  if (!length(model$coefficients$random)) {
    stop(fun, " needs a model with random effects; this dwreml fit has none.", call. = FALSE)
  }
  base <- pm_dw_base(model)
  p <- pm_dw_parts(model)
  re <- pm_dw_ranef_terms(model, base$data)
  list(base = base, p = p, re = re, load = re$load * !(re$tab$variance %in% 0), s2 = pm_dw_s2(model),
       mme = pm_dw_mme_chol(p$omega, p$X, re$own, base$y))
}

## The fit's own effects must be those of the equations ('u', with SEs 'se'). They can be one step behind its parameters
## (pm_dw_own()); those of a variance at its bound, shown as 0, by more of their SE
pm_dw_check_blup <- function(model, u, se, load) {
  off <- abs(u - model$coefficients$random[, 1]) > 0.05 * se + 1e-6 * max(abs(u))
  if (any(off & Matrix::colSums(load != 0) > 0)) {
    pm_adapter_stop("The random effects of the dwreml fit are not those of its equations: continue the fit with ",
                    "fit <- update(fit).")
  }
}

#' @exportS3Method NULL
pm_ranef_cov.dwreml <- function(model) {
  e <- pm_dw_blup(model)
  base <- e$base
  p <- e$p
  re <- e$re
  k <- seq_len(ncol(p$X))
  q <- nrow(re$tab)
  size <- 8 * (length(k) + max(q, length(re$own)))^2/2^30
  if (size > 4) {
    stop("The covariance of the ", q, " random effects of this fit needs about ", signif(size, 2), " GB of memory.",
         call. = FALSE)
  }
  V <- pm_dw_mme_cov(e$mme, e$s2)
  u <- e$mme$b[-k]
  pm_dw_check_blup(model, u, sqrt(diag(V)[-k]), e$load)
  L <- Matrix::bdiag(Matrix::Diagonal(length(k)), e$load)
  V <- as.matrix(L %*% V %*% Matrix::t(L))
  V12 <- V[k, -k, drop = FALSE]
  list(beta = p$coef[colnames(p$X)], u = as.vector(L[-k, -k] %*% u), V = V,
       cond = diag(V)[-k] - colSums(V12 * solve(V[k, k, drop = FALSE], V12)), tab = re$tab, cells = re$cells,
       data = base$data, X = p$X, fixed = pm_ranef_fixed_factors(base$terms, base$data), family = NULL,
       ms = structure(re$ms, ref = pm_dw_resvar(model)),
       cond_label = "Var(u | y), fixed effects known (as lme4 condVar)", blup = e)
}
