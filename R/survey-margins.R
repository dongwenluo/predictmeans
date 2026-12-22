## SEs of survey predictive margins (weights = "rows" of a svyglm fit) that include the sampling error of the
## covariate mix (Korn and Graubard 1999; dev/sim-survey-margins.R).
##
## A margin is mu_a = sum_i w_i h(x_i(a)' b) / sum_i w_i over the rows i of the fit, each set to the mean's levels
## (G-computation with the survey weights, = survey::svypredmeans()). Taking the rows as fixed (the SEs of the
## coefficients alone) covered single means 73-83% in the simulation; the full linearization, one influence
## function per row
##     z_ia = w_i (h(x_i(a)' b) - mu_a) / sum(w) + D_a' IF_i(b),
## covered 94-96%. (svypredmeans() adds the two parts without their covariance: 94-97%; differences are near 95%
## with every method.) Replicate-weight designs: the margins recomputed with each replicate's refit.
##
## The variance enters as one extra coefficient per mean with value 0: with K_aug = [K, I], b_aug = (b, 0) and
## V_aug = Cov(b, e), K_aug V_aug K_aug' is the full covariance of the means, so pairs, letters, contrasts and joint
## tests use it without their own code. When the rows cannot be checked against the fit the SEs hold the covariate
## mix fixed, as the settings, the estimand line and the advice survey_margins_fixed say.

## The pieces for a svyglm fit and the means of KK ('rb' = Kmatrix()$rows_basis: the basis of the data rows, the
## variables each mean sets ('fixed') with their values per mean ('values', variable names), and for "cells" the
## term's factors whose own rows each mean averages over ('within')): list(aug(fun, D, rows), kind), where aug() gives
## V_aug for the means 'rows' on the scale 'fun' (h applied to the linear predictor; D: p x m, the derivative of those
## means in b); or a reason (attribute "fix": what to do) when it cannot: the SEs then hold the covariate mix or the
## shares fixed (advice survey_margins_fixed, R/advice.R).
## A mean is mu_a = sum_i w_i M_ia h(x_ia' b) / sum_i w_i M_ia (M_ia = 1, or row i in the mean's level for "cells").
## The rows differ, for each mean, only in the variables it does not set (and, for "cells", in their level), so the
## work is done on the distinct rows c of those ('idx': each data row's c; few for "proportional"/"cells", where every
## covariate is set): T[c, a] = M_ca (h(x_ca' b) - mu_a) / sum w M, and the influence of mean a is
## H_ia = w_i T[idx_i, a]. With fewer distinct rows than means, the design variance is taken of the indicator columns
## Z_ic = w_i [idx_i = c] and carried to the means by T (exact: the variance is a quadratic form in the columns);
## else of H itself. Memory: the distinct rows x means and, on the direct route, a few n x m copies (size checked).
pm_svy_margins <- function(model, KK, rb, data, b, max_size = 2e7) {
  why <- function(reason, fix) structure(reason, fix = fix)
  keep_vars <- "keep every variable of the model in the design (update(design, ...)) and use no data outside it"
  if (is.null(rb$basis)) {
    return(why("cov_reduce = \"average\" or a covariate set by level", "use cov_reduce = mean or weights = \"rows\""))
  }
  des <- model$survey.design
  rep_design <- inherits(des, "svyrep.design")
  X <- stats::model.matrix(model)[, names(b), drop = FALSE]
  n <- nrow(X)
  m <- nrow(KK)
  p <- ncol(X)
  if (nrow(data) != n) return(why("the rows of the data do not match the fit", keep_vars))
  # the data rows must give the fit's own model matrix, row by row
  Xd <- tryCatch(as.matrix(rb$basis(data))[, names(b), drop = FALSE], error = function(e) NULL)
  if (is.null(Xd) || !isTRUE(all.equal(unname(Xd), unname(X), tolerance = 1e-8))) {
    return(why("the data rows do not rebuild the fit's model matrix", keep_vars))
  }
  w <- as.numeric(stats::weights(model, "prior"))
  if (length(w) != n) w <- rep(1, n)
  vals <- rb$values
  # the units each mean averages over: distinct data rows, or for "outer" the cells of the factors averaged over;
  # each mean builds a cells x p basis (Rule 1 review 2026-12-22: 3.1 million cells failed inside the build and fell
  # back with a wrong reason), so their number is checked first
  if (length(rb$outer)) {
    n_cells <- prod(vapply(data[rb$outer], function(x) as.numeric(nlevels(if (is.factor(x)) x else factor(x))), 1))
    if (n_cells * p > max_size) {
      return(why(paste0("too many cells of the factors averaged over (", format(n_cells, big.mark = ","), ")"),
                 "use weights = \"proportional\" (it averages over the rows), or average over fewer factors"))
    }
  }
  un <- if (length(rb$outer)) pm_svy_units_outer(data, w, rb$outer) else pm_svy_units_rows(model, data, w, rb, m)
  du <- un$du
  nc <- nrow(du)
  direct <- un$direct                               # (the route of the design variance: see above)
  if ((if (rep_design) as.numeric(nc) * m * p else if (direct) as.numeric(n) * m else
    as.numeric(n + m) * un$q + as.numeric(nc) * m) > max_size || as.numeric(nc) * p > max_size) {
    return(why("too many rows x means to keep", "ask for fewer means (fewer covariate values in 'at')"))
  }
  G <- matrix(0, nc, m)                             # linear predictors of the units under each mean
  Kw <- matrix(NA_real_, m, p)
  Xa <- if (rep_design) vector("list", m)
  Kr <- as.matrix(KK)[, names(b), drop = FALSE]
  used <- which(rowSums(!is.finite(Kr)) == 0)        # (means that are not estimable or empty: left out)
  for (a in used) {
    if (isTRUE(un$empty[a])) {
      return(why("a mean has no rows to average over", "use weights = \"proportional\""))
    }
    nd <- du
    for (v in intersect(rb$fixed, names(nd))) {
      val <- vals[[v]][a]
      nd[[v]] <- if (is.factor(nd[[v]])) factor(rep(as.character(val), nc), levels = levels(nd[[v]])) else
        rep(val, nc)
    }
    x <- tryCatch(as.matrix(rb$basis(nd))[, names(b), drop = FALSE], error = function(e) NULL)
    if (is.null(x)) return(why("the rows set to a mean's levels cannot be built", keep_vars))
    G[, a] <- drop(x %*% b)
    Kw[a, ] <- colSums(un$wk(a) * x)
    if (rep_design) Xa[[a]] <- x
  }
  if (!isTRUE(all.equal(unname(Kw[used, , drop = FALSE]), unname(Kr[used, , drop = FALSE]), tolerance = 1e-8))) {
    return(why("the rows set to each mean's levels do not give its K row", "use weights = \"rows\""))
  }
  # h of the units under the means 'rows', 0 where a unit is not in a mean (another level, weight 0)
  Hc <- function(fun, rows) {
    Fv <- matrix(fun(G[, rows, drop = FALSE]), nc)
    Fv[un$zero(rows)] <- 0
    Fv
  }
  refit <- "refit with svyglm() on the design as it is"
  if (!rep_design) {
    # IF of b as survey's svy.varcoef(): estimating functions times the unscaled covariance (stored by svyglm)
    cu <- if (!is.null(model$naive.cov)) model$naive.cov else suppressWarnings(stats::summary.glm(model)$cov.unscaled)
    U <- X * stats::resid(model, "working") * model$weights
    IFb <- U %*% cu[names(b), names(b), drop = FALSE]
    pad <- function(M) {                            # rows of the design left out by na.action: 0
      naa <- model$na.action
      if (length(naa) && nrow(M) != nrow(des)) {
        M1 <- matrix(0, nrow(des), ncol(M))
        M1[-naa, ] <- M
        M <- M1
      }
      M
    }
    IFp <- pad(IFb)
    vr <- function(M) unname(survey::svyrecvar(M, des$cluster, des$strata, des$fpc, postStrata = des$postStrata))
    Vb <- vr(IFp)
    if (!isTRUE(all.equal(Vb, unname(as.matrix(stats::vcov(model))[names(b), names(b)]), tolerance = 1e-6))) {
      return(why("the influence functions do not give the fit's covariance", refit))
    }
    # few units: the variance of (IF_b, Z) once (Z: the indicator columns of the units, n x q), carried to every
    # scale by T
    Vz <- if (!direct) vr(cbind(IFp, pad(un$Z(n))))
    aug <- function(fun, D, rows) {
      Fv <- Hc(fun, rows)
      Tm <- un$Tm(Fv, un$mu(Fv, rows), rows)
      # a mean without a finite value on its units (h overflowed): NA, never a silent 0
      bad <- colSums(!is.finite(Tm)) > 0
      Tm[, bad] <- 0
      V <- if (direct) vr(cbind(IFp, pad(w * Tm[un$idx, , drop = FALSE]))) else {
        L <- rbind(cbind(diag(p), matrix(0, p, length(rows))), cbind(matrix(0, nrow(Tm), p), Tm))
        crossprod(L, Vz %*% L)
      }
      V[p + which(bad), ] <- V[, p + which(bad)] <- NA
      V
    }
  } else {
    # replicate weights of the rows of the fit (svyglm() on a replicate design keeps only those)
    wr <- as.matrix(stats::weights(des, "analysis"))
    if (nrow(wr) != n && length(model$na.action)) wr <- wr[-model$na.action, , drop = FALSE]
    if (nrow(wr) != n) return(why("the replicate weights do not match the rows of the fit", keep_vars))
    # each replicate's coefficients: the fit's own (return.replicates = TRUE), else refits as svyglm() does
    Br <- model$replicates
    if (is.null(Br) || !identical(dim(Br), c(ncol(wr), length(stats::coef(model))))) {
      fam <- stats::family(model)
      off <- if (is.null(model$offset)) rep(0, n) else model$offset
      Br <- t(vapply(seq_len(ncol(wr)), function(r) {
        stats::coef(suppressWarnings(stats::glm.fit(X, model$y, weights = wr[, r] / mean(wr[, r]), offset = off,
                                                   family = fam, start = b)))
      }, numeric(p)))
    } else {
      Br <- Br[, match(names(b), names(stats::coef(model))), drop = FALSE]
    }
    Br <- t(matrix(as.numeric(Br), ncol(wr)))       # p x R
    vrep <- function(th, th0) {
      v <- survey::svrVar(t(th), des$scale, des$rscales, mse = des$mse, coef = th0)
      matrix(as.numeric(v), nrow(th))                # (plain matrix: svrVar() adds attributes)
    }
    Vb <- vrep(Br, b)
    if (!isTRUE(all.equal(unname(Vb), unname(as.matrix(stats::vcov(model))[names(b), names(b)]), tolerance = 1e-6))) {
      return(why("the replicate coefficients do not give the fit's covariance", refit))
    }
    wra <- un$wr(wr)                                 # each replicate's weights of the units, by mean
    aug <- function(fun, D, rows) {
      mu0 <- un$mu(Hc(fun, rows), rows)
      # each mean under every replicate at once: (units x p) (p x R)
      mur <- vapply(rows, function(a) {
        if (is.null(Xa[[a]])) return(rep(NA_real_, ncol(wr)))
        sa <- wra(a)
        fa <- fun(Xa[[a]] %*% Br)
        fa[sa == 0] <- 0
        colSums(sa * fa) / colSums(sa)
      }, numeric(ncol(wr)))
      mur <- matrix(mur, ncol(wr))                   # R x length(rows)
      th <- rbind(Br, t(mur) - crossprod(D, Br))
      vrep(th, c(b, mu0 - drop(crossprod(D, b))))
    }
  }
  list(aug = aug, kind = if (rep_design) "replicate weights" else "linearization")
}

## The units of pm_svy_margins() for "rows", "proportional" and "cells": the distinct data rows over the variables
## the means do not set (and, for "cells", the level each row is in). Returns their data ('du'), each data row's unit
## ('idx'), the route ('direct': more units than means), and functions of the units: the weights of mean a ('wk',
## summing to 1), the means of h ('mu'), T ('Tm'), the indicator columns ('Z'), the zeros ('zero'), the replicate
## weights ('wr'); or a reason.
pm_svy_units_rows <- function(model, data, w, rb, m) {
  n <- nrow(data)
  vals <- rb$values
  within <- intersect(rb$within, names(data))
  uv <- c(setdiff(intersect(all.vars(stats::delete.response(stats::terms(model))), names(data)), rb$fixed), within)
  key <- if (length(uv)) do.call(paste, c(lapply(data[uv], function(x) match(x, unique(x))), sep = ".")) else
    rep("", n)
  first <- !duplicated(key)
  idx <- match(key, key[first])
  du <- data[first, , drop = FALSE]
  nc <- nrow(du)
  # Mc: which distinct rows each mean averages over; sw: the weight of each distinct row; sM: of each mean's rows
  Mc <- if (length(within)) {
    gc <- do.call(paste, c(lapply(du[within], as.character), sep = "\r"))
    outer(gc, do.call(paste, c(lapply(vals[within], as.character), sep = "\r")), "==") + 0
  } else matrix(1, nc, m)
  sw <- rowsum(w, idx, reorder = TRUE)[, 1]
  sM <- colSums(sw * Mc)
  list(du = du, idx = idx, direct = nc > m, q = nc, empty = !(sM > 0),
       wk = function(a) sw * Mc[, a] / sM[a],
       mu = function(Fv, rows) colSums(sw * Fv) / sM[rows],
       Tm = function(Fv, mu, rows) sweep(sweep(Fv, 2, mu) * Mc[, rows, drop = FALSE], 2, sM[rows], "/"),
       Z = function(n) {
         Z <- matrix(0, n, nc)
         Z[cbind(seq_len(n), idx)] <- w
         Z
       },
       zero = function(rows) Mc[, rows, drop = FALSE] == 0 | sw == 0,
       wr = function(wr) {
         swr <- rowsum(wr, idx, reorder = TRUE)      # each replicate's weight of each distinct row (nc x R)
         function(a) swr * Mc[, a]
       })
}

## The units of pm_svy_margins() for weights = "outer": the cells c of the factors averaged over ('fac', every
## combination of their levels), weighted W_c = prod_j s_j(c_j) with s_j the survey-weighted shares of factor j's
## levels (as Kmatrix() weights them). A mean is mu_a = sum_c W_c h(x_ca' b); with
## IF(s_jl) = w_i ([l_j(i) = l] - s_jl) / sum w its influence through the shares is
##     (w_i / sum w) sum_j (g_aj(l_j(i)) - mu_a),   g_aj(l) = sum_{c: c_j = l} W_c h(x_ca' b) / s_jl
## (the mean with factor j at level l), so the indicator columns are the factors' levels, Z_i(j, l) = w_i
## [l_j(i) = l] (sum_j L_j of them), and T[(j, l), a] = (g_aj(l) - mu_a) / sum w. Exact, as for the rows.
pm_svy_units_outer <- function(data, w, fac) {
  f <- lapply(data[fac], function(x) if (is.factor(x)) x else factor(x))
  L <- lapply(f, levels)
  sw <- sum(w)
  li <- lapply(f, as.integer)                        # each data row's level of each factor
  # rows x levels indicators (sparse): the weight of each level, also 0 for a level without rows
  ind <- lapply(seq_along(fac), function(j) Matrix::sparseMatrix(i = seq_along(li[[j]]), j = li[[j]], x = 1,
                                                                 dims = c(length(li[[j]]), length(L[[j]]))))
  s <- lapply(ind, function(M) as.numeric(Matrix::crossprod(M, w)) / sw)
  gi <- as.matrix(expand.grid(lapply(L, seq_along), KEEP.OUT.ATTRS = FALSE))   # cells x factors: level indices
  nc <- nrow(gi)
  W <- Reduce(`*`, lapply(seq_along(fac), function(j) s[[j]][gi[, j]]))
  du <- data[rep(1L, nc), , drop = FALSE]
  for (j in seq_along(fac)) {
    lev <- L[[j]][gi[, j]]
    du[[fac[j]]] <- if (is.factor(data[[fac[j]]])) factor(lev, levels = L[[j]]) else
      methods::as(lev, class(data[[fac[j]]])[1])
  }
  off <- cumsum(c(0, lengths(L)))
  list(du = du, direct = FALSE, q = off[length(off)], empty = FALSE,
       wk = function(a) W,
       mu = function(Fv, rows) colSums(W * Fv),
       Tm = function(Fv, mu, rows) {
         do.call(rbind, lapply(seq_along(fac), function(j) {
           g <- rowsum(W * Fv, gi[, j], reorder = TRUE) / s[[j]]
           g[s[[j]] == 0, ] <- rep(mu, each = sum(s[[j]] == 0))   # (a level without rows: no influence)
           sweep(g, 2, mu) / sw
         }))
       },
       Z = function(n) {
         Z <- matrix(0, n, off[length(off)])
         for (j in seq_along(fac)) Z[cbind(seq_len(n), off[j] + li[[j]])] <- w
         Z
       },
       zero = function(rows) matrix(W == 0, nc, length(rows)),
       wr = function(wr) {
         Wr <- Reduce(`*`, lapply(seq_along(fac), function(j) {   # each replicate's shares, cells x R
           v <- as.matrix(Matrix::crossprod(ind[[j]], wr))
           sweep(v, 2, colSums(wr), "/")[gi[, j], , drop = FALSE]
         }))
         function(a) Wr
       })
}

## The weightings whose survey-weighted averaging the SEs can include
pm_svy_schemes <- c("rows", "proportional", "cells", "outer")

## Should predictmeans() add the covariate part (svyglm fit, weights = "rows", no permutations or own covariance)?
pm_svy_margins_wanted <- function(model, weights, permlist = NULL, vcov = NULL) {
  inherits(model, "svyglm") && isTRUE(weights %in% pm_svy_schemes) && is.null(permlist) && is.null(vcov) &&
    isTRUE(getOption("predictmeans.survey_margins", TRUE)) && requireNamespace("survey", quietly = TRUE)
}

## Augment the coefficients of the means KK with one zero per mean on the link scale; returns list(KK, mp, svy)
## (svy: the pieces, for the response scale in R/tidy.R), or list(svy = list(why = )) when the mix stays fixed.
pm_svy_augment <- function(model, KK, ctr, mp) {
  b <- mp$coef
  sv <- pm_svy_margins(model, KK, ctr$rows_basis, ctr$data, b)
  if (is.character(sv)) return(list(svy = list(why = as.character(sv), fix = attr(sv, "fix"))))
  m <- nrow(KK)
  nm <- paste0(".margin", seq_len(m))
  Va <- sv$aug(identity, t(as.matrix(KK)[, names(b), drop = FALSE]), seq_len(m))
  dimnames(Va) <- list(c(names(b), nm), c(names(b), nm))
  KKa <- cbind(as.matrix(KK), diag(m))
  colnames(KKa) <- c(colnames(KK), nm)
  rownames(KKa) <- rownames(KK)
  attributes(KKa)[setdiff(names(attributes(KK)), c("dim", "dimnames"))] <-
    attributes(KK)[setdiff(names(attributes(KK)), c("dim", "dimnames"))]
  mpa <- mp
  mpa$coef <- c(b, stats::setNames(rep(0, m), nm))
  mpa$vcov <- Va
  list(KK = KKa, mp = mpa, svy = list(aug = sv$aug, kind = sv$kind, p0 = length(b), b = b, V = mp$vcov))
}

## covariatemeans() and pm_slopes(): the same augmentation for the rows of their K matrices (points of the curves,
## or the K at at +- h, whose difference is the slope). Returns list(KK, mp, svy, label); label NULL when not a survey
## fit (or a covariance given), "covariate mix fixed" or the kind of variance.
pm_svy_curves <- function(model, weights, vcov, KK, ctr, inf) {
  if (!pm_svy_margins_wanted(model, weights, NULL, vcov)) return(NULL)
  sa <- pm_svy_augment(model, KK, ctr, inf$mp)
  c(sa, list(label = if (is.null(sa$KK)) "covariate mix fixed" else sa$svy$kind))
}

## One printed line for results made from a survey predictmeans() result (contrastmeans(), pm_joint()); NULL if none.
pm_survey_text <- function(sm, weights = "rows") {
  if (is.null(sm)) return(NULL)
  what <- pm_svy_what(weights)
  if (identical(sm, "covariate mix fixed")) paste0("SEs hold ", what, " fixed.") else
    paste0("SEs include the sampling error of ", sub("the sample's ", "the ", what, fixed = TRUE), " (", sm, ").")
}

## What the survey margins average over, in words: the rows' covariate mix, or the shares of the factor cells.
pm_svy_what <- function(weights) {
  if (identical(weights, "rows")) "the sample's covariate mix" else if (identical(weights, "outer"))
    "the survey-weighted shares of the factors' levels" else "the survey-weighted shares of the cells"
}

## The survey advice of a result (survey_margins_fixed, survey_covariates_fixed), to carry to the results made from it.
pm_survey_advice <- function(x) {
  a <- attr(x, "advice")
  if (is.null(a)) return(NULL)
  a[a$id %in% c("survey_margins_fixed", "survey_covariates_fixed"), , drop = FALSE]
}
