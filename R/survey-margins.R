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

## The pieces for a svyglm fit and the means of KK (the data rows set to each mean's row of fctnames, 'rb' =
## Kmatrix()$rows_basis): list(aug(fun, D, rows), kind) where aug() gives V_aug for the means 'rows' on the scale
## 'fun' (h applied to the linear predictor; D: p x m, the derivative of those means in b), or a character string
## saying why not (the SEs then hold the covariate mix fixed; advice survey_margins_fixed, R/advice.R).
## Cost: the linearization keeps the n x m linear predictors and the K rows; replicate designs also each mean's rows
## (n x p x m, size checked) to evaluate it under every replicate's coefficients in one product.
pm_svy_margins <- function(model, KK, rb, fctnames, data, b, max_size = 5e7) {
  if (is.null(rb$basis)) return("no basis of the data rows")
  des <- model$survey.design
  rep_design <- inherits(des, "svyrep.design")
  X <- stats::model.matrix(model)[, names(b), drop = FALSE]
  n <- nrow(X)
  m <- nrow(KK)
  p <- ncol(X)
  if (nrow(data) != n) return("the rows of the data do not match the fit")
  if (as.numeric(n) * m * (if (rep_design) p else 1) > max_size) return("too many rows x means to keep")
  # the data rows must give the fit's own model matrix, row by row
  Xd <- tryCatch(as.matrix(rb$basis(data))[, names(b), drop = FALSE], error = function(e) NULL)
  if (is.null(Xd) || !isTRUE(all.equal(unname(Xd), unname(X), tolerance = 1e-8))) {
    return("the data rows do not rebuild the fit's model matrix")
  }
  w <- as.numeric(stats::weights(model, "prior"))
  if (length(w) != n) w <- rep(1, n)
  # each mean: every row set to the mean's values of the variables it fixes; one model matrix at a time. M: the rows
  # each mean averages over (all; "cells": those of its own level), so a mean is sum_i w_i M_ia h(x_ia' b) / sum w M
  E <- matrix(0, n, m)
  M <- matrix(1, n, m)
  Kw <- matrix(NA_real_, m, p)
  Xa <- if (rep_design) vector("list", m)
  Kr <- as.matrix(KK)[, names(b), drop = FALSE]
  used <- rowSums(!is.finite(Kr)) == 0                # (means that are not estimable or empty: left out)
  for (a in which(used)) {
    nd <- data
    for (v in intersect(rb$fixed, names(nd))) {
      val <- fctnames[[v]][a]
      nd[[v]] <- if (is.factor(nd[[v]])) factor(rep(as.character(val), n), levels = levels(nd[[v]])) else rep(val, n)
    }
    for (v in intersect(rb$within, names(data))) M[, a] <- M[, a] * (as.character(data[[v]]) == as.character(fctnames[[v]][a]))
    if (!any(M[, a] > 0)) return("a mean has no rows to average over")
    x <- tryCatch(as.matrix(rb$basis(nd))[, names(b), drop = FALSE], error = function(e) NULL)
    if (is.null(x)) return("the rows set to a mean's levels cannot be built")
    E[, a] <- drop(x %*% b)
    Kw[a, ] <- colSums(w * M[, a] * x) / sum(w * M[, a])
    if (rep_design) Xa[[a]] <- x
  }
  M[, !used] <- 0
  if (!isTRUE(all.equal(unname(Kw[used, , drop = FALSE]), unname(Kr[used, , drop = FALSE]), tolerance = 1e-8))) {
    return("the rows set to each mean's levels do not give its K row")
  }
  wM <- w * M
  sM <- colSums(wM)
  sM[sM == 0] <- 1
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
    vr <- function(M) survey::svyrecvar(M, des$cluster, des$strata, des$fpc, postStrata = des$postStrata)
    Vb <- vr(IFp)
    if (!isTRUE(all.equal(unname(Vb), unname(as.matrix(stats::vcov(model))[names(b), names(b)]), tolerance = 1e-6))) {
      return("the influence functions do not give the fit's covariance")
    }
    aug <- function(fun, D, rows) {
      Ef <- matrix(fun(E[, rows, drop = FALSE]), n)
      wr_ <- wM[, rows, drop = FALSE]
      mu <- colSums(wr_ * Ef) / sM[rows]
      H <- sweep(sweep(Ef, 2, mu) * wr_, 2, sM[rows], "/")
      H[!is.finite(H)] <- 0
      unname(vr(cbind(IFp, pad(H))))
    }
  } else {
    # replicate weights of the rows of the fit (svyglm() on a replicate design keeps only those)
    wr <- as.matrix(stats::weights(des, "analysis"))
    if (nrow(wr) != n && length(model$na.action)) wr <- wr[-model$na.action, , drop = FALSE]
    if (nrow(wr) != n) return("the replicate weights do not match the rows of the fit")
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
      return("the replicate coefficients do not give the fit's covariance")
    }
    aug <- function(fun, D, rows) {
      mu0 <- colSums(wM[, rows, drop = FALSE] * matrix(fun(E[, rows, drop = FALSE]), n)) / sM[rows]
      # each mean under every replicate at once: (n x p) (p x R), weighted by the replicate's weights on its rows
      mur <- vapply(rows, function(a) {
        if (is.null(Xa[[a]])) return(rep(NA_real_, ncol(wr)))
        wa <- wr * M[, a]
        colSums(wa * matrix(fun(Xa[[a]] %*% Br), n)) / colSums(wa)
      }, numeric(ncol(wr)))
      mur <- matrix(mur, ncol(wr))                   # R x length(rows)
      th <- rbind(Br, t(mur) - crossprod(D, Br))
      vrep(th, c(b, mu0 - drop(crossprod(D, b))))
    }
  }
  list(aug = aug, kind = if (rep_design) "replicate weights" else "linearization")
}

## The weightings whose survey-weighted averaging the SEs can include ("outer": a product of shares, not yet)
pm_svy_schemes <- c("rows", "proportional", "cells")

## Should predictmeans() add the covariate part (svyglm fit, weights = "rows", no permutations or own covariance)?
pm_svy_margins_wanted <- function(model, weights, permlist = NULL, vcov = NULL) {
  inherits(model, "svyglm") && isTRUE(weights %in% pm_svy_schemes) && is.null(permlist) && is.null(vcov) &&
    isTRUE(getOption("predictmeans.survey_margins", TRUE)) && requireNamespace("survey", quietly = TRUE)
}

## Augment the coefficients of the means KK with one zero per mean on the link scale; returns list(KK, mp, svy)
## (svy: the pieces, for the response scale in R/tidy.R), or list(svy = list(why = )) when the mix stays fixed.
pm_svy_augment <- function(model, KK, ctr, mp) {
  b <- mp$coef
  sv <- pm_svy_margins(model, KK, ctr$rows_basis, ctr$fctnames, ctr$data, b)
  if (is.character(sv)) return(list(svy = list(why = sv)))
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
  if (identical(weights, "rows")) "the sample's covariate mix" else "the survey-weighted shares of the cells"
}

## The survey advice of a result (survey_margins_fixed, survey_shares_fixed), to carry to the results made from it.
pm_survey_advice <- function(x) {
  a <- attr(x, "advice")
  if (is.null(a)) return(NULL)
  a[a$id %in% c("survey_margins_fixed", "survey_shares_fixed"), , drop = FALSE]
}
