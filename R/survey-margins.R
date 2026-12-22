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
  # each mean: every row set to the mean's values of the variables it fixes; one model matrix at a time
  E <- matrix(0, n, m)
  Kw <- matrix(0, m, p)
  Xa <- if (rep_design) vector("list", m)
  for (a in seq_len(m)) {
    nd <- data
    for (v in intersect(rb$fixed, names(nd))) {
      val <- fctnames[[v]][a]
      nd[[v]] <- if (is.factor(nd[[v]])) factor(rep(as.character(val), n), levels = levels(nd[[v]])) else rep(val, n)
    }
    x <- tryCatch(as.matrix(rb$basis(nd))[, names(b), drop = FALSE], error = function(e) NULL)
    if (is.null(x)) return("the rows set to a mean's levels cannot be built")
    E[, a] <- drop(x %*% b)
    Kw[a, ] <- colSums(w * x) / sum(w)
    if (rep_design) Xa[[a]] <- x
  }
  if (!isTRUE(all.equal(unname(Kw), unname(as.matrix(KK)[, names(b), drop = FALSE]), tolerance = 1e-8))) {
    return("the rows set to each mean's levels do not give its K row")
  }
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
      mu <- colSums(w * Ef) / sum(w)
      H <- sweep(Ef, 2, mu) * (w / sum(w))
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
    sw <- colSums(wr)
    aug <- function(fun, D, rows) {
      mu0 <- colSums(w * matrix(fun(E[, rows, drop = FALSE]), n)) / sum(w)
      # each mean under every replicate at once: (n x p) (p x R), weighted by the replicate's weights
      mur <- vapply(Xa[rows], function(x) colSums(wr * matrix(fun(x %*% Br), n)) / sw, numeric(ncol(wr)))
      mur <- matrix(mur, ncol(wr))                   # R x length(rows)
      th <- rbind(Br, t(mur) - crossprod(D, Br))
      vrep(th, c(b, mu0 - drop(crossprod(D, b))))
    }
  }
  list(aug = aug, kind = if (rep_design) "replicate weights" else "linearization")
}

## Should predictmeans() add the covariate part (svyglm fit, weights = "rows", no permutations or own covariance)?
pm_svy_margins_wanted <- function(model, weights, permlist = NULL, vcov = NULL) {
  inherits(model, "svyglm") && identical(weights, "rows") && is.null(permlist) && is.null(vcov) &&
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

## One printed line for results made from a survey predictmeans() result (contrastmeans(), pm_joint()); NULL if none.
pm_survey_text <- function(sm) {
  if (is.null(sm)) return(NULL)
  if (identical(sm, "covariate mix fixed")) "SEs hold the sample's covariate mix fixed." else
    paste0("SEs include the sampling error of the covariate mix (", sm, ").")
}

## The survey advice of a result (survey_margins_fixed, survey_shares_fixed), to carry to the results made from it.
pm_survey_advice <- function(x) {
  a <- attr(x, "advice")
  if (is.null(a)) return(NULL)
  a[a$id %in% c("survey_margins_fixed", "survey_shares_fixed"), , drop = FALSE]
}
