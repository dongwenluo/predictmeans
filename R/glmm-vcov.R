## The covariance of the fixed effects of GLMM fits whose own numerical Hessian cannot be trusted.
##
## glmer() takes second derivatives of the deviance with one step (1e-4) for every parameter. For a covariate far from 0
## (a year such as 2021) or in small or large units the columns of X are nearly collinear, or the step does not fit the
## size of the coefficient, and vcov() is wrong without a word: SEs of slopes 1.5% off with x about 100, half with x
## about 300, a tenth of the right one with raw years (2026-12-30; dev/sim-raw-years/). Here the same derivatives are
## taken along orthonormal columns, each with a step of its own size. Ordinary fits keep lme4's numbers.

## The orthonormal columns of X, as Rinv (b = Rinv g, X b = Q g), when a numerical Hessian in the coefficients of X with
## one step for all is not accurate (error above about 1e-3); else NULL.
pm_x_hard <- function(X, pivot = 0.05, size = c(0.1, 50)) {
  rms <- sqrt(colMeans(X^2))
  if (any(!is.finite(rms) | rms == 0)) return(NULL)
  q <- qr(sweep(X, 2, rms, "/"), tol = 1e-11)
  r <- abs(diag(qr.R(q)))
  if (q$rank < ncol(X)) return(NULL)
  # (the size of a column where it is not 0: a rare level of a factor is not a small unit)
  s <- rms / sqrt(colMeans(X != 0))
  if (min(r) > pivot * max(r) && min(s) > size[1] && max(s) < size[2]) return(NULL)
  backsolve(qr.R(q), diag(ncol(X)))[order(q$pivot), , drop = FALSE] / rms
}

## list(vcov (of the fixed effects), theta (of the variance parameters)) from the Hessian of the deviance in (theta, beta),
## or NULL when lme4's own is good enough or not used by vcov().
pm_glmer_info <- function(model) {
  H <- model@optinfo$derivs$Hessian
  b <- lme4::fixef(model)
  if (!inherits(model, "glmerMod") || is.null(H)) return(NULL)
  X <- as.matrix(lme4::getME(model, "X"))
  Rinv <- pm_x_hard(X)
  if (is.null(Rinv)) return(NULL)
  vp <- pm_mer_varpar(model)
  k <- length(vp$varpar)
  if (nrow(H) != k + length(b)) return(NULL)
  key <- list(b, vp$varpar, H)
  if (identical(pm_glmer_cache$key, key)) return(pm_glmer_cache$value)
  f <- pm_glmm_devfun(model)
  # the SEs along the columns, given theta (the size of the steps)
  Rq <- solve(Rinv)
  se <- sqrt(rowSums((Rq %*% as.matrix(stats::sigma(model)^2 * model@pp$unsc())) * Rq))
  v <- list(varpar = c(vp$varpar, se), size = c(vp$size, se), shift = c(vp$shift, 0 * se),
            known = c(vp$known, logical(length(se))))
  V <- tryCatch(pm_varpar_vcov(v, function(p) f(c(p[seq_len(k)], b + drop(Rinv %*% (p[-seq_len(k)] - se))))),
                error = function(e) NULL)
  j <- k + seq_along(b)
  out <- if (!is.null(V) && all(is.finite(V)) && all(diag(V)[j] > 0)) {
    Vb <- pm_sym(Rinv %*% tcrossprod(V[j, j, drop = FALSE], Rinv))
    list(vcov = structure(Vb, dimnames = list(names(b), names(b))), theta = V[seq_len(k), seq_len(k), drop = FALSE])
  }
  pm_glmer_cache$key <- key
  pm_glmer_cache$value <- out
  out
}

## (one front end asks several times: the last fit is kept)
pm_glmer_cache <- new.env(parent = emptyenv())
