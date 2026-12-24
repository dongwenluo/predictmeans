## Exact derivatives of a REML lmer fit's deviance and of cov(beta) in the
## variance parameters (theta, sigma), for Satterthwaite df and varcomp():
## the numerical Hessian (numDeriv, 170 deviance evaluations for 6
## parameters) took 4 of the 4.6 s of semipred() on a 20 x 25 pspline2d grid
## (dev/review-semireg-joint.md). Only for fits whose random terms each have
## one variance (smooth blocks, random intercepts: Lambda diagonal, one theta
## per term) and prior weights; other fits return NULL and keep numDeriv.
##
## With V = sum_k psi_k G_k + sigma^2 W^-1 (G_k = Z_k Z_k', psi_k =
## sigma^2 theta_k^2) and P = V^-1 - V^-1 X (X'V^-1 X)^-1 X'V^-1, the REML
## deviance d = log|V| + log|X'V^-1 X| + y'Py has
##   d_r  = tr(P G_r) - y'P G_r P y
##   d_rs = -tr(P G_r P G_s) + 2 y'P G_r P G_s P y.
## Every term comes from the q x q matrix A = Z'PZ and the q-vector b = Z'Py:
## tr(P G_r P G_s) = ||A_rs||^2, y'P G_r P G_s P y = b_r' A_rs b_s; those with
## the residual's G_e = W^-1 from P V P = P (sigma^2 P W^-1 P = P - sum_k psi_k
## P G_k P). P is formed from lme4's own system [X, Z Lambda] (Henderson), so
## it holds when a variance is 0 (theta_k = 0; A and b do not divide by it),
## and Py = W e / sigma^2 with e the conditional residual. The chain rule to
## (theta, sigma) keeps the gradient term sum_j d_j d2 psi_j, which is not zero
## at a variance on its boundary.
## When the exact path is used. It forms the dense q x q matrix Z'PZ (time
## about q^2, memory 8 q^2 bytes), while each deviance evaluation of numDeriv
## costs a sparse Cholesky. So: exact when lme4's factor L is dense enough
## (smooth blocks, crossed random effects: L at least 5% filled) or q is
## small; numDeriv when L stays sparse (one grouping factor: q = 2000 random
## intercepts 0.04 s by numDeriv, 1.9 s exact; 1000 crossed levels 1.8 s by
## numDeriv, 0.6 s exact; a 20 x 25 pspline2d 3.7 s, 0.09 s); never above
## 5000 columns (200 MB).
pm_varpar_exact_limits <- list(max_q = 5000L, small_q = 200L, min_fill = 0.05)

pm_lmer_varpar_exact <- function(model, limits = pm_varpar_exact_limits) {
  if (!inherits(model, "lmerMod") || !isTRUE(lme4::getME(model, "is_REML"))) return(NULL)
  cnms <- lme4::getME(model, "cnms")
  if (any(lengths(cnms) != 1L)) return(NULL)
  theta <- unname(lme4::getME(model, "theta"))
  if (length(theta) != length(cnms)) return(NULL)
  Z <- lme4::getME(model, "Z")
  q <- ncol(Z)
  if (q > limits$max_q) return(NULL)
  if (q > limits$small_q) {
    fill <- length(methods::as(lme4::getME(model, "L"), "CsparseMatrix")@x) / q^2
    if (fill < limits$min_fill) return(NULL)       # sparse factor: numDeriv is cheaper
  }
  Gp <- lme4::getME(model, "Gp")
  K <- length(theta)
  idx <- lapply(seq_len(K), function(k) (Gp[k] + 1L):Gp[k + 1L])
  lam <- unlist(lapply(seq_len(K), function(k) rep(theta[k], length(idx[[k]]))))
  # block k scaled by theta[k] alone (Lambda diagonal); any other mapping: NULL
  if (max(abs(lme4::getME(model, "Lambdat") - Matrix::Diagonal(x = lam))) > 0) return(NULL)
  s <- stats::sigma(model)
  s2 <- s^2
  X <- lme4::getME(model, "X")
  r0 <- model@resp$y - model@resp$offset - as.numeric(X %*% lme4::fixef(model))    # y - offset - X b
  basis <- pm_x_basis(X)                                   # (nearly collinear columns: R/kr.R)
  X <- Matrix::Matrix(if (is.null(basis)) X else basis$Q, sparse = TRUE)
  n <- nrow(X)
  p <- ncol(X)
  w <- model@resp$weights
  Zs <- Z %*% Matrix::Diagonal(x = lam)
  WZ <- Matrix::Diagonal(x = w) %*% Z
  # Henderson's system C = M'WM + diag(0, I), M = [X, Z Lambda], by a sparse Cholesky
  M <- cbind(X, Zs)
  C <- Matrix::forceSymmetric(Matrix::crossprod(M, Matrix::Diagonal(x = w) %*% M) +
                                Matrix::Diagonal(x = c(rep(0, p), rep(1, q))))
  ZWM <- Matrix::crossprod(WZ, M)
  CC <- Matrix::Cholesky(C)
  A <- as.matrix(Matrix::crossprod(WZ, Z) - ZWM %*% Matrix::solve(CC, Matrix::t(ZWM))) / s2  # Z'PZ
  e <- model@resp$y - model@resp$mu                                               # conditional residual
  Py <- w * e / s2
  b <- as.numeric(Matrix::crossprod(Z, Py))                                         # Z'Py
  ypy <- sum(r0 * Py)
  psi <- s2 * theta^2
  # the K smooth/random variances and the residual variance (index K + 1)
  trG <- vapply(idx, function(i) sum(diag(A)[i]), 0)
  yG <- vapply(idx, function(i) sum(b[i]^2), 0)
  trGG <- matrix(0, K, K)
  yGG <- matrix(0, K, K)
  for (r in seq_len(K)) for (t in seq_len(K)) {
    Ars <- A[idx[[r]], idx[[t]], drop = FALSE]
    trGG[r, t] <- sum(Ars^2)
    yGG[r, t] <- drop(crossprod(b[idx[[r]]], Ars %*% b[idx[[t]]]))
  }
  trGe <- (n - p - sum(psi * trG)) / s2
  yGe <- (ypy - sum(psi * yG)) / s2
  trGGe <- (trG - drop(trGG %*% psi)) / s2
  yGGe <- (yG - drop(yGG %*% psi)) / s2
  trGeGe <- (trGe - sum(psi * trGGe)) / s2
  yGeGe <- (yGe - sum(psi * yGGe)) / s2
  g <- c(trG - yG, trGe - yGe)
  Hpsi <- rbind(cbind(-trGG + 2 * yGG, -trGGe + 2 * yGGe), c(-trGGe + 2 * yGGe, -trGeGe + 2 * yGeGe))
  # psi in (theta, sigma): psi_k = sigma^2 theta_k^2, psi_e = sigma^2
  J <- matrix(0, K + 1, K + 1)
  for (k in seq_len(K)) {
    J[k, k] <- 2 * s2 * theta[k]
    J[k, K + 1] <- 2 * s * theta[k]^2
  }
  J[K + 1, K + 1] <- 2 * s
  H <- t(J) %*% Hpsi %*% J
  for (k in seq_len(K)) {
    H[k, k] <- H[k, k] + g[k] * 2 * s2
    H[k, K + 1] <- H[k, K + 1] + g[k] * 4 * s * theta[k]
    H[K + 1, k] <- H[K + 1, k] + g[k] * 4 * s * theta[k]
    H[K + 1, K + 1] <- H[K + 1, K + 1] + g[k] * 2 * theta[k]^2
  }
  H[K + 1, K + 1] <- H[K + 1, K + 1] + g[K + 1] * 2
  # cov(beta) = (X'V^-1 X)^-1 and its derivatives: d/dpsi_r = Cb F_r F_r' Cb,
  # F = X'V^-1 Z (from Z'V^-1 X = (Z'WX - Z'W Zs Kz^-1 Zs'WX)/sigma^2, Kz = Zs'W Zs + I,
  # the lower block of C); the residual's from X'V^-1 V V^-1 X = X'V^-1 X
  Cb <- if (is.null(basis)) as.matrix(stats::vcov(model)) else
    s2 * pm_sym(as.matrix(Matrix::solve(CC, Matrix::Diagonal(p + q)[, seq_len(p)]))[seq_len(p), , drop = FALSE])
  ZsWX <- Matrix::crossprod(Zs, Matrix::Diagonal(x = w) %*% X)
  Kz <- Matrix::forceSymmetric(C[p + seq_len(q), p + seq_len(q)])
  Fm <- t(as.matrix(Matrix::crossprod(WZ, X) - Matrix::crossprod(WZ, Zs) %*% Matrix::solve(Kz, ZsWX))) / s2
  dpsi <- lapply(seq_len(K), function(k) { Fk <- Fm[, idx[[k]], drop = FALSE]; Cb %*% tcrossprod(Fk) %*% Cb })
  XVX <- solve(Cb)
  dres <- Cb %*% ((XVX - Reduce(`+`, lapply(seq_len(K), function(k) psi[k] * tcrossprod(Fm[, idx[[k]], drop = FALSE])),
                                0 * XVX)) / s2) %*% Cb
  dlist <- c(dpsi, list(dres))
  if (!is.null(basis)) dlist <- lapply(dlist, basis$back)
  Jac <- vapply(seq_len(K + 1), function(j) as.numeric(Reduce(`+`, lapply(seq_len(K + 1), function(i) J[i, j] * dlist[[i]]))),
                numeric(p * p))
  list(H = H, Jac = matrix(Jac, p * p))
}

## The deviance and cov(beta) as functions of the variance parameters, for numerical derivatives where the exact
## ones above do not apply; from lmerTest (Kuznetsova et al., GPL >= 2).

devfun_vp <- function(varpar, devfun, reml) {
  nvarpar <- length(varpar)
  sigma2 <- varpar[nvarpar]^2
  theta <- varpar[-nvarpar]
  df_envir <- environment(devfun)
  devfun(theta) # Evaluate deviance function at varpar
  n <- nrow(df_envir$pp$V)
  # Compute deviance for ML:
  dev <- df_envir$pp$ldL2() + (df_envir$resp$wrss() + df_envir$pp$sqrL(1))/sigma2 +
    n * log(2 * pi * sigma2)
  if(!reml) {
    return(dev)
  }
  # Adjust if REML is used:
  RX <- df_envir$pp$RX() # X'V^{-1}X ~ crossprod(RX^{-1}) = cov(beta)^{-1} / sigma^2
  dev + 2*c(determinant(RX)$modulus) - ncol(RX) * log(2 * pi * sigma2)
}

get_covbeta <- function(varpar, devfun) {
  nvarpar <- length(varpar)
  sigma <- varpar[nvarpar] # residual std.dev.
  theta <- varpar[-nvarpar] # ranef var-par
  devfun(theta) # evaluate REML or ML deviance 'criterion'
  df_envir <- environment(devfun) # extract model environment
  sigma^2 * tcrossprod(df_envir$pp$RXi()) # vcov(beta)
}
