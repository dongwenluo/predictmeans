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
pm_lmer_varpar_exact <- function(model) {
  if (!inherits(model, "lmerMod") || !isTRUE(lme4::getME(model, "is_REML"))) return(NULL)
  cnms <- lme4::getME(model, "cnms")
  if (any(lengths(cnms) != 1L)) return(NULL)
  theta <- unname(lme4::getME(model, "theta"))
  if (length(theta) != length(cnms)) return(NULL)
  s <- stats::sigma(model)
  s2 <- s^2
  X <- lme4::getME(model, "X")
  Z <- lme4::getME(model, "Z")
  Gp <- lme4::getME(model, "Gp")
  n <- nrow(X)
  p <- ncol(X)
  K <- length(theta)
  idx <- lapply(seq_len(K), function(k) (Gp[k] + 1L):Gp[k + 1L])
  lam <- unlist(lapply(seq_len(K), function(k) rep(theta[k], length(idx[[k]]))))
  w <- model@resp$weights
  W <- Matrix::Diagonal(x = w)
  Zs <- Z %*% Matrix::Diagonal(x = lam)
  M <- cbind(Matrix::Matrix(X, sparse = TRUE), Zs)
  C <- as.matrix(Matrix::crossprod(M, W %*% M)) + diag(c(rep(0, p), rep(1, ncol(Z))))
  Ci <- solve(C)
  ZWM <- as.matrix(Matrix::crossprod(Z, W %*% M))
  A <- (as.matrix(Matrix::crossprod(Z, W %*% Z)) - ZWM %*% Ci %*% t(ZWM)) / s2   # Z'PZ
  e <- model@resp$y - stats::fitted(model)                                       # conditional residual
  r0 <- model@resp$y - model@resp$offset - drop(X %*% lme4::fixef(model))        # y - offset - X b
  Py <- w * e / s2
  b <- as.numeric(Matrix::crossprod(Z, Py))                                       # Z'Py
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
  # F = X'V^-1 Z; the residual's from X'V^-1 V V^-1 X = X'V^-1 X
  Cb <- as.matrix(stats::vcov(model))
  XWZs <- as.matrix(Matrix::crossprod(X, W %*% Zs))
  Kz <- as.matrix(Matrix::crossprod(Zs, W %*% Zs)) + diag(ncol(Z))
  XWZ <- as.matrix(Matrix::crossprod(X, W %*% Z))
  ZsWZ <- as.matrix(Matrix::crossprod(Zs, W %*% Z))
  Fm <- (XWZ - XWZs %*% solve(Kz, ZsWZ)) / s2
  dpsi <- lapply(seq_len(K), function(k) { Fk <- Fm[, idx[[k]], drop = FALSE]; Cb %*% tcrossprod(Fk) %*% Cb })
  XVX <- solve(Cb)
  dres <- Cb %*% ((XVX - Reduce(`+`, lapply(seq_len(K), function(k) psi[k] * tcrossprod(Fm[, idx[[k]], drop = FALSE])),
                                0 * XVX)) / s2) %*% Cb
  dlist <- c(dpsi, list(dres))
  Jac <- vapply(seq_len(K + 1), function(j) as.numeric(Reduce(`+`, lapply(seq_len(K + 1), function(i) J[i, j] * dlist[[i]]))),
                numeric(p * p))
  list(H = H, Jac = matrix(Jac, p * p))
}
