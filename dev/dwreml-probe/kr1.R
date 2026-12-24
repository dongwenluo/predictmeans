## First-order Kenward-Roger for any dwreml structure, without knowing the structure (dev/review-dwreml.md).
## One more random term, pmrow, with one level per row and a known variance g: its block of the coefficient matrix C is
## Z'R^-1 Z + I/g with Z = I, so C less I/g, with the other random effects and the missing plots (mv_) absorbed, is
## Omega = Sigma^-1 of the observed data. Omega V and Sigma V come from sparse solves; no n x n matrix is made.
##   Phi_A = Phi + 2 Phi { sum W_ij (Q_ij - P_i Phi P_j) } Phi,  V_i = dOmega_i X,  P_i = X'V_i,  Q_ij = V_i' Sigma V_j
pm_call <- function(m, extra = NULL) {                       # the call from the fit, not from the caller's symbols
  cl <- m$call; f <- m$formulae; cl$fixed <- f$fixed
  has <- length(all.vars(f$random)) > 0
  cl$random <- if (is.null(extra)) (if (has) f$random) else if (!has) stats::reformulate(extra) else
    stats::as.formula(paste("~", paste(deparse(f$random[[length(f$random)]], width.cutoff = 500), collapse = ""), "+", extra))
  if (length(all.vars(f$residual))) cl$residual <- f$residual
  cl
}
pm_ops <- function(m, d) {
  y <- eval(m$formulae$fixed[[2]], d); obs <- which(!is.na(y)); n <- nrow(d)
  d$pmrow <- factor(seq_len(n)); cl <- pm_call(m, "pmrow"); cl$data <- d
  cl$fixed <- stats::update(m$formulae$fixed, . ~ 1)         # Omega does not depend on X: fewer equations, faster
  s <- cl; s$start.values <- TRUE
  s$G.param <- s$R.param <- NULL; st <- q(eval(s, new.env(parent = globalenv())))
  row_term <- (if (is.null(st$G.param)) st$G else st$G.param)[["pmrow"]]
  function(m) {                                              # at the parameters held in m
    on.exit(dwreml.options(snp = FALSE, fixgammas = FALSE, maxit = OP$maxit))
    dwreml.options(maxit = 1, fixgammas = TRUE, snp = TRUE)
    cl$G.param <- c(m$G.param, list(pmrow = row_term)); cl$R.param <- m$R.param
    f <- q(eval(cl, new.env(parent = globalenv()))); C <- Cof(f); g <- f$vparameters[["pmrow"]]
    fx <- rownames(f$coefficients$fixed)[drop(f$vcoeff$fixed) != 0]; u <- c(fx, rownames(f$coefficients$random))
    pr <- match(paste0("pmrow_", obs), u); oth <- which(!grepl("^pmrow_", u) & (seq_along(u) > length(fx) | grepl("^mv_", u)))
    keep <- c(pr, oth); A <- C[keep, keep]; k <- length(obs)
    A <- Matrix::forceSymmetric(A - Matrix::sparseMatrix(i = seq_len(k), j = seq_len(k), x = 1 / g, dims = dim(A)))
    i <- seq_len(k); o <- setdiff(seq_len(nrow(A)), i); B <- A[o, i, drop = FALSE]
    list(obs = obs, s2 = f$sigma2,
         times = function(V) as.matrix(A[i, i] %*% V - if (length(o)) Matrix::crossprod(B, Matrix::solve(A[o, o], B %*% V)) else 0),
         solve = function(V) as.matrix(Matrix::solve(A, rbind(as.matrix(V), matrix(0, length(o), ncol(V)))))[i, , drop = FALSE])
  }
}
kr1 <- function(m, d, h = 1e-3, A = as.matrix(m$ai)) {
  v <- m$vparameters; s2 <- m$sigma2; ops <- pm_ops(m, d); o0 <- ops(m)
  X <- Xof2(m, d)[o0$obs, , drop = FALSE]; OX <- o0$times(X) / s2; Phi <- solve(crossprod(X, OX))
  free <- which(!(m$vparameters.con %in% c("B", "F", "S")))
  V <- lapply(free, function(i) {
    st <- if (m$vparameters.type[i] == "R") h else h * max(abs(v[i]), .05)
    at <- function(x) ops(setp(m, names(v)[i], x))$times(X) / s2
    (at(v[[i]] + st) - at(v[[i]] - st)) / (2 * st)
  })
  if (nrow(A) > length(v)) { V <- c(V, list(-OX / s2)); free <- c(free, nrow(A)) }
  W <- A[free, free, drop = FALSE]; p <- ncol(X); SV <- o0$solve(do.call(cbind, V)) * s2; P <- lapply(V, function(z) crossprod(X, z))
  M <- 0 * Phi
  for (i in seq_along(V)) for (j in seq_along(V))
    M <- M + W[i, j] * (crossprod(V[[i]], SV[, (j - 1) * p + seq_len(p)]) - P[[i]] %*% Phi %*% P[[j]])
  PhiA <- Phi + 2 * Phi %*% M %*% Phi
  list(Phi = Phi, PhiA = (PhiA + t(PhiA)) / 2, P = P, W = W, X = X)
}
Xof2 <- function(m, d) {                                     # Xof() without the columns of the missing plots
  fx <- rownames(m$coefficients$fixed); k <- !grepl("^mv_", fx); m$coefficients$fixed <- m$coefficients$fixed[k, , drop = FALSE]
  m$vcoeff$fixed <- as.matrix(m$vcoeff$fixed)[k, , drop = FALSE]; Xof(m, d)
}
## the same from a hand-written Sigma(theta)
hand1 <- function(m, d, Sig) {
  has <- nrow(m$ai) > length(m$vparameters); th <- c(m$vparameters, if (has) m$sigma2); q1 <- seq_along(m$vparameters)
  S <- function(t) if (has) Sig(t[q1], t[[length(t)]]) else Sig(t, m$sigma2)
  X <- Xof2(m, d); U <- solve(S(th), X); Phi <- solve(crossprod(X, U)); M <- 0 * Phi; W <- as.matrix(m$ai)
  T1 <- lapply(seq_along(th), function(i) { h <- 1e-5 * max(abs(th[i]), .05); e <- replace(0 * th, i, h); (S(th + e) - S(th - e)) %*% U / (2 * h) })
  P <- lapply(T1, function(z) crossprod(U, z)); ST <- lapply(T1, function(z) solve(S(th), z))
  for (i in seq_along(th)) for (j in seq_along(th)) M <- M + W[i, j] * (crossprod(T1[[i]], ST[[j]]) - P[[i]] %*% Phi %*% P[[j]])
  Phi + 2 * Phi %*% M %*% Phi
}
rep1 <- function(tag, m, d, Sig = NULL, resp = "y") {
  se <- function(V) sqrt(diag(V))[-1]; b <- !grepl("^mv_", rownames(m$coefficients$fixed)[drop(m$vcoeff$fixed) != 0]); tm <- system.time(z <- kr1(m, d))[[3]]; z2 <- kr1(m, d, 1e-2)
  cat("==", tag, "time", round(tm, 2), " Phi vs C", format(max(abs(z$Phi - Vm(get(m))[b, b])) / max(abs(z$Phi)), digits = 2), " adjusted/unadjusted SE",
      round(range(se(z$PhiA) / se(z$Phi)), 4), " step 1e-2 vs 1e-3", format(max(abs(se(z2$PhiA) / se(z$PhiA) - 1)), digits = 2),
      if (!is.null(Sig)) paste(" vs hand", format(max(abs(se(hand1(m, d, Sig)) / se(z$PhiA) - 1)), digits = 2)), "\n")
}
## Observed information of (vparameters, sigma2), SAS's choice; m$ai is the inverse of the average information. dwreml
## re-estimates sigma2 in an evaluation, so differences of its score give the Hessian H of the likelihood profiled over
## sigma2; the rows of sigma2 are equal in both informations at the maximum: I_gg = H + c c' / I_ss, c = I_gs.
W_obs <- function(m, d, h = 1e-3) {
  A <- as.matrix(m$ai); v <- m$vparameters; k <- length(v); free <- which(!(m$vparameters.con %in% c("B", "F", "S")))
  cl <- pm_call(m); cl$data <- d; out <- 0 * A
  ev <- function(i, st) {
    # fixgammas = TRUE gives a score of 0; one iteration reports the score after its step (0.3 of the full one), so
    # the step is made negligible
    on.exit(dwreml.options(maxit = OP$maxit, step.size = OP$step.size)); dwreml.options(maxit = 1, step.size = 1e-10)
    x <- setp(m, names(v)[i], v[[i]] + st); cl$G.param <- x$G.param; cl$R.param <- x$R.param
    q(suppressWarnings(eval(cl, new.env(parent = globalenv()))))$score[free]
  }
  H <- -vapply(free, function(i) { st <- if (m$vparameters.type[i] == "R") h else h * max(abs(v[i]), .05); (ev(i, st) - ev(i, -st)) / (2 * st) }, numeric(length(free)))
  H <- (H + t(H)) / 2; all <- c(free, if (nrow(A) > k) nrow(A)); I <- solve(A[all, all]); g <- seq_along(free)
  attr(H, "profiled_average") <- if (nrow(A) > k) I[g, g] - tcrossprod(I[g, -g]) / I[-g, -g] else I[g, g]
  I[g, g] <- if (nrow(A) > k) H + tcrossprod(I[g, -g]) / I[-g, -g] else H
  out[all, all] <- solve(I); structure(out, H = H, free = free)
}
