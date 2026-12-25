## Kenward-Roger (1997) adjusted covariance and F test for lmer models.
##
## Ported from package pbkrtest (Halekoh & Hojsgaard, GPL >= 2): vcovAdj()
## and the F test of KRmodcomp(). Same results (see the tests), so pbkrtest
## is not needed; the adjusted covariance is computed without n x n matrices.

## Mirror the upper triangle onto the lower one (as Matrix::forceSymmetric()).
pm_upper_sym <- function(A) {
  A <- as.matrix(A)
  A[lower.tri(A)] <- t(A)[lower.tri(A)]
  A
}

## Kenward-Roger adjusted covariance of the fixed effects (pbkrtest::vcovAdj()),
## with attributes "P" and "W" used for the degrees of freedom.
##
## W, the covariance of the variance parameters, is the inverse of their
## observed information (the default, as SAS PROC MIXED DDFM=KR; valid also
## with missing values, see dev/sim-df/README.md), or with information =
## "expected" of their expected information (pbkrtest, Kenward and Roger
## 1997), or with information = "average" of the average information
## y'P G_r P G_s P y / 2 (Gilmour, Thompson and Cullis 1995: the matrix of
## Genstat's and ASReml's REML iterations, which gives Genstat's df). Observed:
## for V linear in the parameters, -d2 l_R / ds_r ds_s =
## y'P G_r P G_s P y - tr(P G_r P G_s)/2 (the trace term is IE2/2 below), so
## the average information is the mean of the observed and expected ones.
## Both agree in balanced designs; with one plot missing in the split plot of
## dev/sas the observed one reproduces SAS's df (9.79, 31.3) where the
## expected one gives 9.87, 31.46.
##
## pbkrtest inverts the n x n covariance of the data, Sigma (O(n^3) time,
## O(n^2) memory). Here Sigma = sigma^2 (I + U U'), U = Z Lambda (n x q), so by
## the Woodbury identity Sigma^-1 = (I - U M U') / sigma^2 with
## M = (I + U'U)^-1, and every term pbkrtest needs reduces to q x q or q x p
## matrices: with E_k the derivative of the random-effect covariance for
## parameter k (G_k = Z E_k Z'), A = Z' Sigma^-1 Z and B = Z' Sigma^-2 Z,
##   tr(G_r Sigma^-1 G_s Sigma^-1) = tr(E_r A E_s A),
##   tr(G_r Sigma^-2) = tr(E_r B), and so on. Same results as pbkrtest.
## With many levels in nested terms M is nearly all 0: then the q x q matrices stay sparse (pm_kr_woodbury(); 1500
## subjects: 0.1 s instead of 29 s); in crossed designs, and below 200 columns, they are dense.
##
## Nearly collinear columns (year and year^2, not centred): the products of covariances below lose all their digits (SE
## 34 instead of 0.39), so they are computed for the orthonormal columns Q of X = Q R, whose coefficients are R beta,
## and transformed back (pm_x_basis(); also for Satterthwaite and for lme and gls). The pieces Phi P_i Phi of the df are
## then given as attribute "D".
pm_vcov_kr <- function(model, information = c("observed", "expected", "average")) {
  information <- match.arg(information)
  coefs <- names(lme4::fixef(model))
  if (!lme4::getME(model, "is_REML")) model <- pm_lmer_reml(model, REML = TRUE)
  Phi <- as.matrix(stats::vcov(model))
  X <- as.matrix(lme4::getME(model, "X"))
  dimnames(Phi) <- list(coefs, coefs)
  colnames(X) <- coefs
  Z <- lme4::getME(model, "Z")
  Lambda <- lme4::getME(model, "Lambda")
  s2 <- stats::sigma(model)^2
  n <- nrow(X)
  q <- ncol(Z)
  resid0 <- lme4::getME(model, "y") - lme4::getME(model, "offset") - X %*% lme4::fixef(model)
  basis <- pm_x_basis(X)
  if (!is.null(basis)) X <- basis$Q

  # prior weights w: Sigma = sigma^2 (W^-1 + U U'), W = diag(w), and the
  # residual variance parameter has derivative R = W^-1 (not I). Whitened with
  # D = W^1/2: Sigma^-1 = D (I + Ut Ut')^-1 D / sigma^2, Ut = D U. Below,
  # "Sigma^-2" stands for Sigma^-1 R Sigma^-1 (the two agree when w = 1).
  w <- stats::weights(model)
  if (any(w <= 0)) stop("weights of 0: leave these rows out of the data and refit")
  sw <- sqrt(w)
  U <- Z %*% Lambda
  Ut <- sw * U
  KM <- pm_kr_woodbury(Ut)
  K <- KM$K
  M <- KM$M
  full <- if (KM$sparse) identity else as.matrix
  Sinv <- function(Y) {                       # Sigma^-1 %*% Y
    Y <- sw * as.matrix(Y)
    sw * (Y - as.matrix(Ut %*% (M %*% as.matrix(Matrix::crossprod(Ut, Y)))))/s2
  }
  SX <- Sinv(X)                               # Sigma^-1 X        (n x p)
  if (!is.null(basis)) Phi <- solve(pm_sym(crossprod(X, SX)))
  SZ <- if (KM$sparse) {                      # Sigma^-1 Z        (n x q)
    Zw <- sw * Z
    sw * (Zw - Ut %*% (M %*% Matrix::crossprod(Ut, Zw)))/s2
  } else Sinv(Z)
  A <- full(Matrix::crossprod(Z, SZ))          # Z' Sigma^-1 Z     (q x q)
  B <- Matrix::crossprod(SZ, SZ/w)            # Z' Sigma^-1 R Sigma^-1 Z (q x q)
  ZSX <- as.matrix(Matrix::crossprod(Z, SX))  # Z' Sigma^-1 X     (q x p)
  ZS2X <- as.matrix(Matrix::crossprod(SZ, SX/w))   # Z' Sigma^-1 R Sigma^-1 X (q x p)
  S2X <- Sinv(SX/w)                           # Sigma^-1 R Sigma^-1 X (n x p)
  MK <- M %*% K
  trS2 <- (n - 2 * sum(Matrix::diag(MK)) + sum(MK * Matrix::t(MK)))/s2^2   # tr((Sigma^-1 R)^2)

  # derivative matrices E_k (q x q) for each random-effect (co)variance, or variance and correlation of a cs() or
  # ar1() term (R/mer-cov.R)
  # a variance estimated as zero (a singular fit): its parameter, and the
  # covariances that involve it, are left out of the adjustment (treated as
  # known, as SAS PROC MIXED); their near-singular information otherwise gave
  # nonsense df (e.g. 0.04 or 485371)
  # (pm_re_zero(): the one rule, the same in any unit of the response or a covariate)
  cov <- pm_mer_cov(model)
  vp <- pm_mer_deriv(model, cov)
  boundary <- vp$known
  E <- pm_mer_dG(model, cov, vp$first)
  n_re <- length(E)
  n_g <- n_re + 1                             # last parameter: residual variance

  # P_k = -X' Sigma^-1 G_k Sigma^-1 X
  PP <- vector("list", n_g)
  EZSX <- lapply(E, function(Ek) as.matrix(Ek %*% ZSX))
  for (k in seq_len(n_re)) PP[[k]] <- pm_upper_sym(-crossprod(ZSX, EZSX[[k]]))
  PP[[n_g]] <- pm_upper_sym(-crossprod(SX, SX/w))

  # Q_rs = X' Sigma^-1 G_r Sigma^-1 G_s Sigma^-1 X and trace terms
  index <- function(i, j) if (i <= j) (i - 1) * (n_g - i/2) + j else (j - 1) * (n_g - j/2) + i
  QQ <- vector("list", n_g * (n_g + 1)/2)
  Ktrace <- matrix(NA, n_g, n_g)
  AE <- lapply(E, function(Ek) full(A %*% Ek))
  for (r in seq_len(n_g)) for (s in r:n_g) {
    if (s <= n_re) {
      QQ[[index(r, s)]] <- crossprod(EZSX[[r]], as.matrix(A %*% EZSX[[s]]))
      Ktrace[r, s] <- Ktrace[s, r] <- sum(AE[[r]] * Matrix::t(AE[[s]]))
    } else if (r <= n_re) {
      QQ[[index(r, s)]] <- crossprod(EZSX[[r]], ZS2X)
      Ktrace[r, s] <- Ktrace[s, r] <- sum(full(E[[r]]) * B)
    } else {
      QQ[[index(r, s)]] <- crossprod(SX/w, S2X)
      Ktrace[r, s] <- trS2
    }
  }

  IE2 <- matrix(NA, n_g, n_g)
  for (ii in seq_len(n_g)) {
    PhiP <- Phi %*% PP[[ii]]
    for (jj in ii:n_g) {
      IE2[ii, jj] <- IE2[jj, ii] <- Ktrace[ii, jj] - 2 * sum(Phi * QQ[[index(ii, jj)]]) +
        sum(PhiP * (PP[[jj]] %*% Phi))
    }
  }
  if (information != "expected") {
    # observed information: y'P G_r P G_s P y - IE2/2, with P y = Sigma^-1 (y - X b);
    # average information: y'P G_r P G_s P y / 2
    Pv <- function(v) {                        # P %*% v
      sv <- Sinv(v)
      sv - SX %*% (Phi %*% crossprod(X, sv))
    }
    Py <- Sinv(resid0)
    ZPy <- as.matrix(Matrix::crossprod(Z, Py))
    a <- c(lapply(E, function(Ek) as.matrix(Z %*% (Ek %*% ZPy))), list(Py/w))   # G_r P y
    Pa <- lapply(a, Pv)
    Yq <- matrix(NA, n_g, n_g)
    for (r in seq_len(n_g)) for (s in r:n_g) Yq[r, s] <- Yq[s, r] <- sum(a[[r]] * Pa[[s]])
    IO <- if (information == "observed") Yq - IE2/2 else Yq/2
    if (information == "observed" && length(vp$second)) {
      # a covariance that is not linear in its parameters: + (tr(P G_rs) - y'P G_rs P y) / 2
      for (d in vp$second) {
        Ek <- pm_mer_dG(model, cov, list(d))[[1]]
        trP <- sum(Ek * A) - sum((as.matrix(Ek %*% ZSX) %*% Phi) * ZSX)                    # tr(E Z'P Z)
        IO[d$r, d$s] <- IO[d$r, d$s] + (trP - sum(ZPy * as.matrix(Ek %*% ZPy))) / 2
        IO[d$s, d$r] <- IO[d$r, d$s]
      }
    }
  } else {
    IO <- IE2/2
  }
  # the expected information is positive (semi)definite; the observed and
  # average ones need not be away from the maximum: then the expected one is
  # used, with a message (pm_kr_info_check()); before 2.0.0 an indefinite
  # matrix was inverted anyway (a "covariance" that is not one, nonsense df)
  keep <- c(!boundary, TRUE)                   # the residual variance is always kept
  information_used <- information
  if (information != "expected" && !pm_kr_info_check(IO[keep, keep, drop = FALSE], information)) {
    IO <- IE2/2
    information_used <- "expected"
  }
  IOk <- IO[keep, keep, drop = FALSE]
  WW <- matrix(0, n_g, n_g)
  WW[keep, keep] <- pm_upper_sym(pm_vc_inv(IOk, 1e-10))
  UU <- matrix(0, ncol(X), ncol(X))
  if (n_g > 1) {
    for (ii in 1:(n_g - 1)) for (jj in (ii + 1):n_g) {
      Qij <- QQ[[index(ii, jj)]]
      UU <- UU + WW[ii, jj] * (Qij - PP[[ii]] %*% Phi %*% PP[[jj]])
    }
  }
  UU <- UU + t(UU)
  for (ii in seq_len(n_g)) UU <- UU + WW[ii, ii] * (QQ[[index(ii, ii)]] - PP[[ii]] %*% Phi %*% PP[[ii]])
  PhiA <- Phi + 2 * (Phi %*% UU %*% Phi)
  if (!is.null(basis)) {
    D <- lapply(PP, function(P) basis$back(Phi %*% P %*% Phi))
    PP <- lapply(PP, function(P) crossprod(basis$R, P %*% basis$R))
    PhiA <- basis$back(PhiA)
  }
  dimnames(PhiA) <- list(coefs, coefs)
  attr(PhiA, "P") <- PP
  if (!is.null(basis)) attr(PhiA, "D") <- D
  attr(PhiA, "W") <- WW
  attr(PhiA, "information") <- information_used
  attr(PhiA, "boundary") <- boundary
  PhiA
}

## K = Ut'Ut and M = (I + K)^-1 of pm_vcov_kr(), sparse when M is (nested terms with many levels; the fill that counts
## is that of the inverse: 1 for crossed terms), else base matrices
pm_kr_woodbury <- function(Ut, min_q = 200, max_fill = 0.1) {
  q <- ncol(Ut)
  K <- Matrix::crossprod(Ut)
  if (q > min_q && length(K@x) < max_fill * q^2) {
    C <- Matrix::Cholesky(K, Imult = 1, LDL = FALSE)
    if (length(C@x) < max_fill * q^2) {                      # (the factor of a crossed design is already full)
      M <- Matrix::solve(C, Matrix::Diagonal(q), system = "A")
      M <- methods::as(methods::as(M, "generalMatrix"), "CsparseMatrix")
      if (length(M@x) < max_fill * q^2) return(list(K = K, M = M, sparse = TRUE))
    }
  }
  if (q > 1000) {                                            # (time grows as q^3: 1600 effects took 50 s)
    message("Kenward-Roger with ", q, " random effects that are not nested can take a minute or more ",
            "(vcov_adjust = FALSE is quicker).")
  }
  K <- as.matrix(K)
  list(K = K, M = solve(diag(q) + K), sparse = FALSE)
}

## The derivatives d (terms and matrices E of pm_mer_deriv()) of the covariance of an lmer fit's random effects as
## q x q matrices: E for every level of its term
pm_mer_dG <- function(model, cov = pm_mer_cov(model), d = pm_mer_deriv(model, cov)$first) {
  Gp <- lme4::getME(model, "Gp")
  q <- Gp[length(Gp)]
  lapply(d, function(d) {
    idx <- (Gp[d$term] + 1):Gp[d$term + 1]
    Ek <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(q, q))
    Ek[idx, idx] <- Matrix::kronecker(Matrix::Diagonal(length(idx) / cov[[d$term]]$nc),
                                      Matrix::Matrix(d$E, sparse = TRUE))
    Ek
  })
}

## Nearly collinear columns of X: list(Q (orthonormal), R (X = Q R), Rinv, back()), 'back' taking a covariance of the
## coefficients of Q to those of X; NULL when the columns are far enough apart for the usual formulas (errors of the KR
## results below 1e-6, of the numerical derivatives below 1e-4).
pm_x_basis <- function(X, tol = 1e-3) {
  X <- as.matrix(X)
  p <- ncol(X)
  if (p < 2L) return(NULL)
  scale <- sqrt(colSums(X^2))
  if (any(!is.finite(scale) | scale == 0)) return(NULL)
  # the pivots from the p x p cross-product first (fast; exact enough down to 1e-6), the QR only when they are small
  M <- if (p > 20L && mean(X[seq_len(min(nrow(X), 200L)), ] == 0) > 0.7) Matrix::Matrix(X, sparse = TRUE) else X
  r <- tryCatch(diag(chol(as.matrix(Matrix::crossprod(M)) / outer(scale, scale))), error = function(e) 0)
  if (min(r) > tol * max(r)) return(NULL)
  q <- qr(sweep(X, 2, scale, "/"), tol = 1e-11)
  r <- abs(diag(qr.R(q)))
  if (q$rank < p || min(r) > tol * max(r)) return(NULL)
  R <- qr.R(q)[, order(q$pivot), drop = FALSE]
  Rinv <- backsolve(qr.R(q), diag(p))[order(q$pivot), , drop = FALSE] / scale
  list(Q = qr.Q(q), R = sweep(R, 2, scale, "*"), Rinv = Rinv, columns = colnames(X)[q$pivot[r <= tol * max(r)]],
       back = function(V) pm_sym(Rinv %*% tcrossprod(as.matrix(V), Rinv)))
}

pm_sym <- function(M) (M + t(M))/2          # (rounding: a symmetric matrix)

## Kenward-Roger F test of L beta = 0 (as pbkrtest::KRmodcomp(model, L)$test["Ftest", ]).
## L is first reduced to linearly independent rows (q = its rank), as
## pbkrtest does; a df that is not positive and finite stops
## (pm_kr_ddf_formula() in R/df-kr.R).
pm_kr_ftest <- function(model, L, PhiA = pm_vcov_kr(model)) {
  beta <- pm_coef(model)
  pm_kr_ftest_parts(L, beta[!is.na(beta)], pm_vcov(model), PhiA)
}
## The same from its pieces: coefficients, unadjusted covariance Phi, adjusted PhiA with attributes P and W (also used
## by contrastmeans() and pm_joint() of a predictmeans() result, R/df-basis.R)
pm_kr_ftest_parts <- function(L, beta, Phi, PhiA) {
  if (!is.matrix(L)) L <- matrix(L, nrow = 1)
  r <- qr(t(L))
  L <- L[r$pivot[seq_len(r$rank)], , drop = FALSE]
  Theta <- crossprod(L, solve(L %*% tcrossprod(Phi, L), L))
  W <- attr(PhiA, "W")
  A1 <- A2 <- 0
  # Theta Phi P_i Phi: from the pieces Phi P_i Phi when given (attribute "D", a result's basis in the space of the
  # means), else in the model's order of products
  D <- attr(PhiA, "D")
  P <- attr(PhiA, "P")
  ThetaPhi <- Theta %*% Phi
  u <- function(i) if (!is.null(D)) Theta %*% D[[i]] else ThetaPhi %*% P[[i]] %*% Phi
  n_g <- if (!is.null(D)) length(D) else length(P)
  for (ii in seq_len(n_g)) for (jj in ii:n_g) {
    e <- if (ii == jj) 1 else 2
    ui <- u(ii)
    uj <- u(jj)
    A1 <- A1 + e * W[ii, jj] * (sum(diag(ui)) * sum(diag(uj)))
    A2 <- A2 + e * W[ii, jj] * sum(ui * t(uj))
  }
  q <- nrow(L)
  ddf <- pm_kr_ddf_formula(A1, A2, q)$ddf
  F_scaling <- if (abs(ddf - 2) < 0.01 || is.infinite(ddf)) 1 else ddf * (1 - A2/q)/(ddf - 2)
  Wald <- pm_wald_quad(L, beta, PhiA)
  Fstat <- F_scaling * Wald/q
  c(stat = Fstat, ndf = q, ddf = ddf, F.scaling = F_scaling,
    p.value = stats::pf(Fstat, q, ddf, lower.tail = FALSE))
}

## The pieces Phi P_i Phi of Kenward-Roger's df and F test: attribute "D" of the adjusted covariance when given (a
## result's basis projected to the means, R/df-basis.R), else from its attribute "P".
pm_kr_D <- function(Phi, PhiA) {
  D <- attr(PhiA, "D")
  if (!is.null(D)) return(D)
  Phi <- as.matrix(Phi)
  lapply(attr(PhiA, "P"), function(Pi) Phi %*% as.matrix(Pi) %*% Phi)
}

## Is the observed (or average) information of the variance parameters
## positive definite? The one check for lmer (pm_vcov_kr()) and nlme
## (pm_vcov_kr_nlme()) models. FALSE, with a message, when an eigenvalue is
## not positive (of the information with a unit diagonal, pm_info_unit(): the
## parameters have different units): the fit is not at a clear maximum
## in some direction of the variance parameters (a flat or poorly identified
## likelihood), and its inverse is no covariance. The caller then uses
## 'then', which is positive definite (the expected information; dwreml's
## average information for its fits, R/adapter-dwreml.R).
pm_kr_info_check <- function(I, information, then = "the expected information (as \"KR-expected\")", tol = 1e-8) {
  if (!length(I)) return(TRUE)                                           # (every parameter known or at its bound)
  ev <- eigen(pm_info_unit(I)$I, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) > tol * max(abs(ev), 1e-300)) return(TRUE)
  message("Kenward-Roger: the ", information, " information of the variance parameters is not positive definite ",
          "(smallest eigenvalue ", format(min(ev), digits = 3), "); using ", then, ".")
  FALSE
}
