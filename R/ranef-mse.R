## se_ranef(): SEs and df of predictions L (beta, u) that allow for the estimated variance parameters. The rule, one for
## every class, is pm_mse_rule(); the derivatives it needs come from here (lmer, gaussian semireg and lme fits by REML)
## or from the sparse equations of the fit (dwreml, pm_dw_mse(), R/ranef-dwreml.R).
##
## C is the covariance of (beta_hat - beta, u_hat - u), (beta_hat, u_hat) = A y and B = [0; I] - A Z. For a parameter of
## the covariances G of the effects and R of the residuals (dG, dR its derivatives), with P y = V^-1 (y - X beta_hat):
##   dC = B dG B' + A dR A'                          (C is least at A, so the change of A does not count)
##   d (beta_hat, u_hat) = B dG Z'P y - A dR P y
## lmer: A = C T'R^-1, T = [X, Z], so A dR A' = C (T'R^-1 dR R^-1 T) C, and nothing has the size of the data.
## Checked against numerical derivatives and a closed form (test-se-ranef.R); coverage: dev/sim-ranef/.

## mse = var + 2 g: var is the prediction-error variance at the estimated parameters, g = d W d' the variance these add
## to the prediction (dt: its derivatives; W: their covariance; Kackar and Harville 1984), and var, at the estimates, is
## too small by g on average (Prasad and Rao 1990; the first-order Kenward-Roger rule, as for the means). g is at the
## observed data, not its expected value (as SAS describes for DDFM=KR): on average the same, but larger for the extreme
## effects, whose shrinkage matters most. df: Satterthwaite, 2 mse^2/Var(mse), its variance that of var (dv: its
## derivatives), at least 1 (a variance near 0).
pm_mse_rule <- function(var, dt, dv, W) {
  mse <- var + 2 * rowSums((dt %*% W) * dt)
  v <- rowSums((dv %*% W) * dv)
  df <- ifelse(v > 0, pmax(2 * mse^2/v, 1), Inf)
  df[df > 1e8] <- Inf                                                      # (the effects of a variance at 0: rounding)
  list(var = var, mse = mse, df = df)
}

## Why the variance parameters are taken as known in the SEs of this fit; NULL: they need not be
pm_ranef_known <- function(object, type) {
  if (type != "prediction") return("the prediction-error SEs (type = \"prediction\")")
  fit <- pm_fit(object)
  if (inherits(fit, "dwreml")) return(NULL)
  if (!inherits(fit, c("lmerMod", "lme")) || inherits(fit, "pm_pql")) {
    normal <- inherits(fit, "glmmTMB") && identical(stats::family(fit)$family, "gaussian")
    return(structure("a fit by lmer, lme, dwreml or a gaussian semireg() (lme4)",
                     advice = if (normal) "a glmmTMB fit: lmer() or semireg() by REML allows for it"))
  }
  reml <- if (inherits(fit, "lme")) !identical(fit$method, "ML") else lme4::isREML(fit)
  if (!reml) structure("a fit by REML; this one is by ML", advice = "the fit is by ML: fit it by REML")
}

## Advice: a correlation of an lmer fit at its bound, known in the SEs (pm_mer_singular(), pm_mer_known())
pm_ranef_cor_advice <- function(fit) {
  if (!inherits(fit, "lmerMod")) return(NULL)
  cov <- pm_mer_cov(fit)
  one <- !vapply(pm_mer_singular(fit, cov), is.null, NA)
  if (pm_mer_has_rho(cov)) {
    known <- pm_mer_known(fit, cov)
    term <- rep(seq_along(cov), vapply(cov, function(tm) {
      if (tm$code == "us") tm$nc * (tm$nc + 1L) %/% 2L else sum(!duplicated(tm$sd)) + length(tm$rho)
    }, 1L))
    rho <- unlist(lapply(cov, function(tm) {
      if (tm$code == "us") rep(FALSE, tm$nc * (tm$nc + 1L) %/% 2L) else
        rep(c(FALSE, TRUE), c(sum(!duplicated(tm$sd)), length(tm$rho)))
    }))
    one[unique(term[rho & known %in% TRUE])] <- TRUE
  }
  if (!any(one)) return(NULL)
  pm_advice("correlation_at_bound", paste0(
    "A correlation between the random effects of ", paste0("'", unique(names(lme4::getME(fit, "cnms"))[one]), "'",
                                                          collapse = ", "),
    " is estimated at its bound (+-1) and counts as known: the SEs do not allow for it. The data hold too little on ",
    "it; a simpler random term (without the correlation, or without the slope) may do."), "caution")
}

## The function (rows, K) that gives SEs and df of the effects 'rows', plus K beta when given; rc: pm_ranef_cov()
pm_ranef_adjuster <- function(object, rc) {
  if (!is.null(rc$blup)) return(function(rows, K = NULL) pm_dw_ranef_se(object, rc$blup, rows, K))
  mv <- tryCatch(rc$moves(), error = function(e) conditionMessage(e))
  if (is.character(mv)) return(function(rows, K = NULL) list(adjusted = FALSE, why = mv))
  function(rows, K = NULL) {
    r <- pm_ranef_mse(mv, rc$V, rows, K)
    list(se = sqrt(r$mse), df = r$df, adjusted = TRUE)
  }
}

## mv: W; J, with B = [0; I] - base J; base(K, rows, LC): the rows of L A (lme) or L C (lmer); par: for each parameter
## its side ("G", "R"), S and h, with F = B or base: d var = diag(F S F'), d t = F h ("scale": it multiplies C)
pm_ranef_mse <- function(mv, V, rows, K = NULL) {
  p <- nrow(V) - ncol(mv$J)
  if (is.null(K)) K <- matrix(0, length(rows), p)
  part <- lapply(pm_dw_columns(length(rows)), function(k) {                       # (500 rows at a time)
    i <- rows[k]
    Kk <- as.matrix(K[k, , drop = FALSE])
    LC <- Kk %*% V[seq_len(p), , drop = FALSE] + V[p + i, , drop = FALSE]
    var <- pmax(rowSums(LC[, seq_len(p), drop = FALSE] * Kk) + LC[cbind(seq_along(i), p + i)], 0)
    f <- list(R = mv$base(Kk, i, LC))
    f$G <- -as.matrix(f$R %*% mv$J)
    f$G[cbind(seq_along(i), i)] <- f$G[cbind(seq_along(i), i)] + 1
    d <- lapply(mv$par, function(a) {
      if (a$on == "scale") return(list(t = 0 * var, v = 2 * var))
      list(t = as.vector(f[[a$on]] %*% a$h), v = rowSums(as.matrix(f[[a$on]] %*% a$S) * f[[a$on]]))
    })
    list(var = var, dt = vapply(d, `[[`, var, "t"), dv = vapply(d, `[[`, var, "v"))
  })
  bind <- function(what) do.call(rbind, lapply(part, function(z) matrix(z[[what]], ncol = length(mv$par))))
  pm_mse_rule(unlist(lapply(part, `[[`, "var")), bind("dt"), bind("dv"), mv$W)
}

## lmer fits: the parameters are the (co)variances of pm_vcov_kr() (R/kr.R), the residual variance last
pm_ranef_moves_mer <- function(model, beta, u) {
  X <- lme4::getME(model, "X")
  Z <- lme4::getME(model, "Z")
  w <- stats::weights(model)
  s2 <- stats::sigma(model)^2
  z <- ncol(X) + seq_len(ncol(Z))
  W <- attr(pm_vcov_kr(model), "W")
  T <- cbind(methods::as(X, "CsparseMatrix"), Z)
  H <- Matrix::crossprod(T * w, T)/s2                                             # T'R^-1 T
  e <- lme4::getME(model, "y") - lme4::getME(model, "offset") - as.vector(T %*% c(beta, u))
  s <- as.vector(Matrix::crossprod(T, w * e))/s2                                  # T'P y (0 for X)
  par <- lapply(pm_mer_dG(model), function(E) list(on = "G", S = E, h = as.vector(E %*% s[z])))
  list(W = W, J = H[, z, drop = FALSE], base = function(K, rows, LC) LC,
       par = c(par, list(list(on = "R", S = H/s2, h = -s/s2))))
}

## lme fits: the parameters of nlme (coef(modelStruct), log sigma), with their covariance from pm_vcov_kr_nlme(); R:
## pm_nlme_reml(); ViX, ViZG (V^-1 X, V^-1 Z G), C11, C12: of pm_ranef_cov.lme(), in the basis of R
pm_ranef_moves_lme <- function(model, R, Z, ViX, ViZG, C11, C12) {
  Zs <- attr(R$Srel, "Zs")
  comp <- attr(R$Srel, "layout")$comp
  if (any(comp == "other")) stop("the parameters of its random effects and of its residuals could not be told apart")
  pt <- pm_nlme_parts(R)
  W <- attr(pm_vcov_kr_nlme(model, R = R, pt = pt), "W")
  s <- as.vector(Matrix::crossprod(Z, pt$Py))
  th <- R$th0[-R$k]
  D <- function(th) attr(R$Srel, "pieces")(th, "D")$D
  par <- lapply(seq_along(comp), function(i) {
    if (!startsWith(comp[i], "re:")) return(list(on = "R", S = pt$G[[i]], h = -as.vector(pt$a[[i]])))
    E <- Matrix::bdiag(lapply(names(Zs), function(lv) {
      d <- if (comp[i] == paste0("re:", lv)) pm_fd_d1(function(t) D(t)[[lv]], th, i) else 0 * D(th)[[lv]]
      Matrix::kronecker(Zs[[lv]]$I, Matrix::Matrix(d, sparse = TRUE))
    })) * model$sigma^2
    list(on = "G", S = E, h = as.vector(E %*% s))
  })
  A1 <- rbind(if (is.null(R$basis)) C11 else R$basis$Rinv %*% C11, t(C12))        # A = A1 X'V^-1 + [0; G Z'V^-1]
  p <- ncol(ViX)
  list(W = W, J = Z, par = c(par, list(list(on = "scale"))), base = function(K, rows, LC) {
    A1k <- K %*% A1[seq_len(p), , drop = FALSE] + A1[p + rows, , drop = FALSE]
    tcrossprod(A1k, ViX) + as.matrix(Matrix::t(ViZG[, rows, drop = FALSE]))
  })
}
