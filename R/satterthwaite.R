## Satterthwaite denominator df for lmer models, for many contrasts at once.
##
## Same computation as lmerTest (Kuznetsova et al., GPL >= 2): for a contrast
## l, df = 2 (l V l')^2 / (g' A g), where V = cov(beta), g = gradient of
## l V l' with respect to the variance parameters (theta, sigma) and A = their
## covariance (2 x inverse Hessian of the deviance). The ingredients are
## computed once per model by pm_satt_parts() and reused for every contrast.

pm_satt_parts <- function(model) {
  if (lme4::isREML(model) && !all(vapply(pm_mer_singular(model), is.null, NA))) {
    # a correlation of +-1: by the parameters without it (pm_mer_singular(), R/mer-cov.R), as Kenward-Roger
    V <- as.matrix(stats::vcov(model))
    A <- pm_vcov_kr(model)
    D <- if (!is.null(attr(A, "D"))) attr(A, "D") else lapply(attr(A, "P"), function(P) V %*% P %*% V)
    return(structure(list(vcov_beta = V, vcov_varpar = attr(A, "W"), Jac_list = lapply(D, function(d) -as.matrix(d))),
                     class = "pm_satt"))
  }
  vp <- pm_lmer_varpar(model)                 # (theta, sigma) and their covariance (R/varcomp.R)
  p <- length(lme4::fixef(model))
  # (exact when pm_lmer_varpar() could compute it, R/varpar-exact.R)
  Jac <- vp$Jac
  if (is.null(Jac)) {
    Jac <- pm_varpar_jac(vp, function(x) get_covbeta(x, vp$devfun))
    vp$devfun(vp$varpar[-length(vp$varpar)])  # leave the deviance function at the optimum
    if (!is.null(vp$basis)) Jac <- apply(Jac, 2, function(v) vp$basis$back(matrix(v, p)))
  }
  structure(list(vcov_beta = as.matrix(stats::vcov(model)),
                 vcov_varpar = vp$vcov_varpar,
                 Jac_list = lapply(seq_len(ncol(Jac)), function(i) array(Jac[, i], dim = c(p, p)))),
            class = "pm_satt")
}

## The joint F test of the rows of L (full row rank) by lmerTest's rule (contestMD): L V L' split into its
## eigen-directions, each with a Satterthwaite df nu_m, combined as E = sum(nu_m / (nu_m - 2)), df2 = 2E / (E - q).
## Used by pm_inference() and by tests of a predictmeans() result (R/df-basis.R).
pm_satt_ftest <- function(L, beta, parts) {
  q <- nrow(L)
  eg <- eigen(L %*% parts$vcov_beta %*% t(L), symmetric = TRUE)
  PtL <- crossprod(eg$vectors, L)
  Fv <- sum(drop(PtL %*% beta)^2/eg$values)/q
  c(F = Fv, ddf = pm_satt_joint_ddf(unname(pm_satt_ddf(PtL, parts))))
}

## df2 of the joint test from the df of its eigen-directions; infinite ones have E = 1
pm_satt_joint_ddf <- function(nu) {
  if (all(is.infinite(nu))) return(Inf)
  E <- sum(ifelse(is.infinite(nu), 1, nu/(nu - 2))[nu > 2])
  if (E > length(nu)) 2 * E/(E - length(nu)) else NA_real_
}

pm_satt_ddf <- function(L, parts) {
  if (!is.matrix(L)) L <- matrix(L, nrow = 1)
  if (!nrow(L)) return(stats::setNames(numeric(0), character(0)))    # (a term without coefficients)
  gam <- inherits(parts, "pm_gam_satt")
  grad <- if (gam) pm_gam_satt_dv(parts, L) else                                  # (R/gam-random-df.R)
    matrix(vapply(parts$Jac_list, function(J) rowSums((L %*% J) * L), numeric(nrow(L))), nrow = nrow(L))
  nz <- if (gam) which(colSums(is.na(L) | L != 0) > 0) else seq_len(ncol(L))
  var_con <- rowSums((L[, nz, drop = FALSE] %*% parts$vcov_beta[nz, nz, drop = FALSE]) * L[, nz, drop = FALSE])
  denom <- rowSums((grad %*% parts$vcov_varpar) * grad)
  df <- 2 * var_con^2/denom
  # (no estimated parameter in it, as in pm_kr_ddf_formula(); 'max_df': the fit's limit, R/gam-random-df.R)
  df[!is.na(var_con) & (var_con == 0 | (!is.na(df) & df > (if (gam) 1e6 else 1e10)))] <- Inf
  if (!is.null(parts$max_df)) df <- pmin(df, parts$max_df)
  stats::setNames(df, rownames(L))
}
