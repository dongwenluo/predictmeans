## Covariance structures of the random terms of an lme4 fit: which variance parameters each term has. lme4 >= 2.0 fits
## diag(), cs() and ar1() terms beside the plain bar (us()), with one SD for all components (hom = TRUE) or one each.
## Before 2026-12-24 every term was read as unstructured: 3 Kenward-Roger df for a diag() slope where (x || g) has 12,
## and varcomp() rows of NA. Used by Kenward-Roger (R/kr.R), Satterthwaite and varcomp() (R/varcomp.R), the zero rule
## (R/re-terms.R), the tests of components (R/vc-test.R) and pm_equation().

## One list per term: code (glmmTMB's names: "us", "diag", "homdiag", "cs", "homcs", "hetar1", "ar1"), nc (components),
## par (its places in lme4's parameters, pm_mer_par()), sd (the place of each component's SD; NULL for "us"), rho (the
## place of the correlation, or NULL) and lower (the correlation's lower bound; the upper one is 1).
pm_mer_cov <- function(model) {
  pm_mer_finite(model)
  nc <- lengths(lme4::getME(model, "cnms"), use.names = FALSE)
  covs <- attr(model, "reCovs")                               # (NULL: fitted by lme4 < 2.0, all unstructured)
  codes <- list(us = c("us", "us"), diag = c("diag", "homdiag"), cs = c("cs", "homcs"), ar1 = c("hetar1", "ar1"))
  at <- 0L
  lapply(seq_along(nc), function(k) {
    n <- nc[k]
    kind <- if (is.null(covs) || n == 1) "us" else sub("^Covariance[.]", "", class(covs[[k]])[1])
    if (is.null(codes[[kind]])) {
      stop("The covariance structure ", kind, "() of a random term is not supported by predictmeans.", call. = FALSE)
    }
    hom <- kind != "us" && isTRUE(covs[[k]]@hom)
    n_sd <- if (hom) 1L else n
    n_par <- if (kind == "us") (n * (n + 1L)) %/% 2L else n_sd + (kind %in% c("cs", "ar1"))
    par <- at + seq_len(n_par)
    at <<- at + n_par
    list(code = codes[[kind]][1 + hom], nc = n, par = par, sd = if (kind != "us") rep_len(par[seq_len(n_sd)], n),
         rho = if (kind %in% c("cs", "ar1")) par[n_par],
         lower = if (kind == "cs") -1 / (n - 1) else if (kind == "ar1") -1)
  })
}

## lme4 2.1 loses a cs() fit whose correlation comes near 1: every coefficient and sigma are NaN.
pm_mer_finite <- function(model) {
  if (anyNA(model@beta) || is.nan(stats::sigma(model))) {
    pm_adapter_stop("This lme4 fit has no estimates (NaN), so nothing can be computed from it. lme4 does this when ",
                    "the correlation of a cs() term comes near 1: write the term without cs(), e.g. (1 | g) for equal ",
                    "effects of all levels in a group, or (0 + f | g).")
  }
}

## Does a term have a correlation parameter (cs(), ar1())? Only then lme4's parameters are not its theta.
pm_mer_has_rho <- function(cov) !all(vapply(cov, function(tm) is.null(tm$rho), NA))

## lme4's parameters at the fit: the relative covariance factor (theta) of "us" terms, relative SDs and correlations of
## the others.
pm_mer_par <- function(model, cov = pm_mer_cov(model)) {
  if (!pm_mer_has_rho(cov)) return(unname(lme4::getME(model, "theta")))
  unname(model@optinfo$val[seq_len(sum(lengths(lapply(cov, `[[`, "par"))))])
}

## The bounds of these parameters: list(lower, upper).
pm_mer_bounds <- function(cov) {
  one <- function(tm) {
    if (tm$code != "us") return(c(rep(0, length(unique(tm$sd))), tm$lower))
    ifelse(seq_along(tm$par) %in% cumsum(c(1, rev(seq_len(tm$nc))[-tm$nc])), 0, -Inf)
  }
  list(lower = unlist(lapply(cov, one)),
       upper = unlist(lapply(cov, function(tm) replace(rep(Inf, length(tm$par)), tm$par %in% tm$rho, 1))))
}

## The correlation matrix of a cs() or ar1() term at rho, or its first or second derivative in rho.
pm_mer_cor <- function(code, rho, nc, deriv = 0) {
  lag <- abs(outer(seq_len(nc), seq_len(nc), "-"))
  if (!grepl("ar1", code)) lag <- pmin(lag, 1)
  times <- switch(deriv + 1, 1, lag, lag * (lag - 1))
  times * rho^pmax(lag - deriv, 0)
}

## The covariance matrices of the terms, relative to sigma^2, at the parameters 'par'.
pm_mer_mats <- function(par, cov) {
  lapply(cov, function(tm) {
    if (tm$code == "us") {
      Tk <- matrix(0, tm$nc, tm$nc)
      Tk[lower.tri(Tk, diag = TRUE)] <- par[tm$par]
      return(tcrossprod(Tk))
    }
    sd <- par[tm$sd]
    outer(sd, sd) * (if (is.null(tm$rho)) diag(tm$nc) else pm_mer_cor(tm$code, par[tm$rho], tm$nc))
  })
}

## VarCorr() of an lme4 fit, the matrices of cs() and ar1() terms from their parameters (lme4: NA when an SD is 0).
pm_mer_varcorr <- function(model, cov = pm_mer_cov(model)) {
  vc <- lme4::VarCorr(model)
  rho <- which(!vapply(cov, function(tm) is.null(tm$rho), NA))
  mats <- if (length(rho)) pm_mer_mats(pm_mer_par(model, cov), cov)
  for (k in rho) vc[[k]] <- structure(mats[[k]] * pm_mer_scale(model, vc)^2, dimnames = dimnames(vc[[k]]))
  vc
}

## What lme4 multiplies Lambda by for the random effects, Var(b) = s^2 Lambda Lambda': sigma for lmer fits; for glmer
## fits 1, also with a dispersion (Gamma; since lme4 2.0 VarCorr() says so in "useSc", before it took sigma there).
pm_mer_scale <- function(model, vc = lme4::VarCorr(model)) {
  if (isTRUE(as.logical(attr(vc, "useSc")))) attr(vc, "sc") else 1
}

## A function of 'par' that gives lme4's theta, for a deviance function that takes theta. (lme4's own gives NaN for cs()
## at correlation 1.)
pm_mer_theta_fun <- function(model, cov = pm_mer_cov(model)) {
  Lt <- lme4::getME(model, "Lambdat")
  Lt@x <- as.numeric(lme4::getME(model, "Lind"))
  Gp <- lme4::getME(model, "Gp")
  # the elements of theta in the lower triangle of a term's factor
  ind <- lapply(seq_along(cov), function(k) {
    j <- Gp[k] + seq_len(cov[[k]]$nc)
    t(as.matrix(Lt[j, j, drop = FALSE]))
  })
  theta <- unname(lme4::getME(model, "theta"))
  function(par) {
    for (k in seq_along(cov)) {
      tm <- cov[[k]]
      put <- ind[[k]] > 0
      theta[ind[[k]][put]] <- if (is.null(tm$rho)) par[tm$par][ind[[k]][put] - min(ind[[k]][put]) + 1] else
        (par[tm$sd] * pm_chol_lower(pm_mer_cor(tm$code, par[tm$rho], tm$nc)))[put]
    }
    theta
  }
}

## The variance parameters of the fit in varcomp()'s order (by term; the lower triangle by column of a "us" term, else
## the variance(s) and the correlation), without the residual variance: per parameter its term, its type ("var", "cov",
## "cor") and the derivative E of the term's covariance matrix (absolute scale), which is all Kenward-Roger needs;
## 'second': the second derivatives that are not 0 (r, s: the parameters, E), for the observed information; 'known': the
## parameters at a bound. A singular "us" term (a correlation of +-1) has other parameters, pm_mer_singular(): 'rows'
## gives the derivatives of varcomp()'s rows by them (NULL: they are the rows).
pm_mer_deriv <- function(model, cov = pm_mer_cov(model)) {
  par <- pm_mer_par(model, cov)
  s2 <- stats::sigma(model)^2
  first <- second <- list()
  sing <- pm_mer_singular(model, cov)
  known <- !(pm_mer_known(model, cov) %in% FALSE)
  rows <- if (!all(vapply(sing, is.null, NA))) diag(length(known))
  for (k in seq_along(cov)) {
    tm <- cov[[k]]
    n <- tm$nc
    n0 <- length(first)
    add <- function(type, E) first[[length(first) + 1L]] <<- list(term = k, type = type, E = E)
    add2 <- function(r, s, E) second[[length(second) + 1L]] <<- list(term = k, r = n0 + r, s = n0 + s, E = E)
    unit <- function(i, j) {
      E <- matrix(0, n, n)
      E[i, j] <- E[j, i] <- 1
      E
    }
    if (tm$code == "us") {
      B <- sing[[k]]$B
      for (i in seq_len(n)) for (j in i:n) {
        add(if (i == j) "var" else "cov", if (is.null(B)) unit(i, j) else B %*% unit(i, j) %*% t(B))
      }
      if (is.null(B)) next
      low <- lower.tri(diag(n), diag = TRUE)
      at <- function(i, j) match(TRUE, unit(i, j)[low] == 1)
      here <- n0 + seq_len(sum(low))
      rows[here, here] <- vapply(first[here], function(d) d$E[low], numeric(sum(low)))
      free <- sing[[k]]$free
      left <- sing[[k]]$null
      known[here] <- outer(free | left, free | left, "&")[low] == FALSE | outer(left, left, "&")[low]
      # what a covariance of a direction with variance and one without adds to the latter's: m_ab m_ad / m_aa
      for (a in which(free)) for (b in which(left)) for (d in which(left)) if (b <= d) {
        add2(at(a, b), at(a, d), B %*% (unit(b, d) * (1 + (b == d))) %*% t(B) / sing[[k]]$values[a])
      }
      next
    }
    hom <- length(unique(tm$sd)) == 1L
    R <- if (is.null(tm$rho)) diag(n) else pm_mer_cor(tm$code, par[tm$rho], n)
    if (hom) add("var", R) else {
      v <- s2 * par[tm$sd]^2
      G <- outer(sqrt(v), sqrt(v)) * R
      # d G / d v_i: 1 at (i, i), G_ij / (2 v_i) beside it (0 for a variance at 0, which is left out)
      half <- function(M, i) {
        E <- matrix(0, n, n)
        if (v[i] > 0) E[i, -i] <- E[-i, i] <- M[i, -i] / (2 * v[i])
        E
      }
      for (i in seq_len(n)) add("var", half(G, i) + unit(i, i))
    }
    if (is.null(tm$rho)) next
    R1 <- pm_mer_cor(tm$code, par[tm$rho], n, 1)
    R2 <- pm_mer_cor(tm$code, par[tm$rho], n, 2)
    SS <- outer(par[tm$sd], par[tm$sd]) * s2
    add("cor", SS * R1)
    m <- length(first) - n0                                   # (the correlation, the term's last parameter)
    if (hom) add2(1, m, R1) else for (i in seq_len(n)) {
      add2(i, m, half(SS * R1, i))
      if (v[i] > 0) for (j in i:n) if (v[j] > 0) {
        add2(i, j, if (i == j) -half(G, i) / (2 * v[i]) else unit(i, j) * G[i, j] / (4 * v[i] * v[j]))
      }
    }
    if (any(R2 != 0)) add2(m, m, SS * R2)
  }
  list(first = first, second = second, known = known, rows = rows)
}

## An unstructured term whose covariance matrix is singular though its variances are not 0: a correlation of +-1. It is
## at a bound, like a variance at 0: the criterion is not flat there, so its derivatives by the (co)variances gave
## nonsense (0.005 Kenward-Roger df where 17 are right). Its parameters are then those of the matrices with as many
## independent directions as the estimate has: G = B M B', B the directions (eigenvectors on the scale of an
## observation), M their (co)variances relative to the residual variance: those between directions without variance
## ('null', by the rule for a variance at 0, pm_lmm_zero()) are known, 0. NULL for the other terms. 'free', 'null': the
## columns of B; a component with variance 0 is in neither.
pm_mer_singular <- function(model, cov = pm_mer_cov(model)) {
  us <- vapply(cov, function(tm) tm$code == "us" && tm$nc > 1, NA)
  out <- vector("list", length(cov))
  if (!any(us)) return(out)
  par <- pm_mer_par(model, cov)
  zero <- unname(pm_re_zero(model))
  start <- cumsum(c(0, vapply(cov, `[[`, 1, "nc")))
  G <- pm_mer_mats(par, cov)
  cnms <- lme4::getME(model, "cnms")
  ms <- pm_re_ms(model)
  for (k in which(us)) {
    tm <- cov[[k]]
    on <- which(!zero[start[k] + seq_len(tm$nc)] & diag(G[[k]]) > 0)
    if (length(on) < 2) next
    one <- 1 / sqrt(pm_re_ms_of(ms, paste(names(cnms)[k], cnms[[k]], sep = "."))[on])
    e <- eigen(G[[k]][on, on] / outer(one, one), symmetric = TRUE)
    # the parameters with direction i and those after it without variance
    at0 <- function(par, i) {
      v <- e$vectors[, seq_len(i - 1), drop = FALSE] * one
      M <- matrix(0, tm$nc, tm$nc)
      M[on, on] <- v %*% (e$values[seq_len(i - 1)] * t(v))
      sd <- replace(sqrt(diag(M)), diag(M) <= 0, 1)
      replace(par, tm$par, (sd * pm_chol_lower(M / outer(sd, sd)))[lower.tri(M, diag = TRUE)])
    }
    null <- pm_lmm_zero(model, pmax(e$values, 0), par, at0)
    if (!any(null)) next
    B <- diag(tm$nc)
    B[on, on] <- stats::sigma(model) * one * e$vectors
    put <- function(x, other) replace(rep(other, tm$nc), on, x)
    out[[k]] <- list(B = B, free = put(!null, FALSE), null = put(null, FALSE), values = put(e$values, 0))
  }
  out
}

## Per variance parameter of pm_mer_deriv(): is it at its bound, so taken as known (as SAS)? A variance at 0 and every
## covariance with it; a correlation at +-1 (or at the lower bound of cs()). NA: a correlation without two variances
## above 0, which has no value.
pm_mer_known <- function(model, cov = pm_mer_cov(model)) {
  zero <- unname(pm_re_zero(model))
  at_bound <- if (pm_mer_has_rho(cov)) pm_theta_zero(model)
  start <- cumsum(c(0, vapply(cov, `[[`, 1, "nc")))
  unlist(lapply(seq_along(cov), function(k) {
    tm <- cov[[k]]
    z <- zero[start[k] + seq_len(tm$nc)]
    if (tm$code == "us") return(outer(z, z, "|")[lower.tri(diag(tm$nc), diag = TRUE)])
    c(z[!duplicated(tm$sd)], if (!is.null(tm$rho)) if (sum(!z) < 2) NA else at_bound[tm$rho])
  }))
}

## The parameters of pm_mer_par() as numerical derivatives need them: varpar, size (pm_theta_size()), shift (what to
## subtract, as the steps are a tenth of a parameter: a correlation is measured from the bound beyond which there is no
## fit) and known, the parameters at a bound where the deviance is not flat: the SDs at 0 and the correlation of a cs()
## or ar1() term, and the elements of a variance at 0 in a "us" term. Those are set to 0, the rest of the factor made to
## fit: lme4 leaves a factor with one parameter too many, (0, a; 0, b) with a^2 + b^2 the other variance. (A correlation
## of +-1 has a diagonal element at 0: its derivative is 0.)
pm_mer_varpar <- function(model, cov = pm_mer_cov(model)) {
  par <- pm_mer_par(model, cov)
  known <- logical(length(par))
  shift <- numeric(length(par))
  zero <- if (any(vapply(cov, `[[`, 1, "nc") > 1)) pm_theta_zero(model) else known
  var0 <- if (any(zero)) unname(pm_re_zero(model))
  start <- cumsum(c(0, vapply(cov, `[[`, 1, "nc")))
  for (k in seq_along(cov)) {
    tm <- cov[[k]]
    n <- tm$nc
    if (tm$code == "us" && n > 1 && any(zero[tm$par])) {
      z <- var0[start[k] + seq_len(n)]
      if (!any(z) || all(z)) next
      Tk <- matrix(0, n, n)
      low <- lower.tri(Tk, diag = TRUE)
      Tk[low] <- par[tm$par]
      Tk[z, ] <- 0
      sd <- sqrt(rowSums(Tk^2))
      par[tm$par] <- (sd * pm_chol_lower(tcrossprod(Tk / ifelse(z, 1, sd))))[low]
      known[tm$par] <- outer(z, z, "|")[low]
    } else if (!is.null(tm$rho)) {
      known[tm$par] <- zero[tm$par]
      if (sum(!zero[tm$sd]) < 2) known[tm$rho] <- TRUE
      rho <- par[tm$rho]
      shift[tm$rho] <- rho - min(rho - tm$lower, 1 - rho, 0.5)
    }
  }
  list(varpar = par, size = pm_theta_size(model, cov), shift = shift, known = known)
}

## Can the random terms of the lme4 fit m1 give every covariance that those of m0 can (permlmer())? Terms of one
## grouping factor: the row covariates of m0's terms must be combinations A of those of a term of m1, and A G A' must
## have that term's structure for a covariance G of m0's structure with values of no special kind.
pm_mer_nested <- function(m0, m1) {
  terms <- function(m) {
    cov <- pm_mer_cov(m)
    par <- unlist(lapply(cov, function(tm) if (tm$code == "us") {
      0.3 + sqrt(seq_along(tm$par)) / 3                       # (a lower triangle with a positive diagonal)
    } else c(0.5 + sqrt(seq_len(length(tm$par) - !is.null(tm$rho))) / 2, if (!is.null(tm$rho)) 0.37)))
    list(X = lme4::getME(m, "mmList"), G = pm_mer_mats(par, cov), code = vapply(cov, `[[`, "", "code"),
         group = names(lme4::getME(m, "cnms")))
  }
  t0 <- terms(m0)
  t1 <- terms(m1)
  near0 <- function(x, size) all(abs(x) <= 1e-8 * size)
  fits <- function(i, j) {                                    # m0's terms i together in m1's term j
    X1 <- t1$X[[j]]
    q1 <- qr(X1)
    X0 <- do.call(cbind, t0$X[i])
    if (q1$rank < ncol(X1) || !near0(qr.resid(q1, X0), max(abs(X0)))) return(FALSE)
    A <- qr.coef(q1, X0)
    G <- A %*% as.matrix(Matrix::bdiag(t0$G[i])) %*% t(A)
    v <- diag(G)
    code <- t1$code[j]
    if (code == "us") return(TRUE)
    if (code %in% c("homdiag", "homcs", "ar1") && !near0(v - v[1], max(v))) return(FALSE)
    if (code %in% c("diag", "homdiag")) return(near0(G - diag(v, length(v)), max(v)))
    on <- v > 1e-8 * max(v)                                   # (a variance of 0 leaves its correlations free)
    if (sum(on) < 2) return(TRUE)
    lag <- abs(outer(which(on), which(on), "-"))
    if (code %in% c("cs", "homcs")) lag <- pmin(lag, 1)
    R <- stats::cov2cor(G[on, on, drop = FALSE])
    near <- which(lag == min(lag[lag > 0]), arr.ind = TRUE)[1, , drop = FALSE]
    rho <- sign(R[near]) * abs(R[near])^(1 / lag[near])
    near0(R - rho^lag, 1)
  }
  all(vapply(unique(t0$group), function(g) {
    i <- which(t0$group == g)
    j <- which(t1$group == g)
    if (!length(j)) return(FALSE)
    # every way to put m0's terms of this group into m1's
    any(apply(expand.grid(rep(list(j), length(i))), 1, function(to) {
      all(vapply(split(i, to), function(ii) fits(ii, to[match(ii[1], i)]), NA))
    }))
  }, NA))
}
