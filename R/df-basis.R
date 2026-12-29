## Contrasts and joint tests of a predictmeans() result without the model (C1, dev/review-competitive-2026-12-22.md).
##
## A result keeps what the model's df rule needs, in coefficient space (p x p per variance parameter), or in the space of
## the means (m x m) when there are fewer means than coefficients (whatever the
## number of data rows or means): K (the means' rows, m x p), the coefficients, Phi (the unadjusted covariance) and
##   KR             PhiA with its attributes P (dPhi pieces) and W: pm_kr_ddf() and pm_kr_ftest_parts()
##   Satterthwaite  lmerTest's pieces (class pm_satt): pm_satt_ddf() and pm_satt_ftest()
##   inner-outer    the df of each coefficient (GLMMs): pm_io_row_df()
##   several responses  the residual (co)variances and (X'X)^-1: pm_mv_df() and pm_mv_ftest()
##   one df         the df of every row (residual, asymptotic, containment of the term, the user's df)
## A contrast C of the means is L = C K, so its df are those of the same functions the model path calls: exact. Other
## rules (a class's own df, permutation, posterior draws), or pieces over 'max_size' numbers: NULL, and
## contrastmeans(result) asks for the model; never z tests in its place. The covariance of the means is the result's
## own (vcov(result)).
pm_df_basis <- function(inf, K, model, means_df, terms, Df_user = NULL, perm = FALSE, max_size = 5e5) {
  if (perm || is.null(inf) || !inherits(inf, "pm_inference") || is.null(inf$mp$vcov)) return(NULL)
  K <- as.matrix(K)
  p <- length(inf$mp$coef)
  if (anyNA(K) || ncol(K) != p || anyNA(inf$mp$coef)) return(NULL)
  va <- inf$vcov_adj
  kr <- identical(inf$df_type, "Kenward-Roger") && !is.null(attr(va, "P"))
  # Phi: the unadjusted covariance (Kenward-Roger's pieces and joint F tests use it): the model's own when the
  # result's is Kenward-Roger adjusted or for KR df, else the one the result used (a gam's unconditional one, ...)
  adj <- isTRUE(inf$vcov_adjust) || kr
  Phi <- if (adj) tryCatch(as.matrix(stats::vcov(model)), error = function(e) NULL) else as.matrix(inf$mp$vcov)
  if (is.null(Phi) || !identical(dim(Phi), c(p, p))) return(NULL)
  out <- list(K = K, beta = unname(inf$mp$coef), Phi = Phi, user_vcov = !is.null(inf$vcov_label),
              kind = tryCatch(pm_contrast_kind(model, matrix(0, 1, 1)), error = function(e) NULL))
  # Kenward-Roger and Satterthwaite pieces in the space of the means when there are fewer means than coefficients
  # (r m^2 numbers instead of r p^2; the same df: every piece is a quadratic form in L = C K)
  m <- nrow(K)
  means_space <- m < p
  if (!is.null(Df_user)) {
    out$type <- "one"
    out$df <- as.numeric(Df_user)[1]
  } else if (!isTRUE(inf$per_row)) {
    d <- unique(means_df[!is.na(means_df)])
    if (length(d) != 1) return(NULL)
    out$type <- "one"
    out$df <- d
  } else if (inherits(model, "pm_mvfit")) {          # several responses (R/multi-response.R)
    out$type <- "mv"
    out$mv <- model$parts$mlm
  } else if (!is.null(inf$io)) {
    out$type <- "io"
    out$io <- inf$io
    out$coef_names <- names(inf$mp$coef)
    out$terms <- terms
  } else if (kr) {
    P <- attr(va, "P")
    D <- attr(va, "D")                         # (nearly collinear columns: pm_x_basis(), R/kr.R)
    out$type <- "KR"
    if (means_space) {
      # Kenward-Roger needs only L Phi L', L Phi P_i Phi L', L PhiA L' and L beta: with L = C K, the m x m pieces
      KPhi <- K %*% Phi
      if (length(P) * m * m > max_size) return(NULL)
      out$PhiA <- structure(K %*% tcrossprod(as.matrix(va), K), W = as.matrix(attr(va, "W")),
                            D = if (is.null(D)) lapply(P, function(Pi) KPhi %*% tcrossprod(as.matrix(Pi), KPhi)) else
                              lapply(D, function(Di) K %*% tcrossprod(Di, K)))
    } else {
      if (length(P) * p * p > max_size) return(NULL)
      out$PhiA <- structure(as.matrix(va), P = lapply(P, as.matrix), W = as.matrix(attr(va, "W")), D = D)
    }
  } else if (identical(inf$df_type, "Satterthwaite") && inherits(va, "pm_satt")) {
    out$type <- "S"
    if (means_space) {
      if (nrow(va$vcov_varpar) * m * m > max_size) return(NULL)
      kk <- function(M) K %*% tcrossprod(as.matrix(M), K)
      out$satt <- structure(list(vcov_beta = kk(va$vcov_beta),
                                 Jac_list = if (inherits(va, "pm_gam_satt")) pm_gam_satt_dv(va, K, full = TRUE) else
                                   lapply(va$Jac_list, kk),
                                 vcov_varpar = va$vcov_varpar), class = "pm_satt")
      out$satt$max_df <- va$max_df
    } else {
      if (nrow(va$vcov_varpar) * p * p > max_size) return(NULL)
      out$satt <- va
    }
  } else {
    return(NULL)
  }
  # the pieces must give the result's own df of a mean: else (a fallback taken inside the model's df, e.g.
  # Kenward-Roger to Satterthwaite) they are not kept
  if (out$type %in% c("KR", "S") && means_space) {
    out$space <- "means"
    out$Phi <- K %*% tcrossprod(Phi, K)
    out$beta_m <- drop(K %*% out$beta)
  }
  if (out$type != "one") {
    k <- which(!is.na(means_df))[1]
    d <- if (!is.na(k)) tryCatch(pm_basis_df(out, diag(nrow(K))[k, , drop = FALSE]), error = function(e) NULL)
    # (both Inf: every variance estimated at 0 in a fit with a known scale, z tests)
    if (is.null(d) || !isTRUE(d == means_df[k] || abs(d - means_df[k]) <= 1e-8 * max(1, abs(means_df[k])))) return(NULL)
  }
  out
}

## What the contrasts of a result need on the response scale: 'd', the derivatives of the back-transformation at the
## means (the response means' gradient is d K: covariance and df from the basis itself), or, for averages of
## back-transformed cells (average = "response"), their covariance V and a basis of their own gradient. 'work': the
## working scale of the means' limits (R/response-limits.R). NULL without a response scale.
pm_basis_response <- function(e, m, o, bs) {
  if (is.null(m$means$response)) return(NULL)
  w <- m$work
  out <- list(work = if (!is.null(w)) list(m = w$m[o], s = w$s[o], h = w$h, v = w$v[o], method = w$method, d = w$d[o]))
  if (is.null(m$grad)) {
    if (is.null(m$deriv)) return(NULL)
    d <- rep_len(as.vector(m$deriv), nrow(m$means))[o]
    d[!is.finite(d)] <- 0                                # (separated means: no response SE, their contrasts are NA)
    return(c(out, list(d = d)))
  }
  J <- m$grad[o, , drop = FALSE]
  J[!is.finite(J)] <- 0
  out$V <- J %*% tcrossprod(as.matrix(m$grad_vcov), J)
  out$basis <- if (identical(bs$type, "one")) bs else if (ncol(J) == length(e$inf$mp$coef))
    tryCatch(pm_df_basis(e$inf, J, e$model, as.numeric(e$inf$df(J, e$modelterm)), e$modelterm), error = function(e) NULL)
  out
}

## df of each row of C (contrasts of the means) from a basis: the model's df functions on L = C K
pm_basis_df <- function(bs, C) {
  if (identical(bs$type, "semireg")) return(pm_sr_means_df(bs, C))          # (R/semireg-basis.R)
  L <- if (identical(bs$space, "means")) rbind(C) else rbind(C) %*% bs$K
  switch(bs$type, one = rep(bs$df, nrow(L)), io = as.numeric(pm_io_row_df(bs$io, bs$coef_names, L, bs$terms)), KR = as.numeric(pm_kr_ddf(L, bs$Phi, bs$PhiA)),
         S = as.numeric(pm_satt_ddf(L, bs$satt)), mv = pm_mv_df(L, bs$mv))
}

## Contrasts C of a result's means b (covariance V): estimate, SE, correlation 'R', df and 'cr' (contrasts on common
## cells: none, such results stop in pm_result_basis()). One place for every class; semireg() fits have a rule for each
## contrast (Kenward-Roger where the smooths cancel) and common cells: pm_sr_contrasts() (R/semireg-basis.R).
pm_basis_contrasts <- function(bs, C, b, V, settings) {
  if (bs$type == "semireg") return(pm_sr_contrasts(bs, C, b, V))
  vc <- C %*% tcrossprod(V, C)
  se <- sqrt(diag(vc))
  no <- rep(FALSE, nrow(C))
  list(est = C %*% b, se = se, R = as.matrix(vc / tcrossprod(se)), df = pm_basis_df(bs, C),
       cr = list(sub = no, na = no, over = rep(NA_character_, nrow(C))), label = settings$df_method,
       adjusted = isTRUE(settings$vcov_adjust))
}

## The joint tests of a result, one for each set of contrasts: c(df1, df2, F, p) in rows, attributes "over" and "label"
pm_basis_joint <- function(bs, sets, V, settings) {
  if (bs$type == "semireg") return(pm_sr_joint(bs, sets, V))
  structure(t(vapply(sets, function(C) pm_basis_ftest(bs, C, V), numeric(4))), over = NA_character_,
            label = settings$df_method)
}

## Joint F test of C b = 0 from a basis: c(df1, df2, F, p), as pm_inference()$ftest() of the model; V: the result's
## covariance of the means (a user's 'vcov')
pm_basis_ftest <- function(bs, C, V = NULL) {
  L <- rbind(C) %*% bs$K
  r <- qr(t(L))
  q <- r$rank
  if (q == 0) return(c(0, NA, NA, NA))
  keep <- r$pivot[seq_len(q)]
  L <- L[keep, , drop = FALSE]
  Lb <- drop(L %*% bs$beta)
  # (pieces in the space of the means: the same rows of C; the rank is that of C K)
  ms <- identical(bs$space, "means")
  Lk <- if (ms) rbind(C)[keep, , drop = FALSE] else L
  bk <- if (ms) bs$beta_m else bs$beta
  if (bs$type == "KR") {
    kr <- pm_kr_ftest_parts(Lk, bk, bs$Phi, bs$PhiA)
    ddf <- unname(kr["ddf"])
    Fv <- unname(kr["stat"])
  } else if (bs$type == "S") {
    st <- pm_satt_ftest(Lk, bk, bs$satt)
    ddf <- st[["ddf"]]
    Fv <- st[["F"]]
  } else if (bs$type == "mv") {
    ddf <- pm_mv_ftest(L, bs$beta, bs$mv)
    Fv <- attr(ddf, "stat")
    scale <- attr(ddf, "scale")
    ddf <- as.numeric(ddf)
  } else {
    ddf <- if (bs$type == "io") min(pm_basis_df(bs, rbind(C)[keep, , drop = FALSE])) else bs$df
    Fv <- pm_wald_quad(L, bs$beta, bs$Phi, Lb = Lb)/q
  }
  if (isTRUE(bs$user_vcov) && !is.null(V)) {
    Cq <- rbind(C)[keep, , drop = FALSE]
    Fv <- sum(Lb * solve(Cq %*% tcrossprod(V, Cq), Lb))/q * (if (bs$type == "mv") scale else 1)
  }
  c(q, ddf, Fv, stats::pf(Fv, q, ddf, lower.tail = FALSE))
}

## Other packages' and front ends' results passed where a model or a predictmeans() result is expected: a stop that
## says to pass the model (a Bayesian result is not class "predictmeans", so it would be taken for a model)
pm_refuse_other_result <- function(model, fun) {
  cl <- c("pm_bayesmeans", "pm_curves", "pm_slopes", "contrastmeans", "pm_joint", "pm_ranef", "pm_eff_size")
  if (inherits(model, cl)) {
    stop(fun, "() takes a model or a predictmeans() result, not a ", class(model)[1], " result. Pass the model and ",
         "the term instead.", call. = FALSE)
  }
}

## The basis of a result, or a stop that says to pass the model (never z tests in its place)
pm_result_basis <- function(x, fun) {
  bs <- attr(x, "df_basis")
  over <- is.null(bs$cells) && !is.null(x$means$over) && any(!is.na(x$means$over))
  why <- if (over) "some means average over empty cells" else
    if (is.null(bs)) paste0("this result keeps no df basis (df: ", x$settings$df_method, "; results made before ",
                            "2.0.3, permutation and Bayesian results, and other df rules have none)")
  if (!is.null(why)) stop(fun, "() of a predictmeans() result: ", why, ". Pass the model and the term instead.",
                          call. = FALSE)
  bs
}
