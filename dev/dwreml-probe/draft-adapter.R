## DRAFT, not part of predictmeans: the trial adapter of dev/review-dwreml.md (2026-12-24), run in a throwaway copy of the
## package. It shows the calculations; the real one follows the rules of the plan (stops, checks, tests).
## DRAFT adapter for dwreml fits (dev/review-dwreml.md); not part of the package.
## Everything comes from evaluations of the fit at given variance parameters (pm_dw_eval()): C, the coefficient matrix of
## the mixed model equations. Omega = Sigma^-1 of the observed data is read from C through one more random term with a
## level per row; the coefficients and their covariance are then GLS on R's own model.matrix() of the fixed formula, so
## no coefficient name of dwreml is read. Check: rank and regression sum of squares b' Phi^-1 b equal dwreml's own.
pm_dw_quiet <- function(e) { utils::capture.output(r <- suppressWarnings(e)); r }
pm_dw_form <- function(f) if (!is.null(f) && length(all.vars(f))) f
pm_dw_vars <- function(m) m$vparameters
pm_dw_free <- function(m) which(!(m$vparameters.con %in% c("B", "F", "S")))

## One evaluation. type: "C" (coefficient matrix; parameters held) or "score" (REML score at the parameters)
pm_dw_eval <- function(m, type = c("C", "score"), row_term = NULL, fixed = m$formulae$fixed, start = FALSE) {
  type <- match.arg(type)
  op <- dwreml::dwreml.options()
  on.exit(dwreml::dwreml.options(maxit = op$maxit, fixgammas = op$fixgammas, snp = op$snp, step.size = op$step.size,
                                 trace = op$trace, mumps = op$mumps))
  if (type == "C") dwreml::dwreml.options(maxit = 1, fixgammas = TRUE, snp = TRUE, trace = FALSE, icntl4 = 0) else
    dwreml::dwreml.options(maxit = 1, step.size = 1e-10, trace = FALSE, icntl4 = 0)
  cl <- m$call
  cl[[1]] <- quote(dwreml::dwreml)
  cl$subset <- cl$start.values <- NULL
  cl$fixed <- fixed
  cl$random <- pm_dw_form(m$formulae$random)
  cl$residual <- pm_dw_form(m$formulae$residual)
  d <- as.data.frame(m$mf)
  cl$na.action <- quote(dwreml::na.method(y = "include", x = "include"))
  cl$G.param <- m$G.param
  cl$R.param <- m$R.param
  if (!is.null(row_term) || start) {
    d$pmrow <- factor(seq_len(nrow(d)))
    r <- cl$random
    cl$random <- if (is.null(r)) ~ pmrow else stats::as.formula(paste("~", paste(deparse(r[[2]], width.cutoff = 500), collapse = ""),
                                                                      "+ pmrow"), env = environment(r))
    if (start) {
      cl$G.param <- cl$R.param <- NULL
      cl$start.values <- TRUE
    } else cl$G.param <- c(cl$G.param, list(pmrow = row_term))
  }
  cl$data <- d
  pm_dw_quiet(eval(cl, new.env(parent = environment(m$formulae$fixed))))
}
pm_dw_C <- function(f) {
  t <- f$snp$C
  n <- length(f$snp$rhs)
  Matrix::sparseMatrix(i = pmax(t[, 1], t[, 2]), j = pmin(t[, 1], t[, 2]), x = t[, 3], dims = c(n, n), symmetric = TRUE)
}
## the fit with parameter i moved to val (found once by its name)
pm_dw_set <- function(m, i, val) {
  nm <- names(m$vparameters)[i]
  hit <- 0
  walk <- function(L) {
    for (a in seq_along(L)) for (b in seq_along(L[[a]])) if (is.list(L[[a]][[b]]) && !is.null(L[[a]][[b]]$initial)) {
      k <- which(names(L[[a]][[b]]$initial) == nm & !is.na(L[[a]][[b]]$initial))
      hit <<- hit + length(k)
      L[[a]][[b]]$initial[k] <- val
    }
    L
  }
  m$G.param <- walk(m$G.param)
  m$R.param <- walk(m$R.param)
  if (hit != 1) stop("the variance parameter ", nm, " was found ", hit, " times")
  m$vparameters[[i]] <- val
  m
}
## Omega V and Sigma V (observed rows) at the parameters held in m
pm_dw_omega <- function(m, row_term, obs) {
  f <- pm_dw_eval(m, "C", row_term, fixed = stats::update(m$formulae$fixed, . ~ 1))
  if (max(abs(f$vparameters[names(m$vparameters)] - m$vparameters)) > 1e-8 * max(1, abs(m$vparameters))) stop("the variance parameters moved")
  C <- pm_dw_C(f)
  fx <- rownames(f$coefficients$fixed)[drop(f$vcoeff$fixed) != 0]
  u <- c(fx, rownames(f$coefficients$random))
  pr <- match(paste0("pmrow_", obs), u)
  oth <- which(!startsWith(u, "pmrow_") & (seq_along(u) > length(fx) | startsWith(u, "mv_")))
  k <- length(obs)
  A <- C[c(pr, oth), c(pr, oth)]
  A <- Matrix::forceSymmetric(A - Matrix::sparseMatrix(i = seq_len(k), j = seq_len(k), x = 1 / f$vparameters[["pmrow"]], dims = dim(A)))
  i <- seq_len(k)
  o <- seq_along(oth) + k
  B <- A[o, i, drop = FALSE]
  s2 <- m$sigma2
  list(times = function(V) as.matrix(A[i, i] %*% V - if (length(o)) Matrix::crossprod(B, Matrix::solve(A[o, o], B %*% V)) else 0) / s2,
       solve = function(V) as.matrix(Matrix::solve(A, rbind(as.matrix(V), matrix(0, length(o), ncol(V)))))[i, , drop = FALSE] * s2)
}
pm_dw_step <- function(m, i, h = 1e-3) if (m$vparameters.type[[i]] == "R") h else h * max(abs(m$vparameters[[i]]), 0.05)

pm_dw_cache <- new.env(parent = emptyenv())
pm_dw_parts <- function(m, kr = FALSE) {
  key <- list(m$loglik, m$vparameters, m$sigma2, m$coefficients$fixed, nrow(m$mf), getOption("contrasts"))
  if (!identical(pm_dw_cache$key, key)) {
    pm_dw_check(m)
    d <- as.data.frame(m$mf)
    tt <- pm_fixed_terms(m)
    y <- eval(attr(tt, "variables")[[2]], d, environment(tt))
    obs <- which(!is.na(y))
    dt <- stats::delete.response(tt)
    X <- stats::model.matrix(dt, stats::model.frame(dt, d, na.action = stats::na.pass))[obs, , drop = FALSE]
    off <- stats::model.offset(stats::model.frame(dt, d, na.action = stats::na.pass))
    y <- y[obs] - if (is.null(off)) 0 else off[obs]
    st <- pm_dw_eval(m, start = TRUE)
    row_term <- (if (is.null(st$G.param)) st$G else st$G.param)[["pmrow"]]
    om <- pm_dw_omega(m, row_term, obs)
    q <- qr(X)
    keep <- sort(q$pivot[seq_len(q$rank)])
    Xk <- X[, keep, drop = FALSE]
    OX <- om$times(Xk)
    Pi <- crossprod(Xk, OX)
    Phi <- chol2inv(chol((Pi + t(Pi)) / 2))
    b <- drop(Phi %*% crossprod(OX, y))
    # the fit's own: rank and regression sum of squares, whatever the coding
    f0 <- pm_dw_eval(m)
    on <- drop(f0$vcoeff$fixed) != 0
    fx <- rownames(f0$coefficients$fixed)[on]
    own <- !startsWith(fx, "mv_")
    C <- pm_dw_C(f0)
    n <- nrow(C)
    V <- as.matrix(Matrix::solve(C, Matrix::sparseMatrix(i = which(own), j = seq_len(sum(own)), x = 1, dims = c(n, sum(own))))[which(own), ]) * m$sigma2
    bd <- drop(m$coefficients$fixed)[on][own]
    ss <- c(sum(b * (Pi %*% b)), sum(bd * solve(V, bd)))
    if (sum(own) != length(keep) || abs(ss[1] - ss[2]) > 1e-6 * abs(ss[2])) {
      pm_adapter_stop("The fixed effects of the dwreml fit could not be rebuilt from its formula (rank ", length(keep), " against ",
                      sum(own), ", sum of squares ", signif(ss[1], 8), " against ", signif(ss[2], 8), ").")
    }
    nm <- colnames(X)
    coef <- stats::setNames(rep(NA_real_, ncol(X)), nm)
    coef[keep] <- b
    dimnames(Phi) <- list(nm[keep], nm[keep])
    pm_dw_cache$key <- key
    pm_dw_cache$parts <- list(coef = coef, vcov = Phi, X = Xk, OX = OX, om = om, row_term = row_term, obs = obs, ss = ss)
  }
  p <- pm_dw_cache$parts
  if (kr && is.null(p$V)) {
    free <- pm_dw_free(m)
    V <- lapply(free, function(i) {
      h <- pm_dw_step(m, i)
      at <- function(s) pm_dw_omega(pm_dw_set(m, i, m$vparameters[[i]] + s * h), p$row_term, p$obs)$times(p$X)
      (at(1) - at(-1)) / (2 * h)
    })
    if (nrow(m$ai) > length(m$vparameters)) V <- c(V, list(-p$OX / m$sigma2))
    p$V <- V
    p$P <- lapply(V, function(v) crossprod(p$X, v))
    p$W <- list(average = pm_dw_W(m, "average"), observed = pm_dw_W(m, "observed"))
    pm_dw_cache$parts <- p
  }
  p
}
pm_dw_W <- function(m, type) {
  A <- as.matrix(m$ai)
  k <- length(m$vparameters)
  free <- pm_dw_free(m)
  all <- c(free, if (nrow(A) > k) nrow(A))
  if (type == "average") return(A[all, all, drop = FALSE])
  I <- pm_vc_inv(A[all, all, drop = FALSE])
  if (length(free)) {
    H <- -vapply(free, function(i) {
      h <- pm_dw_step(m, i)
      at <- function(s) pm_dw_eval(pm_dw_set(m, i, m$vparameters[[i]] + s * h), "score")$score[free]
      (at(1) - at(-1)) / (2 * h)
    }, numeric(length(free)))
    H <- matrix(H, length(free))
    g <- seq_along(free)
    I[g, g] <- (H + t(H)) / 2 + if (length(all) > length(free)) tcrossprod(I[g, -g, drop = FALSE]) / I[-g, -g] else 0
  }
  if (min(eigen(pm_info_unit(I)$I, symmetric = TRUE, only.values = TRUE)$values) <= 1e-8) {
    message("Kenward-Roger: the observed information of the variance parameters is not positive definite; using dwreml's average information.")
    return(A[all, all, drop = FALSE])
  }
  pm_vc_inv(I)
}
pm_vcov_kr_dwreml <- function(m, information = "observed") {
  p <- pm_dw_parts(m, kr = TRUE)
  W <- p$W[[if (information == "average") "average" else "observed"]]
  Phi <- p$vcov
  r <- ncol(Phi)
  SV <- p$om$solve(do.call(cbind, p$V))
  M <- 0 * Phi
  for (i in seq_along(p$V)) for (j in seq_along(p$V))
    M <- M + W[i, j] * (crossprod(p$V[[i]], SV[, (j - 1) * r + seq_len(r)]) - p$P[[i]] %*% Phi %*% p$P[[j]])
  A <- Phi + 2 * Phi %*% M %*% Phi
  structure((A + t(A)) / 2, P = p$P, W = W)
}
pm_satt_parts_dwreml <- function(m) {
  p <- pm_dw_parts(m, kr = TRUE)
  structure(list(vcov_beta = p$vcov, vcov_varpar = p$W$observed, Jac_list = lapply(p$P, function(a) -p$vcov %*% a %*% p$vcov)), class = "pm_satt")
}
pm_dw_check <- function(m) {
  pm_need("dwreml", "'dwreml' models")
  if (length(m$formulae$fixed[[2]]) > 1 && identical(m$formulae$fixed[[2]][[1]], quote(cbind))) pm_adapter_stop("one response at a time")
  bad <- intersect(c("at", "lin", "pol", "spl", "dev", "C", "leg", "mbf", "grp", "vm", "and", "xpr", "ma"), all.names(m$formulae$fixed[[3]]))
  if (length(bad)) pm_adapter_stop("The fixed term ", bad[1], "() of dwreml cannot be rebuilt; write it with R's own functions.")
  invisible(TRUE)
}
#' @exportS3Method NULL
pm_fixed_terms.dwreml <- function(model) {
  f <- model$formulae$fixed
  attributes(f) <- NULL
  f <- stats::as.formula(eval(f), env = globalenv())
  stats::terms(f)
}
#' @exportS3Method pm_data dwreml
pm_data.dwreml <- function(model, ...) {
  d <- as.data.frame(model$mf)
  d <- d[, setdiff(names(d), c("units", "mv")), drop = FALSE]
  tt <- pm_fixed_terms(model)
  d <- d[!is.na(eval(attr(tt, "variables")[[2]], d)), , drop = FALSE]
  d
}
#' @exportS3Method pm_coef dwreml
pm_coef.dwreml <- function(model, ...) pm_dw_parts(model)$coef
#' @exportS3Method pm_vcov dwreml
pm_vcov.dwreml <- function(model, ...) pm_dw_parts(model)$vcov
#' @exportS3Method pm_linkinv dwreml
pm_linkinv.dwreml <- function(model, ...) NULL
#' @exportS3Method NULL
pm_df_rule.dwreml <- function(model, df_method, kr_info) {
  if (df_method == "asymptotic") return(list(df_type = "asymptotic", vcov_adj = NULL))
  if (df_method != "Satterthwaite") {
    a <- tryCatch(pm_vcov_kr_dwreml(model, kr_info), error = function(e) { message("Kenward-Roger adjustment failed (", conditionMessage(e), "); using Satterthwaite df and unadjusted SEs."); NULL })
    if (!is.null(a)) return(list(df_type = "Kenward-Roger", vcov_adj = a))
  }
  list(df_type = "Satterthwaite", vcov_adj = pm_satt_parts_dwreml(model))
}
