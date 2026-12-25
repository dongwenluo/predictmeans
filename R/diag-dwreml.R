## residplot(), pm_check() and residvariogram() of dwreml fits: residuals, fitted values and random effects from the
## equations evaluated for the means (pm_dw_parts()), never the fit's stored ones, which can be one iteration behind.
##  * The error of a plot is its residual with, when the model has a 'units' term, the effect of that term (the nugget
##    of a spatial model): fitted values leave both out.
##  * Residuals are normalized, as for gls() and lme(): with V the covariance of the plot errors in the order of the
##    data (that of the field, which dwreml asks for) and V = L L', L^-1 times the errors; residual / sigma when the
##    errors are independent.

## The random terms of the plot error: 'units' in them and no effect shared by plots (Z: of these effects)
pm_dw_error_terms <- function(re) {
  if (!"units" %in% names(re$cells)) return(character(0))
  g <- split(re$cells$units, re$tab$group)
  names(g)[!vapply(g, anyNA, NA)]
}
pm_dw_one_plot <- function(Z) all(Matrix::colSums(Z != 0) <= 1)

## The variance of the 'units' effects of each observed plot, relative to sigma^2 (0 without them), and their terms.
## The effects of one term are independent (precision diagonal), or it is no plot error.
pm_dw_nugget <- function(re, omega, n) {
  out <- list(var = numeric(n), terms = character(0))
  for (g in pm_dw_error_terms(re)) {
    rows <- re$tab$group == g
    k <- which(Matrix::colSums(re$load[rows, , drop = FALSE] != 0) > 0)
    e <- pm_dw_split(omega, n, re$own[k])
    if (!pm_dw_one_plot(e$Z) || !Matrix::isDiagonal(e$precision)) next
    out$terms <- c(out$terms, g)
    on <- Matrix::colSums(re$load[rows & !(re$tab$variance %in% 0), k, drop = FALSE] != 0) > 0
    out$var <- out$var + as.vector(e$Z^2 %*% (on/Matrix::diag(e$precision)))
  }
  out
}

## data (label, observed, fitted, resid) of the observed plots, and the random effects 're' (pm_dw_ranef_terms()) with
## their predictions 'u' and the terms 'error' that belong to the plot error
pm_dw_resid <- function(m) {
  store <- pm_dw_entry(m)
  if (!is.null(store$resid)) return(store$resid)
  base <- pm_dw_base(m)
  p <- pm_dw_parts(m)
  om <- p$omega
  s2 <- pm_dw_s2(m)
  n <- length(base$y)
  i <- seq_len(n)
  r <- base$y - as.vector(p$X %*% p$coef[colnames(p$X)])
  re <- if (length(m$coefficients$random)) pm_dw_ranef_terms(m, base$data)
  D <- if (is.null(re)) list(var = 0) else pm_dw_nugget(re, om, n)
  # (M'M: the precision of the residuals of the observed plots, M lower triangular, from the Cholesky factor of the
  # plots' block in the reverse order, the missing plots first; no column is moved, so it stays sparse)
  mv <- n + which(startsWith(om$other, "mv_") | om$other == "mv")
  factor_of <- function(A) {
    methods::as(Matrix::Cholesky(Matrix::forceSymmetric(A), perm = FALSE, LDL = FALSE, super = FALSE), "CsparseMatrix")
  }
  C <- factor_of(om$A[c(mv, rev(i)), c(mv, rev(i))])
  k <- length(mv) + rev(i)
  tM <- Matrix::triu(C[k, k, drop = FALSE])
  e <- Matrix::solve(tM, om$times(cbind(r)) * s2)
  if (any(D$var > 0)) {                                                       # (V = M^-1 (I + M D M') M^-T)
    F <- factor_of(Matrix::Diagonal(n) + Matrix::crossprod(tM, Matrix::Diagonal(x = D$var) %*% tM))
    e <- Matrix::crossprod(F, e)
    err <- Matrix::solve(Matrix::t(tM), F %*% e)
  } else err <- Matrix::solve(Matrix::t(tM), e)
  err <- as.vector(err)
  if (!is.null(re)) {
    w <- as.vector(Matrix::solve(om$A[-i, -i], om$A[-i, i] %*% r))
    re$u <- as.vector((re$load * !(re$tab$variance %in% 0)) %*% w[match(re$own, om$other)])
    re$error <- D$terms
  }
  store$resid <- list(re = re, data = data.frame(label = rownames(base$data), observed = base$y, fitted = base$y - err,
                                                 resid = as.vector(e)/sqrt(s2), stringsAsFactors = FALSE))
  store$resid
}

#' @exportS3Method NULL
pm_resid_data.dwreml <- function(model) {
  d <- pm_dw_resid(model)$data
  structure(data.frame(label = d$label, x = d$fitted, resid = d$resid, fitted = d$fitted, observed = d$observed),
            xlab = "Fitted values", rlab = "Normalized residuals", olab = deparse(pm_fixed_terms(model)[[2]])[1])
}
#' @exportS3Method NULL
pm_std_resid.dwreml <- function(model) pm_dw_resid(model)$data$resid

## The random effects by term, one column per component (intercept, slopes); effects of unequal variances (sites, say)
## divided by their SD. Terms of the plot error and those with variances at 0 are left out. Attribute "set": the
## effects that are independent with one variance (the genotypes at one site), NA for correlated ones (pedigree, AR1).
#' @exportS3Method NULL
pm_ranef_list.dwreml <- function(model) {
  re <- pm_dw_resid(model)$re
  if (is.null(re)) return(NULL)
  tab <- cbind(re$tab, u = re$u, set = re$set)
  tab <- tab[!tab$group %in% re$error & !(tab$variance %in% 0), , drop = FALSE]
  out <- list()
  for (g in unique(tab$group)) {
    comp <- split(tab[tab$group == g, ], factor(tab$term[tab$group == g], unique(tab$term[tab$group == g])))
    cols <- lapply(comp, function(d) {
      sd <- sqrt(d$variance)
      one <- anyNA(sd) || diff(range(sd)) < 1e-6 * max(sd)
      structure(data.frame(d$u/(if (one) 1 else sd), row.names = d$level),
                names = paste0(d$term[1], if (!one) " / SD"), set = d$set)
    })
    same <- vapply(cols, function(d) identical(rownames(d), rownames(cols[[1]])), NA)
    if (all(same)) out[[g]] <- structure(do.call(cbind, unname(cols)), set = attr(cols[[1]], "set")) else
      out[paste(g, names(cols), sep = ".")] <- cols
  }
  out
}

#' @exportS3Method NULL
pm_fit_warnings.dwreml <- function(model) {
  bound <- pm_dw_at_bound(model)
  c(if (pm_dw_unfinished(model) > 0.02) "variance parameters not converged (fit <- update(fit) goes on)",
    if (any(bound & model$vparameters.type == "V")) "singular (a variance component is zero)",
    if (any(bound & model$vparameters.type == "R")) "a correlation at its bound")
}
