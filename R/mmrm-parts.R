## Beyond the means of mmrm fits: varcomp(), R2_model(), CookD(), bootmodels() and permmodels() (dev/review-mmrm.md).
##
## An mmrm fit is y = X b + e, the errors of a subject with covariance V_g[visits, visits] (g: its covariance group;
## spatial structures: v rho^distance), divided by sqrt(w_i w_j) for weights w. Everything comes from what the fit
## holds: its design, response, weights and visits (model$tmb_data, sorted by subject and visit), the covariance as a
## function of the variance parameters theta (the report of its TMB object, which works for every structure and after
## readRDS()), and the covariance of theta, the inverse observed information of the (restricted) log-likelihood.
## Never tmb_object$fn() or $gr(): they move the fit's own state, and residuals(fit, "normalized") would change.
## Refits go through mmrm's own optimisers on those parts (pm_mm_refit()), never from the formula or the user's data.

## The fit for resampling: Wald statistics of refits use the model-based covariance, so the observed ones must too
## (not the Kenward-Roger or empirical one of the fit); the df stay those of the fit. See pm_vcov.mmrm().
pm_mm_unadjusted <- function(model) {
  if (inherits(model, "mmrm")) model$pm_unadjusted <- TRUE
  model
}

pm_mm_spatial <- function(model) isTRUE(model$formula_parts$is_spatial)

## The covariance matrices over the visits (one per covariance group) at theta; spatial: c(variance, correlation at
## distance 1).
pm_mm_cov <- function(model, theta = model$theta_est) {
  L <- model$tmb_object$report(theta)$covariance_lower_chol
  k <- ncol(L)
  out <- lapply(seq_len(nrow(L)/k), function(g) tcrossprod(L[(g - 1) * k + seq_len(k), , drop = FALSE]))
  if (pm_mm_spatial(model)) return(lapply(out, function(V) c(V[1, 1], V[2, 1]/V[1, 1])))
  vis <- levels(model$tmb_data$full_frame[[model$formula_parts$visit_var]])
  lapply(out, function(V) {
    if (length(vis) == nrow(V)) dimnames(V) <- list(vis, vis)
    V
  })
}

## The covariance of theta (mmrm(disable_theta_vcov = TRUE) fits have none: from the Hessian).
pm_mm_theta_vcov <- function(model) {
  W <- tryCatch(mmrm::component(model, "theta_vcov"), error = function(e) NULL)
  if (!is.matrix(W)) W <- pm_vc_inv(model$tmb_object$he(model$theta_est))
  W
}

## ---- the covariance of the data, by subject ----

## The blocks of the subjects: subjects with the same visits, group and weights share one ('first': one subject of
## each, 'id': the block of every subject), and the row and column of every element of the block-diagonal matrix.
pm_mm_blocks <- function(model) {
  td <- model$tmb_data
  ni <- td$subject_n_visits
  start <- td$subject_zero_inds
  sub <- rep(seq_along(ni), ni)
  row_key <- do.call(paste, c(as.data.frame(td$coordinates), list(sprintf("%.17g", td$weights_vector), sep = ",")))
  key <- paste(as.integer(td$subject_groups), vapply(split(row_key, sub), paste, "", collapse = ";"))
  first <- which(!duplicated(key))
  size <- rep(ni, ni)
  list(first = first, id = match(key, key[first]), rows = lapply(first, function(s) start[s] + seq_len(ni[s])),
       i = sequence(size, from = rep(start, ni) + 1L), j = rep(seq_along(sub), size), n = length(sub))
}

## The covariance of each distinct block.
pm_mm_block_mats <- function(model, B) {
  td <- model$tmb_data
  V <- pm_mm_cov(model)
  g <- as.integer(td$subject_groups)[B$first]
  Map(function(r, g) {
    v <- V[[g]]
    xy <- td$coordinates[r, , drop = FALSE]
    S <- if (pm_mm_spatial(model)) {
      D <- as.matrix(stats::dist(xy))
      v[1] * v[2]^(if (td$cov_type == "sp_gau") D^2 else D)
    } else v[xy[, 1] + 1, xy[, 1] + 1, drop = FALSE]
    w <- sqrt(td$weights_vector[r])
    unname(S)/outer(w, w)
  }, B$rows, g)
}

pm_mm_join <- function(mats, B) {
  Matrix::sparseMatrix(i = B$i, j = B$j, x = unlist(mats[B$id], use.names = FALSE), dims = c(B$n, B$n))
}

pm_mm_sigma <- function(model, B = pm_mm_blocks(model)) pm_mm_join(pm_mm_block_mats(model, B), B)

## The symmetric square root of the covariance and its inverse, as pm_whiten_blocks() (R/whiten.R).
pm_mm_whiten <- function(model, B = pm_mm_blocks(model)) {
  eg <- lapply(pm_mm_block_mats(model, B), eigen, symmetric = TRUE)
  root <- function(f) pm_mm_join(lapply(eg, function(e) e$vectors %*% (f(pmax(e$values, 0)) * t(e$vectors))), B)
  W <- root(sqrt)
  Wi <- root(function(v) ifelse(v > 0, 1/sqrt(v), 0))
  out <- function(x, v) if (is.null(dim(x))) as.vector(v) else as.matrix(v)
  list(mult = function(x) out(x, W %*% x), solve = function(x) out(x, Wi %*% x))
}

## The place of each row of the fit (sorted by subject and visit) among the rows used, in the order of the user's
## data: the order of 'perms' and of the ids given to permindex().
pm_mm_order <- function(model) {
  td <- model$tmb_data
  k <- match(rownames(td$full_frame), rownames(td$data))
  if (anyNA(k)) seq_along(k) else rank(k)
}

## ---- refits ----

## The fit with another response (y), design (X) or fewer rows, in the rows of the fit. 'rows': a visit, covariance
## group or coefficient left without data is dropped, as mmrm() does. An "mmrm" object with the model-based covariance.
## 'exact' (CookD()): nlminb first. L-BFGS-B, mmrm's first choice, stops a little short of the maximum (distances 0.2%
## from SAS's, with nlminb 1e-5). Not for resampling: with few subjects nlminb accepts data whose covariance has no
## maximum (it goes to singular), on which mmrm() fails, so the observed and the resampled fits would not be made alike
## (bootstrap p 0.13 for 0.016 with 14 subjects).
pm_mm_refit <- function(model, y = NULL, X = NULL, rows = NULL, reml = model$reml, exact = FALSE) {
  td <- model$tmb_data
  if (!is.null(y)) td$y_vector <- as.numeric(y)
  if (!is.null(X)) {
    if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(ncol(X)))
    td$x_matrix <- td$x_matrix_complete <- X
    td$x_cols_aliased <- stats::setNames(rep(FALSE, ncol(X)), colnames(X))
  }
  if (!is.null(rows)) td <- pm_mm_subset(td, rows, model$formula_parts$visit_var)
  td$reml <- as.integer(reml)
  ctl <- mmrm::mmrm_control()
  first <- if (exact) "nlminb" else model$optimizer            # (the observed fit's: mmrm(optimizer = ))
  ctl$optimizers <- ctl$optimizers[order(!names(ctl$optimizers) %in% first)]
  fit <- NULL
  while (is.null(fit) && length(ctl$optimizers)) {              # (as mmrm(): the next optimiser when one diverges)
    f <- mmrm::fit_single_optimizer(tmb_data = td, formula_parts = model$formula_parts, control = ctl)
    if (!inherits(f, "try-error")) fit <- f
    ctl$optimizers <- ctl$optimizers[-1]
  }
  if (!is.null(fit) && !isTRUE(attr(fit, "converged"))) {
    fit <- if (length(ctl$optimizers)) mmrm::refit_multiple_optimizers(fit = fit, control = ctl)
  }
  if (is.null(fit)) stop("the mmrm refit did not converge", call. = FALSE)
  fit$call <- model$call
  fit$method <- "Satterthwaite"
  fit$vcov <- "Asymptotic"
  fit$pm_refit <- TRUE
  class(fit) <- union("mmrm", class(fit))
  pm_mm_unadjusted(fit)
}

## Resampling compares the fit with refits, so they must be made alike: the refit of the observed response has to be the
## fit itself. Not so when the optimiser of the fit stopped short of the maximum or was the user's own.
pm_mm_same_refit <- function(model) {
  f <- tryCatch(pm_quiet(pm_mm_refit(model)), error = function(e) NULL)
  d <- if (is.null(f)) NA else f$neg_log_lik - model$neg_log_lik
  if (!isTRUE(abs(d) < 1e-3)) {
    stop("Resampling refits the model as this mmrm fit was made, but the refit of its own data ",
         if (is.na(d)) "does not converge" else
           paste0("has another log-likelihood (", format(-f$neg_log_lik, digits = 7), ", the fit ",
                  format(-model$neg_log_lik, digits = 7), ")"),
         ". Fit the model with mmrm's default optimisers (no 'optimizer', 'control'), or with a simpler covariance ",
         "structure.", call. = FALSE)
  }
  invisible(model)
}

## mmrm ignores an offset() in the formula without a word (asked at the entry of every front end: pm_unpad()).
pm_mm_check <- function(model) {
  if (!is.null(attr(stats::terms(model), "offset"))) {
    pm_adapter_stop("mmrm ignores offset() in the formula: the fit is the model without it. Subtract the offset from ",
                    "the response and refit.")
  }
  model
}

## mmrm's data of a fit with some of its rows.
pm_mm_subset <- function(td, rows, visit_var) {
  sub <- rep(seq_len(td$n_subjects), td$subject_n_visits)[rows]
  kept <- unique(sub)
  asg <- attr(td$x_matrix, "assign")
  X <- td$x_matrix[rows, , drop = FALSE]
  q <- qr(X)
  if (q$rank < ncol(X)) {
    out <- utils::tail(q$pivot, ncol(X) - q$rank)
    td$x_cols_aliased[colnames(X)[out]] <- TRUE
    X <- X[, -out, drop = FALSE]
    asg <- asg[-out]
  }
  attr(X, "assign") <- asg
  td$x_matrix <- X
  td$x_matrix_complete <- td$x_matrix_complete[rows, , drop = FALSE]
  td$full_frame <- td$full_frame[rows, , drop = FALSE]
  td$y_vector <- td$y_vector[rows]
  td$weights_vector <- td$weights_vector[rows]
  td$coordinates <- td$coordinates[rows, , drop = FALSE]
  td$n_subjects <- length(kept)
  td$subject_zero_inds <- which(!duplicated(sub)) - 1L
  td$subject_n_visits <- as.integer(table(factor(sub, levels = kept)))
  if (td$is_spatial_int == 1L) {
    td$n_visits <- max(td$subject_n_visits)
  } else if (!td$cov_type %in% c("ar1", "cs")) {
    v <- sort(unique(td$coordinates[, 1]))
    # (us, csh: no order of the visits; the others have correlations by lag, which renumbering would change)
    if (!td$cov_type %in% c("us", "csh") && any(diff(v) != 1)) {
      stop("without a visit in the middle the lags of the covariance ", td$cov_type, " change", call. = FALSE)
    }
    td$coordinates[, 1] <- match(td$coordinates[, 1], v) - 1
    td$n_visits <- length(v)
    td$full_frame[[visit_var]] <- factor(td$full_frame[[visit_var]], levels(td$full_frame[[visit_var]])[v + 1])
  }
  td$subject_groups <- droplevels(td$subject_groups[kept])
  td$n_groups <- nlevels(td$subject_groups)
  td
}

## ---- varcomp() ----

## The (co)variances of one group: "us" every variance and covariance (as SAS TYPE=UN); the other structures their
## variance (one per visit for the heterogeneous ones) and correlations: one (cs, ar1), by lag (toep), of adjacent
## visits (ad), at distance 1 (spatial).
pm_mm_components <- function(V, type, grp) {
  if (startsWith(type, "sp_")) {
    return(structure(stats::setNames(V, paste0(c("", "cor."), grp, c(".var", ""))),
                     type = c("var", "cor"), pair = list(),
                     label = stats::setNames(paste0(grp, c(": variance", ": correlation at distance 1")),
                                             paste0(c("", "cor."), grp, c(".var", "")))))
  }
  if (type == "us" || nrow(V) == 1) return(pm_vc_entries(stats::setNames(list(V), grp)))
  vis <- colnames(V)
  v <- diag(V)
  names(v) <- paste(grp, vis, sep = ".")
  if (!pm_eq_mmrm_het(type)) v <- stats::setNames(v[1], paste0(grp, ".var"))
  R <- V/sqrt(outer(diag(V), diag(V)))
  k <- seq_len(nrow(V) - 1)
  r <- switch(sub("h$", "", type), toep = stats::setNames(R[1, k + 1], paste0(grp, ".lag", k)),
              ad = stats::setNames(R[cbind(k, k + 1)], paste(grp, vis[k], vis[k + 1], sep = ".")),
              stats::setNames(R[1, 2], grp))
  names(r) <- paste0("cor.", names(r))
  structure(c(v, r), type = rep(c("var", "cor"), c(length(v), length(r))), pair = list())
}

#' @exportS3Method NULL
pm_vc_by_class.mmrm <- function(model, ci, level, information) {
  type <- model$formula_parts$cov_type
  g <- levels(model$tmb_data$subject_groups)
  grp <- model$formula_parts$subject_var
  if (length(g) > 1) grp <- paste(g, grp, sep = ":")
  fun <- function(theta) do.call(pm_vc_c, unname(Map(pm_mm_components, pm_mm_cov(model, theta), type, grp)))
  pm_vc_delta(fun, model$theta_est, pm_mm_theta_vcov(model), ci, level)
}

## ---- joint tests (advice mmrm_few_subjects, R/advice.R) ----

## The factors among 'vars' that change within subjects (arm: no; visit: yes), as one factor by row of the fit, or NULL.
pm_mm_within <- function(model, vars) {
  td <- model$tmb_data
  id <- rep(seq_len(td$n_subjects), td$subject_n_visits)
  fr <- td$full_frame[intersect(vars, names(td$full_frame))]
  changes <- function(v) !is.numeric(v) && any(tapply(as.character(v), id, function(z) any(z != z[1])))
  w <- names(fr)[vapply(fr, changes, NA)]
  if (length(w)) interaction(fr[w], drop = TRUE)
}
## How many independent contrasts within subjects a joint test holds: 1 for a test of means over the visits (an arm
## effect). A term of the model with q df, or contrasts L of the cells 'cells' (data frame, a row per column of L).
pm_mm_k_term <- function(model, term, q) {
  w <- pm_mm_within(model, all.vars(str2lang(term)))
  if (is.null(w)) 1 else min(q, nlevels(w) - 1)
}
pm_mm_k_contrasts <- function(model, L, cells) {
  w <- pm_mm_within(model, names(cells))
  if (is.null(w)) return(1)
  v <- intersect(names(cells), names(model$tmb_data$full_frame))
  within <- v[vapply(v, function(x) !is.null(pm_mm_within(model, x)), NA)]
  by <- interaction(cells[within], drop = TRUE)
  rest <- setdiff(names(cells), within)
  rest <- if (length(rest)) as.integer(interaction(cells[rest], drop = TRUE)) else rep(1L, nrow(cells))
  # a row per contrast and level of the other factors, a column per visit
  M <- do.call(rbind, lapply(unique(rest), function(r) {
    A <- matrix(0, nrow(L), nlevels(by))
    A[, as.integer(by)[rest == r]] <- L[, rest == r, drop = FALSE]
    A
  }))
  qr(M)$rank
}

## ---- R2_model() ----

#' @exportS3Method NULL
pm_r2_parts.mmrm <- function(model) {
  list(X = model$tmb_data$x_matrix, beta = model$beta_est, covB = model$beta_vcov,
       tr_resid = pm_trP_mat(pm_mm_sigma(model)))
}

## ---- CookD() ----

## By maximum likelihood, as for gls (the REML criterion changes with the rows).
#' @exportS3Method NULL
pm_cookd_setup.mmrm <- function(model, quiet) {
  # the rows of the fit, with the other variables of the data (which mmrm keeps) for 'group'
  td <- model$tmb_data
  mdf <- td$full_frame
  k <- match(rownames(mdf), rownames(td$data))
  if (!anyNA(k)) for (v in setdiff(names(td$data), names(mdf))) mdf[[v]] <- td$data[[v]][k]
  list(model = quiet(pm_mm_refit(model, reml = FALSE, exact = TRUE)), mdf = mdf,
       refit = function(keep) quiet(pm_mm_refit(model, rows = keep, reml = FALSE, exact = TRUE)))
}

## ---- bootmodels() and residvariogram() ----

#' @exportS3Method NULL
pm_boot_fit.mmrm <- function(model, null_f, new_lhs, quiet) {
  if (!is.null(null_f)) pm_mm_same_refit(model)
  null_fit <- if (is.null(null_f)) model else
    quiet(pm_mm_refit(model, X = matrix(1, length(model$tmb_data$y_vector), 1, dimnames = list(NULL, "(Intercept)"))))
  W <- pm_mm_whiten(null_fit)
  mu <- as.vector(null_fit$tmb_data$x_matrix %*% null_fit$beta_est)
  n <- length(mu)
  list(null_fit = null_fit,
       simulate = function(nsim) {
         Y <- mu + W$mult(matrix(stats::rnorm(n * nsim), n))
         lapply(seq_len(nsim), function(i) Y[, i])
       },
       refit = function(y) quiet(pm_mm_refit(model, y = y)), packages = "mmrm")
}

## Estimate, SE, t; with the df and p-value of the fit (not for refits, which are compared by t alone).
#' @exportS3Method NULL
pm_coef_table.mmrm <- function(model) {
  mp <- pm_model_parm(model, df = 0)
  se <- sqrt(diag(as.matrix(mp$vcov)))
  tv <- mp$coef/se
  df <- if (isTRUE(model$pm_refit)) NA_real_ else
    tryCatch(as.numeric(pm_df(model, diag(length(se)))), error = function(e) NA_real_)
  cbind(Estimate = mp$coef, "Std. Error" = se, df = df, "t value" = tv, "Pr(>|t|)" = 2 * stats::pt(-abs(tv), df))
}

## Sequential (Type I) Wald F tests, as anova() of a gls fit: with R'R = X'V^-1 X, the squares of R b by term.
pm_mm_anova_seq <- function(model) {
  u <- drop(chol(solve(model$beta_vcov)) %*% model$beta_est)^2
  asg <- attr(model$tmb_data$x_matrix, "assign")
  labs <- attr(stats::terms(model), "term.labels")
  k <- sort(unique(asg[asg > 0]))
  df <- vapply(k, function(j) sum(asg == j), 0)
  data.frame(Df = df, "F value" = vapply(k, function(j) sum(u[asg == j]), 0)/df, row.names = labs[k],
             check.names = FALSE)
}

## ---- permmodels() ----

## The whitened design with the covariance held at the fit (refit = FALSE).
#' @exportS3Method NULL
pm_fl_design.mmrm <- function(model) {
  td <- model$tmb_data
  W <- pm_mm_whiten(model)
  X <- W$solve(td$x_matrix)
  colnames(X) <- colnames(td$x_matrix)
  list(X = X, z = W$solve(td$y_vector), asgn = attr(td$x_matrix, "assign"), Terms = stats::terms(model),
       ord = pm_mm_order(model), kind = "gls")
}

## What the refits need (R/perm-fl-refit.R): X and y in the order of the user's rows, 'ord' leads to the fit's.
#' @exportS3Method NULL
pm_lmm_parts.mmrm <- function(model) {
  pm_mm_same_refit(model)
  td <- model$tmb_data
  ord <- pm_mm_order(model)
  back <- order(ord)
  B <- pm_mm_blocks(model)
  Wof <- function(m) pm_mm_whiten(m, B)
  list(X = td$x_matrix[back, , drop = FALSE], y = td$y_vector[back], asgn = attr(td$x_matrix, "assign"),
       Terms = stats::terms(model), ord = ord, Wfit = Wof(model), Wof = Wof,
       fit_reduced = function(XN) {
         m0 <- pm_quiet(pm_mm_refit(model, X = XN[ord, , drop = FALSE]))
         list(f0 = as.vector(XN %*% m0$beta_est), W = Wof(m0))
       },
       refit_full = function(ys) pm_quiet(pm_mm_refit(model, y = ys[ord])),
       coefvcov = function(m) list(b = m$beta_est, V = m$beta_vcov), packages = "mmrm")
}

## method = "raw": fitted values and decorrelated residuals permuted together, as for gls.
#' @exportS3Method NULL
pm_perm_raw.mmrm <- function(model, data, seed, perms, nperm, type, test_statistic) {
  pm_mm_same_refit(model)
  model <- pm_mm_unadjusted(model)
  td <- model$tmb_data
  W <- pm_mm_whiten(model)
  xbeta <- as.vector(td$x_matrix %*% model$beta_est)
  e <- W$solve(td$y_vector - xbeta)
  idx <- pm_perm_source(length(e), seed, perms)(nperm)
  if (!is.null(perms)) {
    ord <- pm_mm_order(model)
    idx <- matrix(order(ord)[idx[ord, , drop = FALSE]], nrow = length(ord))
  }
  one <- function(k, map3) {
    r <- idx[, k]
    pm_perm_stats(pm_quiet(pm_mm_refit(model, y = xbeta[r] + W$mult(e[r]))), type, test_statistic, map3 = map3)
  }
  list(model = model, idx = idx, one = one, packages = "mmrm")
}
#' @exportS3Method NULL
pm_perm_statistic.mmrm <- function(model, stat) list(stat = "Chisq", why = "mmrm tests are Chisq")
