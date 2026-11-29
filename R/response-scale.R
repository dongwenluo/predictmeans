## Back-transformed means: bias adjustment and averaging on the response
## scale (predictmeans(bias_adjust =, sigma =, average =)).
##
## h is the inverse link (or the user's back-transformation 'trans'). By
## default a mean averages over the other factors on the link scale and is
## back-transformed: h(eta), the response of a unit with random effects zero.
##   bias_adjust = TRUE: h(eta) + sigma^2/2 h''(eta), the second-order
##     approximation of E h(eta + u), u ~ N(0, sigma^2): the mean over the
##     population of random effects (as emmeans' bias.adjust); SE by the delta
##     method with h' + sigma^2/2 h'''.
##   average = "response": the cells of the reference grid are
##     back-transformed first (with the bias adjustment if asked) and then
##     averaged with the same weights (as emmeans' regrid()); SE by the delta
##     method, limits mean +- t SE.

## h and its derivatives (vectorised): h' from pm_back_deriv() (R/tidy.R:
## the family's mu.eta, exp, else central differences), h'' and h''' central
## differences of it (R/deriv.R).
pm_back_funs <- function(back, trans, model, link_scale) {
  d1 <- function(x) pm_back_deriv(trans, x, model, link_scale)
  d2 <- pm_fd_fun(d1, order = 2)
  d3 <- pm_fd_fun(d2, order = 3)
  list(h = back, d1 = d1, d2 = d2, d3 = d3)
}

## The bias adjustment asked for, checked, and its variance: the one place
## for predictmeans() (R/tidy.R) and covariatemeans() (pm_cov_back()).
## 'bias_adjust': TRUE, FALSE (or NULL) or "taylor"; 'sigma': the user's SD,
## else pm_bias_sigma2(), computed only when 'need' (an adjustment will be
## made). Returns list(on, method ("exact" or "taylor"), s2 (0 when off; the
## part that is the same for every row), terms (random slopes and random
## curves: their variance depends on the row, pm_bias_rows(); NULL when none
## or 'sigma' is given)).
pm_bias_setup <- function(bias_adjust, sigma, model, link_scale, need = TRUE, exclude = NULL, smooths = NULL) {
  on <- isTRUE(bias_adjust) || identical(bias_adjust, "taylor")
  if (!on && !isFALSE(bias_adjust) && !is.null(bias_adjust)) {
    stop("'bias_adjust' must be TRUE, FALSE or \"taylor\".", call. = FALSE)
  }
  s2 <- 0
  terms <- NULL
  if (on && need) {
    if (!is.null(sigma)) s2 <- sigma^2 else {
      v <- pm_bias_sigma2(model, link_scale, exclude, smooths)
      s2 <- as.numeric(v)
      terms <- attr(v, "terms")
    }
  }
  list(on = on, method = if (identical(bias_adjust, "taylor")) "taylor" else "exact", s2 = s2, terms = terms)
}

## Default sigma^2 for the bias adjustment: the total variance of the random
## intercepts (GLMMs), plus the residual variance for a transformed response
## of a linear (mixed) model; aov() with Error(): the sum of the stratum
## variance components (negative estimates as zero; unrounded, from
## pm_vc_aov_est(), R/varcomp.R). Before 2.0.0 predictmeans() used the
## residual variance of the carrier lm here and covariatemeans() the strata
## sum rounded to 4 decimals; they differed by 3-4% on unbalanced data.
## Random slopes and random curves of lme4 and glmmTMB fits (review-semireg-2
## L): the variance of z' u for a row with random-effect design z is
## z' Sigma z, which depends on the row; those terms are returned as
## attr(, "terms") (pm_bias_re_terms()), the intercepts summed as before.
pm_bias_sigma2 <- function(model, link_scale, exclude = NULL, smooths = NULL) {
  if (inherits(model, "pm_aovlist")) {
    return(sum(pmax(suppressMessages(pm_vc_aov_est(attr(model, "aovlist")))$est, 0)))
  }
  s2 <- 0
  terms <- NULL
  # 'exclude': random-effect terms that are not variation between clusters
  # (the smooths of a semireg fit: their random effects are the curve itself)
  if (inherits(model, "merMod") || inherits(model, "glmmTMB")) {
    re <- pm_bias_re_terms(model, exclude, smooths)
    s2 <- re$s2
    terms <- re$terms
  } else if (inherits(model, "lme")) {
    D <- nlme::pdMatrix(model$modelStruct$reStruct)
    if (any(vapply(D, nrow, integer(1)) != 1)) stop("bias_adjust with random slopes needs 'sigma'.", call. = FALSE)
    s2 <- sum(unlist(D)) * model$sigma^2
  }
  if (!link_scale) s2 <- s2 + stats::sigma(model)^2      # transformed response: the residual variance too
  if (s2 == 0 && !length(terms))
    warning("bias_adjust: the model has no random effects; give 'sigma' for an adjustment.", call. = FALSE)
  structure(s2, terms = terms)
}

## The random terms of an lme4 or glmmTMB fit for the bias adjustment: the
## summed variance of the random intercepts (s2), and the other terms as
## list(name, Sigma (covariance of one group's coefficients), z (function of
## rows of data: their design, one column per coefficient)). A term's design is
## the model matrix of its left-hand side (1 + x, 0 + x, a factor; the factor
## levels and contrasts of the fit); a random curve (s(x) | g) of a semireg
## fit has the curve's basis (PredictMat() of its smooth times its map) with
## Sigma = its variance times I. A covariance structure (ar1(), us() of
## glmmTMB, ...) or a term whose design cannot be rebuilt stops: give 'sigma'.
pm_bias_re_terms <- function(model, exclude = NULL, smooths = NULL) {
  tmb <- inherits(model, "glmmTMB")
  vc <- if (tmb) glmmTMB::VarCorr(model)$cond else lme4::VarCorr(model)
  f <- if (tmb) stats::formula(model, component = "cond") else stats::formula(model)
  fr <- if (tmb) model$frame else stats::model.frame(model)
  bars <- pm_findbars(f)
  bar_grp <- vapply(bars, function(b) paste(deparse(b[[3]], width.cutoff = 500L), collapse = " "), "")
  used <- rep(FALSE, length(bars))
  rc <- if (is.null(smooths)) list() else smooths$rcurves
  s2 <- 0
  terms <- list()
  fail <- function(g) stop("bias_adjust: the random term of '", g, "' is not a random intercept, slope or curve ",
                           "whose design can be rebuilt; give 'sigma' (the SD of the random effects to average ",
                           "over).", call. = FALSE)
  for (i in seq_along(vc)) {
    g <- names(vc)[i]
    S <- as.matrix(vc[[i]])
    S <- matrix(S, nrow(S), dimnames = dimnames(S))
    cn <- colnames(S)
    if (g %in% exclude) next
    if (g %in% names(rc)) {
      r <- rc[[g]]
      sm <- smooths
      terms[[length(terms) + 1L]] <- list(name = g, Sigma = NULL, s2 = S[1, 1], z = function(nd) {
        if (length(sm$derived)) nd <- pm_sm_derive(nd, sm$derived, sm$levels)
        as.matrix(mgcv::PredictMat(r$sm, nd) %*% r$A)
      })
      next
    }
    if (identical(cn, "(Intercept)")) {
      s2 <- s2 + S[1, 1]
      next
    }
    # the bar of this term: its group, its columns (the first unused one)
    g0 <- if (g %in% bar_grp) g else sub("\\.[0-9]+$", "", g)    # lme4 names a second term of g "g.1"
    k <- which(bar_grp == g0 & !used)
    hit <- NA_integer_
    for (j in k) {
      lhs <- stats::as.formula(call("~", bars[[j]][[2]]))
      mm <- tryCatch(colnames(stats::model.matrix(lhs, fr)), error = function(e) NULL)
      if (identical(mm, cn)) { hit <- j; break }
    }
    if (is.na(hit)) fail(g)
    used[hit] <- TRUE
    lhs <- stats::as.formula(call("~", bars[[hit]][[2]]))
    tl <- stats::terms(lhs)
    vars <- all.vars(lhs)
    xlev <- lapply(fr[intersect(vars, names(fr))], function(v) if (is.factor(v)) levels(v) else
      if (is.character(v)) sort(unique(v)))
    xlev <- xlev[!vapply(xlev, is.null, logical(1))]
    ctr <- attr(stats::model.matrix(lhs, fr), "contrasts")
    terms[[length(terms) + 1L]] <- local({
      tl <- tl; xlev <- xlev; ctr <- ctr; cn <- cn; vars <- vars; g <- g
      list(name = g, Sigma = S, z = function(nd) {
        miss <- setdiff(vars, names(nd))
        if (length(miss)) stop("bias_adjust: the random slope variable(s) ", paste(miss, collapse = ", "), " of '", g,
                               "' are not in the reference grid (add them to the fixed part, or give 'sigma').",
                               call. = FALSE)
        m <- stats::model.frame(tl, nd, xlev = xlev, na.action = stats::na.pass)
        stats::model.matrix(tl, m, contrasts.arg = ctr)[, cn, drop = FALSE]
      })
    })
  }
  list(s2 = s2, terms = if (length(terms)) terms)
}

## Whether a bias adjustment will need the reference grid: random slopes or
## curves (their variance depends on the row), no 'sigma'. Errors are left
## to pm_bias_setup().
pm_bias_needs_grid <- function(model, bias_adjust, sigma, exclude = NULL, smooths = NULL) {
  on <- isTRUE(bias_adjust) || identical(bias_adjust, "taylor")
  if (!on || !is.null(sigma) || !(inherits(model, "merMod") || inherits(model, "glmmTMB"))) return(FALSE)
  isTRUE(tryCatch(length(pm_bias_re_terms(model, exclude, smooths)$terms) > 0, error = function(e) FALSE))
}

## The variance of the random part for rows of data 'nd' (bias_adjust):
## bs$s2 plus z' Sigma z of each term of bs$terms (pm_bias_setup()).
pm_bias_grid <- function(bs, nd) {
  v <- rep(bs$s2, nrow(nd))
  for (t in bs$terms) v <- v + pm_bias_quad(t, t$z(nd))
  v
}

## The same for the rows of a K matrix built from the reference grid 'rg'
## (each row an average of grid rows with the weights rg$W): the random part
## of the averaged linear predictor is zbar' u, zbar the averaged design, so
## its variance is zbar' Sigma zbar (the intercepts: zbar = 1). 'rows': the
## rows of K wanted (default all).
pm_bias_rows <- function(bs, rg, rows = NULL) {
  n <- if (is.null(rows)) nrow(rg$W) else length(rows)
  v <- rep(bs$s2, n)
  if (!length(bs$terms)) return(v)
  if (is.null(rg)) stop("internal: bias_adjust with random slopes needs the reference grid.", call. = FALSE)
  for (t in bs$terms) {
    Zb <- as.matrix(pm_refgrid_average(rg, t$z))
    if (!is.null(rows)) Zb <- Zb[rows, , drop = FALSE]
    v <- v + pm_bias_quad(t, Zb)
  }
  v
}

## z' Sigma z for the rows of Z (a random curve: s2 times the squared norm).
pm_bias_quad <- function(t, Z) {
  if (is.null(t$Sigma)) t$s2 * rowSums(Z^2) else rowSums((Z %*% t$Sigma) * Z)
}

## Response-scale means (and SEs) of the rows 'rows' of the reference grid
## average, cells back-transformed first. hb, db: the (bias-adjusted)
## back-transformation and its derivative.
pm_response_average <- function(rg, rows, b, V, hb, db, chunk = 20000L, bs = NULL) {
  W <- rg$W[rows, , drop = FALSE]
  n <- nrow(rg$grid)
  mu <- numeric(length(rows))
  J <- matrix(0, length(rows), length(b))
  for (s in seq(1L, n, by = chunk)) {
    idx <- s:min(n, s + chunk - 1L)
    X <- as.matrix(rg$basis(rg$grid[idx, , drop = FALSE]))[, names(b), drop = FALSE]
    eta <- drop(X %*% b)
    Wi <- W[, idx, drop = FALSE]
    if (length(bs$terms)) {                        # random slopes: each grid row its own variance
      v <- pm_bias_grid(bs, rg$grid[idx, , drop = FALSE])
      mu <- mu + as.vector(Wi %*% hb(eta, v))
      J <- J + as.matrix(Wi %*% (db(eta, v) * X))
    } else {
      mu <- mu + as.vector(Wi %*% hb(eta))
      J <- J + as.matrix(Wi %*% (db(eta) * X))
    }
  }
  list(mu = mu, se = sqrt(pmax(rowSums((J %*% as.matrix(V)) * J), 0)))
}
