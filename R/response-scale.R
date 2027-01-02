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
  room <- pm_fd_room(trans)
  d2 <- pm_fd_fun(d1, order = 2, room = room)
  d3 <- pm_fd_fun(d2, order = 3, room = room)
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
    if (!is.null(pm_response_factor(model))) {
      stop("bias_adjust is not available for a fit of several responses (each has its own variance); fit each ",
           "response on its own.", call. = FALSE)
    }
    # without random effects the inverse link of the linear predictor already is the mean (glm, betareg, ...)
    if (link_scale && !is.null(model) && !inherits(model, c("merMod", "glmmTMB", "lme", "semireg", "clmm"))) {
      if (!is.null(pm_scale_name(model))) {
        stop("bias_adjust does not apply to a '", class(model)[1], "' fit: its back-transformed values are the ",
             pm_scale_name(model), ".", call. = FALSE)
      }
      stop("bias_adjust does not apply to a '", class(model)[1], "' fit on its link scale: without random effects ",
           "the inverse link already gives the mean.", call. = FALSE)
    }
    if (is.null(sigma) && inherits(model, "pm_foreign")) {
      stop("bias_adjust: predictmeans cannot find the variance of a '", class(model)[1], "' fit (a class without an ",
           "adapter); give 'sigma' only if the model is normal on the transformed scale.", call. = FALSE)
    }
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
  if (!link_scale) s2 <- s2 + pm_sigma2(model)      # transformed response: the residual variance too
  if (!isTRUE(is.finite(s2))) {
    stop("bias_adjust: ", if (inherits(model, "glmmTMB") && !pm_tmb_one_sigma(model))
      "the residual variance of this fit differs by row (dispformula)" else
        "the variance of this fit is not available", "; give 'sigma'.", call. = FALSE)
  }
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
## Sigma = its variance times I. glmmTMB structures whose VarCorr() is the
## covariance of the term's columns (us, diag, ar1, cs, rr) are read the same
## way; a term whose design cannot be rebuilt (ou(), exp(), gau(), mat() on
## numFactor coordinates) stops: give 'sigma'.
pm_bias_re_terms <- function(model, exclude = NULL, smooths = NULL) {
  tmb <- inherits(model, "glmmTMB")
  vc <- if (tmb) glmmTMB::VarCorr(model)$cond else pm_mer_varcorr(model)
  f <- if (tmb) stats::formula(model, component = "cond") else stats::formula(model)
  fr <- if (tmb) model$frame else stats::model.frame(model)
  tt <- attr(fr, "terms")
  # the contrasts of the fit (options(contrasts = ) may have changed since)
  coded <- if (any(vapply(fr, pm_is_factor, NA)) && !all(vapply(vc, ncol, 1L) == 1)) {
    pm_hidden_contrasts(model, pm_refit_data(model))
  }
  cols <- pm_refit_columns(coded)
  for (v in intersect(names(cols), names(fr))) if (!is.null(attr(coded[[cols[[v]]]], "contrasts"))) {
    fr[[v]] <- coded[[cols[[v]]]]
  }
  pv <- list(vars = as.list(attr(tt, "variables"))[-1], pred = as.list(attr(tt, "predvars"))[-1])
  if (length(pv$pred) != length(pv$vars)) pv$pred <- pv$vars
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
    # the bar of this term: its group, its columns (the first unused one).
    # Its left-hand side is read through the frame: each frame variable
    # (x, scale(x), poly(x, 2)) as its column for matching, and as its
    # 'predvars' (the fit's centring, poly coefficients, knots) for new rows,
    # so that a transformation is not recomputed on the reference grid
    # (review of block 3: scale() gave NaN on one grid row)
    g0 <- if (g %in% bar_grp) g else sub("\\.[0-9]+$", "", g)    # lme4 names a second term of g "g.1"
    k <- which(bar_grp == g0 & !used)
    hit <- NA_integer_
    for (j in k) {
      mm <- tryCatch(colnames(stats::model.matrix(pm_bias_lhs(bars[[j]][[2]], pv, "column"), fr)),
                     error = function(e) NULL)
      if (identical(gsub("`", "", mm), cn)) { hit <- j; break }
    }
    if (is.na(hit)) fail(g)
    used[hit] <- TRUE
    lhs_col <- pm_bias_lhs(bars[[hit]][[2]], pv, "column")
    lhs_new <- pm_bias_lhs(bars[[hit]][[2]], pv, "predvars", env = environment(f))   # (poly(), ns() found there)
    vars <- all.vars(lhs_new)
    fac <- vapply(fr, function(v) is.factor(v) || is.character(v), logical(1))
    xlev <- lapply(fr[fac & names(fr) %in% vars], function(v) if (is.factor(v)) levels(v) else sort(unique(v)))
    ctr <- attr(stats::model.matrix(lhs_col, fr), "contrasts")
    terms[[length(terms) + 1L]] <- local({
      tl <- stats::terms(lhs_new); xlev <- xlev; ctr <- ctr; cn <- cn; vars <- vars; g <- g
      list(name = g, Sigma = S, vars = vars, z = function(nd) {
        miss <- setdiff(vars, names(nd))
        if (length(miss)) stop("bias_adjust: the random slope variable(s) ", paste(miss, collapse = ", "), " of '", g,
                               "' are not in the reference grid (add them to the fixed part, or give 'sigma').",
                               call. = FALSE)
        m <- stats::model.frame(tl, nd, xlev = xlev, na.action = stats::na.pass)
        Z <- stats::model.matrix(tl, m, contrasts.arg = ctr)
        if (ncol(Z) != length(cn)) stop("internal: bias_adjust could not rebuild the design of '", g, "'.", call. = FALSE)
        colnames(Z) <- cn                         # (same columns in the same order as the fit's term)
        Z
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

## The left-hand side of a random term (1 + x, 1 + scale(x)) as a one-sided
## formula, its frame variables replaced by their column names in the frame
## ("column") or by the fit's 'predvars' ("predvars": scale(x, center = ,
## scale = ), poly(x, 2, coefs = ), ns(x, knots = ...)). pv: the frame's
## variables and predvars (pm_bias_re_terms()).
pm_bias_lhs <- function(e, pv, how = c("column", "predvars"), env = baseenv()) {
  how <- match.arg(how)
  keys <- vapply(pv$vars, function(v) paste(deparse(v, width.cutoff = 500L), collapse = " "), "")
  swap <- function(x) {
    i <- match(paste(deparse(x, width.cutoff = 500L), collapse = " "), keys)
    if (!is.na(i)) return(if (how == "column") as.name(keys[i]) else pv$pred[[i]])
    if (is.call(x) && length(x) > 1L) for (a in seq_along(x)[-1]) x[[a]] <- swap(x[[a]])
    x
  }
  stats::as.formula(call("~", swap(e)), env = env)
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
## back-transformation and its derivative. Grid cells that cannot be estimated (combinations that do not occur when
## factors that do not interact are confounded in the data, e.g. T nested in G in y ~ G + T + H) have no response
## value: each mean averages over the cells that can, its weights rescaled (as the link route, the decision of
## 2026-11-16), and attr(, "partial") marks those means (Rule 1 review 2026-12-10). Means that are not estimable
## are made NA by the caller.
pm_response_average <- function(rg, rows, b, V, hb, db, chunk = 20000L, bs = NULL, health = NULL) {
  W <- rg$W[rows, , drop = FALSE]
  n <- nrow(rg$grid)
  mu <- numeric(length(rows))
  J <- matrix(0, length(rows), length(b))
  wok <- wall <- numeric(length(rows))               # weight on the cells that can be estimated, on all
  for (s in seq(1L, n, by = chunk)) {
    idx <- s:min(n, s + chunk - 1L)
    Xf <- as.matrix(rg$basis(rg$grid[idx, , drop = FALSE]))
    ok <- pm_grid_estimable(rg, Xf)              # (R/Kmatrix.R)
    X <- Xf[, names(b), drop = FALSE]
    eta <- drop(X %*% b)
    # (grid cells that use completely separated rows: their limit, R/fit-health.R; hb gives 0 or 1 there, NA where
    # the limit has no sign, and they add no derivative: the means that use them have no SE)
    eta <- pm_separated_apply(X, health, eta, numeric(length(eta)))$est
    fin <- is.finite(eta)
    Wi <- W[, idx, drop = FALSE]
    if (length(bs$terms)) {                        # random slopes: each grid row its own variance
      v <- pm_bias_grid(bs, rg$grid[idx, , drop = FALSE])
      hv <- hb(eta, v)
      dv <- ifelse(fin, db(eta, v), 0)
    } else {
      hv <- hb(eta)
      dv <- ifelse(fin, db(eta), 0)
    }
    # (a cell with no limit: the means with weight on it are NA; a cell that is not estimable: left out)
    nah <- is.na(hv) & ok
    if (any(nah)) mu[as.vector((Wi != 0) %*% nah) > 0] <- NA
    hv[is.na(hv) | !ok] <- 0
    dv[!ok] <- 0
    wok <- wok + as.vector(Wi %*% as.numeric(ok))
    wall <- wall + as.vector(Wi %*% rep(1, length(ok)))
    mu <- mu + as.vector(Wi %*% hv)
    J <- J + as.matrix(Wi %*% (dv * X))
  }
  part <- wok < wall*(1 - 1e-12)
  sc <- ifelse(wok > 0, wall/wok, NA_real_)
  mu <- mu*sc
  J <- J*sc
  se <- sqrt(pmax(rowSums((J %*% as.matrix(V)) * J), 0))
  se[is.na(mu)] <- NA_real_
  structure(list(mu = mu, se = se, J = J), partial = part & wok > 0)     # (J: d mu / d b, for differences)
}

## The response columns of means that average back-transformed cells ('ra': pm_response_average()), for every front end:
## the average, its SE, its df and its limits. 'est', 'se': the means on the model scale; 'crit': their critical
## values; 'd1': the derivative of the back-transformation 'trans' (with the variances 'v' of a bias adjustment).
## 'df_of', a function of gradients: the average is another function of the coefficients than the model-scale mean, so
## it has the df of its own gradient, as the contrasts of these means (NULL: the model's or the user's df stay).
## Returns the means and the working scale of the limits, on the link scale of the average, so that they are inside
## the range of the response (R/response-limits.R).
pm_average_cols <- function(means, ra, est, se, crit, trans, d1, v, method, level, df_of = NULL) {
  dom <- attr(trans, "domain")
  means$response <- ra$mu
  means$response.std.error <- ra$se
  w <- pm_work_scale(ra$mu, ra$se, pm_clamp(est, dom), se, trans, d1, solve = TRUE, v = v, method = method)
  if (!is.null(df_of)) {
    d <- df_of(ra$J)
    d[is.na(d)] <- means$df[is.na(d)]
    if (!isTRUE(all.equal(d, means$df))) {
      means$response.df <- d
      crit <- pm_ci_crit(level, d)
    }
  }
  ci <- pm_back_ci(function(x) pm_work_h(w)$exact(x, seq_along(x)), w$m - crit*w$s, w$m + crit*w$s, NULL,
                   attr(trans, "pole"), dom)
  means$response.conf.low <- ci$low
  means$response.conf.high <- ci$high
  list(means = means, work = w)
}

## The warning of attr(ra, "partial"): the means 'rows' average only the cells that can be estimated
pm_partial_warning <- function(rows) {
  warning("average = \"response\": some cells of the means' grid cannot be estimated (factor combinations ",
          "that do not occur: factors confounded in the data). Those means average the back-transformed ",
          "cells that can (", paste(utils::head(rows, 5), collapse = ", "),
          "). To average over all combinations, give the nesting in the formula (G/T) or leave out the ",
          "aliased factor.", call. = FALSE)
}
