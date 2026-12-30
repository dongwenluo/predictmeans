## The covariance of the coefficients of fits by maximum likelihood whose own numerical Hessian cannot be trusted
## (glmer, glmmTMB, polr, clmm), and fits that stopped short of the maximum.
##
## glmer() takes second derivatives of the deviance with one step (1e-4) for every parameter. For a covariate far from 0
## (a year such as 2021) or in small or large units the columns of X are nearly collinear, or the step does not fit the
## size of the coefficient, and vcov() is wrong without a word: SEs of slopes 1.5% off with x about 100, half with x
## about 300, a tenth of the right one with raw years (2026-12-30; dev/sim-raw-years/). Here the same derivatives are
## taken along orthonormal columns, each with a step of its own size. Ordinary fits keep lme4's numbers.

## The orthonormal columns of X, as Rinv (b = Rinv g, X b = Q g), when a numerical Hessian in the coefficients of X with
## one step for all is not accurate; else NULL. Three things count: 'pivot', the part of a column that the ones before
## it leave, relative to the column; 'size', that of the column itself; 'spread', the size of the part left (for second
## differences of a likelihood). The defaults are those of glmer (SEs of ordinary fits right to about 0.5%); each
## other engine has its own, measured (dev/sim-raw-years/thresholds.R).
pm_x_hard <- function(X, pivot = 0.05, size = c(0.1, 50), spread = 0.02) {
  if (is.null(X)) return(NULL)                                # (a fit without its data: the engine's own numbers)
  rms <- sqrt(colMeans(X^2))
  if (any(!is.finite(rms) | rms == 0)) return(NULL)
  q <- qr(sweep(X, 2, rms, "/"), tol = 1e-11)
  r <- abs(diag(qr.R(q)))
  if (q$rank < ncol(X)) return(NULL)
  # (the size of a column where it is not 0: a rare level of a factor is not a small unit)
  s <- rms / sqrt(colMeans(X != 0))
  if (min(r) > pivot * max(r) && min(s) > size[1] && max(s) < size[2] && min(s[q$pivot] * r / max(r)) > spread) {
    return(NULL)
  }
  backsolve(qr.R(q), diag(ncol(X)))[order(q$pivot), , drop = FALSE] / rms
}

## list(vcov (of the fixed effects), theta (of the variance parameters)) from the Hessian of the deviance in
## (theta, beta), or NULL when lme4's own is good enough or not used by vcov(), or this one failed (pm_hard_failed()).
pm_glmer_info <- function(model) {
  out <- pm_glmer_hessian(model)
  if (!isTRUE(out$failed)) out
}

pm_glmer_hessian <- function(model) {
  H <- model@optinfo$derivs$Hessian
  b <- lme4::fixef(model)
  if (!inherits(model, "glmerMod") || is.null(H)) return(NULL)
  X <- as.matrix(lme4::getME(model, "X"))
  Rinv <- pm_x_hard(X)
  if (is.null(Rinv)) return(NULL)
  vp <- pm_mer_varpar(model)
  k <- length(vp$varpar)
  if (nrow(H) != k + length(b)) return(NULL)
  key <- list(b, vp$varpar, H)
  if (identical(pm_glmer_cache$key, key)) return(pm_glmer_cache$value)
  f <- pm_glmm_devfun(model)
  # the SEs along the columns, given theta (the size of the steps)
  Rq <- solve(Rinv)
  se <- sqrt(rowSums((Rq %*% as.matrix(stats::sigma(model)^2 * model@pp$unsc())) * Rq))
  v <- list(varpar = c(vp$varpar, se), size = c(vp$size, se), shift = c(vp$shift, 0 * se),
            known = c(vp$known, logical(length(se))))
  V <- tryCatch(pm_varpar_vcov(v, function(p) f(c(p[seq_len(k)], b + drop(Rinv %*% (p[-seq_len(k)] - se))))),
                error = function(e) NULL)
  j <- k + seq_along(b)
  out <- if (!is.null(V) && all(is.finite(V)) && all(diag(V)[j] > 0)) {
    Vb <- pm_sym(Rinv %*% tcrossprod(V[j, j, drop = FALSE], Rinv))
    list(vcov = structure(Vb, dimnames = list(names(b), names(b))), theta = V[seq_len(k), seq_len(k), drop = FALSE])
  }
  if (is.null(out)) {
    pm_hard_message("glmer")
    out <- list(failed = TRUE)
  }
  pm_glmer_cache$key <- key
  pm_glmer_cache$value <- out
  out
}

## (one front end asks several times: the last fit is kept)
pm_glmer_cache <- new.env(parent = emptyenv())

## A glmmTMB fit with the covariance of its parameters from TMB's exact gradient differenced along orthonormal columns
## (optimHess() as glmmTMB calls it, but in the units of the linear predictors): its own is wrong with a covariate in
## large units or far from 0 (SEs 0.4% off with x in hundreds, half of the right ones or double in thousands). Every
## function of glmmTMB then reads it (sdr$cov.fixed). For pm_unpad(), the entry of every front end; the fit itself when
## its columns are ordinary, or for REML, whose fixed effects have an exact precision.
## A dispersion far beyond its limit (log size 30: no overdispersion) has a flat likelihood whose derivatives are
## rounding error, of any size and sign, and the error reaches the others: the Hessian is then taken with the dispersion
## at pm_tmb_disp_at(), where the likelihood is smooth, and it is held known (as pm_tmb_vcov_full()).
## A search that stopped far from the maximum can leave a Hessian that is not positive definite in the variance
## parameters or in a zero-inflation part that has run to 0: the covariance of the coefficients is then the one given
## the variance parameters (as lme4's), and pm_ml_short() says so.
pm_tmb_rescale <- function(model) {
  sdr <- model$sdr
  if (is.null(sdr$cov.fixed) || isTRUE(sdr$pm_rescaled) || isTRUE(model$modelInfo$REML)) return(model)
  par <- model$fit$par
  Tm <- diag(length(par))
  hard <- FALSE
  for (part in list(c("beta", "X"), c("betazi", "Xzi"), c("betadisp", "Xdisp"))) {
    j <- which(names(par) == part[1])
    X <- if (length(j)) tryCatch(as.matrix(glmmTMB::getME(model, part[2])), error = function(e) NULL)
    if (is.null(X) || ncol(X) != length(j)) next              # (coefficients mapped together: as they are)
    Rinv <- pm_x_hard(X, pivot = 0.01, size = c(0.01, 150), spread = 0)       # (its gradient is exact)
    if (is.null(Rinv)) next
    Tm[j, j] <- Rinv * sqrt(nrow(X))
    hard <- TRUE
  }
  lim <- pm_tmb_disp_limit(model)
  to <- if (isTRUE(lim$reached)) pm_tmb_disp_at(model, lim$family)
  if (!hard && (is.null(to) || abs(lim$est) <= abs(to) + 5)) return(model)
  flat <- if (!is.null(to)) which(names(par) == "betadisp")
  par0 <- if (!is.null(to) && abs(lim$est) > abs(to)) replace(par, flat, to) else par
  key <- list(par, sdr$cov.fixed, sdr$gradient.fixed)
  if (identical(pm_tmb_cache$key, key)) return(pm_tmb_with(model, pm_tmb_cache, hard))
  H <- tryCatch({
    env <- model$obj$env
    keep <- mget(c("last.par", "last.par.best", "value.best", "last.par1"), envir = env, ifnotfound = list(NULL))
    on.exit(for (nm in names(keep)) if (!is.null(keep[[nm]])) assign(nm, keep[[nm]], envir = env))
    at <- function(z) as.vector(par0 + Tm %*% z)
    stats::optimHess(numeric(length(par)), function(z) as.numeric(model$obj$fn(at(z))),
                     function(z) as.vector(model$obj$gr(at(z)) %*% Tm))
  }, error = function(e) NULL)
  vp <- which(names(par) %in% c("betadisp", "theta", "psi", "thetazi", "thetadisp"))
  got <- if (!is.null(H)) pm_tmb_inverse(H, Tm, vp, flat)
  short <- is.null(got) && !is.null(H)
  if (short) got <- pm_tmb_inverse(pm_tmb_flat_zi(model, H, Tm), Tm, vp, vp)
  if (is.null(got) && hard) pm_hard_message("glmmTMB")        # (glmmTMB's own, with its advice)
  pm_tmb_cache$key <- key
  pm_tmb_cache$V <- got$V
  pm_tmb_cache$H <- got$H
  pm_tmb_cache$short <- short
  pm_tmb_with(model, pm_tmb_cache, hard)
}

## The Hessian H with the zero-inflation coefficients whose likelihood is flat (a probability p of about 0) given their
## own information, p (1 - p) of a Bernoulli variable, instead of its rounding error: SEs of thousands, as glmmTMB's.
pm_tmb_flat_zi <- function(model, H, Tm) {
  par <- model$fit$par
  zi <- which(names(par) == "betazi")
  flat <- abs(diag(H)[zi]) < 1e-4
  if (!any(flat)) return(H)
  X <- as.matrix(glmmTMB::getME(model, "Xzi"))
  if (ncol(X) != length(zi)) return(H)
  p <- stats::plogis(as.vector(X %*% par[zi]))
  info <- colSums(p * (1 - p) * (X %*% Tm[zi, zi])^2)[flat]
  zi <- zi[flat]
  H[zi, ] <- H[, zi] <- 0
  H[cbind(zi, zi)] <- pmax(info, 1e-12)
  H
}

## list(V, H (in the fit's parameters)) from the Hessian H along the columns Tm, the parameters 'known' held at their
## estimates; NULL when it is not positive definite. 'vp': the variance parameters. One where the likelihood is flat (a
## variance at 0, a dispersion at its limit) is known too, as in pm_tmb_vcov_full(). In H a known parameter has a
## precision of 1e8 (no variance, for TMB's joint precision).
pm_tmb_inverse <- function(H, Tm, vp, known) {
  H <- pm_sym(H)
  known <- union(known, vp[abs(diag(H)[vp]) < 1e-4])
  H[known, ] <- H[, known] <- 0
  H[cbind(known, known)] <- 1e8
  ok <- !seq_len(nrow(H)) %in% known
  R <- tryCatch(chol(H[ok, ok, drop = FALSE]), error = function(e) NULL)
  if (is.null(R)) return(NULL)
  V <- matrix(NA_real_, nrow(H), nrow(H))
  V[ok, ok] <- pm_sym(Tm[ok, ok] %*% tcrossprod(chol2inv(R), Tm[ok, ok]))
  Ti <- solve(Tm)
  list(V = V, H = pm_sym(crossprod(Ti, H %*% Ti)))
}

pm_tmb_with <- function(model, got, hard) {
  if (is.null(got$V)) {
    model$sdr$pm_failed <- hard                               # (pm_hard_failed())
    return(model)
  }
  model$sdr$cov.fixed[] <- got$V
  model$sdr$pm_rescaled <- TRUE
  model$sdr$pm_hessian <- got$H
  model$sdr$pm_short <- got$short
  model
}

## The log dispersion at which a fit without overdispersion is evaluated: the SEs are those of the poisson or binomial
## fit to about 1e-6. The variance is mu (1 + mu/size) (nbinom2), with trials for mu (beta-binomial): the limit moves
## with the largest count or number of trials (at log size 15 the SEs were 15% too large with a mean of 1e6). mu (1 +
## phi) of nbinom1 has one limit for all means; closer to 0 its likelihood is rounding error with large counts.
pm_tmb_disp_at <- function(model, family) {
  if (grepl("nbinom1", family, fixed = TRUE)) return(-12)
  dat <- model$obj$env$data
  15 + log(max(1, if (family == "betabinomial") dat$size else dat$yobs, na.rm = TRUE))
}

## (every front end asks: the last fit is kept)
pm_tmb_cache <- new.env(parent = emptyenv())

## Where the covariance of a fit with such a covariate can't be computed again, the fit's own is used, with a word.
## The message comes once per fit; the results carry it as advice each time (vcov_far_covariate, R/advice.R).
pm_hard_message <- function(fun) message(pm_hard_text(fun))
pm_hard_text <- function(fun) {
  paste0("The standard errors of this ", fun, " fit may be wrong: a covariate is far from 0 (such as a year) or in ",
         "very large or small units, and they could not be computed again. Centre or rescale it, e.g. ",
         "I(year - 2000), and refit: the model is the same.")
}

## "glmer" or "glmmTMB" when that is so for this fit, else NULL.
pm_hard_failed <- function(model) {
  if (inherits(model, "glmerMod")) {
    if (isTRUE(pm_quiet(pm_glmer_hessian(model))$failed)) "glmer"
  } else if (inherits(model, "glmmTMB")) {
    if (isTRUE(model$sdr$pm_failed)) "glmmTMB"
  }
}

## TMB's report of a glmmTMB fit with the joint precision of (fixed, random) parameters: sdreport() differences the
## gradient again, so with a covariate far from 0 it is given the Hessian of pm_tmb_rescale().
pm_tmb_joint <- function(model) {
  H <- pm_tmb_rescale(model)$sdr$pm_hessian
  if (is.null(H)) return(TMB::sdreport(model$obj, getJointPrecision = TRUE))
  TMB::sdreport(model$obj, par.fixed = model$fit$par, hessian.fixed = H, getJointPrecision = TRUE)
}

## The score and the information of a polr() fit at its estimates, exact (polr's covariance is optim()'s numerical
## Hessian: with raw years the SE of a slope came out as 0.00008 for 0.042). With a = zeta_k - eta and
## b = zeta_(k-1) - eta of an observation in class k, l = w log(F(a) - F(b)). list(score, info), or NULL when the parts
## of the fit are not found.
pm_polr_info <- function(model) {
  tryCatch({
    mf <- pm_polr_frame(model)
    b <- model$coefficients
    X <- pm_polr_X(model)[, names(b), drop = FALSE]
    zeta <- model$zeta
    y <- as.integer(factor(stats::model.response(mf), levels = model$lev))
    w <- stats::model.weights(mf)
    if (is.null(w)) w <- rep(1, length(y))
    link <- pm_ord_link_fd(model$method)
    d1 <- function(x) ifelse(is.finite(x), link[[2]](x), 0)
    d2 <- function(x) ifelse(is.finite(x), pm_ord_link_d2(model$method)(x), 0)
    up <- c(zeta, Inf)[y] - model$lp
    lo <- c(-Inf, zeta)[y] - model$lp
    p <- link[[1]](up) - link[[1]](lo)
    if (max(abs(p - model$fitted.values[cbind(seq_along(y), y)])) > 1e-6) return(NULL)
    U <- cbind(-X, outer(y, seq_along(zeta), "=="))
    L <- cbind(-X, outer(y - 1L, seq_along(zeta), "=="))
    gu <- d1(up) / p
    gl <- -d1(lo) / p
    UL <- crossprod(U, w * gu * gl * L)
    info <- crossprod(U, w * (gu^2 - d2(up) / p) * U) + crossprod(L, w * (gl^2 + d2(lo) / p) * L) + UL + t(UL)
    nm <- c(names(b), names(zeta))
    list(score = stats::setNames(drop(crossprod(U, w * gu) + crossprod(L, w * gl)), nm),
         info = structure(info, dimnames = list(nm, nm)))
  }, error = function(e) NULL)
}

## The model frame of a polr() fit. With model = FALSE from its call (MASS's own way back passes model = FALSE on and
## fails); pm_polr_info() checks that it gives the fitted values.
pm_polr_frame <- function(model) {
  if (is.data.frame(model$model)) return(model$model)
  cl <- model$call
  cl <- cl[c(1L, match(c("formula", "data", "subset", "weights", "na.action"), names(cl), 0L))]
  cl[[1L]] <- quote(stats::model.frame)
  cl$formula <- model$terms
  cl$drop.unused.levels <- TRUE
  eval(cl, environment(model$terms))
}

## The design of a polr() fit with the columns it kept (polr() drops aliased ones, its model.matrix() does not); NULL
## when the data are gone.
pm_polr_X <- function(model) {
  tryCatch({
    X <- stats::model.matrix(stats::delete.response(model$terms), pm_polr_frame(model), contrasts.arg = model$contrasts)
    X[, colnames(X) %in% c("(Intercept)", names(model$coefficients)), drop = FALSE]
  }, error = function(e) NULL)
}

## A polr() fit without its data whose own Hessian says that a covariate is far from 0: nothing can be checked. (Scaled
## to 1 on its diagonal, the Hessian has pivots near 0 when a covariate and the thresholds are nearly collinear.)
pm_polr_blind_stop <- function(model) {
  H <- model$Hessian
  if (is.null(H)) return(invisible())
  s <- sqrt(abs(diag(H)))
  R <- tryCatch(chol(H / outer(s, s)), error = function(e) NULL)
  if (is.null(R) || min(diag(R)) < 0.05) {
    pm_adapter_stop("This polr fit keeps no data (model = FALSE) and its data are not found, and its standard errors ",
                    "may be wrong: a covariate seems to be far from 0 (such as a year). Refit with model = TRUE, or ",
                    "centre the covariate.")
  }
}

## The derivative of the density of a cumulative link (pm_ord_link_fd()).
pm_ord_link_d2 <- function(link) {
  f <- pm_ord_link_fd(link)[[2]]
  switch(link, logistic = , logit = function(x) f(x) * (1 - 2 * stats::plogis(x)),
         probit = function(x) -x * f(x),
         cloglog = function(x) f(x) * (1 - exp(x)),
         loglog = function(x) f(x) * (exp(-x) - 1),
         cauchit = function(x) -2 * x * f(x) / (1 + x^2))
}

## The inverse of an information matrix whatever the units of its parameters; NULL when it is not positive definite.
pm_info_inv <- function(info) {
  s <- sqrt(diag(info))
  if (any(!is.finite(s) | s == 0)) return(NULL)
  V <- tryCatch(chol2inv(chol(info / outer(s, s))) / outer(s, s), error = function(e) NULL)
  if (!is.null(V)) dimnames(V) <- dimnames(info)
  V
}

## clmm() differences its likelihood with one step for all, as glmer(), and keeps nothing to do it again: where that can
## be off by more than 1%, a stop that says what to do. Measured: 2% at a pivot of 0.015, 2.5% at a spread of 0.004,
## and in some fits 30 to 70% at a size of 200.
pm_clmm_hard_stop <- function(model) {
  X <- tryCatch(stats::model.matrix(stats::delete.response(model$terms), model$model, contrasts.arg = model$contrasts),
                error = function(e) NULL)
  if (is.null(X)) return(invisible())
  X <- X[, colnames(X) %in% c("(Intercept)", names(model$beta)), drop = FALSE]
  if (!is.null(pm_x_hard(X, pivot = 0.017, size = c(0.01, 150), spread = 0.006))) {
    pm_adapter_stop("The standard errors of this clmm fit can be wrong: a covariate is far from 0 (such as a year) or ",
                    "in large or very small units, where clmm()'s numerical derivatives can fail. Centre or rescale ",
                    "it, e.g. I(year - 2000), and refit: the model is the same.")
  }
}

## Any fit that stopped short of its optimum, for pm_short_advice(); NULL when it did not.
pm_fit_short <- function(model) {
  s <- pm_lmm_short(model)
  if (is.null(s)) pm_ml_short(model) else s
}

## A fit by maximum likelihood that stopped short: list(fun, gain (in the log-likelihood, from one Newton step; NA: not
## known), hard (its columns are far from 0 or in odd units)), or NULL. By the rule of pm_lmm_short(): 0.01 in the
## deviance, a tenth of a standard error. For the optimisers that stop on a small change of the
## likelihood only: polr(), multinom(), glmmTMB(); and coxph() with a frailty.
pm_ml_short <- function(model) {
  got <- tryCatch({
    if (inherits(model, "polr")) {
      s <- pm_polr_info(model)
      list(fun = "polr", g = s$score, V = if (!is.null(s)) pm_info_inv(s$info), X = pm_polr_X(model))
    } else if (inherits(model, "multinom") && !isTRUE(model$decay > 0) && !isTRUE(model$censored)) {
      X <- stats::model.matrix(stats::terms(model), stats::model.frame(model), contrasts.arg = model$contrasts)
      list(fun = "multinom", g = as.vector(crossprod(X, as.vector(model$weights) * pm_multinom_resid(model))),
           V = pm_multinom_V(model, X), X = X)
    } else if (inherits(model, "glmmTMB") && !is.null(model$sdr$gradient.fixed)) {
      list(fun = "glmmTMB", g = as.vector(model$sdr$gradient.fixed), V = model$sdr$cov.fixed,
           X = as.matrix(glmmTMB::getME(model, "X")))
    } else if (inherits(model, "coxph.penal")) {
      # (frailty: the inner search fails with nearly collinear columns; coxph() centres each column itself)
      X <- stats::model.matrix(model)
      X <- X[, colnames(X) %in% names(stats::coef(model)), drop = FALSE]
      if (is.null(pm_x_hard(sweep(X, 2, colMeans(X)), size = c(0, Inf)))) return(NULL)
      return(list(fun = "coxph", gain = NA, hard = TRUE))
    }
  }, error = function(e) NULL)
  if (is.null(got$V) || length(got$g) != nrow(got$V)) return(NULL)
  hard <- !is.null(pm_x_hard(got$X))
  # (a dispersion that ran to its limit: with such a covariate it can be the search that failed; a Hessian that is not
  # positive definite: not a maximum)
  if (got$fun == "glmmTMB" && (isTRUE(model$sdr$pm_short) || hard && isTRUE(pm_tmb_disp_limit(model)$reached))) {
    return(list(fun = got$fun, gain = NA, hard = hard))
  }
  ok <- is.finite(diag(got$V))                                # (a parameter at its limit is known)
  got$g <- got$g[ok]
  got$V <- got$V[ok, ok, drop = FALSE]
  gain <- sum(got$g * (got$V %*% got$g)) / 2
  if (!is.finite(gain) || gain < 0.005) return(NULL)
  list(fun = got$fun, gain = gain, hard = hard)
}

## The residuals of the classes of a multinom fit, without the reference class.
pm_multinom_resid <- function(model) {
  P <- as.matrix(model$fitted.values)
  R <- as.matrix(model$residuals)
  if (ncol(P) > 1) R[, -1, drop = FALSE] else R
}
