## What two engines of ordinal mixed models do in their own way, read once at the entry of every front end (pm_unpad()).

## ordinal::clmm() with one random term of one column fits link = "cloglog" as "loglog" and the other way round
## (ordinal 2026.7.26, and clmm2() too: on data simulated with one link the other name has the higher likelihood; clm(),
## polr() and clmm() with more random terms are right: dev/review-classes-3.md, A12). The estimates and
## SEs are right for the link fitted, not for the one named.
## The link of such a fit is therefore the one that gives its fitted values; 'pm_link_asked' keeps the other for the
## advice (clmm_link_swapped), and 'pm_link_unknown' says that neither gives them or that they cannot be rebuilt (the
## data of a fit with model = FALSE are gone or changed): then the class probabilities may be of the wrong link.
pm_clmm_link <- function(model) {
  asked <- model$link
  other <- switch(asked, cloglog = "loglog", loglog = "cloglog", NULL)
  if (is.null(other) || !is.null(model$pm_link_asked) || isTRUE(model$pm_link_unknown) ||
      length(model$ST) != 1 || length(model$ST[[1]]) != 1) {
    return(model)
  }
  off <- tryCatch({
    bar <- pm_findbars(stats::formula(model))[[1]]
    dat <- mf <- model[["model"]]
    if (is.null(mf)) {                                        # (model = FALSE: from the data of the call)
      dat <- suppressWarnings(pm_fit_rows(model))
      v <- intersect(all.vars(stats::formula(model)), names(dat))
      dat <- dat[stats::complete.cases(dat[v]), , drop = FALSE]
      mf <- stats::model.frame(model$terms, dat)
    }
    y <- as.integer(factor(stats::model.response(mf), levels = model$y.levels))
    X <- stats::model.matrix(stats::delete.response(model$terms), mf, contrasts.arg = model$contrasts)
    b <- model$beta[!is.na(model$beta)]
    z <- stats::model.matrix(stats::as.formula(call("~", bar[[2]])), dat)
    u <- as.vector(model$ranef)[as.integer(factor(model$gfList[[1]]))]
    eta <- drop(X[, names(b), drop = FALSE] %*% b) + drop(z) * u
    o <- stats::model.offset(mf)
    if (!is.null(o)) eta <- eta + o
    th <- c(-Inf, as.vector(model$tJac %*% model$alpha), Inf)
    vapply(c(asked, other), function(l) {
      F <- pm_ord_link_fd(l)[[1]]
      max(abs(F(th[y + 1L] - eta) - F(th[y] - eta) - model$fitted.values))
    }, numeric(1))
  }, error = function(e) NULL)
  if (length(off) != 2 || anyNA(off) || min(off) > 1e-6) {
    model$pm_link_unknown <- TRUE
  } else if (off[[1]] > 1e-6) {
    model$link <- other
    model$pm_link_asked <- asked
  }
  model
}

## Advice: such a fit
pm_advice_clmm_link <- function(model) {
  if (!inherits(model, "clmm")) return(NULL)
  if (isTRUE(model$pm_link_unknown)) {
    return(pm_advice("clmm_link_swapped", paste0(
      "ordinal::clmm() with one random term can fit link = \"cloglog\" as \"loglog\" and the other way round, and ",
      "this fit could not be checked (its data were not found or differ): class probabilities may be of the wrong ",
      "link. Refit with model = TRUE."), "caution"))
  }
  asked <- model$pm_link_asked
  if (is.null(asked)) return(NULL)
  pm_advice("clmm_link_swapped", paste0(
    "This clmm was asked for link = \"", asked, "\" but its fitted values are those of \"", model$link,
    "\" (a fault of ordinal::clmm() with one random term): the results here are for \"", model$link, "\". For a ",
    asked, " model refit with link = \"", model$link, "\"."), "caution")
}

## glmmTMB fits of its ordinal() family: a cumulative link model, P(Y <= j) = F(theta_j - eta), as ordinal::clmm(). Its
## intercept is fixed at 0 and its row of vcov() is NA (every SE was: dev/review-classes-3.md, A4). Marked
## 'pm_tmb_ord' (one of pm_ord_classes), it gives its parts to pm_ord_parts() and then all that a clmm gives for the
## means: latent means, class probabilities, their SEs.
pm_tmb_is_ordinal <- function(model) {
  inherits(model, "glmmTMB") && identical(model$modelInfo$family$family, "ordinal")
}

## The parts of such a fit for pm_ord_parts(). The thresholds are functions of the parameters psi,
## theta_j = log(e_1 + ... + e_j) - log(e_(j+1) + ... + e_(J-1) + 1), e = exp(psi), so their covariance is J V J'.
pm_tmb_ord_parts <- function(model) {
  pm_need_tmb()
  if (isTRUE(model$modelInfo$REML)) {
    stop("predictmeans needs an ordinal() fit of glmmTMB by maximum likelihood: refit with REML = FALSE.",
         call. = FALSE)
  }
  zi <- stats::formula(model, component = "zi")
  if (!is.null(zi) && !identical(deparse1(zi), "~0")) {
    stop("predictmeans does not handle an ordinal() fit of glmmTMB with zero inflation.", call. = FALSE)
  }
  b <- glmmTMB::fixef(model)$cond
  b <- b[names(b) != "(Intercept)"]
  par <- model$fit$par
  V <- model$sdr$cov.fixed
  ib <- which(names(par) == "beta")
  ip <- which(names(par) == "psi")
  est <- names(b)[!is.na(b)]
  if (is.null(V) || length(ib) != length(est) || max(abs(par[ib] - b[est]), 0) > 1e-8) {
    stop("The ordinal() fit of glmmTMB has no usable covariance matrix of its coefficients.", call. = FALSE)
  }
  e <- exp(par[ip])
  k <- length(e)
  up <- cumsum(e)
  lo <- rev(cumsum(rev(c(e[-1], 1))))
  D <- outer(seq_len(k), seq_len(k), function(j, i) ifelse(i <= j, e[i] / up[j], -e[i] / lo[j]))
  lev <- model$modelInfo$ord_levels
  lev <- if (is.null(lev)) as.character(seq_len(k + 1L)) else as.character(lev)
  A <- rbind(cbind(diag(length(ib)), matrix(0, length(ib), k)), cbind(matrix(0, k, length(ib)), D))
  cut <- paste(lev[-(k + 1L)], lev[-1], sep = "|")
  i <- c(ib, ip)
  W <- A %*% V[i, i, drop = FALSE] %*% t(A)
  dimnames(W) <- list(c(est, cut), c(est, cut))
  list(b = b, alpha = stats::setNames(log(up) - log(lo), cut), J = diag(k), V = W,
       link = model$modelInfo$family$link, levels = lev, sb = 1, st = -1, family = "cumulative", probs = NULL)
}
