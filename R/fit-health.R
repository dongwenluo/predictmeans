## Fit health (dev/review-advice-health.md): problems of the fitted model itself, found by the same check for every
## class predictmeans handles (through the adapter generics) and reported by every front end through the advice
## engine (R/advice.R, pm_health_advice()):
##   aliased      coefficients the fit could not estimate (NA in pm_coef(); lme4's dropped columns) and the factor
##                pairs confounded in the data that explain them
##   boundary     coefficients at the boundary of the parameter space on a non-identity link: an estimate that
##                diverges (|b| m > boundary_est, m the column's scale) with a huge, non-finite or degenerate SE
##                (SE m > boundary_se, or |b|/SE > boundary_z): quasi-separation in a GLM or GLMM, a zero-inflation probability or a dispersion
##                parameter at its bound; their Wald SEs and p-values are meaningless
##   engine_nan   the engine's own SEs are not finite while the covariance predictmeans uses is (semireg fits:
##                the covariance given the variance estimates, pm_sr_info())
##   vcov_bad     the covariance predictmeans uses has non-finite SEs for estimated coefficients
##   sparse       count and binomial responses: levels of the fixed factors with few non-zero responses (they
##                explain a boundary coefficient)
##   few_levels   random-effect grouping factors with fewer than min_re_levels levels (variance poorly estimated)
## Bayesian fits (draws, no Wald SEs) have no fit-health check.

## The coefficient blocks of a fit: list of list(part, est, se, link, X, family). 'se' are those of the
## covariance predictmeans uses (semireg: fit$CovMat).
pm_health_blocks <- function(model) {
  if (inherits(model, "semireg")) {
    semer <- model$semer
    b <- pm_sr_beta(semer)
    s <- stats::sigma(semer)
    se <- sqrt(pmax(Matrix::diag(model$CovMat)[seq_along(b)], 0)) * s
    blocks <- list(list(part = "cond", est = b, se = stats::setNames(as.numeric(se), names(b)),
                        link = pm_health_link(semer), X = pm_health_X(semer), family = pm_health_family(semer)))
    if (inherits(semer, "glmmTMB")) blocks <- c(blocks, pm_health_tmb_extra(semer))
    return(blocks)
  }
  if (inherits(model, "glmmTMB")) {
    b <- glmmTMB::fixef(model)$cond
    V <- tryCatch(as.matrix(stats::vcov(model)$cond), error = function(e) NULL)
    est <- b[!is.na(b)]
    se <- if (is.null(V)) rep(NA_real_, length(est)) else sqrt(pmax(diag(V), 0))[names(est)]
    return(c(list(list(part = "cond", est = est, se = stats::setNames(as.numeric(se), names(est)),
                       link = pm_health_link(model), X = pm_health_X(model), family = pm_health_family(model))),
             pm_health_tmb_extra(model)))
  }
  b <- pm_coef(model)
  est <- b[!is.na(b)]
  V <- tryCatch(as.matrix(pm_vcov(model)), error = function(e) NULL)
  # SEs only where each coefficient can be matched to its row of the covariance (by name, or by position when the
  # covariance has no names and the same size); otherwise unknown (NA, never reported as not usable)
  se <- rep(NA_real_, length(est))
  known <- FALSE
  if (!is.null(V)) {
    d <- sqrt(pmax(diag(V), 0))
    if (!is.null(names(d)) && all(names(est) %in% names(d))) {
      se <- d[names(est)]
      known <- TRUE
    } else if (is.null(names(d)) && length(d) == length(est)) {
      se <- d
      known <- TRUE
    }
  }
  list(list(part = "cond", est = est, se = stats::setNames(as.numeric(se), names(est)), link = pm_health_link(model),
            X = pm_health_X(model), family = pm_health_family(model), known = known))
}

## glmmTMB's zero-inflation and dispersion blocks (their own links)
pm_health_tmb_extra <- function(model) {
  fx <- glmmTMB::fixef(model)
  V <- tryCatch(stats::vcov(model, full = FALSE), error = function(e) NULL)
  one <- function(part, link) {
    b <- fx[[part]]
    if (!length(b)) return(NULL)
    se <- if (is.null(V[[part]])) rep(NA_real_, length(b)) else sqrt(pmax(diag(as.matrix(V[[part]])), 0))
    list(part = part, est = b, se = stats::setNames(as.numeric(se), names(b)), link = link, X = NULL,
         family = pm_health_family(model))
  }
  Filter(Negate(is.null), list(one("zi", "logit"), one("disp", "log")))
}

pm_health_link <- function(fit) {
  # (survival models: the linear predictor is a log hazard or a log time)
  if (inherits(fit, c("coxph", "coxme", "survreg"))) return("log")
  l <- tryCatch(stats::family(fit)$link, error = function(e) NULL)
  if (is.null(l) && inherits(fit, c("polr", "clm", "clmm"))) l <- if (inherits(fit, "polr")) fit$method else fit$link
  if (is.null(l)) "identity" else as.character(l)[1]
}

pm_health_family <- function(fit) {
  f <- tryCatch(stats::family(fit)$family, error = function(e) NULL)
  if (is.null(f)) NA_character_ else as.character(f)[1]
}

pm_health_X <- function(fit) {
  X <- tryCatch(if (inherits(fit, c("merMod", "glmmTMB"))) lme4::getME(fit, "X") else stats::model.matrix(fit),
                error = function(e) NULL)
  if (is.null(X)) NULL else as.matrix(X)
}

## The scale of each coefficient's column: 1 for the intercept and 0/1 columns (factor contrasts), else two SDs (a
## covariate's change over most of its data), so the limits do not depend on a covariate's units
pm_health_scale <- function(X, nm) {
  vapply(nm, function(j) {
    if (is.null(X) || !j %in% colnames(X)) return(1)
    x <- X[, j]
    if (all(x %in% c(0, 1))) 1 else max(2 * stats::sd(x), .Machine$double.eps)
  }, numeric(1))
}

## The fit-health findings of a fit (list; NULL for Bayesian fits or when nothing can be read)
pm_fit_health <- function(model) {
  if (pm_is_bayes(model)) return(NULL)
  tryCatch(pm_fit_health_(model), error = function(e) NULL)
}

pm_fit_health_ <- function(model) {
  lim <- pm_advice_limits
  fit <- pm_fit(model)
  blocks <- pm_health_blocks(model)
  bnd <- do.call(rbind, lapply(blocks, function(bl) {
    if (identical(bl$link, "identity") || !length(bl$est) || isFALSE(bl$known)) return(NULL)
    m <- pm_health_scale(bl$X, names(bl$est))
    # (the SE of a diverging estimate is huge, not finite, or degenerate: MASS::polr reports SE 3e-8 for an
    # estimate of 19 when a level has all its responses in one class, |z| = 6e8)
    big <- abs(bl$est) * m > lim$boundary_est &
      (!is.finite(bl$se) | bl$se * m > lim$boundary_se | abs(bl$est) > lim$boundary_z * bl$se)
    if (!any(big)) return(NULL)
    data.frame(part = bl$part, term = names(bl$est)[big], estimate = unname(bl$est[big]), se = unname(bl$se[big]),
               link = bl$link, family = bl$family, stringsAsFactors = FALSE)
  }))
  cond <- blocks[[1]]
  vcov_bad <- if (length(cond$est) && !isFALSE(cond$known)) names(cond$est)[!is.finite(cond$se)] else character(0)
  engine_nan <- FALSE
  if (inherits(model, "semireg") && inherits(fit, "glmmTMB")) {
    Ve <- tryCatch(as.matrix(stats::vcov(fit)$cond), error = function(e) NULL)
    engine_nan <- !is.null(Ve) && !all(is.finite(sqrt(diag(Ve))[names(cond$est)])) && !length(vcov_bad)
  }
  # random-effect grouping factors with few levels (semireg: not its smooth blocks)
  ng <- pm_check_re_levels(fit)
  if (inherits(model, "semireg")) ng <- ng[!names(ng) %in% names(pm_sr_block_vars(model))]
  few <- ng[!is.na(ng) & ng < lim$min_re_levels]
  list(aliased = pm_health_aliased(model, fit), boundary = bnd, vcov_bad = vcov_bad, engine_nan = engine_nan,
       few_levels = if (length(few)) few,
       pdHess = if (inherits(fit, "glmmTMB")) isTRUE(fit$sdr$pdHess) else NA,
       sparse = if (!is.null(bnd)) pm_health_sparse(model, fit))
}

## Aliased coefficients and the confounded factor pairs that explain them
pm_health_aliased <- function(model, fit) {
  b <- tryCatch(pm_coef(if (inherits(model, "semireg")) fit else model), error = function(e) NULL)
  drop <- names(b)[is.na(b)]
  if (inherits(fit, "merMod")) drop <- union(drop, names(attr(lme4::getME(fit, "X"), "col.dropped")))
  if (!length(drop)) return(NULL)
  mf <- tryCatch(stats::model.frame(fit), error = function(e) NULL)
  pairs <- list()
  if (!is.null(mf)) {
    facs <- pm_fixed_factors(model, mf)
    facs <- facs[vapply(facs, function(f) any(startsWith(drop, f) | grepl(paste0(":", f), drop, fixed = TRUE)) ||
                          length(facs) > 1, logical(1))]
    tt <- tryCatch(stats::terms(pm_nobars(stats::formula(model))), error = function(e) NULL)
    if (length(facs) > 1 && !is.null(tt)) pairs <- pm_confounded_pairs(mf, facs, tt)
  }
  list(terms = drop, pairs = pairs)
}

## Count and binomial responses: levels of the fixed factors with fewer than sparse_min non-zero responses
pm_health_sparse <- function(model, fit) {
  fam <- pm_health_family(fit)
  if (is.na(fam) || !grepl("poisson|binom|nbinom|negative|genpois|compois|truncated|bernoulli", fam, ignore.case = TRUE)) {
    return(NULL)
  }
  mf <- tryCatch(stats::model.frame(fit), error = function(e) NULL)
  if (is.null(mf)) return(NULL)
  y <- stats::model.response(mf)
  if (is.matrix(y)) y <- y[, 1]
  y <- as.numeric(y)
  facs <- pm_fixed_factors(model, mf)
  out <- do.call(rbind, lapply(facs, function(f) {
    g <- factor(mf[[f]])
    nz <- tapply(y > 0, g, sum)
    n <- tapply(y, g, length)
    few <- which(nz < pm_advice_limits$sparse_min)
    if (!length(few)) return(NULL)
    data.frame(factor = f, level = names(nz)[few], nonzero = as.integer(nz[few]), n = as.integer(n[few]),
               stringsAsFactors = FALSE)
  }))
  out
}
