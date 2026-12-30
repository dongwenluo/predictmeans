## Fit health (dev/review-advice-health.md): problems of the fitted model itself, found by the same check for every
## class predictmeans handles (through the adapter generics) and reported by every front end through the advice
## engine (R/advice.R, pm_health_advice()):
##   aliased      coefficients the fit could not estimate (NA in pm_coef(); lme4's dropped columns; glmmTMB's
##                zero-inflation part) and the factor pairs confounded in the data that explain them
##   boundary     fitted values at the boundary of the parameter space on a non-identity link: some fitted cell (a
##                distinct row of the design) has a link-scale SE above boundary_se_eta (on a log or logit scale an
##                SE of 10 is a factor of e^10: never an ordinary estimate), or a coefficient over boundary_est has
##                a degenerate SE (below boundary_se_min; MASS::polr gives SE 3e-8 for an estimate of 19 when a
##                level has all its responses in one class). Fitted cells, not raw coefficients: their link-scale
##                SEs do not depend on the response's units, offsets or where a covariate is centred (a log-scale
##                intercept of 11.5 for counts near 1e5, or of -500 for a covariate in years, is not a boundary).
##                Also glmmTMB's zero-inflation part at its bound, and a negative binomial whose size goes to
##                infinity (the Poisson limit). Quasi-separation: their Wald SEs and p-values are meaningless.
##   engine_nan   the engine's own SEs are not finite while the covariance predictmeans uses is (semireg fits:
##                the covariance given the variance estimates, pm_sr_info())
##   vcov_bad     the covariance predictmeans uses has non-finite SEs for estimated coefficients
##   sparse       levels of the fixed factors with few responses of one kind (non-zero counts, events or
##                non-events, events of a Cox model): they explain a boundary
##   few_levels   random-effect grouping factors with fewer than min_re_levels levels (variance poorly estimated)
##   separated    sparse levels with no response of one kind (complete separation), and for semireg fits the
##                smooths of those levels (separated_smooths): curves fitted to no information
##   loglik_na    the fit's logLik() is NA (no AIC, BIC or likelihood-ratio test from it)
##   hard         the SEs of a glmer or glmmTMB fit with raw years could not be computed again (pm_hard_failed())
##   short        an lmer() fit that stopped short of its REML (or ML) optimum (pm_lmm_short(), R/re-terms.R)
## Bayesian fits (draws, no Wald SEs) have no fit-health check.

## The coefficient blocks of a fit: list of list(part, est, V (covariance aligned with est, or NULL), link, X (design
## whose columns include names(est), or NULL), known (FALSE: the covariance could not be matched to est)).
## The covariance is the one predictmeans uses (semireg: fit$CovMat).
pm_health_blocks <- function(model) {
  if (inherits(model, "semireg")) {
    semer <- model$semer
    b <- pm_sr_beta(semer)
    V <- as.matrix(model$CovMat)[seq_along(b), seq_along(b), drop = FALSE] * stats::sigma(semer)^2
    dimnames(V) <- list(names(b), names(b))
    blocks <- list(list(part = "cond", est = b, V = V, link = pm_health_link(semer), X = pm_health_X(semer)))
    if (inherits(semer, "glmmTMB")) blocks <- c(blocks, pm_health_tmb_extra(semer))
    return(blocks)
  }
  if (inherits(model, "glmmTMB")) {
    b <- glmmTMB::fixef(model)$cond
    est <- b[!is.na(b)]
    V <- tryCatch(pm_vcov(model)[names(est), names(est), drop = FALSE], error = function(e) NULL)
    return(c(list(list(part = "cond", est = est, V = V, link = pm_health_link(model), X = pm_health_X(model))),
             pm_health_tmb_extra(model)))
  }
  if (inherits(model, "multinom")) {
    # (one block per category against the reference: logit scale)
    cf <- stats::coef(model)
    cf <- if (is.matrix(cf)) cf else matrix(cf, 1, dimnames = list(model$lev[2], names(cf)))
    X <- pm_health_X(model)
    Vall <- tryCatch(pm_multinom_V(model, labels = as.vector(t(outer(rownames(cf), colnames(cf), paste, sep = ":")))),
                     error = function(e) NULL)
    return(lapply(rownames(cf), function(k) {
      nm <- paste0(k, ":", colnames(cf))
      V <- if (!is.null(Vall) && all(nm %in% rownames(Vall))) Vall[nm, nm, drop = FALSE]
      if (!is.null(V)) dimnames(V) <- list(colnames(cf), colnames(cf))
      list(part = "cond", est = cf[k, ], V = V, link = "logit", X = X, label = k, known = !is.null(V))
    }))
  }
  if (inherits(model, "vglm")) {
    est <- stats::coef(model)
    X <- tryCatch(as.matrix(stats::model.matrix(model, type = "vlm")), error = function(e) NULL)
    V <- tryCatch(as.matrix(stats::vcov(model)), error = function(e) NULL)
    return(list(list(part = "cond", est = est, V = V, link = "logit", X = X, known = !is.null(V))))
  }
  b <- pm_coef(model)
  est <- b[!is.na(b)]
  Vf <- tryCatch(as.matrix(pm_vcov(model)), error = function(e) NULL)
  # the covariance only where each coefficient can be matched to its row (by name, or by position when it has no
  # names and the same size); otherwise unknown (never reported as not usable)
  V <- NULL
  if (!is.null(Vf)) {
    if (!is.null(rownames(Vf)) && all(names(est) %in% rownames(Vf))) {
      V <- Vf[names(est), names(est), drop = FALSE]
    } else if (is.null(rownames(Vf)) && nrow(Vf) == length(est)) {
      V <- Vf
      dimnames(V) <- list(names(est), names(est))
    }
  }
  list(list(part = "cond", est = est, V = V, link = pm_health_link(model), X = pm_health_X(model),
            known = !is.null(V)))
}

## glmmTMB's zero-inflation block (logit; SEs from the full covariance, its "zi~" rows) and, for a negative
## binomial or beta-binomial, its dispersion (one-sided: only the Poisson or binomial limit is a boundary)
pm_health_tmb_extra <- function(model) {
  fx <- glmmTMB::fixef(model)
  out <- list()
  b <- fx$zi
  b <- b[!is.na(b)]
  if (length(b)) {
    Vf <- tryCatch(pm_tmb_vcov_full(model), error = function(e) NULL)
    nm <- paste0("zi~", names(b))
    V <- if (!is.null(Vf) && all(nm %in% rownames(Vf))) Vf[nm, nm, drop = FALSE]
    if (!is.null(V)) dimnames(V) <- list(names(b), names(b))
    X <- tryCatch(as.matrix(lme4::getME(model, "Xzi")), error = function(e) NULL)
    out$zi <- list(part = "zi", est = b, V = V, link = "logit", X = X, known = TRUE)
  }
  lim <- pm_tmb_disp_limit(model)                                      # (R/adapter.R)
  if (!is.null(lim)) out$disp <- c(list(part = "disp", V = NULL, link = "log", X = NULL, known = TRUE), lim)
  out
}

pm_health_link <- function(fit) {
  # (survival models: the linear predictor is a log hazard, or for survreg the time on the distribution's scale:
  # log for weibull, exponential, lognormal and loglogistic, the time itself for gaussian, logistic, t, extreme)
  if (inherits(fit, c("coxph", "coxme"))) return("log")
  if (inherits(fit, "survreg")) {
    d <- if (is.character(fit$dist)) survival::survreg.distributions[[fit$dist]]
    return(if (!is.null(d) && is.function(d$trans)) "log" else "identity")
  }
  if (inherits(fit, "betareg")) return(as.character(fit$link$mean$name))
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

## The boundary rows of one block: the coefficients involved, or NULL. The rule (see the top of the file): a fitted
## cell (distinct design row) with a link-scale SE over boundary_se_eta or not finite (with a finite covariance), or
## a degenerate coefficient SE; without a design, a coefficient over boundary_est with SE over boundary_se_eta.
pm_health_boundary_block <- function(bl) {
  lim <- pm_advice_limits
  # (only links whose scale does not depend on the response's units: an SE over 10 on a log or logit scale is a
  # boundary whatever the data; on an identity, inverse or sqrt scale it is a matter of units)
  if (!pm_health_scale_free(bl$link) || !length(bl$est) || isFALSE(bl$known)) return(NULL)
  est <- bl$est
  if (bl$part == "disp") {
    # (negative binomial: log size above boundary_est is a size near infinity, a Poisson)
    if (!isTRUE(bl$reached)) return(NULL)
    return(data.frame(part = "disp", term = bl$family, estimate = unname(est[[1]]), se = NA_real_, link = bl$link,
                      degenerate = FALSE, stringsAsFactors = FALSE))
  }
  V <- bl$V
  # (a negative variance is no SE: NaN, as the SEs that use it)
  se <- if (is.null(V)) rep(NA_real_, length(est)) else {
    dv <- diag(V); ifelse(!is.na(dv) & dv < 0, NaN, sqrt(pmax(dv, 0)))
  }
  names(se) <- names(est)
  finite_V <- !is.null(V) && all(is.finite(V))
  X <- bl$X
  use_cells <- finite_V && !is.null(X) && all(names(est) %in% colnames(X))
  cell_bad <- FALSE
  if (use_cells) {
    Xu <- X[, names(est), drop = FALSE]
    Xu <- Xu[!duplicated(pm_row_key(Xu)), , drop = FALSE]
    se_eta <- sqrt(pmax(rowSums((Xu %*% V) * Xu), 0))
    cell_bad <- any(se_eta > lim$boundary_se_eta)
  }
  # coefficients named: those with a huge or non-finite SE (when a cell is at the boundary, or no cells could be
  # formed), and those with a degenerate SE (not the intercept)
  icpt <- names(est) %in% c("(Intercept)", "Intercept")
  degenerate <- !icpt & abs(est) > lim$boundary_est & is.finite(se) & se < lim$boundary_se_min
  huge <- (!is.finite(se) | se > lim$boundary_se_eta) & abs(est) > lim$boundary_est
  big <- degenerate | if (use_cells) (cell_bad & (!is.finite(se) | se > lim$boundary_se_eta)) else huge
  if (!isTRUE(any(big))) return(NULL)
  data.frame(part = bl$part, term = paste0(if (!is.null(bl$label)) paste0(bl$label, ": "), names(est)[big]),
             estimate = unname(est[big]), se = unname(se[big]), link = bl$link, degenerate = unname(degenerate[big]),
             stringsAsFactors = FALSE)
}

## Links on which a coefficient's size and SE do not depend on the response's units (the boundary rule's links)
pm_health_scale_free <- function(link) {
  length(link) == 1 && !is.na(link) &&
    link %in% c("log", "logit", "probit", "cloglog", "cauchit", "loglog", "logistic", "logitlink", "loglink",
                "probitlink", "clogloglink", "cauchitlink", "logloglink")
}

## The kind of response, for the wording and the sparse levels: "ordinal", "cox", "binomial", "count" or "other"
pm_health_kind <- function(fit) {
  if (inherits(fit, c(pm_ord_classes, "pm_catfit"))) return("ordinal")
  if (inherits(fit, c("coxph", "coxme"))) return("cox")
  fam <- pm_health_family(fit)
  if (is.na(fam)) return("other")
  if (grepl("^(binomial|quasibinomial|bernoulli|betabinomial)", fam)) return("binomial")
  if (grepl("poisson|nbinom|negative|genpois|compois|truncated", fam, ignore.case = TRUE)) return("count")
  "other"
}

## The fit-health findings of a fit (list; NULL for Bayesian fits or when nothing can be read)
pm_fit_health <- function(model) {
  if (pm_is_bayes(model)) return(NULL)
  tryCatch(pm_fit_health_(model), error = function(e) NULL)
}

## The smooth part of a semireg fit's covariance: "smooth coefficients" when a variance is not finite or negative,
## or the matrix is clearly not positive semi-definite (an eigenvalue below -1e-8 of the largest); else none.
pm_health_semireg_vbad <- function(CovMat) {
  V <- as.matrix(CovMat)
  dv <- diag(V)
  if (any(!is.finite(dv) | dv < 0)) return("smooth coefficients")
  e <- eigen((V + t(V)) / 2, symmetric = TRUE, only.values = TRUE)$values
  if (min(e) < -1e-8 * max(abs(e))) "smooth coefficients (covariance not positive semi-definite)" else character(0)
}

pm_fit_health_ <- function(model) {
  lim <- pm_advice_limits
  fit <- pm_fit(model)
  blocks <- pm_health_blocks(model)
  bnd <- do.call(rbind, lapply(blocks, pm_health_boundary_block))
  cond <- blocks[[1]]
  # (not finite, or negative: a covariance with negative variances gives NaN SEs)
  vcov_bad <- if (length(cond$est) && !isFALSE(cond$known) && !is.null(cond$V)) {
    dv <- diag(cond$V)
    names(cond$est)[!is.finite(dv) | dv < 0]
  } else character(0)
  # semireg: the curves use the whole covariance, smooth coefficients too (review of 2026-12-08)
  if (inherits(model, "semireg") && !length(vcov_bad)) vcov_bad <- pm_health_semireg_vbad(model$CovMat)
  engine_nan <- FALSE
  if (inherits(model, "semireg") && inherits(fit, "glmmTMB")) {
    Ve <- tryCatch(as.matrix(stats::vcov(fit)$cond), error = function(e) NULL)
    engine_nan <- !is.null(Ve) && !all(is.finite(sqrt(diag(Ve))[names(cond$est)])) && !length(vcov_bad)
  }
  # random-effect grouping factors with few levels (semireg: not its smooth blocks)
  ng <- pm_check_re_levels(fit)
  if (inherits(model, "semireg")) ng <- ng[!names(ng) %in% names(pm_sr_block_vars(model))]
  # a one-level group that carries a basis given as a matrix (pdIdent(~ Z - 1) | one): a smoothing variance, not one
  # estimated from few groups (advice random_matrix says what such a term means); other groups are kept
  if (any(ng == 1, na.rm = TRUE)) ng <- ng[!names(ng) %in% attr(pm_matrix_random(model), "groups")]
  few <- ng[!is.na(ng) & ng < lim$min_re_levels]
  kind <- pm_health_kind(fit)
  sparse <- if (!is.null(bnd) && any(bnd$part == "cond")) pm_health_sparse(model, fit, kind)
  # complete separation: the rows where the fit runs to the boundary (pm_health_sep_rows()); the levels with no
  # response of one kind among them name it, and for semireg and gam fits the smooths of those levels
  mf <- if (!is.null(bnd) && any(bnd$part == "cond") && kind %in% c("binomial", "count", "cox"))
    tryCatch(stats::model.frame(fit), error = function(e) NULL)
  S <- if (!is.null(mf)) tryCatch(pm_health_sep_rows(fit, cond, kind, mf, sparse), error = function(e) NULL)
  coxc <- if (!is.null(S) && kind == "cox") pm_health_cox_parts(mf)$const
  # (glmmTMB with a zero-inflation part that can run to p0 = 1 on the separated rows alone: their zeros are explained
  # either way, so the conditional means there have no limit of one sign)
  zi_free <- !is.null(S) && pm_health_zi_free(fit, S)
  # (separated rows on which the fitted zero-inflation probability is 1, e.g. through a covariate of ziformula: their
  # zeros are explained by it, so they do not constrain the conditional mean (sign 0))
  zi_one <- if (!is.null(S)) pm_health_zi_one(fit, S)
  sgn <- if (!is.null(S)) pm_health_sep_sign(mf, kind, S)
  if (any(zi_one)) sgn[zi_one] <- 0
  sep <- if (!is.null(sparse) && !is.null(S)) {
    sp <- sparse[sparse$k == 0, , drop = FALSE]
    sp[vapply(seq_len(nrow(sp)), function(i) all(S[as.character(mf[[sp$factor[i]]]) == sp$level[i] &
                                                     attr(S, "keep")]), logical(1)), , drop = FALSE]
  }
  sep_sm <- character(0)
  if (inherits(model, "semireg") && NROW(sep)) {
    bl <- names(pm_sr_block_vars(model))
    keys <- gsub("[^[:alnum:]]", "", paste0(sep$factor, sep$level))
    sep_sm <- bl[vapply(gsub("[^[:alnum:]]", "", bl), function(b) any(endsWith(b, keys)), logical(1))]
  } else if (inherits(fit, "gam") && NROW(sep)) {
    # (mgcv: a smooth with 'by' a factor, one per level; its by variable and level name it exactly)
    hit <- vapply(fit$smooth, function(sm) {
      lv <- if (is.null(sm$by.level)) NA_character_ else as.character(sm$by.level)
      any(sm$by == sep$factor & lv == sep$level, na.rm = TRUE)
    }, logical(1))
    sep_sm <- vapply(fit$smooth, `[[`, "", "label")[hit]
  }
  # (a class without a logLik method, a quasi family or glmmPQL (no likelihood by design) is not a failed fit: only
  # an NA from the method counts)
  ll <- if (pm_health_family(fit) %in% c("quasi", "quasibinomial", "quasipoisson") || inherits(fit, "glmmPQL")) NULL else
    tryCatch(suppressWarnings(as.numeric(stats::logLik(fit))), error = function(e) NULL)
  list(aliased = pm_health_aliased(model, fit), boundary = bnd, vcov_bad = vcov_bad, engine_nan = engine_nan,
       few_levels = if (length(few)) few, kind = kind, gam_reml = pm_health_gam_reml(fit),
       collinear = pm_health_collinear(fit), hard = pm_hard_failed(fit),
       short = if (is.null(s <- pm_lmm_short(fit))) pm_ml_short(fit) else s,
       pdHess = if (inherits(fit, "glmmTMB")) isTRUE(fit$sdr$pdHess) else NA,
       sparse = sparse, separated = if (NROW(sep)) sep, separated_smooths = sep_sm,
       sep_dir = if (!is.null(S)) pm_health_sep_dir(cond, S, cox = coxc),               # (pm_separated_rows())
       sep_label = if (!is.null(S)) pm_health_sep_label(model, mf, S),
       sep_cone = if (!is.null(S) && !zi_free) tryCatch(pm_health_sep_cone(cond, S, sgn,
                                                               pm_health_gam_penalty(fit, colnames(cond$X)[colnames(cond$X) %in% names(cond$est)]),
                                                               cox = coxc), error = function(e) NULL),
       zi_explains = any(zi_one), loglik_na = length(ll) == 1 && is.na(ll))
}

## Columns of an lme4 fit nearly collinear with the ones before (pm_x_basis(), R/kr.R): its estimates lose digits
pm_health_collinear <- function(fit) {
  if (inherits(fit, "merMod")) pm_x_basis(lme4::getME(fit, "X"))$columns
}

## The method of a gam whose smoothing parameters depend on the aliased coefficients, or NULL: with an estimated scale
## mgcv's REML (P-REML, P-ML) counts them (an empty cell, 21 rows: variance ratio 6.11, lmer 4.97); ML, GCV, NCV and
## bam's fREML do not.
pm_health_gam_reml <- function(fit) {
  if (inherits(fit, "gam") && length(fit$sp) && isTRUE(fit$scale.estimated) &&
      isTRUE(fit$rank < length(fit$coefficients)) && isTRUE(fit$method %in% c("REML", "P-REML", "P-ML"))) fit$method
}

## Aliased coefficients and the confounded factor pairs that explain them
pm_health_aliased <- function(model, fit) {
  b <- tryCatch(pm_coef(if (inherits(model, "semireg")) fit else model), error = function(e) NULL)
  drop <- names(b)[is.na(b)]
  if (inherits(model, "pm_mvfit")) drop <- unique(model$parts$xnames[model$parts$col[is.na(b)]])   # (in each response)
  if (inherits(fit, "merMod")) drop <- union(drop, names(attr(lme4::getME(fit, "X"), "col.dropped")))
  if (inherits(fit, "glmmTMB")) {
    z <- glmmTMB::fixef(fit)$zi
    drop <- union(drop, if (length(z)) paste0("zi: ", names(z)[is.na(z)]))
  }
  if (!length(drop)) return(NULL)
  mf <- tryCatch(stats::model.frame(fit), error = function(e) NULL)
  pairs <- list()
  if (!is.null(mf)) {
    facs <- pm_fixed_factors(model, mf)
    tt <- tryCatch(stats::terms(pm_nobars(stats::formula(model))), error = function(e) NULL)
    if (length(facs) > 1 && !is.null(tt)) pairs <- pm_confounded_pairs(mf, facs, tt)
  }
  list(terms = drop, pairs = pairs)
}

## Levels of the fixed factors with few responses of one kind (fewer than sparse_min): count responses, non-zero
## counts; binomial, events or non-events; Cox models, events. NULL for other responses.
pm_health_sparse <- function(model, fit, kind = pm_health_kind(fit)) {
  if (!kind %in% c("count", "binomial", "cox")) return(NULL)
  mf <- tryCatch(stats::model.frame(fit), error = function(e) NULL)
  if (is.null(mf)) return(NULL)
  y <- stats::model.response(mf)
  if (kind == "cox") {
    ev <- as.numeric(y[, ncol(y)])
    non <- NULL
  } else if (is.matrix(y)) {
    ev <- as.numeric(y[, 1])
    non <- as.numeric(y[, 2])
  } else {
    y <- if (kind == "binomial") pm_health_binary(y) else as.numeric(y)
    ev <- y > 0
    non <- if (kind == "binomial") y < 1
  }
  facs <- pm_fixed_factors(model, mf)
  # (a factor's coefficients are differences from one level only with treatment coding: contr.treatment's first
  # level, contr.SAS's last; with other codings (contr.sum, contr.poly) no level is a reference)
  ctr <- tryCatch(attr(pm_health_X(fit), "contrasts"), error = function(e) NULL)
  if (is.null(ctr)) ctr <- tryCatch(fit$contrasts, error = function(e) NULL)
  ref_level <- function(f, g) {
    cf <- ctr[[f]]
    if (is.null(cf)) cf <- if (is.ordered(mf[[f]])) "contr.poly" else "contr.treatment"
    if (identical(cf, "contr.treatment")) levels(g)[1] else if (identical(cf, "contr.SAS")) utils::tail(levels(g), 1)
    else NA_character_
  }
  do.call(rbind, lapply(facs, function(f) {
    g <- factor(mf[[f]])
    rl <- ref_level(f, g)
    n <- tapply(rep(1, length(g)), g, sum)
    a <- tapply(ev, g, sum)
    rows <- data.frame(factor = f, level = names(a), what = if (kind == "count") "non-zero" else "events",
                       k = as.integer(a), n = as.integer(n), ref = names(a) %in% rl, stringsAsFactors = FALSE)
    if (!is.null(non)) {
      b <- tapply(non, g, sum)
      rows <- rbind(rows, data.frame(factor = f, level = names(b), what = "non-events", k = as.integer(b),
                                     n = as.integer(n), ref = names(b) %in% rl, stringsAsFactors = FALSE))
    }
    rows[rows$k < pm_advice_limits$sparse_min, , drop = FALSE]
  }))
}

## Complete separation, from the data: the rows where the fit runs to the boundary. IRLS of the fixed-effect design
## on its distinct rows (binomial: logit, for any link of that family; counts: Poisson log; the model's offset; the
## gam penalty at the fitted smoothing parameters), with step-halving, from the fit's fixed coefficients to
## convergence of the deviance, then one more Newton step: at a finite maximum likelihood estimate the linear
## predictor no longer moves, on separated rows it keeps moving (about 1 per step for these links), whatever the
## level, cell or covariate that separates them. Random effects are penalised, so they do not change which rows
## separate; rows with prior weight 0 carry no data. Checked against detectseparation's linear program on binomial
## glm fits (dev/separation-reference.R). Cox fits, and a check that fails or does not converge: the rows of levels
## with no responses of one kind (pm_health_sep_levels()). A logical vector over the rows of the model frame, or NULL.
pm_health_sep_rows <- function(fit, cond, kind, mf, sparse) {
  if (kind == "cox") return(pm_health_sep_levels(mf, sparse))
  r <- tryCatch(pm_health_sep_irls(fit, cond, kind, mf), error = function(e) NULL)
  if (is.null(r)) pm_health_sep_levels(mf, sparse) else if (any(r)) r
}

## The rows of the levels with no responses of one kind (pm_health_sparse(), k = 0), or NULL
pm_health_sep_levels <- function(mf, sparse) {
  sp <- sparse[sparse$k == 0, , drop = FALSE]
  if (!NROW(sp)) return(NULL)
  keep <- pm_health_keep(mf)
  S <- Reduce(`|`, lapply(seq_len(nrow(sp)), function(i) as.character(mf[[sp$factor[i]]]) == sp$level[i])) & keep
  structure(S, keep = keep)
}

## Rows that carry data: a finite, positive prior weight
pm_health_keep <- function(mf) {
  w <- mf[["(weights)"]]
  if (is.null(w)) rep(TRUE, nrow(mf)) else is.finite(w) & w > 0
}

## A binomial response as events (0/1, or proportions): a factor's first level is a failure, as in glm()
pm_health_binary <- function(y) {
  if (is.factor(y)) as.numeric(y != levels(y)[1]) else as.numeric(y)
}

## The offset of the fit's linear predictor (0 when none); stops when it cannot be read
pm_health_offset <- function(fit, mf) {
  o <- if (inherits(fit, "glmmTMB")) fit$obj$env$data$offset else if (inherits(fit, "merMod")) fit@resp$offset else
    if (is.list(fit) && !is.null(fit$offset)) fit$offset else stats::model.offset(mf)
  n <- nrow(mf)
  if (is.null(o)) return(rep(0, n))
  if (length(o) == 1) o <- rep(o, n)
  if (length(o) != n || !all(is.finite(o))) stop("the offset cannot be read")
  as.numeric(o)
}

## A key of each row of X: equal rows, equal keys; different rows differ (weights sqrt(prime), independent over the
## rationals; elementwise sums, so the same arithmetic for every row)
pm_row_key <- function(X) {
  p <- ncol(X)
  pr <- 2:max(3, ceiling(p * (log(p + 1) + log(log(p + 2)) + 3)))
  for (k in pr[pr <= sqrt(max(pr))]) pr <- pr[pr == k | pr %% k != 0]
  w <- sqrt(pr[seq_len(p)])
  key <- numeric(nrow(X))
  for (j in seq_len(p)) key <- key + X[, j] * w[j]
  key
}

pm_health_sep_irls <- function(fit, cond, kind, mf) {
  X <- cond$X
  if (is.null(X) || nrow(X) != nrow(mf)) stop("no design")
  X <- X[, colnames(X) %in% names(cond$est), drop = FALSE]
  if (!ncol(X)) stop("no design")
  keep <- pm_health_keep(mf)
  w <- mf[["(weights)"]]
  if (is.null(w)) w <- rep(1, nrow(mf))
  y <- stats::model.response(mf)
  if (is.matrix(y)) {
    s <- as.numeric(y[, 1])
    n <- s + as.numeric(y[, 2])
  } else if (kind == "binomial") {
    y <- pm_health_binary(y)
    n <- if (all(y %in% c(0, 1), na.rm = TRUE)) rep(1, length(y)) else w
    s <- y * n
  } else {
    s <- as.numeric(y)
    n <- rep(1, length(s))
  }
  o <- pm_health_offset(fit, mf)
  keep <- keep & is.finite(s) & n > 0
  # (distinct rows; binomial rows also by offset. Counts summed over equal rows: Poisson with offset
  # log(sum(exp(offset))), exact)
  key <- pm_row_key(if (kind == "binomial") cbind(X[keep, , drop = FALSE], o[keep]) else X[keep, , drop = FALSE])
  g <- match(key, unique(key))
  first <- !duplicated(key)
  Xd <- X[keep, , drop = FALSE][first, , drop = FALSE]
  sd <- as.vector(tapply(s[keep], g, sum))
  nd <- as.vector(tapply(n[keep], g, sum))
  bin <- kind == "binomial"
  f <- if (bin) stats::binomial() else stats::poisson()
  yy <- if (bin) sd / nd else sd
  wd <- if (bin) nd else rep(1, length(sd))
  off <- if (bin) o[keep][first] else log(as.vector(tapply(exp(o[keep]), g, sum)))
  # (gam: the smooths are penalised, so only their unpenalised part can run to the boundary: the penalty at the
  # fitted smoothing parameters is added as extra rows; a linear predictor is capped at 500, where it counts as run)
  Pr <- pm_health_gam_penalty(fit, colnames(Xd))
  np <- NROW(Pr)
  Xa <- rbind(Xd, Pr)
  eta_of <- function(b) pmin(pmax(drop(Xd %*% b) + off, -500), 500)
  pdev <- function(b) sum(f$dev.resids(yy, f$linkinv(eta_of(b)), wd)) + if (np) sum(drop(Pr %*% b)^2) else 0
  newton <- function(b) {
    eta <- eta_of(b)
    mu <- f$linkinv(eta)
    me <- f$mu.eta(eta)
    z <- eta - off + (yy - mu) / me
    ww <- wd * me^2 / f$variance(mu)
    bad <- !is.finite(z) | !is.finite(ww)
    z[bad] <- (eta - off)[bad]
    ww[bad] <- 0
    sw <- sqrt(c(ww, rep(1, np)))
    q <- stats::.lm.fit(Xa * sw, c(z, rep(0, np)) * sw)
    bn <- rep(0, ncol(Xa))
    r <- seq_len(q$rank)
    bn[q$pivot[r]] <- q$coefficients[r]
    bn
  }
  b <- cond$est[colnames(Xd)]
  b[!is.finite(b)] <- 0
  dv <- pdev(b)
  conv <- FALSE
  for (it in seq_len(50)) {
    bn <- newton(b)
    dn <- pdev(bn)
    h <- 0
    while ((!is.finite(dn) || dn > dv + 1e-10 * abs(dv)) && h < 30) {
      bn <- (b + bn) / 2
      dn <- pdev(bn)
      h <- h + 1
    }
    if (!is.finite(dn)) stop("no finite deviance")
    conv <- abs(dn - dv) < 1e-8 * (abs(dn) + 0.1)
    b <- bn
    dv <- dn
    if (conv) break
  }
  if (!conv) stop("not converged")
  e1 <- eta_of(b)
  e2 <- eta_of(newton(b))
  mv <- abs(e2 - e1) > 1e-3 | abs(e2) >= 500
  S <- rep(FALSE, nrow(mf))
  S[keep] <- mv[g]
  structure(S, keep = keep)
}

## The penalty of a gam at its fitted smoothing parameters as rows R with R'R = sum sp_j S_j (columns 'cols'), or NULL
pm_health_gam_penalty <- function(fit, cols) {
  if (!inherits(fit, "gam") || !length(fit$smooth)) return(NULL)
  P <- matrix(0, length(cols), length(cols), dimnames = list(cols, cols))
  k <- 0
  for (sm in fit$smooth) {
    idx <- match(names(stats::coef(fit))[sm$first.para:sm$last.para], cols)
    for (S in sm$S) {
      k <- k + 1
      if (anyNA(idx)) next
      P[idx, idx] <- P[idx, idx] + fit$full.sp[k] * S
    }
  }
  e <- eigen(P, symmetric = TRUE)
  keep <- e$values > 1e-10 * max(e$values, 1e-300)
  if (!any(keep)) return(NULL)
  R <- sqrt(e$values[keep]) * t(e$vectors[, keep, drop = FALSE])
  colnames(R) <- cols
  R
}

## The directions in which the fit runs to the boundary: the null space of X without the separated rows S (one SVD of
## the R of a QR of the distinct rows: same right singular vectors). Along them the likelihood keeps rising, so every
## combination with a component there (a separated level's mean, its slope, a pair with it) has no finite MLE; every
## combination in the row space of the other rows has the finite MLE of the fit to those rows (Clarkson and Jennrich
## 1991). Cox fits: a constant added to the linear predictor (one per stratum) changes nothing, so the null space is
## that of [constants, X] without the constants' rows (a reference level with no events; pm_health_cox_parts()). A
## matrix with orthonormal columns, rows named by coefficient; NULL when there is none.
pm_health_sep_dir <- function(cond, S, cox = NULL) {
  X <- cond$X[, colnames(cond$X) %in% names(cond$est), drop = FALSE]
  keep <- attr(S, "keep")
  if (is.null(keep)) keep <- rep(TRUE, length(S))
  nc <- if (is.null(cox)) 0L else ncol(cox)
  if (nc) X <- cbind(cox, X)
  Xo <- X[keep & !S, , drop = FALSE]
  Xo <- Xo[!duplicated(pm_row_key(Xo)), , drop = FALSE]
  D <- pm_null_rows(Xo, ncol(Xo))
  if (nc && NCOL(D)) {
    D <- D[-seq_len(nc), , drop = FALSE]
    sv <- svd(D, nv = 0)
    D <- sv$u[, sv$d > 1e-8, drop = FALSE]
  }
  if (!NCOL(D)) return(NULL)
  dimnames(D) <- list(colnames(X)[seq_len(ncol(X) - nc) + nc], rep("separation", ncol(D)))
  D
}

## Whether a glmmTMB zero-inflation design has a direction that is 0 on the rows not separated and not 0 on the
## separated rows S (ziformula = ~A with a level of zeros): p0 can then go to 1 there alone
pm_health_zi_free <- function(fit, S) {
  if (!inherits(fit, "glmmTMB")) return(FALSE)
  Xz <- tryCatch(as.matrix(fit$obj$env$data$Xzi), error = function(e) NULL)
  if (!NCOL(Xz) || nrow(Xz) != length(S)) return(FALSE)
  keep <- attr(S, "keep")
  if (is.null(keep)) keep <- rep(TRUE, length(S))
  Xo <- Xz[keep & !S, , drop = FALSE]
  Nz <- pm_null_rows(Xo[!duplicated(pm_row_key(Xo)), , drop = FALSE], ncol(Xz))
  NCOL(Nz) > 0 && any(abs(Xz[keep & S, , drop = FALSE] %*% Nz) > 1e-8)
}

## The separated rows S of a glmmTMB fit on which the fitted zero-inflation probability is 1 (to 1e-8); logical
pm_health_zi_one <- function(fit, S) {
  out <- rep(FALSE, length(S))
  if (!inherits(fit, "glmmTMB") || !NCOL(fit$obj$env$data$Xzi)) return(out)
  p0 <- tryCatch(suppressWarnings(as.numeric(stats::predict(fit, type = "zprob"))), error = function(e) NULL)
  if (length(p0) != length(S)) return(out)
  S & !is.na(p0) & p0 >= 1 - 1e-8
}

## Cox fits: the constants the partial likelihood ignores (one column per stratum, 'const') and whether each row is
## at risk at an event time of its stratum ('risk'; a row never at risk, or with weight 0, does not enter the partial
## likelihood, so its coefficients are free, not separated)
pm_health_cox_parts <- function(mf) {
  y <- stats::model.response(mf)
  st <- grep("^strata\\(", names(mf))
  g <- if (length(st)) interaction(mf[st], drop = TRUE) else factor(rep(1, nrow(mf)))
  cnt <- identical(attr(y, "type"), "counting")
  start <- if (cnt) as.numeric(y[, 1]) else rep(-Inf, nrow(mf))
  stop <- as.numeric(y[, if (cnt) 2 else 1])
  keep <- pm_health_keep(mf)                          # (a row with prior weight 0 is not in the partial likelihood)
  ev <- as.numeric(y[, ncol(y)]) > 0 & keep
  risk <- rep(FALSE, nrow(mf))
  for (l in levels(g)) {
    i <- which(g == l)
    te <- sort(unique(stop[i][ev[i]]))
    if (!length(te)) next
    k <- findInterval(start[i], te)        # (the first event time after start: te[k + 1])
    risk[i] <- k < length(te) & te[pmin(k + 1, length(te))] <= stop[i]
  }
  const <- outer(as.integer(g), seq_len(nlevels(g)), "==") + 0
  list(const = const, risk = risk & keep)
}

## What separates, in words: levels of a model factor all of whose rows are separated, then cells of two factors,
## of three, ..., then the rows left ("k of n rows, along a covariate").
pm_health_sep_label <- function(model, mf, S) {
  keep <- attr(S, "keep")
  if (is.null(keep)) keep <- rep(TRUE, length(S))
  facs <- intersect(pm_fixed_factors(model, mf), names(mf))
  if (all(S[keep])) {
    cov <- tryCatch(setdiff(all.vars(stats::delete.response(stats::terms(pm_nobars(stats::formula(model))))), facs),
                    error = function(e) character(0))
    return(paste0("every row", if (length(cov)) " (the response is split by the covariates)"))
  }
  lab <- character(0)
  cov <- rep(FALSE, length(S))
  for (m in seq_along(facs)) {
    for (fs in utils::combn(facs, m, simplify = FALSE)) {
      g <- do.call(paste, c(lapply(mf[fs], as.character), sep = ":"))
      for (l in unique(g[S & !cov])) {
        r <- g == l & keep
        if (all(S[r])) {
          lab <- c(lab, paste(paste(fs, collapse = ":"), l))
          cov <- cov | r
        }
      }
    }
    if (!any(S & !cov)) break
  }
  left <- S & !cov
  if (any(left)) {
    within <- if (length(facs)) paste0(" within ", facs[1], " ", paste(unique(as.character(mf[[facs[1]]][left])),
                                                                        collapse = ", "))
    lab <- c(lab, paste0(sum(left), " of ", sum(keep), " rows, along a covariate", within))
  }
  lab
}

## The sign of each separated row's limit: -1 where its linear predictor runs to -Inf (no events, a zero count, a Cox
## level without events), +1 to +Inf (only events), 0 for a Cox row never at risk at an event time (no constraint);
## NA when a row has neither (no limit can be signed)
pm_health_sep_sign <- function(mf, kind, S) {
  t <- rep(NA_real_, length(S))
  if (kind == "cox") {
    t[S] <- ifelse(pm_health_cox_parts(mf)$risk[S], -1, 0)
    return(t)
  }
  y <- stats::model.response(mf)
  if (is.matrix(y)) {
    p <- as.numeric(y[, 1]) / (as.numeric(y[, 1]) + as.numeric(y[, 2]))
  } else {
    p <- if (kind == "binomial") pm_health_binary(y) else as.numeric(y)
  }
  t[S & p == 0] <- -1
  if (kind == "binomial") t[S & p == 1] <- 1
  t
}

## The null space of the rows of M (p columns; one SVD of the R of a QR, as pm_health_sep_dir()), orthonormal columns.
## The rank is judged on M with its columns scaled to unit length (as pm_null_space(), R/Kmatrix.R), so that it does
## not depend on the units of a covariate; the null vectors are scaled back (D^-1 N) and orthonormalised.
pm_null_rows <- function(M, p) {
  if (!NROW(M)) return(diag(p))
  d <- sqrt(colSums(M^2))
  d[!is.finite(d) | d == 0] <- 1
  q <- qr(sweep(M, 2, d, "/"))
  sv <- svd(qr.R(q)[, order(q$pivot), drop = FALSE], nu = 0, nv = p)
  dv <- c(sv$d, rep(0, p - length(sv$d)))
  N <- sv$v[, dv <= 1e-8 * max(dv, 1), drop = FALSE] / d
  if (ncol(N)) qr.Q(qr(N)) else N
}

## The directions in which a completely separated fit runs to infinity (Geyer 2009; Clarkson and Jennrich 1991): the
## cone of r with X r = 0 on the other rows (and P r = 0 for a gam penalty) and t_i x_i'r >= 0 on each separated row
## i (t: pm_health_sep_sign(); a row with t = 0 does not constrain). In the limit every separated row goes to t_i Inf,
## so the fit runs through the interior of the cone, and a combination L b goes to +Inf exactly when L r > 0 there: by
## Farkas' lemma, when L is a non-negative combination of the constraint rows t_i x_i (pm_separated_limit()); to -Inf
## when -L is; otherwise it has no limit of one sign. In coordinates of N = null(X_notS; P): pm_cone_make(N, A) with A
## the constraint rows t_i x_i'N; NULL when a sign cannot be read.
pm_health_sep_cone <- function(cond, S, sgn, P = NULL, cox = NULL) {
  X <- cond$X[, colnames(cond$X) %in% names(cond$est), drop = FALSE]
  keep <- attr(S, "keep")
  if (is.null(keep)) keep <- rep(TRUE, length(S))
  sel <- S & keep
  if (!any(sel) || anyNA(sgn[sel])) return(NULL)
  nc <- if (is.null(cox)) 0L else ncol(cox)
  if (nc) X <- cbind(cox, X)
  p <- ncol(X)
  Xo <- X[keep & !S, , drop = FALSE]
  Xo <- Xo[!duplicated(pm_row_key(Xo)), , drop = FALSE]
  if (!is.null(P)) Xo <- rbind(Xo, if (nc) cbind(matrix(0, nrow(P), nc), P) else P)
  N <- pm_null_rows(Xo, p)
  if (!NCOL(N)) return(NULL)
  A <- sgn[sel] * (X[sel, , drop = FALSE] %*% N)
  if (nc) N <- N[-seq_len(nc), , drop = FALSE]
  rownames(N) <- colnames(X)[seq_len(ncol(X) - nc) + nc]
  pm_cone_make(N, A)
}

## The cone generated by the rows of A (coordinates of the columns of N), in a form that is fast to test and does not
## depend on the units of the covariates: columns scaled to unit length ('s'), then whitened by the SVD (A S W has
## orthonormal columns; cone membership is unchanged by an invertible linear map, and a change of units is one), rows
## scaled to unit length; a row f of L N is tested as f S W. When the cone is
## pointed and its span has at most 3 dimensions, its faces are found exactly (the two edge rays in 2, the convex hull
## of a cross-section, grDevices::chull(), in 3): 'H', one inward unit normal per face, f in the cone when H f >= 0.
## Otherwise 'G', the distinct generators, for a non-negative least-squares test (pm_nnls()).
## list(N, s, W (k x r), Vp (k x (k - r), the directions no row constrains), H or G)
pm_cone_make <- function(N, A) {
  A <- as.matrix(A)
  nr <- sqrt(rowSums(A^2))
  A <- A[nr > 1e-10 * max(nr, 1e-300), , drop = FALSE]
  if (!nrow(A)) return(NULL)
  s <- sqrt(colSums(A^2))                        # (columns to unit length first: the rank does not depend on units)
  s <- ifelse(s > 0, 1 / s, 1)
  sv <- svd(sweep(A, 2, s, "*"), nv = ncol(A))   # (all right singular vectors: Vp also when A has fewer rows)
  r <- sum(sv$d > 1e-10 * sv$d[1])
  W <- sv$v[, seq_len(r), drop = FALSE] %*% diag(1 / sv$d[seq_len(r)], r)
  U <- sv$u[, seq_len(r), drop = FALSE]
  U <- U / sqrt(rowSums(U^2))
  U <- U[!duplicated(round(U, 10)), , drop = FALSE]
  out <- list(N = N, s = s, W = W, Vp = sv$v[, -seq_len(r), drop = FALSE])
  ctr <- colMeans(U)
  ctr <- ctr / sqrt(sum(ctr^2))
  pointed <- all(is.finite(ctr)) && min(U %*% ctr) > 1e-8
  H <- if (pointed && r <= 3) pm_cone_faces(U, ctr)
  if (is.null(H)) out$G <- U else out$H <- H
  out$pointed <- pointed
  out
}

## The inward unit normals of the faces of a pointed cone with unit generators U (r <= 3 columns) and an interior
## direction ctr; NULL when they cannot be found
pm_cone_faces <- function(U, ctr) {
  r <- ncol(U)
  if (r == 1L) return(matrix(sign(ctr), 1, 1))
  E <- qr.Q(qr(cbind(ctr, diag(r))))[, -1, drop = FALSE]       # (the cross-section orthogonal to ctr)
  s <- (U %*% E) / drop(U %*% ctr)
  if (r == 2L) {
    g <- U[c(which.min(s), which.max(s)), , drop = FALSE]
    H <- rbind(c(-g[1, 2], g[1, 1]), c(-g[2, 2], g[2, 1]))
  } else {
    v <- grDevices::chull(s[, 1], s[, 2])
    g <- U[v, , drop = FALSE]
    g2 <- g[c(seq_along(v)[-1], 1L), , drop = FALSE]
    H <- cbind(g[, 2] * g2[, 3] - g[, 3] * g2[, 2], g[, 3] * g2[, 1] - g[, 1] * g2[, 3],
               g[, 1] * g2[, 2] - g[, 2] * g2[, 1])
  }
  H <- H * sign(drop(H %*% ctr))
  nh <- sqrt(rowSums(H^2))
  H <- H[nh > 1e-12, , drop = FALSE] / nh[nh > 1e-12]
  if (!nrow(H) || any(U %*% t(H) < -1e-8)) return(NULL)   # (every generator on the inner side of every face)
  H
}

## Whether each row of F (whitened, unit length) lies in the cone (pm_cone_make()), to 1e-9 (a point of a curve between
## two close data values of a separated level is near the cone but, with a polynomial, outside it: NA, not a limit).
## With faces, one product.
## With generators: a row equal to a generator is inside; for the others pm_cone_test(), after a screen by the last
## separating faces found (each certified: G h >= 0, so h'f < 0 puts f outside). Linear in the number of rows.
pm_cone_member <- function(cone, F) {
  if (!is.null(cone$H)) return(apply(F %*% t(cone$H) >= -1e-9, 1, all))
  E <- t(cone$G)
  key <- function(M) do.call(paste, as.data.frame(round(M, 8)))
  res <- key(F) %in% key(cone$G)
  faces <- NULL
  for (i in which(!res)) {
    f <- F[i, ]
    if (!is.null(faces) && any(faces %*% f < -1e-8)) next
    t <- pm_cone_test(E, f)
    res[i] <- t$inside
    if (!t$inside) faces <- rbind(t$face, faces)[seq_len(min(20, NROW(faces) + 1)), , drop = FALSE]
  }
  res
}

## Is f a non-negative combination of the columns of E? Non-negative least squares (pm_nnls()) on the columns most
## aligned with f, adding the columns that would lower the residual until none would (the optimality condition over
## all columns): inside when the residual is 0; else outside, with the separating face h = -r/|r| (E'h >= 0).
pm_cone_test <- function(E, f, tol = 1e-9) {
  m <- ncol(E)
  k <- nrow(E)
  s <- order(drop(crossprod(E, f)), decreasing = TRUE)[seq_len(min(m, 2 * k + 2))]
  repeat {
    fit <- pm_nnls(E[, s, drop = FALSE], f)
    nr <- sqrt(sum(fit$r^2))
    if (nr <= tol) return(list(inside = TRUE))
    v <- drop(crossprod(E, fit$r)) / nr
    add <- setdiff(order(v, decreasing = TRUE)[seq_len(min(m, k))], s)
    add <- add[v[add] > 1e-10]
    if (!length(add)) return(list(inside = FALSE, face = -fit$r / nr))
    s <- c(s, add)
  }
}

## Non-negative least squares min ||E l - f||, l >= 0 (Lawson and Hanson 1974, active set; exact in a finite number of
## steps): list(x = l, r = f - E l); r = 0 when f is a non-negative combination of the columns of E. A column whose
## first least-squares coefficient is not positive (rounding) is set aside, so the loop cannot cycle.
pm_nnls <- function(E, f, tol = 1e-10) {
  m <- ncol(E)
  x <- numeric(m)
  P <- rep(FALSE, m)
  out <- rep(FALSE, m)
  ls <- function(P) {
    z <- numeric(m)
    cz <- qr.coef(qr(E[, P, drop = FALSE]), f)
    cz[is.na(cz)] <- 0
    z[P] <- cz
    z
  }
  w <- drop(crossprod(E, f))
  it <- 0
  while (any(!P & !out & w > tol) && it < 3 * m + 10) {
    it <- it + 1
    j <- which.max(ifelse(P | out, -Inf, w))
    P[j] <- TRUE
    z <- ls(P)
    if (z[j] <= tol) {
      P[j] <- FALSE
      out[j] <- TRUE
      next
    }
    while (any(z[P] <= tol)) {
      neg <- P & z <= tol
      al <- min(x[neg] / (x[neg] - z[neg]))
      x <- x + al * (z - x)
      P <- P & x > tol
      x[!P] <- 0
      z <- if (any(P)) ls(P) else numeric(m)
    }
    x <- z
    out[] <- FALSE
    w <- drop(crossprod(E, f - E %*% x))
  }
  list(x = x, r = drop(f - E %*% x))
}

## The rows of a result (means, curve points, slopes, pairs, contrasts) that use the separated rows: their component
## along the directions of pm_health_sep_dir() is not 0. A mean or slope of that level, or a mean averaged
## over it, is affected; c:u - c:v within the level (the B effect, in A + B) and 25 (a - b) are not. The front ends set their SEs, limits and tests to NA
## and keep the estimates: the MLE is at infinity, so no Wald value is valid there. A data rule: no SE threshold, the
## same rows whatever covariance is used. 'L' with columns named by coefficient (columns not among them count 0).
pm_separated_rows <- function(L, h) {
  D <- if (!is.null(h)) h$sep_dir
  n <- NROW(L)
  if (is.null(D) || !n || is.null(colnames(L))) return(rep(FALSE, n))
  r <- match(rownames(D), colnames(L))
  if (anyNA(r[rowSums(abs(D)) > 0])) return(rep(FALSE, n))     # (a direction outside these columns: not judged)
  ok <- !is.na(r)
  L <- as.matrix(L)
  LD <- L[, r[ok], drop = FALSE] %*% D[ok, , drop = FALSE]
  rowSums(abs(LD)) > 1e-8 * pmax(1, apply(abs(L), 1, max))
}

## The limits of the rows of L that use the separated rows (pm_separated_rows()): +Inf when L is a non-negative
## combination of the cone's constraints (pm_health_sep_cone(): then L r > 0 wherever the fit runs), -Inf when -L is;
## NA when neither (c - d of two separated levels; the slope of a level with no events; a direction no separated row
## constrains), or when the cone could not be found; 0 (estimate kept, no SE) when L has no component in the cone's
## space (a penalised component) or both L and -L are in the cone, and for rows not separated.
pm_separated_limit <- function(L, h, sep = pm_separated_rows(L, h)) {
  out <- rep(0, NROW(L))
  if (!any(sep)) return(out)
  cone <- h$sep_cone
  if (is.null(cone)) {
    out[sep] <- NA
    return(out)
  }
  L <- as.matrix(L)[sep, , drop = FALSE]
  r <- match(rownames(cone$N), colnames(L))
  ok <- !is.na(r)
  Ln <- L[, r[ok], drop = FALSE] %*% cone$N[ok, , drop = FALSE]
  zero <- sqrt(rowSums(Ln^2)) <= 1e-8 * pmax(1, apply(abs(L), 1, max))
  if (!is.null(cone$s)) Ln <- sweep(Ln, 2, cone$s, "*")     # (the coordinates of the equilibrated cone, pm_cone_make())
  nf <- sqrt(rowSums(Ln^2))
  free <- if (ncol(cone$Vp)) sqrt(rowSums((Ln %*% cone$Vp)^2)) > 1e-8 * nf else rep(FALSE, nrow(L))
  lim <- rep(NA_real_, nrow(L))
  chk <- !zero & !free
  if (any(chk)) {
    F <- Ln[chk, , drop = FALSE] %*% cone$W
    F <- F / sqrt(rowSums(F^2))
    pos <- pm_cone_member(cone, F)
    neg <- rep(FALSE, nrow(F))                     # (in a pointed cone f and -f are not both inside)
    tn <- if (isTRUE(cone$pointed)) !pos else rep(TRUE, nrow(F))
    if (any(tn)) neg[tn] <- pm_cone_member(cone, -F[tn, , drop = FALSE])
    lim[chk] <- ifelse(pos & neg, 0, ifelse(pos, Inf, ifelse(neg, -Inf, NA_real_)))
  }
  lim[zero] <- 0
  out[sep] <- lim
  out
}

## The response-scale value of an estimate at its limit (x = -Inf or +Inf): exactly 0 or 1 where the inverse link
## stops just short (family()$linkinv keeps to [eps, 1 - eps]), and the limit of 'back' where an adjusted value is
## not finite (the bias-adjusted mean has the same limit). Other values unchanged.
pm_limit_fix <- function(x, y, back = NULL) {
  i <- is.infinite(x) & !is.na(x)
  if (!any(i)) return(y)
  if (!is.null(back)) {
    b <- suppressWarnings(as.numeric(back(x[i])))
    y[i][!is.finite(y[i])] <- b[!is.finite(y[i])]
  }
  yi <- y[i]
  yi[!is.na(yi) & abs(yi) < 1e-10] <- 0
  yi[!is.na(yi) & abs(yi - 1) < 1e-10] <- 1
  y[i] <- yi
  y
}

## The rule of every front end for rows that use separated rows: no SE (so no limits or test), and the estimate is
## its limit (pm_separated_limit()). list(est, se, sep)
pm_separated_apply <- function(L, h, est, se) {
  sep <- pm_separated_rows(L, h)
  if (any(sep)) {
    lim <- pm_separated_limit(L, h, sep)
    se[sep] <- NA
    set <- sep & !is.na(est) & (is.na(lim) | lim != 0)     # (a non-estimable NA stays NA)
    est[set] <- lim[set]
  }
  list(est = est, se = se, sep = sep)
}

## Singular fit of a mixed model (a variance component estimated as zero, or
## a correlation as +-1), as lme4::isSingular() with its tolerance, but on
## theta x root mean square of the covariate (pm_theta_sd()): isSingular() calls
## the slope of a covariate in minutes or years singular because it is a
## small number. TRUE or FALSE for lmer, glmer, clmm and dwreml fits, NA for other classes.
## SAS notes such fits as "Estimated G matrix is not positive definite".
pm_singular <- function(model) {
  # clmm: a random-effect SD at 0 (below 1e-3, ordinal's own boundary), treated as known (pm_ord_vcov())
  if (inherits(model, "clmm")) return(any(vapply(model$ST, function(m) any(diag(as.matrix(m)) <= 1e-3), logical(1))))
  # (B: at its bound; a correlation there has its own advice, pm_advice_dwreml())
  if (inherits(model, "dwreml")) return(any(pm_dw_at_bound(model) & model$vparameters.type != "R"))
  if (!inherits(model, "merMod")) return(NA)
  # (relative to the residual SD: as Kenward-Roger leaves out a component, R/kr.R; a glmer fit without a dispersion has
  # none, its SDs are on the link scale: lme4's own tolerance)
  zero <- if (lme4::getME(model, "devcomp")$dims[["useSc"]]) pm_theta_zero(model) else
    pm_theta_sd(model) < lme4::getSingTol()
  isTRUE(any(zero, na.rm = TRUE))
}
