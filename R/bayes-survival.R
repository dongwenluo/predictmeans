## Bayesian fits: survival families (brms weibull, lognormal, exponential, cox): hazard ratios and survmeans().

## The draws of the shape (Weibull) or sigma (log-normal) of a brms survival fit; a stop when it is modelled
pm_bayes_dpar <- function(model) {
  if (identical(model$surv, "exponential")) return(rep(1, nrow(model$draws)))
  nm <- if (identical(model$surv, "weibull")) "shape" else "sigma"
  A <- if (!nm %in% model$dpars) pm_bayes_par(model, nm)
  if (is.null(A)) {
    stop("The ", nm, " of this ", model$surv, " model is modelled by predictors: survival quantities need one ", nm,
         " for all rows.", call. = FALSE)
  }
  as.numeric(A)
}

## Hazard ratios of the pairs of a Weibull (or exponential) fit: with a common shape k, the hazard ratio of a
## difference d of log mean times is exp(-k d), per draw (so the uncertainty of k is carried); summarised
pm_bayes_hr <- function(model, D, level) {
  k <- pm_bayes_dpar(model)
  H <- exp(-k * D)
  s <- pm_bayes_summary(H, level)
  data.frame(hazard.ratio = s$estimate, hazard.ratio.conf.low = s$conf.low, hazard.ratio.conf.high = s$conf.high)
}

## S(t) of each draw at log time lt (rows of E: S x k linear predictors, columns: rows of the pattern); par: the shape
## or sigma of each draw. brms: Weibull mu = exp(eta) is the mean, scale lambda = mu / gamma(1 + 1/k); exponential mu
## the mean; log-normal eta the mean of log time.
pm_bayes_surv_s <- function(surv, lt, E, par) {
  switch(surv,
         weibull = exp(-(exp(lt) * gamma(1 + 1 / par) / exp(E))^par),
         exponential = exp(-exp(lt) / exp(E)),
         lognormal = stats::pnorm((lt - E) / par, lower.tail = FALSE))
}

## survmeans() of a brms survival fit: S(t) and the median survival time of each draw at the covariate pattern,
## summarised (posterior median, equal-tailed pointwise limits). marginal = TRUE averages S(t) over the random
## effects of each draw (Gauss-Hermite, 61 nodes): the survival of the population, not of a typical cluster.
pm_bayes_survmeans <- function(model, modelterm, at, times, conf_level, marginal) {
  cox <- isTRUE(model$cox)
  if (is.null(model$surv) && !cox) {
    stop("survmeans() of a Bayesian fit needs a brms weibull(), lognormal(), exponential() or cox() family.",
         call. = FALSE)
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1 || conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a number between 0 and 1.", call. = FALSE)
  }
  level <- 1 - conf_level
  d <- model$data
  used <- all.vars(stats::delete.response(model$terms))
  pt <- pm_surv_pattern(d, modelterm, used, at)
  X <- pm_fb_quiet_contrasts(pm_basis(model, pt$nd))
  E <- model$draws[, colnames(X), drop = FALSE] %*% t(X)
  S <- nrow(E)
  # the survival function of a cell: closed forms (Weibull, exponential, log-normal) or, for cox(), the spline
  # baseline hazard (pm_bayes_cox_base()); lt: log time of each cell, idx: positions in the S x k matrix
  if (cox) {
    cb <- pm_bayes_cox_base(model)
    E <- E + drop(cb$int + model$draws %*% model$centre[colnames(model$draws)])    # (the full linear predictor)
    hcell <- function(x, idx, lt) {
      H0 <- rowSums(cb$I(exp(lt)) * cb$sb[(idx - 1) %% S + 1, , drop = FALSE])
      out <- exp(-H0 * exp(x))
      # (outside the spline's range: not estimated)
      out[exp(lt) > cb$upper * (1 + 1e-9) | exp(lt) < cb$lower * (1 - 1e-9)] <- NA_real_
      out
    }
  } else {
    par <- pm_bayes_dpar(model)
    hcell <- function(x, idx, lt) pm_bayes_surv_s(model$surv, lt, x, par[(idx - 1) %% S + 1])
  }
  zv <- NULL
  if (isTRUE(marginal)) {
    zv <- pm_bayes_zvar(model, X, "marginal = TRUE")    # (S x k: the random-effect variance at each pattern row)
  }
  # S(t) of each draw and pattern row at log time lt (a number or an S x k matrix): conditional, or averaged over the
  # random effects (the checked quadrature of pm_bayes_popmean())
  all_idx <- seq_along(E)
  Slog <- function(lt) {
    LT <- matrix(lt, S, ncol(E))
    if (is.null(zv)) return(matrix(hcell(as.vector(E), all_idx, as.vector(LT)), S))
    h <- structure(function(x, idx) hcell(x, idx, LT[idx]), cells = TRUE)
    pm_bayes_popmean(h, E, zv)
  }
  Sfun <- function(t) if (t <= 0) matrix(1, S, ncol(E)) else Slog(log(t))
  resp <- all.vars(brms::brmsterms(model$fit$formula)$respform)[1]
  if (is.null(times)) times <- seq(0, max(d[[resp]], na.rm = TRUE), length.out = 101)
  times <- sort(unique(times))
  Sl <- lapply(times, Sfun)                                         # each S x k
  qf <- function(x, p) if (anyNA(x)) NA_real_ else stats::quantile(x, p, names = FALSE)
  curves <- do.call(rbind, lapply(seq_len(ncol(E)), function(j) {
    Sj <- vapply(Sl, function(m) m[, j], numeric(S))               # S x times
    data.frame(pt$levs[rep(j, length(times)), , drop = FALSE], time = times,
               surv = apply(Sj, 2, function(x) if (anyNA(x)) NA_real_ else stats::median(x)),
               conf.low = apply(Sj, 2, qf, level / 2), conf.high = apply(Sj, 2, qf, 1 - level / 2), row.names = NULL)
  }))
  # median survival time of each draw: closed forms when conditional (parametric families); else the root of
  # S(t) = 1/2 on log t by bisection (cox(): within the spline's range, NA when S stays above 1/2 there)
  med <- if (is.null(zv) && !cox) {
    par <- pm_bayes_dpar(model)
    switch(model$surv,
           weibull = exp(E) / gamma(1 + 1 / par) * log(2)^(1 / par),
           exponential = exp(E) * log(2),
           lognormal = exp(E))
  } else {
    top <- if (cox) log(cb$upper) else max(E) + 20
    lo <- matrix(if (cox && cb$lower > 0) log(cb$lower) else min(log(1e-8), min(E) - 20), S, ncol(E))
    hi <- matrix(top, S, ncol(E))
    never <- Slog(top) > 0.5
    for (it in 1:80) {
      mid <- (lo + hi) / 2
      above <- Slog(mid) > 0.5
      lo[above] <- mid[above]
      hi[!above] <- mid[!above]
    }
    m <- exp((lo + hi) / 2)
    m[never] <- NA_real_
    m
  }
  # a draw whose median lies beyond the time range (NA) counts as larger than any time: the quantiles that fall
  # among those draws are NA ("beyond the follow-up"), the others are exact
  qb <- function(x, p) {
    v <- stats::quantile(ifelse(is.na(x), .Machine$double.xmax, x), p, names = FALSE, type = 7)
    if (v > max(x, na.rm = TRUE)) NA_real_ else v
  }
  medians <- data.frame(pt$levs, median = apply(med, 2, qb, 0.5), conf.low = apply(med, 2, qb, level / 2),
                        conf.high = apply(med, 2, qb, 1 - level / 2), row.names = NULL)
  if (anyNA(med)) medians$beyond <- colMeans(is.na(med))     # (the share of draws whose median is beyond the range)
  fam <- if (cox) "cox" else model$surv
  out <- list(curves = curves, medians = medians,
              settings = list(modelterm = modelterm, at = pt$pat, conf_level = conf_level,
                              method = paste0("posterior draws (brms ", fam,
                                              if (!is.null(zv)) "; averaged over the random effects" else
                                                if (isTRUE(model$random)) "; random effects at zero: a typical cluster",
                                              "); posterior medians"),
                              marginal = !is.null(zv), draws = S, model_class = "brmsfit",
                              version = as.character(utils::packageVersion("predictmeans"))))
  class(out) <- "pm_survmeans"
  do.call(pm_add_advice, c(list(out), pm_bayes_advice(model, S)))
}

## The baseline hazard of a brms cox() fit: brms models it with M-splines (splines2), so the cumulative baseline
## hazard is the I-spline basis at t (same knots, degree, boundary) times the draw's spline weights (sbhaz), and
## S(t | x) = exp(-H0(t) exp(eta)), eta with the intercept (checked: brms' log_lik() rebuilt from it). Returns the
## intercept draws, the weight draws, the I-spline basis function and the upper boundary knot.
pm_bayes_cox_base <- function(model) {
  pm_need("splines2", "survival curves of brms cox() fits")
  b <- model$fit$basis$dpars$mu$bhaz$basis_matrix
  if (is.null(b)) stop("The baseline hazard basis of this cox() fit was not found.", call. = FALSE)
  A <- pm_bayes_par(model, regex = "^sbhaz")
  int <- pm_bayes_par(model, "b_Intercept")
  if (is.null(A) || is.null(int)) stop("The baseline hazard draws of this cox() fit were not found.", call. = FALSE)
  a <- attributes(b)
  list(int = as.numeric(int), sb = A, lower = a$Boundary.knots[1], upper = a$Boundary.knots[2],
       I = function(t) unclass(splines2::iSpline(pmin(pmax(t, a$Boundary.knots[1]), a$Boundary.knots[2]), knots = a$knots,
                                                 Boundary.knots = a$Boundary.knots, degree = a$degree,
                                                 intercept = a$intercept))[, , drop = FALSE])
}
