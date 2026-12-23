## pm_equation() for Bayesian fits (brms, rstanarm, MCMCglmm): the same model as the frequentist fit of that
## formula and family, read through pm_bayes_wrap() and pm_bayes_re() (R/bayes-fits.R, the one reader of these fits).
## Numbers are posterior medians (predictmeans' summary of draws); the priors are not written (a note says so).
## Parts field 'bayes': the coefficient draws and the number of draws.

#' @exportS3Method NULL
pm_eq_parts.brmsfit <- function(model, ...) pm_eq_parts_bayes(model)
#' @exportS3Method NULL
pm_eq_parts.stanreg <- function(model, ...) pm_eq_parts_bayes(model)
#' @exportS3Method NULL
pm_eq_parts.MCMCglmm <- function(model, ...) pm_eq_parts_bayes(model)

pm_eq_parts_bayes <- function(model) {
  w <- pm_bayes_wrap(model)
  cls <- class(model)[1]
  other <- c(ordinal = !is.null(w$ord), categorical = !is.null(w$cat), "zero-inflated or hurdle" = !is.null(w$zih),
             survival = !is.null(w$surv) || isTRUE(w$cox), lognormal = isTRUE(w$lognormal),
             "modelled distributional parameters" = length(w$dpars) > 0)
  if (any(other)) {
    stop("pm_equation() writes Bayesian fits with one linear predictor of the mean of a gaussian, poisson, ",
         "binomial, negative binomial or Gamma response; this ", cls, " fit is ", names(other)[other][1], ".",
         call. = FALSE)
  }
  ff <- w$family$family
  mcmc <- inherits(model, "MCMCglmm")
  if (mcmc && !identical(deparse1(model$Residual$formula %||% ~units), "~units")) {
    stop("pm_equation() writes MCMCglmm fits with the residual structure rcov = ~units; this fit has rcov = ",
         deparse1(model$Residual$formula), ".", call. = FALSE)
  }
  # MCMCglmm poisson and two-class categorical: the residual 'units' is on the latent (link) scale, added to the
  # linear predictor (additive overdispersion); its variance as a posterior median, or the value the prior fixed
  latent <- if (mcmc && ff != "gaussian") {
    u <- as.numeric(model$VCV[, "units"])
    list(var = stats::median(u), fixed = stats::sd(u) == 0)
  }
  fam <- switch(ff, gaussian = NULL, poisson = stats::poisson(w$link), bernoulli = , binomial = stats::binomial(w$link),
                negbinomial = , neg_binomial_2 = list(family = "nbinom2", link = w$link),
                gamma = , Gamma = stats::Gamma(w$link),
                stop("pm_equation() does not write Bayesian fits of family '", ff, "' yet.", call. = FALSE))
  if (is.null(fam) && !identical(w$link, "identity")) {
    stop("pm_equation() writes gaussian Bayesian fits with the identity link.", call. = FALSE)
  }
  tt <- w$terms
  mf <- stats::model.frame(tt, w$data, na.action = stats::na.omit)
  X <- stats::model.matrix(tt, mf)
  if (isTRUE(w$no_int)) X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  med <- function(x) stats::median(as.numeric(x))
  par1 <- function(nm) {
    a <- pm_bayes_par(w, names = nm)
    if (!is.null(a) && ncol(a)) med(a[, 1])
  }
  # the residual SD (gaussian) and the dispersion (negative binomial theta, Gamma 1/shape) as posterior medians
  sigma <- if (is.null(fam)) {
    if (mcmc) sqrt(med(model$VCV[, "units"])) else par1("sigma")
  }
  disp <- switch(ff, negbinomial = par1("shape"), neg_binomial_2 = par1("reciprocal_dispersion"),
                 gamma = , Gamma = { s <- par1("shape"); if (!is.null(s)) 1 / s })
  data <- w$data
  random <- pm_eq_bayes_random(w, data, mcmc)
  data <- attr(random, "data")
  attr(random, "data") <- NULL
  b <- apply(w$draws, 2, med)
  names(b) <- colnames(X)
  # offsets: the formula's and rstanarm's 'offset' argument; weights: rstanarm's 'weights', brms' weights()
  brms_w <- if (inherits(model, "brmsfit")) all.vars(brms::brmsterms(model$formula)$adforms$weights)
  list(response = pm_eq_response(tt), family = fam, fixed = pm_eq_fixed(tt, mf),
       offsets = if (inherits(model, "stanreg")) pm_eq_offsets(tt, model$call) else pm_eq_formula_offsets(tt),
       weights = if (inherits(model, "stanreg")) pm_eq_weights(model$call) else if (length(brms_w)) brms_w[1],
       random = random, data = data[rownames(mf), , drop = FALSE], terms = tt,
       levels_random = pm_eq_random_levels(random, data), coef = b, X = X, contrasts = w$contrasts,
       sigma = sigma, dispersion = disp, mixed = length(random) > 0, latent = latent,
       trials = if (inherits(model, "brmsfit")) all.vars(brms::brmsterms(model$formula)$adforms$trials)[1],
       bayes = list(draws = w$draws, n = nrow(w$draws)))
}

## Random terms of a Bayesian fit from pm_bayes_re(): per group its effects, the posterior medians of the
## variances, and of the correlations (an off-diagonal median(rho) sqrt(v_a v_b), so that the correlation shown
## is the median correlation). Groups that are not columns of the data are added as factors.
pm_eq_bayes_random <- function(w, data, mcmc) {
  re <- pm_bayes_re(w, part = "mu")
  if (is.null(re$tab)) return(structure(list(), data = data))
  tab <- re$tab
  med <- function(x) stats::median(as.numeric(x))
  out <- lapply(unique(tab$group), function(g) {
    i <- which(tab$group == g)
    eff <- unique(tab$a[i][tab$a[i] == tab$b[i]])
    V <- diag(vapply(eff, function(e) med(re$draws[, i[tab$a[i] == e & tab$b[i] == e]]), 1), length(eff))
    dimnames(V) <- list(eff, eff)
    off <- i[tab$a[i] != tab$b[i]]
    for (k in off) {
      a <- tab$a[k]; b <- tab$b[k]
      va <- re$draws[, i[tab$a[i] == a & tab$b[i] == a]]
      vb <- re$draws[, i[tab$a[i] == b & tab$b[i] == b]]
      V[a, b] <- V[b, a] <- med(re$draws[, k] / sqrt(va * vb)) * sqrt(V[a, a] * V[b, b])
    }
    f <- strsplit(g, ":", fixed = TRUE)[[1]]
    if (!all(f %in% names(data))) {
      if (!g %in% names(data)) {
        stop("pm_equation() cannot find the grouping factor '", g, "' of this fit in its data.", call. = FALSE)
      }
      f <- g
    }
    for (v in f) if (!is.factor(data[[v]])) data[[v]] <<- factor(data[[v]])
    pm_eq_check_effects(eff, data, g)
    cov <- if (length(off)) "unstructured" else "independent"
    pm_eq_random(g, f, eff, cov, V)
  })
  structure(pm_eq_order_random(out, data), data = data)
}

## The coefficient table of a Bayesian fit: posterior median, SD, equal-tailed interval and the probability of
## direction of each coefficient (pm_bayes_summary(), pm_bayes_pd(); no df, no p-value).
pm_eq_bayes_coefs <- function(parts, conf_level) {
  level <- pm_conf_alpha(conf_level)
  D <- parts$bayes$draws
  s <- pm_bayes_summary(D, level)
  d <- data.frame(term = colnames(D), s, pd = pm_bayes_pd(D), estimable = TRUE, stringsAsFactors = FALSE)
  list(coefficients = d, settings = list(level = level, df_method = NULL, bayes = TRUE, draws = nrow(D)))
}

## Rows of coefficients A b of a Bayesian fit (equations by level): the summaries of the draws of A b.
pm_eq_bayes_rows <- function(draws, A, level, ok) {
  X <- pm_bayes_lin(draws, A[, colnames(draws), drop = FALSE], rep(ok, nrow(A)))
  data.frame(term = rownames(A), pm_bayes_summary(X, level), pd = pm_bayes_pd(X), estimable = ok,
             stringsAsFactors = FALSE, row.names = NULL)
}

pm_eq_bayes_note <- function(parts, fitted) {
  if (is.null(parts$bayes)) return(NULL)
  c(paste0("Bayesian fit: ", if (fitted) paste0("the numbers are posterior medians of ", parts$bayes$n, " draws; "),
           "the priors are not written."),
    if (fitted && !is.null(parts$latent)) paste0("The latent residual (units) is 0 in the equation: a typical ",
                                                 "observation, not the mean over the residual",
                                                 if (isTRUE(parts$latent$fixed)) "; its variance is fixed by the prior",
                                                 "."))
}
