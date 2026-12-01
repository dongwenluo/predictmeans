## Bayesian fits (dev/review-bayes.md, steps D1-D5): means, pairs and contrasts from posterior draws.
##
## The reference grid and the K matrix do not change: a mean is K beta. The fit gives S draws of beta (an S x p
## matrix, pm_draws()); every quantity is computed per draw and summarised:
##   estimate     the posterior median (invariant under the back-transformation: the median of h(K beta) is
##                h of the median for monotone h; with an even number of draws the median averages the two middle
##                draws, so the two differ in the last digits)
##   posterior.sd the posterior SD (never called std.error: it is not a frequentist SE)
##   conf.low/.high  the equal-tailed credible interval at conf_level (quantiles of the draws, type 7, as
##                bayestestR::eti())
##   pd           the probability of direction, max(P(d > 0), P(d < 0)) (bayestestR::p_direction()); no p-value
## There are no df: the posterior carries the uncertainty of the variance parameters. pm_inference() returns the
## posterior mean and covariance of the draws (exact for the posterior mean and SD of any linear function), so the
## K matrix checks run as for any fit; the tables are made here, in one place (pm_bayes_summary()).
## The decisions of the maintainer's note (section 5): median + equal-tailed interval; pd, no p-value; letters only
## from simultaneous intervals (adj given); brms and rstanarm in Suggests.

#' Posterior draws of the coefficients of a Bayesian fit
#'
#' @description
#' The adapter generic for Bayesian model classes (see \code{\link{pm_coef}}): an S x p matrix of posterior draws of
#' the fixed-effect coefficients, columns named as \code{pm_coef()} names them, or \code{NULL} for a fit that has
#' none. A class whose \code{pm_draws()} gives draws is analysed by the draws in \code{\link{predictmeans}} and
#' \code{\link{contrastmeans}}: posterior medians, posterior SDs, equal-tailed credible intervals and the probability
#' of direction, with no df and no p-values.
#'
#' \code{brmsfit} (brms) and \code{stanreg} (rstanarm) fits get their draws through emmeans (installed); write a
#' \code{pm_draws()} method, with \code{pm_coef()} (the posterior means), \code{pm_vcov()} and \code{pm_basis()}, for
#' another class.
#' @param model A fitted model.
#' @param ... Not used.
#' @return A numeric matrix (draws in rows, coefficients in columns), or \code{NULL}.
#' @examples
#' \donttest{
#' if (requireNamespace("rstanarm", quietly = TRUE) && requireNamespace("emmeans", quietly = TRUE)) {
#'   fit <- rstanarm::stan_glm(weight ~ group, data = PlantGrowth, chains = 1, iter = 1000, refresh = 0,
#'                             seed = 1)
#'   dim(pm_draws(pm_means_model(fit)))
#'   predictmeans(fit, "group", pairwise = TRUE)
#' }
#' }
#' @export
pm_draws <- function(model, ...) UseMethod("pm_draws")
#' @rdname pm_draws
#' @export
pm_draws.default <- function(model, ...) NULL
#' @rdname pm_draws
#' @export
pm_draws.pm_foreign <- function(model, ...) attr(model, "pm_foreign")$draws

## TRUE for a fit analysed by its posterior draws
pm_is_bayes <- function(model) !is.null(pm_draws(model))

## The posterior branch of pm_inference(): the posterior mean and covariance of the draws, no df. Options that
## belong to frequentist inference are refused or ignored here, once.
pm_inference_posterior <- function(model, draws, df_method = "auto", vcov = NULL, permlist = NULL) {
  if (!is.null(permlist)) {
    stop("Permutation tests do not apply to a Bayesian fit: its comparisons are summaries of the posterior draws.",
         call. = FALSE)
  }
  if (!is.null(vcov)) warning("'vcov' does not apply to a Bayesian fit (the draws are used); ignored.", call. = FALSE)
  if (!identical(df_method, "auto")) {
    warning("'df_method' does not apply to a Bayesian fit (no df: the draws are used); ignored.", call. = FALSE)
  }
  b <- colMeans(draws)
  mp <- structure(list(coef = b, vcov = stats::cov(draws), df = Inf, estimable = rep(TRUE, length(b))),
                  class = "mymodelparm")
  structure(list(mp = mp, df_type = "posterior", vcov_adj = NULL, vcov_adjust = FALSE, vcov_label = NULL,
                 per_row = FALSE, label = "none (posterior draws)",
                 df = function(L, terms = NULL) rep(Inf, nrow(rbind(L))),
                 ftest = function(...) stop("Joint F tests do not apply to a Bayesian fit; compare its means with ",
                                            "predictmeans() or contrastmeans().", call. = FALSE),
                 draws = draws),
            class = "pm_inference")
}

## A function that is not yet available for Bayesian fits stops here, with what to use instead
pm_bayes_refuse <- function(model, what) {
  if (inherits(model, pm_bayes_classes) || pm_is_bayes(model)) {
    stop(what, " is not available for Bayesian fits (", class(model)[1], "); predictmeans() and contrastmeans() ",
         "summarise their posterior draws.", call. = FALSE)
  }
  invisible(NULL)
}

## Draws of the linear functions in the rows of L (S x nrow(L)); rows that are not estimable: NA
pm_bayes_lin <- function(draws, L, estimable = rep(TRUE, nrow(L))) {
  L <- rbind(L)
  out <- draws[, colnames(L), drop = FALSE] %*% t(L)
  out[, !estimable] <- NA_real_
  colnames(out) <- rownames(L)
  out
}

## Posterior summaries of each column of X (S x k): median, SD, equal-tailed interval at 1 - level
pm_bayes_summary <- function(X, level) {
  q <- function(x, p) if (anyNA(x)) NA_real_ else stats::quantile(x, p, names = FALSE)
  data.frame(estimate = apply(X, 2, q, 0.5), posterior.sd = apply(X, 2, stats::sd),
             conf.low = apply(X, 2, q, level / 2), conf.high = apply(X, 2, q, 1 - level / 2), row.names = NULL)
}

## Probability of direction of each column (bayestestR::p_direction(): the share of draws on the side of the median)
pm_bayes_pd <- function(X) apply(X, 2, function(x) if (anyNA(x)) NA_real_ else max(mean(x > 0), mean(x < 0)))

## ---- brms and rstanarm fits -------------------------------------------------------------------------------------
## pm_means_model() turns a brmsfit or stanreg into a "pm_bayesfit": the fixed part of the mean (mu) as an ordinary
## formula, the data, the draws of its coefficients named as the columns of model.matrix() (brms names them
## "b_<name>", the intercept "Intercept"; rstanarm as lm), the link and the contrasts. Every predictmeans function
## that does not use the draws refuses it (pm_bayes_refuse()); stanreg inherits lm and lmerMod, so it must never
## reach their code.
pm_bayes_classes <- c("brmsfit", "stanreg")

pm_bayes_wrap <- function(model) {
  cls <- class(model)[1]
  if (inherits(model, "brmsfit")) {
    pm_need("brms", "brmsfit models")
    bt <- brms::brmsterms(model$formula)
    if (is.null(bt$dpars$mu) || length(bt$responses) > 1 || !is.null(bt$terms)) {
      stop("predictmeans handles brms models with one response and one linear predictor of the mean; this one ",
           "is multivariate or non-linear: use emmeans for it.", call. = FALSE)
    }
    fam <- stats::family(model)
    if (fam$family %in% c("cumulative", "sratio", "cratio", "acat", "categorical", "multinomial", "dirichlet",
                          "logistic_normal", "mixture") || inherits(fam, "mixfamily")) {
      stop("predictmeans does not yet handle brms '", fam$family, "' models (several linear predictors or ",
           "thresholds): use emmeans for them.", call. = FALSE)
    }
    mu <- bt$dpars$mu
    extra <- intersect(names(mu), c("sp", "cs", "sm", "gp", "ac", "offset"))
    if (length(extra)) {
      stop("predictmeans handles brms models whose mean has fixed and random effects only; this one has ",
           paste(c(sp = "special terms (mo(), me(), mi())", cs = "category-specific effects", sm = "smooths",
                   gp = "Gaussian processes", ac = "autocorrelation terms", offset = "an offset")[extra],
                 collapse = ", "), ".", call. = FALSE)
    }
    fe <- stats::formula(mu$fe)
    data <- model$data
    bnames <- rownames(brms::fixef(model))
    draws <- as.matrix(model, variable = paste0("b_", bnames))
    vars <- paste0("b_", bnames)
  } else {
    pm_need("rstanarm", "stanreg models")
    if (!is.null(model$stan_function) && !model$stan_function %in% c("stan_glm", "stan_glmer", "stan_lmer", "stan_lm",
                                                                       "stan_glm.nb", "stan_glmer.nb", "stan_aov")) {
      stop("predictmeans does not handle rstanarm '", model$stan_function, "' models: use emmeans for them.",
           call. = FALSE)
    }
    fe <- pm_nobars(stats::formula(model))
    fe <- stats::reformulate(attr(stats::terms(fe), "term.labels"), intercept = attr(stats::terms(fe), "intercept"))
    data <- model$data
    bnames <- names(if (inherits(model, "lmerMod")) lme4::fixef(model) else stats::coef(model))
    draws <- as.matrix(model, pars = bnames)
    vars <- bnames
    fam <- stats::family(model)
  }
  environment(fe) <- list2env(list(data = data), parent = environment(fe))
  tt <- stats::terms(fe)
  mf <- stats::model.frame(tt, data, na.action = stats::na.omit)
  X <- stats::model.matrix(tt, mf)
  if (ncol(X) != ncol(draws)) {
    stop("The design of the mean of this ", cls, " fit has ", ncol(X), " columns and the fit ", ncol(draws),
         " coefficients: predictmeans cannot match them; use emmeans for it.", call. = FALSE)
  }
  same <- function(a, b) gsub("[^[:alnum:]]", "", a) == gsub("[^[:alnum:]]", "", b)
  if (!all(same(sub("^\\(Intercept\\)$", "Intercept", colnames(X)), sub("^\\(Intercept\\)$", "Intercept", bnames)))) {
    stop("The coefficients of this ", cls, " fit (", paste(utils::head(bnames, 4), collapse = ", "), ") do not match ",
         "the columns of its design (", paste(utils::head(colnames(X), 4), collapse = ", "), ").", call. = FALSE)
  }
  colnames(draws) <- colnames(X)
  linkinv <- if (is.function(fam$linkinv)) fam$linkinv else tryCatch(stats::make.link(fam$link)$linkinv,
                                                                     error = function(e) NULL)
  xlev <- lapply(mf[vapply(mf, function(z) is.factor(z) || is.character(z), NA)],
                 function(z) if (is.factor(z)) levels(z) else sort(unique(z)))
  # survival families (brms): the means are on the log-time scale; exp gives the mean (Weibull, exponential: log
  # link of the mean) or median (log-normal: mu is the mean of log time) survival time
  surv <- if (inherits(model, "brmsfit") && fam$family %in% c("weibull", "lognormal", "exponential")) fam$family
  if (identical(surv, "lognormal")) linkinv <- exp
  structure(list(fit = model, formula = fe, terms = tt, data = data, draws = unclass(draws)[, , drop = FALSE],
                 vars = vars, family = fam, link = fam$link,
                 linkinv = if (!identical(fam$link, "identity") || !is.null(surv)) linkinv, surv = surv,
                 contrasts = attr(X, "contrasts"), xlev = xlev, class0 = cls,
                 random = if (inherits(model, "brmsfit")) length(brms::ngrps(model)) > 0 else inherits(model, "lmerMod"),
                 call = call("pm_bayesfit", formula = fe, data = data)),
            class = "pm_bayesfit")
}

#' @exportS3Method stats::terms pm_bayesfit
terms.pm_bayesfit <- function(x, ...) x$terms
#' @exportS3Method stats::formula pm_bayesfit
formula.pm_bayesfit <- function(x, ...) x$formula
#' @exportS3Method stats::family pm_bayesfit
family.pm_bayesfit <- function(object, ...) object$family
#' @exportS3Method stats::model.frame pm_bayesfit
model.frame.pm_bayesfit <- function(formula, ...) stats::model.frame(formula$terms, formula$data, na.action = stats::na.omit)
#' @exportS3Method stats::nobs pm_bayesfit
nobs.pm_bayesfit <- function(object, ...) nrow(stats::model.frame(object))
#' @exportS3Method pm_coef pm_bayesfit
pm_coef.pm_bayesfit <- function(model, ...) colMeans(model$draws)
#' @exportS3Method pm_vcov pm_bayesfit
pm_vcov.pm_bayesfit <- function(model, ...) stats::cov(model$draws)
#' @exportS3Method pm_basis pm_bayesfit
pm_basis.pm_bayesfit <- function(model, newdata, xlev = NULL, ...) {
  tt <- stats::delete.response(model$terms)
  xl <- c(xlev, model$xlev[setdiff(names(model$xlev), names(xlev))])
  mf <- stats::model.frame(tt, newdata, xlev = xl, na.action = stats::na.pass)
  stats::model.matrix(tt, mf, contrasts.arg = model$contrasts)
}
#' @exportS3Method pm_contrasts pm_bayesfit
pm_contrasts.pm_bayesfit <- function(model, ...) model$contrasts
#' @exportS3Method pm_linkinv pm_bayesfit
pm_linkinv.pm_bayesfit <- function(model, ...) model$linkinv
#' @exportS3Method pm_data pm_bayesfit
pm_data.pm_bayesfit <- function(model, ...) model$data
#' @rdname pm_draws
#' @export
pm_draws.pm_bayesfit <- function(model, ...) model$draws

## Convergence of the draws of the coefficients: the largest Rhat and the smallest bulk ESS (posterior package), or
## NULL when they cannot be computed
pm_bayes_diag <- function(model) {
  if (!inherits(model, "pm_bayesfit") || !requireNamespace("posterior", quietly = TRUE)) return(NULL)
  tryCatch({
    a <- as.array(model$fit)
    a <- a[, , intersect(model$vars, dimnames(a)[[3]]), drop = FALSE]
    s <- posterior::summarise_draws(posterior::as_draws_array(a), "rhat", "ess_bulk")
    list(rhat = max(s$rhat, na.rm = TRUE), ess = min(s$ess_bulk, na.rm = TRUE), chains = dim(a)[2])
  }, error = function(e) NULL)
}

## ---- Tables -------------------------------------------------------------------------------------------------------

## Simultaneous equal-tailed band over the columns of X (Besag et al. 1995): the order statistics k and S + 1 - k
## of every column, with k the largest for which at least 1 - level of the draws lie inside all the columns'
## intervals. Exact for the draws, invariant under monotone transformations, no normal approximation.
pm_bayes_band <- function(X, level) {
  ok <- colSums(is.na(X)) == 0
  out <- matrix(NA_real_, ncol(X), 2)
  if (!any(ok)) return(out)
  Y <- X[, ok, drop = FALSE]
  S <- nrow(Y)
  R <- apply(Y, 2, rank, ties.method = "first")
  srt <- apply(Y, 2, sort)
  # draw s is inside the band of k when k <= min rank and max rank <= S + 1 - k: k <= min(min rank, S + 1 - max rank)
  depth <- pmin(apply(R, 1, min), S + 1 - apply(R, 1, max))
  k <- max(1, sort(depth, decreasing = TRUE)[ceiling((1 - level) * S)])
  out[ok, ] <- cbind(srt[k, ], srt[S + 1 - k, ])
  out
}

## Summaries of draws of comparisons D (S x m): estimate, SD, interval, pd; with 'band' the simultaneous limits;
## with 'rope' (margins) the posterior probability inside them
pm_bayes_compare <- function(D, level, band = FALSE, rope = NULL, families = rep(1L, ncol(D))) {
  out <- cbind(pm_bayes_summary(D, level), pd = pm_bayes_pd(D))
  if (!is.null(rope)) {
    out$p.rope <- apply(D, 2, function(x) if (anyNA(x)) NA_real_ else mean(x > rope[1] & x < rope[2]))
  }
  if (band) {
    lim <- matrix(NA_real_, ncol(D), 2)
    for (f in unique(families)) {
      j <- which(families == f)
      lim[j, ] <- pm_bayes_band(D[, j, drop = FALSE], level)
    }
    out$adj.conf.low <- lim[, 1]
    out$adj.conf.high <- lim[, 2]
  }
  out
}

## exp() of the summaries of a log-scale table: ratios (the median and the limits transform exactly)
pm_bayes_ratio <- function(tab, kind) {
  if (is.null(kind)) return(tab)
  pre <- switch(kind, log = "ratio", logit = "odds.ratio", hazard = "hazard.ratio", time = "time.ratio")
  tab[[pre]] <- exp(tab$estimate)
  tab[[paste0(pre, ".conf.low")]] <- exp(tab$conf.low)
  tab[[paste0(pre, ".conf.high")]] <- exp(tab$conf.high)
  tab
}

## Letters from the simultaneous intervals of the pairs: two means share a letter when the band of their
## difference holds 0 (only with 'adj': pointwise intervals would not make a set of letters that holds jointly)
pm_bayes_letters <- function(pairs, labels) {
  sig <- !is.na(pairs$adj.conf.low) & (pairs$adj.conf.low > 0 | pairs$adj.conf.high < 0)
  P <- matrix(1, length(labels), length(labels), dimnames = list(labels, labels))
  P[cbind(pairs$level1, pairs$level2)] <- P[cbind(pairs$level2, pairs$level1)] <- ifelse(sig, 0, 1)
  as.character(multcompLetters(P, Letters = LETTERS, threshold = 0.5)[labels])
}

## predictmeans() of a Bayesian fit: called after the K matrix is made (pm_estimate())
pm_bayes_means <- function(opt, est) {
  model <- opt$model
  draws <- pm_draws(model)
  level <- opt$slevel
  if (!is.null(opt$permlist)) stop("Permutation tests do not apply to a Bayesian fit.", call. = FALSE)
  if (isTRUE(opt$letter_ci)) warning("'letter_ci' does not apply to a Bayesian fit; ignored.", call. = FALSE)
  K <- est$K
  KK <- est$KK
  flag <- attr(KK, "estimable")
  ok <- if (is.null(flag)) rep(TRUE, nrow(K)) else unname(flag[rownames(K)])
  M <- pm_bayes_lin(draws, K, ok)
  means <- est$label
  rownames(means) <- NULL
  for (v in names(means)) if (is.matrix(means[[v]])) means[[v]] <- as.vector(means[[v]])
  means <- cbind(means, pm_bayes_summary(M, level))
  back <- pm_bayes_back(opt, model, M, level)
  if (!is.null(back$tab)) means <- cbind(means, back$tab)
  if (is.data.frame(est$ndf)) {
    key <- function(df) do.call(paste, c(lapply(df[opt$vars], as.character), sep = "\r"))
    means$n <- est$ndf$Freq[match(key(means), key(est$ndf))]
  }
  means$estimable <- ok
  # pairs: within each level of 'atvar' when given (the families), all pairs otherwise
  pairs <- NULL
  n <- nrow(K)
  band <- !identical(opt$adj, "none")
  rope <- pm_equiv_margins(opt$equivalence)
  if (n > 1 && isTRUE(opt$compare)) {
    pp <- pm_pair_index(n)
    by <- if (!is.null(opt$atvar)) do.call(paste, c(lapply(means[opt$atvar], as.character), sep = " : "))
    keep <- if (is.null(by)) rep(TRUE, length(pp$i)) else by[pp$i] == by[pp$j]
    C <- pm_pair_matrix(n)[keep, , drop = FALSE]
    colnames(C) <- rownames(K)
    cr <- pm_common_rows(est$ctr.matrix$empty_cells, C, C %*% K, colnames(K))     # (R/empty-cells.R)
    D <- pm_bayes_lin(draws, structure(cr$L, dimnames = list(NULL, colnames(K))), !cr$na)
    fam <- if (is.null(by)) rep(1L, ncol(D)) else match(by[pp$j[keep]], unique(by))
    pairs <- data.frame(level1 = rownames(K)[pp$j[keep]], level2 = rownames(K)[pp$i[keep]], stringsAsFactors = FALSE)
    if (!is.null(by)) pairs$by <- by[pp$j[keep]]
    if (any(cr$sub)) pairs$over <- cr$over
    pairs <- cbind(pairs, pm_bayes_compare(D, level, band = band, rope = rope, families = fam))
    surv <- if (inherits(model, "pm_bayesfit")) model$surv
    pairs <- pm_bayes_ratio(pairs, if (!is.null(surv)) "time" else pm_ratio_kind(opt$trans, model, isTRUE(opt$link_scale)))
    if (!is.null(surv) && surv != "lognormal") pairs <- cbind(pairs, pm_bayes_hr(model, D, level))
    if (band) {
      grp <- rep(NA_character_, n)
      for (f in unique(fam)) {
        idx <- sort(unique(c(pp$j[keep][fam == f], pp$i[keep][fam == f])))
        grp[idx] <- pm_bayes_letters(pairs[fam == f, , drop = FALSE], rownames(K)[idx])
      }
      means$group <- grp
    }
  }
  settings <- pm_bayes_settings(model, opt$modelterm, level, if (band) "simultaneous (Besag et al. 1995)" else "none",
                                opt$atvar, back$label, rope, nrow(draws))
  # the draws, for autoplot(type = "draws") and further use (columns: the rows of means and pairs)
  out <- structure(list(means = means, pairs = pairs, settings = settings), class = "pm_bayesmeans",
                   draws = list(means = M, pairs = if (!is.null(pairs)) D, response = back$draws))
  do.call(pm_add_advice, c(list(out), pm_bayes_advice(model, nrow(draws))))
}

## The settings of a Bayesian result
pm_bayes_settings <- function(model, modelterm, level, adjust, atvar, back_label, rope, S) {
  list(modelterm = modelterm, level = level, adjust = adjust, atvar = atvar, inference = "Bayesian",
       estimate = "posterior median", interval = "equal-tailed", draws = S, df_method = "none (posterior draws)",
       equivalence = rope, back_transform = back_label, source = "model",
       model_class = if (inherits(model, "pm_bayesfit")) model$class0 else class(model)[1],
       version = as.character(utils::packageVersion("predictmeans")))
}

## Advice of a Bayesian fit (R/advice.R): draws that have not converged, or too few for the limits
pm_bayes_advice <- function(model, S) {
  rows <- list()
  dg <- pm_bayes_diag(model)
  if (!is.null(dg) && (dg$rhat > 1.01 || dg$ess < 400)) {
    rows$conv <- pm_advice("posterior_not_converged", paste0(
      "The draws of the coefficients may not have converged (largest Rhat ", format(round(dg$rhat, 3)),
      ", smallest bulk ESS ", format(round(dg$ess)), "; aim for Rhat <= 1.01 and ESS >= 400): run longer or more ",
      "chains before using these summaries."), "caution")
  }
  if (S < 1000) {
    rows$few <- pm_advice("posterior_few_draws", paste0(
      "Only ", S, " posterior draws: the interval limits (tail quantiles) have a large Monte Carlo error; use at ",
      "least 1,000 (e.g. 4 chains of 500 kept draws)."), "note")
  }
  rows
}

## Back-transformed summaries: the inverse link (or the user's 'trans') of each draw, then summarised. The median
## and the limits are those of the link scale transformed (monotone h); the SD is of the transformed draws.
pm_bayes_back <- function(opt, model, M, level) {
  trans <- opt$trans
  ba <- opt$bias_adjust
  if (!is.function(trans) || identical(trans, I)) {
    if (!isFALSE(ba)) warning("'bias_adjust' applies to back-transformed means; ignored.", call. = FALSE)
    return(list(tab = NULL, label = NULL))
  }
  link <- isTRUE(opt$link_scale)
  random <- inherits(model, "pm_bayesfit") && isTRUE(model$random)
  surv <- if (inherits(model, "pm_bayesfit")) model$surv
  if (!is.null(surv) && isTRUE(ba)) {
    stop("bias_adjust is not available for survival families; survmeans(marginal = TRUE) gives the survival curves ",
         "averaged over the random effects.", call. = FALSE)
  }
  if (!is.null(opt$sigma)) warning("'sigma' does not apply to a Bayesian fit (its draws are used); ignored.", call. = FALSE)
  if (isTRUE(ba)) {
    s2 <- pm_bayes_s2(model, link)
    H <- pm_bayes_popmean(trans, M, s2)
    what <- if (link) "the population mean: the inverse link averaged over the random effects of each draw" else
      "the mean: 'trans' averaged over the random effects and residual variance of each draw"
  } else {
    if (!isFALSE(ba)) stop("For a Bayesian fit 'bias_adjust' is TRUE or FALSE (the mean over the random effects is ",
                           "computed for each draw).", call. = FALSE)
    H <- matrix(as.numeric(trans(as.vector(M))), nrow(M))
    what <- paste0(if (!is.null(surv) && link) paste0("the ", if (surv == "lognormal") "median" else "mean",
                                                       " survival time, exp of each draw") else
      if (link) "the inverse link" else "'trans'", if (is.null(surv) || !link) " of each draw",
                   if (random) " (random effects at zero: a typical cluster; bias_adjust = TRUE gives the population mean)")
  }
  tab <- pm_bayes_summary(H, level)
  names(tab) <- c("response", "response.posterior.sd", "response.conf.low", "response.conf.high")
  label <- list(by = if (link) "the inverse link" else "trans", estimate = paste0("posterior median of ", what),
                average = "link")
  list(tab = tab, label = label, draws = H)
}

## The variance averaged over by bias_adjust, one per draw: the random-intercept variances (summed over the grouping
## factors), plus the residual variance for a transformed normal response. Random slopes: the variance depends on the
## covariate values, not handled here (stop).
pm_bayes_s2 <- function(model, link) {
  v <- pm_bayes_var(model)
  if (!is.null(v$slopes)) {
    stop("bias_adjust for a Bayesian fit with random slopes (", v$slopes, ") is not available; use ",
         "bias_adjust = FALSE (a typical cluster).", call. = FALSE)
  }
  if (link) {
    if (is.null(v$re)) stop("bias_adjust: a model without random effects on a link scale needs no adjustment (the ",
                            "inverse link of each draw is already the mean); use bias_adjust = FALSE.", call. = FALSE)
    return(v$re)
  }
  if (is.null(v$sigma2)) stop("bias_adjust with 'trans' needs a normal response with a residual SD ('sigma').",
                              call. = FALSE)
  v$sigma2 + if (is.null(v$re)) 0 else v$re
}

## Draws of the variance parameters of a brms or rstanarm fit: re (sum of the random-intercept variances), sigma2
## (residual variance of a normal response), slopes (names of random slopes, if any), sd (the SD draws, named)
pm_bayes_var <- function(model) {
  fit <- model$fit
  A <- as.matrix(fit)
  out <- list()
  if (inherits(fit, "brmsfit")) {
    sdn <- grep("^sd_", colnames(A), value = TRUE)
    if (length(sdn)) {
      int <- grepl("__Intercept$", sdn)
      if (any(!int)) out$slopes <- paste(sub("^sd_", "", sdn[!int]), collapse = ", ")
      out$re <- rowSums(A[, sdn[int], drop = FALSE]^2)
      out$sd <- A[, sdn, drop = FALSE]
    }
  } else {
    vn <- grep("^Sigma\\[", colnames(A), value = TRUE)
    if (length(vn)) {
      inner <- sub("^Sigma\\[[^:]*:(.*)\\]$", "\\1", vn)
      parts <- strsplit(inner, ",", fixed = TRUE)
      diag <- vapply(parts, function(z) length(z) == 2 && z[1] == z[2], NA)
      int <- diag & grepl("^\\(Intercept\\),\\(Intercept\\)$", inner)
      if (any(diag & !int)) out$slopes <- paste(vn[diag & !int], collapse = ", ")
      out$re <- rowSums(A[, vn[int], drop = FALSE])
      out$sd <- sqrt(A[, vn[diag], drop = FALSE])
    }
  }
  if ("sigma" %in% colnames(A) && identical(model$family$family, "gaussian")) out$sigma2 <- A[, "sigma"]^2
  if (!is.null(out$re) && length(out$re) != nrow(model$draws)) out$re <- NULL
  out
}

## E h(m + s Z), Z standard normal, for every draw (rows of M) with its own s^2: Gauss-Hermite with 31 and 61 nodes,
## and pm_normal_mean() (R/back-transform.R: poles, adaptive integration) where they differ
pm_bayes_popmean <- function(h, M, s2) {
  s <- sqrt(s2)
  q <- function(g) {
    out <- 0
    for (k in seq_along(g$z)) out <- out + g$w[k] * matrix(as.numeric(h(as.vector(M + s * g$z[k]))), nrow(M))
    out
  }
  a <- q(pm_gauss_hermite(31))
  v <- q(pm_gauss_hermite(61))
  redo <- which(!(is.finite(a) & is.finite(v) & abs(a - v) <= 1e-8 * pmax(1, abs(v))) & !is.na(M), arr.ind = TRUE)
  for (r in seq_len(nrow(redo))) {
    i <- redo[r, 1]
    j <- redo[r, 2]
    v[i, j] <- pm_normal_mean(h, s[i], "mean")(M[i, j])
  }
  v
}

#' @exportS3Method print pm_bayesmeans
print.pm_bayesmeans <- function(x, digits = 4, ...) {
  s <- x$settings
  cat("Posterior summaries of the means of '", s$modelterm, "' (", s$model_class, " model, ", s$draws, " draws)\n",
      "Estimate: posterior median; limits: ", (1 - s$level) * 100, "% equal-tailed credible interval; no df\n",
      sep = "")
  if (!is.null(s$back_transform)) cat("Response scale: ", s$back_transform$estimate, "\n", sep = "")
  cat("\n")
  num <- function(d) { d[] <- lapply(d, function(z) if (is.numeric(z)) signif(z, digits) else z); d }
  print(num(x$means[setdiff(names(x$means), "estimable")]), row.names = FALSE)
  if (!is.null(x$pairs)) {
    cat("\nPairwise differences", if (!is.null(s$atvar)) paste0(" within each level of ", paste(s$atvar, collapse = " and ")),
        " (pd: probability of direction", if (!is.null(s$equivalence)) paste0("; p.rope: posterior probability within (",
        paste(format(s$equivalence), collapse = ", "), ")"), if (s$adjust != "none") "; adj.conf: simultaneous band",
        "):\n", sep = "")
    print(num(x$pairs), row.names = FALSE)
    if ("group" %in% names(x$means)) cat("Means sharing a letter: the simultaneous band of their difference holds 0.\n")
  }
  pm_print_advice(x)
  invisible(x)
}

#' @exportS3Method generics::tidy pm_bayesmeans
tidy.pm_bayesmeans <- function(x, what = c("means", "pairs"), ...) x[[match.arg(what)]]
#' @exportS3Method as.data.frame pm_bayesmeans
as.data.frame.pm_bayesmeans <- function(x, row.names = NULL, optional = FALSE, what = c("means", "pairs"), ...) {
  x[[match.arg(what)]]
}

#' @rdname autoplot.predictmeans
#' @exportS3Method ggplot2::autoplot pm_bayesmeans
autoplot.pm_bayesmeans <- function(object, type = c("means", "pairs", "draws"), scale = c("auto", "model", "response"),
                                   what = c("means", "pairs"), ...) {
  type <- match.arg(type)
  scale <- match.arg(scale)
  s <- object$settings
  if (type == "draws") return(pm_bayes_draws_plot(object, match.arg(what), scale))
  if (type == "pairs") {
    p <- object$pairs
    if (is.null(p)) stop("There are no pairwise comparisons to plot (pairwise = TRUE).", call. = FALSE)
    rcol <- intersect(c("hazard.ratio", "time.ratio", "odds.ratio", "ratio"), names(p))[1]
    ratio <- !is.na(rcol) && scale != "model"
    band <- !is.null(p$adj.conf.low)
    f <- if (ratio) exp else identity
    d <- data.frame(est = f(p$estimate), lo = f(if (band) p$adj.conf.low else p$conf.low),
                    hi = f(if (band) p$adj.conf.high else p$conf.high),
                    row = factor(paste(p$level1, if (ratio) "/" else "-", p$level2)))
    d$row <- factor(d$row, levels = rev(unique(d$row)))
    if (!is.null(p$by)) d$by <- p$by
    return(ggplot2::ggplot(d, ggplot2::aes(x = .data$est, y = .data$row)) +
      ggplot2::geom_vline(xintercept = if (ratio) 1 else 0, linetype = 2, colour = "grey40") +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lo, xmax = .data$hi), width = 0.2, orientation = "y",
                             colour = "red", linewidth = 0.8, na.rm = TRUE) +
      ggplot2::geom_point(colour = "red", size = 2) +
      (if (ratio) ggplot2::scale_x_log10()) +
      (if (!is.null(d$by)) ggplot2::facet_wrap(~ by, scales = "free_y")) +
      ggplot2::labs(x = if (ratio) paste0(sub("\\.", " ", sub("\\.?ratio$", " ratio", rcol)), " (log axis)") else "difference",
                    y = NULL, title = pm_wrap_title(paste0("Posterior medians of the pairwise ", if (ratio) "ratios" else "differences",
                                                           " for '", s$modelterm, "' with ", (1 - s$level) * 100, "% ",
                                                           if (band) "simultaneous bands" else "credible intervals"), 14)) +
      ggplot2::theme_bw())
  }
  m <- object$means
  resp <- scale != "model" && !is.null(m$response)
  vars <- unlist(strsplit(s$modelterm, ":"))
  m$row <- factor(do.call(paste, c(lapply(m[vars], as.character), sep = ":")), levels = unique(do.call(paste, c(lapply(m[vars], as.character), sep = ":"))))
  m$y <- if (resp) m$response else m$estimate
  m$lo <- if (resp) m$response.conf.low else m$conf.low
  m$hi <- if (resp) m$response.conf.high else m$conf.high
  ggplot2::ggplot(m, ggplot2::aes(x = .data$row, y = .data$y)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), width = 0.15, colour = "red", na.rm = TRUE) +
    ggplot2::geom_point(colour = "red", size = 2) +
    ggplot2::labs(x = s$modelterm, y = if (resp) "Posterior median (response scale)" else "Posterior median",
                  title = pm_wrap_title(paste0("Posterior medians for '", s$modelterm, "' with ", (1 - s$level) * 100,
                                               "% credible intervals"), 14)) +
    ggplot2::theme_bw()
}

## contrastmeans() of a Bayesian fit: each row of rK (contrasts in coefficient space) from the draws
pm_bayes_contrasts <- function(model, rK, ctrmatrix, cr, modelterm, adj, level, equivalence) {
  draws <- pm_draws(model)
  rope <- pm_equiv_margins(equivalence)
  band <- !identical(adj, "none") && nrow(rK) > 1
  D <- pm_bayes_lin(draws, structure(rK, dimnames = list(NULL, colnames(rK))), !cr$na)
  cn <- if (is.null(rownames(ctrmatrix))) paste("contrast", seq_len(nrow(ctrmatrix))) else rownames(ctrmatrix)
  tab <- cbind(data.frame(contrast = cn, stringsAsFactors = FALSE),
               pm_bayes_compare(D, level, band = band, rope = rope))
  if (any(cr$sub)) tab$over <- cr$over
  settings <- pm_bayes_settings(model, modelterm, level, if (band) "simultaneous (Besag et al. 1995)" else "none",
                                NULL, NULL, rope, nrow(draws))
  out <- structure(list(contrasts = tab, settings = settings), class = "pm_bayescontrasts")
  do.call(pm_add_advice, c(list(out), pm_bayes_advice(model, nrow(draws))))
}

#' @exportS3Method print pm_bayescontrasts
print.pm_bayescontrasts <- function(x, digits = 4, ...) {
  s <- x$settings
  cat("Posterior summaries of contrasts of '", s$modelterm, "' (", s$model_class, " model, ", s$draws, " draws)\n",
      "Estimate: posterior median; limits: ", (1 - s$level) * 100, "% equal-tailed credible interval",
      if (s$adjust != "none") "; adj.conf: simultaneous band", "; pd: probability of direction\n\n", sep = "")
  d <- x$contrasts
  d[] <- lapply(d, function(z) if (is.numeric(z)) signif(z, digits) else z)
  print(d, row.names = FALSE)
  pm_print_advice(x)
  invisible(x)
}
#' @exportS3Method generics::tidy pm_bayescontrasts
tidy.pm_bayescontrasts <- function(x, ...) x$contrasts
#' @exportS3Method as.data.frame pm_bayescontrasts
as.data.frame.pm_bayescontrasts <- function(x, row.names = NULL, optional = FALSE, ...) x$contrasts

## Posterior densities of the means or pairs (autoplot(type = "draws")): one half-eye per row, the density of its
## draws above a line for the credible interval (thick: the central 66%) and a point at the median. Ratios of a
## log-scale pair on a log axis.
pm_bayes_draws_plot <- function(object, what, scale) {
  s <- object$settings
  dr <- attr(object, "draws")
  tab <- object[[what]]
  if (is.null(tab) || is.null(dr[[what]])) stop("There are no ", what, " to plot (pairwise = TRUE for pairs).", call. = FALSE)
  resp <- what == "means" && scale == "response" || (what == "means" && scale == "auto" && !is.null(dr$response))
  X <- if (resp) dr$response else dr[[what]]
  rcol <- intersect(c("hazard.ratio", "time.ratio", "odds.ratio", "ratio"), names(tab))[1]
  ratio <- what == "pairs" && scale != "model" && !is.na(rcol)
  if (ratio) X <- exp(X)
  vars <- unlist(strsplit(s$modelterm, ":"))
  lab <- if (what == "means") do.call(paste, c(lapply(tab[vars], as.character), sep = ":")) else
    paste(tab$level1, if (ratio) "/" else "-", tab$level2)
  ok <- colSums(is.na(X)) == 0
  tf <- if (ratio) log else identity
  itf <- if (ratio) exp else identity
  dens <- do.call(rbind, lapply(which(ok), function(j) {
    d <- stats::density(tf(X[, j]), n = 256)
    data.frame(row = j, x = itf(d$x), h = d$y / max(d$y) * 0.85)
  }))
  q <- function(p) apply(X[, ok, drop = FALSE], 2, stats::quantile, p, names = FALSE)
  iv <- data.frame(row = which(ok), med = q(0.5), lo = q(s$level / 2), hi = q(1 - s$level / 2), lo66 = q(0.17),
                   hi66 = q(0.83))
  p <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(ggplot2::aes(x = .data$x, ymin = .data$row, ymax = .data$row + .data$h, group = .data$row),
                         data = dens, fill = "grey75", colour = NA) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lo, xend = .data$hi, y = .data$row, yend = .data$row), data = iv,
                          colour = "red", linewidth = 0.6) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lo66, xend = .data$hi66, y = .data$row, yend = .data$row), data = iv,
                          colour = "red", linewidth = 1.6) +
    ggplot2::geom_point(ggplot2::aes(x = .data$med, y = .data$row), data = iv, colour = "red", size = 2) +
    (if (what == "pairs") ggplot2::geom_vline(xintercept = if (ratio) 1 else 0, linetype = 2, colour = "grey40")) +
    (if (ratio) ggplot2::scale_x_log10()) +
    ggplot2::scale_y_continuous(breaks = seq_along(lab), labels = lab, expand = ggplot2::expansion(add = c(0.3, 0.9))) +
    ggplot2::labs(x = if (what == "pairs") (if (ratio) paste0(sub(".", " ", rcol, fixed = TRUE), " (log axis)") else "difference") else
                    if (resp) "response scale" else "model scale",
                  y = NULL,
                  title = pm_wrap_title(paste0("Posterior distributions of the ", if (what == "pairs") "pairwise ",
                                               if (what == "pairs") (if (ratio) "ratios" else "differences") else "means",
                                               " for '", s$modelterm, "'"), 14),
                  caption = paste0("Point: median; lines: 66% and ", (1 - s$level) * 100, "% equal-tailed intervals")) +
    ggplot2::theme_bw()
  p
}

## ---- D4: variance components and R2 from the draws ------------------------------------------------------------

## Draws of the variance components, named as varcomp() names them ("<group>.(Intercept)", "<group>.<b>.<a>" for a
## covariance, "residual")
pm_bayes_vc_draws <- function(model) {
  fit <- model$fit
  A <- as.matrix(fit)
  out <- list()
  if (inherits(fit, "brmsfit")) {
    cf <- function(x) ifelse(x == "Intercept", "(Intercept)", x)
    for (v in grep("^sd_", colnames(A), value = TRUE)) {
      p <- strsplit(sub("^sd_", "", v), "__", fixed = TRUE)[[1]]
      out[[paste(p[1], cf(p[2]), sep = ".")]] <- A[, v]^2
    }
    for (v in grep("^cor_", colnames(A), value = TRUE)) {
      p <- strsplit(sub("^cor_", "", v), "__", fixed = TRUE)[[1]]
      out[[paste(p[1], cf(p[3]), cf(p[2]), sep = ".")]] <- A[, v] * A[, paste0("sd_", p[1], "__", p[2])] *
        A[, paste0("sd_", p[1], "__", p[3])]
    }
  } else {
    for (v in grep("^Sigma\\[", colnames(A), value = TRUE)) {
      g <- sub("^Sigma\\[([^:]*):.*$", "\\1", v)
      p <- strsplit(sub("^Sigma\\[[^:]*:(.*)\\]$", "\\1", v), ",", fixed = TRUE)[[1]]
      out[[if (p[1] == p[2]) paste(g, p[1], sep = ".") else paste(g, p[1], p[2], sep = ".")]] <- A[, v]
    }
  }
  if ("sigma" %in% colnames(A) && identical(model$family$family, "gaussian")) out$residual <- A[, "sigma"]^2
  do.call(cbind, out)
}

## varcomp() of a Bayesian fit: posterior median, posterior SD and equal-tailed interval of each variance component
pm_bayes_varcomp <- function(model, ci = TRUE, conf_level = 0.95) {
  V <- pm_bayes_vc_draws(model)
  if (is.null(V)) stop("The ", model$class0, " fit has no variance parameters to summarise.", call. = FALSE)
  level <- 1 - conf_level
  s <- pm_bayes_summary(V, level)
  tab <- data.frame(vcov = s$estimate, posterior.sd = s$posterior.sd, row.names = colnames(V))
  if (ci) {
    tab[[paste(format(100 * level / 2), "%")]] <- s$conf.low
    tab[[paste(format(100 * (1 - level / 2)), "%")]] <- s$conf.high
  }
  attr(tab, "draws") <- V
  attr(tab, "note") <- paste0("Posterior medians of ", nrow(V), " draws (", model$class0, "); limits: ", conf_level * 100,
                              "% equal-tailed credible intervals.")
  do.call(pm_add_advice, c(list(tab), pm_bayes_advice(model, nrow(V))))
}

## R2_model() of a Bayesian fit: Nakagawa & Schielzeth's marginal and conditional R2 for each draw (random
## intercepts; gaussian and binomial models, as R2_model(method = "nakagawa")), summarised
pm_bayes_r2 <- function(model, conf_level = 0.95) {
  v <- pm_bayes_var(model)
  if (!is.null(v$slopes)) stop("R2_model() of a Bayesian fit with random slopes (", v$slopes, ") is not available.",
                               call. = FALSE)
  fam <- model$family
  var_obs <- if (identical(fam$family, "gaussian")) v$sigma2 else if (identical(fam$family, "binomial") &&
                                                                       !is.null(pm_r2_latent_var(fam$link))) {
    rep(pm_r2_latent_var(fam$link), nrow(model$draws))
  } else {
    stop("R2_model() of a Bayesian fit is available for gaussian and binomial models.", call. = FALSE)
  }
  X <- pm_fb_quiet_contrasts(pm_basis(model, stats::model.frame(model)))
  eta <- model$draws[, colnames(X), drop = FALSE] %*% t(X)          # S x n: the fixed part for each draw
  var_fixed <- apply(eta, 1, stats::var)
  var_random <- if (is.null(v$re)) 0 else v$re
  tot <- var_fixed + var_random + var_obs
  R <- cbind(Marginal = var_fixed / tot, Conditional = (var_fixed + var_random) / tot)
  tab <- cbind(data.frame(R2 = colnames(R)), pm_bayes_summary(R, 1 - conf_level))
  structure(tab, class = c("pm_bayes_r2", "data.frame"), draws = R, method = "nakagawa", conf_level = conf_level)
}

#' @exportS3Method print pm_bayes_r2
print.pm_bayes_r2 <- function(x, digits = 3, ...) {
  cat("Nakagawa R2 of each posterior draw (", nrow(attr(x, "draws")), " draws): median, posterior SD and ",
      attr(x, "conf_level") * 100, "% equal-tailed interval\n", sep = "")
  y <- as.data.frame(unclass(x))
  y[-1] <- lapply(y[-1], function(z) signif(z, digits))
  print(y, row.names = FALSE)
  invisible(x)
}

## ---- D5: checks and plots of the draws ----------------------------------------------------------------------------

## The draws of the coefficients by chain (iterations x chains x coefficients, named as the design columns), and the
## sampler's divergent transitions
pm_bayes_chains <- function(model) {
  a <- as.array(model$fit)
  a <- a[, , model$vars, drop = FALSE]
  dimnames(a)[[3]] <- colnames(model$draws)
  sf <- if (inherits(model$fit, "brmsfit")) model$fit$fit else model$fit$stanfit
  div <- tryCatch(sum(rstan::get_divergent_iterations(sf)), error = function(e) NA_integer_)
  list(array = a, divergent = div)
}

## pm_check() of a Bayesian fit: is the posterior sample good enough to summarise (Rhat, bulk and tail ESS of the
## coefficients, divergent transitions)? The model checks of a frequentist fit (residual patterns) are posterior
## predictive checks here (brms::pp_check(), rstanarm::pp_check()), not done by predictmeans.
pm_bayes_check <- function(model, plot = FALSE) {
  pm_need("posterior", "the checks of Bayesian fits")
  ch <- pm_bayes_chains(model)
  s <- posterior::summarise_draws(posterior::as_draws_array(ch$array), "rhat", "ess_bulk", "ess_tail")
  S <- prod(dim(ch$array)[1:2])
  out <- list()
  add <- function(...) out[[length(out) + 1]] <<- pm_check_row(...)
  i <- which.max(s$rhat)
  add("Fit", "Convergence (Rhat)", paste0("largest ", format(round(s$rhat[i], 3)), " (", s$variable[i], "), ",
                                          dim(ch$array)[2], " chains"),
      note = if (s$rhat[i] > 1.01) "Rhat above 1.01: the chains have not mixed; run longer chains." else "",
      look = s$rhat[i] > 1.01)
  eb <- min(s$ess_bulk)
  et <- min(s$ess_tail)
  add("Fit", "Effective sample size", paste0("smallest bulk ", round(eb), ", tail ", round(et), " of ", S, " draws"),
      note = if (min(eb, et) < 400) "Below 400: medians and limits have a large Monte Carlo error; draw more." else "",
      look = min(eb, et) < 400)
  if (!is.na(ch$divergent)) {
    add("Fit", "Divergent transitions", paste0(ch$divergent, " of ", S),
        note = if (ch$divergent > 0) "The sampler did not explore the whole posterior: raise adapt_delta or reparametrise." else "",
        look = ch$divergent > 0)
  }
  add("Fit", "Model checks", "posterior predictive checks: pp_check() of brms or rstanarm", info = TRUE)
  res <- pm_check_finish(out, model$fit, nobs(model))
  if (plot) print(pm_bayes_trace(model))
  res
}

## residplot() of a Bayesian fit: the trace of each coefficient by chain, and its density by chain (chains that
## agree overlap)
pm_bayes_trace <- function(model, plot = FALSE) {
  a <- pm_bayes_chains(model)$array
  d <- do.call(rbind, lapply(dimnames(a)[[3]], function(p) {
    data.frame(parameter = p, iteration = rep(seq_len(dim(a)[1]), dim(a)[2]),
               chain = factor(rep(seq_len(dim(a)[2]), each = dim(a)[1])), value = as.vector(a[, , p]))
  }))
  d$parameter <- factor(d$parameter, levels = dimnames(a)[[3]])
  p1 <- ggplot2::ggplot(d, ggplot2::aes(x = .data$iteration, y = .data$value, colour = .data$chain)) +
    ggplot2::geom_line(linewidth = 0.25, alpha = 0.7) +
    ggplot2::facet_wrap(~ parameter, scales = "free_y") +
    ggplot2::guides(colour = "none") +
    ggplot2::labs(x = "Iteration (after warm-up)", y = NULL, title = "Trace of the coefficients",
                  caption = "One colour per chain: well-mixed chains overlap with no trend") +
    ggplot2::theme_bw()
  p2 <- ggplot2::ggplot(d, ggplot2::aes(x = .data$value, colour = .data$chain)) +
    ggplot2::geom_density(linewidth = 0.5) +
    ggplot2::facet_wrap(~ parameter, scales = "free") +
    ggplot2::guides(colour = "none") +
    ggplot2::labs(x = NULL, y = "Density", title = "Posterior density of the coefficients by chain",
                  caption = "Chains that agree give the same curve") +
    ggplot2::theme_bw()
  plots <- list(p1, p2)
  if (plot) pm_print_grid(plots)
  invisible(structure(plots, class = c("pm_residplot", "list")))
}

## ---- D6: survival families (brms weibull, lognormal, exponential) ----------------------------------------------

## The draws of the shape (Weibull) or sigma (log-normal) of a brms survival fit; a stop when it is modelled
pm_bayes_dpar <- function(model) {
  if (identical(model$surv, "exponential")) return(rep(1, nrow(model$draws)))
  nm <- if (identical(model$surv, "weibull")) "shape" else "sigma"
  A <- as.matrix(model$fit)
  if (!nm %in% colnames(A)) {
    stop("The ", nm, " of this ", model$surv, " model is modelled by predictors: survival quantities need one ", nm,
         " for all rows.", call. = FALSE)
  }
  A[, nm]
}

## Hazard ratios of the pairs of a Weibull (or exponential) fit: with a common shape k, the hazard ratio of a
## difference d of log mean times is exp(-k d), per draw (so the uncertainty of k is carried); summarised
pm_bayes_hr <- function(model, D, level) {
  k <- pm_bayes_dpar(model)
  H <- exp(-k * D)
  s <- pm_bayes_summary(H, level)
  data.frame(hazard.ratio = s$estimate, hazard.ratio.conf.low = s$conf.low, hazard.ratio.conf.high = s$conf.high)
}

## S(t) of each draw (rows of E: S x k linear predictors, columns: rows of the pattern) at time t; par: the shape or
## sigma of each draw. brms: Weibull mu = exp(eta) is the mean, scale lambda = mu / gamma(1 + 1/k); exponential mu the
## mean; log-normal eta the mean of log time.
pm_bayes_surv_s <- function(surv, t, E, par) {
  if (t <= 0) return(matrix(1, nrow(E), ncol(E)))
  switch(surv,
         weibull = exp(-(t * gamma(1 + 1 / par) / exp(E))^par),
         exponential = exp(-t / exp(E)),
         lognormal = stats::pnorm((log(t) - E) / par, lower.tail = FALSE))
}

## survmeans() of a brms survival fit: S(t) and the median survival time of each draw at the covariate pattern,
## summarised (posterior median, equal-tailed pointwise limits). marginal = TRUE averages S(t) over the random
## effects of each draw (Gauss-Hermite, 61 nodes): the survival of the population, not of a typical cluster.
pm_bayes_survmeans <- function(model, modelterm, at, times, conf_level, marginal) {
  if (is.null(model$surv)) {
    stop("survmeans() of a Bayesian fit needs a brms survival family: weibull(), lognormal() or exponential().",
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
  par <- pm_bayes_dpar(model)
  gh <- NULL
  if (isTRUE(marginal)) {
    v <- pm_bayes_var(model)
    if (!is.null(v$slopes)) stop("marginal = TRUE with random slopes (", v$slopes, ") is not available.", call. = FALSE)
    if (is.null(v$re)) stop("marginal = TRUE needs random effects to average over; this fit has none.", call. = FALSE)
    gh <- pm_gauss_hermite(61)
    sd_u <- sqrt(v$re)
  }
  Sfun <- function(t) {
    if (is.null(gh)) return(pm_bayes_surv_s(model$surv, t, E, par))
    out <- 0
    for (q in seq_along(gh$z)) out <- out + gh$w[q] * pm_bayes_surv_s(model$surv, t, E + sd_u * gh$z[q], par)
    out
  }
  resp <- all.vars(brms::brmsterms(model$fit$formula)$respform)[1]
  if (is.null(times)) times <- seq(0, max(d[[resp]], na.rm = TRUE), length.out = 101)
  times <- sort(unique(times))
  Sl <- lapply(times, Sfun)                                         # each S x k
  qf <- function(x, p) stats::quantile(x, p, names = FALSE)
  curves <- do.call(rbind, lapply(seq_len(ncol(E)), function(j) {
    Sj <- vapply(Sl, function(m) m[, j], numeric(nrow(E)))         # S x times
    data.frame(pt$levs[rep(j, length(times)), , drop = FALSE], time = times, surv = apply(Sj, 2, stats::median),
               conf.low = apply(Sj, 2, qf, level / 2), conf.high = apply(Sj, 2, qf, 1 - level / 2), row.names = NULL)
  }))
  # median survival time of each draw: closed form when conditional; bisection on log t of S(t) = 1/2 when marginal
  med <- if (is.null(gh)) {
    switch(model$surv,
           weibull = exp(E) / gamma(1 + 1 / par) * log(2)^(1 / par),
           exponential = exp(E) * log(2),
           lognormal = exp(E))
  } else {
    lo <- matrix(log(1e-8) + min(E) - 20, nrow(E), ncol(E))
    hi <- matrix(max(E) + 20, nrow(E), ncol(E))
    for (it in 1:80) {
      mid <- (lo + hi) / 2
      Sm <- 0
      for (q in seq_along(gh$z)) {
        e <- E + sd_u * gh$z[q]
        Sm <- Sm + gh$w[q] * switch(model$surv,
                                    weibull = exp(-(exp(mid) * gamma(1 + 1 / par) / exp(e))^par),
                                    exponential = exp(-exp(mid) / exp(e)),
                                    lognormal = stats::pnorm((mid - e) / par, lower.tail = FALSE))
      }
      above <- Sm > 0.5
      lo[above] <- mid[above]
      hi[!above] <- mid[!above]
    }
    exp((lo + hi) / 2)
  }
  ms <- pm_bayes_summary(med, level)
  medians <- data.frame(pt$levs, median = ms$estimate, conf.low = ms$conf.low, conf.high = ms$conf.high, row.names = NULL)
  out <- list(curves = curves, medians = medians,
              settings = list(modelterm = modelterm, at = pt$pat, conf_level = conf_level,
                              method = paste0("posterior draws (brms ", model$surv,
                                              if (!is.null(gh)) "; averaged over the random effects" else
                                                if (isTRUE(model$random)) "; random effects at zero: a typical cluster",
                                              "); posterior medians"),
                              marginal = !is.null(gh), draws = nrow(E), model_class = "brmsfit",
                              version = as.character(utils::packageVersion("predictmeans"))))
  class(out) <- "pm_survmeans"
  out
}
