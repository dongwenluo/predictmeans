## Bayesian fits: means, pairs, contrasts and joint tests from the draws.
##
## pm_bayes_means() is predictmeans(), pm_bayes_contrasts() contrastmeans(), pm_bayes_joint() pm_joint(); the
## back-transformation of every draw (pm_bayes_back()), the settings and advice, and the print, tidy and plot methods.
## Other response families (class probabilities, zero inflation, mixtures): R/bayes-families.R.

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

## The differences of the back-transformed means (probabilities, counts, ...) of each draw, R (S x rows), summarised as
## columns of a pairs or contrasts table; NA where rows compare on their common cells ('over': not the difference of
## the means shown)
pm_bayes_response_cols <- function(tab, R, level) {
  if (is.null(R)) return(tab)
  if (!is.null(tab$over)) R[, !is.na(tab$over)] <- NA
  cbind(tab, pm_bayes_response_tab(R, level))
}
pm_bayes_response_tab <- function(R, level) {
  stats::setNames(pm_bayes_summary(R, level), c("response", "response.posterior.sd", "response.conf.low",
                                                "response.conf.high"))
}

## Which ratios the pairs have: only when the means are back-transformed by exp (the link or trans = exp): time ratios
## (survival families), ratios of medians (log-normal), else as for any model (pm_ratio_kind(): log, logit)
pm_bayes_ratio_kind <- function(model, opt) {
  exp_scale <- isTRUE(opt$link_scale) || identical(opt$trans, exp)
  if (!inherits(model, "pm_bayesfit")) return(pm_ratio_kind(opt$trans, model, isTRUE(opt$link_scale)))
  if (isTRUE(model$cox)) return(if (exp_scale) "hazard")
  if (!is.null(model$ord)) return(if (identical(model$ord$link, "logit") && model$ord$family == "cumulative") "logit")
  if (!is.null(model$surv)) return(if (exp_scale) "time")
  if (isTRUE(model$lognormal)) return(if (exp_scale) "log")
  pm_ratio_kind(opt$trans, model, isTRUE(opt$link_scale))
}

## Letters from the simultaneous intervals of the pairs: two means share a letter when the band of their
## difference holds 0 (only with 'adj': pointwise intervals would not make a set of letters that holds jointly)
pm_bayes_letters <- function(pairs, labels) {
  sig <- !is.na(pairs$adj.conf.low) & (pairs$adj.conf.low > 0 | pairs$adj.conf.high < 0)
  P <- matrix(1, length(labels), length(labels), dimnames = list(labels, labels))
  P[cbind(pairs$level1, pairs$level2)] <- P[cbind(pairs$level2, pairs$level1)] <- ifelse(sig, 0, 1)
  as.character(multcompLetters(P, Letters = pm_letter_set(), threshold = 0.5)[labels])
}

## predictmeans() of a Bayesian fit: called after the K matrix is made (pm_estimate())
pm_bayes_means <- function(opt, est) {
  model <- opt$model
  if (!is.null(model$cat$mixture)) return(pm_bayes_mix_means(opt, est))   # (brms mixture())
  if (!is.null(model$cat)) return(pm_bayes_cat_means(opt, est))      # (brms categorical: class probabilities)
  draws <- pm_draws(model)
  level <- opt$slevel
  if (!is.null(opt$permlist)) stop("Permutation tests do not apply to a Bayesian fit.", call. = FALSE)
  if (isTRUE(opt$letter_ci)) warning("'letter_ci' does not apply to a Bayesian fit; ignored.", call. = FALSE)
  K <- est$K
  KK <- est$KK
  flag <- attr(KK, "estimable")
  ok <- if (is.null(flag)) rep(TRUE, nrow(K)) else unname(flag[rownames(K)])
  M <- pm_bayes_lin(draws, K, ok)
  # ordinal: the latent mean x'b - mean(thresholds), as clm and emmeans' latent mode (R/ordinal.R); differences are
  # those of x'b (the class probabilities: pm_bayes_probs(), from the cells)
  thr0 <- if (!is.null(model$ord)) rowMeans(model$ord$thr) else 0
  M <- M - thr0
  # MCMCglmm ordinal: on the standard probit scale (latent sd 1), as clm(link = "probit") and brms: divided by
  # sqrt(1 + units) per draw (MCMCglmm's latent residual sd)
  if (!is.null(model$ord$scale)) M <- M / model$ord$scale
  means <- est$label
  rownames(means) <- NULL
  for (v in names(means)) if (is.matrix(means[[v]])) means[[v]] <- as.vector(means[[v]])
  means <- cbind(means, pm_bayes_summary(M, level))
  mt <- pm_bayes_mean_type(model, opt$mean_type)
  # (class probabilities and overall means already average the cells on the response scale; 2026-12-10, F02)
  if (identical(opt$average, "response") && !mt %in% c("prob", "mean_class", "overall")) {
    stop("average = \"response\" is not yet available for Bayesian fits: their means average the cells on the ",
         "link scale per draw.", call. = FALSE)
  }
  # the overall mean of a zero-inflated or hurdle model replaces the back-transformed mean of its count part
  back <- if (mt == "overall") {
    if (!isFALSE(opt$bias_adjust) && !isTRUE(opt$bias_adjust)) {
      stop("For a Bayesian fit 'bias_adjust' is TRUE or FALSE.", call. = FALSE)
    }
    pm_bayes_overall_tab(model, draws, est$ctr.matrix$refgrid, match(rownames(K), rownames(KK)), ok, level,
                         isTRUE(opt$bias_adjust))
  } else if (mt %in% c("prob", "mean_class")) {
    list(tab = NULL, label = NULL)                   # (the class probabilities below are the response scale)
  } else pm_bayes_back(opt, model, M, level, K)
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
    # (overall means: the log of the ratio of the two overall means, so pd, the band and the letters are theirs)
    D <- if (mt == "overall") pm_bayes_overall_pairs(back, back$draws, pp$j[keep], pp$i[keep], cr) else
      pm_bayes_lin(draws, structure(cr$L, dimnames = list(NULL, colnames(K))), !cr$na)
    if (!is.null(model$ord$scale) && mt != "overall") D <- D / model$ord$scale    # (MCMCglmm ordinal, as the means)
    fam <- if (is.null(by)) rep(1L, ncol(D)) else match(by[pp$j[keep]], unique(by))
    pairs <- data.frame(level1 = rownames(K)[pp$j[keep]], level2 = rownames(K)[pp$i[keep]], stringsAsFactors = FALSE)
    if (!is.null(by)) pairs$by <- by[pp$j[keep]]
    if (any(cr$sub)) pairs$over <- cr$over
    pairs <- cbind(pairs, pm_bayes_compare(D, level, band = band, rope = rope, families = fam))
    pairs <- pm_ratio_cols(pairs, if (mt == "overall") "log" else pm_bayes_ratio_kind(model, opt))
    if (!is.null(back$draws)) {
      pairs <- pm_bayes_response_cols(pairs, back$draws[, pp$j[keep], drop = FALSE] -
                                        back$draws[, pp$i[keep], drop = FALSE], level)
    }
    if (identical(pm_bayes_ratio_kind(model, opt), "time") && model$surv != "lognormal") {
      pairs <- cbind(pairs, pm_bayes_hr(model, D, level))
    }
    if (band) {
      grp <- rep(NA_character_, n)
      for (f in unique(fam)) {
        idx <- sort(unique(c(pp$j[keep][fam == f], pp$i[keep][fam == f])))
        grp[idx] <- pm_bayes_letters(pairs[fam == f, , drop = FALSE], rownames(K)[idx])
      }
      means <- pm_set_letters(means, grp)        # (R/tidy.R)
    }
  }
  settings <- pm_bayes_settings(model, opt$modelterm, level, if (band) "simultaneous (Besag et al. 1995)" else "none",
                                opt$atvar, back$label, rope, nrow(draws))
  # the draws, for autoplot(type = "draws") and further use (columns: the rows of means and pairs)
  settings$mean_type <- mt
  settings$bias_adjust <- isTRUE(opt$bias_adjust)
  if (mt == "overall") {
    settings$pairs_scale <- "estimate: log of the ratio of the overall means; ratio: their ratio"
  }
  if (!is.null(model$ord)) settings$scale <- pm_bayes_ord_scale(model)
  out <- structure(list(means = pm_col_order(means, c(opt$atvar, opt$vars)), pairs = pm_pairs_tidy(pairs, opt$vars, opt$atvar),
                         settings = settings), class = "pm_bayesmeans",
                   draws = list(means = M, pairs = if (!is.null(pairs)) D, response = back$draws))
  # class probabilities or the mean class of a cumulative model, for each mean
  if (mt %in% c("prob", "mean_class")) {
    out$probs <- pm_bayes_probs(model, draws, est$ctr.matrix$refgrid, match(rownames(K), rownames(KK)), ok,
                                means[opt$vars], level, isTRUE(opt$bias_adjust), mt)
  }
  do.call(pm_add_advice, c(list(out), pm_bayes_advice(model, nrow(draws)), list(pm_advice_bayes_prob_sum(out$probs))))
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
  lim <- pm_advice_limits
  if (!is.null(dg) && (dg$rhat > lim$bayes_rhat || dg$ess < lim$bayes_ess)) {
    rows$conv <- pm_advice("posterior_not_converged", paste0(
      "The draws of the coefficients may not have converged (largest Rhat ", format(round(dg$rhat, 3)),
      ", smallest bulk or tail ESS ", format(round(dg$ess)), "; aim for Rhat <= 1.01 and ESS >= 400): run longer or more ",
      "chains before using these summaries."), "caution")
  }
  if (S < pm_advice_limits$bayes_draws) {
    rows$few <- pm_advice("posterior_few_draws", paste0(
      "Only ", S, " posterior draws: the interval limits (tail quantiles) have a large Monte Carlo error; use at ",
      "least 1,000 (e.g. 4 chains of 500 kept draws)."), "note")
  }
  rows
}

## Back-transformed summaries: the inverse link (or the user's 'trans') of each draw, then summarised. The median
## and the limits are those of the link scale transformed (monotone h); the SD is of the transformed draws.
pm_bayes_back <- function(opt, model, M, level, K) {
  trans <- opt$trans
  ba <- opt$bias_adjust
  if (!is.function(trans) || identical(trans, I)) {
    if (!isFALSE(ba)) warning("'bias_adjust' applies to back-transformed means; ignored.", call. = FALSE)
    return(list(tab = NULL, label = NULL))
  }
  link <- isTRUE(opt$link_scale)
  random <- inherits(model, "pm_bayesfit") && isTRUE(model$random)
  units <- inherits(model, "pm_bayesfit") && !is.null(pm_bayes_var(model)$units)   # (MCMCglmm non-gaussian)
  surv <- if (inherits(model, "pm_bayesfit")) model$surv
  lognormal <- inherits(model, "pm_bayesfit") && isTRUE(model$lognormal)
  from_formula <- grepl("model formula", paste(opt$trans_by, collapse = ""))
  if (!is.null(opt$sigma)) warning("'sigma' does not apply to a Bayesian fit (its draws are used); ignored.", call. = FALSE)
  if (isTRUE(ba)) {
    s2 <- pm_bayes_s2(model, link, K)
    H <- pm_bayes_popmean(trans, M, s2)
    what <- if (!is.null(surv)) {
      paste0("the mean survival time: exp of each draw averaged over the ",
             if (lognormal) "residual variance and the random effects" else "random effects")
    } else if (lognormal) {
      "the mean: exp of each draw averaged over the residual variance and the random effects"
    } else if (link) {
      "the population mean: the inverse link averaged over the random effects of each draw"
    } else {
      "the mean: the back-transformation of each draw averaged over the random effects and the residual variance"
    }
  } else {
    if (!isFALSE(ba)) stop("For a Bayesian fit 'bias_adjust' is TRUE or FALSE (the mean over the random effects is ",
                           "computed for each draw).", call. = FALSE)
    H <- matrix(as.numeric(trans(as.vector(M))), nrow(M))
    what <- paste0(if (!is.null(surv) && link) paste0("the ", if (lognormal) "median" else "mean",
                                                       " survival time, exp of each draw") else
      if (lognormal && link) "the median of the response, exp of each draw" else
      if (link) "the inverse link of each draw" else if (from_formula)
        "the inverse of the response transformation of each draw: the median of the response for one observation" else
      "'trans' of each draw",
                   if (random) " (random effects at zero: a typical cluster)",
                   if (units) " (the additive overdispersion 'units' at zero: not the mean)",
                   if (random || units || lognormal || from_formula) "; bias_adjust = TRUE gives the mean")
  }
  # (families whose mu is a part of the model: say which)
  if (isFALSE(ba) && link && isTRUE(model$cox)) {
    what <- "the hazard relative to the data's average linear predictor (exp of each draw)"
  } else if (link && !is.null(model$zih)) {
    what <- paste0("the mean of the ", if (model$zih$type == "zi") "count part, without the extra zeros" else
      "untruncated distribution of the non-zero part", " (mu, inverse link of each draw",
      if (isTRUE(ba)) " averaged over the random effects of the draw" else if (random) "; random effects at zero",
      "); mean_type = \"overall\" gives the overall mean")
  }
  tab <- pm_bayes_response_tab(H, level)
  label <- list(by = if (link) "the inverse link" else "trans", estimate = paste0("posterior median of ", what),
                average = "link")
  list(tab = tab, label = label, draws = H)
}

## The variance of the random effects at each row of K, for each draw: z' Sigma_g z summed over the grouping factors g,
## z the row's values of the terms of g ("(Intercept)": 1, a slope: the design column of the same name; for a mean
## averaged over the cells of a factor, the averaged row: the variance at the link-scale mean). S x nrow(K), or NULL
## without random effects (need: the option that needs them, for the message). (Random intercepts only: the sum of
## their variances in every column.)
pm_bayes_zvar <- function(model, K, need = NULL, part = "mu") {
  re <- pm_bayes_re(model, part)
  if (is.null(re$tab) && !is.null(need)) stop(need, " needs random effects to average over; this fit has none.",
                                               call. = FALSE)
  if (is.null(re$tab)) return(NULL)
  K <- rbind(K)
  # (cox(): K is centred at the data's means, the random slopes act on the variable itself)
  ctr <- if (!is.null(model$centre)) model$centre else numeric(0)
  zval <- function(term) {
    if (term == "(Intercept)") return(rep(1, nrow(K)))
    if (term %in% colnames(K)) return(K[, term] + if (term %in% names(ctr)) ctr[[term]] else 0)
    stop("The random-effect term '", term, "' is not a column of the fixed-effect design, so its value at the means ",
         "is not known: put the same term in the fixed part of the model with the same coding (a factor in ",
         "MCMCglmm us(f):g or idh(f):g is coded without an intercept, unlike the fixed part).", call. = FALSE)
  }
  out <- matrix(0, nrow(re$draws), nrow(K))
  for (i in seq_len(nrow(re$tab))) {
    za <- zval(re$tab$a[i])
    zb <- zval(re$tab$b[i])
    out <- out + outer(re$draws[, i], if (re$tab$a[i] == re$tab$b[i]) za * za else 2 * za * zb)
  }
  out
}

## The variance averaged over by bias_adjust, for each draw and row of K (S x nrow(K)): the variance of the random
## effects at the row (pm_bayes_zvar(): intercepts and slopes), plus the residual variance for a transformed normal or
## a log-normal response
pm_bayes_s2 <- function(model, link, K) {
  v <- pm_bayes_var(model)
  zv <- pm_bayes_zvar(model, K)
  re <- if (is.null(zv)) 0 else zv
  if (link && isTRUE(model$lognormal)) {                 # (log-normal: the mean of y is exp(mu + sigma^2/2))
    if (is.null(v$sigma2)) stop("bias_adjust of a log-normal model needs one sigma for all rows.", call. = FALSE)
    return(v$sigma2 + re)
  }
  if (link) {
    if (!is.null(v$units)) return(v$units + re)        # (MCMCglmm: the additive residual is on the link scale too)
    if (is.null(zv)) stop("bias_adjust: a model without random effects on a link scale needs no adjustment (the ",
                          "inverse link of each draw is already the mean); use bias_adjust = FALSE.", call. = FALSE)
    return(zv)
  }
  if (is.null(v$sigma2)) stop("bias_adjust with 'trans' needs a normal response with a residual SD ('sigma').",
                              call. = FALSE)
  v$sigma2 + re
}

## Draws of the residual variance parameters used by bias_adjust, R2 and survmeans(marginal = TRUE) (the random
## effects: pm_bayes_zvar()): sigma2 (the residual variance of a normal response, or of log y for a log-normal one),
## units (MCMCglmm's additive overdispersion of a non-normal response)
pm_bayes_var <- function(model) {
  out <- list()
  if (inherits(model$fit, "MCMCglmm")) {
    u <- as.numeric(as.matrix(model$fit$VCV)[, "units"])
    if (model$family$family == "gaussian") out$sigma2 <- u else out$units <- u   # (additive overdispersion)
  } else if (model$family$family %in% c("gaussian", "lognormal") && !"sigma" %in% model$dpars) {
    sg <- pm_bayes_par(model, "sigma")
    if (!is.null(sg)) out$sigma2 <- as.numeric(sg)^2
  }
  out
}

## E h(m + s Z), Z standard normal, for every draw (rows of M) with its own s^2, vectorised over the cells:
## Gauss-Hermite with 31 and 61 nodes; where they disagree (a wide s: h has poles near the real line, e.g. plogis,
## and Gauss-Hermite converges slowly), the trapezoid rule in z on [-12, 12] with steps 0.02 and 0.01, which converges
## exponentially for such integrands; the few cells left go to pm_normal_mean() (R/back-transform.R: poles,
## adaptive integration)
## h(x) of a vector, or h(x, idx) when it depends on the cell (idx: positions in M, e.g. a draw's own shape).
pm_bayes_popmean <- function(h, M, s2) {
  s <- matrix(sqrt(s2), nrow(M), ncol(M))           # (s2: one per draw, or one per draw and cell)
  hh <- if (length(formals(h)) >= 2 && !is.null(attr(h, "cells"))) h else function(x, idx) h(x)
  rule <- function(z, w, idx) {
    out <- 0
    for (k in seq_along(z)) out <- out + w[k] * as.numeric(hh(M[idx] + s[idx] * z[k], idx))
    out
  }
  gh <- function(n) { g <- pm_gauss_hermite(n); function(idx) rule(g$z, g$w, idx) }
  tz <- function(step) {
    z <- seq(-12, 12, by = step)
    function(idx) rule(z, step * stats::dnorm(z), idx)
  }
  idx <- which(!is.na(M))
  v <- matrix(NA_real_, nrow(M), ncol(M))
  for (pair in list(list(gh(31), gh(61)), list(tz(0.02), tz(0.01)))) {
    if (!length(idx)) break
    a <- pair[[1]](idx)
    b <- pair[[2]](idx)
    ok <- is.finite(a) & is.finite(b) & abs(a - b) <= 1e-8 * pmax(1, abs(b))
    v[idx[ok]] <- b[ok]
    idx <- idx[!ok]
  }
  for (k in idx) {
    v[k] <- tryCatch(pm_normal_mean(function(x) hh(x, rep(k, length(x))), s[k], "mean")(M[k]), error = function(e) {
      stop("bias_adjust: the mean over the random effects does not exist for some draws (the back-transformation ",
           "has a pole or overflows where the random effects have mass); use bias_adjust = FALSE.", call. = FALSE)
    })
  }
  v
}

#' @exportS3Method print pm_bayesmeans
print.pm_bayesmeans <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  s <- x$settings
  cat("Posterior summaries of the means of '", s$modelterm, "' (", s$model_class, " model, ", s$draws, " draws)\n",
      "Estimate: posterior median; limits: ", (1 - s$level) * 100, "% equal-tailed credible interval; no df\n",
      sep = "")
  if (!is.null(s$scale)) cat("Scale: ", s$scale, "\n", sep = "")
  if (!is.null(s$back_transform)) cat("Response scale: ", s$back_transform$estimate, "\n", sep = "")
  if (!is.null(s$pairs_scale)) cat("Pairs: ", s$pairs_scale, "\n", sep = "")
  cat("\n")
  num <- function(d) { d[] <- lapply(d, function(z) if (is.numeric(z)) signif(z, digits) else z); d }
  m <- x$means[setdiff(names(x$means), "estimable")]
  for (k in intersect(c("group", ".group"), names(m))) if (is.character(m[[k]])) m[[k]] <- pm_letters_align(m[[k]])
  print(num(m), row.names = FALSE)
  if (!is.null(x$pairs)) {
    cat("\nPairwise differences", if (!is.null(s$atvar)) paste0(" within each level of ", paste(s$atvar, collapse = " and ")),
        " (pd: probability of direction", if (!is.null(s$equivalence)) paste0("; p.rope: posterior probability within (",
        paste(format(pm_equiv_shown(s$equivalence)), collapse = ", "), ")",
        if (!is.null(attr(s$equivalence, "noun"))) paste0(" on the ", attr(s$equivalence, "noun"), " scale")), if (s$adjust != "none") "; adj.conf: simultaneous band",
        "):\n", sep = "")
    print(num(x$pairs), row.names = FALSE)
    if (!is.null(pm_letters_of(x$means))) cat("Means sharing a letter: the simultaneous band of their difference holds 0 (not evidence that they are equal).\n")
  }
  if (!is.null(x$probs)) {
    cat("\n", if (identical(attr(x$probs, "what"), "mean_class")) "Mean class" else "Class probabilities",
        if (isTRUE(attr(x$probs, "population_average"))) " averaged over the random effects" else
          if (isTRUE(attr(x$probs, "random"))) " (random effects at zero)",
        " at each mean (averaged over the cells of the mean):\n", sep = "")
    print(num(x$probs), row.names = FALSE)
  }
  pm_print_advice(x)
  invisible(x)
}

## summary(): the same view as print() (it already lists the pairs), so summary(pm) works for every predictmeans() result.
#' @exportS3Method summary pm_bayesmeans
summary.pm_bayesmeans <- function(object, ...) object

#' @exportS3Method generics::tidy pm_bayesmeans
tidy.pm_bayesmeans <- function(x, what = c("means", "pairs", "probs"), scale = c("model", "response"), ...) {
  pm_result_table(x, match.arg(what), c("means", "pairs", "probs"), scale = match.arg(scale))   # R/tidy.R
}
#' @exportS3Method as.data.frame pm_bayesmeans
as.data.frame.pm_bayesmeans <- function(x, row.names = NULL, optional = FALSE, what = c("means", "pairs", "probs"),
                                        ...) {
  x[[match.arg(what)]]
}

#' @rdname autoplot.predictmeans
#' @param what For a Bayesian result with \code{type = "draws"}: the posterior distributions of the \code{"means"}
#'   or of the \code{"pairs"}.
#' @exportS3Method ggplot2::autoplot pm_bayesmeans
autoplot.pm_bayesmeans <- function(object, type = c("means", "pairs", "draws"), scale = c("auto", "model", "response"),
                                   what = c("means", "pairs"), ...) {
  pm_check_dots(...)
  type <- match.arg(type)
  scale <- match.arg(scale)
  s <- object$settings
  if (type == "draws") return(pm_bayes_draws_plot(object, match.arg(what), scale))
  if (type == "pairs") {
    p <- object$pairs
    if (is.null(p)) stop("There are no pairwise comparisons to plot (adj = \"none\" compares the pairs).", call. = FALSE)
    rcol <- intersect(c("time.ratio", "odds.ratio", "ratio"), names(p))[1]      # (columns that are exp(estimate))
    ratio <- !is.na(rcol) && scale != "model"
    band <- !is.null(p$adj.conf.low)
    f <- if (ratio) exp else identity
    d <- data.frame(est = f(p$estimate), lo = f(if (band) p$adj.conf.low else p$conf.low),
                    hi = f(if (band) p$adj.conf.high else p$conf.high),
                    row = factor(paste(p$level1, if (ratio) "/" else "-", p$level2)))
    d$row <- factor(d$row, levels = rev(unique(d$row)))
    if (!is.null(p$by)) d$by <- p$by
    return(ggplot2::ggplot(d, ggplot2::aes(x = .data$est, y = .data$row)) +
      ggplot2::geom_vline(xintercept = if (ratio) 1 else 0, linetype = pm_style_defaults$ref_linetype,
                        colour = pm_style_defaults$ref, linewidth = pm_style_defaults$ref_linewidth) +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lo, xmax = .data$hi), width = 0.2, orientation = "y",
                             colour = pm_style_defaults$line, linewidth = 0.8, na.rm = TRUE) +
      ggplot2::geom_point(colour = pm_style_defaults$line, size = 2) +
      (if (ratio) ggplot2::scale_x_log10()) +
      (if (!is.null(d$by)) ggplot2::facet_wrap(~ by, scales = "free_y")) +
      ggplot2::labs(x = if (ratio) paste0(sub("\\.", " ", sub("\\.?ratio$", " ratio", rcol)), " (log axis)") else "difference",
                    y = NULL, title = pm_wrap_title(paste0("Posterior medians of the pairwise ", if (ratio) "ratios" else "differences",
                                                           " for '", s$modelterm, "' with ", (1 - s$level) * 100, "% ",
                                                           if (band) "simultaneous bands" else "credible intervals"), 14)) +
      pm_theme())
  }
  m <- object$means
  resp <- scale != "model" && !is.null(m$response)
  vars <- unlist(strsplit(s$modelterm, ":"))
  m$row <- factor(do.call(paste, c(lapply(m[vars], as.character), sep = ":")), levels = unique(do.call(paste, c(lapply(m[vars], as.character), sep = ":"))))
  m$y <- if (resp) m$response else m$estimate
  m$lo <- if (resp) m$response.conf.low else m$conf.low
  m$hi <- if (resp) m$response.conf.high else m$conf.high
  ggplot2::ggplot(m, ggplot2::aes(x = .data$row, y = .data$y)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), width = 0.15, colour = pm_style_defaults$line, na.rm = TRUE) +
    ggplot2::geom_point(colour = pm_style_defaults$line, size = 2) +
    ggplot2::labs(x = s$modelterm, y = if (resp) "Posterior median (response scale)" else "Posterior median",
                  title = pm_wrap_title(paste0("Posterior medians for '", s$modelterm, "' with ", (1 - s$level) * 100,
                                               "% credible intervals"), 14)) +
    pm_theme()
}

#' @rdname autoplot.predictmeans
#' @exportS3Method plot pm_bayesmeans
plot.pm_bayesmeans <- function(x, ...) pm_plot_via_autoplot(x, ...)

## contrastmeans() of a Bayesian fit: each row of rK (contrasts in coefficient space) from the draws
pm_bayes_contrasts <- function(model, K, rK, ctrmatrix, cr, modelterm, adj, level, equivalence, joint = FALSE) {
  draws <- pm_draws(model)
  rope <- pm_equiv_margins(equivalence)
  band <- !identical(adj, "none") && nrow(rK) > 1
  D <- pm_bayes_lin(draws, structure(rK, dimnames = list(NULL, colnames(rK))), !cr$na)
  cn <- if (is.null(rownames(ctrmatrix))) paste("contrast", seq_len(nrow(ctrmatrix))) else rownames(ctrmatrix)
  tab <- cbind(data.frame(contrast = cn, stringsAsFactors = FALSE),
               pm_bayes_compare(D, level, band = band, rope = rope))
  if (any(cr$sub)) tab$over <- cr$over
  # the ratios and the contrasts of the back-transformed means, by the model's own rule, as predictmeans()'s pairs
  tr <- if (is.null(model$ord)) pm_default_trans(model)
  opt <- list(trans = tr$fun, link_scale = isTRUE(tr$link), bias_adjust = FALSE)
  if (all(abs(rowSums(ctrmatrix)) < 1e-8)) tab <- pm_ratio_cols(tab, pm_bayes_ratio_kind(model, opt))
  if (!is.null(tr)) {
    use <- colSums(abs(ctrmatrix)) > 0
    H <- pm_bayes_back(opt, model, pm_bayes_lin(draws, K[use, , drop = FALSE], rep(TRUE, sum(use))), level,
                       K[use, , drop = FALSE])$draws
    tab <- pm_bayes_response_cols(tab, tcrossprod(H, ctrmatrix[, use, drop = FALSE]), level)
  }
  tab <- pm_col_order(tab, c("contrast", "over"))
  settings <- pm_bayes_settings(model, modelterm, level, if (band) "simultaneous (Besag et al. 1995)" else "none",
                                NULL, NULL, rope, nrow(draws))
  out <- structure(list(contrasts = tab, settings = settings), class = "pm_bayescontrasts")
  if (joint) {                                   # (the posterior region through 0 of all the contrasts)
    if (any(cr$na)) stop("A contrast has no cells in common: no joint region.", call. = FALSE)
    j <- pm_bayes_joint(draws, structure(rK, dimnames = list(NULL, colnames(rK))))
    out$joint <- data.frame(df1 = j[1], d2 = j[2], p.contour = j[3])
  }
  rows <- pm_bayes_advice(model, nrow(draws))
  if (any(cr$sub)) rows$over <- pm_common_cells_advice()          # (contrasts on the cells their means share)
  do.call(pm_add_advice, c(list(out), rows))
}

#' @exportS3Method print pm_bayescontrasts
print.pm_bayescontrasts <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  s <- x$settings
  cat("Posterior summaries of contrasts of '", s$modelterm, "' (", s$model_class, " model, ", s$draws, " draws)\n",
      "Estimate: posterior median; limits: ", (1 - s$level) * 100, "% equal-tailed credible interval",
      if (s$adjust != "none") "; adj.conf: simultaneous band", "; pd: probability of direction\n\n", sep = "")
  d <- x$contrasts
  d[] <- lapply(d, function(z) if (is.numeric(z)) signif(z, digits) else z)
  print(d, row.names = FALSE)
  if (!is.null(x$joint)) {
    cat("\nJoint: the posterior region through 0 (p.contour: (b + 1) / (S + 1), b of the S draws at least as far ",
        "from the posterior mean as 0; smallest possible ", signif(1 / (s$draws + 1), 2), ")\n", sep = "")
    print(signif(x$joint, digits), row.names = FALSE)
  }
  pm_print_advice(x)
  invisible(x)
}
#' @exportS3Method generics::tidy pm_bayescontrasts
tidy.pm_bayescontrasts <- function(x, what = c("contrasts", "joint"), scale = c("model", "response"), ...) {
  pm_result_table(x, match.arg(what), c("contrasts", "joint"), scale = match.arg(scale))         # R/tidy.R
}
#' @exportS3Method as.data.frame pm_bayescontrasts
as.data.frame.pm_bayescontrasts <- function(x, row.names = NULL, optional = FALSE, what = c("contrasts", "joint"),
                                            ...) {
  x[[match.arg(what)]]
}

## Posterior densities of the means or pairs (autoplot(type = "draws")): one half-eye per row, the density of its
## draws above a line for the credible interval (thick: the central 66%) and a point at the median. Ratios of a
## log-scale pair on a log axis.
pm_bayes_draws_plot <- function(object, what, scale) {
  s <- object$settings
  dr <- attr(object, "draws")
  tab <- object[[what]]
  if (is.null(tab) || is.null(dr[[what]])) stop("There are no ", what, " to plot (adj = \"none\" for pairs).", call. = FALSE)
  resp <- what == "means" && scale == "response" || (what == "means" && scale == "auto" && !is.null(dr$response))
  X <- if (resp) dr$response else dr[[what]]
  rcol <- intersect(c("time.ratio", "odds.ratio", "ratio"), names(tab))[1]    # (columns that are exp(estimate))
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
                         data = dens, fill = pm_style_defaults$band, alpha = pm_style_defaults$alpha, colour = NA) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lo, xend = .data$hi, y = .data$row, yend = .data$row), data = iv,
                          colour = pm_style_defaults$line, linewidth = 0.6) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lo66, xend = .data$hi66, y = .data$row, yend = .data$row), data = iv,
                          colour = pm_style_defaults$line, linewidth = 1.6) +
    ggplot2::geom_point(ggplot2::aes(x = .data$med, y = .data$row), data = iv, colour = pm_style_defaults$line, size = 2) +
    (if (what == "pairs") ggplot2::geom_vline(xintercept = if (ratio) 1 else 0, linetype = pm_style_defaults$ref_linetype,
                        colour = pm_style_defaults$ref, linewidth = pm_style_defaults$ref_linewidth)) +
    (if (ratio) ggplot2::scale_x_log10()) +
    ggplot2::scale_y_continuous(breaks = seq_along(lab), labels = lab, expand = ggplot2::expansion(add = c(0.3, 0.9))) +
    ggplot2::labs(x = if (what == "pairs") (if (ratio) paste0(sub(".", " ", rcol, fixed = TRUE), " (log axis)") else "difference") else
                    if (resp) "response scale" else "model scale",
                  y = NULL,
                  title = pm_wrap_title(paste0("Posterior distributions of the ", if (what == "pairs") "pairwise ",
                                               if (what == "pairs") (if (ratio) "ratios" else "differences") else "means",
                                               " for '", s$modelterm, "'"), 14),
                  caption = paste0("Point: median; lines: 66% and ", (1 - s$level) * 100, "% equal-tailed intervals")) +
    pm_theme()
  p
}

## The joint "test" of the rows of L (contrasts in coefficient space) from the draws: the posterior probability of the
## draws at least as far from the posterior mean as 0 is, in the Mahalanobis distance of the posterior covariance
## (Box and Tiao's contour probability for a normal posterior; the smallest highest-density-type region that
## contains 0 has probability 1 - p.contour). For a normal linear model with flat priors it is close to the F test's
## p-value (the posterior of L b is multivariate t), with much data to the Wald test's. Returns c(r, d2 of 0, p.contour); rows of L that are linear combinations of others are dropped.
pm_bayes_joint <- function(draws, L) {
  L <- rbind(L)
  ql <- qr(t(L))
  L <- L[ql$pivot[seq_len(ql$rank)], , drop = FALSE]
  D <- draws[, colnames(L), drop = FALSE] %*% t(L)
  m <- colMeans(D)
  V <- stats::cov(D)
  Dc <- sweep(D, 2, m)
  d2 <- rowSums((Dc %*% solve(V)) * Dc)
  d0 <- drop(m %*% solve(V, m))
  c(nrow(L), d0, (sum(d2 >= d0) + 1) / (length(d2) + 1))     # (0 counted as one more draw: never 0)
}
