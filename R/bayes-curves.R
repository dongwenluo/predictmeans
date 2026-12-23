## Bayesian fits: curves and slopes from the draws (covariatemeans(), pm_slopes()).

## The back-transformation of a curve function, as pm_setup() decides it for predictmeans(): the user's 'trans', else
## the inverse link, else the inverse of a response transformation in the formula (pm_bayes_back() options)
pm_bayes_trans_opt <- function(model, trans, bias_adjust, sigma) {
  link <- pm_link_trans(model)
  if (!is.null(trans)) {
    pm_trans_check(model, trans)                       # a 'trans' that contradicts the formula (R/back-transform.R)
    return(list(trans = trans, link_scale = FALSE, trans_by = "trans", bias_adjust = bias_adjust, sigma = sigma))
  }
  if (!is.null(link)) {
    return(list(trans = link, link_scale = TRUE, trans_by = "the inverse link", bias_adjust = bias_adjust, sigma = sigma))
  }
  rt <- pm_response_trans(model)
  if (!is.null(rt)) {
    message("The response is ", rt$label, ": the fitted lines are back-transformed to the original scale ",
            "(trans = I: no back-transformation).")
    return(list(trans = rt$fun, link_scale = FALSE, trans_by = "the inverse of the response (the model formula)",
                bias_adjust = bias_adjust, sigma = sigma))
  }
  list(trans = I, link_scale = FALSE, trans_by = NA_character_, bias_adjust = bias_adjust, sigma = sigma)
}

## The settings of a Bayesian curve result (covariatemeans())
pm_bayes_curve_settings <- function(model, modelterm, covariate, level, back, S, ...) {
  c(pm_curve_settings(model, modelterm, covariate, level, "none (posterior draws)", "conditional", back$label, ...),
    list(inference = "Bayesian", estimate = "posterior median", interval = "equal-tailed", draws = S,
         model_class = model$class0))
}

## covariatemeans() of a Bayesian fit: each point of each curve from the draws (KK: K rows in the coefficient
## columns, est: estimable rows); limits pointwise
pm_bayes_curves <- function(model, KK, pltdf, est, vars, covariate, modelterm, level, trans, bias_adjust, sigma,
                            mdf, plot_data, pargs, draw) {
  draws <- pm_draws(model)
  M <- pm_bayes_lin(draws, KK, est)
  opt <- pm_bayes_trans_opt(model, trans, bias_adjust, sigma)
  back <- pm_bayes_back(opt, model, M, level, KK)
  lab_cols <- c(setdiff(intersect(vars, names(pltdf)), covariate), intersect(covariate, names(pltdf)))
  means <- cbind(pltdf[, lab_cols, drop = FALSE], pm_bayes_summary(M, level))
  if (!is.null(back$tab)) means <- cbind(means, back$tab)
  rownames(means) <- NULL
  pred <- pltdf
  pred$Mean <- if (is.null(back$tab)) means$estimate else means$response
  pred$LL <- if (is.null(back$tab)) means$conf.low else means$response.conf.low
  pred$UL <- if (is.null(back$tab)) means$conf.high else means$response.conf.high
  pred$factors <- if (setequal(modelterm, covariate)) factor(1) else factor(do.call(paste, c(pltdf[, vars, drop = FALSE], sep = ":")))
  if (length(covariate) == 1) colnames(pred)[colnames(pred) == covariate] <- "xvar"
  # combinations of factor levels with no data have no curve (as for other fits)
  if (!setequal(modelterm, covariate) && !is.null(mdf) && all(vars %in% names(mdf))) {
    ndf <- as.data.frame(table(mdf[, vars, drop = FALSE]))
    names(ndf)[seq_along(vars)] <- vars                # (keeps names such as factor(trt))
    empty <- do.call(paste, c(ndf[ndf$Freq == 0, vars, drop = FALSE], sep = ":"))
    keep <- !as.character(pred$factors) %in% empty
    pred <- pred[keep, , drop = FALSE]
    means <- means[keep, , drop = FALSE]
    M <- M[, keep, drop = FALSE]
    rownames(means) <- NULL
  }
  settings <- pm_bayes_curve_settings(model, modelterm, covariate, level, back, nrow(draws),
                                      covariates = pm_cov_fixed(pltdf, c(vars, covariate)),
                                      response = pm_response_label_info(model, opt$trans, isTRUE(opt$link_scale),
                                                                        !is.null(back$tab)))
  out <- pm_curve_result(means = means, settings = settings, legacy = list(plt = FALSE, pred_df = pred))
  attr(out, "plot_data") <- plot_data
  attr(out, "draws") <- M
  out <- do.call(pm_add_advice, c(list(out), pm_bayes_advice(model, nrow(draws))))
  pm_curve_add_plot(out, pargs, draw)
}

## covariatemeans(contr = ) of a Bayesian fit: the difference of two curves at each covariate value, from the draws,
## on the model scale (or of the back-transformed curves, contr_scale = "response"); band = "simultaneous": the
## Besag band over the covariate values
pm_bayes_curve_diff <- function(contr, KK, pltdf, vars, covariate, modelterm, model, level, trans, contr_scale, band,
                                bias_adjust, sigma, plot_data, pargs, draw) {
  if (length(covariate) != 1 || setequal(modelterm, covariate)) {
    stop("'contr' compares two levels of 'modelterm' along one covariate.", call. = FALSE)
  }
  lab <- do.call(paste, c(lapply(pltdf[vars], as.character), sep = ":"))
  levs <- unique(lab)
  k <- if (is.numeric(contr)) contr else match(contr, levs)
  if (length(contr) != 2 || anyNA(k) || any(!k %in% seq_along(levs)) || k[1] == k[2]) {
    stop("'contr' must be two different levels of '", modelterm, "': ", paste(levs, collapse = ", "), ".", call. = FALSE)
  }
  x <- pltdf[[covariate]]
  a <- which(lab == levs[k[1]])
  b <- which(lab == levs[k[2]])
  b <- b[match(x[a], x[b])]
  draws <- pm_draws(model)
  opt <- pm_bayes_trans_opt(model, trans, bias_adjust, sigma)
  Ma <- pm_bayes_lin(draws, KK[a, , drop = FALSE])
  Mb <- pm_bayes_lin(draws, KK[b, , drop = FALSE])
  D <- Ma - Mb
  simult <- band == "simultaneous"
  pairs <- cbind(data.frame(level1 = levs[k[1]], level2 = levs[k[2]], stringsAsFactors = FALSE),
                 stats::setNames(data.frame(x[a]), covariate), pm_bayes_compare(D, level, band = simult))
  ba <- pm_bayes_back(opt, model, Ma, level, KK[a, , drop = FALSE])
  if (!is.null(ba$tab)) {
    Hd <- ba$draws - pm_bayes_back(opt, model, Mb, level, KK[b, , drop = FALSE])$draws
    r <- pm_bayes_compare(Hd, level, band = simult)
    names(r) <- paste0("response.", sub("^estimate$", "", names(r)))
    names(r)[names(r) == "response."] <- "response"
    pairs <- cbind(pairs, r[setdiff(names(r), "response.pd")])
    pairs <- pm_ratio_cols(pairs, pm_bayes_ratio_kind(model, opt))
  }
  rownames(pairs) <- NULL
  settings <- pm_bayes_curve_settings(model, modelterm, covariate, level, ba, nrow(draws), contr = levs[k],
                                      covariates = pm_cov_fixed(pltdf, c(vars, covariate)),
                                      band = if (simult) "simultaneous (Besag et al. 1995)" else "pointwise",
                                      contr_scale = contr_scale)
  out <- pm_curve_result(pairs = pairs, settings = settings, legacy = list(plt = FALSE))
  attr(out, "plot_data") <- plot_data
  attr(out, "draws") <- D
  out <- do.call(pm_add_advice, c(list(out), pm_bayes_advice(model, nrow(draws))))
  pm_curve_add_plot(out, pargs, draw)
}

## pm_slopes() of a Bayesian fit: the slope of each level (rows of L: derivatives of the K rows) and their pairs,
## from the draws; with 'adj', simultaneous bands of the pairs
pm_bayes_slopes <- function(model, L, lab, levs, est_ok, covariate, modelterm, at, level, adj) {
  draws <- pm_draws(model)
  G <- pm_bayes_lin(draws, structure(L, dimnames = list(levs, colnames(L))), est_ok)
  slopes <- cbind(lab, pm_bayes_summary(G, level), pd = pm_bayes_pd(G), estimable = est_ok)
  rownames(slopes) <- NULL
  pairs <- NULL
  n <- ncol(G)
  band <- !identical(adj, "none")
  if (n > 1) {
    pp <- pm_pair_index(n)
    D <- G[, pp$j, drop = FALSE] - G[, pp$i, drop = FALSE]
    if (any(abs(D) > 1e-10 * max(1, abs(G)), na.rm = TRUE)) {
      pairs <- cbind(data.frame(level1 = levs[pp$j], level2 = levs[pp$i], stringsAsFactors = FALSE),
                     pm_bayes_compare(D, level, band = band))
    }
  }
  settings <- c(pm_bayes_settings(model, modelterm, level, if (band) "simultaneous (Besag et al. 1995)" else "none",
                                  NULL, NULL, NULL, nrow(draws)),
                list(covariate = covariate, at = at, scale = "link",
                     response = pm_response_label_info(model, NULL, FALSE, FALSE, from_formula = TRUE)))
  out <- structure(list(slopes = slopes, pairs = pairs, settings = settings), class = c("pm_bayesslopes", "pm_slopes"),
                   covariate = covariate, at = at, adjust = adj, draws = G)
  do.call(pm_add_advice, c(list(out), pm_bayes_advice(model, nrow(draws))))
}

#' @exportS3Method print pm_bayesslopes
print.pm_bayesslopes <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  s <- x$settings
  cat("Posterior summaries of the slope", if (!is.null(s$modelterm)) "s", " of '", s$covariate, "'",
      if (!is.null(s$modelterm)) paste0(" by '", s$modelterm, "'"), " (", s$model_class, " model, ",
      s$draws, " draws; at ", s$covariate, " = ", format(signif(s$at, 4)), ")\n",
      "Estimate: posterior median; limits: ", (1 - s$level) * 100, "% equal-tailed credible interval",
      if (s$adjust != "none") "; adj.conf: simultaneous band", "\n\n", sep = "")
  num <- function(d) { d[] <- lapply(d, function(z) if (is.numeric(z)) signif(z, digits) else z); d }
  print(num(x$slopes[setdiff(names(x$slopes), "estimable")]), row.names = FALSE)
  if (!is.null(x$pairs)) {
    cat("\nDifferences between slopes (pd: probability of direction):\n")
    print(num(x$pairs), row.names = FALSE)
  }
  pm_print_advice(x)
  invisible(x)
}
