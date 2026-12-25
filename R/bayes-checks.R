## Bayesian fits: variance components, R2 and checks of the draws (varcomp(), R2_model(), pm_check(),
## residplot()).

## Draws of the variance components, named as varcomp() names them, with the residual variance of a normal response
pm_bayes_vc_draws <- function(model) {
  re <- pm_bayes_re(model)
  V <- if (!is.null(re)) structure(re$draws, dimnames = list(NULL, re$tab$name))
  v <- pm_bayes_var(model)
  if (!is.null(v$sigma2) && identical(model$family$family, "gaussian")) V <- cbind(V, residual = v$sigma2)
  V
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
  fam <- model$family
  if (inherits(model$fit, "MCMCglmm") && fam$family != "gaussian") {
    stop("R2_model() of an MCMCglmm fit is available for gaussian models (the latent-scale R2 of the others would ",
         "need the additive 'units' variance as well).", call. = FALSE)
  }
  var_obs <- if (identical(fam$family, "gaussian")) v$sigma2 else if (identical(fam$family, "binomial") &&
                                                                       !is.null(pm_r2_latent_var(fam$link))) {
    rep(pm_r2_latent_var(fam$link), nrow(model$draws))
  } else {
    stop("R2_model() of a Bayesian fit is available for gaussian and binomial models.", call. = FALSE)
  }
  X <- pm_fb_quiet_contrasts(pm_basis(model, model$data))          # (the rows of the fit, raw variables)
  X <- X[stats::complete.cases(X), , drop = FALSE]
  eta <- model$draws[, colnames(X), drop = FALSE] %*% t(X)          # S x n: the fixed part for each draw
  var_fixed <- apply(eta, 1, stats::var)
  # random slopes as Johnson (2014): the mean over the data rows of z' Sigma z (as R2_model() of lmer)
  zv <- pm_bayes_zvar(model, X)
  var_random <- if (is.null(zv)) 0 else rowMeans(zv)
  tot <- var_fixed + var_random + var_obs
  R <- cbind(Marginal = var_fixed / tot, Conditional = (var_fixed + var_random) / tot)
  tab <- cbind(data.frame(R2 = colnames(R)), pm_bayes_summary(R, 1 - conf_level))
  out <- structure(tab, class = c("pm_bayes_r2", "data.frame"), draws = R, method = "nakagawa", conf_level = conf_level)
  do.call(pm_add_advice, c(list(out), pm_bayes_advice(model, nrow(R))))
}

pm_bayes_r2_title <- function(x) {
  paste0("Nakagawa R2 of each posterior draw (", nrow(attr(x, "draws")), " draws): median, posterior SD and ",
         attr(x, "conf_level") * 100, "% equal-tailed interval")
}

#' @exportS3Method print pm_bayes_r2
print.pm_bayes_r2 <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  cat(pm_bayes_r2_title(x), "\n", sep = "")
  y <- as.data.frame(unclass(x))
  y[-1] <- lapply(y[-1], function(z) signif(z, digits))
  print(y, row.names = FALSE)
  pm_print_advice(x)
  invisible(x)
}

## The draws of the coefficients by chain (iterations x chains x coefficients, named as the design columns), and the
## sampler's divergent transitions
pm_bayes_chains <- function(model) {
  a <- if (inherits(model$fit, "MCMCglmm")) {
    S0 <- as.matrix(model$fit$Sol)[, model$vars, drop = FALSE]
    array(S0, c(nrow(S0), 1, ncol(S0)), dimnames = list(NULL, NULL, model$vars))
  } else if (inherits(model$fit, "brmsfit")) as.array(model$fit, variable = model$vars) else
    as.array(model$fit, pars = model$vars)
  a <- a[, , model$vars, drop = FALSE]
  dimnames(a)[[3]] <- colnames(model$draws)
  sf <- if (inherits(model$fit, "brmsfit")) model$fit$fit else model$fit$stanfit
  div <- if (inherits(model$fit, "MCMCglmm")) NA_integer_ else
    tryCatch(sum(rstan::get_divergent_iterations(sf)), error = function(e) NA_integer_)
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
      note = if (s$rhat[i] > pm_advice_limits$bayes_rhat) "Rhat above 1.01: the chains have not mixed; run longer chains." else "",
      look = s$rhat[i] > pm_advice_limits$bayes_rhat)
  eb <- min(s$ess_bulk)
  et <- min(s$ess_tail)
  add("Fit", "Effective sample size", paste0("smallest bulk ", round(eb), ", tail ", round(et), " of ", S, " draws"),
      note = if (min(eb, et) < pm_advice_limits$bayes_ess) "Below 400: medians and limits have a large Monte Carlo error; draw more." else "",
      look = min(eb, et) < pm_advice_limits$bayes_ess)
  if (!is.na(ch$divergent)) {
    add("Fit", "Divergent transitions", paste0(ch$divergent, " of ", S),
        note = if (ch$divergent > 0) "The sampler did not explore the whole posterior: raise adapt_delta or reparametrise." else "",
        look = ch$divergent > 0)
  }
  add("Fit", "Model checks", if (inherits(model$fit, "MCMCglmm")) "posterior predictive checks: simulate() of the fit" else
    "posterior predictive checks: pp_check() of brms or rstanarm", info = TRUE)
  res <- pm_check_finish(out, model$fit, stats::nobs(model))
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
    ggplot2::guides(colour = "none") + pm_group_scales(pm_style_defaults, nlevels(factor(d$chain)))[[1]] +
    ggplot2::labs(x = "Iteration (after warm-up)", y = NULL, title = "Trace of the coefficients",
                  caption = "One colour per chain: well-mixed chains overlap with no trend") +
    pm_theme()
  p2 <- ggplot2::ggplot(d, ggplot2::aes(x = .data$value, colour = .data$chain)) +
    ggplot2::geom_density(linewidth = 0.5) +
    ggplot2::facet_wrap(~ parameter, scales = "free") +
    ggplot2::guides(colour = "none") + pm_group_scales(pm_style_defaults, nlevels(factor(d$chain)))[[1]] +
    ggplot2::labs(x = NULL, y = "Density", title = "Posterior density of the coefficients by chain",
                  caption = "Chains that agree give the same curve") +
    pm_theme()
  plots <- list(p1, p2)
  if (plot) pm_print_grid(plots)
  invisible(structure(plots, class = c("pm_residplot", "list")))
}
