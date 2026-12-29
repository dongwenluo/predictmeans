## Refits and simulations of semireg() fits: simulate(), bootmodels(), permmodels() and CookD().
## The mixed model inside a fit (fit$semer) has the smooths as random terms (1 | s_x) whose design is the smooth's, not
## that of a grouping factor: a refit from its formula and data loses the smooths without a word (2026-12-29:
## bootmodels(fit$semer) and CookD(fit$semer) did, the residual SD 0.73 in place of 0.39). Refits go through
## pm_sr_refit() (R/semireg-anova.R) only, which keeps the smooths' designs; pm_semer_refit_stop() stops the rest.

## The mixed model of a semireg() fit for functions that refit it: it carries the fit, which pm_semer_fit() gives back.
## Any other model as it is.
pm_semer_for_refits <- function(model) {
  if (!inherits(model, "semireg")) return(model)
  if (is.null(model$refit)) {
    stop("This semireg() fit was made by an earlier version and cannot be refitted: fit it again.", call. = FALSE)
  }
  semer <- model$semer
  attr(semer, "pm_semireg_fit") <- model
  semer
}
pm_semer_fit <- function(model) attr(model, "pm_semireg_fit")

pm_semer_refit_stop <- function(model, fun) {
  if (inherits(model, "glmmTMB") && length(pm_tmb_smooths(model))) return(invisible(NULL))        # (R/foreign.R)
  if (is.null(pm_semer_fit(model)) && length(pm_smooth_blocks(model))) {
    stop("This model is the mixed model inside a semireg() fit (fit$semer): ", fun, " refits the model, and from its ",
         "formula the smooths (", paste(pm_smooth_blocks(model), collapse = ", "), ") would be lost. ",
         if (fun == "permlmer()") "Use anova(fit) or permmodels(fit)" else "Give it the semireg() fit itself", ".",
         call. = FALSE)
  }
  invisible(NULL)
}

#' Simulate Responses from a \code{semireg} Fit
#'
#' @description
#' New data sets from a fitted \code{\link{semireg}} or \code{\link{semireg_tmb}} model, for checks of a fit
#' (posterior predictive checks, simulated residuals) and simulation studies.
#' @param object A \code{semireg} or \code{semireg_tmb} fit.
#' @param nsim Number of simulated responses.
#' @param seed A seed for the random numbers, or \code{NULL} (the present state). The state is restored afterwards.
#' @param smooths \code{"estimated"} (default): the curves are the fitted ones in every data set, and the design's
#'   random effects (blocks, plots, random curves \code{(s(x) | g)}) and the observations are drawn anew.
#'   \code{"new"}: the smooths' random coefficients are drawn anew too: another curve in each data set, with the same
#'   smoothness.
#' @param ... Not used.
#' @return A data frame with a column for each simulated response (\code{sim_1}, ...), a row for each observation used
#'   in the fit; for a binomial response given as \code{cbind()}, each column is such a matrix. The response is as in
#'   the model formula (\code{log(y)} on the log scale).
#' @note Use this method, not \code{simulate(object$semer)}: for a non-gaussian \code{semireg} fit \pkg{lme4} would
#'   rebuild the design of the smooths from their labels and draw from another model.
#' @seealso \code{\link{semireg}}, \code{\link{bootmodels}}
#' @examples
#' d <- data.frame(x = rep(1:12, 8), g = gl(8, 12))
#' set.seed(1)
#' d$y <- sin(d$x/2) + rnorm(8, 0, 0.4)[d$g] + rnorm(96, 0, 0.3)
#' fit <- semireg(y ~ s(x, k = 6) + (1 | g), data = d)
#' ys <- simulate(fit, nsim = 20, seed = 2)
#' # the standard deviation of the data beside that of simulated data
#' c(data = sd(d$y), simulated = range(sapply(ys, sd)))
#' @exportS3Method stats::simulate
simulate.semireg <- function(object, nsim = 1, seed = NULL, smooths = c("estimated", "new"), ...) {
  pm_check_dots(...)
  smooths <- match.arg(smooths)
  pm_check_count(nsim, "nsim")                             # (R/checks.R)
  semer <- object$semer
  # (the curves of the smooths; random curves (s(x) | g) belong to the design's random effects)
  hold <- if (smooths == "estimated") names(object$smooths$maps)
  draw <- function() if (inherits(semer, "glmmTMB")) pm_sr_simulate_tmb(semer, nsim, hold) else
    pm_mer_simulate(semer, nsim, hold)
  if (is.null(seed)) draw() else pm_with_seed(seed, draw())
}

## glmmTMB: its own simulation code, the terms 'hold' held at their estimates (simCode 1, "fix")
pm_sr_simulate_tmb <- function(semer, nsim, hold) {
  e <- semer$obj$env
  old <- e$data
  rtmb <- if (!is.null(e$rtmb_data_env)) e$rtmb_data_env$d
  on.exit({
    e$data <- old
    if (!is.null(rtmb)) e$rtmb_data_env$d <- rtmb
  })
  for (j in which(names(semer$modelInfo$reTrms$cond$cnms) %in% hold)) e$data$terms[[j]]$simCode <- 1
  if (!is.null(rtmb)) e$rtmb_data_env$d <- e$data
  pm_simulate(semer, nsim)
}

## Responses simulated from a fitted model, as simulate() of its class (a list of responses), for every function that
## simulates from a fit. Two cases lme4 (2.1) gets wrong go to pm_mer_simulate(): prior weights of an lmer fit, which it
## ignores (every row drawn with variance sigma^2, not sigma^2/w), and the smooths of a semireg() fit, whose design it
## rebuilds from the placeholder factor. glmmTMB gives every binomial response as successes and failures, which a refit
## with the trials as weights would count twice: a proportion (or 0/1) stays one.
pm_simulate <- function(model, nsim = 1) {
  if (inherits(model, "merMod") &&
      (length(pm_smooth_blocks(model)) || (lme4::isLMM(model) && any(model@resp$weights != 1)))) {
    return(pm_mer_simulate(model, nsim))
  }
  out <- stats::simulate(model, nsim = nsim)
  if (!inherits(model, "glmmTMB")) return(out)
  y <- stats::model.response(model$frame)
  if (is.matrix(y)) return(out)
  out[] <- lapply(out, function(s) {
    if (!is.matrix(s)) return(s)
    n <- rowSums(s)
    p <- ifelse(n > 0, s[, 1]/n, 0)
    if (is.factor(y)) factor(levels(y)[1 + p], levels = levels(y)) else p
  })
  out
}

## lme4 fits: the random effects drawn from the fit's own Z and Lambda (terms 'hold' kept at their estimates), then the
## observations
pm_mer_simulate <- function(m, nsim, hold = character(0)) {
  L <- lme4::getME(m, "Z") %*% lme4::getME(m, "Lambda")
  held <- unlist(lapply(pm_re_terms(m), function(tm) if (tm$group %in% hold) tm$cols))
  s <- stats::sigma(m)
  u <- matrix(stats::rnorm(ncol(L)*nsim), ncol(L))*(if (lme4::isLMM(m)) s else 1)
  u[held, ] <- lme4::getME(m, "u")[held]
  eta <- as.vector(lme4::getME(m, "X") %*% lme4::fixef(m)) + m@resp$offset + as.matrix(L %*% u)
  fam <- stats::family(m)
  w <- m@resp$weights
  y <- stats::model.response(m@frame)
  if (inherits(m, "glmerMod")) w <- stats::weights(m, type = "prior")
  out <- lapply(seq_len(nsim), function(i) {
    ys <- pm_draw_y(fam$linkinv(eta[, i]), w, fam, s)
    # (a binomial response as the fit has it: successes and failures, a factor or logical, or a proportion)
    if (fam$family != "binomial" || !(is.matrix(y) || is.factor(y))) return(ys)
    if (is.factor(y)) return(factor(levels(y)[1 + ys], levels = levels(y)))
    structure(cbind(ys*w, (1 - ys)*w), dimnames = list(NULL, colnames(y)))
  })
  names(out) <- paste0("sim_", seq_len(nsim))
  structure(out, class = "data.frame", row.names = rownames(m@frame))
}

## Observations drawn at the means 'mu' (prior weights 'w', residual SD or root of the dispersion 's'); binomial ones as
## proportions of the 'w' trials
pm_draw_y <- function(mu, w, fam, s) {
  n <- length(mu)
  if (grepl("^Negative Binomial", fam$family)) {
    return(stats::rnbinom(n, mu = mu, size = environment(fam$variance)$.Theta))
  }
  switch(fam$family,
         gaussian = mu + s*stats::rnorm(n)/sqrt(w),
         binomial = stats::rbinom(n, size = w, prob = mu)/pmax(w, 1),
         poisson = stats::rpois(n, mu),
         Gamma = stats::rgamma(n, shape = w/s^2, scale = mu*s^2/w),
         stop("There is no simulation for ", fam$family, " fits of lme4; fit the model with semireg_tmb().",
              call. = FALSE))
}

## (simulate(fit$semer) of a gaussian fit: with the smooths' own design)
#' @exportS3Method stats::simulate
simulate.semerMod <- function(object, nsim = 1, seed = NULL, ...) {
  draw <- function() pm_mer_simulate(object, nsim)
  if (is.null(seed)) draw() else pm_with_seed(seed, draw())
}
