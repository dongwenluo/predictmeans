## Removed in 2.0: R2_model(model) gives the same values (as numbers; R2_glmm()
## gave them as rounded percentages).
#' @export
R2_glmm <- function(...) pm_defunct_fun("R2_glmm")

## The pieces of a mixed model for pm_r2_piepho(), by class: X, beta, covB
## (conditional-model fixed effects), Z, the random terms (pm_re_terms()),
## Lambda (relative covariance factor), prior_weight (working weights of the
## residual variance s^2/w) and, where the class knows it better, resid_var.
pm_r2_mixed_parts <- function(model) UseMethod("pm_r2_mixed_parts")
#' @exportS3Method NULL
pm_r2_mixed_parts.default <- function(model) {
  stop("pm_r2_piepho() is for lmer, glmer and glmmTMB models.", call. = FALSE)
}
## The weight of the residual variance on the link scale: 1/latent variance
## for 0/1 binomial data (logit, probit, cloglog), else 'other'.
## (a link without a fixed latent variance, e.g. cauchit, also takes 'other':
## before 2026-11-30 it gave no weight, so a residual variance of 0 and R2 100%)
pm_r2_binary_weight <- function(family_n, link_n, yobs, other) {
  lv <- if (family_n == "binomial" && all(yobs %in% c(0, 1))) pm_r2_latent_var(link_n)
  if (!is.null(lv)) 1/lv else other()
}
#' @exportS3Method NULL
pm_r2_mixed_parts.merMod <- function(model) {
  gaussian <- inherits(model, "lmerMod")
  prior_weight <- if (gaussian) model@resp$weights
  # (glmer: the working variance, or that of the latent distribution for 0/1 data)
  resid_var <- if (!gaussian) {
    fam <- model@resp$family
    1 / pm_r2_binary_weight(fam$family, fam$link, unique(model@resp$y), function() 1 / pm_glmer_resvar(model))
  }
  list(X = as.matrix(getME(model, "X")), beta = getME(model, "beta"), covB = pm_vcov(model), Z = getME(model, "Z"),
       re = pm_re_terms(model), Lambda = getME(model, "Lambda"), s = pm_mer_scale(model), prior_weight = prior_weight,
       resid_var = resid_var)
}
#' @exportS3Method NULL
pm_r2_mixed_parts.glmmTMB <- function(model) {
  X <- as.matrix(getME(model, "X"))
  # conditional-model fixed effects (getME(, "beta") also holds the dispersion
  # and zero-inflation parameters); columns glmmTMB dropped as aliased are not in X
  beta <- fixef(model)$cond[colnames(X)]
  covB <- pm_vcov(model)[colnames(X), colnames(X), drop = FALSE]
  family_n <- model$modelInfo$family$family
  link_n <- model$modelInfo$family$link
  dat <- model$obj$env$data
  Z <- getME(model, "Z")
  re <- pm_re_terms(model)
  # (0/1 data with a link that has a fixed latent variance; any other link: the working variance)
  binary <- family_n == "binomial" && all(dat$yobs %in% c(0, 1)) && all(dat$size == 1)
  lv <- if (binary) pm_r2_latent_var(link_n)
  # other families: the variance of the working response (pm_tmb_moments(), each checked against simulate(); any zero
  # inflation left out), never sigma()^2, which is no variance for most families
  resid_var <- if (!is.null(lv)) lv else pm_tmb_moments(model)$resvar
  if (is.null(resid_var) && family_n == "gaussian") resid_var <- stats::sigma(model)^2       # (dispformula = ~0)
  if (!length(resid_var) %in% c(1, nrow(X)) || !all(is.finite(resid_var))) {
    stop("R2_model() does not handle the glmmTMB family '", family_n, "' of this fit: it has no residual variance on ",
         "the scale of the linear predictor.", call. = FALSE)
  }
  list(X = X, beta = beta, covB = covB, Z = Z, re = re, Lambda = pm_tmb_lambda(model, re, s = 1), s = 1,
       prior_weight = NULL, resid_var = resid_var)
}

## Piepho's R2 in percent: Total, Fixed, Random and each random component.
pm_r2_piepho <- function(model, over_disp=FALSE){
  pp <- pm_r2_mixed_parts(model)
  X <- pp$X
  beta <- pp$beta
  covB <- pp$covB
  Z <- pp$Z
  re <- pp$re
  Lambda <- pp$Lambda
  prior_weight <- pp$prior_weight
  n <- nrow(X)
  s <- if (is.null(pp$s)) sigma(model) else pp$s

  # The variance of the data is V = Z G Z' + diag(s^2/w), with G = s^2 Lambda Lambda',
  # and P = I - J/n centres it. Every quantity below is a trace of the form
  # tr(A P) = tr(A) - 1'A1/n, computed from Z Lambda (sparse, n x q) without
  # forming any n x n matrix.
  ZL <- Z %*% Lambda
  trP_ZGZ <- function(cols) {
    if (length(cols) == 0) return(0)
    B <- ZL[, cols, drop = FALSE]
    s^2 * (sum(B^2) - sum(Matrix::colSums(B)^2)/n)
  }
  resid_var <- if (is.null(pp$resid_var)) s^2/prior_weight else pp$resid_var
  sum_resid <- if (length(resid_var) == 1) n*resid_var else sum(resid_var)
  all_cols <- seq_len(ncol(ZL))

  theta_V <- (trP_ZGZ(all_cols) + sum_resid*(1 - 1/n))/(n-1)
  XtPX <- as.matrix(crossprod(X) - tcrossprod(colSums(X))/n)
  theta_Xbeta <- (as.numeric(crossprod(beta, XtPX %*% beta)) - sum(XtPX*as.matrix(covB)))/(n-1)

  if (over_disp) {
    # Leave out an observation-level random effect (one level per observation)
    obs <- which(vapply(re, function(tm) length(tm$comps) == 1 && tm$nl == n, logical(1)))
    if (length(obs) == 0 || length(obs) == length(re)) {
      stop("'over_disp = TRUE' needs an observation-level random effect (one level per observation) in the model.")
    }
    theta_Zu <- trP_ZGZ(setdiff(all_cols, unlist(lapply(re[obs], `[[`, "cols"))))/(n-1)
  }else theta_Zu <- trP_ZGZ(all_cols)/(n-1)

  Omega_full <- theta_Xbeta+theta_V
  Omega_beta <- theta_Xbeta/Omega_full
  Omega_u <- theta_Zu/Omega_full
  Omega_beta_u <- Omega_beta+Omega_u

  Omega_beta_percent=Omega_beta*100
  Omega_u_percent=Omega_u*100
  Omega_beta_u_percent=Omega_beta_u*100

  if (!over_disp) {
    # Each random-effect component alone: sigma_k^2 tr(Z_k' P Z_k), with Z_k
    # every nc-th column of its term. Covariances between the components of
    # a term (e.g. intercept and slope) are only in the total.
    trP_cols <- function(cols) {
      B <- Z[, cols, drop = FALSE]
      sum(B^2) - sum(Matrix::colSums(B)^2)/n
    }
    Omega_u_list <- numeric(0)
    for (tm in re) {
      nc <- length(tm$comps)
      # (a smooth of glmmTMB's own: one variance, its coefficients are no terms)
      if (tm$group %in% pm_tmb_smooths(model)) {
        tm$comps <- "(Intercept)"
        nc <- 1
      }
      for (k in seq_len(nc)) {
        nm <- sub("\\.\\(Intercept\\)$", "", paste(tm$group, tm$comps[k], sep = "."))
        cols <- tm$cols[seq(k, length(tm$cols), by = nc)]
        Omega_u_list <- c(Omega_u_list, stats::setNames((tm$vcov[k, k]*trP_cols(cols)/(n-1))/Omega_full, nm))
      }
    }
  }else Omega_u_list <- NULL

  c(Total=Omega_beta_u_percent, Fixed=Omega_beta_percent, Random=Omega_u_percent,  unlist(Omega_u_list)*100)
}

#' R-squared of a Model as Numbers
#'
#' @description
#' The R-squared of a model as a numeric result, for every model class of \code{\link{predictmeans}}.
#' \code{method = "piepho"} (the default) gives the same values as
#' \code{R2_glmm()} of predictmeans 1.x (removed in 2.0; Piepho, 2023), as proportions: total, fixed, random and
#' each random-effect component.
#' \code{method = "nakagawa"} gives the marginal (fixed effects) and conditional (fixed and random effects) R-squared of
#' Nakagawa and Schielzeth (2013), with random slopes as Johnson (2014): the variance of each random-effect term is the
#' mean of \eqn{z_i' \Sigma z_i} over the observations.
#' @details
#' Piepho's R-squared is one definition for every class: the variance of the fixed part of the model (less the bias from
#' estimating the coefficients) and of the random effects, as shares of the average variance of the data. For models
#' without random effects (\code{lm}, \code{aov}, \code{glm}, \code{gls}, \code{mmrm}) \code{Total} equals \code{Fixed} and
#' \code{Random} is 0; for \code{lm} and \code{aov} it is the usual adjusted R-squared. \code{glm} models are
#' measured on the link scale (working variances; the latent distribution for a binary response); \code{gls},
#' \code{mmrm} and
#' \code{lme} models with any correlation and variance structure; \code{aov} models with \code{Error()} from the
#' stratum variance components of \code{\link{varcomp}}. In \code{gam} models the smooths are part of the fixed share,
#' except random-effect smooths (\code{bs = "re"}).
#' \code{glmmTMB} fits: of the conditional model (zero inflation is left out, and a truncated count family is taken as
#' the count it truncates); the residual variance is that of the family on the scale of the linear predictor.
#'
#' \code{dwreml} models (ASReml-R syntax): any random and residual structure, by both methods. The components are the
#' random terms as written (\code{rr(Site, 1):Geno} and \code{diag(Site):Geno} apart), with the intercept and slopes of
#' \code{str()} each on its own. A random term of \code{units}, the nugget beside correlated residuals, has one effect
#' per plot: it is plot error and counts as residual (a note says so). As in \code{gls} and \code{lme} fits, a trend
#' modelled in the residual (AR(1) x AR(1)) is not explained variation; the same trend written as a random term is in
#' \code{Random}, in what can be the same model with the same likelihood. So compare R-squared values only between
#' fits that write such a trend in the same way (a note says so).
#'
#' For \code{"nakagawa"} the observation-level variance is the residual variance for gaussian models (with another link
#' or a dispersion model its mean over the rows, on the scale of the linear predictor) and the variance
#' of the latent distribution for binomial models: \eqn{\pi^2/3} (logit), 1 (probit) or \eqn{\pi^2/6} (cloglog). Other
#' families have several competing approximations; use \code{method = "piepho"} for them.
#'
#' Bayesian fits (\code{brmsfit}, \code{stanreg}; see \code{\link{pm_draws}}): \code{"nakagawa"} for each posterior
#' draw, summarised by its median, posterior SD and equal-tailed interval (class \code{"pm_bayes_r2"}, the draws in
#' \code{attr(, "draws")}). Gaussian and binomial models, random intercepts and slopes (Johnson 2014);
#' \code{method = "piepho"} is not available for them. Each draw's R2 equals \code{performance::r2_nakagawa()} of a
#' glmmTMB fit held at the draw's parameters (tests). For a binomial response given as \code{cbind()} (several trials
#' per row) predictmeans uses the latent-scale variance \eqn{\pi^2/3} of Nakagawa and Schielzeth (2013), as for a 0/1
#' response; performance uses another observation-level variance there, so the two differ for such models.
#' @usage
#' R2_model(model, method = c("piepho", "nakagawa"), over_disp = FALSE)
#' @param model A model of any class \code{\link{predictmeans}} handles: \code{lm}, \code{aov} (also with
#' \code{Error()}), \code{glm}, \code{gls}, \code{lme}, \code{lmer}, \code{glmer}, \code{glmmTMB}, \code{gam},
#' \code{mmrm}, \code{\link{semireg}} or \code{dwreml} fit.
#' @param method \code{"piepho"} (every class) or \code{"nakagawa"} (\code{lmer}, \code{glmer}, \code{glmmTMB},
#'   \code{lme} and \code{dwreml}; with a variance or correlation structure in \code{lme} and \code{dwreml} the
#'   observation-level variance is the mean residual variance).
#' @param over_disp For \code{"piepho"} with \code{lmer}, \code{glmer} and \code{glmmTMB} models: \code{TRUE}
#'   leaves an observation-level random effect (one level per observation, modelling overdispersion) out of the
#'   random share; the model must have one. Default \code{FALSE}.
#' @return
#' A named numeric vector of proportions (class \code{"pm_r2"}, printed as percentages). For \code{"nakagawa"},
#' \code{Marginal} and \code{Conditional}, with attribute \code{"variances"}: the fixed-effect, random-effect and
#' observation-level variances. The Nakagawa values agree with \code{performance::r2_nakagawa()}
#' (\href{https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-r2-model.R}{\code{tests/testthat/test-r2-model.R}}).
#' Notes on the choice of method are kept in \code{attr(, "advice")}
#' (\code{\link{advice}}).
#' @references
#' Piepho, H.-P. (2023), An adjusted coefficient of determination (R2) for generalized linear mixed models in one go,
#' \emph{Biometrical Journal}, 65(7), 2200290.
#'
#' Nakagawa, S. and Schielzeth, H. (2013), A general and simple method for obtaining R2 from generalized linear
#' mixed-effects models, \emph{Methods in Ecology and Evolution}, 4, 133-142.
#'
#' Johnson, P. C. D. (2014), Extension of Nakagawa & Schielzeth's R2GLMM to random slopes models, \emph{Methods in
#' Ecology and Evolution}, 5, 944-946.
#' @seealso \code{\link{varcomp}}, \code{\link{advice}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#'   library(predictmeans)
#'   fm <- lmer(Reaction ~ Days + (Days | Subject), data = sleepstudy)
#'   R2_model(fm)
#'   R2_model(fm, "nakagawa")
#'   R2_model(lm(Reaction ~ Days, data = sleepstudy))   # the adjusted R-squared
#'   R2_model(glm(breaks ~ wool*tension, family = poisson, data = warpbreaks))
#' @name R2_model
NULL

#' @export
R2_model <- function(model, method = c("piepho", "nakagawa"), over_disp = FALSE) {
  model <- pm_unsupported_stop(model, fun = "R2_model")    # scam, gss, SpATS, fields, rms (R/foreign.R)
  if (inherits(model, pm_bayes_classes)) {                 # (Bayesian fits: Nakagawa per draw, R/bayes-checks.R)
    if (!missing(method) && !identical(match.arg(method), "nakagawa")) {
      stop("A Bayesian fit has R2_model(method = \"nakagawa\"), computed for each posterior draw.", call. = FALSE)
    }
    pm_bayes_cat_refuse(model, "R2_model()")
    return(pm_bayes_r2(pm_bayes_wrap(model)))
  }
  method <- match.arg(method)
  r2 <- pm_r2_model(model, method, over_disp)
  notes <- attr(r2, "notes")
  attr(r2, "notes") <- NULL
  pm_add_advice(r2, pm_r2_advice(model, method, notes))
}

## R2_model() without the advice.
pm_r2_model <- function(model, method, over_disp) {
  model <- pm_fit(model)
  if (!inherits(model, c("lmerMod", "glmerMod", "glmmTMB"))) {
    if (over_disp && method == "piepho") {
      stop("'over_disp = TRUE' is for lmer, glmer and glmmTMB models.", call. = FALSE)
    }
    if (method == "nakagawa" && inherits(model, "lme")) return(pm_r2_nakagawa_lme(model))
    if (method == "nakagawa" && !inherits(model, "dwreml")) {
      stop("method = \"nakagawa\" is for lmer, glmer, glmmTMB, lme and dwreml models; use method = \"piepho\".",
           call. = FALSE)
    }
    p <- pm_r2_parts(model)
    r2 <- if (method == "piepho") structure(pm_r2_shares(p), class = "pm_r2", method = "piepho") else
      pm_r2_nakagawa(stats::var(drop(p$X %*% p$beta)), p$mean_random, p$mean_resid)
    attr(r2, "notes") <- p$notes
    return(r2)
  }
  if (method == "piepho") {
    return(structure(pm_r2_piepho(model, over_disp)/100, class = "pm_r2", method = "piepho"))
  }
  # Nakagawa & Schielzeth (2013), random slopes as Johnson (2014)
  X <- as.matrix(lme4::getME(model, "X"))
  beta <- if (inherits(model, "glmmTMB")) glmmTMB::fixef(model)$cond[colnames(X)] else lme4::fixef(model)[colnames(X)]
  var_fixed <- stats::var(drop(X %*% beta))
  Z <- lme4::getME(model, "Z")
  # sparse: z_i' G z_i for each row, G = I (x) vcov block diagonal
  var_random <- sum(vapply(pm_re_terms(model), function(tm) {
    Zt <- Z[, tm$cols, drop = FALSE]
    G <- Matrix::kronecker(Matrix::Diagonal(tm$nl), tm$vcov)
    mean(Matrix::rowSums((Zt %*% G) * Zt))
  }, numeric(1)))
  fam <- if (inherits(model, "lmerMod")) list(family = "gaussian", link = "identity") else stats::family(model)
  one <- fam$link == "identity" && (!inherits(model, "glmmTMB") || pm_tmb_one_sigma(model))     # (sigma^2 in each row)
  var_obs <- if (identical(fam$family, "gaussian") && one) {
    stats::sigma(model)^2
  } else if (identical(fam$family, "gaussian")) {
    # (another link, a dispersion model: the mean variance of the rows on the scale of the linear predictor)
    mean(if (inherits(model, "merMod")) pm_glmer_resvar(model) else pm_tmb_moments(model)$resvar)
  } else if (identical(fam$family, "binomial") && !is.null(pm_r2_latent_var(fam$link))) {
    pm_r2_latent_var(fam$link)
  } else {
    stop("method = \"nakagawa\" is available for gaussian and binomial models; use method = \"piepho\".", call. = FALSE)
  }
  pm_r2_nakagawa(var_fixed, var_random, var_obs)
}

## The result from the three variances
pm_r2_nakagawa <- function(var_fixed, var_random, var_obs) {
  tot <- var_fixed + var_random + var_obs
  structure(c(Marginal = var_fixed/tot, Conditional = (var_fixed + var_random)/tot), class = "pm_r2",
            method = "nakagawa", variances = c(fixed = var_fixed, random = var_random, observation = var_obs))
}

## What the numbers of an R2_model() result are (print() and pm_publish())
pm_r2_title <- function(x) {
  if (identical(attr(x, "method"), "nakagawa")) return("R2 for mixed models (Nakagawa and Schielzeth)")
  if (length(x) == 3 && x[["Random"]] == 0) "Adjusted R2 (Piepho)" else "Adjusted R2 for mixed models (Piepho)"
}

#' @exportS3Method print pm_r2
print.pm_r2 <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  cat("# ", pm_r2_title(x), "\n", sep = "")
  print(stats::setNames(paste0(as.character(signif(100*unclass(x), digits)), "%"), names(x)), quote = FALSE)
  pm_print_advice(x)
  invisible(x)
}

## Nakagawa and Schielzeth's R2 for an lme fit (random slopes as Johnson,
## 2014): the variance of each random-effect level is the mean of z_i' G z_i
## over the observations; the observation-level variance is the mean of the
## residual variances (sigma^2 times the variance function, when there is one).
pm_r2_nakagawa_lme <- function(model) {
  dat <- pm_get_data(model)
  b <- nlme::fixef(model)
  X <- stats::model.matrix(stats::formula(model), dat)[, names(b), drop = FALSE]
  var_fixed <- stats::var(drop(X %*% b))
  Srel <- pm_nlme_sigma(model)
  s2 <- model$sigma^2
  Zs <- attr(Srel, "Zs")
  D <- nlme::pdMatrix(model$modelStruct$reStruct)
  var_random <- sum(vapply(names(Zs), function(lv) {
    Z <- Zs[[lv]]$Z
    G <- Matrix::kronecker(Zs[[lv]]$I, Matrix::Matrix(s2*as.matrix(D[[lv]])))
    mean(Matrix::rowSums((Z %*% G) * Z))
  }, numeric(1)))
  var_obs <- mean(s2*Matrix::diag(Srel(stats::coef(model$modelStruct)))) - var_random
  pm_r2_nakagawa(var_fixed, var_random, var_obs)
}
