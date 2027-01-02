## The working (linearised) model of a GLM or GLMM, for permutation tests on
## the link scale (dev/permutation-plan.md, section 4.1).
##
## At the fit, with eta the linear predictor without the offset and mu the
## fitted (conditional) mean:
##   working response  z = eta + (y - mu) / (dmu/deta)
##   working variance  Var(z_i | b) = phi V(mu_i) / (a_i (dmu/deta)^2)
## (a: prior weights, number of trials for binomial; V and phi: the family's
## variance function and dispersion), so that Var(z) = A A' + diag(resvar)
## with A = Z L (L L' = G, the random-effect covariance on the absolute
## scale). This is the V of R2_glmm(). Family variances, checked against
## simulate() (tests/testthat/test-working.R):
##   poisson mu; binomial mu(1 - mu) (y a proportion, a = trials);
##   Gamma mu^2 sigma^2; gaussian sigma^2; nbinom2 mu(1 + mu/theta);
##   nbinom1 mu(1 + phi); beta mu(1 - mu)/(1 + phi)
##   (theta, phi and sigma as sigma() of the glmmTMB fit).
##
## pm_working(model) returns a list:
##   z, resvar   working response and variances (length n)
##   xb          X beta-hat (no offset, no random effects)
##   X, A        fixed-effect design (non-aliased columns) and Z L (n x q)
##   eta, mu, y  linear predictor without offset, mean, response (proportion
##               for binomial); size: trials (binomial) or 1
##   family, link, binary (TRUE for 0/1 responses with one trial each)
pm_working <- function(model) {
  if (inherits(model, "glmmTMB")) return(pm_working_tmb(model))
  if (inherits(model, "glmerMod")) return(pm_working_glmer(model))
  if (inherits(model, "glm")) return(pm_working_glm(model))
  stop("pm_working() handles glm, glmer and glmmTMB models.", call. = FALSE)
}

pm_working_out <- function(eta, mu, mu_eta, y, resvar, X, beta, A, size, family, link) {
  binary <- family == "binomial" && all(size == 1) && all(y %in% c(0, 1))
  list(z = as.vector(eta + (y - mu) / mu_eta), resvar = as.vector(resvar),
       xb = as.vector(X %*% beta), X = X, A = A, eta = as.vector(eta), mu = as.vector(mu),
       y = as.vector(y), size = size, family = family, link = link, binary = binary)
}

## model.matrix() of a gam with the contrasts of the fit: mgcv codes the factors of the fit's own rows by
## options("contrasts") of the moment, so after a fit under other options the columns are not those of its coefficients.
pm_gam_model_matrix <- function(model) {
  use <- getOption("contrasts")
  for (v in names(model$contrasts)) {
    ctr <- model$contrasts[[v]]
    x <- model$model[[v]]
    if (is.character(ctr) && is.null(attr(x, "contrasts"))) use[if (is.ordered(x)) 2 else 1] <- ctr
  }
  op <- options(contrasts = use)
  on.exit(options(op))
  stats::model.matrix(model)
}

pm_working_glm <- function(model) {
  fam <- stats::family(model)
  eta_full <- model$linear.predictors
  off <- stats::model.offset(stats::model.frame(model))
  eta <- if (is.null(off)) eta_full else eta_full - off
  mu <- model$fitted.values
  mu_eta <- fam$mu.eta(eta_full)
  a <- model$prior.weights
  # gam: its scale estimate (summary.gam() gives the same, with more work)
  phi <- if (inherits(model, "gam")) model$sig2 else summary(model)$dispersion
  b <- stats::coef(model)
  X <- if (inherits(model, "gam")) pm_gam_model_matrix(model) else stats::model.matrix(model)
  X <- X[, !is.na(b), drop = FALSE]
  resvar <- phi * fam$variance(mu) / (a * mu_eta^2)
  size <- if (fam$family == "binomial") a else rep(1, length(mu))
  pm_working_out(eta, mu, mu_eta, model$y, resvar, X, b[!is.na(b)], matrix(0, length(mu), 0),
                 size, fam$family, fam$link)
}

## The variance of the working response of each row of a glmer fit: sigma^2 V(mu) / (a (dmu/deta)^2), sigma 1 for
## families without a dispersion. Not from lme4's own working weights, which hold 1/sigma^2 from lme4 2.1 on, and not
## before it or with glmerControl(disp_method = "old/buggy").
pm_glmer_resvar <- function(model) {
  resp <- model@resp
  fam <- stats::family(model)
  stats::sigma(model)^2 * fam$variance(resp$mu) / (resp$weights * fam$mu.eta(resp$eta)^2)
}

pm_working_glmer <- function(model) {
  resp <- model@resp
  fam <- stats::family(model)
  eta_full <- resp$eta
  eta <- eta_full - resp$offset
  mu_eta <- fam$mu.eta(eta_full)
  resvar <- pm_glmer_resvar(model)
  A <- pm_mer_scale(model) * (lme4::getME(model, "Z") %*% lme4::getME(model, "Lambda"))
  size <- if (fam$family == "binomial") resp$weights else rep(1, length(eta))
  pm_working_out(eta, resp$mu, mu_eta, resp$y, resvar, as.matrix(lme4::getME(model, "X")), lme4::fixef(model),
                 A, size, fam$family, fam$link)
}

pm_working_tmb <- function(model) {
  info <- model$modelInfo
  if (!identical(deparse(info$allForm$ziformula), "~0") || !identical(deparse(info$allForm$dispformula), "~1")) {
    stop("Permutation tests on the working scale need a glmmTMB model without zero inflation and with the ",
         "default dispersion (dispformula = ~1).", call. = FALSE)
  }
  fam <- info$family
  fname <- fam$family
  ok <- c("poisson", "binomial", "nbinom1", "nbinom2", "Gamma", "gaussian", "beta")
  if (!fname %in% ok) {
    stop("Permutation tests on the working scale handle glmmTMB families ", paste(ok, collapse = ", "),
         "; not ", fname, ".", call. = FALSE)
  }
  m <- pm_tmb_moments(model)
  A <- if (ncol(m$Z)) m$Z %*% (pm_tmb_lambda(model) * m$s) else matrix(0, length(m$eta), 0)
  pm_working_out(m$eta, m$mu, m$mu_eta, m$y, m$resvar, m$X, m$beta, A, m$size, fname, fam$link)
}

## The conditional means of a glmmTMB fit and the variances of its working response, for any zero inflation (left out)
## and dispersion model: a truncated family as the one it is made from; NULL variances for a family not listed and for
## dispformula = ~0 (the residual variance is then a random term).
pm_tmb_moments <- function(model) {
  fam <- model$modelInfo$family
  fname <- sub("^truncated_", "", fam$family)
  dat <- model$obj$env$data
  X <- as.matrix(lme4::getME(model, "X"))
  beta <- glmmTMB::fixef(model)$cond[colnames(X)]
  Z <- lme4::getME(model, "Z")
  b <- lme4::getME(model, "b")[seq_len(ncol(Z))]
  eta <- as.vector(X %*% beta + Z %*% b)
  off <- if (length(dat$offset)) as.vector(dat$offset) else 0
  eta_full <- eta + off
  mu <- fam$linkinv(eta_full)
  mu_eta <- fam$mu.eta(eta_full)
  n <- length(eta)
  w <- if (length(dat$weights)) as.vector(dat$weights) else rep(1, n)
  trials <- fname %in% c("binomial", "betabinomial")
  size <- if (trials && length(dat$size)) as.vector(dat$size) else rep(1, n)
  y <- as.vector(dat$yobs)
  if (trials) y <- y / size
  s <- pm_tmb_disp(model, fname)
  no_res <- identical(deparse(model$modelInfo$allForm$dispformula), "~0")
  v <- switch(fname,
              poisson = mu, binomial = mu * (1 - mu), Gamma = mu^2 * s^2,
              gaussian = if (!no_res) rep_len(s^2, n),
              nbinom2 = mu * (1 + mu / s), nbinom1 = mu * (1 + s), beta = mu * (1 - mu) / (1 + s),
              betabinomial = mu * (1 - mu) * (1 + (size - 1) / (1 + s)),
              tweedie = s * mu^glmmTMB::family_params(model)[[1]],
              lognormal = , skewnormal = rep_len(s^2, n), genpois = mu * s,
              compois = fam$variance(mu, rep_len(s, n)), t = pm_tmb_var_t(s, model, n),
              nbinom12 = mu * (1 + s + mu / exp(pm_tmb_psi(model))))
  list(eta = eta, mu = mu, mu_eta = mu_eta, y = y, X = X, beta = beta, Z = Z, s = s, size = size, w = w,
       resvar = if (!is.null(v)) v / (w * size * mu_eta^2))
}

## TRUE when sigma() of a glmmTMB fit holds for every row: no dispersion model. With one, sigma() is NA, or one number
## that is the dispersion of no row (pm_tmb_disp() gives each row's).
pm_tmb_one_sigma <- function(model) deparse1(model$modelInfo$allForm$dispformula) %in% c("~1", "~0")

## sigma() of each row of a glmmTMB fit. sigma() itself is one number for any dispersion model with one coefficient,
## also with an offset, a covariate without intercept or random effects in it: only for dispformula = ~1 (and ~0).
pm_tmb_disp <- function(model, fname) {
  if (pm_tmb_one_sigma(model)) return(stats::sigma(model))
  dat <- model$obj$env$data
  b <- glmmTMB::fixef(model)$disp
  s <- as.vector(as.matrix(glmmTMB::getME(model, "Xdisp")) %*% b[!is.na(b)])     # (aliased columns are not in Xdisp)
  if (length(dat$dispoffset)) s <- s + as.vector(dat$dispoffset)
  p <- model$obj$env$last.par.best
  b <- p[names(p) == "bdisp"]
  if (length(b)) s <- s + as.vector(dat$Zdisp %*% b)
  exp(if (fname == "Gamma") -s / 2 else s)
}

## Student t: scale^2 df/(df - 2), without a limit up to 2 df
pm_tmb_var_t <- function(s, model, n) {
  df <- glmmTMB::family_params(model)[[1]]
  if (df > 2) rep_len(s^2 * df / (df - 2), n)
}

## The family parameters of a glmmTMB fit as it estimated them (glmmTMB::family_params() has none for nbinom12)
pm_tmb_psi <- function(model) {
  p <- model$obj$env$last.par.best
  unname(p[names(p) == "psi"])
}

## A model's formula for the working linear mixed model: the response
## replaced by .pm_z and offset terms removed (the working response has no
## offset).
pm_working_formula <- function(f) {
  rhs <- pm_drop_offset(f[[3]])
  stats::as.formula(call("~", as.name(".pm_z"), rhs), env = environment(f))
}

## A formula's right-hand side without its offset() terms (1 when nothing is
## left): used where the offset is given as a vector instead (refits of
## semireg fits, R/semireg-anova.R) or is not wanted (working response).
pm_drop_offset <- function(rhs) {
  drop_off <- function(e) {
    if (is.call(e) && identical(e[[1]], as.name("(")) && length(e) == 2L) {
      inner <- drop_off(e[[2]])        # parentheses kept: (1 | g) stays a random term
      return(if (is.null(inner)) NULL else call("(", inner))
    }
    if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3L) {
      parts <- Filter(Negate(is.null), lapply(as.list(e)[-1], drop_off))
      if (!length(parts)) return(NULL)
      return(Reduce(function(a, b) call("+", a, b), parts))
    }
    if (is.call(e) && identical(e[[1]], as.name("-")) && length(e) == 3L) {
      a <- drop_off(e[[2]])
      return(if (is.null(a)) call("-", e[[3]]) else call("-", a, e[[3]]))
    }
    if (is.call(e) && identical(e[[1]], as.name("offset"))) return(NULL)
    e
  }
  out <- drop_off(rhs)
  if (is.null(out)) 1 else out
}

## The rows of the data used to fit a model with a model frame, in the order of the fit. Data changed since the fit stop
## here. Only for variables that the frame does not hold; a refit uses pm_refit_data().
pm_model_rows <- function(model) {
  d <- as.data.frame(pm_get_data(model))
  pm_check_refit_data(d, stats::model.frame(model), pm_fit_env(model))
  d
}
