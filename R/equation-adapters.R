## pm_eq_parts(): what a fit is, for pm_equation() (R/equation.R): response (expression), family (NULL: normal
## errors), fixed terms, offsets, weights, random terms (group, its factors, effects, covariance and its estimate),
## residual structure (variance function, correlation), coefficients and the model matrix. One method per class;
## every number is the fit's own, unrounded.

pm_eq_parts <- function(model, ...) UseMethod("pm_eq_parts")

#' @exportS3Method NULL
pm_eq_parts.default <- function(model, ...) {
  stop("pm_equation() does not write equations for models of class '", class(model)[1], "' yet (lm, aov, glm, ",
       "lmer, glmer, lme, gls and aov with Error() so far).", call. = FALSE)
}

pm_eq_families <- c("gaussian", "poisson", "binomial", "Gamma", "inverse.gaussian", "quasipoisson", "quasibinomial")

pm_eq_check_family <- function(fam) {
  if (!is.null(fam) && !fam$family %in% pm_eq_families) {
    stop("pm_equation() does not know the family '", fam$family, "' yet.", call. = FALSE)
  }
  fam
}

#' @exportS3Method NULL
pm_eq_parts.lm <- function(model, ...) {
  if (inherits(model, "mlm")) stop("pm_equation() takes one response, not a multivariate lm.", call. = FALSE)
  # (classes built on lm or glm (gam, rlm, negbin, svyglm) are other models: not written as an lm)
  if (!class(model)[1] %in% c("lm", "aov", "glm", "pm_aov_fixed")) pm_eq_parts.default(model)
  tt <- stats::terms(model)
  mf <- stats::model.frame(model)
  glm <- inherits(model, "glm")
  fam <- pm_eq_check_family(if (glm) stats::family(model))
  list(response = pm_eq_response(tt), family = fam, fixed = pm_eq_fixed(tt, mf),
       offsets = c(pm_eq_formula_offsets(tt), if (!is.null(model$call$offset)) deparse1(model$call$offset)),
       weights = if (!is.null(model$call$weights)) deparse1(model$call$weights), random = list(), data = mf, terms = tt,
       coef = stats::coef(model), X = stats::model.matrix(model), contrasts = pm_contrasts(model),
       sigma = if (!glm || fam$family == "gaussian") stats::sigma(model),
       dispersion = if (glm) summary(model)$dispersion)
}

## A random term: its label (group), the factors of the group, its effects (columns: "(Intercept)", covariates),
## the covariance ("unstructured", "independent", "identity", "compound symmetry") and its estimate (absolute).
pm_eq_random <- function(group, factors, effects, cov, V) {
  list(group = group, factors = factors, effects = effects, cov = if (length(effects) == 1) "single" else cov,
       V = as.matrix(V))
}

## Effects of a random term must be an intercept or covariates (a factor's levels as random effects: not yet).
pm_eq_check_effects <- function(effects, mf, group) {
  bad <- setdiff(effects, "(Intercept)")
  bad <- bad[!bad %in% names(mf) | vapply(bad, function(v) !is.numeric(mf[[v]]) || NCOL(mf[[v]]) > 1, TRUE)]
  if (length(bad)) {
    stop("pm_equation() writes random intercepts and random slopes of covariates; the random term of ", group,
         " has ", paste(bad, collapse = ", "), ".", call. = FALSE)
  }
}

## Random terms in the order the equation lists them: fewer factors first (outer strata), then fewer levels.
pm_eq_order_random <- function(r, data) {
  n <- vapply(r, function(z) length(unique(do.call(paste, c(lapply(data[z$factors], as.character), sep = "\r")))), 1)
  r[order(vapply(r, function(z) length(z$factors), 1), n)]
}

#' @exportS3Method NULL
pm_eq_parts.merMod <- function(model, ...) {
  tt <- stats::terms(model)
  mf <- stats::model.frame(model)
  glmm <- lme4::isGLMM(model)
  fam <- pm_eq_check_family(if (glmm) stats::family(model))
  if (lme4::isNLMM(model)) stop("pm_equation() does not write nonlinear mixed models.", call. = FALSE)
  cn <- lme4::getME(model, "cnms")
  vc <- lme4::VarCorr(model)
  fl <- lme4::getME(model, "flist")
  data <- mf
  random <- lapply(seq_along(cn), function(k) {
    g <- names(cn)[k]
    f <- strsplit(g, ":", fixed = TRUE)[[1]]
    if (!all(f %in% names(data))) {                                  # (a grouping expression: one factor)
      f <- g
      data[[g]] <<- fl[[g]]
    }
    pm_eq_check_effects(cn[[k]], mf, g)
    pm_eq_random(g, f, cn[[k]], "unstructured", vc[[k]])
  })
  # terms of one group written with || (lme4 keeps them apart): one random term with independent effects
  g <- vapply(random, `[[`, "", "group")
  if (anyDuplicated(g)) {
    random <- lapply(unique(g), function(x) {
      rr <- random[g == x]
      if (length(rr) == 1) return(rr[[1]])
      pm_eq_random(x, rr[[1]]$factors, unlist(lapply(rr, `[[`, "effects")), "independent",
                   as.matrix(Matrix::bdiag(lapply(rr, `[[`, "V"))))
    })
  }
  random <- pm_eq_order_random(random, data)
  call_w <- model@call$weights
  list(response = pm_eq_response(tt), family = fam, fixed = pm_eq_fixed(tt, mf),
       offsets = c(pm_eq_formula_offsets(tt), if (!is.null(model@call$offset)) deparse1(model@call$offset)),
       weights = if (!is.null(call_w)) deparse1(call_w), random = random, data = data, terms = tt,
       levels_random = pm_eq_random_levels(random, data), coef = lme4::fixef(model),
       X = lme4::getME(model, "X"), contrasts = attr(lme4::getME(model, "X"), "contrasts"),
       sigma = if (!glmm || fam$family == "gaussian") stats::sigma(model),
       dispersion = if (glmm && !fam$family %in% c("poisson", "binomial")) stats::sigma(model)^2,
       mixed = TRUE)
}

pm_eq_random_levels <- function(random, data) {
  f <- unique(unlist(lapply(random, `[[`, "factors")))
  stats::setNames(lapply(f, function(v) {
    x <- data[[v]]
    if (is.factor(x)) levels(droplevels(x)) else sort(unique(as.character(x)))
  }), f)
}

## nlme: the fixed part, its data and model matrix (rows used by the fit).
pm_eq_nlme_fixed <- function(model) {
  form <- stats::formula(model)
  data <- pm_get_data(model)                                        # (R/utils-refit.R: the rows the fit used)
  tt <- stats::terms(form, data = data)
  mf <- stats::model.frame(tt, data = data, na.action = stats::na.omit)
  X <- stats::model.matrix(tt, mf, contrasts.arg = model$contrasts)
  list(tt = tt, mf = mf, X = X, data = data)
}

## The residual structure of an lme or gls fit: variance function and correlation, with their estimates.
pm_eq_nlme_residual <- function(model) {
  ms <- model$modelStruct
  out <- list()
  vs <- ms$varStruct
  if (!is.null(vs)) {
    type <- class(vs)[1]
    if (!type %in% c("varIdent", "varPower", "varExp", "varFixed")) {
      stop("pm_equation() does not write the variance function ", type, " yet.", call. = FALSE)
    }
    out$var <- list(type = type, form = deparse1(stats::formula(vs)),
                    est = if (type != "varFixed") coef(vs, unconstrained = FALSE, allCoef = TRUE))
  }
  cs <- ms$corStruct
  if (!is.null(cs)) {
    type <- class(cs)[1]
    if (!type %in% c("corAR1", "corCAR1", "corCompSymm", "corSymm")) {
      stop("pm_equation() does not write the correlation structure ", type, " yet.", call. = FALSE)
    }
    out$cor <- list(type = type, form = deparse1(stats::formula(cs)), est = coef(cs, unconstrained = FALSE))
  }
  out
}

#' @exportS3Method NULL
pm_eq_parts.gls <- function(model, ...) {
  fx <- pm_eq_nlme_fixed(model)
  list(response = pm_eq_response(fx$tt), family = NULL, fixed = pm_eq_fixed(fx$tt, fx$mf),
       offsets = pm_eq_formula_offsets(fx$tt), weights = NULL, random = list(), data = fx$mf, terms = fx$tt,
       coef = stats::coef(model), X = fx$X, contrasts = model$contrasts, sigma = model$sigma,
       residual = pm_eq_nlme_residual(model))
}

#' @exportS3Method NULL
pm_eq_parts.lme <- function(model, ...) {
  fx <- pm_eq_nlme_fixed(model)
  rs <- model$modelStruct$reStruct
  V <- as.matrix(rs)
  # the levels of nesting, outer first; each level's grouping factors are its own and those outside it
  lev <- rev(names(rs))
  data <- fx$mf
  random <- lapply(seq_along(lev), function(k) {
    g <- lev[k]
    f <- lev[seq_len(k)]
    for (v in f) if (!v %in% names(data)) data[[v]] <<- fx$data[rownames(fx$mf), v]
    p <- rs[[g]]
    cls <- class(p)[1]
    cov <- switch(cls, pdLogChol = , pdSymm = , pdNatural = "unstructured", pdDiag = "independent",
                  pdIdent = "identity", pdCompSymm = "compound symmetry",
                  stop("pm_equation() does not write the random-effects structure ", cls, " yet.", call. = FALSE))
    eff <- colnames(V[[g]])
    pm_eq_check_effects(eff, data, g)
    pm_eq_random(paste(f, collapse = ":"), f, eff, cov, V[[g]] * model$sigma^2)
  })
  list(response = pm_eq_response(fx$tt), family = NULL, fixed = pm_eq_fixed(fx$tt, fx$mf),
       offsets = pm_eq_formula_offsets(fx$tt), weights = NULL, random = random, data = data, terms = fx$tt,
       levels_random = pm_eq_random_levels(random, data), coef = nlme::fixef(model), X = fx$X,
       contrasts = model$contrasts, sigma = model$sigma, residual = pm_eq_nlme_residual(model), mixed = TRUE)
}

#' @exportS3Method NULL
pm_eq_parts.aovlist <- function(model, ...) {
  carrier <- pm_aov_carrier(model)                                   # (R/aovlist.R: the fixed part as an lm)
  parts <- pm_eq_parts.lm(structure(carrier, class = c("pm_aov_fixed", setdiff(class(carrier), "pm_aovlist"))))
  data <- tryCatch(eval(attr(model, "call")$data, environment(stats::formula(model))), error = function(e) NULL)
  if (is.null(data)) data <- stats::model.frame(model)
  et <- attr(stats::terms(stats::as.formula(call("~", attr(carrier, "error_formula")))), "term.labels")
  mf <- parts$data
  for (v in unique(unlist(strsplit(et, ":", fixed = TRUE)))) {
    if (!v %in% names(mf)) mf[[v]] <- factor(data[[v]][match(rownames(mf), rownames(data))])
  }
  random <- lapply(et, function(g) pm_eq_random(g, strsplit(g, ":", fixed = TRUE)[[1]], "(Intercept)", "single",
                                                 matrix(NA_real_)))
  parts$data <- mf
  parts$random <- random
  parts$levels_random <- pm_eq_random_levels(random, mf)
  parts$strata <- TRUE
  parts$mixed <- TRUE
  parts
}
