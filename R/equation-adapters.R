## pm_eq_parts(): what a fit is, for pm_equation() (R/equation.R): response (expression), family (NULL: normal
## errors), fixed terms, offsets, weights, random terms (group, its factors, effects, covariance and its estimate),
## residual structure (variance function, correlation), coefficients and the model matrix. One method per class;
## every number is the fit's own, unrounded.

pm_eq_parts <- function(model, ...) UseMethod("pm_eq_parts")

#' @exportS3Method NULL
pm_eq_parts.default <- function(model, ...) {
  stop("pm_equation() does not write equations for models of class '", class(model)[1], "' yet (lm, aov, glm, ",
       "lmer, glmer, glmmTMB, lme, gls, aov with Error(), polr, clm, clmm, multinom, betareg, survreg, coxph, coxme, mmrm, gam, semireg, brmsfit, stanreg and MCMCglmm so far).", call. = FALSE)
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
       offsets = pm_eq_offsets(tt, model$call),
       weights = pm_eq_weights(model$call), random = list(), data = mf, terms = tt,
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

## Structured terms over the levels of a factor, (0 + time | id), ar1(0 + time | id), ...: the effects of id:time are a
## direct product, independent between the levels of id with one matrix over those of time, written as a dwreml term
## (R/equation-dwreml.R). Its 'base' and variances ("h": one per level, "": one) by glmmTMB's names (lme4:
## pm_mer_cov()).
pm_eq_factor_structures <- list(us = c("us", ""), diag = c("diag", "h"), homdiag = c("id", ""), cs = c("cor", "h"),
                                homcs = c("cor", ""), ar1 = c("ar1", ""), hetar1 = c("ar1", "h"), toep = c("toep", "h"),
                                homtoep = c("toep", ""))

## The factor whose levels are the effects of a random term (NULL: an intercept, slopes)
pm_eq_effect_factor <- function(effects, mf) {
  hit <- Filter(function(v) (is.factor(mf[[v]]) || is.character(mf[[v]])) &&
                  identical(effects, paste0(v, levels(factor(mf[[v]])))), names(mf))
  if (length(hit)) hit[[1]]
}

## Such a term as a part of pm_eq_parts(); 'V': its covariance matrix, 'code': the structure, 'sub': the subscript of
## its matrix
pm_eq_factor_random <- function(group, factors, f, code, V, data, pkg) {
  st <- pm_eq_factor_structures[[code]]
  if (is.null(st)) pm_eq_no_structure(code, pkg)
  lev <- levels(factor(data[[f]]))
  V <- unname(unclass(V))[seq_along(lev), seq_along(lev), drop = FALSE]
  v <- diag(V)
  R <- V / tcrossprod(sqrt(v))
  het <- st[2] == "h"
  rho <- if (st[1] %in% c("cor", "ar1")) R[2, 1] else if (st[1] == "toep") R[-1, 1]
  x <- c(if (het) v, rho)
  z <- list(factor = f, base = st[1], model = code, levels = lev,
            par = if (st[1] == "us") seq_along(V) else seq_along(x),
            v = st[2], V = if (st[1] == "us") V, sub = f)
  ids <- lapply(factors, function(g) list(factor = g, base = "id", model = "id", levels = levels(factor(data[[g]])),
                                          par = integer(0), v = "", sub = g))
  s <- list(name = paste(c(factors, f), collapse = ":"), mats = c(ids, list(z)), units = FALSE, effects = "(Intercept)",
            var = if (!het && st[1] != "us") v[1])
  s$one <- !is.null(s$var)
  type <- rep(c("V", "R"), c(if (het) length(v) else 0, length(rho)))
  v <- pm_dw_eq_values(s, x, 1, s$name, type)
  list(group = s$name, by = s$name, factors = c(factors, f), obs = FALSE, effects = "(Intercept)",
       cov = if (st[1] == "id") "single" else "structured", struct = s, fitted = v$lines, V = V, notes = v$notes)
}
pm_eq_no_structure <- function(code, pkg) {
  stop("pm_equation() does not write the ", pkg, " covariance structure ", sub("^het", "", code), "() yet.",
       call. = FALSE)
}

## The random terms of an lme4 or glmmTMB fit: those over the levels of a factor, and the others (intercepts and slopes)
pm_eq_random_term <- function(group, factors, effects, code, V, data, pkg) {
  f <- if (length(effects) > 1) pm_eq_effect_factor(effects, data)
  if (!is.null(f)) return(pm_eq_factor_random(group, factors, f, code, V, data, pkg))
  pm_eq_check_effects(effects, data, group)
  pm_eq_random(group, factors, effects, pm_eq_structure(code, pkg), V)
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
  cov <- pm_mer_cov(model)
  vc <- pm_mer_varcorr(model, cov)
  fl <- lme4::getME(model, "flist")
  data <- mf
  random <- lapply(seq_along(cn), function(k) {
    g <- names(cn)[k]
    f <- strsplit(g, ":", fixed = TRUE)[[1]]
    if (!all(f %in% names(data))) {                                  # (a grouping expression: one factor)
      f <- g
      data[[g]] <<- fl[[g]]
    }
    pm_eq_random_term(g, f, cn[[k]], cov[[k]]$code, vc[[k]], data, "lme4")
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
       offsets = pm_eq_offsets(tt, model@call),
       weights = if (!is.null(call_w)) deparse1(call_w), random = random, data = data, terms = tt,
       levels_random = pm_eq_random_levels(random, data), coef = lme4::fixef(model),
       X = lme4::getME(model, "X"), contrasts = attr(lme4::getME(model, "X"), "contrasts"),
       sigma = if (!glmm || fam$family == "gaussian") stats::sigma(model),
       dispersion = if (glmm && !fam$family %in% c("poisson", "binomial")) stats::sigma(model)^2,
       mixed = TRUE)
}

## glmmTMB: the conditional model (fixed and random terms, family), and the zero-inflation and dispersion models as
## extra linear predictors (fixed terms only). Dispersion parameters as sigma() of the fit gives them (theta for
## nbinom2, the Tweedie power from family_params()), phi = sigma^2 for Gamma (1/shape, as a glm's dispersion).
pm_eq_tmb_families <- c("gaussian", "poisson", "binomial", "Gamma", "nbinom1", "nbinom2", "beta", "tweedie")
## Covariance structures of random terms by glmmTMB's names (lme4 terms: pm_mer_cov()).
pm_eq_structures <- c(us = "unstructured", diag = "independent", homdiag = "identity", homcs = "compound symmetry",
                      cs = "heterogeneous compound symmetry")
pm_eq_structure <- function(code, pkg) {
  if (!code %in% names(pm_eq_structures)) pm_eq_no_structure(code, pkg)
  pm_eq_structures[[code]]
}

## The columns of the terms 'tt' in the fit's model frame, which holds log(x) or an offset already computed ('x' itself
## may not be there).
pm_eq_frame <- function(tt, fr) {
  v <- vapply(as.list(attr(tt, "variables"))[-1], function(e) paste(deparse(e, 500L), collapse = ""), "")
  if (all(v %in% names(fr))) fr[v] else stats::model.frame(tt, fr)
}

#' @exportS3Method NULL
pm_eq_parts.glmmTMB <- function(model, ...) {
  pm_need("glmmTMB", "a glmmTMB fit")
  fam <- stats::family(model)
  if (!fam$family %in% pm_eq_tmb_families) {
    stop("pm_equation() does not know the glmmTMB family '", fam$family, "' yet (", paste(pm_eq_tmb_families,
         collapse = ", "), ").", call. = FALSE)
  }
  fe <- glmmTMB::fixef(model)
  re <- model$modelInfo$reStruc
  if (length(re$ziReStruc) || length(re$dispReStruc)) {
    stop("pm_equation() writes random terms of the conditional model only (not of the zero-inflation or ",
         "dispersion model).", call. = FALSE)
  }
  fr <- model$frame
  tt <- stats::terms(model)
  mf <- pm_eq_frame(tt, fr)
  X <- glmmTMB::getME(model, "X")
  # random terms: VarCorr() of the conditional model, with the covariance structure of each term
  vc <- glmmTMB::VarCorr(model)$cond
  cr <- re$condReStruc
  data <- mf
  random <- lapply(seq_along(cr), function(k) {
    st <- names(cr[[k]]$blockCode)
    g <- trimws(sub("^.*\\|", "", names(cr)[k]))
    f <- strsplit(g, ":", fixed = TRUE)[[1]]
    if (!all(f %in% names(fr))) stop("pm_equation() needs the grouping factors of the random terms by name; ", g,
                                     " is an expression.", call. = FALSE)
    for (v in f) data[[v]] <<- fr[[v]]
    V <- vc[[k]]
    eff <- colnames(V)
    e <- pm_eq_effect_factor(eff, fr)
    if (!is.null(e)) data[[e]] <<- fr[[e]]
    for (v in setdiff(eff, "(Intercept)")) {
      if (is.null(e) && !v %in% names(data) && v %in% names(fr)) data[[v]] <<- fr[[v]]
    }
    pm_eq_random_term(g, f, eff, st, unclass(V)[seq_along(eff), seq_along(eff), drop = FALSE], data, "glmmTMB")
  })
  random <- pm_eq_order_random(random, data)
  sub_lp <- function(form, b, Xm) {
    if (!length(b)) return(NULL)
    t2 <- stats::terms(form)
    list(X = Xm, fixed = pm_eq_fixed(t2, pm_eq_frame(t2, fr)), coef = b, contrasts = attr(Xm, "contrasts"))
  }
  af <- model$modelInfo$allForm
  has_disp <- !fam$family %in% c("poisson", "binomial")
  disp <- if (has_disp && !identical(deparse1(af$dispformula), "~1")) {
    # (Gamma: glmmTMB's dispersion model is of log(shape) = -log(phi); the other families' of log(phi or sigma))
    c(sub_lp(af$dispformula, fe$disp, glmmTMB::getME(model, "Xdisp")), list(shape = fam$family == "Gamma"))
  }
  s <- stats::sigma(model)
  normal <- fam$family == "gaussian" && fam$link == "identity"
  call_w <- model$call$weights
  list(response = pm_eq_response(tt), family = if (!normal) fam, fixed = pm_eq_fixed(tt, mf),
       # (terms() of the fit holds the offset argument too: it was written twice)
       offsets = pm_eq_offsets(stats::terms(pm_nobars(stats::formula(model))), model$call),
       weights = if (!is.null(call_w)) deparse1(call_w), random = random, data = data, terms = tt,
       levels_random = pm_eq_random_levels(random, data), coef = fe$cond, X = X,
       contrasts = attr(X, "contrasts"), sigma = if (fam$family == "gaussian") s,
       dispersion = if (has_disp && fam$family != "gaussian") (if (fam$family == "Gamma") s^2 else s),
       power = if (fam$family == "tweedie") unname(glmmTMB::family_params(model)),
       lp_zi = sub_lp(af$ziformula, fe$zi, glmmTMB::getME(model, "Xzi")), lp_disp = disp, mixed = length(random) > 0)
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
  mf <- stats::model.frame(tt, data = data, na.action = stats::na.omit, drop.unused.levels = TRUE)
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
    est <- coef(cs, unconstrained = FALSE)
    if (type == "corSymm") {
      # (nlme's order: the pairs (1,2), (1,3), ..., (2,3), ... of positions, by rows of the upper triangle)
      np <- round((1 + sqrt(1 + 8 * length(est))) / 2)
      ij <- which(upper.tri(diag(np)), arr.ind = TRUE)
      ij <- ij[order(ij[, 1], ij[, 2]), , drop = FALSE]
      names(est) <- paste0(ij[, 1], ",", ij[, 2])
    }
    out$cor <- list(type = type, form = deparse1(stats::formula(cs)), est = est)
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

## ----- ordinal and multinomial fits (kind "ordinal": link P(y <= c) = theta_c - eta; "multinom": log(pi_c/pi_1) =
## eta_c) -----------------------------------------------------------------------------------------------------------

## The fixed part without the intercept (absorbed into the thresholds) of an ordinal fit, with its model matrix.
pm_eq_cat_fixed <- function(tt, mf, contrasts) {
  X <- stats::model.matrix(tt, mf, contrasts.arg = contrasts)
  asg <- attr(X, "assign")
  ctr <- attr(X, "contrasts")
  X <- X[, asg != 0, drop = FALSE]
  attr(X, "assign") <- asg[asg != 0]
  attr(X, "contrasts") <- ctr
  fx <- pm_eq_fixed(tt, mf)
  fx$intercept <- FALSE
  list(X = X, fixed = fx)
}

pm_eq_ord_links <- c(logistic = "logit", logit = "logit", probit = "probit", cloglog = "cloglog",
                     loglog = "loglog", cauchit = "cauchit")

pm_eq_ord_link <- function(l) {
  if (!l %in% names(pm_eq_ord_links)) stop("pm_equation() does not write the link '", l, "' yet.", call. = FALSE)
  pm_eq_ord_links[[l]]
}

#' @exportS3Method NULL
pm_eq_parts.polr <- function(model, ...) {
  tt <- stats::terms(model)
  mf <- droplevels(stats::model.frame(model))      # (polr() leaves out the columns of a level without data)
  cf <- pm_eq_cat_fixed(tt, mf, model$contrasts)
  b <- stats::coef(model)
  if (!identical(names(b), colnames(cf$X))) stop("pm_equation(): the coefficients of this polr fit do not match ",
                                                 "its model matrix.", call. = FALSE)
  list(kind = "ordinal", response = pm_eq_response(tt), family = list(family = "ordinal",
       link = pm_eq_ord_link(model$method)), fixed = cf$fixed, offsets = pm_eq_offsets(tt, model$call),
       weights = pm_eq_weights(model$call), random = list(), data = mf,
       terms = tt, coef = b, X = cf$X, contrasts = attr(cf$X, "contrasts"), thresholds = model$zeta,
       classes = model$lev)
}

#' @exportS3Method NULL
pm_eq_parts.clm <- function(model, ...) {
  if (!is.null(model$call$nominal) || !is.null(model$call$scale)) {
    stop("pm_equation() does not write clm fits with nominal or scale effects yet.", call. = FALSE)
  }
  pm_eq_parts_clm(model, model$terms, list())
}

#' @exportS3Method NULL
pm_eq_parts.clmm <- function(model, ...) {
  vc <- ordinal::VarCorr(model)
  data <- pm_get_data(model)
  random <- lapply(names(vc), function(g) {
    f <- strsplit(g, ":", fixed = TRUE)[[1]]
    if (!all(f %in% names(data))) stop("pm_equation() needs the grouping factors of the random terms by name; ", g,
                                       " is an expression.", call. = FALSE)
    V <- vc[[g]]
    pm_eq_check_effects(colnames(V), data, g)
    pm_eq_random(g, f, colnames(V), "unstructured", unclass(V)[seq_len(ncol(V)), seq_len(ncol(V)), drop = FALSE])
  })
  pm_eq_parts_clm(model, model$terms, pm_eq_order_random(random, data), data)
}

pm_eq_parts_clm <- function(model, tt, random, data = NULL) {
  if (!identical(model$threshold %||% "flexible", "flexible")) {
    stop("pm_equation() writes ordinal fits with free thresholds (threshold = \"flexible\"); this fit has threshold ",
         "= \"", model$threshold, "\".", call. = FALSE)
  }
  if (is.null(data)) data <- pm_get_data(model)
  gv <- unique(unlist(lapply(random, `[[`, "factors")))
  data <- data[stats::complete.cases(data[intersect(c(all.vars(tt), gv), names(data))]), , drop = FALSE]
  mf <- stats::model.frame(tt, data)
  cf <- pm_eq_cat_fixed(tt, mf, model$contrasts)
  b <- model$beta
  if (!all(names(b) %in% colnames(cf$X))) stop("pm_equation(): the coefficients of this ordinal fit do not match ",
                                               "its model matrix.", call. = FALSE)
  cf$X <- structure(cf$X[, names(b), drop = FALSE], assign = attr(cf$X, "assign")[match(names(b), colnames(cf$X))],
                    contrasts = attr(cf$X, "contrasts"))
  th <- model$Theta
  th <- stats::setNames(as.numeric(th), colnames(th) %||% names(th))
  dat <- mf
  for (v in gv) dat[[v]] <- data[[v]]                                 # (the same rows: complete cases above)
  list(kind = "ordinal", response = pm_eq_response(tt), family = list(family = "ordinal",
       link = pm_eq_ord_link(model$link)), fixed = cf$fixed, offsets = pm_eq_offsets(tt, model$call),
       weights = pm_eq_weights(model$call), random = random, data = dat,
       terms = tt, levels_random = if (length(random)) pm_eq_random_levels(random, dat), coef = b, X = cf$X,
       contrasts = attr(cf$X, "contrasts"), thresholds = th, classes = model$y.levels, mixed = length(random) > 0)
}

#' @exportS3Method NULL
pm_eq_parts.multinom <- function(model, ...) {
  if (is.null(model$lev)) stop("pm_equation() takes a multinom fit with a factor response (not a matrix of counts).",
                               call. = FALSE)
  tt <- stats::terms(model)
  data <- pm_get_data(model)
  mf <- stats::model.frame(tt, data)
  X <- stats::model.matrix(tt, mf, contrasts.arg = model$contrasts)
  B <- stats::coef(model)
  if (is.null(dim(B))) B <- matrix(B, 1, dimnames = list(model$lev[2], names(B)))
  if (!identical(colnames(B), colnames(X))) stop("pm_equation(): the coefficients of this multinom fit do not ",
                                                 "match its model matrix.", call. = FALSE)
  list(kind = "multinom", response = pm_eq_response(tt), family = list(family = "multinom", link = "log"),
       fixed = pm_eq_fixed(tt, mf), offsets = pm_eq_offsets(tt, model$call),
       weights = pm_eq_weights(model$call), random = list(), data = mf,
       terms = tt, coef = B[1, ], coef_classes = B, X = X, contrasts = attr(X, "contrasts"), classes = model$lev)
}

## betareg: the mean model (link of the mean of a beta response) and the precision phi: a constant, or a model of
## its own (the precision formula after |, with its link) written as the dispersion model.
#' @exportS3Method NULL
pm_eq_parts.betareg <- function(model, ...) {
  tt <- model$terms$mean
  mf <- stats::model.frame(model)
  X <- stats::model.matrix(model, model = "mean")
  Xp <- stats::model.matrix(model, model = "precision")
  bp <- model$coefficients$precision
  pl <- model$link$precision$name
  one <- ncol(Xp) == 1 && identical(colnames(Xp), "(Intercept)")
  lp_disp <- if (!one) {
    list(X = Xp, fixed = pm_eq_fixed(model$terms$precision, mf), coef = bp, contrasts = attr(Xp, "contrasts"),
         link = pl)
  }
  list(response = pm_eq_response(tt), family = list(family = "beta", link = model$link$mean$name),
       fixed = pm_eq_fixed(tt, mf), offsets = pm_eq_offsets(tt, model$call),
       weights = pm_eq_weights(model$call), random = list(), data = mf,
       terms = tt, coef = model$coefficients$mean, X = X, contrasts = attr(X, "contrasts"),
       dispersion = if (one) model$link$precision$linkinv(unname(bp)), lp_disp = lp_disp)
}

## Survival fits. survreg: g(T) = eta + sigma W (g = log, or the identity for gaussian and logistic), W a standard
## error of the distribution; coxph: log h(t) = log h_0(t) + eta, the baseline hazard unspecified. Strata, clusters,
## frailties and time-transformed terms are not written yet.
pm_eq_surv_dists <- list(weibull = c("log", "EV"), exponential = c("log", "EV"), rayleigh = c("log", "EV"),
                         lognormal = c("log", "N"), loglogistic = c("log", "Logistic"), gaussian = c("identity", "N"),
                         logistic = c("identity", "Logistic"))

pm_eq_surv_check <- function(tt) {
  sp <- attr(tt, "specials")
  used <- names(sp)[!vapply(sp, is.null, logical(1))]
  if (length(used)) stop("pm_equation() does not write survival models with ", paste0(used, "()", collapse = ", "),
                         " terms yet.", call. = FALSE)
}

pm_eq_surv_time <- function(tt) {
  e <- pm_eq_response(tt)$expr
  if (!is.call(e) || !deparse1(e[[1]]) %in% c("Surv", "survival::Surv") || length(e) < 3) {
    stop("pm_equation() needs a Surv(time, status) response.", call. = FALSE)
  }
  list(time = deparse1(e[[2]]), status = deparse1(e[[length(e)]]), label = deparse1(e))
}

#' @exportS3Method NULL
pm_eq_parts.survreg <- function(model, ...) {
  tt <- stats::terms(model)
  pm_eq_surv_check(tt)
  d <- model$dist
  if (!d %in% names(pm_eq_surv_dists)) stop("pm_equation() does not write the survreg distribution '", d, "' yet.",
                                           call. = FALSE)
  mf <- stats::model.frame(model)
  X <- stats::model.matrix(model)
  list(kind = "survreg", response = pm_eq_response(tt), surv = pm_eq_surv_time(tt),
       family = list(family = d, link = pm_eq_surv_dists[[d]][1], error = pm_eq_surv_dists[[d]][2]),
       fixed = pm_eq_fixed(tt, mf), offsets = pm_eq_offsets(tt, model$call),
       weights = pm_eq_weights(model$call), random = list(), data = mf,
       terms = tt, coef = stats::coef(model), X = X, contrasts = attr(X, "contrasts"),
       scale = if (!d %in% c("exponential", "rayleigh")) unname(model$scale) else NULL,
       scale_fixed = switch(d, exponential = 1, rayleigh = 0.5, NULL))
}

#' @exportS3Method NULL
pm_eq_parts.coxph <- function(model, ...) {
  if (inherits(model, "coxph.null")) pm_eq_parts.default(model)
  tt <- stats::terms(model)
  pm_eq_surv_check(tt)
  mf <- stats::model.frame(model)
  X <- stats::model.matrix(model)
  fx <- pm_eq_fixed(tt, mf)
  fx$intercept <- FALSE
  list(kind = "cox", response = pm_eq_response(tt), surv = pm_eq_surv_time(tt),
       family = list(family = "cox", link = "log"), fixed = fx, offsets = pm_eq_offsets(tt, model$call),
       weights = pm_eq_weights(model$call), random = list(), data = mf,
       terms = tt, coef = stats::coef(model), X = X, contrasts = attr(X, "contrasts"), ties = model$method)
}

## coxme: the Cox model with normal random effects, log h(t) = log h_0(t) + eta + Z u. coxme's VarCorr() gives the
## variances on the diagonal and the correlations off it (an unstructured term); here the covariance matrix.
#' @exportS3Method NULL
pm_eq_parts.coxme <- function(model, ...) {
  pm_eq_surv_check(stats::terms(model$formulaList$fixed, specials = c("strata", "cluster", "tt", "frailty")))
  b <- coxme::fixef(model)
  if (!length(b)) stop("pm_equation() writes coxme fits with fixed effects; this one has none.", call. = FALSE)
  if (!is.null(model$call$varlist)) {
    stop("pm_equation() writes coxme random effects with their default variance (independent normal effects ",
         "per level); this fit has a 'varlist' (e.g. a kinship matrix).", call. = FALSE)
  }
  vc <- coxme::VarCorr(model)
  if (any(grepl("[:/]", names(vc)))) {
    stop("pm_equation() writes coxme random terms of one grouping factor, as (1 | g) or (1 + x | g); this fit has ",
         paste(names(vc), collapse = ", "), ".", call. = FALSE)
  }
  des <- pm_coxme_design(model)                  # (R/adapter-survival.R: rows, contrasts checked against the fit)
  tt <- des$terms                                # (with the response; des$tt is the right-hand side only)
  mf <- des$mf
  X <- des$X
  gv <- names(vc)
  if (!identical(names(b), colnames(X))) {
    stop("pm_equation(): the coefficients of this coxme fit do not match its model matrix.", call. = FALSE)
  }
  data <- des$data
  if (!all(gv %in% names(data))) {
    stop("pm_equation() needs the grouping factors of the random terms by name; ",
         paste(setdiff(gv, names(data)), collapse = ", "), " is not a column of the data.", call. = FALSE)
  }
  for (v in gv) if (!is.factor(data[[v]])) data[[v]] <- factor(data[[v]])
  # variances fixed by 'vfixed' are not estimates: a note with the fitted numbers
  vf <- model$call$vfixed
  vfn <- if (is.call(vf)) setdiff(names(as.list(vf))[-1], "")
  random <- lapply(names(vc), function(g) {
    V <- vc[[g]]
    if (!is.matrix(V)) V <- matrix(V, 1, 1, dimnames = list(names(V), names(V)))
    eff <- sub("^Intercept$", "(Intercept)", rownames(V))
    if (ncol(V) > 1) {                                   # (correlations off the diagonal -> covariances)
      sd <- sqrt(diag(V))
      R <- V
      diag(R) <- 1
      V <- R * outer(sd, sd)
    }
    dimnames(V) <- list(eff, eff)
    pm_eq_check_effects(eff, data, g)
    pm_eq_random(g, g, eff, "unstructured", V)
  })
  for (v in setdiff(gv, names(mf))) mf[[v]] <- data[[v]]     # (the model frame with the grouping factors)
  random <- pm_eq_order_random(random, mf)
  fx <- pm_eq_fixed(des$tt, mf)
  fx$intercept <- FALSE
  data <- mf
  list(kind = "cox", response = pm_eq_response(tt), surv = pm_eq_surv_time(tt),
       family = list(family = "cox", link = "log"), fixed = fx, offsets = pm_eq_offsets(tt, model$call),
       weights = pm_eq_weights(model$call), random = random, data = data, terms = tt,
       levels_random = pm_eq_random_levels(random, data), coef = b, X = X,
       contrasts = attr(X, "contrasts"), ties = model$ties, mixed = TRUE,
       fitted_notes = if (!is.null(vf)) paste0("The variance", if (length(vfn)) paste0(" of ", paste(vfn, collapse =
         ", ")) else "s named in 'vfixed'", " is fixed by 'vfixed', not estimated."))
}

## mmrm: normal errors correlated within subject over the visits; no random effects. The covariance (type, visit,
## subject, optional group with its own parameters, the estimate per group) goes in residual$mmrm.
#' @exportS3Method NULL
pm_eq_parts.mmrm <- function(model, ...) {
  fp <- model$formula_parts
  if (isTRUE(fp$is_spatial)) {
    stop("pm_equation() does not write the spatial covariance ", fp$cov_type, " of an mmrm fit yet.", call. = FALSE)
  }
  ff <- mmrm::component(model, "full_frame")
  tt <- stats::terms(fp$model_formula, data = ff)
  mf <- stats::model.frame(tt, data = ff)
  X <- mmrm::component(model, "x_matrix")
  w <- ff[["(weights)"]]
  V <- mmrm::VarCorr(model)
  if (!is.list(V)) V <- list(V)
  list(response = pm_eq_response(tt), family = NULL, fixed = pm_eq_fixed(tt, mf), offsets = character(),
       weights = if (!is.null(w) && any(w != w[1])) deparse1(model$call$weights), random = list(), data = mf,
       terms = tt, coef = stats::coef(model), X = X, contrasts = pm_contrasts(model),
       residual = list(mmrm = list(type = fp$cov_type, visit = fp$visit_var, subject = fp$subject_var,
                                   group = fp$group_var, V = V)))
}
