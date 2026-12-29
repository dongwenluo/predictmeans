## pm_equation(): the statistical model of a fit as equations for a paper (design: dev/review-equations.md, part C).
## pm_eq_parts() (one method per class) reads what the fit is: response, family and link, fixed terms, offsets,
## weights, random terms and residual structure, coefficients. The builders here turn the parts into lines of
## nodes; R/equation-views.R renders them. Nothing is estimated here: the numbers are the fit's own.

#' Model Equations for a Paper
#'
#' @description
#' \code{pm_equation()} writes the statistical model of a fit as equations for the methods section of a paper: the
#' model in symbols with its assumptions and what each index runs over (\code{type = "model"}), or the fitted
#' equation with the estimates (\code{type = "fitted"}). Everything is read from the fit (its formula, family,
#' link, offset, weights and coefficients); nothing is estimated again.
#'
#' \code{print()} gives plain text, \code{format(x, "latex")} an \code{align*} environment and
#' \code{format(x, "markdown")} pandoc math (Word gets native equations); in R Markdown or Quarto a chunk that
#' returns the equation gives LaTeX for a PDF and pandoc math otherwise.
#' @param model A fitted model: \code{lm}, \code{aov} (also with \code{Error()} strata), \code{glm}, \code{lmer},
#'   \code{glmer}, \code{glmmTMB}, \code{lme}, \code{gls}, \code{polr}, \code{clm}, \code{clmm}, \code{multinom},
#'   \code{betareg}, \code{survreg}, \code{coxph}, \code{coxme}, \code{mmrm}, \code{gam}, \code{semireg},
#'   \code{dwreml}, \code{brmsfit}, \code{stanreg} or \code{MCMCglmm} (more classes follow).
#' @param type \code{"model"} (the model in symbols), \code{"fitted"} (the estimates, regression notation) or
#'   \code{"by"} (one fitted equation per level of the factors \code{by}, in the covariates \code{covariate}).
#' @param notation For \code{type = "model"}: \code{"effects"} (the default, as in design textbooks and Genstat:
#'   \eqn{y_{ij} = \mu + \alpha_i + \beta x_{ij} + \epsilon_{ij}}, one symbol per model term and an index per
#'   factor) or \code{"regression"} (one coefficient per column of the model matrix, factor levels as indicators
#'   \eqn{[f = b]}, the form of the coefficient table).
#' @param symbols Optional symbols for the effects of factors, by factor name, e.g. \code{c(nitro = "N")}; Greek
#'   letters by name (\code{"tau"}). Symbols reserved for other parts (\code{mu}, \code{beta}, \code{epsilon},
#'   \code{sigma}, ...) cannot be used.
#' @param digits Significant digits of the estimates in \code{type = "fitted"} and \code{"by"} (4 by default):
#'   significant, not decimal, digits, so a coefficient of a covariate measured in thousands keeps its precision.
#'   When the rounded equation would not give the fitted values (a covariate far from 0, such as a year with its
#'   square, whose terms cancel), more digits are used and a note says so; centring the covariate shortens them.
#'   The fit's advice (separation, singular fits) is stored in the result (\code{\link{advice}}) and printed.
#' @param by For \code{type = "by"}: the factors whose levels get an equation each (default: the factors that
#'   interact with a covariate of the equation; none gives one equation, the factors averaged).
#' @param covariate For \code{type = "by"}: the covariates the equations are written in (default: every numeric
#'   variable of the fixed terms; at most 3).
#' @param at For \code{type = "by"}: a named list of one value for each covariate not in the equation (default:
#'   their means, as \code{\link{Kmatrix}}).
#' @param weights For \code{type = "by"}: how factors not in \code{by} are averaged, as in
#'   \code{\link{predictmeans}} (equal weights by default).
#' @param conf_level,df_method,vcov_adjust For \code{type = "fitted"} and \code{"by"}: the level of the limits
#'   and the degrees of freedom and covariance of the coefficient table, as in \code{\link{predictmeans}}
#'   (Kenward-Roger for REML \code{lmer} fits by default).
#' @param max_lines For \code{type = "by"}: the most equations printed (the table of \code{pm_publish()} has all).
#' @param ... Not used.
#' @return An object of class \code{pm_equation}: a list with \code{lines} (the equations as nodes), \code{where}
#'   (what the indices and symbols are), \code{notes}, \code{type}, \code{notation}, \code{digits} and \code{parts}
#'   (what was read from the fit); for \code{type = "fitted"} and \code{"by"} also \code{coefficients} (a data
#'   frame: \code{term}, \code{estimate}, \code{std.error}, \code{df}, \code{statistic}, \code{p.value},
#'   \code{conf.low}, \code{conf.high}, \code{estimable}; for \code{"by"} first the levels of \code{by}) and
#'   \code{settings}. \code{\link{pm_publish}()} makes it a table.
#' @section Notation:
#' Effects notation: a factor main effect gets a Greek letter and the factor's index (\eqn{\alpha_i}); an interaction
#' the bracketed product of its factors' symbols (\eqn{(\alpha\gamma)_{ij}}); a factor whose main effect is not in
#' the model is nested in the others (\eqn{\tau_{j(i)}}); a covariate a slope \eqn{\beta} (\eqn{\beta_1, \beta_2}
#' when there are several), and a factor-by-covariate term a slope for each level (\eqn{(\alpha\beta)_i x_{ij}}).
#' The effects are identified by the contrasts of the fit (a note names them).
#'
#' Random terms get Latin letters (\eqn{u_k}, \eqn{v_{jk}}; random slopes \eqn{u_{0k} + u_{1k} x_{ijk}}) with their
#' distribution: independent normal, or jointly normal with an unstructured covariance \eqn{\Sigma} when the fit
#' estimates correlations.
#' @section Model classes:
#' \describe{
#'   \item{\code{lm}, \code{aov}, \code{glm}}{Generalised linear models are written as the link of the mean and the
#'     distribution of the response. The strata of an \code{aov} with \code{Error()} are written as random terms.}
#'   \item{\code{lmer}, \code{glmer}, \code{lme}, \code{gls}}{The residual structures of \code{lme} and \code{gls} are
#'     written from the fit: variance functions (\code{varIdent}, \code{varPower}, \code{varExp}, \code{varFixed}) in
#'     the error variance, correlations (\code{corAR1}, \code{corCAR1}, \code{corCompSymm}, \code{corSymm}) in the
#'     notes. Random terms over the levels of a factor, \code{(0 + time | id)} and the \code{diag()}, \code{cs()} and
#'     \code{ar1()} terms of \pkg{lme4} 2.0, are written as a direct product: independent between the levels of
#'     \code{id}, with one covariance matrix over those of \code{time}.}
#'   \item{\code{dwreml}}{Any variance structure of the random terms and the residual, as a direct product of one matrix
#'     per factor, e.g. \eqn{\epsilon \sim N(0, \sigma^2 \Sigma_{Row}(\rho_{Row}) \otimes \Sigma_{Col}(\rho_{Col}))} for
#'     \code{ar1(Row):ar1(Col)}, with a sentence on each matrix: \code{ar1}, \code{sar}, \code{ear}, \code{cor},
#'     \code{corg} and their \code{v} and \code{h} forms, \code{diag}, \code{us}, \code{chol}, \code{ante}, \code{rr},
#'     \code{vm}, \code{at}, \code{str()} of intercepts and slopes, and the sections of \code{dsum()}. The fitted form
#'     gives the variances and correlations of \code{\link{varcomp}()} (those of more than 5 levels, and loadings, are
#'     left to \code{varcomp()} and \code{\link{pm_fa}()}). Other models (\code{pol}, \code{lin}, \code{own}, ...)
#'     stop.}
#'   \item{\code{glmmTMB}}{Families gaussian, poisson, binomial, Gamma, nbinom1, nbinom2, beta and tweedie; covariance
#'     structures us, diag, homdiag, cs, homcs, and for the levels of a factor also ar1, hetar1, toep and homtoep. The
#'     zero-inflation model (logit of the probability of a structural zero) and the dispersion model (log of the
#'     dispersion parameter as \code{sigma()} of the fit gives it: theta for nbinom2) are linear predictors with
#'     coefficients \eqn{\beta^{zi}}, \eqn{\beta^{disp}}.}
#'   \item{\code{polr}, \code{clm}, \code{clmm}, \code{multinom}}{Ordinal fits (\code{clm} without nominal or scale
#'     effects) as \eqn{g\{P(y \le c)\} = \theta_c - \eta}, the sign convention of MASS and ordinal (a positive effect
#'     raises the chance of a higher class), with the thresholds \eqn{\theta_c} in the fitted form; \code{multinom} as
#'     \eqn{\log(\pi_c/\pi_1) = \eta_c}, one set of effects per class against the first. Their coefficient tables use
#'     the fit's own \code{vcov()} (z tests); a \code{polr} fit needs \code{Hess = TRUE}.}
#'   \item{\code{betareg}, \code{mmrm}}{\code{betareg} fits add the precision model. \code{mmrm} fits have normal errors
#'     correlated within subject (covariance us, toep, ar1, ad, cs and their heterogeneous forms; spatial ones not yet),
#'     with the estimated variances and correlations in the fitted form.}
#'   \item{\code{survreg}, \code{coxph}, \code{coxme}}{\code{survreg} as \eqn{\log T = \eta + \sigma W} with the error
#'     distribution of \code{dist} (extreme value for Weibull); \code{coxph} as \eqn{\log h(t) = \log h_0(t) + \eta}
#'     (without \code{strata()}, \code{frailty()} or \code{tt()}); \code{coxme} adds its normal random effects
#'     (intercepts and slopes; the fitted form gives the variances and correlations of \code{coxme::VarCorr()}). With
#'     \code{type = "by"} the Cox constant of each level is relative to the average linear predictor, the reference of
#'     the means of \code{predictmeans()}.}
#'   \item{\code{gam}}{One linear predictor, glm families: each smooth is a function \eqn{f_j} with a sentence on its
#'     basis (by-factor smooths indexed by the level, a numeric \code{by} as a varying coefficient, \code{bs = "re"}
#'     random intercepts as random terms); the fitted form gives the effective df, its coefficient table the parametric
#'     part. With \code{type = "by"} covariates that are only in smooths are held at their means (or \code{at}).}
#'   \item{\code{semireg}}{Each smooth's penalised part is \eqn{f_j} with its basis coefficients as random effects
#'     (variance \eqn{\sigma^2_{f_j}}; the unpenalised part is among the fixed terms); the coefficient table uses
#'     semireg's covariance and df.}
#'   \item{brms, rstanarm, MCMCglmm}{Fits with one linear predictor of a gaussian, poisson, binomial, negative binomial
#'     or Gamma response (MCMCglmm with the data stored as \code{fit$data}) are written as the same model; the priors
#'     are not written. MCMCglmm poisson and two-class categorical fits add their latent residual \code{units} inside
#'     the link (\eqn{\epsilon \sim N(0, \sigma^2_e)}, its variance fixed when the prior fixes it; the fitted equation
#'     is
#'     that of a typical observation, \eqn{\epsilon = 0}). The numbers are posterior medians (of the variances and
#'     correlations too); the table gives posterior medians, SDs, equal-tailed credible intervals and the probability of
#'     direction, also for \code{type = "by"} (from the draws).}
#' }
#' @section The fitted equation:
#' It uses the coefficients of the model matrix: a factor level enters as an indicator \eqn{[f = b]} (1 at that level,
#' else 0) when the fit uses treatment contrasts; other contrasts are named by their columns, with a note. Aliased (NA)
#' coefficients are left out, with a note. The fitted equation of a mixed model is its fixed part (a typical unit,
#' random effects 0; for a GLMM not the population average), followed by the estimated variance components, correlations
#' and residual parameters.
#' @section Equations by level:
#' With \code{type = "by"} the linear predictor at a level \eqn{c} is \eqn{K_c(x) b}, with \eqn{K_c} from
#' \code{\link{Kmatrix}} (other factors averaged, other covariates held, as for the means), written in the functions of
#' the covariates in the model's terms: powers for \code{poly(x, d)} (orthogonal or raw) and \code{I(x^2)},
#' \code{log(x)} as \code{log(x)}, products for interactions. Each coefficient is an exact linear function of the
#' model's coefficients (found by least squares at points over the covariate's range and checked to be exact), so its
#' SE, df and limits are those of any contrast.
#'
#' A spline basis (\code{ns()}, \code{bs()}) is not a closed-form equation: it stops (use \code{\link{covariatemeans}}
#' for the curves). A generalised linear model's equations are on the link scale, and the response-scale form
#' (\eqn{\hat\lambda = \exp(\hat\eta)}) is exact; a mixed model's are those of a typical unit (random effects 0). A
#' level whose coefficients cannot be estimated (a covariate with one value there) is "not estimable".
#' @seealso \code{\link{pm_publish}} (tables), \code{\link{pm_figure}} (figures)
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fl <- lm(yield ~ nitro * Variety + Block, data = Oats)
#' pm_equation(fl)
#' pm_equation(fl, notation = "regression")
#' format(pm_equation(lm(yield ~ nitro, data = Oats), type = "fitted"), "latex")
#' pm_equation(glm(count ~ spray, family = poisson, data = InsectSprays))
#' fm <- lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = Oats)
#' pm_equation(fm)
#' pm_equation(fm, type = "fitted")
#' oats <- transform(Oats, nitro = as.numeric(as.character(nitro)))
#' fv <- lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = oats)
#' eq <- pm_equation(fv, type = "by")     # one line per Variety in nitro
#' eq
#' pm_publish(eq)                         # the coefficients with SEs, Kenward-Roger df and limits
#' @export
pm_equation <- function(model, type = c("model", "fitted", "by"), notation = c("effects", "regression"), symbols = NULL,
                        digits = 4, by = NULL, covariate = NULL, at = NULL,
                        weights = c("equal", "proportional", "outer", "cells", "flat"), conf_level = 0.95,
                        df_method = "auto", vcov_adjust = TRUE, max_lines = 20, ...) {
  type <- match.arg(type)
  weights <- match.arg(weights)
  notation <- match.arg(notation)
  if (!is.numeric(digits) || length(digits) != 1 || is.na(digits) || digits < 1) {
    stop("'digits' must be one number of significant digits (at least 1).", call. = FALSE)
  }
  model <- pm_unsupported_stop(model, fun = "pm_equation") # (scam: its smooths are not written out; R/foreign.R)
  parts <- pm_eq_parts(model)
  if (type == "by" && isTRUE(parts$kind %in% c("ordinal", "multinom"))) {
    stop("pm_equation(type = \"by\") does not take ordinal or multinomial fits yet.", call. = FALSE)
  }
  out <- switch(type, fitted = c(pm_eq_fitted(parts), pm_eq_fitted_coefs(model, parts, conf_level, df_method,
                                                                         vcov_adjust, missing(vcov_adjust))),
    by = pm_eq_by(model, parts, by, covariate, at, weights, conf_level, df_method, vcov_adjust, missing(vcov_adjust),
                  max_lines),
    if (notation == "effects") pm_eq_effects(parts, symbols) else pm_eq_regression(parts))
  # the printed equation must give the fitted values: more digits when rounding would not (pm_eq_digits())
  shown <- if (type == "model") digits else pm_eq_digits(out$check %||% list(pm_eq_check_fitted(parts)), digits)
  out$check <- NULL
  dtxt <- paste0(shown, " significant digits", if (shown > digits) paste0(
    " (", digits, " would not reproduce the fitted values: a covariate far from 0, whose powers or products cancel; ",
    "centring it gives shorter coefficients)"))
  out$notes <- c(gsub("{digits} significant digits", dtxt, out$notes, fixed = TRUE),
                 pm_eq_bayes_note(parts, type != "model"), if (type != "model") parts$fitted_notes)
  res <- structure(c(out, list(type = type, notation = if (type == "model") notation else "regression",
                               digits = shown, parts = parts)), class = "pm_equation")
  # the fit's health (separation, singular covariance, aliasing): advice on the numbers, as every front end
  if (type != "model" && is.null(parts$bayes)) {
    res <- do.call(pm_add_advice, c(list(res), tryCatch(pm_health_advice(model), error = function(e) list())))
  }
  res
}

## The fixed part of a fitted equation as values and coefficients (X and b), for pm_eq_digits(); NULL when they do
## not match (several linear predictors, aliased columns are left out).
pm_eq_check_fitted <- function(parts) {
  X <- parts$X
  b <- parts$coef
  if (is.null(X) || is.null(names(b)) || !all(colnames(X) %in% names(b))) return(NULL)
  b <- b[colnames(X)]
  ok <- is.finite(b)
  list(E = X[, ok, drop = FALSE], b = unname(b[ok]))
}

## The significant digits that make a printed equation give its fitted values: the smallest d >= 'digits' with
## max |E (signif(b, d) - b)| <= 0.5 * 10^(2 - digits) * max |E b| over each check's points (E: the values of the
## terms, b: their coefficients), i.e. the rounded equation gives the values to 'digits' - 1 significant digits.
## Without cancellation (terms of the size of the predictor) 'digits' always do; a covariate far from 0 (year, with
## year^2) needs more.
pm_eq_digits <- function(checks, digits) {
  need <- digits
  for (ch in Filter(Negate(is.null), checks)) {
    E <- as.matrix(ch$E)
    b <- ch$b
    ok <- is.finite(b)
    if (!any(ok) || !nrow(E)) next
    E <- E[, ok, drop = FALSE]
    b <- b[ok]
    tol <- max(0.5 * 10^(2 - digits) * max(abs(E %*% b)), 1e-12 * max(abs(E) %*% abs(b)))
    while (need < 15 && max(abs(E %*% (signif(b, need) - b))) > tol) need <- need + 1
  }
  need
}

pm_eq_response <- function(tt) {
  v <- as.list(attr(tt, "variables"))[-1]
  r <- attr(tt, "response")
  if (!isTRUE(r > 0)) stop("The model has no response.", call. = FALSE)
  list(label = deparse1(v[[r]]), expr = v[[r]])
}

## The offsets of a fit: those of the formula and the 'offset' argument of its call; its prior weights: the call's
## 'weights' argument as text (NULL without).
pm_eq_offsets <- function(tt, call) {
  c(pm_eq_formula_offsets(tt), if (!is.null(call$offset)) deparse1(call$offset))
}
pm_eq_weights <- function(call) if (!is.null(call$weights)) deparse1(call$weights)

pm_eq_formula_offsets <- function(tt) {
  o <- attr(tt, "offset")
  if (is.null(o)) return(character(0))
  v <- as.list(attr(tt, "variables"))[-1]
  vapply(o, function(i) deparse1(v[[i]][[2]]), "")
}

## The fixed terms: each term's factors and covariates (by the model frame's columns), the intercept, the levels.
pm_eq_fixed <- function(tt, mf) {
  fac <- attr(tt, "factors")
  labs <- attr(tt, "term.labels")
  vars <- rownames(fac)
  kind <- vapply(vars, function(v) {
    x <- mf[[v]]
    if (pm_is_factor(x)) "factor" else "covariate"
  }, "")
  r <- attr(tt, "response")
  if (isTRUE(r > 0)) kind[r] <- "response"                    # (an ordinal or categorical response is no factor here)
  levs <- lapply(vars[kind == "factor"], function(v) {
    x <- mf[[v]]
    if (is.factor(x)) levels(droplevels(x)) else sort(unique(as.character(x)))
  })
  names(levs) <- vars[kind == "factor"]
  terms <- lapply(labs, function(l) {
    p <- vars[fac[, l] > 0]
    list(label = l, factors = p[kind[p] == "factor"], covs = p[kind[p] == "covariate"])
  })
  list(terms = terms, intercept = attr(tt, "intercept") == 1, levels = levs,
       ncol = vapply(vars, function(v) NCOL(mf[[v]]), 1))
}

## ----- effects notation -----------------------------------------------------------------------------------------

pm_eq_reserved <- c("mu", "beta", "epsilon", "eta", "sigma", "rho", "pi", "phi", "lambda", "theta", "delta", "xi")
pm_eq_letters <- c("alpha", "gamma", "tau", "kappa", "nu", "omega", "zeta", "psi", "chi", "iota", "upsilon")

## Index letters and effect symbols of the factors (fixed terms, then grouping factors of random terms).
pm_eq_index <- function(parts, symbols, skip_i = FALSE) {
  fx <- unique(unlist(lapply(parts$fixed$terms, `[[`, "factors")))
  rg <- unique(unlist(lapply(parts$random, `[[`, "factors")))
  f <- unique(c(fx, rg))
  idx <- c(if (!skip_i) "i", "j", "k", "l", "m", "n", "p", "q", "r", "s", "t")
  if (length(f) >= length(idx)) stop("pm_equation() writes models with at most ", length(idx) - 1, " factors.",
                                     call. = FALSE)
  id <- stats::setNames(idx[seq_along(f)], f)
  if (!is.null(symbols)) {
    if (is.null(names(symbols)) || !all(names(symbols) %in% fx)) {
      stop("'symbols' must be named by factors of the fixed terms: ", paste(fx, collapse = ", "), ".", call. = FALSE)
    }
    bad <- symbols[symbols %in% c(pm_eq_reserved, "e", "f", "u", "v", "w", idx)]
    if (length(bad)) stop("The symbol(s) ", paste(bad, collapse = ", "), " are reserved for other parts of the ",
                          "equation.", call. = FALSE)
  }
  free <- setdiff(pm_eq_letters, symbols)
  sym <- stats::setNames(character(length(fx)), fx)
  for (v in fx) {
    sym[v] <- if (v %in% names(symbols)) symbols[[v]] else free[1]
    free <- setdiff(free, sym[v])
  }
  # the observations: every factor's index, and one more for replicates (or the only index of a regression)
  key <- if (length(f)) do.call(paste, c(lapply(parts$data[f], as.character), sep = "\r")) else NULL
  rep <- !length(f) || anyDuplicated(key) > 0
  obs <- paste0(paste(id, collapse = ""), if (rep) idx[length(f) + 1])
  list(id = id, sym = sym, obs = obs, rep = if (rep) idx[length(f) + 1], n = nrow(parts$data))
}

## The symbol of a fixed term (effects notation) and the covariates it multiplies.
pm_eq_term_nodes <- function(tm, fixed, ix, beta_sub) {
  mains <- vapply(fixed$terms, function(t) if (length(t$factors) == 1 && !length(t$covs)) t$factors else "", "")
  f <- tm$factors
  covs <- lapply(tm$covs, pm_eq_var, sub = ix$obs)
  if (length(tm$covs)) {
    # a slope: beta (with its number when there are several), by the levels of the term's factors
    b <- beta_sub[[paste(tm$covs, collapse = ":")]]
    s <- pm_eq_sym(c(ix$sym[f], "beta"), sub = paste(ix$id[f], collapse = ""), part_sub = c(rep("", length(f)), b))
    return(do.call(pm_eq_term, c(list(s), covs)))
  }
  nested <- f[!f %in% mains]
  outer <- setdiff(f, nested)
  if (length(nested) && length(outer)) {
    s <- pm_eq_sym(ix$sym[nested], sub = paste0(paste(ix$id[nested], collapse = ""), "(",
                                                paste(ix$id[outer], collapse = ""), ")"))
  } else {
    s <- pm_eq_sym(ix$sym[f], sub = paste(ix$id[f], collapse = ""))
  }
  pm_eq_term(s)
}

## The mean of the response of a glm (a symbol) and the left side (its link).
pm_eq_glm_mean <- function(fam, sub, hat = FALSE) {
  nm <- switch(fam$family, poisson = , quasipoisson = , nbinom1 = , nbinom2 = "lambda", binomial = ,
               quasibinomial = "pi", "m")
  pm_eq_sym(nm, sub = sub, hat = hat)
}

pm_eq_link_lhs <- function(parts, sub, hat = FALSE) {
  if (!is.null(parts$kind)) return(pm_eq_cat_lhs(parts, sub, hat))           # (R/equation-categorical.R)
  fam <- parts$family
  if (is.null(fam)) return(pm_eq_var(parts$response$label, sub, hat = hat))
  lk <- switch(fam$link, "1/mu^2" = "inverse2", fam$link)
  pm_eq_fun(lk, pm_eq_glm_mean(fam, sub, hat))
}

## The distribution of the response (glm) or of the error (normal), as lines and 'where' sentences.
pm_eq_dist_lines <- function(parts, sub) {
  if (!is.null(parts$kind)) return(pm_eq_cat_dist(parts, sub))
  fam <- parts$family
  w <- parts$weights
  dsub <- if (!is.null(parts$lp_disp)) sub else ""             # (a dispersion model: one per observation)
  if (is.null(fam)) {
    rs <- pm_eq_resid_struct(parts, sub)
    if (!is.null(rs$lines)) return(rs)                                   # (dwreml: R/equation-dwreml.R)
    s2 <- if (isTRUE(rs$replace)) rs$var else pm_eq_sym("sigma", dsub, sup = "2")
    v <- if (is.null(w)) s2 else pm_eq_prod(s2, pm_eq_txt("/"), pm_eq_var(w, sub))
    if (!is.null(rs$var) && !isTRUE(rs$replace)) v <- pm_eq_prod(v, rs$var)
    cor <- !is.null(parts$residual$cor) || !is.null(parts$residual$mmrm)
    return(list(lines = list(pm_eq_line(pm_eq_sym("epsilon", sub), list(pm_eq_term(pm_eq_dist("N", list(pm_eq_num(0), v)))),
                                        "~")),
                where = c(list(list(pm_eq_sym("epsilon", sub), if (cor) ": the errors" else ": independent errors",
                                    if (!is.null(w)) paste0(" with variance inversely proportional to the weights ", w),
                                    if (length(parts$random)) "; random effects and errors are independent", ".")),
                          rs$where)))
  }
  m <- pm_eq_glm_mean(fam, sub)
  y <- pm_eq_var(parts$response$label, sub)
  phi <- pm_eq_disp_sym(fam, dsub)
  xi <- pm_eq_sym("xi")
  e <- parts$response$expr
  d <- switch(fam$family,
    poisson = list(y, pm_eq_dist("Poisson", list(m)), NULL),
    quasipoisson = list(y, pm_eq_dist("quasi-Poisson", list(m, phi)),
                        list("quasi-Poisson: mean ", m, " and variance ", phi, " times the mean.")),
    binomial = , quasibinomial = {
      q <- fam$family == "quasibinomial"
      fn <- if (q) "quasi-binomial" else "Binomial"
      if (is.call(e) && identical(e[[1]], as.name("cbind")) && length(e) == 3) {
        s <- deparse1(e[[2]]); f <- e[[3]]
        # the number of trials: n when the failures are written n - s, else s + f
        n <- if (is.call(f) && identical(f[[1]], as.name("-")) && length(f) == 3 && identical(f[[3]], e[[2]]))
          pm_eq_var(deparse1(f[[2]]), sub) else pm_eq_var(paste(s, "+", deparse1(f)), sub)
        list(pm_eq_var(s, sub), pm_eq_dist(fn, c(list(n, m), if (q) list(phi))),
             c(list(m, paste0(": the probability of a success (counted in ", s, ")"), if (q) "; " else "."),
               if (q) list("quasi-binomial: variance ", phi, " times the binomial variance.")))
      } else if (!is.null(parts$trials)) {                         # (brms: y | trials(n))
        list(y, pm_eq_dist(fn, list(pm_eq_var(parts$trials, sub), m)), NULL)
      } else if (!is.null(w)) {
        list(pm_eq_prod(pm_eq_var(w, sub), y), pm_eq_dist(fn, c(list(pm_eq_var(w, sub), m), if (q) list(phi))),
             list(y, ": the proportion of successes out of ", pm_eq_var(w, sub), " (the prior weights)."))
      } else {
        ev <- pm_eq_event(parts)
        list(y, pm_eq_dist(if (q) "quasi-Bernoulli" else "Bernoulli", c(list(m), if (q) list(phi))),
             if (!is.null(ev)) list(m, paste0(": the probability that ", parts$response$label, " ", ev, ".")))
      }
    },
    Gamma = list(y, pm_eq_dist("Gamma", list(m, phi)), list("Gamma: mean ", m, " and variance ", phi, " ",
                                                             pm_eq_sym("m", sub, sup = "2"), ".")),
    inverse.gaussian = list(y, pm_eq_dist("IG", list(m, phi)), list("IG: inverse Gaussian, mean ", m, " and variance ",
                                                                   phi, " ", pm_eq_sym("m", sub, sup = "3"), ".")),
    nbinom2 = list(y, pm_eq_dist("NB", list(m, phi)), list("NB: mean ", m, " and variance ", m, " + ",
                                                           pm_eq_sym("lambda", sub, sup = "2"), "/", phi, ".")),
    nbinom1 = list(y, pm_eq_dist("NB1", list(m, phi)), list("NB1: mean ", m, " and variance ", m, "(1 + ", phi,
                                                            ").")),
    beta = list(y, pm_eq_dist("Beta", list(m, phi)), list("Beta: mean ", m, " and variance ", m, "(1 - ", m,
                                                          ")/(1 + ", phi, ") (", phi, ": the precision).")),
    tweedie = list(y, pm_eq_dist("Tweedie", list(m, phi, xi)), list("Tweedie: mean ", m, " and variance ", phi, " ",
                                                                    pm_eq_sym("m", sub, sup = "xi"), " (", xi,
                                                                    ": the power).")),
    gaussian = list(y, pm_eq_dist("N", list(m, pm_eq_sym("sigma", dsub, sup = "2"))), NULL))
  if (!is.null(parts$lp_zi)) {
    d[[3]] <- c(list(pm_eq_sym("p", sub), ": the probability that the response is a structural zero (zero ",
                     "inflation): it is 0 with probability ", pm_eq_sym("p", sub), ", else it follows ",
                     d[[2]]$f, ". "), d[[3]])
  }
  lt <- parts$latent
  where <- c(list(list(if (!is.null(lt)) paste0("Given ", if (length(parts$random)) "the random effects and ",
                                                 "the latent residuals, the responses are independent") else
    if (length(parts$random)) "Given the random effects, the responses are independent" else
    "The responses are independent", if (!is.null(w) && !fam$family %in% c("binomial", "quasibinomial"))
    paste0("; the variance is divided by the prior weights ", w), ".")), if (!is.null(d[[3]])) list(d[[3]]))
  lines <- list(pm_eq_line(d[[1]], list(pm_eq_term(d[[2]])), "~"))
  if (!is.null(lt)) {
    # (MCMCglmm: the residual 'units' on the latent scale, inside the link)
    lines <- c(list(pm_eq_line(pm_eq_sym("epsilon", sub), list(pm_eq_term(pm_eq_dist("N", list(
      pm_eq_num(0), pm_eq_sym("sigma", "e", sup = "2"))))), "~")), lines)
    where <- c(list(list(pm_eq_sym("epsilon", sub), ": the latent residuals (MCMCglmm's units), independent, added ",
                         "to the linear predictor (overdispersion on the link scale)",
                         if (isTRUE(lt$fixed)) paste0("; their variance is fixed by the prior") else "",
                         if (length(parts$random)) "; random effects and residuals are independent", ".")), where)
  }
  list(lines = lines, where = where)
}

## The event whose probability a binary response models, as text ("= yes", "is not low", "= 1"): a factor's levels
## after the first (glm, MCMCglmm categorical), TRUE, or 1; NULL when the response is not in the data.
pm_eq_event <- function(parts) {
  v <- parts$data[[parts$response$label]]
  if (is.null(v)) return(NULL)
  if (is.factor(v) || is.character(v)) {
    l <- levels(droplevels(factor(v)))
    return(if (length(l) == 2) paste0("= ", l[2]) else paste0("is not ", l[1]))
  }
  if (is.logical(v)) "is TRUE" else "= 1"
}

## The levels a factor index runs over, as a 'where' sentence.
pm_eq_where_index <- function(ix, parts) {
  lev <- c(parts$fixed$levels, parts$levels_random)
  s <- lapply(names(ix$id), function(f) {
    l <- lev[[f]]
    shown <- if (length(l) > 6) c(utils::head(l, 5), "...", utils::tail(l, 1)) else l
    list(pm_eq_sym(ix$id[[f]]), paste0(" = 1, ..., ", length(l), ": the levels of ", f, " (",
                                       paste(shown, collapse = ", "), ")."))
  })
  m <- parts$residual$mmrm
  if (!is.null(ix$rep) && !is.null(m)) {
    s <- c(s, list(list(pm_eq_sym(ix$rep), paste0(": the observations (a subject of ", m$subject, " at a visit of ",
                                                  m$visit, ")", if (length(ix$id) == 1) " of each level." else
                                                    if (length(ix$id)) " of each combination." else "."))))
  } else if (!is.null(ix$rep)) {
    s <- c(s, list(list(pm_eq_sym(ix$rep), if (length(ix$id) == 1) ": the replicates of each level." else
      if (length(ix$id)) ": the replicates of each combination." else
      paste0(" = 1, ..., ", ix$n, ": the observations."))))
  }
  s
}

## The name of a contrast matrix that equals one of R's (lme stores the matrices), else "a user contrast matrix".
pm_eq_contrast_name <- function(k) {
  k <- unname(as.matrix(k))
  for (nm in c("contr.treatment", "contr.SAS", "contr.sum", "contr.helmert", "contr.poly")) {
    m <- unname(get(nm, mode = "function")(nrow(k)))
    if (identical(dim(m), dim(k)) && max(abs(m - k)) < 1e-10) return(nm)
  }
  "a user contrast matrix"
}

## The contrasts that identify the effects, as a note.
pm_eq_contrast_note <- function(parts) {
  f <- names(parts$fixed$levels)
  if (!length(f)) return(NULL)
  full <- pm_eq_full_coding(parts, f)
  cn <- vapply(f, function(v) {
    k <- parts$contrasts[[v]]
    if (full[[v]]) "indicators" else if (is.null(k)) "contr.treatment" else if (is.character(k)) k else
      pm_eq_contrast_name(k)
  }, "")
  txt <- vapply(unique(cn), function(k) paste0(paste(f[cn == k], collapse = ", "), ": ",
                                               switch(k, indicators = "an indicator for every level (no reference level)",
                                                      contr.treatment = "contr.treatment (the first level's effects are 0)",
                                                      contr.SAS = "contr.SAS (the last level's effects are 0)",
                                                      contr.sum = "contr.sum (the effects sum to 0)", k)), "")
  paste0("The effects are identified by the contrasts of the fit: ", paste(txt, collapse = "; "), ".")
}

## Is each factor coded by an indicator for every level in all its terms (no contrast)? R does so for a factor whose
## marginal term is absent (A:B without B, entry 2 of the terms' factor table) and for the first factor of a model
## without intercept (its term has a column per level).
pm_eq_full_coding <- function(parts, f) {
  fm <- attr(parts$terms, "factors")
  tl <- attr(parts$terms, "term.labels")
  asg <- attr(parts$X, "assign")
  vapply(f, function(v) {
    if (is.null(fm) || !v %in% rownames(fm)) return(FALSE)
    labs <- colnames(fm)[fm[v, ] > 0]
    length(labs) > 0 && all(vapply(labs, function(l) fm[v, l] == 2 ||
                                     (l == v && !is.null(asg) && sum(asg == match(l, tl)) == length(parts$fixed$levels[[v]])),
                                   TRUE))
  }, TRUE)
}

## The residual variance function (a factor of sigma^2) and correlation of lme and gls fits, with 'where' sentences.
## The dispersion parameter of a family (as sigma() of the fit gives it): theta (NB2), sigma (normal), else phi.
pm_eq_disp_sym <- function(fam, sub = "", hat = FALSE) {
  pm_eq_sym(if (is.null(fam) || fam$family == "gaussian") "sigma" else if (fam$family == "nbinom2") "theta" else "phi",
            sub, hat = hat)
}

## The extra linear predictors of a glmmTMB fit: zero inflation (logit of the probability of a structural zero) and
## the dispersion model (log of the dispersion parameter), in regression notation (coefficients beta^zi, beta^disp).
pm_eq_extra_lp <- function(parts, sub, fitted) {
  out <- list(lines = list(), where = list(), ind = FALSE)
  add <- function(p, lhs, sup, what) {
    rhs <- pm_eq_lp_rhs(p, sub, fitted, sup)
    out$lines <<- c(out$lines, list(pm_eq_line(lhs, rhs)))
    out$ind <<- out$ind || attr(rhs, "ind")
    if (!fitted) out$where <<- c(out$where, list(list(pm_eq_sym("beta", sup = sup), what)))
  }
  if (!is.null(parts$lp_zi)) add(parts$lp_zi, pm_eq_fun("logit", pm_eq_sym("p", sub, hat = fitted)), "zi",
                              ": the coefficients of the zero-inflation part.")
  if (isTRUE(parts$lp_disp$shape)) {
    # a Gamma dispersion model of glmmTMB is of the shape nu = 1/phi
    add(parts$lp_disp, pm_eq_fun("log", pm_eq_sym("nu", sub, hat = fitted)), "disp",
        ": the coefficients of the dispersion model.")
    out$where <- c(out$where, list(list(pm_eq_sym("nu", sub), " = 1/", pm_eq_sym("phi", sub),
                                        ": the shape of the gamma distribution (", pm_eq_sym("phi", sub),
                                        " its dispersion).")))
  } else if (!is.null(parts$lp_disp)) {
    add(parts$lp_disp, pm_eq_fun(parts$lp_disp$link %||% "log", pm_eq_disp_sym(parts$family, sub, hat = fitted)),
        "disp", ": the coefficients of the dispersion model.")
  }
  out
}

pm_eq_resid_struct <- function(parts, sub) {
  r <- parts$residual
  if (!is.null(r$mmrm)) return(pm_eq_mmrm_struct(r$mmrm))
  if (!is.null(r$struct)) return(pm_eq_struct_resid(r$struct, sub, length(parts$random) > 0))
  out <- list(var = NULL, where = list())
  rhs_of <- function(f) trimws(sub("^~", "", f))
  if (!is.null(r$var)) {
    f <- rhs_of(r$var$form)
    g <- if (grepl("|", f, fixed = TRUE)) trimws(sub("^.*\\|", "", f)) else ""
    v <- trimws(sub("\\|.*$", "", f))
    if (r$var$type != "varIdent" && nzchar(g)) {
      stop("pm_equation() does not write a ", r$var$type, " with strata (| ", g, ") yet.", call. = FALSE)
    }
    vx <- if (v %in% c("fitted(.)", "fitted(.) ")) pm_eq_sym("m", sub) else pm_eq_var(v, sub)
    delta <- pm_eq_sym("delta")
    switch(r$var$type,
      varIdent = {
        out$var <- pm_eq_sym("delta", "s", sup = "2")
        out$where <- list(list(pm_eq_sym("s"), paste0(": the level of ", g, " of the observation; "),
                               pm_eq_sym("delta", "s"), paste0(": the ratio of the error SD at level s to that at ",
                                                              names(r$var$est)[1], " (where it is 1).")))
      },
      varPower = {
        out$var <- list(k = "pow", base = vx, exp = pm_eq_prod(pm_eq_num(2), delta), abs = TRUE)
        out$where <- list(list("The error variance is a power of ", if (v == "fitted(.)") "the fitted mean " else
          paste0("|", v, "| "), "(", delta, ": the power parameter)."))
      },
      varExp = {
        out$var <- pm_eq_fun("exp", pm_eq_prod(pm_eq_num(2), delta, vx))
        out$where <- list(list("The error variance grows exponentially in ", v, " (", delta, ")."))
      },
      varFixed = {
        out$var <- vx
        out$where <- list(list("The error variance is proportional to ", v, "."))
      })
  }
  if (!is.null(r$cor)) {
    f <- rhs_of(r$cor$form)
    g <- if (grepl("|", f, fixed = TRUE)) trimws(sub("^.*\\|", "", f)) else ""
    v <- trimws(sub("\\|.*$", "", f))
    within <- if (nzchar(g)) paste0("Within each level of ", g, ", ") else ""
    pos <- if (v %in% c("1", "")) "the positions of the observations" else paste0("the values of ", v)
    out$where <- c(out$where, list(switch(r$cor$type,
      corAR1 = list(within, "the errors are correlated as AR(1): ", pm_eq_sym("rho", sup = "|t - s|"),
                    paste0(" between observations t and s, ", pos, ".")),
      corCAR1 = list(within, "the errors are correlated as a continuous AR(1): ", pm_eq_sym("rho", sup = "|t - s|"),
                     paste0(" between observations at t and s, ", pos, ".")),
      corCompSymm = list(within, "any two errors have correlation ", pm_eq_sym("rho"), " (compound symmetry)."),
      corSymm = list(within, "the errors have an unstructured correlation matrix (one correlation ",
                     pm_eq_sym("rho", "ts"), " for each pair of positions t and s)."))),
      if (nzchar(g)) list(list(paste0("Errors of different levels of ", g, " are independent."))))
  }
  out
}

## The random terms: symbols on the right side, their distributions and what they are. 'gsub' the subscript of a
## group from its factors' indices; regression notation writes the group of observation i as k[i].
pm_eq_random_part <- function(parts, ix, regression = FALSE) {
  rsym <- c("u", "v", "w", "a", "b", "c", "d", "g", "h")
  if (length(parts$random) > length(rsym)) stop("pm_equation() writes at most ", length(rsym), " random terms.",
                                                call. = FALSE)
  rhs <- list(); lines <- list(); where <- list()
  for (k in seq_along(parts$random)) {
    r <- parts$random[[k]]
    idx <- ix$id[r$factors]
    gs <- if (isTRUE(r$obs)) (if (regression) "i" else ix$obs) else                          # (units: one per plot)
      paste0(paste(idx[order(match(idx, ix$id))], collapse = ""), if (regression) "[i]")
    eff <- r$effects
    num <- if (length(eff) == 1) "" else if (eff[1] == "(Intercept)") as.character(seq_along(eff) - 1) else
      as.character(seq_along(eff))
    syms <- lapply(seq_along(eff), function(e) pm_eq_sym(rsym[k], gs, part_sub = num[e]))
    for (e in seq_along(eff)) {
      rhs <- c(rhs, list(if (eff[e] == "(Intercept)") pm_eq_term(syms[[e]]) else
        pm_eq_term(syms[[e]], pm_eq_var(eff[e], if (regression) "i" else ix$obs))))
    }
    lab <- function(e) if (eff[e] == "(Intercept)") r$group else paste0(r$group, ": ", eff[e])
    s2 <- function(e) pm_eq_sym("sigma", lab(e), sup = "2", subtext = TRUE)
    if (r$cov == "structured") {
      index <- if (regression) paste0(ix$id, "[i]") else ix$id
      s <- pm_eq_struct_random(r, syms[[1]], pm_eq_mat(rsym[k]), stats::setNames(index, names(ix$id)))
      lines <- c(lines, list(s$line))
      where <- c(where, s$where)
    } else if (r$cov %in% c("single", "independent", "identity")) {
      for (e in seq_along(eff)) {
        lines <- c(lines, list(pm_eq_line(syms[[e]], list(pm_eq_term(pm_eq_dist("N", list(pm_eq_num(0),
          if (r$cov == "identity") pm_eq_sym("sigma", r$group, sup = "2", subtext = TRUE) else s2(e))))), "~")))
      }
    } else {
      lines <- c(lines, list(pm_eq_line(pm_eq_vec(syms), list(pm_eq_term(pm_eq_dist("N", list(pm_eq_num(0),
        pm_eq_sym("Sigma", r$group, subtext = TRUE))))), "~")))
      where <- c(where, list(list(pm_eq_sym("Sigma", r$group, subtext = TRUE), paste0(": the ", length(eff), " x ",
        length(eff), " ", switch(r$cov, "compound symmetry" = "compound-symmetry",
                                 "heterogeneous compound symmetry" = "compound-symmetry (one correlation, own variances)",
                                 "unstructured"),
        " covariance matrix of the random effects of ", r$group, "."))))
    }
    what <- if (isTRUE(parts$strata)) paste0(": the effects of the stratum ", r$group) else
      if (length(eff) == 1 && eff != "(Intercept)") paste0(": the random slopes of ", eff, " for ",
                                                                             r$by %||% r$group) else
        paste0(": the random ", if (length(eff) == 1) "effects" else if (eff[1] == "(Intercept)")
          "intercepts and slopes" else "slopes", " of ", r$group)
    where <- c(where, list(c(unlist(lapply(seq_along(syms), function(e) c(list(syms[[e]]), if (e < length(syms))
      list(", "))), recursive = FALSE), list(paste0(what, if (length(eff) > 1 && eff[1] == "(Intercept)")
        paste0(" (slopes of ", paste(eff[-1], collapse = ", "), ")"), if (r$cov == "structured") "." else
          ", independent between levels.")))))
  }
  if (isTRUE(parts$strata)) {
    where <- c(where, list(list(paste0("The strata of Error() (", paste(vapply(parts$random, `[[`, "", "group"),
                                                                         collapse = ", "),
                                       ") are analysed by strata, as in Genstat: their variances come from the ",
                                       "stratum mean squares."))))
  }
  list(rhs = rhs, lines = lines, where = where)
}

pm_eq_effects <- function(parts, symbols) {
  ix <- pm_eq_index(parts, symbols)
  fx <- parts$fixed
  combos <- unique(vapply(Filter(function(t) length(t$covs) > 0, fx$terms), function(t) paste(t$covs, collapse = ":"), ""))
  beta_sub <- stats::setNames(as.list(if (length(combos) > 1) as.character(seq_along(combos)) else rep("", length(combos))),
                              combos)
  rhs <- c(if (fx$intercept) list(pm_eq_term(pm_eq_sym("mu"))),
           lapply(fx$terms, pm_eq_term_nodes, fixed = fx, ix = ix, beta_sub = beta_sub),
           lapply(parts$offsets, function(o) pm_eq_term(pm_eq_var(o, ix$obs))),
           pm_eq_smooth_rhs(parts, ix$obs, ix))
  rp <- pm_eq_random_part(parts, ix)
  rhs <- c(rhs, rp$rhs)
  if (!is.null(parts$kind)) rhs <- pm_eq_cat_rhs(parts, rhs, ix$obs)
  normal <- is.null(parts$family)
  if (normal || !is.null(parts$latent)) rhs <- c(rhs, list(pm_eq_term(pm_eq_sym("epsilon", ix$obs))))
  dl <- pm_eq_dist_lines(parts, ix$obs)
  ex <- pm_eq_extra_lp(parts, ix$obs, FALSE)
  dl$lines <- c(rp$lines, dl$lines, ex$lines)
  dl$where <- c(rp$where, dl$where, ex$where)
  # what each symbol stands for
  syms <- c(if (fx$intercept) list(list(rhs[[1]]$nodes[[1]], ": the overall constant")),
            lapply(seq_along(fx$terms), function(i) {
              t <- fx$terms[[i]]
              nd <- rhs[[i + fx$intercept + isTRUE(parts$kind %in% c("ordinal", "cox"))]]$nodes[[1]]
              list(nd, if (length(t$covs)) {
                # (a deviation only when a term of the same covariates with fewer factors, the common slope, is in)
                marg <- any(vapply(fx$terms, function(u) setequal(u$covs, t$covs) &&
                                     length(u$factors) < length(t$factors) && all(u$factors %in% t$factors), TRUE))
                if (length(t$factors)) paste0(if (marg) ": the deviation of the slope of " else ": the slope of ",
                                              paste(t$covs, collapse = ":"), " for each level of ",
                                              paste(t$factors, collapse = ":")) else
                  paste0(": the slope of ", paste(t$covs, collapse = ":"))
              } else
                if (length(t$factors) == 1) paste0(": the effect of ", t$label) else {
                  mains <- vapply(fx$terms, function(u) if (length(u$factors) == 1 && !length(u$covs)) u$factors else "", "")
                  inner <- t$factors[!t$factors %in% mains]
                  outer <- setdiff(t$factors, inner)
                  if (length(inner) && length(outer)) paste0(": the effect of ", paste(inner, collapse = ":"),
                                                             " within ", paste(outer, collapse = ":")) else
                    paste0(": the interaction of ", paste(t$factors, collapse = " and "))
                })
            }))
  where <- c(pm_eq_where_index(ix, parts), list(unlist(lapply(seq_along(syms), function(i)
    c(syms[[i]], if (i < length(syms)) "; " else ".")), recursive = FALSE)), pm_eq_smooth_where(parts), dl$where)
  notes <- c(pm_eq_contrast_note(parts), pm_eq_basis_note(parts),
             if (length(parts$offsets)) paste0("Offset (coefficient 1): ", paste(parts$offsets, collapse = ", "), "."))
  list(lines = c(list(pm_eq_line(pm_eq_link_lhs(parts, ix$obs), rhs)), dl$lines), where = where, notes = notes)
}

## Covariates with several columns (poly(), ns(), bs()): their terms stand for several coefficients.
pm_eq_basis_note <- function(parts) {
  nc <- parts$fixed$ncol
  m <- names(nc)[nc > 1 & !names(nc) %in% parts$response$label]
  if (length(m)) paste0("A term in ", paste(m, collapse = ", "), " stands for its ", paste(nc[m], collapse = ", "),
                        " columns, each with its own coefficient.")
}

## ----- regression notation and the fitted equation -------------------------------------------------------------

## The columns of the model matrix as nodes: indicators [f = b] for levels of factors coded by indicators
## (treatment contrasts, or all levels where the fit uses no contrast), else the column's name (with a note);
## covariates as variables. 'sub' the observation subscript ("" in fitted equations).
pm_eq_columns <- function(parts, sub) {
  X <- parts$X
  asg <- attr(X, "assign")
  fx <- parts$fixed
  other <- character(0)
  nodes <- lapply(seq_len(ncol(X)), function(j) {
    if (asg[j] == 0) return(list())
    tm <- fx$terms[[asg[j]]]
    pieces <- strsplit(colnames(X)[j], ":", fixed = TRUE)[[1]]
    if (length(pieces) != length(tm$factors) + length(tm$covs)) pieces <- colnames(X)[j]
    lapply(pieces, function(p) {
      cv <- tm$covs[startsWith(p, tm$covs)]
      fv <- tm$factors[startsWith(p, tm$factors)]
      if (length(cv) && (p %in% tm$covs || !length(fv))) return(pm_eq_var(p, sub))
      if (!length(fv)) return(pm_eq_var(p, sub))
      f <- fv[which.max(nchar(fv))]
      lev <- substring(p, nchar(f) + 1)
      cols <- colnames(X)[asg == asg[j]]
      nfc <- length(unique(vapply(strsplit(cols, ":", fixed = TRUE), function(z) {
        z[startsWith(z, f)][1]
      }, "")))
      ind <- pm_eq_indicator_coding(parts$contrasts[[f]], length(fx$levels[[f]])) || nfc == length(fx$levels[[f]])
      if (ind && lev %in% fx$levels[[f]]) return(pm_eq_ind(f, lev, sub))
      other <<- c(other, f)
      pm_eq_var(p, sub)
    })
  })
  attr(nodes, "other") <- unique(other)
  nodes
}

## Does a contrast code levels by indicators (treatment, SAS)?
pm_eq_indicator_coding <- function(k, nl) {
  if (is.null(k)) k <- "contr.treatment"
  m <- tryCatch(if (is.character(k)) get(k, mode = "function")(nl) else as.matrix(k), error = function(e) NULL)
  !is.null(m) && all(m %in% c(0, 1)) && all(colSums(m) == 1)
}

## The right side of a linear predictor in regression notation: one term per estimated coefficient (a number when
## fitted, else beta_k with superscript 'sup'), times its columns; attr "k" the number of coefficients, "other" the
## factors named by their contrast columns. 'p' has X (with "assign"), fixed, coef and contrasts.
pm_eq_lp_rhs <- function(p, sub, fitted, sup = "", start = 0) {
  b <- p$coef
  cn <- pm_eq_columns(p, sub)
  k <- start
  rhs <- lapply(which(!is.na(b)), function(j) {
    co <- if (fitted) pm_eq_num(b[[j]]) else {
      s <- pm_eq_sym("beta", part_sub = as.character(k), sup = sup)
      k <<- k + 1
      s
    }
    do.call(pm_eq_term, c(list(co), cn[[j]]))
  })
  structure(rhs, k = sum(!is.na(b)), other = attr(cn, "other"),
            ind = any(vapply(unlist(cn, recursive = FALSE), function(n) n$k == "ind", logical(1))))
}

pm_eq_regression <- function(parts, fitted = FALSE) {
  b <- parts$coef
  keep <- !is.na(b)
  if (fitted && isTRUE(parts$kind %in% c("ordinal", "multinom"))) return(pm_eq_cat_fitted(parts))
  sub <- if (fitted) "" else "i"
  k0 <- if (isTRUE(parts$kind %in% c("ordinal", "cox"))) 1 else 0             # (no intercept)
  cs <- if (identical(parts$kind, "multinom")) "c" else ""                     # (multinomial: per class c)
  rhs <- pm_eq_lp_rhs(parts, sub, fitted, start = k0)
  k <- attr(rhs, "k")
  ind <- attr(rhs, "ind")
  other <- attr(rhs, "other")
  rhs <- c(rhs, lapply(parts$offsets, function(o) pm_eq_term(pm_eq_var(o, sub))),
           pm_eq_smooth_rhs(parts, sub, fitted = fitted))
  rix <- if (!fitted && length(parts$random)) pm_eq_index(parts, NULL, skip_i = TRUE)
  rp <- if (!is.null(rix)) pm_eq_random_part(parts, rix, regression = TRUE)
  rhs <- c(rhs, rp$rhs)
  if (!is.null(parts$kind) && !fitted) rhs <- pm_eq_cat_rhs(parts, rhs, sub)
  normal <- is.null(parts$family)
  if ((normal || !is.null(parts$latent)) && !fitted) rhs <- c(rhs, list(pm_eq_term(pm_eq_sym("epsilon", sub))))
  lhs <- pm_eq_link_lhs(parts, sub, hat = fitted)
  notes <- c(if (length(other)) paste0("Columns named for ", paste(other, collapse = ", "), " are those of ",
                                       if (length(other) > 1) "their" else "its",
                                       " contrasts (not indicators of levels): see the fit's contrasts."),
             if (any(!keep)) paste0("Aliased coefficients (NA in the fit) left out: ",
                                    paste(names(b)[!keep], collapse = ", "), "."),
             if (length(parts$offsets)) paste0("Offset (coefficient 1): ", paste(parts$offsets, collapse = ", "), "."),
             pm_eq_basis_note(parts))
  if (fitted) {
    ex <- pm_eq_extra_lp(parts, "", TRUE)
    where <- list(list("Indicators ", pm_eq_ind("f", "b"), " are 1 at level b of factor f, else 0."))
    if (!ind && !ex$ind) where <- list()
    where <- c(where, ex$where, pm_eq_smooth_where(parts, fitted = TRUE))
    lines <- c(list(pm_eq_line(lhs, rhs)), ex$lines, pm_eq_smooth_var_lines(parts), pm_eq_fitted_random(parts),
               pm_eq_dispersion(parts),
               pm_eq_fitted_resid(parts))
    notes <- c(paste0("Estimates rounded to ", "{digits}", " significant digits."),
               switch(parts$kind %||% "", survreg = paste0("eta: the location of ", parts$family$link, "(",
                                                         parts$surv$time, ")."),
                      cox = paste0("eta: the log hazard ratio against the baseline hazard (covariates 0, reference ",
                                   "levels).")),
               if (length(parts$random)) paste0("The equation is the fixed part: the ", if (is.null(parts$family))
                 "mean" else "linear predictor", " of a typical unit (random effects 0)",
                 if (!is.null(parts$family)) ", not the population average",
                 if (isTRUE(parts$smooth_mixed)) "; the smooths at their predicted values", "."), notes)
    return(list(lines = lines, where = where, notes = notes))
  }
  dl <- pm_eq_dist_lines(parts, sub)
  ex <- pm_eq_extra_lp(parts, sub, FALSE)
  dl$lines <- c(dl$lines, ex$lines)
  dl$where <- c(dl$where, ex$where)
  if (!is.null(rp)) {
    dl$lines <- c(rp$lines, dl$lines)
    dl$where <- c(pm_eq_where_index(list(id = rix$id[names(parts$levels_random)], rep = NULL), parts), rp$where,
                  dl$where)
  }
  w1 <- c(list(pm_eq_sym("i"), paste0(" = 1, ..., ", nrow(parts$data), ": the observations; "),
               pm_eq_sym("beta", cs, part_sub = as.character(k0)), ", ..., ",
               pm_eq_sym("beta", cs, part_sub = as.character(k0 + k - 1)),
               ": the coefficients of the columns of the model matrix"),
          if (ind)
            list("; ", pm_eq_ind("f", "b", sub), " is 1 when observation ", pm_eq_sym("i"),
                 " has level b of factor f, else 0"), list("."))
  where <- c(list(w1), pm_eq_smooth_where(parts), dl$where)
  list(lines = c(list(pm_eq_line(lhs, rhs)), dl$lines), where = where, notes = notes)
}

## The residual standard deviation (variance in mixed models, beside the other components) or the dispersion of a
## fitted model, as lines.
pm_eq_dispersion <- function(parts) {
  if (identical(parts$kind, "cox")) return(list())
  if (identical(parts$kind, "survreg")) {
    return(if (!is.null(parts$scale)) list(pm_eq_line(pm_eq_sym("sigma", hat = TRUE),
                                                     list(pm_eq_term(pm_eq_num(parts$scale)))))
           else list())
  }
  fam <- parts$family
  if (is.null(fam) || fam$family == "gaussian") {
    s <- parts$sigma
    if (is.null(s) || !is.null(parts$lp_disp)) return(list())
    return(list(if (isTRUE(parts$mixed)) pm_eq_line(pm_eq_sym("sigma", hat = TRUE, sup = "2"),
                                                   list(pm_eq_term(pm_eq_num(s^2)))) else
      pm_eq_line(pm_eq_sym("sigma", hat = TRUE), list(pm_eq_term(pm_eq_num(s))))))
  }
  if (fam$family %in% c("poisson", "binomial") || !is.null(parts$lp_disp)) return(list())
  c(list(pm_eq_line(pm_eq_disp_sym(fam, hat = TRUE), list(pm_eq_term(pm_eq_num(parts$dispersion))))),
    if (!is.null(parts$power)) list(pm_eq_line(pm_eq_sym("xi", hat = TRUE), list(pm_eq_term(pm_eq_num(parts$power))))))
}

pm_eq_fitted <- function(parts) {
  if (isTRUE(parts$strata)) {
    stop("pm_equation(type = \"fitted\") of an aov with Error() strata: its estimates combine the strata (use ",
         "predictmeans() for the means); type = \"model\" writes the model.", call. = FALSE)
  }
  pm_eq_regression(parts, fitted = TRUE)
}

## The estimated variance components of the random terms: a variance per effect and the correlations of
## correlated effects.
pm_eq_fitted_random <- function(parts) {
  out <- list()
  for (r in parts$random) {
    if (r$cov == "structured" || !is.null(r$fitted)) {
      out <- c(out, r$fitted)
      next
    }
    V <- r$V
    eff <- r$effects
    lab <- function(e) if (eff[e] == "(Intercept)") r$group else paste0(r$group, ": ", eff[e])
    for (e in seq_along(eff)) {
      out <- c(out, list(pm_eq_line(pm_eq_sym("sigma", lab(e), sup = "2", hat = TRUE, subtext = TRUE),
                                    list(pm_eq_term(pm_eq_num(V[e, e]))))))
    }
    if (length(eff) > 1 && r$cov %in% c("unstructured", "compound symmetry", "heterogeneous compound symmetry")) {
      for (b in seq_len(length(eff) - 1)) for (a in (b + 1):length(eff)) {
        out <- c(out, list(pm_eq_line(pm_eq_sym("rho", paste0(r$group, ": ", eff[b], ", ", eff[a]), hat = TRUE,
                                                subtext = TRUE),
                                      list(pm_eq_term(pm_eq_num(V[a, b] / sqrt(V[a, a] * V[b, b])))))))
      }
    }
  }
  out
}

## The covariance of the errors of an mmrm fit within subject: the variance (one per visit when heterogeneous)
## replaces sigma^2, and one sentence names the correlation structure.
pm_eq_mmrm_het <- function(type) type %in% c("us", "toeph", "ar1h", "adh", "csh")

pm_eq_mmrm_struct <- function(m) {
  t <- pm_eq_sym("t")
  rho <- pm_eq_sym("rho")
  cor <- switch(m$type,
    us = list("an unstructured covariance (a variance for each visit and a covariance for each pair of visits)"),
    toep = , toeph = list("correlation ", pm_eq_sym("rho", "|t - s|"), " (Toeplitz: one correlation for each lag)"),
    ar1 = , ar1h = list("correlation ", pm_eq_sym("rho", sup = "|t - s|"), " (AR(1) over the order of the visits)"),
    ad = , adh = list("as correlation the product of the correlations of adjacent visits from t to s ",
                      "(ante-dependence)"),
    cs = , csh = list("correlation ", rho, " (compound symmetry)"),
    stop("pm_equation() does not write the mmrm covariance ", m$type, " yet.", call. = FALSE))
  list(var = pm_eq_sym("sigma", if (pm_eq_mmrm_het(m$type)) "t" else "", sup = "2"), replace = TRUE,
       where = list(c(list(t, paste0(": the visit (level of ", m$visit, ", in the order of its levels) of the ",
                                     "observation. Within each subject (", m$subject, "), the errors at visits "),
                           t, " and ", pm_eq_sym("s"), " have "), cor,
                      if (!is.null(m$group)) paste0("; each level of ", m$group, " has its own variances and ",
                                                    "correlations"), list("."))))
}

## The estimated variances and correlations of an mmrm fit, per group.
pm_eq_fitted_mmrm <- function(m) {
  het <- pm_eq_mmrm_het(m$type)
  line <- function(sym, sub, v, sup = "") pm_eq_line(pm_eq_sym(sym, sub, hat = TRUE, sup = sup, subtext = TRUE),
                                                     list(pm_eq_term(pm_eq_num(v))))
  unlist(lapply(seq_along(m$V), function(g) {
    V <- m$V[[g]]
    R <- stats::cov2cor(V)
    vis <- colnames(V)
    nt <- length(vis)
    pre <- if (length(m$V) > 1) paste0(names(m$V)[g], ": ") else ""
    vl <- if (het) lapply(seq_len(nt), function(a) line("sigma", paste0(pre, vis[a]), V[a, a], "2")) else
      list(line("sigma", sub(": $", "", pre), V[1, 1], "2"))
    lag <- seq_len(nt - 1)
    rl <- if (nt < 2) list() else switch(m$type,
      us = unlist(lapply(lag, function(a) lapply((a + 1):nt, function(b)
        line("rho", paste0(pre, vis[a], ", ", vis[b]), R[a, b]))), recursive = FALSE),
      toep = , toeph = lapply(lag, function(k) line("rho", paste0(pre, k), R[1, 1 + k])),
      ad = , adh = lapply(lag, function(a) line("rho", paste0(pre, vis[a], ", ", vis[a + 1]), R[a, a + 1])),
      list(line("rho", sub(": $", "", pre), R[1, 2])))
    c(vl, rl)
  }), recursive = FALSE)
}

## The estimated parameters of an lme or gls residual structure.
pm_eq_fitted_resid <- function(parts) {
  r <- parts$residual
  if (!is.null(r$mmrm)) return(pm_eq_fitted_mmrm(r$mmrm))
  if (!is.null(r$struct)) return(unlist(lapply(r$struct$sections, `[[`, "fitted"), recursive = FALSE))
  out <- list()
  if (!is.null(parts$latent)) {                     # (MCMCglmm: the variance of the latent residual, units)
    out <- c(out, list(pm_eq_line(pm_eq_sym("sigma", "e", sup = "2", hat = TRUE),
                                  list(pm_eq_term(pm_eq_num(parts$latent$var))))))
  }
  if (!is.null(r$var) && length(r$var$est)) {
    est <- r$var$est
    if (r$var$type == "varIdent") est <- est[-1]
    for (k in seq_along(est)) {
      out <- c(out, list(pm_eq_line(pm_eq_sym("delta", if (r$var$type == "varIdent") names(est)[k] else "",
                                              hat = TRUE, subtext = TRUE), list(pm_eq_term(pm_eq_num(est[[k]]))))))
    }
  }
  if (!is.null(r$cor)) {
    est <- r$cor$est
    for (k in seq_along(est)) {
      out <- c(out, list(pm_eq_line(pm_eq_sym("rho", if (length(est) > 1) names(est)[k] else "", hat = TRUE,
                                              subtext = TRUE), list(pm_eq_term(pm_eq_num(est[[k]]))))))
    }
  }
  out
}
