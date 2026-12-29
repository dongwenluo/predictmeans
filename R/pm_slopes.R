#' Slopes of a Covariate by Group
#'
#' @description
#' The slope (rate of change) of the fitted response in a numeric covariate within each level of a model term, with
#' standard errors, degrees of freedom, confidence limits and tests, and pairwise comparisons of the slopes, as
#' \code{emmeans::emtrends()} and SAS \code{ESTIMATE} statements on slope terms.
#' @details
#' By default (\code{scale = "link"}) the slopes are on the scale of the linear predictor. They come from the reference
#' grid of \code{\link{Kmatrix}}:
#' the change in the K matrix between \code{at - h} and \code{at + h}, divided by \code{2h} with \code{h} = 0.0001 times
#' the standard deviation of the covariate. This is exact when the covariate enters the model linearly (also through
#' interactions) and a central difference for \code{poly()}, splines and smooths, whose slope depends on \code{at}.
#' Standard errors and degrees of freedom follow \code{\link{predictmeans}}: for models fitted by REML (\code{lmer},
#' \code{lme}, \code{gls}) Kenward-Roger (with the adjusted covariance when \code{vcov_adjust = TRUE}); with one df per
#' term (containment, between-within, \pkg{nlme}'s df) the smallest df of the terms with the covariate; otherwise the
#' residual df.
#'
#' With \code{scale = "response"} the slopes are of the mean on the response scale, h(eta) with h the inverse link or
#' the inverse of a transformed response (as \code{\link{covariatemeans}}): h'(eta) times the link-scale slope at
#' \code{at}, with delta-method standard errors (gradient h'(eta) L + h''(eta) s K) and the same df; e.g. for a Poisson
#' fit the change in the expected count per unit of the covariate. The df are those of the link-scale slopes (as for
#' back-transformed means). Other factors are averaged on the link scale first (eta), as the means of
#' \code{predictmeans()}: with no other factor this equals \code{emmeans::emtrends(regrid = "response")}; with one,
#' emmeans averages the response-scale slopes instead. As the back-transformed means: random effects at zero (a
#' typical cluster), an offset at 0, the conditional part of a zero-inflated fit, and no bias adjustment (after
#' \code{log(y)} the slope of the geometric mean); the advice says which applies. They depend on \code{at}. A slope
#' whose mean level cannot be estimated, is separated or lies outside the back-transformation's domain (eta < 0 for
#' \code{sqrt(y)}) is NA, and so are its pairs; with no covariate x term interaction there are no pairs, as on the
#' link scale. With a back-transformation the tables have a column \code{scale} = \code{"response"}.
#' @usage
#' pm_slopes(model, covariate, modelterm = NULL, at = NULL, conf_level = 0.95, adj = "none",
#'           df_method = c("auto", "Kenward-Roger", "Satterthwaite", "containment",
#'             "between-within", "KR-expected", "KR-average", "inner-outer", "residual"),
#'           vcov_adjust = TRUE,
#'           weights = c("equal", "proportional", "outer", "cells", "flat", "rows"),
#'           vcov = NULL, mean_type = NULL, scale = c("link", "response"), ...)
#' @param model A fitted model, as for \code{\link{predictmeans}}. Not a \code{\link{semireg}} fit: the slope of
#'   a smooth changes along the covariate; \code{semipred(fit, modelterm, covariate, deriv = 1)} gives it with bands.
#' @param covariate Name (in "quotes") of the numeric covariate.
#' @param modelterm Name (in "quotes") of the factor term whose levels get a slope each, e.g. \code{"Variety"}.
#'   \code{NULL} (the default): one slope, averaged over the factors of the model with \code{weights}.
#' @param at The one value of the covariate where the slopes are taken (matters when the covariate enters the model
#'   non-linearly or with \code{scale = "response"}); the default is its mean.
#' @param conf_level Confidence level of the limits, the default is 0.95 (\code{level = 0.05} before 2.0).
#' @param adj Adjustment of the p-values of the pairwise comparisons of slopes, as in \code{\link{predictmeans}}.
#' @param df_method,vcov_adjust,weights,vcov As in \code{\link{predictmeans}} (a number in \code{df_method} is a fixed
#'   df).
#' @param mean_type For an mgcv gam with several linear predictors: \code{"lp2"}, ... gives the slopes of that
#'   predictor (as in \code{\link{predictmeans}}); \code{NULL} (the default) the first.
#' @param scale \code{"link"} (the default): slopes of the linear predictor (of the transformed response);
#'   \code{"response"}: slopes of the back-transformed mean, see Details.
#' @param ... Not used: \code{level} (before 2.0) stops with its 2.0 spelling.
#' Bayesian fits (\code{brmsfit}, \code{stanreg}, \code{MCMCglmm}; see \code{\link{pm_draws}}): the slopes and their
#' differences
#' are summarised from the posterior draws (posterior median, posterior SD, equal-tailed interval, probability of
#' direction; with \code{adj}, simultaneous bands); \code{df_method}, \code{vcov} and \code{vcov_adjust} do not apply.
#' @return
#' An object of class \code{"pm_slopes"}, a list in the layout of \code{\link{predictmeans}} (\code{tidy()} and
#' \code{as.data.frame()} return its tables, \code{what = "slopes"} or \code{"pairs"}):
#' \item{slopes}{one row per level of \code{modelterm} (one row without it): the factor columns, \code{estimate} (the slope),
#'   \code{std.error}, \code{df}, \code{conf.low}, \code{conf.high}, \code{statistic} (t) and \code{p.value} (of
#'   slope = 0).}
#' \item{pairs}{one row per pair of levels: \code{level1}, \code{level2}, \code{estimate} (slope of \code{level1} minus
#'   slope of \code{level2}), \code{std.error}, \code{df}, \code{statistic}, \code{p.value}, \code{p.adj},
#'   \code{conf.low}, \code{conf.high} and, with the adjustments that have them (tukey, bonferroni, sidak, scheffe,
#'   mvt), \code{adj.conf.low}, \code{adj.conf.high}: simultaneous limits that leave out 0 exactly when
#'   \code{p.adj} is below \code{1 - conf_level}.}
#' \item{settings}{\code{modelterm}, \code{covariate}, \code{at}, \code{scale}, \code{trans_by} (the back-transformation
#'   with \code{scale = "response"}), \code{response} (the response, its link or transformation),
#'   \code{outside_domain} (levels whose slope is NA for that reason), \code{level},
#'   \code{adjust}, \code{df_method}, \code{df_cases}, \code{vcov_adjust}, \code{vcov}, \code{source},
#'   \code{mean_type}, \code{covariates} (the other covariates and their fixed values), \code{model_class},
#'   \code{version}; for \code{svyglm} fits \code{weights} and \code{survey_margins} (what the SEs include: see
#'   \code{\link{Kmatrix}}).}
#' @seealso \code{\link{covariatemeans}}, \code{\link{predictmeans}}, \code{\link{advice}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#'   library(predictmeans)
#'   Oats <- as.data.frame(nlme::Oats)
#'   fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#'   sl <- pm_slopes(fm, "nitro", "Variety", adj = "tukey")
#'   sl
#'   as.data.frame(sl, what = "pairs")
#'   pm_slopes(fm, "nitro")            # the slope averaged over the varieties
#'   # counts per unit of the covariate from a Poisson fit
#'   set.seed(1)
#'   d <- data.frame(g = factor(rep(c("A", "B"), each = 30)), x = runif(60, 10, 30))
#'   d$y <- rpois(60, exp(0.5 + c(0.06, 0.1)[d$g] * d$x))
#'   pm_slopes(glm(y ~ g * x, poisson, d), "x", "g", at = 20, scale = "response")
#' @name pm_slopes
NULL

#' @export
pm_slopes <- function(model, covariate, modelterm = NULL, at = NULL, conf_level = 0.95, adj = "none",
                      df_method = c("auto", "Kenward-Roger", "Satterthwaite", "containment", "between-within", "KR-expected", "KR-average", "inner-outer", "residual"),
                      vcov_adjust = TRUE, weights = c("equal", "proportional", "outer", "cells", "flat", "rows"),
                      vcov = NULL, mean_type = NULL, scale = c("link", "response"), ...) {
  pm_defunct("pm_slopes", match.call(), strict = TRUE, formals_of = formals(sys.function()))
  if (inherits(model, "semireg")) {
    # (it took the fixed part only: one straight-line slope per level, df Inf, the smooth left out)
    stop("pm_slopes() does not handle semireg() fits: the slope of a smooth changes along the covariate; use ",
         "semipred(fit, modelterm, covariate, deriv = 1) for the slope curves with their bands.", call. = FALSE)
  }
  scale <- match.arg(scale)
  if (scale == "response" && ((inherits(model, pm_ord_classes) && !pm_mv_is(model)) || pm_cat_is(model) ||
                              (is.character(mean_type) && grepl("^lp([2-9]|[1-9][0-9]+)$", mean_type[1])))) {
    stop("scale = \"response\" needs one response scale with a mean h(eta): not for ordinal or multinomial fits or ",
         "a gam's second or later linear predictor; use scale = \"link\".", call. = FALSE)
  }
  model <- pm_lp_arg(model, mean_type, "pm_slopes")       # "lp2", ...: a predictor of a gam (R/adapter.R)
  level <- pm_conf_alpha(conf_level)
  vcov_adjust_default <- missing(vcov_adjust)
  dfa <- pm_df_arg(df_method, eval(formals(sys.function())$df_method))   # (a number: the user's df)
  df_method <- dfa$method
  weights <- pm_weights_arg(weights)
  adj <- pm_match_adj(adj)
  mv <- pm_mv_front(pm_means_model(model), modelterm)      # (several responses: slopes by response)
  model <- mv$model
  if (mv$auto) modelterm <- mv$modelterm
  overall <- is.null(modelterm)                 # one slope: the covariate is the term, as in covariatemeans()
  given <- modelterm
  modelterm <- if (overall) covariate else pm_modelterm_arg(model, modelterm)
  typed <- if (!overall) pm_typed_vars(given, modelterm)
  dat <- if (pm_data_has_method(model)) pm_data(model) else pm_fit_rows(model)      # (the rows used in the fit)
  if (!covariate %in% names(dat) || !is.numeric(dat[[covariate]])) {
    stop("'", covariate, "' must be a numeric variable of the model's data.", call. = FALSE)
  }
  x <- dat[[covariate]]
  pos <- pm_pos_weight_rows(model, length(x))                  # (rows with weight 0 are not in the fit)
  if (!is.null(pos)) x <- x[pos]
  if (is.null(at)) at <- mean(x, na.rm = TRUE)
  if (length(at) != 1 || !is.numeric(at) || !is.finite(at)) {
    stop("'at' must be one value of '", covariate, "'; call pm_slopes() once per value.", call. = FALSE)
  }
  h <- pm_fd_h(0, if (isTRUE(stats::sd(x, na.rm = TRUE) > 0)) stats::sd(x, na.rm = TRUE) else 1)   # R/deriv.R
  kp <- Kmatrix(model, modelterm, covariate, at = at + h, weights = weights)
  km <- suppressWarnings(Kmatrix(model, modelterm, covariate, at = at - h, weights = weights))   # (warned once)
  vars <- if (overall) character(0) else unlist(strsplit(modelterm, ":"))
  lab <- kp$fctnames[vars]                      # (no columns, one row, for the one slope)
  rownames(lab) <- NULL
  levs <- if (overall) "overall" else do.call(paste, c(lapply(lab, as.character), sep = ":"))
  if (overall) modelterm <- NULL

  inf <- pm_inference(model, df_method, vcov_adjust, vcov_adjust_default, vcov)     # R/inference.R
  mp <- inf$mp
  Kp <- kp$K
  Km <- km$K
  # survey margins (R/survey-margins.R): the means at at + h and at - h augmented together, so the slope's SE has the
  # sampling error of the covariate mix or the shares through the difference of their influence functions
  rb <- kp$rows_basis
  if (!is.null(rb)) rb$values <- rbind(kp$rows_basis$values, km$rows_basis$values)
  svy <- pm_svy_curves(model, weights, vcov, rbind(as.matrix(Kp), as.matrix(Km)),
                       list(rows_basis = rb, data = kp$data), inf)
  if (!is.null(svy$KK)) {
    mp <- inf$mp <- svy$mp
    up <- seq_len(nrow(Kp))
    Kp <- svy$KK[up, , drop = FALSE]
    Km <- svy$KK[-up, , drop = FALSE]
  }
  L <- (Kp - Km)/(2*h)
  # estimable slopes: orthogonal to the null space of a rank-deficient design,
  # the test Kmatrix() uses for means. A covariate constant within a factor's
  # levels (a site mean with site in the model) is aliased with that factor:
  # its slope is not estimable, only the differences between groups' slopes.
  np <- pm_slope_null_proj(kp$K, km$K, h)
  est_ok <- if (is.null(np)) rep(TRUE, nrow(L)) else pm_estimable_rows(np, L)
  L_full <- (kp$K - km$K)/(2*h)
  L <- pm_K_cols(L, mp)
  rownames(L) <- levs
  if (pm_is_bayes(model)) {                       # (the draws, R/bayes-curves.R)
    pm_bayes_cat_refuse(model, "pm_slopes()")
    if (scale == "response") stop("scale = \"response\" is not available for Bayesian fits yet; use scale = \"link\".",
                                  call. = FALSE)
    return(pm_as_typed(pm_bayes_slopes(model, L, lab, levs, est_ok, covariate, modelterm, at, level, adj), typed))
  }
  V <- as.matrix(mp$vcov)
  # one df per term: the smallest of the terms with the covariate
  cov_terms <- pm_terms_with(model, covariate)
  df_of <- function(LL) if (is.null(dfa$Df)) inf$df(LL, cov_terms) else rep(dfa$Df, nrow(LL))

  # C: the rows whose product with the coefficients' covariance gives the SEs: L on the link scale, the gradient of
  # the response-scale slope otherwise (pm_slope_response()); df always those of the link-scale slope (as the
  # back-transformed means of predictmeans(), also with average = "response")
  slope0 <- drop(L %*% mp$coef)
  rs <- if (scale == "response") pm_slope_response(model, pm_K_cols(Kp, mp), pm_K_cols(Km, mp), L, mp$coef)
  C <- if (is.null(rs)) L else rs$C
  est <- if (is.null(rs)) slope0 else rs$est
  se <- sqrt(rowSums((C %*% V) * C))
  dfs <- df_of(L)
  health <- pm_fit_health(model)
  # on the response scale a slope also needs the level of the mean (eta = K0 b): estimable, not separated and
  # inside the back-transformation's domain; otherwise NA, and so are the pairs that use it
  ok_r <- est_ok
  if (!is.null(rs)) {
    ek <- attr(kp$K, "estimable")
    if (!is.null(ek)) ok_r <- ok_r & as.vector(ek)
    ok_r <- ok_r & !pm_separated_rows(rs$K0, health) & !rs$outside
  }
  est[!ok_r] <- se[!ok_r] <- NA
  # slopes of separated rows have no finite MLE: the estimate is its limit, no SE, limits or test (R/fit-health.R);
  # on the response scale its sign is not determined: NA
  sa <- pm_separated_apply(L, health, est, se)
  est <- if (is.null(rs)) sa$est else replace(est, sa$sep, NA)
  se <- sa$se
  if (!is.null(rs)) ok_r <- ok_r & !sa$sep
  # the layout of predictmeans(): estimate, std.error, df, limits, statistic, p.value
  slopes <- cbind(lab, pm_wald_cols(est, se, dfs, level), estimable = est_ok)

  pairs <- NULL
  n <- length(est)
  # no pairs when the slopes are equal by the model (no covariate x term
  # interaction): their differences are 0 by assumption, not estimates
  pp <- if (n > 1) pm_pair_index(n)
  P <- if (n > 1) pm_pair_matrix(n)
  fam <- rep("all", length(pp$i))
  if (mv$auto && n > 1) {                         # several responses: pairs within a response, a family for each
    tr <- as.character(lab[[mv$var]])
    s <- tr[pp$i] == tr[pp$j]
    fam <- tr[pp$i][s]
    pp <- lapply(pp[c("i", "j")], `[`, s)
    P <- P[s, , drop = FALSE]
  }
  rL <- if (n > 1) P %*% L
  rC <- if (n > 1) P %*% C
  if (n > 1 && any(abs(rL) > 1e-10 * max(abs(L)))) {
    pe <- drop(P %*% (if (is.null(rs)) slope0 else rs$est))
    pse <- sqrt(rowSums((rC %*% V) * rC))              # (the diagonal of rC V rC' only)
    sa <- pm_separated_apply(rL, health, drop(rL %*% mp$coef), pse)
    pe <- if (is.null(rs)) sa$est else replace(pe, sa$sep, NA)
    pse <- sa$se
    pdf <- df_of(rL)
    if (!is.null(np)) {
      pok <- pm_estimable_rows(structure(P %*% np, scale = attr(np, "scale")), P %*% L_full)
      pe[!pok] <- pse[!pok] <- NA
    }
    if (!is.null(rs)) {                                  # (the response-scale difference needs both slopes)
      both <- ok_r[pp$i] & ok_r[pp$j]
      pe[!both] <- pse[!both] <- NA
    }
    stat <- pe/pse
    p <- 2*stats::pt(-abs(stat), pdf)
    if (!mv$auto) pm_mv_scheffe(model, adj, rL)
    fams <- pm_families(fam, est = !is.na(stat), ij = cbind(pp$j, pp$i), L = rL,
                        need_rank = adj == "scheffe")
    R <- if (adj == "mvt") pm_cor_rows(rC, V)          # (one block per family, R/p-adjust.R)
    p_adj <- pm_adjust_p(adj, stat, p, pdf, fams, R = R)   # R/p-adjust.R
    ct <- stats::qt(1 - level/2, pdf)
    pairs <- data.frame(level1 = levs[pp$j], level2 = levs[pp$i], estimate = pe, std.error = pse, df = pdf,
                        statistic = stat, p.value = p, p.adj = p_adj, conf.low = pe - ct*pse, conf.high = pe + ct*pse,
                        stringsAsFactors = FALSE)
    # simultaneous limits that agree with p.adj (the adjustments that have them)
    crit_adj <- pm_adjust_crit(adj, level, pdf, fams, R = R)
    if (!is.null(crit_adj)) {
      pairs$adj.conf.low <- pe - crit_adj*pse
      pairs$adj.conf.high <- pe + crit_adj*pse
    }
  }
  rownames(slopes) <- NULL
  if (!is.null(rs)) {                                   # (the tables say their scale: tidy(), as.data.frame())
    slopes$scale <- "response"
    if (!is.null(pairs)) pairs$scale <- "response"
  }
  settings <- list(modelterm = modelterm, covariate = covariate, at = at, scale = scale,
                   covariates = pm_cov_fixed(kp$fctnames, c(vars, covariate)),
                   trans_by = if (!is.null(rs)) rs$by,
                   response = pm_response_label_info(model, NULL, identical(rs$by, "the inverse link"), !is.null(rs),
                                                     from_formula = TRUE),
                   outside_domain = if (!is.null(rs) && any(rs$outside)) levs[rs$outside],
                   level = level, adjust = adj,
                   df_method = if (is.null(dfa$Df)) inf$label else "user",
                   df_cases = pm_df_cases(inf, !is.null(dfa$Df)), vcov_adjust = isTRUE(inf$vcov_adjust),
                   vcov = if (is.null(inf$vcov_label)) "model" else inf$vcov_label,
                   source = pm_fb_label(model), mean_type = mean_type,
                   model_class = pm_class_label(model), version = as.character(utils::packageVersion("predictmeans")))
  settings <- c(settings, pm_mv_settings(model))                    # (several responses: R/multi-response.R)
  if (inherits(model, "svyglm")) settings[c("survey_margins", "weights")] <- list(svy$label, weights)
  out <- structure(list(slopes = pm_col_order(slopes, vars), pairs = pm_pairs_tidy(pairs), settings = settings),
                   class = "pm_slopes",
                   covariate = covariate, at = at, adjust = adj)
  out <- pm_add_advice(out, if (is.null(vcov)) pm_advice_gam_df(model, diffs = rbind(L, rL), used = dfs,
                                                                method = settings$df_method, what = "slopes"),
                       tryCatch(pm_slopes_advice(out, model, health, svy = svy$svy), error = function(e) NULL))
  pm_as_typed(out, typed)
}

#' @exportS3Method generics::tidy pm_slopes
tidy.pm_slopes <- function(x, what = c("slopes", "pairs"), scale = c("model", "response"), ...) {
  # (the scale of slopes is chosen when they are made: tidy() only checks that it is the one asked for)
  asked <- !missing(scale)
  scale <- match.arg(scale)
  made <- if (identical(x$settings$scale, "response")) "response" else "model"
  if (asked && scale != made) {
    stop("These slopes are on the ", if (made == "model") "link" else "response", " scale; pm_slopes(..., scale = \"",
         if (made == "model") "response" else "link", "\") gives them on the other.", call. = FALSE)
  }
  pm_result_table(x, if (!missing(what)) what, c("slopes", "pairs"))       # R/tidy.R
}

#' @exportS3Method as.data.frame pm_slopes
as.data.frame.pm_slopes <- function(x, row.names = NULL, optional = FALSE, what = c("slopes", "pairs"), ...) {
  pm_result_table(x, if (!missing(what)) what, c("slopes", "pairs"), row.names)
}

#' @exportS3Method print pm_slopes
print.pm_slopes <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  s <- x$settings
  cat(if (nrow(x$slopes) == 1) "Slope of" else "Slopes of", sQuote(attr(x, "covariate")), "at", format(attr(x, "at"), digits = digits),
      if (!is.null(s)) paste0("(", if (identical(s$scale, "response")) paste0("response scale, by ", s$trans_by, "; "),
                              format(100*(1 - s$level)),
                              "% limits; ", s$df_method, " df)"), "\n\n")
  print(x$slopes, digits = digits, row.names = FALSE)
  if (!is.null(s$survey_margins)) cat(pm_survey_text(s$survey_margins, s$weights), "\n", sep = "")
  if (!is.null(x$pairs)) {
    cat("\nPairwise differences of slopes (p.adj: ", attr(x, "adjust"), ")\n\n", sep = "")
    print(x$pairs, digits = digits, row.names = FALSE)
  }
  pm_print_advice(x)
  invisible(x)
}

## Projection of the slope rows (K(at + h) - K(at - h))/2h on the null space
## of the design (Kmatrix() stores K's projection as attr(K, "null_proj")).
## NULL for a full-rank design.
pm_slope_null_proj <- function(Kp, Km, h) {
  a <- attr(Kp, "null_proj")
  b <- attr(Km, "null_proj")
  if (is.null(a) || is.null(b)) return(NULL)
  structure((a - b)/(2*h), scale = attr(a, "scale"))
}

## Slopes of the back-transformed mean h(eta(x)) at 'at' (scale = "response"): h'(eta) s, with s = L b the
## link-scale slope and eta = K b at 'at' (K the mean of the rows at at +- h: exact when the covariate enters
## linearly, O(h^2) otherwise). Gradient in b: h'(eta) L + h''(eta) s K (delta method; h'' a central difference
## of h', from pm_cov_back()). h from pm_cov_back(), the rule of covariatemeans() (inverse link, else the inverse of
## a transformed response). NULL when the model has neither: the link scale is the response scale.
pm_slope_response <- function(model, Kp, Km, L, b) {
  bk <- pm_cov_back(model, NULL)                          # R/covariatemeans.R
  if (is.null(bk$h)) return(NULL)
  K0 <- (Kp + Km)/2
  eta <- drop(K0 %*% b)
  s <- drop(L %*% b)
  # (outside the values the model scale can take for the response, e.g. eta < 0 for sqrt(y): no slope)
  outside <- pm_outside(eta, attr(bk$h, "domain"))        # R/back-transform.R
  outside[is.na(outside)] <- FALSE
  d1 <- bk$d(eta)
  d2 <- bk$d2(eta)
  list(est = d1 * s, C = d1 * L + (d2 * s) * K0, K0 = K0, outside = outside,
       by = if (bk$link_scale) "the inverse link" else "the inverse of the transformed response")
}
