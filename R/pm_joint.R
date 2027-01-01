#' Joint F Tests of Contrasts among Means (Slices)
#'
#' @description
#' F tests of sets of contrasts among the predicted means of a model term. With \code{by}, the means of the term are
#' compared within each level of the \code{by} factor(s): the test of \code{nitro} within each \code{Variety}, as SAS
#' \code{LSMEANS nitro*Variety / SLICE=Variety} or \code{emmeans::joint_tests(model, by = "Variety")}. With
#' \code{ctrmatrix}, all its rows are tested together.
#' @details
#' The F statistic and its denominator degrees of freedom follow the model:
#' \describe{
#' \item{\code{lmer}}{Kenward-Roger (the default for REML fits): the scaled F test of Kenward and Roger (1997) with the
#'   observed information of the variance parameters, as SAS \code{DDFM=KR}; Satterthwaite (the default for ML fits):
#'   as \code{lmerTest::contest(joint = TRUE)}; containment: the Wald F with the containment df of \code{modelterm}.}
#' \item{KR-expected}{(\code{lmer}, \code{lme}, \code{gls}) Kenward-Roger with the expected information, as
#'   \code{pbkrtest::KRmodcomp()} (see \code{\link{predictmeans}}).}
#' \item{KR-average}{(\code{lmer}, \code{lme}, \code{gls}) Kenward-Roger with the average information: Genstat's REML
#'   df (Genstat's F statistic is Kenward-Roger's scaling factor times the Wald F of the unadjusted covariance).}
#' \item{between-within}{(\code{lmer}, \code{lme}, \code{gls}) the Wald F with the between-within df of
#'   \code{modelterm} (SAS \code{DDFM=BETWITHIN}; see \code{\link{predictmeans}}).}
#' \item{\code{lme}, \code{gls} with \code{df_method = "Satterthwaite"}, \code{"Kenward-Roger"}, \code{"KR-expected"} or
#'   \code{"KR-average"}}{as for \code{lmer} (Satterthwaite df of the
#'   F test, lmerTest's rule).}
#' \item{\code{lme}, \code{gls}}{Kenward-Roger for REML fits and Satterthwaite for ML fits (the defaults), as for
#'   \code{lmer}; with \code{df_method = "containment"} the Wald F with \pkg{nlme}'s df of \code{modelterm} (as
#'   \code{anova()}; \code{"containment (nlme)"}) or the residual df (\code{gls}).}
#' \item{\code{glm} with a known dispersion}{(Poisson, binomial, negative binomial) the Wald chi-square / df
#'   (denominator df \code{Inf}); \code{df_method = "residual"}: the residual df, as predictmeans 1.x.}
#' \item{\code{\link{semireg}} fits}{the means include the smooths, at the covariates' means (at other values: pass the
#'   \code{predictmeans()} result). Kenward-Roger when the smooths cancel in every difference (a smooth common to the
#'   levels), else the Wald F with Satterthwaite's joint df (gaussian fits) or the inner-outer df (generalized fits).
#'   \code{anova()} of the fit tests the terms of the model and each smooth instead.}
#' \item{\code{gam}, \code{bam}, \code{scam} with random effects as smooths}{the Wald F with Satterthwaite's joint df
#'   (lmerTest's rule); \code{df_method = "residual"}: the residual df.}
#' \item{other models}{the Wald F with the residual df (normal-based when there is none).}
#' }
#' Contrasts that are linear combinations of others are dropped, so \code{df1} is the rank of the set.
#' Without \code{ctrmatrix}, each set is written as each level against the last (SAS's Type 3 basis): Wald and
#' Kenward-Roger F tests do not depend on the basis, but the Satterthwaite df of a test with several df do (Fai and
#' Cornelius 1996), and with this basis they equal SAS's.
#' \code{emmeans::joint_tests()} gives a slightly different Kenward-Roger test (the unscaled F with its own df).
#' @usage
#' pm_joint(model, modelterm, by = NULL, ctrmatrix = NULL,
#'          df_method = c("auto", "Kenward-Roger", "Satterthwaite", "containment",
#'            "between-within", "KR-expected", "KR-average", "inner-outer", "residual"),
#'          weights = c("equal", "proportional", "outer", "cells", "flat", "rows"),
#'          vcov = NULL, advice = TRUE, mean_type = NULL)
#' @param model A fitted model, as for \code{\link{predictmeans}}. Or a \code{predictmeans()} result: tested without the
#'   model, with the result's settings and the same numbers (as for \code{\link{contrastmeans}}).
#' @param modelterm Name (in "quotes") of the model term whose means are compared, e.g. \code{"nitro:Variety"}.
#' @param by Optional name(s) of factor(s) of \code{modelterm}: test the differences among the means within each of
#'   their levels. Without \code{by} and \code{ctrmatrix}, all differences among the means of \code{modelterm} are
#'   tested.
#' @param ctrmatrix Optional contrasts over the means of \code{modelterm}, tested together: a matrix, a list of vectors
#'   or
#'   the name of a family, e.g. \code{"poly"} (as for \code{\link{contrastmeans}}).
#' @param df_method For \code{lmer} models (\code{"between-within"} also for \code{lme} and \code{gls}): the
#'   denominator df (see Details). A number: that denominator df, with the Wald F of the model's covariance (as
#'   \code{df_method = 12} in \code{\link{predictmeans}}).
#' @param weights How the means average over other factors, as in \code{\link{predictmeans}}.
#' @param vcov Optional covariance of the coefficients, as in \code{\link{predictmeans}}: the F statistic is then
#'   the Wald F with this covariance, and the denominator df those of the model's own test.
#' @param mean_type For an mgcv gam with several linear predictors: \code{"lp2"}, ... tests the means of that
#'   predictor (as in \code{\link{predictmeans}}); \code{NULL} (the default) the first.
#' @param advice Attach the advice on the fit and the tests (\code{\link{advice}()}); \code{FALSE} skips it (used
#'   by \code{contrastmeans(joint = TRUE)}, whose own advice covers the fit).
#' @section Bayesian fits:
#' For \code{brmsfit}, \code{stanreg} and \code{MCMCglmm} fits (see \code{\link{pm_draws}}) there is no F test: each set
#' of contrasts
#' gets the posterior region through 0. \code{d2} is the Mahalanobis distance of 0 from the posterior mean of the
#' contrasts (in their posterior covariance) and \code{p.contour} = (b + 1) / (S + 1), b of the S draws at least as
#' far from the posterior mean as 0 (Box and Tiao's contour probability; at least 1 / (S + 1)): small when 0 lies
#' outside most of the posterior. For a normal linear model with flat priors it is close to the p-value of the F test
#' (\code{d2} near \code{df1} times the F ratio; the posterior of the contrasts is then multivariate t), and with
#' much data to that of the Wald test; it is not a frequentist p-value.
#' @return
#' A data frame (class \code{"pm_joint"}) with one row per test: the \code{by} levels (if any), \code{df1},
#' \code{df2}, \code{statistic} (the F ratio; \code{$F.ratio}, its name before 2.0.3, still reads it) and
#' \code{p.value}. Attribute \code{"df_method"} says how \code{df2} was found,
#' \code{"modelterm"} and \code{"hypothesis"} (\code{"equal means"} or \code{"contrasts"}) what was tested;
#' \code{\link{advice}()} reads the cautions on the fit and the tests (printed below the table).
#' @references
#' Kenward, M. G. and Roger, J. H. (1997), Small sample inference for fixed effects from restricted maximum likelihood,
#' \emph{Biometrics}, 53, 983-997.
#' @seealso \code{\link{contrastmeans}}, \code{\link{contrast_family}}, \code{\link{predictmeans}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#'   library(predictmeans)
#'   Oats$nitro <- factor(Oats$nitro)
#'   fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#'   # nitrogen within each variety (SAS SLICE)
#'   pm_joint(fm, "nitro:Variety", by = "Variety")
#'   # varieties within each nitrogen level
#'   pm_joint(fm, "nitro:Variety", by = "nitro")
#'   # a set of contrasts: linear and quadratic nitrogen trends together
#'   pm_joint(fm, "nitro", ctrmatrix = contrast_family(Kmatrix(fm, "nitro"), "poly", max_degree = 2))
#' @name pm_joint
NULL

#' @export
pm_joint <- function(model, modelterm, by = NULL, ctrmatrix = NULL,
                     df_method = c("auto", "Kenward-Roger", "Satterthwaite", "containment", "between-within", "KR-expected", "KR-average", "inner-outer", "residual"),
                     weights = c("equal", "proportional", "outer", "cells", "flat", "rows"), vcov = NULL, advice = TRUE,
                     mean_type = NULL) {
  pm_refuse_other_result(model, "pm_joint")
  if (inherits(model, "predictmeans")) {          # tests of a result's means (C1, R/df-basis.R)
    env <- environment()
    given <- c("df_method", "weights", "vcov", "mean_type")
    given <- given[!vapply(given, function(a) eval(call("missing", as.name(a)), env), logical(1))]
    return(pm_joint_result(model, if (!missing(modelterm)) modelterm, by, ctrmatrix, given, advice))
  }
  if (inherits(model, "semireg")) {               # the tests of its means, smooths included
    r <- pm_semireg_result(model, modelterm, "pm_joint", weights = weights, df_method = df_method, vcov = vcov,
                           mean_type = mean_type)
    out <- pm_joint_result(r, NULL, by, ctrmatrix, character(0), advice)
    return(if (isTRUE(advice)) pm_add_advice(out, pm_sr_fit_conv_advice(model)) else out)
  }
  model <- pm_lp_arg(model, mean_type, "pm_joint")       # "lp2", ...: a predictor of a gam (R/adapter.R)
  dfa <- pm_df_arg(df_method, eval(formals(sys.function())$df_method))   # (a number: the user's df)
  df_method <- dfa$method
  weights <- pm_weights_arg(weights)
  if (pm_svy_margins_wanted(model, weights, NULL, vcov)) {   # survey margins (R/survey-margins.R): as contrastmeans()
    r <- predictmeans(model, modelterm, weights = weights, adj = "none",
                      df_method = if (!is.null(dfa$Df)) dfa$Df else df_method)
    return(pm_joint(r, by = by, ctrmatrix = ctrmatrix, advice = advice))
  }
  mv <- pm_mv_front(pm_means_model(model), modelterm, by)      # (several responses: a test for each)
  model <- mv$model
  if (mv$auto && is.null(ctrmatrix)) by <- mv$by
  modelterm <- pm_modelterm_arg(model, mv$modelterm)
  km <- Kmatrix(model, modelterm, weights = weights)
  KK <- km$K
  levs <- rownames(KK)
  est_flag <- attr(KK, "estimable")
  if (is.null(est_flag)) est_flag <- rep(TRUE, nrow(KK))
  est_flag <- est_flag & !apply(KK, 1, function(r) any(is.na(r)))

  ## The sets of contrasts (over the means), one per test
  if (!is.null(ctrmatrix)) {
    if (!is.null(by)) stop("Give either 'by' or 'ctrmatrix', not both.")
    ctrmatrix <- if (mv$auto) pm_mv_ctrmatrix(ctrmatrix, mv, levs) else pm_ctrmatrix_arg(ctrmatrix, levs, km)
    if (any(colSums(abs(ctrmatrix[, !est_flag, drop = FALSE])) > 0)) {
      stop("The contrast(s) use mean(s) that cannot be estimated: ", paste(levs[!est_flag], collapse = ", "))
    }
    sets <- list(ctrmatrix)
    by_tab <- NULL
    if (mv$auto) {
      fam <- factor(attr(ctrmatrix, "family"), levels = mv$responses)
      sets <- lapply(split(seq_len(nrow(ctrmatrix)), fam), function(i) ctrmatrix[i, , drop = FALSE])
      by_tab <- stats::setNames(data.frame(levels(fam)), mv$var)
    }
  } else {
    fam <- suppressMessages(contrast_family(km, "consec", by = by))
    if (is.null(by)) {
      sets <- list(fam)
      by_tab <- NULL
    } else {
      fac <- km$fctnames
      gkey <- do.call(paste, c(lapply(fac[by], as.character), sep = ":"))
      gname <- unique(gkey)
      grp_of_row <- sub(": .*$", "", rownames(fam))
      gname <- gname[gname %in% grp_of_row]
      gname <- pm_by_order(gname, gkey, fac[by])
      sets <- lapply(gname, function(g) fam[grp_of_row == g, , drop = FALSE])
      by_tab <- unique(fac[match(gname, gkey), by, drop = FALSE])
      rownames(by_tab) <- NULL
    }
    # the same hypotheses, written as each level against the last (SAS's Type 3
    # basis): Wald and Kenward-Roger F do not depend on the basis, but the
    # Satterthwaite df of a several-df test do (Fai and Cornelius 1996)
    sets <- lapply(sets, pm_vs_last)
  }

  ## Model parameters, covariance and df (R/inference.R)
  inf <- pm_inference(model, df_method, vcov_adjust = FALSE, vcov = vcov)
  bayes <- pm_is_bayes(model)                     # (the posterior region through 0, R/bayes-means.R)
  if (bayes) pm_bayes_cat_refuse(model, "pm_joint()")
  K <- pm_K_cols(KK, inf$mp)
  K[!est_flag, ] <- 0
  # a set with a mean over empty cells: tested on the cells all its means have (R/empty-cells.R)
  over <- rep(NA_character_, length(sets))
  res <- t(vapply(seq_along(sets), function(s) {
    C <- sets[[s]]
    cr <- pm_common_rows(km$empty_cells, C, C %*% K, colnames(K), together = TRUE)
    if (any(cr$sub)) over[s] <<- if (any(cr$na)) "none" else cr$over[which(cr$sub)[1]]
    if (any(cr$na)) return(c(qr(t(C))$rank, NA, NA, NA))
    if (bayes) return(c(pm_bayes_joint(pm_draws(model), structure(cr$L, dimnames = list(NULL, colnames(K)))), NA))
    if (!is.null(dfa$Df)) {
      # the user's df: the Wald F of the covariance of the means' t tests on that df
      qrL <- qr(t(cr$L))
      if (!qrL$rank) return(c(0, NA, NA, NA))
      L <- cr$L[qrL$pivot[seq_len(qrL$rank)], , drop = FALSE]
      Fv <- pm_wald_quad(L, inf$mp$coef, inf$mp$vcov)/nrow(L)
      return(c(nrow(L), dfa$Df, Fv, stats::pf(Fv, nrow(L), dfa$Df, lower.tail = FALSE)))
    }
    inf$ftest(cr$L, modelterm)
  }, numeric(4)))
  out <- if (bayes) data.frame(df1 = res[, 1], d2 = res[, 2], p.contour = res[, 3]) else
    data.frame(df1 = res[, 1], df2 = res[, 2], statistic = res[, 3], p.value = res[, 4])
  if (any(!is.na(over))) out$over <- over          # tested on the cells common to the means (empty cells)
  if (!is.null(by_tab)) out <- cbind(by_tab, out)
  attr(out, "modelterm") <- modelterm                # (what was tested: for pm_publish())
  if (inherits(model, "mmrm") && is.null(vcov) && is.null(dfa$Df)) {
    attr(out, "mmrm_k") <- vapply(sets, function(L) pm_mm_k_contrasts(model, L, km$fctnames), 0)    # (for the advice)
  }
  attr(out, "hypothesis") <- if (is.null(ctrmatrix)) "equal means" else "contrasts"
  attr(out, "df_method") <- if (!is.null(dfa$Df)) "user" else inf$label
  if (bayes) attr(out, "method") <- paste0("posterior region through 0 (", nrow(pm_draws(model)), " draws): ",
                                           "p.contour = (b + 1) / (S + 1), b draws at least as far from the posterior mean as 0; ",
                                           "smallest possible ", signif(1 / (nrow(pm_draws(model)) + 1), 2))
  if (!is.null(inf$vcov_label)) attr(out, "vcov") <- inf$vcov_label
  if (!is.null(mean_type)) attr(out, "mean_type") <- mean_type
  class(out) <- c("pm_joint", "data.frame")
  if (isTRUE(advice)) {
    out <- pm_add_advice(out, pm_advice_semer(model, "tests", unlist(strsplit(modelterm, ":")), weights = weights),
                         if (is.null(vcov)) pm_advice_gam_df(model, diffs = do.call(rbind, sets) %*% K, used = out$df2,
                                                             method = attr(out, "df_method"), what = "tests"),
                         pm_joint_advice(model, out, bayes),
                         pm_advice_survey(model, list(weights = pm_weights_label(weights)), NULL))  # ("outer")
  }
  out
}

## pm_joint() of a predictmeans() result (C1): the same sets as from the model (each level against the last, within
## each level of 'by'; or the rows of 'ctrmatrix'), tested with the result's df basis (R/df-basis.R)
pm_joint_result <- function(x, modelterm, by, ctrmatrix, given, advice) {
  s <- x$settings
  if (length(given)) {
    stop("pm_joint() of a predictmeans() result uses the result's settings; ", paste(sQuote(given), collapse = ", "),
         " can't be given here (pass the model to change them).", call. = FALSE)
  }
  if (!is.null(modelterm) && !identical(modelterm, s$modelterm)) {
    stop("This result holds the means of ", sQuote(s$modelterm), ", not ", sQuote(modelterm), ".", call. = FALSE)
  }
  bs <- pm_result_basis(x, "pm_joint")
  b <- stats::coef(x)
  levs <- names(b)
  ok <- x$means$estimable %in% TRUE
  by_tab <- NULL
  if (!is.null(ctrmatrix)) {
    if (!is.null(by)) stop("Give either 'by' or 'ctrmatrix', not both.", call. = FALSE)
    ctrmatrix <- pm_ctrmatrix_arg(ctrmatrix, levs, x)
    if (any(colSums(abs(ctrmatrix[, !ok, drop = FALSE])) > 0)) {
      stop("The contrast(s) use mean(s) that cannot be estimated: ", paste(levs[!ok], collapse = ", "), call. = FALSE)
    }
    sets <- list(ctrmatrix)
  } else {
    fam <- suppressMessages(contrast_family(x, "consec", by = by))
    fam <- fam[, levs, drop = FALSE]
    if (is.null(by)) sets <- list(fam) else {
      vars <- unlist(strsplit(s$modelterm, ":"))
      fac <- x$means[vars]
      gkey <- do.call(paste, c(lapply(fac[by], as.character), sep = ":"))
      grp_of_row <- sub(": .*$", "", rownames(fam))
      gname <- unique(gkey)
      gname <- gname[gname %in% grp_of_row]
      gname <- pm_by_order(gname, gkey, fac[by])
      sets <- lapply(gname, function(g) fam[grp_of_row == g, , drop = FALSE])
      by_tab <- unique(fac[match(gname, gkey), by, drop = FALSE])
      rownames(by_tab) <- NULL
    }
    sets <- lapply(sets, pm_vs_last)
  }
  V <- stats::vcov(x)
  res <- pm_basis_joint(bs, sets, V, s)                     # (R/df-basis.R)
  out <- data.frame(df1 = res[, 1], df2 = res[, 2], statistic = res[, 3], p.value = res[, 4])
  if (any(!is.na(attr(res, "over")))) out$over <- attr(res, "over")
  if (!is.null(by_tab)) out <- cbind(by_tab, out)
  attr(out, "modelterm") <- s$modelterm
  attr(out, "hypothesis") <- if (is.null(ctrmatrix)) "equal means" else "contrasts"
  attr(out, "df_method") <- attr(res, "label")
  if (isTRUE(bs$user_vcov)) attr(out, "vcov") <- s$vcov
  attr(out, "survey_margins") <- s$survey_margins
  attr(out, "survey_weights") <- s$weights
  class(out) <- c("pm_joint", "data.frame")
  if (isTRUE(advice)) out <- pm_add_advice(out, pm_result_cautions(x),
                                           if (!is.null(out$over)) pm_common_cells_advice(),
                                           tryCatch(pm_advice_common(NULL, out$df2, 0, "none", "tests", health = FALSE),
                                                         error = function(e) NULL), pm_survey_advice(x))
  out
}

## Advice of a pm_joint() result: tests on common cells, and the fit's own (fit health, small df, singular fit,
## R/advice.R); Bayesian fits: the draws' advice
pm_joint_advice <- function(model, out, bayes) {
  rows <- list()
  if (!is.null(out$over) && any(!is.na(out$over))) rows$over <- pm_common_cells_advice()
  rows <- c(rows, if (bayes) pm_bayes_advice(model, nrow(pm_draws(model))) else
    c(pm_advice_common(model, out$df2, 0, "none", "tests"), list(pm_advice_mmrm_joint(model, out$df1, attr(out, "mmrm_k"), out$df2))))
  rows <- Filter(Negate(is.null), rows)
  if (length(rows)) do.call(rbind, unname(rows))
}

## 'F.ratio' (the name of the F statistic before 2.0.3) still reads the 'statistic' column
#' @exportS3Method "$" pm_joint
`$.pm_joint` <- function(x, name) {
  if (identical(name, "F.ratio") && !"F.ratio" %in% names(x)) name <- "statistic"
  .subset2(x, name)
}
#' @exportS3Method "[[" pm_joint
`[[.pm_joint` <- function(x, i, ...) {
  if (identical(i, "F.ratio") && !"F.ratio" %in% names(x)) i <- "statistic"
  NextMethod()
}

#' @exportS3Method print pm_joint
print.pm_joint <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  print(structure(x, class = "data.frame"), digits = digits, ...)
  svt <- pm_survey_text(attr(x, "survey_margins"), attr(x, "survey_weights"))
  if (!is.null(svt)) cat(svt, "\n", sep = "")
  pm_print_advice(x)
  invisible(x)
}

## The groups 'gname' in the order of the levels of the 'by' factors (the first fastest, as in the means), also where an
## empty cell comes first in the grid
pm_by_order <- function(gname, gkey, fac) {
  lev <- lapply(fac, function(v) if (is.factor(v)) as.integer(v) else match(v, unique(v)))
  gname[do.call(order, rev(lapply(unname(lev), `[`, match(gname, gkey))))]
}

## Contrasts over means spanning the same space as C, as each level used by C
## against the last of them.
pm_vs_last <- function(C) {
  used <- which(colSums(abs(C)) > 1e-12)
  if (length(used) < 2) return(C)
  k <- length(used)
  M <- matrix(0, k - 1, ncol(C), dimnames = list(colnames(C)[used[-k]], colnames(C)))
  M[cbind(seq_len(k - 1), used[-k])] <- 1
  M[, used[k]] <- -1
  M
}
