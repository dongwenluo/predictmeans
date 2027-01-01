#' Tests of Contrasts among Predicted Means
#'
#' @description
#' t tests (or permutation t tests) of given contrasts among the predicted means of a model term, with
#'   adjusted p-values, simultaneous limits and an optional joint test, for the models of \code{\link{predictmeans}}.
#'   Write contrasts by the names of the means with \code{\link{specify_contrast}}, or take a standard family
#'   (comparisons with a control, polynomial trends, ...) from \code{\link{contrast_family}}.
#' @usage
#' contrastmeans(model, modelterm, ctrmatrix, ctrnames=NULL, adj="none", permlist,
#'               vcov_adjust=TRUE,
#'               weights=c("equal", "proportional", "outer", "cells", "flat", "rows"),
#'               df_method=c("auto", "Kenward-Roger", "Satterthwaite", "containment",
#'       "between-within", "KR-expected", "KR-average", "inner-outer", "residual"),
#'               joint=FALSE, conf_level=0.95, vcov=NULL, equivalence=NULL,
#'               mean_type=NULL, equivalence_scale=c("comparison", "ratio", "response"), ...)
#' @param model A fitted model, as for \code{\link{predictmeans}}; or a \code{predictmeans()} result: its means,
#'   covariance and df method are used without the model (also after \code{saveRDS()}), with the same numbers as from
#'   the model. Then \code{modelterm} may be left out (\code{contrastmeans(result, contrasts)}), and \code{permlist}, \code{df_method}, \code{weights},
#'   \code{vcov}, \code{vcov_adjust} and \code{mean_type} can't be given (they are the result's). Results with
#'   means over empty cells, permutation and Bayesian results stop: pass the model. A \code{\link{semireg}()} fit: the
#'   contrasts of its means, smooths included, with the rules of its pairs (\code{\link{predictmeans}}); for means at
#'   other covariate values pass the result, e.g. \code{predictmeans(fit, "A", covariate = c(x = 5))}.
#' @param modelterm Name (in "quotes") of the model term whose means the contrasts compare, e.g. "A" or
#'   "A:B" (the order of the factors does not matter).
#' @param ctrmatrix The contrasts, as one of:
#'   \itemize{
#'   \item the name of a family of \code{\link{contrast_family}}, e.g. \code{"trt.vs.ctrl"} (each level against the
#'     first), \code{"poly"} or \code{"eff"}; for another reference level, families within groups (\code{by}) or
#'     interaction contrasts call \code{contrast_family()} itself;
#'   \item a matrix (or data frame) with one row per contrast and one column per mean, in their order or named by
#'     level (e.g. from \code{\link{specify_contrast}}; levels that are not given get weight 0);
#'   \item a numeric vector (one contrast), or a list of vectors whose names name the contrasts, e.g.
#'     \code{list("A - B" = c(A = 1, B = -1))}.
#'   }
#'   If it is missing, an edit window asks for it (interactive sessions only).
#' @param ctrnames Names of the contrasts, e.g. \code{c("A vs D", "C vs B")}; by default the row names of
#'   \code{ctrmatrix}.
#' @param adj The method for adjusting the p-values of the contrasts (within the set given, or within each level of the
#'   \code{by} factor of a \code{\link{contrast_family}(by = )} matrix). The choices are "none", "holm", "hochberg",
#'   "hommel", "bonferroni", "BH", "BY", "fdr", "sidak", "scheffe",
#'   "mvt" and "westfall", in any letter case. "sidak", "scheffe" (rank of \code{ctrmatrix}) and "mvt" (single-step
#'   multivariate t, the exact counterpart of SAS
#'   \code{ADJUST=SIMULATE}; needs package \pkg{mvtnorm}) are as in \pkg{emmeans}; "tukey" applies to all pairs only:
#'   use "mvt", which equals it there. With \code{permlist}, "mvt" gives the
#'   single-step and "westfall" the step-down max-|t| adjustment of the permutation p-values (Westfall and Young,
#'   1993); "westfall" needs \code{permlist}, and "scheffe" is not available with it.
#'   The default method is "none".
#' @param permlist A list from \code{\link{permmodels}}: each contrast is then tested by permutation, with p-value
#'   \eqn{(b + 1)/(B + 1)} (\eqn{b} of the \eqn{B} permuted |t| at least the observed one), and \code{df_method} is not
#'   used.
#'   With the result of \code{permmodels(method = "freedman-lane")} (\code{lm} and
#'   \code{aov} models), each contrast is tested by Freedman-Lane permutations of the model in which that contrast is
#'   0. With a \code{permlist}, \code{vcov_adjust} is not used (the permuted refits use the unadjusted covariance).
#' @param vcov_adjust For models fitted by REML (\code{lmer}, \code{lme}, \code{gls}) with Kenward-Roger df: if
#'   \code{TRUE} (the default), standard errors use the Kenward-Roger
#'   adjusted covariance matrix of the fixed effects, as SAS \code{DDFM=KR} and \pkg{emmeans} do, to go with the
#'   Kenward-Roger degrees of freedom. \code{FALSE} uses the unadjusted covariance and reproduces results of
#'   predictmeans 1.x. It has no effect for other models.
#' @param weights Passed to \code{\link{Kmatrix}}: how the cells of factors not in \code{modelterm} are weighted when
#'   averaging
#'   over them (\code{"equal"}, the default, \code{"proportional"}, \code{"outer"}, \code{"cells"} or \code{"flat"}).
#'   Or your own weights: a named numeric vector over the levels of one factor averaged over, e.g.
#'   \code{c(L = 2, M = 1, H = 1)}, or a data frame of factor columns and a numeric \code{weight} (see
#'   \code{\link{Kmatrix}}).
#'   \code{"rows"}: average over the data rows, each with its own other factors and covariates (G-computation;
#'   see \code{\link{Kmatrix}}).
#' @param df_method Denominator df, by method or as one number (a fixed df, \code{Df} before 2.0): \code{"auto"}
#'   (Kenward-Roger for REML fits of \code{lmer}, \code{lme} and \code{gls},
#'   Satterthwaite for ML fits and for \code{gam} fits with random effects), \code{"Kenward-Roger"},
#'   \code{"Satterthwaite"} or \code{"containment"} (SAS \code{DDFM=CONTAIN}), and
#'   for \code{lmer}, \code{lme} and \code{gls} models \code{"between-within"} (SAS \code{DDFM=BETWITHIN}), and
#'   \code{"KR-expected"} (Kenward-Roger with the expected information, as \pkg{pbkrtest}; \code{"Kenward-Roger"} uses
#'   the observed information, as SAS \code{DDFM=KR}), \code{"KR-average"} (the average information, as Genstat); for
#'   \code{lme} and \code{gls} also \code{"Satterthwaite"},
#'   \code{"Kenward-Roger"}, \code{"KR-expected"}, \code{"KR-average"} and \code{"containment"} (\pkg{nlme}'s or the
#'   residual df, as
#'   predictmeans 1.x); see \code{\link{predictmeans}}.
#' @param joint Logical: also test all the contrasts together (all of them zero), as \code{\link{pm_joint}} does: an F
#'   test with Kenward-Roger (REML fits, the scaled F of Kenward and Roger, 1997) or Satterthwaite (ML fits)
#'   denominator df, the residual df for other models (normal-based, i.e. chi-square /
#'   df1, when there is none). Contrasts that are linear combinations of others are dropped, so \code{df1} is the rank
#'   of \code{ctrmatrix}. With \code{permlist}, also a permutation p-value of the joint Wald F statistic, from the same
#'   permutations (for Freedman-Lane, the model with all the contrasts zero). For a Bayesian fit
#'   (\code{\link{pm_draws}}): the posterior region through 0 in place of the F test (\code{df1}, \code{d2},
#'   \code{p.contour}; see \code{\link{pm_joint}}). The default is \code{FALSE}.
#' @param conf_level Confidence level of the limits of the contrasts (\code{level = 0.05} before 2.0); the tests
#'   are at the significance level \code{1 - conf_level}. The limits are t limits of each contrast, or with
#'   \code{permlist} permutation-t limits:
#'   estimate +- c SE, with c the critical value of the permutation test (the k-th largest permuted |t|,
#'   k = floor((1 - conf_level) (nperm + 1))). With \code{adj} "bonferroni", "sidak", "scheffe" or "mvt" (with
#'   \code{permlist}:
#'   "bonferroni", "sidak", "mvt" or "westfall", from the largest permuted |t| of the contrasts) the table also has
#'   \code{adj.conf.low} and \code{adj.conf.high} (\code{adj.lower.CL}, \code{adj.upper.CL} in the 1.x table):
#'   simultaneous limits that exclude 0 exactly when the adjusted
#'   p-value is below \code{1 - conf_level}, as \pkg{emmeans}' \code{confint()} and SAS \code{AdjLower}/\code{AdjUpper}.
#'   The
#'   step-down and false discovery rate methods have none.
#' @param vcov Optional covariance of the coefficients to use instead of the model's. For \code{lm}, \code{aov}
#'   and \code{glm} models: \code{"HC0"}, \code{"HC1"}, \code{"HC2"} or \code{"HC3"} (heteroscedasticity-consistent,
#'   as \code{sandwich::vcovHC()}), or a one-sided formula naming a cluster variable of the data, e.g. \code{~ Block}
#'   (cluster-robust CR1, as \code{sandwich::vcovCL()}). For any model: a covariance matrix of the coefficients, or
#'   a function that returns one from the model (for mixed models e.g. from the \pkg{clubSandwich} package). The
#'   degrees of freedom stay those of the model (the residual df; for \code{lmer} Kenward-Roger or Satterthwaite df
#'   computed from the model), and \code{vcov_adjust} is not used. With a \code{permlist}, \code{vcov} is not used
#'   (for robust permutation tests see \code{permmodels(robust = TRUE)}). The default \code{NULL} uses the model's
#'   covariance.
#' @param equivalence Optional equivalence margins for equivalence tests (two one-sided t tests, TOST) of the
#'   contrasts: a positive number \eqn{d} (equivalence region \eqn{-d} to \eqn{d}) or \code{c(lower, upper)}, on the
#'   scale of the comparisons (the link scale for GLMs: e.g. log ratios). The TOST p-value is the larger of the two
#'   one-sided p-values; below \code{1 - conf_level}, the contrast lies within the margins (as emmeans'
#'   \code{test(..., side = "equivalence")}). Not adjusted for multiplicity; with a \code{permlist} it is
#'   normal-based.
#'   \code{c(-d, Inf)} gives a non-inferiority test (one one-sided t test of H0: difference \eqn{\le -d}; the
#'   \code{p.equiv} column is its p-value) and \code{c(-Inf, d)} a non-superiority test; the printed note says
#'   which.
#' @param equivalence_scale The scale of \code{equivalence}: \code{"comparison"} (the default) or \code{"ratio"}
#'   (ratios of log, logit or Cox contrasts whose weights sum to 0, as in \code{\link{predictmeans}}), or
#'   \code{"response"} (the contrasts of the back-transformed means: "at most 0.05 below the control in probability";
#'   not with a \code{permlist} or for Bayesian fits).
#' @param mean_type For an mgcv gam with several linear predictors (\code{gaulss}, \code{multinom}, ...): \code{"lp2"},
#'   \code{"lp3"}, ... compares the means of that predictor, on its own scale (as in \code{\link{predictmeans}});
#'   \code{NULL} (the default) the first.
#' @param ... Not used: arguments removed in 2.0 (\code{Df}, \code{level}) stop with their 2.0 spelling.
#' @return
#' An object of class \code{"contrastmeans"}, a list. \code{print()} shows the contrasts, \code{tidy()} and
#' \code{as.data.frame()} return the table \code{contrasts} (\code{what = "joint"}: the joint test). Its first
#' components are those of 1.x:
#' \item{The t tests of the specified contrasts}{A table (rounded to 4 decimals) of the t tests of the contrasts,
#'   with the adjusted p-value in \code{Pr(>|t|)}.}
#' \item{K}{A contrast matrix.}
#' \item{Joint F test of the contrasts}{With \code{joint = TRUE}: \code{df1}, \code{df2}, \code{statistic}
#'   (the F ratio) and \code{p.value} of the joint test (and \code{Perm_p_value} with \code{permlist}).}
#' and then the tables in the layout of \code{\link{predictmeans}}, unrounded:
#' \item{contrasts}{One row per contrast: \code{contrast} (its name), \code{over} (contrasts of means over empty
#'   cells: the cells used), \code{estimate}, \code{std.error}, \code{df}, \code{statistic} (t),
#'   \code{p.value} (unadjusted; with \code{permlist} the permutation p-value), \code{p.adj} (adjusted by
#'   \code{adj}), \code{p.equiv} (with \code{equivalence}), \code{conf.low}, \code{conf.high},
#'   \code{adj.conf.low}, \code{adj.conf.high} (simultaneous, with the adjustments that have them),
#'   \code{p.method}, and for a log or logit scale (link, or a log response) \code{ratio} or
#'   \code{odds.ratio} (Cox: \code{hazard.ratio}, survreg: \code{time.ratio}) with its SE (delta method) and its
#'   limits (simultaneous ones too) when the weights of every contrast sum to zero. When the means are
#'   back-transformed: \code{response}, the same contrast of the back-transformed means (a difference of
#'   probabilities, of counts, ...; an interaction contrast: a difference of such differences), with
#'   \code{response.std.error} (delta method), \code{response.conf.low} and \code{response.conf.high} (profile
#'   limits), as in the pairs of \code{\link{predictmeans}}. A result made with \code{bias_adjust} or \code{average = "response"} keeps them.}
#' \item{joint}{With \code{joint = TRUE}: the joint test, unrounded.}
#' \item{settings}{\code{modelterm}, \code{level} (significance level, \code{1 - conf_level}), \code{adjust},
#'   \code{df_method}, \code{vcov_adjust}, \code{vcov},
#'   \code{equivalence}, \code{nperm}, \code{model_class}, \code{version}.}
#' @references
#' Hothorn, T., Bretz, F. and Westfall, P. (2008), \emph{Simultaneous inference in general parametric models},
#'   Biometrical Journal, 50(3), 346--363.
#'
#' Venzon, D. J. and Moolgavkar, S. H. (1988), \emph{A method for computing profile-likelihood-based confidence
#'   intervals}, Applied Statistics, 37(1), 87--94.
#' @seealso \code{\link{specify_contrast}}, \code{\link{contrast_family}}, \code{\link{pm_joint}},
#' \code{\link{predictmeans}}, \code{\link{tidy.predictmeans}}, \code{\link{advice}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lme(yield ~ nitro*Variety, random=~1|Block/Variety, data=Oats)
#'
#' # 1. Enter a contrast matrix in an edit window (interactive sessions only)
#' if (interactive()) contrastmeans(fm, "nitro:Variety")
#'  
#' # 2. Give the contrast matrix: Victory - Golden Rain at nitro 0, Victory at 0 - Marvellous at 0.4
#' cm <- rbind(c(-1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0), 
#'             c(0, 0, 1, 0, 0, 0, 0, -1, 0, 0, 0, 0))
#' contrastmeans(fm, "nitro:Variety", ctrmatrix=cm)
#'
#' # 3. ... a family by its name (each nitrogen level against the first), or contrasts by level name
#' contrastmeans(fm, "nitro", ctrmatrix="trt.vs.ctrl", adj="holm")
#' contrastmeans(fm, "Variety", ctrmatrix=list("M - V"=c(Marvellous=1, Victory=-1)))
#'
#' # 4. ... and both contrasts of cm tested together (an F test with 2 numerator df)
#' ct <- contrastmeans(fm, "nitro:Variety", ctrmatrix=cm, joint=TRUE)
#' ct
#' as.data.frame(ct)
#'
#' # 5. Contrasts of a saved result, without the model; the change of a probability against the
#' # first period
#' gm <- glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial,
#'   data = cbpp)
#' pm <- predictmeans(gm, "period")
#' contrastmeans(pm, "trt.vs.ctrl", adj="holm")$contrasts[c("contrast", "odds.ratio", "response",
#'   "response.conf.low", "response.conf.high", "p.adj")]
#' @name contrastmeans
NULL

#' @export
contrastmeans <- function(model, modelterm, ctrmatrix, ctrnames=NULL, adj="none", permlist, vcov_adjust=TRUE,
                          weights=c("equal", "proportional", "outer", "cells", "flat", "rows"),
                          df_method=c("auto", "Kenward-Roger", "Satterthwaite", "containment", "between-within", "KR-expected", "KR-average", "inner-outer", "residual"),
                          joint=FALSE, conf_level=0.95, vcov=NULL, equivalence=NULL,
                          mean_type=NULL, equivalence_scale=c("comparison", "ratio", "response"), ...) {
  pm_defunct("contrastmeans", match.call(), strict = TRUE, formals_of = formals(sys.function()))
  pm_refuse_other_result(model, "contrastmeans")
  # the scale of the margins rides on them (R/vcov.R); checked against the contrasts once they are known
  equivalence_scale <- match.arg(equivalence_scale)
  if (!is.null(equivalence)) equivalence <- structure(equivalence, scale = equivalence_scale)
  if (inherits(model, "predictmeans")) {          # contrasts of a result's means (C1)
    # (a result has one term: contrastmeans(result, contrasts) is contrastmeans(result, ctrmatrix = contrasts))
    if (!missing(modelterm) && missing(ctrmatrix) && !identical(modelterm, model$settings$modelterm) &&
        (!is.character(modelterm) || identical(modelterm %in% eval(formals(contrast_family)$family), TRUE))) {
      ctrmatrix <- modelterm
      modelterm <- model$settings$modelterm
    }
    given <- c("permlist", "vcov_adjust", "df_method", "vcov", "weights", "mean_type")
    env <- environment()
    given <- given[!vapply(given, function(a) eval(call("missing", as.name(a)), env), logical(1))]
    return(pm_contrastmeans_result(model, if (!missing(modelterm)) modelterm, if (!missing(ctrmatrix)) ctrmatrix,
                                   ctrnames, adj, conf_level, equivalence, joint, given))
  }
  if (inherits(model, "semireg")) {               # the contrasts of its means, smooths included
    r <- pm_semireg_result(model, modelterm, "contrastmeans", weights = weights, df_method = df_method,
                           vcov_adjust = vcov_adjust, vcov = vcov, mean_type = mean_type,
                           permlist = if (!missing(permlist)) permlist)
    out <- pm_contrastmeans_result(r, NULL, if (!missing(ctrmatrix)) ctrmatrix, ctrnames, adj, conf_level, equivalence,
                                   joint, character(0))
    out$settings$from_result <- NULL
    return(pm_add_advice(out, pm_sr_fit_conv_advice(model)))
  }
  model <- pm_lp_arg(model, mean_type, "contrastmeans")       # "lp2", ...: a predictor of a gam (R/adapter.R)
  level <- pm_conf_alpha(conf_level)
  vcov_adjust_default <- missing(vcov_adjust)
  dfa <- pm_df_arg(df_method, eval(formals(sys.function())$df_method))
  df_method <- dfa$method
  df_user <- !is.null(dfa$Df)
  if (df_user) Df <- dfa$Df
  pm_equiv_margins(equivalence)                  # check early
  # the families: the groups of contrast_family(by = ) (attr "family", one per row), else all rows one family
  fam_lab <- if (!missing(ctrmatrix)) attr(ctrmatrix, "family")
  fam_by <- if (!missing(ctrmatrix)) attr(ctrmatrix, "family_by")
  op <- options(scipen = 6)
  on.exit(options(op), add = TRUE)

  mv <- pm_mv_front(pm_means_model(model), if (missing(modelterm)) NULL else modelterm)
  model <- mv$model
  if (mv$auto) {
    term0 <- modelterm
    ctr0 <- if (!missing(ctrmatrix)) ctrmatrix
    modelterm <- mv$modelterm
  }

  if (is.null(ctrnames) || all(ctrnames%in%c("NULL", ""))) {
    ctrnames <- NULL
  }
  weights <- pm_weights_arg(weights)
  # survey margins (svyglm, weights = "rows"): their SEs include the covariate mix, made once in predictmeans()
  # (R/survey-margins.R); the contrasts of that result
  if (!missing(ctrmatrix) && pm_svy_margins_wanted(model, weights, if (!missing(permlist)) permlist, vcov)) {
    r <- predictmeans(model, modelterm, weights = weights, adj = "none", conf_level = conf_level,
                      df_method = if (df_user) Df[1] else df_method)
    return(contrastmeans(r, ctrmatrix = ctrmatrix, ctrnames = ctrnames, adj = adj, conf_level = conf_level,
                         equivalence = equivalence, equivalence_scale = equivalence_scale, joint = joint))
  }
  adj <- pm_match_adj(adj, tukey = FALSE, westfall = TRUE)
  if (adj == "westfall" && missing(permlist)) {
    stop("adj = \"westfall\" (step-down max-|t|) needs permutation p-values ('permlist'); without them use ",
         "\"mvt\" (single step) or \"holm\".", call. = FALSE)
  }
  modelterm <- pm_modelterm_arg(model, modelterm)
  km <- Kmatrix(model, modelterm, weights=weights)
  KK <- km$K
  termsLabel <- rownames(KK)
  if (missing(ctrmatrix)) {
    if (!interactive()) {
      stop("Please supply 'ctrmatrix'; the contrast editor needs an interactive session.")
    }
    ques <- paste("\nHow many contrasts you want set up for ", sQuote(modelterm), "? ", sep="")
    nctr <- as.integer(readline(ques))
    nrK <- length(termsLabel)
    xnew <- matrix(rep(0, nctr*nrK), ncol=nrK)
    colnames(xnew) <- termsLabel
    xnew <- edit(xnew)
    ctrmatrix <- xnew[1:nctr, 1:nrK, drop=FALSE]
    rownames(ctrmatrix) <- ctrnames
    if (!(all(rowSums(ctrmatrix)==0)))  {
      cat("\n", "The contrast matrix is:\n\n")
      print(ctrmatrix)
      cat("\n\n")
      stop("\n", "Please check the row",  sQuote(which(rowSums(ctrmatrix)!=0)), "of the contrast matrix!\n\n")
    }
  } else {
    if (mv$auto) {                     # (several responses: the contrasts of the term, made for each response)
      ctrmatrix <- pm_mv_ctrmatrix(ctrmatrix, mv, termsLabel, ctrnames)
      fam_lab <- attr(ctrmatrix, "family")
      fam_by <- attr(ctrmatrix, "family_by")
    } else ctrmatrix <- pm_ctrmatrix_arg(ctrmatrix, termsLabel, km, ctrnames)
    attr(ctrmatrix, "family") <- attr(ctrmatrix, "family_by") <- NULL       # (read above: fam_lab, fam_by)
    nctr <- nrow(ctrmatrix)
  }
  if (all((is.null(dim(ctrmatrix)) | dim(ctrmatrix)[1]==1), missing(permlist)))  {
    adj <- "none"
  }

  # Means for missing cells (NaN rows of K) or other non-estimable means can
  # only be left out of a contrast, not used in it.
  est_flag <- attr(KK, "estimable")
  if (is.null(est_flag)) est_flag <- rep(TRUE, nrow(KK))
  bad_row <- !est_flag | apply(KK, 1, function(r) any(is.na(r)))
  used_bad <- colSums(abs(ctrmatrix[, bad_row, drop=FALSE])) > 0
  if (any(used_bad)) {
    stop("The contrast(s) use mean(s) that cannot be estimated: ",
         paste(termsLabel[bad_row][used_bad], collapse=", "))
  }
  KK[bad_row, ] <- 0
  inf <- pm_inference(model, df_method, vcov_adjust, vcov_adjust_default, vcov,
                      permlist = if (!missing(permlist)) permlist)          # R/inference.R
  mp <- inf$mp
  K <- pm_K_cols(KK, mp)
  rK <- ctrmatrix%*%K
  # contrasts with a mean over empty cells: on the cells all their means have (R/empty-cells.R)
  cr <- pm_common_rows(km$empty_cells, ctrmatrix, rK, colnames(K))
  rK <- cr$L
  # (which cells each contrast uses: column 'over' and the advice contrast_common_cells, R/advice.R)

  # the means on the response scale (as predictmeans(): R/tidy.R), for the contrasts of probabilities, counts, ...
  rsp <- if (!pm_is_bayes(model)) pm_response_means(model, K, mp)
  if (!is.null(equivalence)) {
    if (identical(equivalence_scale, "response") && (pm_is_bayes(model) || !missing(permlist))) {
      stop("equivalence_scale = \"response\" is not available ", if (!missing(permlist)) "with a permlist" else
        "for this model", ": give the margins on the scale of the comparisons.", call. = FALSE)
    }
    equivalence <- pm_equiv_arg(equivalence, attr(equivalence, "scale"),
                                kind = tryCatch(pm_contrast_kind(model, ctrmatrix), error = function(e) NULL),
                                has_response = !is.null(rsp), fun = "contrastmeans")
  }
  # Bayesian fits: the contrasts summarised from the draws (R/bayes-means.R)
  if (pm_is_bayes(model)) {
    pm_bayes_cat_refuse(model, "contrastmeans()")
    return(pm_bayes_contrasts(model, K, rK, ctrmatrix, cr, modelterm, adj, level, equivalence, joint = isTRUE(joint)))
  }
  if (missing(permlist) && !df_user) Df <- inf$df(rK, modelterm)
  if (!mv$auto) pm_mv_scheffe(model, adj, rK)

  cm <- rK%*%mp$coef
  vcovm <- mp$vcov
  vcov.contr <- rK %*% tcrossprod(vcovm, rK)
  ses <- sqrt(diag(vcov.contr))
  cm[cr$na] <- NA                 # no cells in common
  ses[cr$na] <- NA
  # contrasts that use completely separated rows: the estimate is its limit, no SE or test (R/fit-health.R)
  health <- pm_fit_health(model)
  sa <- pm_separated_apply(rK, health, cm, ses)
  cm <- sa$est
  ses <- sa$se
  t.v <- cm/ses
  nr <- nrow(rK)
  if (length(fam_lab) != nr) fam_lab <- fam_by <- NULL
  fam_vec <- if (is.null(fam_lab)) rep("all", nr) else as.character(fam_lab)
  dv <- t(1/ses)
  cor.contr <- as.matrix(vcov.contr * (t(dv) %*% dv))

  if (missing(permlist)) {
    se_mean <- sqrt(pmax(rowSums((K %*% vcovm) * K), 0))
    tt <- pm_contrast_t(ctrmatrix, cm, ses, se_mean, cor.contr, Df, adj, level, fam_vec, equivalence, cr,
                        pm_contrast_kind(model, ctrmatrix), inf$vcov_label,
                        rsp = if (!is.null(rsp)) c(rsp, list(
                          df = if (df_user) Df else if (is.null(inf$io)) function(D) as.numeric(inf$df(D, modelterm)),
                          mdf = function(G) as.numeric(inf$df(G %*% K, modelterm)))))
    tab <- tt$tab
    out.put <- tt$out.put
    eqm <- pm_equiv_margins(equivalence)
    }else{
  	nsim <- pm_perm_n(permlist)
  if (adj == "scheffe") stop("adj = \"scheffe\" is not available for permutation p-values; use another 'adj'.",
                             call. = FALSE)
  # permutation p-values; for adj = "mvt" / "westfall" the joint permutation
  # distribution of the contrasts' |t| (max-|t|, Westfall-Young)
  maxt <- nrow(rK) > 1 && adj %in% pm_perm_maxt_methods
  fam <- pm_perm_family(permlist, rK, model, abs(as.vector(t.v)), 1, joint = TRUE, wald = isTRUE(joint))
  per.p <- fam$p
  per.p[is.na(ses)] <- NA                                   # (no SE: no test)
  p_raw <- per.p
  fams <- pm_families(fam_vec, est = !is.na(as.vector(cm)) & !is.na(ses))
  if (nrow(rK) > 1 && adj != "none") {
    per.p <- pm_adjust_p(adj, t.v, per.p, rep(NA_real_, nr), fams, perm_T = list(obs = fam$obs, T = fam$T,
                                                                                   exact = fam$exact))
  }
  # permutation-t limits of each contrast, and simultaneous ones with the
  # adjustments that have them (max-|t|, bonferroni, sidak; R/p-adjust.R)
  # (each contrast's limits from the statistics its p-value counts: Tp, one reduced model per contrast)
  Tp <- if (!is.null(fam$Tp)) fam$Tp else fam$T
  crit <- pm_perm_crit(Tp, level, exact = isTRUE(fam$exact))
  ci_se <- if (!is.null(fam$se)) fam$se else ses   # robust permlist: HC3 SEs
  crit_adj <- if (nrow(rK) > 1) pm_adjust_crit(adj, level, rep(NA_real_, nr), fams, T = fam$T, exact = isTRUE(fam$exact),
                                               Tp = Tp)
  eqm <- pm_equiv_margins(equivalence)
  p_equiv <- if (!is.null(eqm)) pm_tost(as.vector(cm), ses, Inf, eqm)       # normal-based
  tab <- pm_contrast_table(rownames(ctrmatrix), cm, ses, rep(NA_real_, nr), t.v, p_raw, per.p, crit, ci_se, crit_adj,
                           p_equiv, if (identical(attr(permlist, "resampling"), "parametric bootstrap")) "bootstrap" else
                             "permutation", cr, pm_contrast_kind(model, ctrmatrix))
  if (!is.null(rsp)) tab <- pm_contrast_response(tab, ctrmatrix, rsp)
  out.put <- pm_contrast_legacy(tab, rownames(ctrmatrix), perm = TRUE)
  attr(out.put,"Note") <- paste0("The permuted p-value is obtained using ", sQuote(nsim), " permutations",
                                 if (nrow(rK) > 1 && adj != "none") paste0(", adjusted by ", sQuote(adj), " method"),
                                 if (maxt) paste0(" (", if (adj == "westfall") "step-down" else "single-step",
                                                  " max-|t| of the permutations)"), ".")
  }
  out <- list("The t tests of the specified contrasts"=round(out.put, 4), "K"=ctrmatrix)
  jt_raw <- NULL
  if (isTRUE(joint)) {
    # all the contrasts together: the F test of pm_joint(), and with a
    # permlist the permutation p-value of the joint Wald F
    jt <- pm_joint(model, if (mv$auto) term0 else modelterm, ctrmatrix = if (mv$auto) ctr0 else ctrmatrix,
                   df_method = if (df_user) Df[1] else df_method,
                   weights = weights, vcov = vcov, advice = FALSE)
    if (!missing(permlist)) jt$Perm_p_value <- pm_perm_p(fam$Fobs, fam$F, fam$exact)
    jj <- pm_contrast_joint(jt, nrow(ctrmatrix), if (!missing(permlist)) nsim)
    jt_raw <- jj$raw
    out[["Joint F test of the contrasts"]] <- jj$table
  }
  # the stable tables (the 1.x elements above keep their places)
  out$contrasts <- pm_col_order(tab, "contrast")          # (R/tidy.R)
  out$joint <- jt_raw
  out$settings <- list(modelterm = modelterm, level = level, adjust = adj,
                       df_method = if (!missing(permlist)) "permutation" else if (df_user) "user" else inf$label,
                       df_cases = pm_df_cases(inf, user = df_user || !missing(permlist)),
                       vcov_adjust = isTRUE(inf$vcov_adjust),
                       vcov = if (is.null(inf$vcov_label)) "model" else inf$vcov_label,
                       families = if (is.null(fam_by)) NULL else list(by = fam_by, n = length(unique(fam_vec))),
                       source = pm_fb_label(model), mean_type = mean_type,
                       covariates = pm_cov_fixed(km$fctnames, unlist(strsplit(modelterm, ":"))),
                       equivalence = eqm, nperm = if (!missing(permlist)) nsim else NA_integer_,
                       model_class = pm_class_label(model),
                       version = as.character(utils::packageVersion("predictmeans")),
                       weights = pm_weights_label(weights))
  out$settings <- c(out$settings, pm_mv_settings(model))      # (several responses: R/multi-response.R)
  out$settings$user_weights <- km$user_weights     # (weights = your own: the combinations and their scaled weights)
  class(out) <- "contrastmeans"
  out <- pm_add_advice(out, pm_advice_semer(model, "contrasts", unlist(strsplit(modelterm, ":")), weights = weights),
                       if (is.null(vcov)) pm_advice_gam_df(model, diffs = rK, used = tab$df,
                                                           method = out$settings$df_method,
                                                           what = "contrasts"),
                       pm_contrast_advice(model, tab, adj, out$settings$df_cases, out$settings$vcov, health),
                       if (isTRUE(joint) && is.null(vcov) && (missing(permlist) || !pm_perm_given(permlist))) {
                         pm_advice_mmrm_joint(model, jt$df1, attr(jt, "mmrm_k"), jt$df2)
                       },
                       pm_advice_survey(model, utils::modifyList(out$settings, list(weights = pm_weights_label(weights))),
                                        NULL), if (!mv$auto) pm_advice_responses(out$settings, ctrmatrix))
  out
}

## The joint F test of contrastmeans(joint = TRUE): the 1.x table (rounded, with its note) and the raw one
pm_contrast_joint <- function(jt, nctr, nsim = NULL) {
  raw <- jt
  rownames(raw) <- NULL
  jt[] <- lapply(jt, function(v) if (is.numeric(v)) round(v, 4) else v)
  rownames(jt) <- paste0("all contrasts", if (nrow(jt) > 1) paste0(" (", jt[[1]], ")"))      # (one test per response)
  attr(jt, "Note") <- paste0("F test of all the contrasts together (", nctr, " contrasts, rank ", jt$df1,
                             "; denominator df: ", attr(jt, "df_method"),
                             if (!is.null(attr(jt, "vcov"))) paste0("; covariance: ", attr(jt, "vcov")), ")",
                             if (!is.null(nsim)) paste0("; Perm_p_value from ", sQuote(nsim), " permutations"), ".")
  list(table = jt, raw = raw)
}

## contrastmeans() of a predictmeans() result (C1): the result's means, covariance and settings; df exactly as from
## the model through the result's df basis (R/df-basis.R), which stops (pass the model) when the result has none.
pm_contrastmeans_result <- function(x, modelterm, ctrmatrix, ctrnames, adj, conf_level, equivalence, joint, given) {
  s <- x$settings
  if (length(given)) {
    stop("contrastmeans() of a predictmeans() result uses the result's settings; ", paste(sQuote(given), collapse = ", "),
         " can't be given here (pass the model to change them).", call. = FALSE)
  }
  if (!is.null(modelterm) && !identical(modelterm, s$modelterm)) {
    stop("This result holds the means of ", sQuote(s$modelterm), ", not ", sQuote(modelterm), ".", call. = FALSE)
  }
  if (is.null(ctrmatrix)) stop("Please supply 'ctrmatrix'.", call. = FALSE)
  bs <- pm_result_basis(x, "contrastmeans")
  b <- stats::coef(x)
  levs <- names(b)
  ctrmatrix <- pm_ctrmatrix_arg(ctrmatrix, levs, x, ctrnames)
  fam_lab <- attr(ctrmatrix, "family")
  fam_by <- attr(ctrmatrix, "family_by")
  attr(ctrmatrix, "family") <- attr(ctrmatrix, "family_by") <- NULL
  ok <- x$means$estimable %in% TRUE
  used_bad <- colSums(abs(ctrmatrix[, !ok, drop = FALSE])) > 0
  if (any(used_bad)) stop("The contrast(s) use mean(s) that cannot be estimated: ",
                          paste(levs[!ok][used_bad], collapse = ", "), call. = FALSE)
  adj <- pm_match_adj(adj, tukey = FALSE, westfall = TRUE)
  if (adj == "westfall") stop("adj = \"westfall\" needs permutation p-values: pass the model and a 'permlist'.",
                              call. = FALSE)
  nr <- nrow(ctrmatrix)
  if (nr == 1) adj <- "none"
  level <- pm_conf_alpha(conf_level)
  # completely separated means (at -Inf or +Inf): a contrast that uses them is at its limit, without SE or test, as
  # from the model (pm_separated_apply(), R/fit-health.R); NA where their limits work against each other
  sep <- is.infinite(b)
  lim <- ctrmatrix[, sep, drop = FALSE] * rep(sign(b[sep]), each = nr)
  up <- rowSums(lim > 0) > 0
  dn <- rowSums(lim < 0) > 0
  b[!ok | sep] <- 0
  V <- stats::vcov(x)
  V[!ok, ] <- 0
  V[, !ok] <- 0
  ct <- pm_basis_contrasts(bs, ctrmatrix, b, V, s)          # (R/df-basis.R)
  cm <- ct$est
  ses <- ct$se
  cm[up | dn] <- ifelse(up & dn, NA, ifelse(up, Inf, -Inf))[up | dn]
  ses[up | dn] <- NA
  pm_mv_scheffe(NULL, adj, ctrmatrix %*% bs$K, bs$mv, s$response_factor)      # (R/multi-response.R)
  if (length(fam_lab) != nr) fam_lab <- fam_by <- NULL
  fam_vec <- if (is.null(fam_lab)) rep("all", nr) else as.character(fam_lab)
  kind <- if (any(abs(rowSums(ctrmatrix)) > 1e-8)) NULL else bs$kind
  if (!is.null(equivalence)) {
    equivalence <- pm_equiv_arg(equivalence, if (is.null(attr(equivalence, "scale"))) "comparison" else
      attr(equivalence, "scale"), kind = kind, has_response = !is.null(bs$response),
      fun = "contrastmeans")
  }
  tt <- pm_contrast_t(ctrmatrix, cm, ses, sqrt(diag(V)), ct$R, ct$df, adj, level, fam_vec,
                      equivalence, ct$cr, kind, if (isTRUE(bs$user_vcov)) s$vcov, rsp = pm_result_response(x, bs, V))
  out <- list("The t tests of the specified contrasts" = round(tt$out.put, 4), "K" = ctrmatrix)
  jt_raw <- NULL
  if (isTRUE(joint)) {
    jj <- pm_contrast_joint(pm_joint(x, ctrmatrix = ctrmatrix), nr)
    jt_raw <- jj$raw
    out[["Joint F test of the contrasts"]] <- jj$table
  }
  out$contrasts <- pm_col_order(tt$tab, "contrast")
  out$joint <- jt_raw
  out$settings <- list(modelterm = s$modelterm, level = level, adjust = adj, df_method = ct$label,
                       df_cases = s$df_cases, vcov_adjust = ct$adjusted, vcov = s$vcov,
                       families = if (is.null(fam_by)) NULL else list(by = fam_by, n = length(unique(fam_vec))),
                       source = s$source, mean_type = s$mean_type, covariates = s$covariates,
                       equivalence = pm_equiv_margins(equivalence), nperm = NA_integer_, model_class = s$model_class,
                       version = as.character(utils::packageVersion("predictmeans")), weights = s$weights,
                       from_result = TRUE)
  out$settings$user_weights <- s$user_weights
  out$settings$survey_margins <- s$survey_margins
  class(out) <- "contrastmeans"
  adv <- tryCatch(pm_contrast_advice(NULL, tt$tab, adj, s$df_cases, s$vcov, health = FALSE), error = function(e) NULL)
  pm_add_advice(out, pm_result_cautions(x), adv, pm_survey_advice(x), pm_advice_responses(s, ctrmatrix))
}

## The t tests of contrastmeans(), of a model or of a predictmeans() result: unadjusted and adjusted p-values within
## the families (one, or one per group of contrast_family(by = ); R/p-adjust.R; Scheffe with the rank of the contrasts
## of each family that are tested), each contrast's limits and the simultaneous ones that agree with the adjusted
## p-values, the equivalence p-values; the table (pm_contrast_table()), with the contrasts of the back-transformed
## means ('rsp', pm_contrast_response()), and the 1.x table read from it.
pm_contrast_t <- function(ctrmatrix, cm, ses, se_mean, cor.contr, Df, adj, level, fam_vec, equivalence, cr, kind,
                          vcov_label = NULL, rsp = NULL) {
  nr <- nrow(ctrmatrix)
  size <- sqrt(as.vector(ctrmatrix^2 %*% se_mean^2))
  same <- pm_same_by_model(as.vector(cm), ses, size)           # (nothing to test: R/predictmeans-stages.R)
  cm[same] <- ses[same] <- 0
  t.v <- replace(as.vector(cm)/ses, same, NA)
  Df <- rep_len(as.numeric(Df), nr)
  p_raw <- 2*stats::pt(-abs(t.v), Df)
  ok_c <- !is.na(as.vector(cm)) & !is.na(ses) & !same
  fams <- pm_families(fam_vec, est = ok_c, need_rank = adj == "scheffe", L = ctrmatrix)
  p_adj <- pm_adjust_p(adj, t.v, p_raw, Df, fams, R = cor.contr)
  crit <- stats::qt(1 - level/2, Df)
  crit_adj <- pm_adjust_crit(adj, level, Df, fams, R = cor.contr)
  eqm <- pm_equiv_margins(equivalence)
  on_resp <- identical(attr(eqm, "scale"), "response")
  p_equiv <- if (!is.null(eqm) && !on_resp) pm_tost(as.vector(cm), ses, Df, eqm)
  tab <- pm_contrast_table(rownames(ctrmatrix), cm, ses, Df, t.v, p_raw, p_adj, crit, ses, crit_adj, p_equiv, "t", cr,
                           kind)
  if (!is.null(rsp)) tab <- pm_contrast_response(tab, ctrmatrix, rsp, level, adj, fams, if (on_resp) eqm)
  out.put <- pm_contrast_legacy(tab, rownames(ctrmatrix), perm = FALSE)
  attr(out.put, "Note") <- paste("The p-value is adjusted by", sQuote(adj), "method, if p-value = 0 means p-value < 0.0001.")
  if (!is.null(vcov_label)) {
    attr(out.put, "Note") <- paste0(attr(out.put, "Note"), " Standard errors from the covariance given by 'vcov' (",
                                    vcov_label, ").")
  }
  list(tab = tab, out.put = out.put)
}

## The means that contrasts combine, back-transformed by the model's own rule (as predictmeans() without 'trans'):
## mu, their SEs, the gradient J (rows d mu / d b), the covariance V of the coefficients, the working scale of their
## limits and the means' covariance on it, Vw (R/response-limits.R); NULL when the means are on the response scale already.
pm_response_means <- function(model, K, mp) {
  tr <- if (!inherits(model, "pm_catfit")) pm_default_trans(model)
  if (is.null(tr)) return(NULL)
  V <- as.matrix(mp$vcov)
  sa <- pm_separated_apply(K, pm_fit_health(model), drop(K %*% mp$coef), sqrt(pmax(rowSums((K %*% V) * K), 0)))
  m <- data.frame(estimate = as.vector(sa$est), std.error = as.vector(sa$se), conf.low = NA_real_, conf.high = NA_real_)
  r <- pm_tidy_response(list(trans = tr$fun, model = model, K = K, link_scale = tr$link), m, NA_real_)
  if (is.null(r$deriv)) return(NULL)
  list(mu = r$means$response, se = r$means$response.std.error, J = as.vector(r$deriv) * as.matrix(K), V = V,
       work = r$work, Vw = as.matrix(K) %*% tcrossprod(V, as.matrix(K)))
}

## The same from a predictmeans() result (its own back-transformation, bias adjustment and averaging included), in
## the space of its means: J = NULL (the identity), V their covariance, df from the result's basis ('mdf': those of the
## combinations G of the means on their working scale)
pm_result_response <- function(x, bs, V) {
  r <- bs$response
  if (is.null(r) || is.null(x$means$response)) return(NULL)
  d <- r$d
  of <- if (is.null(d)) r$basis else bs
  dfs <- function(C) if (is.null(of)) rep(NA_real_, nrow(C)) else pm_basis_df(of, C)
  list(mu = x$means$response, se = x$means$response.std.error, work = r$work,
       V = if (is.null(d)) r$V else V * tcrossprod(d), Vw = if (is.null(d)) r$V/tcrossprod(r$work$d) else V,
       df = if (!identical(of$type, "io") && !identical(of$rule, "io")) {
         function(C) dfs(if (is.null(d)) C else C * rep(d, each = nrow(C)))
       },
       mdf = dfs)
}

## The contrasts C of the back-transformed means: differences (or other combinations) of probabilities, counts, ...
## (pm_response_diff_cols(), R/response-limits.R). rsp$df = NULL: the df of the model scale (inner-outer df: those of
## the stratum of the contrast, R/df-innerouter.R)
pm_contrast_response <- function(tab, C, rsp, level = 0.05, adj = "none", fams = NULL, eqm = NULL) {
  C <- matrix(C, nrow(C))
  no <- is.na(rsp$se) | is.na(rsp$mu)
  bad <- rowSums(abs(C[, no, drop = FALSE])) > 0
  C[, no] <- 0
  mu <- replace(rsp$mu, no, 0)
  D <- if (is.null(rsp$J)) C else C %*% replace(rsp$J, !is.finite(rsp$J), 0)
  V <- if (is.null(rsp$J)) replace(rsp$V, is.na(rsp$V), 0) else rsp$V
  pm_response_diff_cols(tab, drop(C %*% mu), D, V, bad, df = if (is.null(rsp$df)) tab$df else rsp$df,
                        level = level, adj = adj, fams = fams,
                        dist = pm_dist_contrasts(rsp$work, replace(rsp$Vw, !is.finite(rsp$Vw), 0), C), eqm = eqm,
                        parts = drop(abs(C) %*% replace(rsp$se, no, 0)),
                        low_df = function(r) {                       # (its means and their differences)
                          use <- C[r, , drop = FALSE] != 0
                          at <- which(crossprod(use) > 0, arr.ind = TRUE)
                          at <- at[at[, 1] <= at[, 2], , drop = FALSE]
                          I <- diag(ncol(C))
                          d <- rsp$mdf(I[at[, 1], , drop = FALSE] - I[at[, 2], , drop = FALSE]*(at[, 1] < at[, 2]))
                          d[is.na(d)] <- Inf
                          apply(use, 1, function(u) min(d[u[at[, 1]] & u[at[, 2]]]))
                        })
}

## The table of contrastmeans() in the columns of predictmeans()$pairs:
## contrast, over (contrasts on common cells), estimate, std.error, df,
## conf.low, conf.high (each contrast's limits), adj.conf.low, adj.conf.high (simultaneous, with
## the adjustments that have them), statistic, p.value (unadjusted), p.adj, p.equiv, p.method, and for a log or logit scale
## the ratio or odds ratio with its limits (contrasts whose weights sum to
## zero).
pm_contrast_table <- function(names, est, se, df, t, p, p_adj, crit, ci_se, crit_adj, p_equiv, p_method, cr, kind) {
  est <- as.vector(est)
  n <- length(est)
  out <- data.frame(contrast = if (is.null(names)) paste("contrast", seq_len(n)) else names, stringsAsFactors = FALSE)
  if (any(cr$sub)) out$over <- ifelse(cr$sub, cr$over, NA_character_)
  out$estimate <- est
  out$std.error <- as.vector(se)
  out$df <- as.vector(df)
  out$statistic <- as.vector(t)
  out$p.value <- as.vector(p)
  out$p.adj <- as.vector(p_adj)
  if (!is.null(p_equiv)) out$p.equiv <- p_equiv
  out$conf.low <- est - crit*ci_se
  out$conf.high <- est + crit*ci_se
  if (!is.null(crit_adj)) {
    out$adj.conf.low <- est - crit_adj*ci_se
    out$adj.conf.high <- est + crit_adj*ci_se
  }
  out$p.method <- p_method
  pm_ratio_cols(out, kind)
}

## The 1.x table of contrastmeans() (before rounding), read from the table of
## pm_contrast_table(): the adjusted p-value in "Pr(>|t|)" ("Permuted
## Pr(>|t|)" with a permlist, which has no df column).
pm_contrast_legacy <- function(tab, rn, perm = FALSE) {
  cols <- c(Estimate = "estimate", "Std. Error" = "std.error", "t value" = "statistic",
            if (!perm) c(df = "df"), stats::setNames("p.adj", if (perm) "Permuted Pr(>|t|)" else "Pr(>|t|)"),
            lower.CL = "conf.low", upper.CL = "conf.high", adj.lower.CL = "adj.conf.low",
            adj.upper.CL = "adj.conf.high", p.equiv = "p.equiv")
  cols <- cols[cols %in% names(tab)]
  m <- as.matrix(tab[cols])
  dimnames(m) <- list(rn, names(cols))
  m
}

## "log" or "logit" when exp of the contrasts is a ratio or an odds ratio: a
## log or logit link, or a log response in the formula, and every contrast's
## weights summing to zero. NULL otherwise.
pm_contrast_kind <- function(model, ctrmatrix) {
  if (any(abs(rowSums(ctrmatrix)) > 1e-8)) return(NULL)
  tr <- pm_default_trans(model)
  pm_ratio_kind(tr$fun, model, isTRUE(tr$link))
}

## Methods: the contrasts (or the joint test) as a data frame, and a printed
## summary.
#' @exportS3Method generics::tidy contrastmeans
tidy.contrastmeans <- function(x, what = c("contrasts", "joint"), scale = c("model", "response"), ...) {
  pm_result_table(x, if (!missing(what)) what, c("contrasts", "joint"), scale = match.arg(scale))    # R/tidy.R
}

#' @exportS3Method as.data.frame contrastmeans
as.data.frame.contrastmeans <- function(x, row.names = NULL, optional = FALSE, what = c("contrasts", "joint"), ...) {
  pm_result_table(x, if (!missing(what)) what, c("contrasts", "joint"), row.names)
}

#' @exportS3Method print contrastmeans
print.contrastmeans <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  s <- x$settings
  cat("Contrasts of '", s$modelterm, "' (", format(100*(1 - s$level)), "% limits; p.adj: ", s$adjust,
      if (!is.null(s$families) && !identical(s$adjust, "none"))
        paste0(" within each level of ", paste(s$families$by, collapse = ":"), " (", s$families$n, " families)"), "; ",
      if (identical(s$df_method, "permutation")) paste(s$nperm, "permutations") else paste(s$df_method, "df"), ")\n",
      sep = "")
  # (each second scale with its limits; their SEs, and all the rest, in x$contrasts)
  tab <- x$contrasts
  tab <- tab[setdiff(names(tab), c("p.method", paste0(pm_second_scales, ".std.error")))]
  print(tab, digits = digits, row.names = FALSE)
  jt <- x$joint
  if (!is.null(jt)) {
    # (several responses: a line for each, its name in the first column)
    cat(paste0("Joint F test", if (nrow(jt) > 1) paste0(" (", jt[[1]], ")"), ": F(", jt$df1, ", ",
               vapply(jt$df2, function(d) format(round(d, 1)), ""), ") = ",
               vapply(jt$statistic, function(v) format(round(v, 3)), ""), ", p = ",
               vapply(jt$p.value, format.pval, "", digits = 3),
               if (!is.null(jt$Perm_p_value)) paste0("; permutation p = ",
                                                     vapply(jt$Perm_p_value, format.pval, "", digits = 3)),
               "\n"), sep = "")
  }
  eqt <- pm_equiv_text(s, x$contrasts, what = "contrasts")
  if (!is.null(eqt)) cat(eqt, " (p.equiv, not adjusted).\n", sep = "")
  if (!is.null(x$contrasts$response)) cat("'response': the same contrast of the back-transformed means.\n")
  if (!identical(s$vcov, "model")) cat("Standard errors from the covariance given by 'vcov' (", s$vcov, ").\n", sep = "")
  uwt <- pm_user_weights_text(s$user_weights)
  if (!is.null(uwt)) cat(uwt, "\n", sep = "")
  svt <- pm_survey_text(s$survey_margins, s$weights)
  if (!is.null(svt)) cat(svt, "\n", sep = "")
  pm_print_advice(x)
  invisible(x)
}
