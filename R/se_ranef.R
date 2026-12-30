#' Standard Errors of the Predicted Random Effects
#'
#' @description
#' The predicted random effects (BLUPs, conditional modes) of a mixed model with their standard errors and
#' limits, and optionally the predicted value of each level (fixed part plus random effect).
#'
#' Two standard errors are available:
#' \describe{
#' \item{\code{type = "prediction"}}{(the default) the prediction error SE, \eqn{\sqrt{Var(\hat u - u)}}, from
#'   the inverse of the mixed model equations (Henderson's \eqn{C_{22}}; SAS PROC MIXED \code{RANDOM / SOLUTION},
#'   "Std Err Pred"). It includes the uncertainty of the estimated fixed effects, which matters most for a term
#'   that contains a fixed factor (e.g. \code{Block:Variety} with \code{Variety} fixed). For REML fits of \code{lmer},
#'   \code{lme}, \code{dwreml} and gaussian \code{\link{semireg}} it also allows for the estimated variance
#'   parameters, see below.}
#' \item{\code{type = "conditional"}}{the conditional SE, \eqn{\sqrt{Var(u \mid y)}} with the fixed effects
#'   treated as known: lme4's \code{ranef(condVar = TRUE)}, the numbers of \code{se_ranef()} in predictmeans 1.x.
#'   It is smaller.}
#' }
#' In \code{glmmTMB} fits \code{"conditional"} is \code{ranef(condVar = TRUE)} of glmmTMB, which is TMB's
#' \code{sdreport()} and includes the uncertainty of the fixed effects \emph{and} of the variance parameters (so it
#' can exceed \code{"prediction"}, which inverts the \eqn{(\beta, b)} block of TMB's joint precision, variance
#' parameters known). Correlated terms, nested and crossed terms, glmmTMB structures (\code{us}, \code{cs}, \code{ar1},
#' ...) and \code{lme} correlation and variance structures are all covered, as the SEs come from the joint
#' covariance of all random effects. For GLMMs, all values are on the link scale.
#'
#' With \code{predict = TRUE}, each level gets its predicted value: for a random term with no fixed factor in it
#' (\code{Block}), the overall mean (the fixed factors averaged with equal weights, as \code{\link{predictmeans}};
#' covariates at their means) plus \eqn{\hat u}; for a term that contains fixed factors (\code{Block:Variety},
#' \code{Variety} fixed), the predicted mean of that fixed level plus \eqn{\hat u}. Its SE is from the joint
#' covariance of \eqn{(\hat\beta, \hat u - u)}, \eqn{L C L'} with \eqn{L = [k', e_i]} (\code{"prediction"}
#' always). Only intercept rows get a prediction (random slopes and the spline coefficients of
#' \code{semireg} smooths: \code{NA}). For GLMMs the response scale is added
#' by the inverse link (SE by the delta method).
#' @section The estimated variance parameters:
#' The SEs of mixed model equations take the variance parameters as known. They are estimated, often from few levels, so
#' limits from these SEs are too short: in simulated trials the 95\% limits covered 86 to 89\% with 4 or 6 blocks, 82 to
#' 85\% with random slopes of 10 subjects, 92\% with 30 genotypes and 94\% with 100.
#'
#' For REML fits of \code{lmer}, \code{lme}, \code{dwreml} and gaussian \code{semireg} (lme4) the default,
#' \code{vcov_adjust = TRUE}, adds twice the variance that the estimated parameters give the predictions (Kackar and
#' Harville, 1984; Prasad and Rao, 1990: the first-order Kenward-Roger rule, as for the means of
#' \code{\link{predictmeans}}) and uses t limits with Satterthwaite df (columns \code{df} and \code{prediction.df}).
#' In the same trials these covered 95 to 98\%, not counting trials whose variance was estimated as zero (up to 11\%
#' of them): their limits are 0 to 0. A variance barely above zero gives very wide limits. The effects themselves do
#' not change. The added variance is that at the observed data, so it is larger for extreme effects, whose shrinkage
#' matters most; SAS PROC MIXED with \code{DDFM=KR} adds its average over data sets and has smaller df, so its SEs and
#' limits differ by level.
#'
#' \code{vcov_adjust = FALSE} takes the parameters as known, with normal limits: SAS PROC MIXED "Std Err Pred" without
#' \code{DDFM=KR}, and ASReml-R. So do all other fits: ML fits (an advice line says so), GLMMs and \code{glmmTMB}.
#' A variance estimated as zero gives effects and SEs of 0 either way.
#' @section dwreml fits:
#' Every variance structure is covered, as the covariance of all effects comes from dwreml's own mixed model equations
#' at the fitted parameters. A level is named by the factors of its term, \code{"S1:g1"} in \code{us(Site):Geno}.
#' \itemize{
#'   \item \code{vm(Geno, K)}: every genotype of \code{K} has a row, also one without data.
#'   \item \code{rr(Site, k):Geno}: the rows are the genotype effects by site that the factors imply (loadings times
#'     scores), not the scores. A term \code{diag(Site):Geno} beside it has its own rows: the total effect is their sum.
#'   \item \code{at(Site, "S1"):Geno} with \code{predict = TRUE}: the predicted values are those at that site.
#'   \item A variance at its lower bound counts as 0: its effects and SEs are 0, as for \code{lmer} (dwreml keeps a
#'     variance of about 1e-6 there).
#' }
#' The SEs that allow for the variance parameters need two evaluations of the fit per parameter, once per fit.
#' @param object An \code{lmer}, \code{glmer}, \code{glmmTMB} (conditional model), \code{lme},
#'   \code{\link{semireg}} or \code{dwreml} fit.
#' @param rand_term Optional name of one grouping factor, e.g. \code{"Block"} or \code{"Variety:Block"}
#'   (\code{lme}: the level name, e.g. \code{"Variety"} for \code{~ 1 | Block/Variety}; \code{dwreml}: the term as
#'   the result shows it).
#' @param type \code{"prediction"} (default) or \code{"conditional"} (1.x); see Description.
#' @param predict Add the predicted value of each level (see Description)?
#' @param conf_level Confidence level of the limits.
#' @param vcov_adjust \code{TRUE} (the default): SEs and limits of \code{type = "prediction"} allow for the estimated
#'   variance parameters, where that is possible; \code{FALSE}: they are taken as known. See the section on them.
#' @param x A \code{pm_ranef} result.
#' @param n Rows printed per group.
#' @param digits Digits printed.
#' @param ... Not used.
#' @return
#' A data frame of class \code{pm_ranef}: \code{group}, \code{level}, \code{term}, \code{estimate} (the BLUP),
#' \code{std.error}, \code{df} (when the SEs allow for the variance parameters), \code{conf.low}, \code{conf.high} (t
#' limits with \code{df}, else normal limits \eqn{\hat u \pm z\,SE}: for \code{"prediction"} a prediction interval of
#' \eqn{u}); with \code{predict = TRUE} also \code{prediction},
#' \code{prediction.std.error}, \code{prediction.conf.low}, \code{prediction.conf.high}, and for GLMMs
#' \code{response}, \code{response.std.error}, \code{response.conf.low}, \code{response.conf.high}.
#' \code{attr(, "settings")} records \code{type}, \code{conf_level}, \code{limits}, \code{vcov_adjust},
#' \code{model_class}, \code{scale} and \code{conditional} (what the conditional SE is for this class).
#' \code{as.list()} gives the 1.x result: one matrix of SEs (levels x terms) per group, or that matrix only when
#' \code{rand_term} was given.
#' @references
#' Henderson, C. R. (1975). Best linear unbiased estimation and prediction under a selection model.
#' \emph{Biometrics}, 31, 423-447.
#'
#' Kackar, R. N. and Harville, D. A. (1984). Approximations for standard errors of estimators of fixed and random
#' effects in mixed linear models. \emph{Journal of the American Statistical Association}, 79, 853-862.
#'
#' Prasad, N. G. N. and Rao, J. N. K. (1990). The estimation of the mean squared error of small-area estimators.
#' \emph{Journal of the American Statistical Association}, 85, 163-171.
#' @seealso \code{\link{varcomp}}, \code{\link{residplot}}, \code{\link{advice}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#' se_ranef(fm, "Block")
#' se_ranef(fm, "Block", vcov_adjust = FALSE)      # variances taken as known
#' se_ranef(fm, "Block", type = "conditional")     # 1.x numbers
#' se_ranef(fm, "Variety:Block", predict = TRUE)   # cell values
#' as.list(se_ranef(fm, type = "conditional"))     # 1.x list of matrices
#' @aliases print.pm_ranef tidy.pm_ranef as.data.frame.pm_ranef as.list.pm_ranef
#' @export
se_ranef <- function(object, rand_term = NULL, type = c("prediction", "conditional"), predict = FALSE,
                     conf_level = 0.95, vcov_adjust = TRUE) {
  object <- pm_unpad(object)
  pm_bayes_refuse(object, "se_ranef()")                  # (Bayesian fits: R/bayes-core.R)
  type <- match.arg(type)
  stopifnot(is.numeric(conf_level), length(conf_level) == 1, conf_level > 0, conf_level < 1)
  if (!isTRUE(vcov_adjust) && !isFALSE(vcov_adjust)) stop("'vcov_adjust' must be TRUE or FALSE.", call. = FALSE)
  known <- pm_ranef_known(object, type)                      # (why vcov_adjust does not apply; R/ranef-mse.R)
  if (vcov_adjust && !missing(vcov_adjust) && !is.null(known)) {
    stop("vcov_adjust = TRUE needs ", known, ". Without it the SEs take the variance parameters as known.",
         call. = FALSE)
  }
  adjust <- vcov_adjust && is.null(known)
  rc <- pm_ranef_cov(object)
  tab <- rc$tab
  groups <- unique(tab$group)
  if (!is.null(rand_term)) {
    if (!is.character(rand_term) || length(rand_term) != 1 || !rand_term %in% groups) {
      stop("'rand_term' must be one of the grouping factors: ", paste0("\"", groups, "\"", collapse = ", "), ".",
           call. = FALSE)
    }
  }
  p <- length(rc$beta)
  V <- rc$V
  q <- length(rc$u)
  vu <- if (type == "prediction") diag(V)[p + seq_len(q)] else rc$cond
  keep <- if (is.null(rand_term)) rep(TRUE, q) else tab$group == rand_term
  out <- data.frame(group = tab$group, level = tab$level, term = tab$term, estimate = rc$u,
                    std.error = sqrt(pmax(vu, 0)), stringsAsFactors = FALSE)
  se_of <- NULL                                              # (SEs and df that allow for the variance parameters)
  why <- if (vcov_adjust) attr(known, "advice")
  if (adjust) {
    se_of <- pm_ranef_adjuster(object, rc)
    a <- se_of(which(keep))
    why <- a$why
    if (a$adjusted) {
      out$df <- NA_real_
      out$std.error[keep] <- a$se
      out$df[keep] <- a$df
    } else se_of <- NULL
  }
  # (a search can stop at a variance of 1e-15 instead of 0: its effects are 0 too, as the advice says)
  zero <- pm_ranef_zero_rows(object, rc)
  out$estimate[zero] <- out$std.error[zero] <- 0
  crit <- function(df) stats::qt(1 - (1 - conf_level)/2, if (is.null(df)) Inf else df)
  out$conf.low <- out$estimate - crit(out$df)*out$std.error
  out$conf.high <- out$estimate + crit(out$df)*out$std.error
  link <- rc$family
  resp <- !is.null(link) && !identical(link$link, "identity")
  if (predict) out <- pm_ranef_predict(object, rc, out, keep, crit, resp, se_of)
  out <- out[keep, , drop = FALSE]
  rownames(out) <- NULL
  class(out) <- c("pm_ranef", "data.frame")
  attr(out, "settings") <- list(
    type = type, conf_level = conf_level, rand_term = rand_term, predict = predict,
    limits = if (!is.null(se_of)) "t prediction intervals of u (Satterthwaite df)" else
      paste0("normal ", if (type == "prediction") "prediction intervals of u" else "intervals from the conditional SE"),
    vcov_adjust = !is.null(se_of), not_adjusted = why,
    model_class = class(pm_fit(object))[1],
    scale = if (!resp) "identity" else paste0("link (", link$link, ")"),
    conditional = rc$cond_label)
  pm_add_advice(out, pm_ranef_advice(object, rc, out, type, why, adjusted = !is.null(se_of),
                                     zero = unique(tab$group[zero])))
}

## The rows of rc$tab whose variance is zero (each by its share of the variance of an observation: slopes have other
## units)
pm_ranef_zero_rows <- function(object, rc) {
  fit <- pm_fit(object)
  pm_ranef_zero(fit, paste(rc$tab$group, rc$tab$term, sep = "."), rc$tab$variance,
                if (!is.null(rc$ms)) rc$ms else pm_re_ms(fit))
}

## The predicted value of each level (intercept rows): k'beta + u, SE from the
## joint covariance with L = [k', e_i], or from se_of(rows, k') with df. NA for effects common to several responses
## (a term without their factor): k'beta would average the responses.
pm_ranef_predict <- function(object, rc, out, keep, crit, resp, se_of = NULL) {
  p <- length(rc$beta)
  V <- rc$V
  out$prediction <- out$prediction.std.error <- NA_real_
  if (!is.null(se_of)) out$prediction.df <- NA_real_
  for (g in unique(out$group[keep])) {
    rows_g <- which(out$group == g & out$term == "(Intercept)")
    if (!length(rows_g)) next
    fx <- intersect(pm_ranef_vars(object, rc, g), rc$fixed)
    if (!pm_ranef_one_response(object, fx, g)) next
    if (inherits(object, "semireg") && g %in% names(object$cov_lst)) next    # (spline coefficients, not levels)
    if (length(fx)) {
      key <- do.call(paste, c(lapply(fx, function(v) as.character(if (is.null(rc$cells)) rc$data[[v]] else
        rc$cells[rows_g, v])), sep = ":"))
      if (is.null(rc$cells)) key <- key[match(out$level[rows_g], as.character(rc$rows[[g]]))]
      Kr <- pm_ranef_fixed_part(object, rc, fx, key)
    } else Kr <- pm_ranef_fixed_part(object, rc, fx, rows_g)
    ui <- p + rows_g
    V11 <- V[seq_len(p), seq_len(p)]
    v <- rowSums((Kr %*% V11) * Kr) + 2*rowSums(Kr * t(V[seq_len(p), ui, drop = FALSE])) + diag(V)[ui]
    out$prediction[rows_g] <- as.vector(Kr %*% rc$beta) + out$estimate[rows_g]
    out$prediction.std.error[rows_g] <- sqrt(pmax(v, 0))
    if (!is.null(se_of)) {
      a <- se_of(rows_g, Kr)
      out$prediction.std.error[rows_g] <- a$se
      out$prediction.df[rows_g] <- a$df
    }
  }
  new <- intersect(c("prediction", "prediction.std.error", "prediction.df"), names(out))
  out <- out[, c(setdiff(names(out), new), new)]
  out$prediction.conf.low <- out$prediction - crit(out$prediction.df)*out$prediction.std.error
  out$prediction.conf.high <- out$prediction + crit(out$prediction.df)*out$prediction.std.error
  if (resp) {
    f <- rc$family
    out$response <- f$linkinv(out$prediction)
    out$response.std.error <- abs(f$mu.eta(out$prediction))*out$prediction.std.error
    ci <- pm_back_ci(f$linkinv, out$prediction.conf.low, out$prediction.conf.high)   # (R/back-transform.R)
    out$response.conf.low <- ci$low
    out$response.conf.high <- ci$high
  }
  out
}

## FALSE, with a message, when the effects of the term 'g' (fixed factors 'fx' in it) are common to several responses
pm_ranef_one_response <- function(object, fx, g) {
  rf <- pm_response_factor(object)                                             # (R/multi-response.R)
  if (is.null(rf) || rf$var %in% fx) return(TRUE)
  message("No predicted values for '", g, "': its effects are common to the responses (", paste(
    utils::head(rf$responses, 4), collapse = ", "), if (length(rf$responses) > 4) ", ...", "), whose means are not ",
    "averaged. Effects by response (", rf$var, " in the term) have them.")
  FALSE
}

## The fixed part of the predicted values, a row per element of 'key': the mean of its level of the fixed factors 'fx'
## ("a:b", in their order), or, without any, the overall mean (the fixed factors averaged with equal weights)
pm_ranef_fixed_part <- function(object, rc, fx, key) {
  if (length(fx)) {
    km <- Kmatrix(object, paste(fx, collapse = ":"))
    rn <- do.call(paste, c(lapply(fx, function(v) as.character(km$fctnames[[v]])), sep = ":"))
    return(km$K[match(key, rn), names(rc$beta), drop = FALSE])
  }
  K <- if (length(rc$fixed)) colMeans(Kmatrix(object, rc$fixed[1])$K[, names(rc$beta), drop = FALSE]) else {
    X <- if (!is.null(rc$X)) rc$X else if (inherits(object, "lme")) {
      stats::model.matrix(stats::formula(object), rc$data)
    } else lme4::getME(pm_fit(object), "X")
    colMeans(as.matrix(X))[names(rc$beta)]
  }
  matrix(K, length(key), length(rc$beta), byrow = TRUE)
}

## The variables of the data in a grouping term
pm_ranef_vars <- function(object, rc, g) {
  if (!is.null(rc$cells)) {
    return(names(rc$cells)[!vapply(rc$cells[rc$tab$group == g, , drop = FALSE], function(v) all(is.na(v)), NA)])
  }
  if (inherits(pm_fit(object), "lme")) {
    v <- intersect(all.vars(nlme::getGroupsFormula(object)), names(rc$data))
    return(v[seq_len(match(g, v))])
  }
  intersect(all.vars(str2lang(paste0("~", gsub("/", ":", g)))), names(rc$data))
}

## Advice: a variance at zero, few levels, the conditional SE of a term that
## contains a fixed factor.
pm_ranef_advice <- function(object, rc, out, type, not_adjusted = NULL, adjusted = FALSE,
                            zero = unique(rc$tab$group[pm_ranef_zero_rows(object, rc)])) {
  rows <- list()
  tab <- rc$tab[rc$tab$group %in% out$group, , drop = FALSE]
  vz <- intersect(zero, tab$group)
  if (length(vz)) {
    rows$zero <- pm_advice("variance_at_zero", pm_zero_var_text(vz, paste(
      "its predicted effects are all 0 with SE 0, which does not show that the levels are equal"),
      test = !inherits(pm_fit(object), "dwreml")), "caution")
  }
  rows$short <- pm_short_advice(pm_fit_short(pm_fit(object)))
  rows$hard <- pm_hard_advice(pm_hard_failed(pm_fit(object)))
  dw <- pm_advice_dwreml(pm_fit(object), NULL)
  rows$conv <- dw$dwreml_conv
  if (adjusted) rows$cor <- if (is.null(dw)) pm_ranef_cor_advice(pm_fit(object)) else dw$dwreml_cor
  nl <- vapply(split(tab$level, tab$group), function(l) length(unique(l)), 1L)
  few <- nl[nl < pm_advice_limits$min_re_levels & !names(nl) %in% pm_smooth_blocks(pm_fit(object))]
  if (length(few)) {
    rows$few <- pm_advice("few_re_levels", pm_few_levels_text(few, "and so is the shrinkage of its predicted effects"),
                          "note")
  }
  if (type == "conditional") {
    conf <- unique(out$group)[vapply(unique(out$group), function(g) {
      length(intersect(pm_ranef_vars(object, rc, g), rc$fixed)) > 0
    }, logical(1))]
    if (length(conf)) {
      rows$cond <- pm_advice("ranef_conditional_fixed", paste0(
        paste(conf, collapse = ", "), " contains a fixed factor: the conditional SE treats its fixed effects as ",
        "known and understates the error of the predicted effects; type = \"prediction\" includes it."), "caution")
    }
  }
  rows$se <- pm_dw_unadjusted_advice(not_adjusted)
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

#' @rdname se_ranef
#' @exportS3Method print pm_ranef
print.pm_ranef <- function(x, n = 10, digits = getOption("predictmeans.digits", 4), ...) {
  s <- attr(x, "settings")
  if (is.null(s)) {                          # a subset ([ drops the attributes): a plain table
    print(as.data.frame(x), digits = digits, row.names = FALSE)
    return(invisible(x))
  }
  cat("Predicted random effects (BLUPs), ", if (s$type == "prediction") "prediction error SE" else
    "conditional SE", if (isTRUE(s$vcov_adjust)) " that allows for the estimated variance parameters" else
      if (s$type == "prediction") ", variance parameters taken as known", "; ",
    format(100*s$conf_level), "% ", s$limits,
    if (s$scale != "identity") paste0("; ", s$scale, " scale"), "\n", sep = "")
  tab <- as.data.frame(x)
  for (g in unique(tab$group)) {
    tg <- tab[tab$group == g, setdiff(names(tab), "group"), drop = FALSE]
    cat("\n", g, " (", length(unique(tg$level)), " levels)\n", sep = "")
    print(utils::head(tg, n), digits = digits, row.names = FALSE)
    if (nrow(tg) > n) cat("... ", nrow(tg) - n, " more rows: as.data.frame(x) gives the table.\n", sep = "")
  }
  pm_print_advice(x)
  invisible(x)
}

#' @exportS3Method as.data.frame pm_ranef
as.data.frame.pm_ranef <- function(x, row.names = NULL, optional = FALSE, ...) {
  attr(x, "settings") <- attr(x, "advice") <- NULL
  class(x) <- "data.frame"
  if (!is.null(row.names)) rownames(x) <- row.names
  x
}

#' @exportS3Method generics::tidy pm_ranef
tidy.pm_ranef <- function(x, ...) as.data.frame.pm_ranef(x)

## (str() and the RStudio environment pane take as.list(x), here the 1.x list: they get the plain table)
#' @exportS3Method utils::str pm_ranef
str.pm_ranef <- function(object, ...) utils::str(as.data.frame.pm_ranef(object), ...)

#' @exportS3Method as.list pm_ranef
as.list.pm_ranef <- function(x, ...) {
  tab <- as.data.frame.pm_ranef(x)
  out <- lapply(split(tab, factor(tab$group, unique(tab$group))), function(d) {
    lev <- unique(d$level)
    tm <- unique(d$term)
    m <- matrix(NA_real_, length(lev), length(tm), dimnames = list(lev, tm))
    m[cbind(match(d$level, lev), match(d$term, tm))] <- d$std.error
    m
  })
  if (!is.null(attr(x, "settings")$rand_term)) out[[1]] else out
}
