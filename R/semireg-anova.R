#' Tests for a Semi-Parametric Model
#'
#' @description
#' Tests of the fixed effects and of the smooth terms of a \code{\link{semireg}} or \code{\link{semireg_tmb}} fit,
#' with the package's own code (no \pkg{lmerTest} needed).
#' @details
#' \strong{Fixed effects}: Type III (or II) tests from \code{pm_anova()}: for gaussian fits Wald F tests with
#' Kenward-Roger df and the adjusted covariance (the df equal those of the same model fitted by \code{nlme::lme});
#' for generalized fits Wald chi-square tests. The fixed parts of the smooths (e.g. \code{x} and \code{f:x} for
#' \code{s(x, by = f)}) are tested here: they are the straight-line parts of the curves.
#'
#' \strong{Smooth terms}: for each block of smooth random effects (one variance), the likelihood ratio test of the
#' variance being zero, i.e. of the curve being its straight-line part: the model is refitted without the block (with
#' the same fixed effects, so REML likelihoods can be compared for gaussian fits). The tests are those of
#' \code{varcomp(fit, test = TRUE)}: as the variance is on the boundary of its range under the null hypothesis, the
#' reference is the mixture \eqn{\frac12\chi^2_0 + \frac12\chi^2_1} (Self and Liang, 1987), and for the only random
#' effect of a gaussian fit the exact null distribution of the restricted likelihood ratio (Crainiceanu and Ruppert,
#' 2004), where the mixture is conservative; \code{lmerTest::ranova()} used the full chi-square, more conservative
#' still. Column \code{test} names the distribution. For an \code{s(x, f)} smooth the
#' block of the deviation curves tests whether the curves of the levels of \code{f} have the same shape. For small
#' samples \code{\link{permlmer}} or \code{\link{bootmodels}} on \code{fit$semer} give resampling tests.
#' @param object A \code{\link{semireg}} or \code{\link{semireg_tmb}} fit.
#' @param type \code{"III"} (default), \code{"II"} or \code{"I"} (also \code{3}, \code{2}, \code{1}): the type of
#'   the tests of the fixed effects. Type I is sequential (Kenward-Roger F for gaussian fits, Wald chi-square
#'   otherwise); see \code{\link{anova.lmerMod}} for which type to use.
#' @param smooth Logical: test the smooth terms (refits the model once per smooth block and once per joint set)?
#'   The default is TRUE.
#' @param joint Joint tests of several smooth blocks (all their variances 0): \code{TRUE} (default) adds a row for
#'   each smooth made of several blocks (a \code{t2()} term, the components of \code{lvis} or \code{pspline2d},
#'   the levels of \code{s(x, by = f)}), which answers "is there any curve (surface, difference) at all?" where the
#'   rows of single blocks do not; \code{FALSE} none; a named list of sets of block names (the \code{term} column)
#'   tests those sets.
#' @param joint_method The reference distribution of the joint tests: \code{"mixture"} (binomial(k, 1/2) weights of
#'   \eqn{\chi^2_0, \ldots, \chi^2_k}, exact for orthogonal blocks) or \code{"bootstrap"} (the parametric
#'   bootstrap of \code{varcomp(test = TRUE)}, \code{nboot} draws on \code{ncore} cores). In a simulation
#'   (\code{t2()}, \code{s(x, by = f)} and \code{pspline2d}, gaussian and Poisson, 500 data sets each; script
#'   \href{https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-semireg-joint.R}{\code{dev/sim-semireg-joint.R}})
#'   the mixture never rejected above the level (0.4-2.6\% at
#'   5\%): it is conservative, most for Poisson fits, whose Laplace (ML) fits often put the curves at their straight
#'   lines. Its 5\% point was a p of 0.1-0.2 for gaussian fits and 0.2-0.6 for Poisson fits. The bootstrap held its
#'   level (4-7\% on 100 data sets) and had a little more power (0.92 against 0.87 for a difference between gaussian
#'   curves, 0.95 against 0.90 for Poisson curves), at two refits per draw. The mixture is the default; for a p-value
#'   near your level use the bootstrap (advice \code{joint_mixture} says so).
#' @param nboot,ncore Draws and cores of the bootstrap.
#' @param ... Not used.
#' @return A list of class \code{"pm_semi_anova"} with \code{fixed} (the table of the fixed effects) and
#'   \code{smooth} (a data frame: the variance of each smooth block, the log-likelihoods of the model with and without
#'   it, the likelihood ratio statistic, its p-value and the reference distribution), printed together. Advice on the
#'   type of tests is kept as for \code{\link{anova.lmerMod}}, advice on the joint tests on the list itself (see
#'   \code{\link{advice}}).
#' @seealso \code{\link{anova.lmerMod}}, \code{\link{varcomp}}, \code{\link{semipred}}
#' @references
#' Crainiceanu, C. M. and Ruppert, D. (2004). Likelihood ratio tests in linear mixed models with one variance
#' component. \emph{Journal of the Royal Statistical Society B}, 66, 165-185.
#'
#' Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and likelihood ratio
#' tests under nonstandard conditions. \emph{Journal of the American Statistical Association}, 82, 605-610.
#' @examples
#' library(predictmeans)
#' data(Dialyzer, package = "nlme")
#' fm <- semireg(rate ~ s(pressure, QB, k = 6) + (1 | Subject), data = Dialyzer)
#' anova(fm)
#' @exportS3Method anova semireg
anova.semireg <- function(object, type = c("III", "II", "I"), smooth = TRUE, joint = TRUE,
                          joint_method = c("mixture", "bootstrap"), nboot = 999L, ncore = 1L, ...) {
  type <- pm_anova_type(type[1])
  joint_method <- match.arg(joint_method)
  if (joint_method == "bootstrap") pm_check_count(nboot, "nboot")   # (R/checks.R)
  semer <- object$semer
  fixed <- if (type == "I") pm_anova_type1(semer) else if (inherits(semer, "lmerMod"))
    pm_anova(semer, type = type, test_statistic = "F") else pm_anova(semer, type = type, test_statistic = "Chisq")
  fixed <- pm_anova_add_advice(fixed, semer, type, health_model = object)
  sm <- NULL
  if (isTRUE(smooth)) {
    sm <- pm_sr_smooth_tests(object)
    sets <- pm_sr_joint_sets(object, joint)
    if (length(sets)) sm <- rbind(sm, pm_sr_joint_tests(object, sets, joint_method, nboot = nboot, ncore = ncore))
  }
  pm_add_advice(structure(list(fixed = fixed, smooth = sm), class = "pm_semi_anova"),
                pm_advice_joint_mixture(sm, gaussian = pm_sr_gaussian(semer)))
}

## The sets of smooth blocks tested together (anova.semireg(joint = )): TRUE,
## every smooth of several blocks (a t2() term, the components of lvis or
## pspline2d, the levels of s(x, by = f)); FALSE, none; a named list of block
## names, those sets.
pm_sr_joint_sets <- function(object, joint) {
  blocks <- names(object$refit$smoothZ)
  if (isFALSE(joint) || is.null(joint) || !length(blocks)) return(list())
  if (is.list(joint)) {
    if (is.null(names(joint)) || any(!nzchar(names(joint))))
      stop("'joint' must be TRUE, FALSE or a named list of sets of smooth blocks.", call. = FALSE)
    bad <- setdiff(unlist(joint), blocks)
    if (length(bad)) stop("Unknown smooth block(s) in 'joint': ", paste(bad, collapse = ", "), ". The blocks: ",
                          paste(blocks, collapse = ", "), ".", call. = FALSE)
    if (any(lengths(joint) < 2)) stop("Each set in 'joint' needs two or more blocks (one block: its own row).",
                                      call. = FALSE)
    return(lapply(joint, unique))
  }
  if (!isTRUE(joint)) stop("'joint' must be TRUE, FALSE or a named list of sets of smooth blocks.", call. = FALSE)
  sm <- object$smooths
  # the smooth of each block: its covariates and 'by' variable (the levels of
  # a by-factor smooth are separate mgcv smooths of one term)
  # (blocks of random curves have no map: each is its own set, so no joint row)
  key <- vapply(blocks, function(b) {
    if (is.null(sm$maps[[b]])) return(b)
    s <- sm$sms[[sm$maps[[b]][[1]]$sm]]
    if (is.null(s$by.level)) return(s$label)
    suffix <- paste0(":", s$by, s$by.level)          # mgcv's label of a level: "<smooth>:<by><level>"
    paste0(substr(s$label, 1, nchar(s$label) - nchar(suffix)), ":", s$by)
  }, "")
  sets <- split(blocks, factor(key, levels = unique(key)))
  sets[lengths(sets) > 1]
}

## Joint likelihood ratio tests of sets of smooth blocks (all their variances
## = 0, i.e. the term is its straight-line part): the fit against its refit
## without the set (pm_sr_refit()). With k variances on the boundary the
## statistic is a chi-bar-square mixture whose weights depend on the
## information (Self and Liang 1987): "mixture" takes binomial(k, 1/2) weights
## (exact for orthogonal components), "bootstrap" the parametric bootstrap of
## varcomp(test = TRUE) (pm_vc_boot()). The mixture is the default: never
## above the level in simulation, conservative (dev/review-semireg-joint.md).
pm_sr_joint_tests <- function(object, sets, method = "mixture", nboot = 999L, ncore = 1L, seed = 2026L) {
  semer <- object$semer
  ll1 <- pm_vc_loglik(semer)
  red <- lapply(sets, function(set) tryCatch(pm_sr_refit(object, drop = set, whole = TRUE), error = function(e) NULL))
  ll0 <- vapply(red, function(r) {
    rm <- if (is.list(r) && !is.null(r$semer)) r$semer else r
    if (is.null(rm)) NA_real_ else pm_vc_loglik(rm)
  }, 0)
  tab <- data.frame(key = names(sets), term = NA_character_, kind = "drop_set", npar = lengths(sets),
                    LRT = pm_lrt(ll1, ll0), stringsAsFactors = FALSE)
  info <- list(engine = "semireg", fit = semer)
  tab <- pm_vc_pvalues(tab, info)
  if (method == "bootstrap") {
    # one call for every set: the full model's parts and the workers are made once
    cache <- lapply(red, function(r) list(fit = r))
    tab <- pm_vc_boot(object, info, tab, cache, nboot = nboot, ncore = ncore, seed = seed)
  }
  tab$test[is.na(ll0)] <- "refit without the set failed"
  test <- ifelse(nzchar(tab$note), paste0(tab$test, " (", tab$note, ")"), tab$test)
  data.frame(term = paste0(names(sets), " (", lengths(sets), " blocks jointly)"), variance = NA_real_, logLik = ll1,
             logLik.without = ll0, LRT = tab$LRT, p.value = tab$p.value, test = test, stringsAsFactors = FALSE,
             row.names = NULL)
}

#' @exportS3Method print pm_semi_anova
print.pm_semi_anova <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  print(x$fixed, digits = digits)
  if (!is.null(x$smooth)) {
    cat("\nSmooth terms: likelihood ratio tests of variance = 0 (the curve is its straight-line part);\n",
        "reference: exact restricted LRT for the only random effect of a gaussian fit, otherwise 0.5 chi2(0) + ",
        "0.5 chi2(1)\n", sep = "")
    tab <- x$smooth
    if (any(grepl(" jointly)$", tab$term)))
      cat("rows 'jointly': a set of blocks (all blocks of a smooth by default) tested at once; reference in column test\n")
    tab$p.value <- format.pval(tab$p.value, digits = 3)
    print(format(tab, digits = digits), row.names = FALSE)
  }
  pm_print_advice(x)
  invisible(x)
}

## Likelihood ratio tests of the smooth blocks of a semireg fit (variance =
## 0), by refitting without each block (pm_sr_refit()).
pm_sr_smooth_tests <- function(object) {
  if (is.null(object$refit)) stop("This semireg fit cannot be refitted; fit it again with predictmeans >= 2.0.",
                                  call. = FALSE)
  semer <- object$semer
  blocks <- names(object$refit$smoothZ)
  vc <- if (inherits(semer, "glmmTMB")) {
    v <- glmmTMB::VarCorr(semer)$cond
    stats::setNames(vapply(blocks, function(b) as.matrix(v[[b]])[1, 1], numeric(1)), blocks)
  } else {
    v <- as.data.frame(lme4::VarCorr(semer))
    stats::setNames(v$vcov[match(blocks, v$grp)], blocks)
  }
  # the tests of varcomp(test = TRUE) (R/vc-test.R): the same p-values
  tt <- pm_vc_test(object, rows = paste0(blocks, ".(Intercept)"))
  tt <- tt[match(paste0(blocks, ".(Intercept)"), tt$row), , drop = FALSE]
  data.frame(term = blocks, variance = unname(vc[blocks]), logLik = tt$logLik, logLik.without = tt$logLik.null,
             LRT = tt$LRT, p.value = tt$p.value, test = tt$test, stringsAsFactors = FALSE)
}

## Refit a semireg fit without the smooth blocks 'drop' (same fixed effects,
## the other smooth blocks and random terms kept; 'random': other random
## terms, as texts, instead of the fit's, for the tests of varcomp(),
## R/vc-test.R): the fitted model (merMod, glmmTMB, or lm/glm when no random
## term is left). For resampling (R/semireg-resample.R), with every smooth's design kept:
##   y     another response (one value or cbind() row for each row of the fit)
##   X     a matrix in place of the fixed terms, the response then without the offset
##   null  no fixed terms but the intercept
##   rows  only these rows;  REML  ML or REML in place of the fit's
##   resvar  a gaussian lme4 fit of 'y' with these residual variances (the working model of a GLMM)
pm_sr_refit <- function(object, drop = character(0), random = NULL, whole = FALSE, y = NULL, X = NULL, null = FALSE,
                        rows = NULL, REML = NULL, resvar = NULL) {
  r <- object$refit
  resample <- !is.null(y) || !is.null(X) || null || !is.null(rows)
  if (resample) r <- pm_sr_refit_parts(r, y, X, null, rows, resvar)
  if (!is.null(REML)) r$REML <- REML
  keep <- setdiff(names(r$smoothZ), drop)
  f <- r$formula
  specials <- pm_special_terms(f)        # glmmTMB ar1(), ou(), ...: kept as written
  bars <- pm_plain_bars(f, specials)
  grp <- vapply(bars, function(b) paste(all.vars(b[[3]]), collapse = ":"), "")
  other <- bars[!grp %in% names(r$smoothZ)]
  fixed <- pm_nobars(f)
  # the stored offset is the fit's whole offset (the call's and the formula's
  # offset() terms, as lme4 and TMB hold it): the offset() terms leave the
  # formula, else the refit counts them twice
  if (!is.null(r$offset)) fixed[[3]] <- pm_drop_offset(fixed[[3]])
  e <- new.env(parent = asNamespace("predictmeans"))
  other_txt <- c(vapply(other, function(b) paste0("(", paste(deparse(b, width.cutoff = 500L), collapse = " "), ")"), ""),
                 vapply(specials, function(b) paste(deparse(b, width.cutoff = 500L), collapse = " "), ""))
  if (!is.null(random)) other_txt <- random
  rhs <- c(paste(deparse(fixed[[3]], width.cutoff = 500L), collapse = " "), other_txt)
  f_new <- stats::as.formula(paste(paste(deparse(f[[2]], width.cutoff = 500L), collapse = " "), "~",
                                   paste(rhs, collapse = " + ")), env = e)
  e$sr_data <- r$data
  e$sr_Z <- r$smoothZ[keep]
  e$sr_w <- r$weights
  e$sr_off <- r$offset
  quiet <- pm_quiet
  if (identical(r$engine, "glmmTMB")) {
    cl <- call("pm_semireg_tmb", formula = f_new, data = quote(sr_data), smoothZ = quote(sr_Z), family = r$family,
               ziformula = r$ziformula, dispformula = r$dispformula, REML = r$REML, predict_info = FALSE)
    if (!is.null(r$weights)) cl$weights <- quote(sr_w)
    if (!is.null(r$offset)) cl$offset <- quote(sr_off)
  } else if (!length(keep) && !length(other_txt)) {
    # no random term left: lm / glm (REML log-likelihood for a gaussian REML fit)
    environment(fixed) <- e
    dd <- r$data
    dd$.pm_w <- if (is.null(r$weights)) rep(1, nrow(dd)) else r$weights
    dd$.pm_off <- if (is.null(r$offset)) rep(0, nrow(dd)) else r$offset
    # the weights and offset as columns of the data (found there by the fitting function)
    w <- as.name(".pm_w")
    off <- as.name(".pm_off")
    if (is.null(r$family)) {
      fit <- eval(call("lm", fixed, data = quote(dd), weights = w, offset = off))
      return(structure(list(fit = fit), class = "pm_lm_reml", REML = isTRUE(r$REML)))
    }
    return(eval(call("glm", fixed, family = r$family, data = quote(dd), weights = w, offset = off)))
  } else {
    cl <- call("pm_semireg_lme4", formula = f_new, data = quote(sr_data), smoothZ = quote(sr_Z), REML = r$REML,
               predict_info = FALSE, control = r$control)
    if (!is.null(r$family)) cl$family <- r$family
    if (!is.null(r$weights) && any(r$weights != 1)) cl$weights <- quote(sr_w)
    if (!is.null(r$offset)) cl$offset <- quote(sr_off)
  }
  fit <- quiet(eval(cl, e))
  # gaussian lme4 refits: also from the full fit's variances (the dropped ones left out), the higher REML kept. A
  # reduced model that holds the full optimum (a dropped variance at 0) then cannot stop below it at a local optimum
  # (review of 2026-12-23: LRT 0.21 for a variance estimated at 0 after the full fit's restart, pm_sr_restart())
  fam <- r$family
  if (!resample && identical(cl[[1]], as.name("pm_semireg_lme4")) &&
      (is.null(fam) || (identical(fam$family, "gaussian") && identical(fam$link, "identity")))) {
    fit <- pm_sr_refit_from_full(object, fit, cl, e)
  }
  # whole = TRUE: the semireg result (its glmmTMB structure 'tmbf' is needed
  # by the parametric bootstrap, R/vc-test.R)
  if (whole) return(fit)
  if (is.list(fit) && !is.null(fit$semer)) fit$semer else fit
}

## The parts 'r' of a refit (fit$refit) with another response, fixed part or rows (arguments of pm_sr_refit())
pm_sr_refit_parts <- function(r, y, X, null, rows, resvar) {
  f <- r$formula
  if (!is.null(y)) {
    r$data$.pm_y <- y
    f[[2]] <- quote(.pm_y)
  }
  if (null || !is.null(X)) {
    # (offset() terms of the formula are in r$offset)
    bars <- c(vapply(pm_plain_bars(f, pm_special_terms(f)), function(b) paste0("(", deparse1(b), ")"), ""),
              vapply(pm_special_terms(f), deparse1, ""))
    if (!is.null(X)) {
      r$data$.pm_X <- X
      r$offset <- NULL
    }
    f <- stats::as.formula(paste(deparse1(f[[2]]), "~", paste(c(if (null) "1" else "0 + .pm_X", bars),
                                                              collapse = " + ")),
                           env = environment(f))
  }
  r$formula <- f
  if (!is.null(resvar)) {
    # (the working response is without the offset, which may stand in the formula)
    r$formula[[3]] <- pm_drop_offset(r$formula[[3]])
    r$engine <- "lme4"
    r$family <- NULL
    r$weights <- 1/resvar
    r$offset <- NULL
    r$REML <- TRUE
    r$control <- lme4::lmerControl(calc.derivs = FALSE, check.conv.singular = "ignore")
  }
  if (!is.null(rows)) {
    r$data <- r$data[rows, , drop = FALSE]
    r$smoothZ <- lapply(r$smoothZ, function(Z) Z[rows, , drop = FALSE])
    if (length(r$weights)) r$weights <- r$weights[rows]
    if (length(r$offset)) r$offset <- r$offset[rows]
  }
  r
}

## A second refit started from the full fit's variance parameters (matched by name; the reduced model's own value
## for any it does not share), made only when the reduced deviance is lower there than at the first refit's optimum
## (one evaluation), and kept when its REML is higher by more than 1e-4.
pm_sr_refit_from_full <- function(object, fit, cl, e) {
  sem <- function(f) if (is.list(f) && !is.null(f$semer)) f$semer else f
  th0 <- tryCatch(lme4::getME(object$semer, "theta"), error = function(e) NULL)
  th1 <- tryCatch(lme4::getME(sem(fit), "theta"), error = function(e) NULL)
  if (length(th0) < 2 || !length(th1) || is.null(names(th1)) || !all(names(th1) %in% names(th0))) return(fit)
  st <- th0[names(th1)]
  if (max(abs(st - th1)) < 1e-6) return(fit)
  # one evaluation first: refit only when the reduced model's deviance is already lower at the full fit's values
  dfn <- tryCatch(sem(fit)@semireg_info$devfun, error = function(e) NULL)
  if (is.function(dfn)) {
    better <- tryCatch(dfn(unname(st)) < dfn(unname(th1)) - 2e-4, error = function(e) TRUE)
    dfn(unname(th1))                       # the fit's own state back (its merMod reads the deviance's environment)
    if (!isTRUE(better)) return(fit)
  }
  cl$start <- unname(st)
  fit2 <- tryCatch(pm_quiet(eval(cl, e)), error = function(err) NULL)
  if (is.null(fit2)) return(fit)
  if (as.numeric(stats::logLik(sem(fit2))) > as.numeric(stats::logLik(sem(fit))) + 1e-4) fit2 else fit
}

## logLik of an lm on the REML scale when the full fit was REML.
#' @exportS3Method logLik pm_lm_reml
logLik.pm_lm_reml <- function(object, ...) stats::logLik(object$fit, REML = isTRUE(attr(object, "REML")))
