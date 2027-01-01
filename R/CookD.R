#' Cook's Distances of a Linear (Mixed) Model
#'
#' @description
#' Cook's distances of the observations (or groups of observations) of a model fitted by \code{aov}, \code{lm},
#'   \code{glm}, \code{gls}, \code{lme}, \code{lmer}, \code{glmer}, \code{glmmTMB}, \code{mmrm::mmrm},
#'   \code{mgcv::gam} or \code{\link{semireg}}, with a plot.
#' @details
#' Cook's distance of an observation (or of a group of observations, \code{group}) is
#' \eqn{D = (\hat\beta - \hat\beta_{(-i)})' V^{-1} (\hat\beta - \hat\beta_{(-i)}) / p}, where
#' \eqn{\hat\beta_{(-i)}} are the fixed effects of the model refitted without it, \eqn{V} the covariance of
#' \eqn{\hat\beta} and \eqn{p} their number (for a \code{gam}, the effective degrees of freedom, as
#' \code{mgcv}'s \code{cooks.distance()}; the smoothing parameters are re-estimated for each deletion). For \code{lm}
#' and \code{aov} models and single observations this is
#' the exact closed form of \code{stats::cooks.distance()}. Other models are refitted for each deletion: exact also
#' for \code{glm} (\code{stats::cooks.distance()} for a \code{glm} is a one-step approximation), and for
#' mixed models, \code{gls} and \code{mmrm} fitted by maximum likelihood (the REML criterion changes with the fixed
#' effects). For repeated measures (\code{gls}, \code{mmrm}) delete whole subjects: \code{group = "subject"}.
#' (By visit, \code{mmrm} fits with correlations by lag, such as \code{ar1h} or \code{toep}, have no distance for a visit
#' in the middle: without it the lags would change.)
#' For GEE fits (\code{geepack::geeglm}) \eqn{V} is the model-based covariance (Preisser
#' and Qaqish 1996): the robust one is singular, or nearly, with few clusters.
#' A deletion that leaves a coefficient without data gives \code{NA}. Refitting a generalized linear mixed model
#' for every observation takes time; \code{group} deletes whole clusters, usually the more useful check for
#' mixed models.
#' @usage
#' CookD(model, group=NULL, plot=TRUE, id=3, ...)
#' @param model Model object returned by \code{aov} (without \code{Error()}), \code{lm}, \code{glm}, \code{gls},
#'   \code{lme}, \code{lmer}, \code{glmer}, \code{glmmTMB}, \code{mmrm}, \code{gam}, \code{\link{semireg}} or
#'   \code{\link{semireg_tmb}} (the fixed effects, each refit with its own smoothing parameters).
#' @param group Optional name (in "quotes") of a variable whose levels are deleted one at a time (e.g. the
#'   clusters of a mixed model); the default \code{NULL} deletes single observations.
#' @param plot \code{TRUE} (the default): draw the distances (\pkg{ggplot2}, as the Cook's distance panel of
#'   \code{\link{residplot}}).
#' @param id The number of the largest Cook's distances labelled in the plot (\code{idn} before 2.0, now as in
#'   \code{\link{residplot}}). The default value is 3.
#' @param ... Not used: \code{idn}, \code{newwd} (before 2.0) stop with their 2.0 spelling.
#' @return Invisibly, the Cook's distances (named by observation or group).
#' @seealso \code{\link{residplot}}, \code{\link{pm_check}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lme(yield ~ nitro*Variety, random=~1|Block/Variety, data=Oats)
#' CookD(fm)
#' CookD(fm, group = "Block")   # delete whole blocks
#' @name CookD
NULL

#' @export
CookD <- function (model, group=NULL, plot=TRUE, id=3, ...) {
  model <- pm_unsupported_stop(model)                      # scam, gss, SpATS, fields, rms (R/foreign.R)
  pm_semer_refit_stop(model, "CookD()")
  model <- pm_semer_for_refits(model)                      # (semireg() fits: R/semireg-resample.R)
  pm_bayes_refuse(model, "CookD()")                  # (Bayesian fits: R/bayes-core.R)
  # arguments removed in 2.0 stop with their 2.0 spelling (R/defunct.R)
  pm_defunct("CookD", match.call(), strict = TRUE, formals_of = formals(sys.function()))

  quiet <- pm_quiet
  # mixed models and gls by maximum likelihood (the REML criterion changes
  # with the fixed effects), each deletion refitted; the data rows (one method per class)
  model0 <- model
  st <- pm_cookd_setup(model, quiet)
  model <- st$model
  mdf <- st$mdf
  mp <- pm_model_parm(model, df = 0)
  beta0  <- mp$coef
  names(beta0) <- pm_refit_names(names(beta0), mdf)
  # (GEE: the model-based covariance, as Preisser and Qaqish 1996; the robust one is singular with few clusters)
  naive <- if (inherits(model, "geeglm")) model$geese$vbeta.naiv
  vcovb <- if (is.null(naive)) mp$vcov else structure(as.matrix(naive), dimnames = dimnames(mp$vcov))
  # (measured: distances right to 1% at a pivot of 0.005, with raw years up to 8 times too large in small trials;
  # nbinom2 without overdispersion 0.5 to 12 times the right ones)
  if (inherits(model, c("glmerMod", "glmmTMB")) &&
      !is.null(pm_x_hard(as.matrix(lme4::getME(model, "X")), pivot = 0.002, size = c(0.002, 500), spread = 0))) {
    warning("CookD(): a covariate is far from 0 (such as a year) or in very large or small units; the refits can then ",
            "stop short, which makes distances wrong, mostly too large. Centre or rescale it, e.g. I(year - 2000): ",
            "the model is the same.", call. = FALSE)
  }
  vb.inv <- pm_cookd_inverse(as.matrix(vcovb), model)

  failed <- NULL                               # the message of the first refit that stopped, and how many did
  nfailed <- 0
  refit_coef <- function(keep) {
    fit <- tryCatch(if (!is.null(st$refit)) st$refit(keep) else
      quiet(pm_refit(model, data = mdf[keep, , drop = FALSE])), error = function(e) {
      if (is.null(failed)) failed <<- conditionMessage(e)
      nfailed <<- nfailed + 1
      NULL
    })
    # (a gam shares an effect without data out among its coefficients, where an lm has NA)
    if (inherits(fit, "gam") && isTRUE(fit$rank < model$rank)) fit <- NULL
    b <- if (is.null(fit)) NULL else tryCatch(pm_model_parm(fit, df = 0)$coef, error = function(e) NULL)
    # a coefficient that the deletion leaves without data: no distance
    out <- rep(NA_real_, length(beta0))
    if (!is.null(b)) {
      names(b) <- pm_refit_names(names(b), mdf)
      out <- unname(b[names(beta0)])
    }
    out
  }
  if (is.null(group) || group%in%c("NULL", "")) {
    rn <- rownames(mdf)
    if (inherits(model, "lm") && !inherits(model, "glm")) {
      # lm, aov: the exact closed form, (b - b(-i))' X'X (b - b(-i)) / (p s^2)
      CookD <- stats::cooks.distance(model)
      CookD[!is.finite(CookD)] <- NA
      names(CookD) <- rn
      LOObeta <- NULL
    } else {
      LOObeta <- vapply(seq_along(rn), function(i) refit_coef(seq_along(rn) != i), numeric(length(beta0)))
    }
  } else {
    g <- pm_cookd_group(model0, mdf, group)
    rn <- unique(g[!is.na(g)])
    if (anyNA(g)) message(sum(is.na(g)), " row(s) without a value of ", sQuote(group), " stay in every refit.")
    LOObeta <- vapply(rn, function(x) refit_coef(!g %in% x), numeric(length(beta0)))
  }

  if (!is.null(LOObeta)) {
    if (all(is.na(LOObeta)) && !is.null(failed)) {
      stop("CookD(): every refit without one of the ", if (is.null(group)) "rows" else "groups", " failed (", failed,
           ").", call. = FALSE)
    }
    if (nfailed > 0) {
      hard <- !is.null(pm_x_hard(pm_health_X(model), pivot = 0.01, size = c(0.01, 500), spread = 0))
      warning("CookD(): ", nfailed, " of ", length(rn), " refits failed (", failed, "); their distances are NA.",
              if (hard) paste(" A covariate is far from 0 (such as a year) or in very large or small units. Centre or",
                              "rescale it, e.g. I(year - 2000): the model is the same."), call. = FALSE)
    }
    rK <- t(matrix(LOObeta, length(beta0)) - beta0)
    # p: the number of coefficients; for a gam the effective df (as mgcv's cooks.distance())
    p <- if (inherits(model, "gam")) sum(model$edf) else length(beta0)
    CookD <- rowSums((rK %*% vb.inv) * rK)/p
  }
  names(CookD) <- rn
  if (plot) print(pm_cookd_plot(CookD, id, group))
  return(invisible(CookD))
}

## The inverse of the covariance V of the coefficients (scaled first: year and year^2 are nearly collinear). A gam with
## aliased terms (an empty cell) has no unique coefficients, and a refit may drop another of them: then the distance is
## that of the functions of the coefficients that the data determine, C'(b - b(-i)) with covariance C'VC, as in the lm
## or glm without the aliased columns.
pm_cookd_inverse <- function(V, model = NULL) {
  p <- ncol(V)
  if (inherits(model, "gam") && isTRUE(model$rank < p)) {
    X <- stats::predict(model, type = "lpmatrix")
    lpi <- attr(X, "lpi")
    # (several linear predictors: each its own rows; and the penalties, which determine coefficients too)
    X <- if (length(lpi) < 2) matrix(X, ncol = p) else do.call(rbind, lapply(lpi, function(k) {
      X[, -k] <- 0
      matrix(X, ncol = p)
    }))
    for (s in model$smooth) for (S in s$S) {
      k <- s$first.para:s$last.para
      rows <- matrix(0, nrow(S), p)
      rows[, k] <- S * sqrt(sum(X[, k]^2) / max(sum(S^2), 1e-300))
      X <- rbind(X, rows)
    }
    alias <- pm_alias_null(X)                              # (in the scale of the columns; R/anova.R)
    k <- ncol(alias$Null)
    if (k != p - model$rank) {
      stop("CookD(): the coefficients of this gam that the data do not determine could not be found (", k, " in its ",
           "design, ", p - model$rank, " in the fit). Leave out the aliased terms, or centre the ",
           "covariates.", call. = FALSE)
    }
    C <- qr.Q(qr(alias$Null), complete = TRUE)[, -seq_len(k), drop = FALSE] * alias$scale
    return(C %*% pm_scaled_inverse(crossprod(C, V %*% C)) %*% t(C))
  }
  pm_scaled_inverse(V)
}

pm_scaled_inverse <- function(V) {
  s <- sqrt(diag(V))
  if (any(!is.finite(s) | s == 0)) {
    stop("CookD(): the fit has no finite SE for ", paste(utils::head(colnames(V)[!is.finite(s) | s == 0], 4),
         collapse = ", "), " (its Hessian is not positive definite). Simplify the model, or centre covariates with ",
         "large values, e.g. I(year - 2000).", call. = FALSE)
  }
  tryCatch(solve(V / outer(s, s), tol = 1e-17) / outer(s, s), error = function(e) {
    stop("CookD(): the coefficients are too close to collinear for a distance (", conditionMessage(e), "). Centre or ",
         "rescale the covariates, e.g. I(year - 2000).", call. = FALSE)
  })
}

## The levels of the variable 'group' for the rows 'mdf' of the refits: a variable of the model, else of its data
## (their rows must be those of the fit: pm_model_rows()).
pm_cookd_group <- function(model, mdf, group) {
  g <- mdf[[group]]
  if (is.null(g)) {
    d <- tryCatch(pm_model_rows(model), error = function(e) {
      why <- conditionMessage(e)
      if (grepl("^Can't find the data", why)) {
        why <- paste("The data of the fit can't be found from here (a gam does not keep the place it was fitted in):",
                     "run CookD() where the data are, under the name they have in the call of the fit.")
      }
      stop("CookD(): ", sQuote(group), " is not in the model, and can't be taken from its data. ", why, call. = FALSE)
    })
    g <- d[[group]]
    if (is.null(g)) stop("CookD(): there is no variable ", sQuote(group), " in the data of the model.", call. = FALSE)
  }
  as.character(g)
}

## The plot of CookD(): a spike per observation or group, the 'id' largest
## labelled, as the Cook's distance panel of residplot().
pm_cookd_plot <- function(cd, id = 3, group = NULL) {
  grp <- !(is.null(group) || group %in% c("NULL", ""))
  d <- data.frame(case = seq_along(cd), cook = unname(cd), label = names(cd))
  ok <- is.finite(d$cook)
  k <- pm_id_count(id)
  top <- if (k > 0 && any(ok)) utils::head(order(d$cook, decreasing = TRUE, na.last = NA), k) else integer(0)
  col <- pm_style_defaults$line
  p <- ggplot2::ggplot(d[ok, ], ggplot2::aes(x = .data$case, y = .data$cook)) +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$case, yend = 0), colour = col) +
    ggplot2::geom_point(data = d[top, , drop = FALSE], colour = col, size = 2) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), data = d[top, , drop = FALSE], vjust = -0.6, size = 3,
                       colour = "grey20") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.1))) +
    ggplot2::labs(title = "Cook's distance", x = if (grp) paste("Level of", group) else "Observation",
                  y = "Cook's distance") +
    pm_theme()
  # few groups: name them on the axis
  if (grp && nrow(d) <= 30) p <- p + ggplot2::scale_x_continuous(breaks = d$case, labels = d$label)
  p
}

## What CookD() refits: the model (mixed models and gls by ML) and its data
## rows, one method per class.
pm_cookd_setup <- function(model, quiet) UseMethod("pm_cookd_setup")
#' @exportS3Method NULL
pm_cookd_setup.default <- function(model, quiet) {
  stop("CookD() handles lm, aov, glm, gls, lme, mmrm, lmer, glmer, glmmTMB, gam and semireg models.", call. = FALSE)
}
#' @exportS3Method NULL
pm_cookd_setup.aovlist <- function(model, quiet) {
  stop("CookD() does not handle aov models with Error(): fit the error strata as random effects (lmer or lme).",
       call. = FALSE)
}
#' @exportS3Method NULL
pm_cookd_setup.lm <- function(model, quiet) list(model = model, mdf = pm_refit_data_checked(model))
#' @exportS3Method NULL
pm_cookd_setup.lme <- function(model, quiet) {
  mdf <- as.data.frame(pm_get_data(model))
  list(model = pm_refit(model, data = mdf, method = "ML", check = TRUE), mdf = mdf)
}
#' @exportS3Method NULL
pm_cookd_setup.gls <- pm_cookd_setup.lme
#' @exportS3Method NULL
pm_cookd_setup.lmerMod <- function(model, quiet) {
  if (!is.null(pm_semer_fit(model))) return(pm_cookd_semireg(pm_semer_fit(model)))
  mdf <- pm_refit_data(model)
  list(model = pm_check_refit(model, pm_refit(model, data = mdf, REML = FALSE, check = TRUE)), mdf = mdf)
}
## semireg() fits: the fixed coefficients (the design's and the straight-line parts of the smooths) of ML refits with
## the smooths' designs kept, each with its own smoothing parameters
pm_cookd_semireg <- function(sr) {
  list(model = pm_sr_refit(sr, rows = seq_len(nrow(sr$refit$data)), REML = FALSE), mdf = sr$refit$data,
       refit = function(keep) pm_sr_refit(sr, rows = keep, REML = FALSE))
}
#' @exportS3Method NULL
pm_cookd_setup.glmerMod <- function(model, quiet) {
  if (!is.null(pm_semer_fit(model))) return(pm_cookd_semireg(pm_semer_fit(model)))
  pm_cookd_setup.lm(model, quiet)
}
#' @exportS3Method NULL
pm_cookd_setup.glmmTMB <- function(model, quiet) {
  if (!is.null(pm_semer_fit(model))) return(pm_cookd_semireg(pm_semer_fit(model)))
  mdf <- pm_refit_data_checked(model)
  if (isTRUE(model$modelInfo$REML)) model <- quiet(pm_refit(model, data = mdf, REML = FALSE, check = TRUE))
  list(model = model, mdf = mdf)
}
