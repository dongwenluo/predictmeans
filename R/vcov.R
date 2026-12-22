## The 'vcov' argument of predictmeans(), contrastmeans(), pm_slopes() and
## pm_joint(): a covariance of the coefficients other than the model's.
##
##   NULL                  the model's (with vcov_adjust for lmer), as before;
##   "HC0" ... "HC3"       heteroscedasticity-consistent (sandwich) covariance
##                         for lm, aov and glm, equal to sandwich::vcovHC();
##   ~ cluster             cluster-robust (CR1) covariance for lm, aov and glm,
##                         equal to sandwich::vcovCL() (type "HC1": the factor
##                         G/(G-1) (n-1)/(n-p));
##   a matrix              used as given (rows and columns named by the
##                         coefficients, or in their order);
##   a function            called with the model, e.g. a function from
##                         clubSandwich for mixed models.

## Sandwich covariance of an lm or glm fit: (X'WX)^-1 M (X'WX)^-1, M the sum
## of outer products of the estimating functions w u x (u working residuals,
## w working weights), each scaled for HC1-HC3, or summed within clusters.
pm_vcov_sandwich <- function(model, type = "HC3", cluster = NULL) {
  # (only plain least-squares and glm fits: the bread is X'WX; geeglm, gam, svyglm, rlm, ... inherit "lm" but
  # estimate otherwise, so this sandwich would not be theirs)
  if (!class(model)[1] %in% c("lm", "aov", "glm", "negbin")) {
    stop("vcov = \"", type, "\" and vcov = ~cluster are for lm, aov and glm models",
         if (inherits(model, "lm")) paste0(" (not for class '", class(model)[1], "', whose estimates are not ",
                                           "least squares or a glm's)"),
         "; for other models give vcov a covariance matrix or a function (for mixed models e.g. from the ",
         "clubSandwich package; GEE and survey fits have their own sandwich covariance).", call. = FALSE)
  }
  b <- stats::coef(model)
  ok <- !is.na(b)
  X <- stats::model.matrix(model)[, ok, drop = FALSE]
  if (inherits(model, "glm")) {
    w <- model$weights
    u <- stats::residuals(model, type = "working")
  } else {
    w <- stats::weights(model)
    if (is.null(w)) w <- rep(1, nrow(X))
    u <- stats::residuals(model)
  }
  use <- w > 0
  X <- X[use, , drop = FALSE]
  w <- w[use]
  u <- u[use]
  n <- nrow(X)
  p <- ncol(X)
  Xw <- X * sqrt(w)
  B <- solve(crossprod(Xw))
  ef <- X * (w * u)                                # estimating functions, one row per observation
  if (!is.null(cluster)) {
    cluster <- cluster[use]
    G <- length(unique(cluster))
    if (G < 2) stop("vcov = ~cluster needs at least 2 clusters.", call. = FALSE)
    ef <- rowsum(ef, cluster, reorder = FALSE)
    adj <- G / (G - 1) * (n - 1) / (n - p)
  } else {
    h <- rowSums((Xw %*% B) * Xw)
    adj <- 1
    if (type == "HC1") adj <- n / (n - p)
    if (type == "HC2") ef <- ef / sqrt(1 - h)
    if (type == "HC3") ef <- ef / (1 - h)
  }
  V <- adj * B %*% crossprod(ef) %*% B
  dimnames(V) <- list(names(b)[ok], names(b)[ok])
  if (!is.null(cluster)) attr(V, "clusters") <- G        # the clusters used (rows with weight > 0)
  V
}

## The cluster variable of vcov = ~ g, for the observations used in the fit.
pm_vcov_cluster <- function(model, f) {
  vars <- all.vars(f)
  if (length(vars) != 1) stop("vcov = ~cluster takes one variable, e.g. vcov = ~ block.", call. = FALSE)
  dat <- pm_get_data(model)
  if (!vars %in% names(dat)) stop("cluster variable '", vars, "' is not in the model's data.", call. = FALSE)
  rn <- rownames(stats::model.frame(model))
  cl <- if (!is.null(rownames(dat)) && all(rn %in% rownames(dat))) dat[rn, vars] else dat[[vars]]
  if (length(cl) != length(rn)) stop("cannot match the cluster variable to the model's observations.", call. = FALSE)
  if (anyNA(cl)) stop("the cluster variable has missing values.", call. = FALSE)
  cl
}

## Resolve 'vcov' to a matrix matching the model's estimable coefficients
## (names(mp$coef)); attribute "label" describes it for the settings table.
pm_vcov_resolve <- function(model, vcov, coef_names) {
  if (is.null(vcov)) return(NULL)
  if (is.logical(vcov)) {
    stop("'vcov' takes \"HC0\" to \"HC3\", ~cluster, a matrix or a function; for Kenward-Roger standard errors ",
         "use 'vcov_adjust'.", call. = FALSE)
  }
  if (inherits(vcov, "formula")) {
    V <- pm_vcov_sandwich(model, cluster = pm_vcov_cluster(model, vcov))
    G <- attr(V, "clusters")
    label <- paste0("CR1, clusters: ", all.vars(vcov))
  } else if (is.character(vcov)) {
    type <- toupper(vcov[1])
    if (!type %in% c("HC0", "HC1", "HC2", "HC3")) {
      stop("vcov = \"", vcov[1], "\" is not available; use \"HC0\", \"HC1\", \"HC2\" or \"HC3\".", call. = FALSE)
    }
    V <- pm_vcov_sandwich(model, type)
    label <- type
  } else if (is.function(vcov)) {
    V <- vcov(model)
    label <- "user function"
  } else {
    V <- vcov
    label <- "user matrix"
  }
  V <- as.matrix(V)
  k <- length(coef_names)
  if (!is.null(rownames(V)) && !is.null(colnames(V)) && all(coef_names %in% rownames(V)) &&
      all(coef_names %in% colnames(V))) {
    V <- V[coef_names, coef_names, drop = FALSE]
  } else if (nrow(V) != k || ncol(V) != k) {
    stop("'vcov' must be a ", k, " x ", k, " matrix for the model's coefficients (",
         paste(utils::head(coef_names, 4), collapse = ", "), if (k > 4) ", ...", ").", call. = FALSE)
  } else {
    dimnames(V) <- list(coef_names, coef_names)
  }
  if (anyNA(V)) stop("'vcov' has missing values.", call. = FALSE)
  attr(V, "label") <- label
  if (inherits(vcov, "formula")) attr(V, "clusters") <- G     # (the df of R/inference.R: G - 1)
  V
}

## With a permlist the permutation statistics use their own covariance, so a
## 'vcov' is not used (for robust permutation tests: permmodels(robust = TRUE)).
pm_vcov_with_perm <- function(vcov, permlist) {
  if (is.null(vcov) || !pm_perm_given(permlist)) return(vcov)
  warning("'vcov' is not used with 'permlist'; for heteroscedasticity-robust permutation tests use ",
          "permmodels(..., robust = TRUE).", call. = FALSE)
  NULL
}

## Equivalence tests (two one-sided t tests, TOST) of differences or
## contrasts: 'equivalence' is a margin d (equivalence region -d to d) or
## c(lower, upper). The p-value is the larger of the two one-sided p-values
## (H0: estimate <= lower; H0: estimate >= upper), as emmeans' test(...,
## side = "equivalence") and marginaleffects' p_equiv.
## The scale the margins are on rides along as attributes (set once by pm_equiv_arg()): "ratio" margins (0.8, 1.25)
## are tested as their logs on the log-ratio scale of the comparisons; "response" margins on the differences of the
## back-transformed means (R/tidy.R); attribute "noun" names the quantity for the printed note.
pm_equiv_margins <- function(equivalence) {
  if (is.null(equivalence)) return(NULL)
  sc <- attr(equivalence, "scale")
  if (is.null(sc)) sc <- "comparison"
  e <- as.numeric(equivalence)
  if (sc == "ratio") {
    if (length(e) == 1 && is.finite(e) && e > 0 && e != 1) {
      e <- c(-1, 1) * abs(log(e))
    } else if (length(e) == 2 && !anyNA(e) && all(e >= 0) && e[1] < e[2] && (e[1] > 0 || is.finite(e[2]))) {
      e <- log(e)
    } else {
      stop("with equivalence_scale = \"ratio\", 'equivalence' is a ratio r (margins 1/r to r) or c(lower, upper) ",
           "with 0 <= lower < upper, not c(0, Inf) (c(0.8, Inf): non-inferiority).", call. = FALSE)
    }
  }
  if (length(e) == 1 && is.finite(e) && e > 0) e <- c(-e, e)
  if (length(e) != 2 || anyNA(e) || e[1] >= e[2] || !any(is.finite(e))) {
    stop("'equivalence' must be a positive margin d (equivalence between -d and d) or c(lower, upper) with ",
         "lower < upper, one of them finite (c(-d, Inf): non-inferiority).", call. = FALSE)
  }
  if (sc == "comparison") e else structure(e, scale = sc, noun = attr(equivalence, "noun"))
}

## 'equivalence' with its scale (equivalence_scale of predictmeans() and contrastmeans()), checked once: "ratio"
## needs comparisons on a log or logit scale ('kind' of pm_ratio_kind()), "response" back-transformed means.
pm_equiv_arg <- function(equivalence, scale, kind = NULL, has_response = FALSE, fun = "predictmeans",
                         trans_I = FALSE) {
  if (is.null(equivalence)) return(NULL)
  scale <- match.arg(scale, c("comparison", "response", "ratio"))
  if (scale == "ratio" && is.null(kind)) {
    stop("equivalence_scale = \"ratio\" needs comparisons of log or logit means (ratios, odds ratios, hazard ",
         "ratios); these are differences: give the margins on their scale (equivalence_scale = \"comparison\").",
         call. = FALSE)
  }
  if (scale == "response" && !has_response && trans_I) {
    stop("equivalence_scale = \"response\": trans = I keeps the means on the model scale; leave out trans = I or ",
         "give the margins on the scale of the comparisons.", call. = FALSE)
  }
  if (scale == "response" && !has_response) {
    stop(if (fun == "predictmeans") "equivalence_scale = \"response\" needs back-transformed means (a link or a "
         else "equivalence_scale = \"response\" is for the pairs of predictmeans() (",
         if (fun == "predictmeans") "transformed response); here the comparisons are already on the response scale."
         else "their response-scale differences); contrastmeans() tests contrasts on the model's scale.", call. = FALSE)
  }
  noun <- switch(scale, comparison = "difference", response = "response difference",
                 ratio = switch(kind, logit = "odds ratio", hazard = "hazard ratio", time = "time ratio", "ratio"))
  e <- structure(equivalence, scale = scale, noun = noun)
  pm_equiv_margins(e)                          # (checks the values on that scale)
  e
}

## What the test of the margins is, in words (one place for print() and pm_publish()): c(lower, upper) both finite
## is an equivalence test (TOST); c(-d, Inf) a non-inferiority test (one one-sided t test, H0: difference <= -d);
## c(-Inf, d) a non-superiority test (H0: difference >= d). pm_tost() gives each: the larger of the two one-sided
## p-values, the infinite margin's being 0. 'what' = "pairs" or "contrasts" for the count.
pm_equiv_kind <- function(e) {
  if (is.infinite(e[2])) "non-inferiority" else if (is.infinite(e[1])) "non-superiority" else "equivalence"
}
pm_equiv_desc <- function(e, fmt = function(v) format(signif(v, 3))) {
  noun <- attr(e, "noun")
  if (is.null(noun)) noun <- "difference"
  v <- pm_equiv_shown(e)
  switch(pm_equiv_kind(e),
         `non-inferiority` = paste0("Non-inferiority of the first level to the second (one-sided test, H0: ",
                                    noun, " <= ", fmt(v[1]), ")"),
         `non-superiority` = paste0("Non-superiority of the first level to the second (one-sided test, H0: ",
                                    noun, " >= ", fmt(v[2]), ")"),
         paste0("Equivalence (two one-sided tests, ", if (noun != "difference") paste0(noun, " "), "margins ",
                fmt(v[1]), " to ", fmt(v[2]), ")"))
}

## The margins on the scale the user gave them (ratios: exp() of the log margins tested).
pm_equiv_shown <- function(e) if (identical(attr(e, "scale"), "ratio")) exp(e) else as.numeric(e)

pm_tost <- function(est, se, df, margins) {
  df <- rep_len(as.numeric(df), length(est))
  df[is.na(df)] <- Inf
  p_lo <- stats::pt((est - margins[1]) / se, df, lower.tail = FALSE)
  p_hi <- stats::pt((est - margins[2]) / se, df)
  pmax(p_lo, p_hi)
}

## The default covariance of a gam fit (no 'vcov' given): corrected for the estimated smoothing parameters
## (mgcv's vcov(fit, unconditional = TRUE)) for non-gaussian families, the plain Bayesian covariance for gaussian
## ones: the rule of semipred() for semireg fits, set by the same option, predictmeans.semi_unconditional
## (TRUE/FALSE for every family). Simulations in dev/NEWS-2.0-development.md ("Splines block 7"): binomial
## curves 0.89-0.92 -> 0.91-0.93, gaussian curves near nominal without it from n = 45. NULL: keep the model's.
## Left out (plain covariance, as before): bam() fits (predict.bam() says the correction is not available for
## them), fits with several linear predictors (gaulss, ziplss, multinom, mvn: not checked against a reference),
## and fits without Vc (GCV/UBRE). The family from model$family: gamm()'s $gam has no family() method.
pm_vcov_gam_default <- function(model, coef_names) {
  if (!inherits(model, "gam") || inherits(model, "bam")) return(NULL)
  fam <- model$family
  if (is.null(fam) || isTRUE(fam$nlp > 1)) return(NULL)
  unc <- getOption("predictmeans.semi_unconditional")
  if (is.null(unc)) unc <- !identical(fam$family, "gaussian")
  if (!isTRUE(unc) || is.null(model$Vc)) return(NULL)        # (Vc: only fits by REML/ML or GCV have it)
  V <- as.matrix(stats::vcov(model, unconditional = TRUE))
  V <- V[coef_names, coef_names, drop = FALSE]
  attr(V, "label") <- "unconditional (smoothing parameters)"
  V
}
