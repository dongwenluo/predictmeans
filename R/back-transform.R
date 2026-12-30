## Back-transformation of means: the transformation of the response found in
## the model formula, Box-Cox and Yeo-Johnson transformations, and the mean
## of the back-transformed response (bias adjustment).

#' Box-Cox and Yeo-Johnson Transformations of a Response
#'
#' @description
#' Power transformations to use for the response in a model formula, e.g.
#' \code{lm(pm_boxcox(y, 0.25) ~ A)}. \code{\link{predictmeans}} and \code{\link{covariatemeans}} recognise them
#' (as they recognise \code{log(y)}, \code{log(y + c)}, \code{log10(y)}, \code{log2(y)}, \code{log1p(y)},
#' \code{sqrt(y)}, \code{y^p}, \code{1/y}, \code{qlogis(y)} and \code{asin(sqrt(y))}) and give the means
#' back-transformed to the original scale as well; \code{bias_adjust = TRUE} there gives the mean rather than the
#' median of the response for one observation.
#' @usage
#' pm_boxcox(y, lambda)
#' pm_yeojohnson(y, lambda)
#' @param y A numeric vector; positive for \code{pm_boxcox()}, any values for \code{pm_yeojohnson()}.
#' @param lambda The power: one number. Box-Cox: 1 leaves the shape of \code{y} as it is, 0.5 is like a square
#'   root, 0 is the logarithm, -1 like a reciprocal. \code{\link{pm_check}} reports the value the data suggest for
#'   an \code{lm} fit.
#' @details
#' Box-Cox: \eqn{(y^\lambda - 1)/\lambda}, and \eqn{\log y} for \eqn{\lambda = 0}. Yeo-Johnson (2000): the same for
#' \eqn{y + 1} when \eqn{y \ge 0}, and \eqn{-((1 - y)^{2 - \lambda} - 1)/(2 - \lambda)} (\eqn{-\log(1 - y)} for
#' \eqn{\lambda = 2}) when \eqn{y < 0}, so zero and negative values are allowed.
#'
#' Choose a transformation from the residuals of the model, not from the raw response, and prefer a generalized
#' linear (mixed) model for counts and proportions.
#' @return The transformed values.
#' @references
#' Box, G. E. P. and Cox, D. R. (1964), \emph{An analysis of transformations}, Journal of the Royal Statistical
#' Society B, 26(2), 211-252.
#'
#' Yeo, I.-K. and Johnson, R. A. (2000), \emph{A new family of power transformations to improve normality or
#' symmetry}, Biometrika, 87(4), 954-959.
#' @seealso \code{\link{predictmeans}}, \code{\link{pm_check}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#'   library(predictmeans)
#'   Oats <- as.data.frame(nlme::Oats)
#'   Oats$nitro <- factor(Oats$nitro)
#'   fm <- lm(pm_boxcox(yield, 0.5) ~ Block + nitro, data = Oats)
#'   predictmeans(fm, "nitro")$means
#' @name pm_boxcox
#' @aliases pm_yeojohnson
NULL

#' @export
pm_boxcox <- function(y, lambda) {
  pm_check_lambda(lambda)
  if (any(y <= 0, na.rm = TRUE)) stop("pm_boxcox() needs positive values; pm_yeojohnson() takes any.", call. = FALSE)
  if (abs(lambda) < 1e-12) log(y) else (y^lambda - 1)/lambda
}
pm_boxcox_inv <- function(lambda) {
  if (abs(lambda) < 1e-12) return(exp)
  # an integer 1/lambda (0.5, 1/3, -1): defined for every x, as the matching power y^lambda (the mean of the
  # back-transformed response then follows the model; limits and estimate are clipped to the domain, pm_back_ci())
  q <- 1/lambda
  if (abs(q - round(q)) < 1e-12) return(function(x) (lambda*x + 1)^round(q))
  function(x) pmax(lambda*x + 1, 0)^q
}

#' @export
pm_yeojohnson <- function(y, lambda) {
  pm_check_lambda(lambda)
  out <- y
  pos <- !is.na(y) & y >= 0
  neg <- !is.na(y) & y < 0
  out[pos] <- if (abs(lambda) < 1e-12) log1p(y[pos]) else ((y[pos] + 1)^lambda - 1)/lambda
  out[neg] <- if (abs(lambda - 2) < 1e-12) -log1p(-y[neg]) else -((1 - y[neg])^(2 - lambda) - 1)/(2 - lambda)
  out
}
pm_yeojohnson_inv <- function(lambda) {
  function(x) {
    out <- x
    pos <- !is.na(x) & x >= 0
    neg <- !is.na(x) & x < 0
    out[pos] <- if (abs(lambda) < 1e-12) expm1(x[pos]) else pmax(lambda*x[pos] + 1, 0)^(1/lambda) - 1
    out[neg] <- if (abs(lambda - 2) < 1e-12) -expm1(-x[neg]) else 1 - pmax(1 - (2 - lambda)*x[neg], 0)^(1/(2 - lambda))
    out
  }
}
pm_check_lambda <- function(lambda) {
  if (!is.numeric(lambda) || length(lambda) != 1 || !is.finite(lambda)) stop("'lambda' must be one number.", call. = FALSE)
  invisible(lambda)
}

## The back-transformation of a model's means when the user gives no 'trans': the inverse link, else the inverse of
## a transformed response in the formula (log(y), sqrt(y), ...): list(fun, link); NULL when the means are already on
## the response scale.
pm_default_trans <- function(model) {
  f <- pm_link_trans(model)
  if (!is.null(f)) return(list(fun = f, link = TRUE))
  r <- pm_response_trans(model)
  if (!is.null(r)) list(fun = r$fun, link = FALSE)
}

## The transformation of the response in the model formula and its inverse:
## NULL when the response is not transformed, or not in one of the forms
## known here. Returns list(fun (the inverse; exp itself for log(y), so that
## differences are also given as ratios), label (the response as written)).
pm_response_trans <- function(model) {
  if (inherits(model, "pm_mvfit")) return(model$trans)          # (the same for every response: R/multi-response.R)
  tt <- tryCatch(stats::terms(model), error = function(e) NULL)
  if (is.null(tt) || !isTRUE(attr(tt, "response") > 0)) return(NULL)
  e <- attr(tt, "variables")[[attr(tt, "response") + 1]]
  env <- attr(tt, ".Environment")
  if (is.null(env)) env <- globalenv()
  inv <- tryCatch(pm_parse_trans(e, env), error = function(err) NULL)
  if (is.null(inv)) return(NULL)
  list(fun = inv, label = paste(deparse(e), collapse = ""))
}

## The inverse of a response expression: f(y) or f(y + c), f one of log (any
## base), log10, log2, log1p, sqrt, a power, a reciprocal, qlogis, asin(sqrt()),
## pm_boxcox, pm_yeojohnson; I() and brackets are looked through. NULL when
## the expression is not of these forms.
pm_parse_trans <- function(e, env = globalenv()) {
  num <- function(x) {
    v <- tryCatch(eval(x, env), error = function(err) NULL)
    if (is.numeric(v) && length(v) == 1 && is.finite(v)) v else NULL
  }
  # y, (y), y + c, c + y, y - c: the constant added to the response
  offset <- function(a) {
    while (is.call(a) && identical(a[[1]], as.name("("))) a <- a[[2]]
    if (is.name(a)) return(0)
    if (is.call(a) && length(a) == 3 && as.character(a[[1]]) %in% c("+", "-")) {
      sgn <- if (identical(as.character(a[[1]]), "-")) -1 else 1
      if (is.name(a[[2]]) && !is.null(num(a[[3]])) && !length(all.vars(a[[3]]))) return(sgn*num(a[[3]]))
      if (sgn == 1 && is.name(a[[3]]) && !is.null(num(a[[2]])) && !length(all.vars(a[[2]]))) return(num(a[[2]]))
    }
    NULL
  }
  while (is.call(e) && as.character(e[[1]])[1] %in% c("(", "I")) e <- e[[2]]
  if (!is.call(e)) return(NULL)
  fn <- as.character(e[[1]])
  fn <- fn[length(fn)]                                  # (pkg::fun)
  off <- offset(e[[2]])
  minus <- function(f) if (isTRUE(off == 0)) f else function(x) f(x) - off
  if (fn %in% c("pm_boxcox", "pm_yeojohnson") && length(e) == 3 && !is.null(off)) {
    lambda <- num(e[[3]])
    if (is.null(lambda)) return(NULL)
    if (fn == "pm_yeojohnson") return(minus(pm_yeojohnson_inv(lambda)))
    # (Box-Cox values lie above -1/lambda for lambda > 0, below it for lambda < 0)
    dom <- if (abs(lambda) < 1e-12) NULL else if (lambda > 0) c(-1/lambda, Inf) else c(-Inf, -1/lambda)
    return(pm_trans_attr(minus(pm_boxcox_inv(lambda)), dom))
  }
  if (fn == "log" && !is.null(off)) {
    if (length(e) == 2) return(if (off == 0) exp else function(x) exp(x) - off)
    base <- num(e[[3]])
    if (is.null(base)) return(NULL)
    return(minus(function(x) base^x))
  }
  if (fn == "asin" && length(e) == 2) {
    s <- e[[2]]
    if (is.call(s) && identical(s[[1]], as.name("sqrt")) && isTRUE(offset(s[[2]]) == 0)) {
      return(pm_trans_attr(function(x) sin(x)^2, c(0, pi/2)))
    }
    return(NULL)
  }
  if (fn == "^" && length(e) == 3 && !is.null(off)) {
    p <- num(e[[3]])
    if (is.null(p) || p == 0 || length(all.vars(e[[3]]))) return(NULL)
    # (y^p >= 0 for p > 0, > 0 for p < 0; a negative power is decreasing). An integer 1/p (y^0.5, y^(1/3)) is
    # defined for every x, as sqrt(y)'s square: the mean of the back-transformed response then follows the model
    # (E (eta + e)^2 = eta^2 + sigma^2); the limits and the estimate are clipped to the domain (pm_back_ci())
    # An odd integer p (y^3, y^-1 = 1/y) is one-to-one on the whole line: no domain (as k/y), a negative y allowed.
    q <- 1/p
    if (abs(p - round(p)) < 1e-12 && round(p) %% 2 == 1) {
      inv <- if (abs(q - round(q)) < 1e-12) function(x) x^round(q) else function(x) sign(x)*abs(x)^q
      return(pm_trans_attr(minus(inv), NULL, pole = if (p < 0) 0))
    }
    inv <- if (abs(q - round(q)) < 1e-12) function(x) x^round(q) else function(x) pmax(x, 0)^q
    return(pm_trans_attr(minus(inv), c(0, Inf), pole = if (p < 0) 0))
  }
  if (fn == "/" && length(e) == 3) {                    # k/y, k/(y + c)
    k <- num(e[[2]])
    off <- offset(e[[3]])
    if (is.null(k) || length(all.vars(e[[2]])) || is.null(off)) return(NULL)
    return(pm_trans_attr(minus(function(x) k/x), NULL, pole = 0))
  }
  if (length(e) != 2 || is.null(off)) return(NULL)
  switch(fn,
         log10 = minus(function(x) 10^x),
         log2 = minus(function(x) 2^x),
         log1p = minus(expm1),
         sqrt = pm_trans_attr(minus(function(x) x^2), c(0, Inf)),
         qlogis = minus(stats::plogis),
         logit = minus(stats::plogis),
         NULL)
}

## The model-scale values a transformed response can take ('domain', c(lower, upper)) and a value where its inverse
## is not defined ('pole': 0 for k/y and negative powers), kept with the inverse for pm_back_ci() and the SEs.
pm_trans_attr <- function(f, domain = NULL, pole = NULL) {
  attr(f, "domain") <- domain
  attr(f, "pole") <- pole
  f
}

## x clipped to a domain c(lower, upper) (NULL: unchanged).
pm_clamp <- function(x, domain) if (is.null(domain)) x else pmin(pmax(x, domain[1]), domain[2])

## TRUE where a model-scale value lies outside the domain of the transformation (no response value there: the
## delta-method SE is not defined, the back-transformed value is that of the nearest boundary).
pm_outside <- function(x, domain) {
  if (is.null(domain)) return(rep(FALSE, length(x)))
  !is.na(x) & (x < domain[1] | x > domain[2])
}

## Limits on the response scale: the back-transformation h of both limits, ordered (a decreasing h such as 1/y
## swaps them). The one place for every table, curve and plot (2026-12-10, outside review F04). Model-scale limits
## are first clipped to the domain of the transformation (a sqrt-scale interval [-3, 5] is [0, 25] on the response
## scale: the exact image, sqrt(y) >= 0). NA where the model-scale interval lies wholly outside the domain (its
## image is empty), contains a pole of h (1/y with an interval through 0: the set is not an interval), or where the
## back-transformed estimate 'est' lies outside the limits (a 'trans' that is not monotone over the interval).
## Returns list(low, high).
pm_back_ci <- function(h, lo, hi, est = NULL, pole = attr(h, "pole"), domain = attr(h, "domain")) {
  away <- if (is.null(domain)) rep(FALSE, length(lo)) else
    !is.na(lo) & !is.na(hi) & (pmin(lo, hi) > domain[2] | pmax(lo, hi) < domain[1])
  lo <- pm_clamp(lo, domain)
  hi <- pm_clamp(hi, domain)
  a <- as.numeric(h(lo))
  b <- as.numeric(h(hi))
  low <- pmin(a, b)
  high <- pmax(a, b)
  bad <- rep(FALSE, length(low))
  if (!is.null(pole)) bad <- bad | (!is.na(lo) & !is.na(hi) & pmin(lo, hi) < pole & pmax(lo, hi) > pole)
  if (!is.null(est)) {
    tol <- function(v) ifelse(is.finite(v), 1e-8*abs(v), 0)
    bad <- bad | (!is.na(est) & !is.na(low) & !is.na(high) & (est < low - tol(low) | est > high + tol(high)))
  }
  if (any(away)) {
    low[away] <- high[away] <- NA_real_
    message("Some response-scale limits are NA: their interval lies wholly outside the values the transformed ",
            "response can take.")
  }
  bad <- bad & !away
  if (any(bad)) {
    low[bad] <- high[bad] <- NA_real_
    message("Some response-scale limits are NA: the back-transformation is not monotone over their interval ",
            "(an interval through the pole of 1/y, or a 'trans' that turns within it).")
  }
  list(low = low, high = high)
}

## The domain and pole of a GLM's inverse link (as pm_parse_trans() gives them for a transformed response):
## sqrt link mu = eta^2 needs eta >= 0, "1/mu^2" mu = eta^(-1/2) needs eta > 0, "inverse" has a pole at 0.
pm_link_attr <- function(f, link) {
  if (!is.character(link) || length(link) != 1) return(f)
  switch(link,
         sqrt = pm_trans_attr(f, c(0, Inf)),
         "1/mu^2" = pm_trans_attr(f, c(0, Inf), pole = 0),
         inverse = pm_trans_attr(f, NULL, pole = 0),
         f)
}

## Nodes and weights of Gauss-Hermite quadrature for a standard normal
## variable (Golub and Welsch): E f(Z) = sum(w f(z)).
pm_gauss_hermite <- function(n = 31) {
  i <- seq_len(n - 1)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i)
  e <- eigen(J, symmetric = TRUE)
  list(z = e$values, w = e$vectors[1, ]^2)
}

## The mean of the back-transformed response, E h(eta + u) with
## u ~ N(0, s2), and its derivative in eta (for the delta-method SE).
##   "exact"   Gauss-Hermite quadrature: exp(eta + s2/2) for a log, eta^2 +
##             s2 for a square root, and accurate for any smooth h
##   "taylor"  h + s2/2 h'' (second order, as emmeans' bias.adjust): too low
##             for a log when s2 is large
## bf: pm_back_funs(). Returns list(h, d).
## s2: one variance, or one per element of x (random slopes: the variance
## depends on the row, pm_bias_rows(), R/response-scale.R); the functions
## take it as their second argument (default s2).
pm_bias_funs <- function(bf, s2, method = c("exact", "taylor")) {
  method <- match.arg(method)
  one <- function(f, f2, what) function(x, v = s2) {
    v <- rep_len(v, length(x))
    out <- numeric(length(x))
    for (u in unique(v)) {
      i <- which(v == u | (is.na(v) & is.na(u)))
      out[i] <- if (method == "exact" && isTRUE(u > 0)) pm_normal_mean(f, sqrt(u), what)(x[i]) else
        if (isTRUE(u == 0)) f(x[i]) else f(x[i]) + u/2 * f2(x[i])   # second order; u = 0: f itself (no f2)
    }
    out
  }
  list(h = one(bf$h, bf$d2, "mean"), d = one(bf$d1, bf$d3, "derivative of the mean"))
}

## E f(x + s Z), Z standard normal, for each x. The mean exists only when f is
## finite and has no pole where the normal has mass: f is first scanned on a
## grid of z in [-38, 38] (beyond, the normal density is 0 in double
## precision), a step of 0.05. Non-finite values (outside the domain, an
## overflow) stop; so does a pole between grid points, found where |f| has a
## local peak or changes sign: |f| maximised in that bracket (optimize())
## exceeding 1000 times its ends is a pole (1/x: the mean does not exist for
## any s > 0, however far the pole), while a smooth zero or bump stays at the
## size of the ends. The value: Gauss-Hermite quadrature with 31 and 61 nodes;
## where they differ (a wide s, steep parts) adaptive integration over the
## grid's range where f(x + s z) dnorm(z) is not negligible, split at its peak
## (for exp the mass is near z = s, which integrate() on (-Inf, Inf) misses).
## A bounded h (a probability) always has a mean in its range; a stop offers
## the second-order approximation (bias_adjust = "taylor"). (Before 2.0.0 was
## released: a silent fallback to the second-order formula, which gave
## probabilities below 0; review-semireg-2 B.)
pm_normal_mean <- function(f, s, what) {
  g1 <- pm_gauss_hermite(31)
  g2 <- pm_gauss_hermite(61)
  zg <- seq(-38, 38, by = 0.05)
  nz <- length(zg)
  fail <- function(x, why) {
    stop("bias_adjust: the ", what, " of the back-transformed response does not exist at ", signif(x, 4),
         " on the model scale with SD ", signif(s, 3), " (the back-transformation ", why, " within 38 SDs of the ",
         "random variation). Use bias_adjust = \"taylor\" for the second-order approximation, or bias_adjust = FALSE.",
         call. = FALSE)
  }
  pole <- function(x, Fv) {
    a <- abs(Fv)
    inner <- 2:(nz - 1)
    peak <- inner[a[inner] > a[inner - 1] & a[inner] >= a[inner + 1]]
    flip <- which(Fv[-nz] * Fv[-1] < 0)
    br <- rbind(cbind(peak - 1, peak + 1), cbind(flip, flip + 1))
    for (k in seq_len(nrow(br))) {
      lim <- zg[br[k, ]]
      top <- suppressWarnings(stats::optimize(function(z) abs(f(x + s*z)), lim, maximum = TRUE, tol = 1e-12)$objective)
      if (!is.finite(top) || top > 1000 * max(a[br[k, ]])) return(TRUE)
    }
    FALSE
  }
  function(x) {
    out <- rep(NA_real_, length(x))
    ok <- !is.na(x)
    if (!any(ok)) return(out)
    xs <- x[ok]
    Fg <- matrix(suppressWarnings(f(outer(s*zg, xs, "+"))), nz)
    for (k in seq_along(xs)) {
      if (!all(is.finite(Fg[, k])) || pole(xs[k], Fg[, k])) fail(xs[k], "has a pole, leaves its domain or overflows")
    }
    q <- function(g) colSums(g$w * matrix(f(outer(s*g$z, xs, "+")), length(g$z)))
    a <- q(g1)
    v <- q(g2)
    redo <- !(is.finite(a) & is.finite(v) & abs(a - v) <= 1e-8 * pmax(1, abs(v)))
    for (k in which(redo)) {
      g <- abs(Fg[, k]) * stats::dnorm(zg)
      m <- which.max(g)
      on <- which(g > 1e-17 * g[m])
      lim <- zg[c(max(1, min(on) - 1), m, min(nz, max(on) + 1))]
      h <- function(z) f(xs[k] + s*z) * stats::dnorm(z)
      piece <- function(lo, hi) if (hi > lo) stats::integrate(h, lo, hi, rel.tol = 1e-10, subdivisions = 1000L)$value else 0
      v[k] <- tryCatch(piece(lim[1], lim[2]) + piece(lim[2], lim[3]), error = function(e) fail(xs[k], "is too steep to integrate"))
    }
    out[ok] <- v
    out
  }
}

## What the back-transformed means are (settings$back_transform): NULL when
## there are none, else list(by, estimate):
##   a GLM: the mean; a GLMM: the response of a typical cluster (random
##   effects zero); a transformed response: the median of the response for one
##   observation (also the geometric mean for a log); with bias_adjust: the mean.
## 'over': the fixed factors the means average over (note: what 'estimate' says holds for each cell, and how the
## cells are averaged); 'bias_method': "taylor" is the second-order approximation.
pm_back_label <- function(means, by, link_scale, model, bias_adjusted, average = "link", over = NULL,
                          bias_method = "exact", trans = NULL, random = NULL) {
  if (is.null(means$response)) return(NULL)
  # random effects to average over ('random': given for semireg fits, whose smooths are random effects of the fit
  # but not clusters: pm_sr_design_re())
  if (is.null(random)) random <- inherits(model, c("merMod", "glmmTMB", "lme"))
  user_on_link <- !link_scale && !is.null(pm_link_trans(model))
  estimate <- if (inherits(model, "pm_catfit")) {
    "probability of the class"
  } else if (!is.null(pm_scale_name(model))) {    # a class's own name of the scale (survival models, the fallback)
    if (link_scale) pm_scale_name(model) else if (inherits(model, "pm_foreign"))
      "inverse of the response transformation of the class's linear predictor (its own quantity, e.g. a quantile for rq)" else
      paste0("the user's 'trans' of the linear predictor (exp gives the ", pm_scale_name(model), ")")
  } else if (link_scale && !random) {
    "mean"                                         # (no random effects: bias_adjust has nothing to average over)
  } else if (bias_adjusted) {
    if (identical(bias_method, "taylor")) "approximate mean (bias adjusted to second order, bias_adjust = \"taylor\")" else
      "mean (bias adjusted)"
  } else if (user_on_link) {
    "the user's 'trans' of the link-scale mean (not the model's inverse link)"
  } else if (link_scale) {
    "typical cluster (random effects at zero; bias_adjust = TRUE gives the mean over the clusters)"
  } else {
    pm_median_label(model, trans)
  }
  # means over other factors: what the estimate says holds for each cell; the means average the cells on the
  # model scale and back-transform that average, or (average = "response") average the back-transformed cells
  cells <- if (identical(over, "the data rows")) "rows" else "cells"     # (weights = "rows": G-computation)
  note <- if (length(over) && !inherits(model, "pm_catfit")) {
    if (identical(average, "response")) paste0("Over ", paste(over, collapse = ", "), ": the back-transformed ", cells,
                                               " are averaged.") else {
      rt <- if (link_scale) NULL else tryCatch(pm_response_trans(model), error = function(e) NULL)
      paste0("Over ", paste(over, collapse = ", "), ": the ", cells, " are averaged on the ",
             if (link_scale) "link" else if (is.null(rt)) "model" else rt$label,
             " scale, then back-transformed (average = \"response\" averages the back-transformed ", cells, ").")
    }
  }
  # bias_hint: the label itself says what bias_adjust = TRUE gives (pm_publish() then leaves out that advice)
  list(by = if (is.na(by)) "trans" else by, estimate = estimate, average = average, note = note,
       bias_hint = grepl("bias_adjust = TRUE gives", estimate, fixed = TRUE))
}

## The Box-Cox power the residuals of a linear model suggest: the profile
## likelihood estimate of lambda and its 95% interval (as MASS::boxcox()), for an
## lm fit with a positive, untransformed response. NULL otherwise.
pm_boxcox_profile <- function(model) {
  if (!inherits(model, "lm") || inherits(model, c("glm", "mlm", "aovlist", "gam"))) return(NULL)
  if (!is.null(pm_response_trans(model))) return(NULL)
  y <- tryCatch(stats::model.response(stats::model.frame(model)), error = function(e) NULL)
  if (!is.numeric(y) || is.matrix(y) || any(y <= 0) || length(unique(y)) < 5) return(NULL)
  w <- model$weights                                          # (weights all equal are no weights)
  if (!is.null(w) && diff(range(w)) > 1e-12 * max(w) || !is.null(model$offset)) return(NULL)
  # profile log-likelihood of lambda: -n/2 log(RSS(lambda)/n) + (lambda - 1) sum(log y)
  qrx <- model$qr
  if (is.null(qrx) || length(y) != nrow(qrx$qr)) return(NULL)
  logy <- log(y)
  n <- length(y)
  lam <- seq(-3, 3, by = 0.01)
  ll <- vapply(lam, function(l) {
    z <- if (abs(l) < 1e-8) logy else (y^l - 1)/l
    -n/2 * log(sum(qr.resid(qrx, z)^2)/n) + (l - 1) * sum(logy)
  }, numeric(1))
  if (any(!is.finite(ll))) return(NULL)
  bc <- list(x = lam, y = ll)
  best <- which.max(bc$y)
  inside <- bc$x[bc$y >= bc$y[best] - stats::qchisq(0.95, 1)/2]
  lo <- min(inside)
  hi <- max(inside)
  # the usual powers, when the interval holds one: the closest to the estimate
  usual <- c(-1, -0.5, 0, 0.5, 1, 2)
  ok <- usual[usual >= lo & usual <= hi]
  pick <- if (length(ok)) ok[which.min(abs(ok - bc$x[best]))] else NA_real_
  name <- c("1/y", "1/sqrt(y)", "log(y)", "sqrt(y)", "none", "y^2")[match(pick, usual)]
  list(lambda = bc$x[best], lower = lo, upper = hi, pick = pick, name = name,
       edge = lo <= -3 + 1e-8 || hi >= 3 - 1e-8)
}

## What the back-transformed mean of a transformed response is: the median of the response for one observation
## (a monotone transformation keeps the median; the model is normal, so symmetric, on its scale), also the geometric
## mean for log(y), log10(y), log2(y). A reciprocal (1/y, y^-1, y^-3) is monotone only on each side of its pole: the
## median holds while the model scale keeps one sign. A user's 'trans' that is not the inverse of the formula's
## transformation (pm_trans_mismatch()): no median of y, said so.
pm_median_label <- function(model, trans = NULL) {
  rt <- tryCatch(pm_response_trans(model), error = function(e) NULL)
  lab <- if (is.null(rt)) NULL else rt$label
  if (!is.null(trans) && !is.null(pm_trans_mismatch(model, trans))) {
    return(paste0("given 'trans' of the model-scale mean (not the inverse of ", lab, ", so not a median of the response)"))
  }
  e <- if (is.null(lab)) NULL else tryCatch(str2lang(lab), error = function(err) NULL)
  several <- !is.null(pm_response_factor(model))                               # (R/multi-response.R)
  y <- if (several) "each response" else if (is.null(e)) "the response" else all.vars(e)[1]
  geo <- !is.null(lab) && grepl("^log(10|2)?\\([A-Za-z._][A-Za-z0-9._]*\\)$", lab)
  pole <- !is.null(rt) && !is.null(attr(rt$fun, "pole")) && is.null(attr(rt$fun, "domain"))   # (both signs allowed)
  paste0("median of ", y, " for one observation", if (geo) " (also the geometric mean)",
         if (pole) paste0(" while ", lab, " keeps one sign (a reciprocal is monotone only on each side of 0)"),
         if (!several) "; bias_adjust = TRUE gives the mean")
}

## A 'trans' given for a response transformed in the model formula: used as given, with a warning when it is not the
## inverse of that transformation (trans = exp for log(y + 2) leaves out the - 2: means 2 too high), and the
## back-transformation label says so (pm_back_label()). Compared at the 10%, 50% and 90% points of the fitted values
## (the model scale), within the domain of the inverse (pm_clamp(): the sqrt inverse is clipped at 0, so a user's
## pmax(x, 0)^2 agrees). Nothing for a model with a link, or trans = I. pm_trans_mismatch() returns NULL, or the
## formula's transformation with the first point where the two differ.
pm_trans_mismatch <- function(model, trans) {
  if (!is.function(trans) || identical(trans, I) || !is.null(pm_link_trans(model))) return(NULL)
  rt <- tryCatch(pm_response_trans(model), error = function(e) NULL)
  if (is.null(rt)) return(NULL)
  x <- tryCatch({
    f <- if (inherits(model, "brmsfit")) stats::fitted(model)[, "Estimate"] else stats::fitted(model)
    unname(stats::quantile(as.numeric(f), c(0.1, 0.5, 0.9), na.rm = TRUE))
  }, error = function(e) NULL)
  if (!length(x) || !all(is.finite(x))) return(NULL)
  x <- pm_clamp(x, attr(rt$fun, "domain"))
  a <- suppressWarnings(as.numeric(trans(x)))
  b <- suppressWarnings(as.numeric(rt$fun(x)))
  ok <- is.finite(a) & is.finite(b)
  bad <- ok & abs(a - b) > 1e-6 * pmax(1, abs(b))
  if (!any(bad) && any(ok)) return(NULL)
  i <- if (any(bad)) which(bad)[1] else 2L
  list(label = rt$label, x = x[i], a = a[i], b = b[i])
}
pm_trans_check <- function(model, trans) {
  m <- pm_trans_mismatch(model, trans)
  if (!is.null(m)) {
    f <- function(v) format(signif(v, 4))
    warning("'trans' is not the inverse of ", m$label, ", the response's transformation in the model formula (at ",
            f(m$x), ": ", f(m$a), " by 'trans', ", f(m$b), " by the inverse); the 'response' columns use 'trans'. ",
            "Leave 'trans' out: the inverse of the formula's transformation is found and used.", call. = FALSE)
  }
  invisible(m)
}
