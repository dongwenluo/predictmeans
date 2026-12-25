## Fits of several responses, and VGAM fits whose means are linear predictors: lm() and aov() of cbind(y1, y2, ...)
## (class "mlm") and VGAM::vglm() of every family whose fitted mean is a parameter with a linear predictor of its own
## (poissonff, binomialff, negbinomial, uninormal, binormal, betaff, gamma2, ...), with one or several responses.
## (The categorical vglm families: R/ordinal.R, R/categorical.R.)
##
## pm_means_model() turns such a fit into a carrier, class "pm_mvfit": the same model written for the responses stacked
## in one column, with the responses as the levels of a factor 'trait' (as in ASReml-R, dwreml and MCMCglmm),
##   .y ~ trait * (the terms of the fit).
## Its coefficients theta and their covariance V are the fit's own (all responses jointly), and the row of the design
## for response j at x is x' (each coefficient's column of x) times the entry H[k(j), ] of the constraint matrices,
## k(j) the linear predictor of the mean of response j; for lm fits, H picks the block of response j. Every front end
## then works as for any other model: means by trait, pairs, contrasts, curves and slopes, also between responses.
##   lm:   V = Sigma (x) (X'X)^-1, Sigma the residual (co)variances on nu = n - p df. A row of one response, or of
##         one combination of the responses, has exactly nu df; other rows Satterthwaite df, at least nu (pm_mv_df()).
##         Joint tests: exact F for one combination of the responses, exact Hotelling T^2 for one contrast over several
##         responses; others stop and name the multivariate tests of anova() (pm_mv_ftest()).
##   vglm: the fit's covariance, z tests (maximum likelihood).
## A term given without 'trait' is taken by trait: responses are never averaged (pm_mv_front()).

## TRUE for the fits handled here
pm_mv_is <- function(model) {
  inherits(model, "mlm") || (inherits(model, "vglm") && !inherits(model, "vgam") &&
                               !model@family@vfamily[1] %in% c("multinomial", "cumulative", "acat", "cratio", "sratio"))
}

## The carrier of such a fit; any other model as it is
pm_mv_model <- function(model) {
  if (!pm_mv_is(model)) return(model)
  pt <- if (inherits(model, "mlm")) pm_mv_parts_lm(model) else pm_mv_parts_vglm(model)
  tt <- stats::terms(model)
  q <- length(pt$responses)
  var <- if (q > 1) make.unique(c(all.vars(tt), "trait"), sep = "_")[length(all.vars(tt)) + 1L]
  labs <- attr(tt, "term.labels")
  rhs <- if (is.null(var)) c(if (!attr(tt, "intercept")) "0", if (length(labs)) labs else "1") else
    c(var, if (length(labs)) paste0(var, ":", labs))
  stacked <- stats::as.formula(paste(".y ~", paste(rhs, collapse = " + ")), env = attr(tt, ".Environment"))
  terms0 <- stats::delete.response(tt)
  fr <- if (isS4(model)) pm_vglm_frame(model) else stats::model.frame(model)
  y <- attr(tt, "response")
  keep <- setdiff(seq_along(fr), c(y, grep("^\\((weights|offset)\\)$", names(fr))))
  frame <- pm_mv_stack(fr[keep], pt$responses, var)
  frame <- cbind(data.frame(.y = as.vector(pt$y)), frame)
  if (!is.null(pt$weights)) frame[["(weights)"]] <- pt$weights
  out <- structure(list(fit = model, parts = pt, var = var, terms = stats::terms(stacked), terms0 = terms0,
                        frame = frame, call = stats::getCall(model),
                        contrasts = if (isS4(model)) model@contrasts else model$contrasts), class = "pm_mvfit")
  attr(out$frame, "terms") <- out$terms
  out$trans <- if (is.null(pt$link)) pm_mv_trans(attr(tt, "variables")[[y + 1L]], attr(tt, ".Environment"))
  out
}

## Rows of a data frame once for each response, with the factor of the responses
pm_mv_stack <- function(d, responses, var) {
  q <- length(responses)
  n <- nrow(d)
  if (is.null(var)) return(d)
  out <- d[rep(seq_len(n), q), , drop = FALSE]
  rownames(out) <- NULL
  out[[var]] <- factor(rep(responses, each = n), levels = responses)
  out[c(var, setdiff(names(out), var))]
}

## Names of the responses: the columns' names, else what the user wrote inside cbind()
pm_mv_names <- function(nm, q, tt) {
  if (length(nm) != q) nm <- rep("", q)
  first <- function(a, b) if (is.null(a)) b else a
  cb <- function(x) if (is.call(x)) if (identical(x[[1]], as.name("cbind"))) x else Reduce(first, lapply(x, cb))
  e <- cb(attr(tt, "variables")[[attr(tt, "response") + 1L]])                          # (also in log(cbind(...)))
  if (length(e) == q + 1L) {
    given <- vapply(as.list(e)[-1], function(a) paste(deparse(a), collapse = ""), "")
    nm[!nzchar(nm)] <- given[!nzchar(nm)]
  }
  nm[!nzchar(nm)] <- paste0("y", seq_len(q))[!nzchar(nm)]
  make.unique(gsub(":", ".", nm, fixed = TRUE))                    # (":" separates the factor levels of the labels)
}

## lm(cbind(y1, y2, ...) ~ ...)
pm_mv_parts_lm <- function(model) {
  B <- model$coefficients
  p <- nrow(B)
  q <- ncol(B)
  if (!is.null(model$offset)) {
    stop("predictmeans does not handle offsets in fits of several responses; fit each response on its own.",
         call. = FALSE)
  }
  if (p * q > 5000) {
    stop("This fit has ", q, " responses and ", p * q, " coefficients: too many for one joint covariance. Fit the ",
         "responses on their own, or fewer together.", call. = FALSE)
  }
  if (is.null(model$qr)) stop("This lm fit keeps no QR decomposition; refit it with qr = TRUE.", call. = FALSE)
  nu <- model$df.residual
  if (nu < 1) stop("The fit has no residual degrees of freedom: there is no estimate of the error variance.",
                   call. = FALSE)
  responses <- pm_mv_names(colnames(B), q, stats::terms(model))
  qx <- model$qr
  used <- qx$pivot[seq_len(model$rank)]                    # (the columns that are not aliased, in the order of the QR)
  R <- qx$qr[seq_along(used), seq_along(used), drop = FALSE]
  o <- order(used)
  XtXi <- chol2inv(R)[o, o, drop = FALSE]
  e <- as.matrix(model$residuals)
  w <- model$weights
  if (!is.null(w)) e <- e * sqrt(w)
  Sigma <- crossprod(e) / nu
  nm <- function(rows) paste0(rep(if (q > 1) paste0(responses, ":") else "", each = length(rows)), rows)
  theta <- stats::setNames(as.vector(B), nm(rownames(B)))
  V <- kronecker(Sigma, XtXi)
  dimnames(V) <- rep(list(nm(rownames(B)[sort(used)])), 2)
  y <- stats::model.response(stats::model.frame(model))
  list(theta = theta, V = V, H = kronecker(diag(q), matrix(1, 1, p)), col = rep(seq_len(p), q), xnames = rownames(B),
       pred = seq_len(q), responses = responses, y = as.matrix(y), weights = if (!is.null(w)) rep(w, q),
       mlm = list(Sigma = Sigma, XtXi = XtXi, nu = nu), family = "gaussian", link = NULL)
}

## The linear predictors of a vglm fit: coefficients theta, covariance V, and for each coefficient its column of x
## ('col', named in 'xnames') and its entry in each linear predictor (H, the constraint matrices side by side)
pm_vglm_parts <- function(model) {
  pm_need("VGAM", "vglm fits")
  if (!is.null(model@control$xij)) {
    stop("vglm fits with 'xij' (covariates that differ between predictors) are not supported.", call. = FALSE)
  }
  pm_vglm_stop(model)
  cm <- VGAM::constraints(model)
  theta <- VGAM::coef(model)
  H <- do.call(cbind, unname(cm))
  if (ncol(H) != length(theta)) stop("internal: the vglm constraints do not match its coefficients.", call. = FALSE)
  V <- tryCatch(as.matrix(VGAM::vcov(model)), error = function(e) NULL)
  # (rows that are not the coefficients: other parameters, whose errors the block of the coefficients would miss)
  if (is.null(V) || !all(is.finite(V)) || !setequal(names(theta), rownames(V))) V <- NULL else
    V <- V[names(theta), names(theta), drop = FALSE]
  list(theta = theta, V = V, H = H, col = rep(seq_along(cm), vapply(cm, ncol, integer(1))), xnames = names(cm))
}

## The model frame of a vglm fit (VGAM's method evaluates a call to vlm(), found only with VGAM attached)
pm_vglm_frame <- function(model) {
  if (length(model@model)) return(model@model)
  tt <- stats::terms(model)
  cl <- as.list(model@call)
  env <- attr(tt, ".Environment")
  eval(as.call(c(list(quote(stats::model.frame), tt), cl[intersect(names(cl), c("data", "subset", "na.action"))],
                 if (length(model@xlevels)) list(xlev = model@xlevels))), if (is.environment(env)) env else globalenv())
}

pm_mv_parts_vglm <- function(model) {
  pt <- pm_vglm_parts(model)
  fam <- model@family@vfamily[1]
  if (is.null(pt$V)) {
    stop("The vglm fit has no usable covariance matrix of its coefficients (a rank-deficient design?).", call. = FALSE)
  }
  if (any(model@offset != 0)) {
    stop("predictmeans does not handle offsets in vglm fits; use glm() or glmmTMB() for a rate.", call. = FALSE)
  }
  # the linear predictor of each response's mean: the parameter equal to the fitted mean in every row
  mu <- as.matrix(VGAM::fitted(model))
  P <- tryCatch(as.matrix(VGAM::predictvglm(model, untransform = TRUE)), error = function(e) NULL)
  link <- model@misc$link
  y <- as.matrix(VGAM::depvar(model))
  pred <- if (!is.null(P) && length(link) == ncol(P) && nrow(P) == nrow(mu)) pm_mv_match(mu, P)
  if (is.null(pred) || ncol(y) != ncol(mu)) {
    stop("predictmeans takes vglm fits whose fitted mean is a parameter with a linear predictor of its own ",
         "(poissonff, binomialff, negbinomial, uninormal, binormal, betaff, gamma2, ...) and the categorical families ",
         "(cumulative, propodds, acat, cratio, sratio, multinomial). In a ", fam, " fit the mean is not one of the ",
         "linear predictors (", paste(utils::head(model@misc$predictors.names, 4), collapse = ", "), "), so its means ",
         "are not linear in the coefficients.", call. = FALSE)
  }
  if (length(unique(link[pred])) > 1) {
    stop("The means of the responses of this vglm fit have different links (",
         paste(unique(link[pred]), collapse = ", "), "): fit them with one link, or on their own.", call. = FALSE)
  }
  q <- length(pred)
  w <- model@prior.weights
  w <- if (length(w)) rep_len(as.numeric(as.matrix(w)), length(y)) else NULL       # (one column, or one per response)
  c(pt, list(pred = pred, responses = if (q > 1) pm_mv_names(colnames(y), q, stats::terms(model)) else "mean", y = y,
             weights = w, family = switch(fam, poissonff = "poisson", binomialff = "binomial",
                                          negbinomial = "negative binomial", fam),
             link = pm_mv_link(link[[pred[1]]], model@misc$earg[[pred[1]]])))
}

## For each column of 'mu' the column of 'P' equal to it (each used once), or NULL when one has none
pm_mv_match <- function(mu, P) {
  tol <- 1e-8 * pmax(1e-8, apply(abs(mu), 2, max))
  out <- integer(0)
  for (j in seq_len(ncol(mu))) {
    hit <- setdiff(which(colSums(abs(P - mu[, j]) > tol[j]) == 0), out)
    if (!length(hit) || anyNA(hit)) return(NULL)
    out <- c(out, hit[1])
  }
  out
}

## VGAM's link of a mean as list(link = stats' name of it where it has one, linkinv, mu.eta); NULL for the identity
pm_mv_link <- function(link, earg) {
  if (link == "identitylink") return(NULL)
  std <- c(loglink = "log", logitlink = "logit", probitlink = "probit", clogloglink = "cloglog",
           cauchitlink = "cauchit", reciprocallink = "inverse")
  inv <- function(eta, deriv = 0) VGAM::eta2theta(eta, link = link, earg = earg)
  if (link %in% names(std)) {
    s <- stats::make.link(std[[link]])
    x <- c(0.3, 0.8, 1.7)
    if (isTRUE(all.equal(as.numeric(inv(x)), s$linkinv(x)))) return(list(link = std[[link]], linkinv = s$linkinv,
                                                                         mu.eta = s$mu.eta))
  }
  list(link = link, linkinv = function(eta) as.numeric(inv(eta)), mu.eta = NULL)
}

## The transformation of the responses in the formula, as pm_response_trans(): the same one for every response
## (log(cbind(y1, y2)), cbind(sqrt(y1), sqrt(y2))), or NULL, with a message when they differ
pm_mv_trans <- function(e, env) {
  if (!is.environment(env)) env <- globalenv()
  is_cb <- function(x) is.call(x) && identical(x[[1]], as.name("cbind"))
  parts <- if (is_cb(e)) as.list(e)[-1] else {
    swap <- function(x) if (is_cb(x)) as.name("y") else { if (is.call(x)) x[] <- lapply(x, swap); x }
    list(swap(e))
  }
  f <- lapply(parts, function(x) tryCatch(pm_parse_trans(x, env), error = function(err) NULL))
  none <- vapply(f, is.null, logical(1))
  if (all(none)) return(NULL)
  x <- c(0.1, 0.4, 0.9, 1.5)
  v <- lapply(f[!none], function(g) suppressWarnings(as.numeric(g(x))))
  if (any(none) || !all(vapply(v, function(a) isTRUE(all.equal(a, v[[1]])), logical(1)))) {
    message("The responses are transformed in different ways in the formula: the means stay on the scales of the ",
            "model.")
    return(NULL)
  }
  list(fun = f[[1]], label = paste(deparse(e), collapse = ""))
}

## ---- Methods of the carrier ---------------------------------------------

#' @exportS3Method stats::terms
terms.pm_mvfit <- function(x, ...) x$terms
#' @exportS3Method stats::formula
formula.pm_mvfit <- function(x, ...) stats::formula(x$terms)
#' @exportS3Method stats::model.frame
model.frame.pm_mvfit <- function(formula, ...) formula$frame
#' @exportS3Method stats::model.matrix
model.matrix.pm_mvfit <- function(object, ...) {
  pm_mv_design(object, if (inherits(object$fit, "mlm")) stats::model.matrix(object$fit) else
    VGAM::model.matrix(object$fit, type = "lm"))
}
#' @exportS3Method stats::weights
weights.pm_mvfit <- function(object, ...) object$parts$weights
#' @exportS3Method stats::nobs
nobs.pm_mvfit <- function(object, ...) nrow(object$frame)
#' @exportS3Method stats::family
family.pm_mvfit <- function(object, ...) {
  lk <- object$parts$link
  if (is.null(lk)) lk <- stats::make.link("identity")[c("linkinv", "mu.eta")]
  # (lk[["link"]], not lk$link: that is lk$linkinv when there is no name)
  structure(list(family = object$parts$family, link = if (is.null(lk[["link"]])) "identity" else lk[["link"]],
                 linkinv = lk$linkinv, mu.eta = lk$mu.eta), class = "family")
}
#' @exportS3Method
pm_coef.pm_mvfit <- function(model, ...) model$parts$theta
#' @exportS3Method
pm_vcov.pm_mvfit <- function(model, ...) model$parts$V
#' @exportS3Method stats::vcov
vcov.pm_mvfit <- function(object, ...) object$parts$V
#' @exportS3Method
pm_contrasts.pm_mvfit <- function(model, ...) model$contrasts
#' @exportS3Method
pm_linkinv.pm_mvfit <- function(model, ...) model$parts$link$linkinv
#' @exportS3Method
pm_data.pm_mvfit <- function(model, ...) pm_mv_recover(list(model = model))$data
#' @exportS3Method NULL
pm_freq_w.pm_mvfit <- function(model) if (identical(model$parts$family, "binomial")) model$parts$weights

## The design of the fit for rows of predictor values (basis X0 of one response, 'trait' in each row)
pm_mv_design <- function(model, X0, trait = NULL) {
  pt <- model$parts
  X0 <- as.matrix(X0)[, pt$xnames, drop = FALSE]
  if (is.null(trait)) {                                       # (every row for each response)
    trait <- rep(seq_along(pt$pred), each = nrow(X0))
    X0 <- X0[rep(seq_len(nrow(X0)), length(pt$pred)), , drop = FALSE]
  }
  X <- X0[, pt$col, drop = FALSE] * pt$H[pt$pred[trait], , drop = FALSE]
  dimnames(X) <- list(NULL, names(pt$theta))
  X
}
#' @exportS3Method
pm_basis.pm_mvfit <- function(model, newdata, xlev = NULL, ...) {
  X0 <- pm_basis.default(model$fit, newdata, terms = pm_terms_no_offset(model$terms0), contrasts = model$contrasts,
                         xlev = xlev[setdiff(names(xlev), model$var)])
  k <- if (is.null(model$var)) rep(1L, nrow(X0)) else match(as.character(newdata[[model$var]]), model$parts$responses)
  pm_mv_design(model, X0, k)
}

## The data of the fit, stacked: those of pm_recover_data() for the fit itself (info$data: the user's)
pm_mv_recover <- function(info) {
  m <- info$model
  fit <- m$fit
  tt <- stats::terms(fit)
  rhs <- all.vars(stats::formula(m$terms0))
  rec <- pm_recover_data(list(model = fit, thecall = m$call, rhs_vars = rhs, extra_vars = character(0),
                              resp_vars = character(0), offset_vars = character(0), data = info$data,
                              envir = if (is.null(attr(tt, ".Environment"))) globalenv() else attr(tt, ".Environment")))
  n <- nrow(m$parts$y)
  d <- if (length(rhs)) rec$data else as.data.frame(matrix(0, n, 0))
  if (nrow(d) != n) {
    stop("The data found for this fit have ", nrow(d), " complete rows, the fit ", n, ": give the data it was ",
         "fitted to with 'data'.", call. = FALSE)
  }
  d <- pm_mv_stack(d, m$parts$responses, m$var)
  d$.y <- as.vector(m$parts$y)
  list(data = d, needed = c(m$var, rec$needed), constants = rec$constants)
}

## ---- df and joint tests -------------------------------------------------

#' @exportS3Method NULL
pm_df_rule.pm_mvfit <- function(model, df_method, kr_info) {
  if (!df_method %in% c("auto", "residual")) {
    warning("'df_method = \"", df_method, "\"' does not apply to a ", class(model$fit)[1], " fit; ignored.",
            call. = FALSE)
  }
  # (own: also with df_method = "residual" the df of pm_df() below, which are the residual ones)
  list(df_type = if (is.null(model$parts$mlm)) "asymptotic", vcov_adj = NULL, own = TRUE)
}
#' @exportS3Method stats::df.residual
df.residual.pm_mvfit <- function(object, ...) if (is.null(object$parts$mlm)) Inf else object$parts$mlm$nu

#' @exportS3Method
pm_df.pm_mvfit <- function(model, L, joint = FALSE, ...) {
  mv <- model$parts$mlm
  if (is.null(mv)) return(NULL)
  if (joint) return(pm_mv_ftest(rbind(L), model$parts$theta[!is.na(model$parts$theta)], mv))
  structure(pm_mv_df(rbind(L), mv), label = "residual")
}

## df of each row of L (estimable coefficients, a block per response). The row as a p x q matrix A has the variance
## tr(Sigma G), G = A'(X'X)^-1 A. G of rank one (one response, or one combination of them): exactly nu df. Else
## Satterthwaite: nu tr(Sigma G)^2 / tr((Sigma G)^2), for S ~ Wishart(nu, Sigma) / nu; never below nu.
pm_mv_df <- function(L, mv) {
  q <- ncol(mv$Sigma)
  p <- ncol(mv$XtXi)
  out <- rep(mv$nu, nrow(L))
  block <- function(j) (j - 1) * p + seq_len(p)
  used <- matrix(vapply(seq_len(q), function(j) rowSums(abs(L[, block(j), drop = FALSE])) > 0, logical(nrow(L))),
                 ncol = q)
  rows <- which(rowSums(used) > 1)
  if (!length(rows)) return(out)
  U <- t(chol(mv$XtXi))
  # the rows that use the same responses together (most pairs of means use two of them)
  sets <- split(rows, do.call(paste, c(lapply(seq_len(q), function(j) as.integer(used[rows, j])), sep = "")))
  for (i in unname(sets)) {
    r <- which(used[i[1], ])
    s <- length(r)
    W <- lapply(r, function(j) L[i, block(j), drop = FALSE] %*% U)
    # M[, a, b]: element (a, b) of Sigma G in every row
    G <- array(0, c(length(i), s, s))
    for (a in seq_len(s)) for (b in seq_len(a)) G[, a, b] <- G[, b, a] <- rowSums(W[[a]] * W[[b]])
    M <- array(0, dim(G))
    for (b in seq_len(s)) M[, , b] <- matrix(G[, , b], ncol = s) %*% mv$Sigma[r, r]
    tr <- tr2 <- 0
    for (a in seq_len(s)) {
      tr <- tr + M[, a, a]
      for (b in seq_len(s)) tr2 <- tr2 + M[, a, b] * M[, b, a]
    }
    out[i] <- ifelse(tr2 > 0, mv$nu * tr^2 / tr2, mv$nu)
  }
  out
}

## The joint test of L theta = 0 (L of full row rank): its denominator df, with the F statistic as attribute "stat" and
## the numerator df nrow(L), and "scale", F over the Wald form / r (for a user's covariance). Exact in two cases:
## every row is of one combination of the responses (F on nrow(L), nu df), or every row has the same contrast of the
## coefficients (Hotelling's T^2 over r = nrow(L) combinations of the responses: F = T^2 (nu - r + 1) / (nu r) on
## r, nu - r + 1 df).
pm_mv_ftest <- function(L, theta, mv) {
  q <- ncol(mv$Sigma)
  p <- ncol(mv$XtXi)
  r <- nrow(L)
  V <- kronecker(mv$Sigma, mv$XtXi)
  L <- L / sqrt(rowSums((L %*% V) * L))         # (responses in very different units: L V L' a correlation matrix)
  Fw <- pm_wald_quad(L, theta, V) / r
  A <- array(t(L) * sqrt(diag(mv$XtXi)), c(p, q, r))          # (the coefficients in units of their SEs)
  if (pm_mv_rank1(matrix(aperm(A, c(2, 1, 3)), q))) return(structure(mv$nu, stat = Fw, scale = 1))
  if (pm_mv_rank1(matrix(A, p))) {
    d2 <- mv$nu - r + 1
    if (d2 < 1) stop("Too few residual df (", mv$nu, ") for a joint test over ", r, " responses.", call. = FALSE)
    return(structure(d2, stat = Fw * d2 / mv$nu, scale = d2 / mv$nu))
  }
  pm_adapter_stop("A joint test of several contrasts over several responses has no F test here: test within each ",
                  "response (by = the factor of the responses, the default), or use the multivariate tests of ",
                  "anova(fit) (Pillai, Wilks, ...).")
}

pm_mv_rank1 <- function(m) {
  d <- svd(m, 0, 0)$d
  length(d) < 2 || d[2] <= 1e-8 * d[1]
}

## ---- The front ends ------------------------------------------------------

## The model of a front end (its carrier), and the term by response: a 'modelterm' without the factor of the responses
## gets it in front, and 'by' (the factors within whose levels to compare) too ('auto' TRUE). Responses are never
## averaged over: they measure different things.
pm_mv_front <- function(model, modelterm = NULL, by = NULL) {
  model <- pm_mv_model(model)
  auto <- FALSE
  rf <- if (is.null(modelterm) || (is.character(modelterm) && length(modelterm) == 1)) pm_response_factor(model)
  if (!is.null(rf)) {
    v <- if (is.null(modelterm)) character(0) else trimws(strsplit(modelterm, ":", fixed = TRUE)[[1]])
    if (!rf$var %in% gsub("`", "", v, fixed = TRUE)) {
      auto <- TRUE
      modelterm <- paste(c(rf$var, v), collapse = ":")
      by <- unique(c(rf$var, by))
    }
  }
  list(model = model, modelterm = modelterm, by = by, auto = auto, var = rf$var, responses = rf$responses)
}

## The factor of the responses of a fit and its levels, list(var, responses); NULL for a fit of one response. The one
## rule of what counts as several responses: a carrier's factor, and in a dwreml fit of stacked responses the factor
## 'trait' of its fixed terms (the name ASReml-R reserves for the responses; cbind() fails inside dwreml).
pm_response_factor <- function(model) {
  if (inherits(model, "pm_mvfit")) {
    return(if (!is.null(model$var)) list(var = model$var, responses = model$parts$responses))
  }
  if (!inherits(model, "dwreml")) return(NULL)
  b <- pm_dw_base(model)
  if (!"trait" %in% all.vars(stats::delete.response(b$terms)) || is.numeric(b$data$trait)) return(NULL)
  lv <- levels(factor(b$data$trait))
  if (length(lv) > 1) list(var = "trait", responses = lv)
}

## Advice: comparisons between the responses (only when asked for; 'C': the contrasts of the means, columns named)
pm_advice_responses <- function(s, C = NULL) {
  if (is.null(s$response_factor)) return(NULL)
  if (!is.null(C)) {
    k <- match(s$response_factor, strsplit(s$modelterm, ":", fixed = TRUE)[[1]])
    lv <- strsplit(colnames(C), ":", fixed = TRUE)
    if (is.na(k) || !length(lv)) return(NULL)
    used <- rowsum(t(abs(C) > 1e-12) + 0, vapply(lv, `[`, "", k)) > 0
    if (all(colSums(used) < 2)) return(NULL)
  }
  pm_advice("across_responses", paste0(
    "Some comparisons are between different responses (", paste(utils::head(s$responses, 4), collapse = ", "),
    if (length(s$responses) > 4) ", ...", "): they mean something only for responses in the same unit. Give the term ",
    "without '", s$response_factor, "' to compare within each response."), "note")
}

## Advice: normal families of vglm (uninormal, binormal): ML standard deviations and normal limits, narrower than the
## t limits of lm(); said when by 3% or more (n rows, p coefficients per response).
pm_advice_vglm_normal <- function(model) {
  if (!inherits(model, "pm_mvfit") || !is.null(model$parts$mlm) || !is.null(model$parts$link) ||
      !model$parts$family %in% c("uninormal", "gaussianff", "binormal")) return(NULL)
  n <- nrow(model$parts$y)
  p <- length(model$parts$xnames)
  short <- 1 - stats::qnorm(0.975) * sqrt((n - p) / n) / stats::qt(0.975, max(n - p, 1))
  if (short < 0.03) return(NULL)
  pm_advice("vglm_normal", paste0(
    "This vglm fit (", model$parts$family, ") has maximum-likelihood standard deviations and normal limits: with ", n,
    " rows and ", p, " coefficients the 95% limits are ", round(100 * short), "% narrower than t limits. lm() of the ",
    "same model (cbind() for several responses) gives exact limits and tests."), "caution")
}

## Contrasts of the means of one response (levels 'levs', "trait:level"), given once and made for every response: one
## family of contrasts per response
pm_mv_ctrmatrix <- function(ctrmatrix, mv, levs, ctrnames = NULL) {      # ('mv': pm_mv_front())
  resp <- mv$responses
  m <- length(levs) / length(resp)
  one <- substring(levs[seq_len(m)], nchar(resp[1]) + 2L)
  C <- pm_ctrmatrix_arg(ctrmatrix, one, NULL, ctrnames)
  attr(C, "family") <- attr(C, "family_by") <- NULL
  nm <- rownames(C)
  if (is.null(nm)) nm <- paste("contrast", seq_len(nrow(C)))
  out <- kronecker(diag(length(resp)), C)
  dimnames(out) <- list(paste0(rep(resp, each = nrow(C)), ": ", nm), levs)
  attr(out, "family") <- rep(resp, each = nrow(C))
  attr(out, "family_by") <- mv$var
  out
}

## Scheffe's limits and p-values use F with the residual df: right for contrasts of one response, or of one combination
## of the responses (rows of L), not over several (their union would need the largest root of a Wishart matrix)
## ('model': the carrier, or for the contrasts of a result its settings and residual (co)variances)
pm_mv_scheffe <- function(model, adj, L = NULL, mv = if (inherits(model, "pm_mvfit")) model$parts$mlm,
                          var = if (inherits(model, "pm_mvfit")) model$var) {
  if (!identical(adj, "scheffe") || is.null(mv) || is.null(var)) return(invisible())
  if (!is.null(L)) {
    A <- array(t(L) * sqrt(diag(mv$XtXi)), c(ncol(mv$XtXi), ncol(mv$Sigma), nrow(L)))
    if (pm_mv_rank1(matrix(aperm(A, c(2, 1, 3)), ncol(mv$Sigma)))) return(invisible())
  }
  stop("adj = \"scheffe\" compares within one response (atvar = \"", var, "\", the default when the term is given ",
       "without it); over several responses use \"holm\" or \"bonferroni\".", call. = FALSE)
}

## The response of each row of a pairs table compared within the responses (settings$response_factor, in 'atvar');
## NULL for a fit of one response, or when the pairs compare responses
pm_pairs_response <- function(pairs, s) {
  v <- s$response_factor
  if (is.null(v) || !v %in% s$atvar) return(NULL)
  k <- match(v, strsplit(s$modelterm, ":", fixed = TRUE)[[1]])
  vapply(strsplit(as.character(pairs$level1), ":", fixed = TRUE), `[`, "", k)
}

## What a result says of its responses (settings): their factor and their names; none for a fit of one response
pm_mv_settings <- function(model) {
  rf <- pm_response_factor(model)
  if (!is.null(rf)) list(response_factor = rf$var, responses = rf$responses)
}

## The rows of a forest plot in one panel per response, when every row names its response first ("y1: a - b",
## "y1:a - y1:b"); 'd' as it is otherwise
pm_mv_panels <- function(d, s) {
  if (is.null(s$response_factor)) return(d)
  row <- as.character(d$row)
  hit <- vapply(s$responses, function(r) row == r | startsWith(row, paste0(r, ":")), logical(length(row)))
  hit <- matrix(hit, ncol = length(s$responses))
  if (!all(rowSums(hit) == 1)) return(d)
  resp <- s$responses[max.col(hit)]
  lab <- vapply(seq_along(row), function(i) {
    a <- trimws(sub(paste0(resp[i], ":"), "", row[i], fixed = TRUE))
    sub(paste0(" - ", resp[i], ":"), " - ", a, fixed = TRUE)
  }, "")
  d$row <- factor(lab, levels = rev(unique(lab)))
  d$by <- factor(resp, levels = s$responses)
  d
}

## The user's data of a plot, stacked by response (columns named as the responses; or already stacked)
pm_mv_plot_data <- function(d, s) {
  if (s$response_factor %in% names(d)) return(d)
  miss <- setdiff(s$responses, names(d))
  if (length(miss)) {
    stop("The data must have the responses as columns; not found: '", paste(miss, collapse = "', '"), "'.",
         call. = FALSE)
  }
  y <- unlist(lapply(s$responses, function(r) as.numeric(d[[r]])))
  d <- pm_mv_stack(d, s$responses, s$response_factor)
  d$.y <- y
  d
}

## The 1.x summaries of the SEDs and LSDs (maximum, minimum, average) are NA over several responses: they would pool
## their units. The LSD keeps its table by response (attr "Within levels of atvar"), which has the SEDs too.
pm_mv_no_pool <- function(x) {
  x[] <- NA_real_
  attr(x, "For the Same Level of Factor") <- NULL
  x
}

## glance(): no SED or LSD over the units of several responses
pm_mv_glance <- function(g, s) {
  if (!is.null(s$response_factor)) g[c("sed.min", "sed.mean", "sed.max", "lsd.mean")] <- NA_real_
  g
}

## The user's 'vcov' for a carrier: a function gets the fit itself; robust covariances are not offered
pm_mv_vcov <- function(model, vcov) {
  if (is.function(vcov)) return(function(...) vcov(model$fit))
  if (is.character(vcov) || inherits(vcov, "formula")) {
    stop("Robust covariances are not available for a ", class(model$fit)[1], " fit; ",
         if (inherits(model$fit, "mlm")) "fit each response with lm(), or " else "use glm() for one response, or ",
         "give the matrix of all coefficients.", call. = FALSE)
  }
  vcov
}
