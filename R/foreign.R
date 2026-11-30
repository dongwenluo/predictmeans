## Model classes predictmeans has no adapter for (dev/review-classes-2.md, Step B).
##
## pm_means_model() (R/adapter.R) passes every model through pm_foreign(). The
## source of the linear basis is chosen here, once (pm_fb_source()):
##   "native"           a class predictmeans models itself (pm_native_classes), or one with the user's own
##                      adapter methods (?pm_coef): returned as it is;
##   "emmeans"          emmeans has a basis for the class (emm_basis()): its design rows for predictmeans' grid,
##                      coefficients, covariance, df of each row and link. A basis that is not linear in fixed
##                      coefficients (emmeans' response-scale "pseudo" bases) or comes from posterior draws stops;
##   "default"          coef() and vcov() agree: the default methods, as before;
##   "marginaleffects"  marginaleffects can set the coefficients and predict on the link scale: the basis is the
##                      Jacobian of those predictions, used only when they are exactly linear in the coefficients
##                      (checked on every grid); df as for any other class (df.residual(), else normal).
## A wrapped model keeps its class, with "pm_foreign" appended (so the adapter methods below are found first and
## every other method of the class still works) and the parts in attr(model, "pm_foreign").

## Classes with their own methods in predictmeans (any class that inherits one is native too)
pm_native_classes <- c("lm", "gls", "lme", "merMod", "glmmTMB", "gam", "semireg", "aovlist", "polr", "clm", "clmm",
                       "vglm", "multinom", "pm_catfit", "pm_lm_reml")
pm_adapter_generics <- c("pm_coef", "pm_vcov", "pm_basis", "pm_df", "pm_linkinv", "pm_contrasts", "pm_data")
## emmeans' arguments for classes whose default basis is not the linear predictor of the mean
pm_fb_emm_args <- list(betareg = list(mode = "link"))

pm_foreign <- function(model, source = pm_fb_source(model)) {
  if (inherits(model, "pm_foreign") || source %in% c("native", "default")) return(model)
  if (isS4(model)) stop("Class '", class(model)[1], "' is an S4 class: write pm_coef(), pm_vcov() and pm_basis() ",
                        "methods for it (see ?pm_coef).", call. = FALSE)
  fb <- if (source == "emmeans") pm_fb_emmeans(model) else pm_fb_marginaleffects(model)
  fb$source <- source
  fb$class <- class(model)[1]
  attr(model, "pm_foreign") <- fb
  class(model) <- c(class(model), "pm_foreign")
  model
}

pm_fb_source <- function(model) {
  if (inherits(model, "pm_foreign")) return(attr(model, "pm_foreign")$source)
  if (inherits(model, pm_native_classes) || pm_fb_user_adapter(model)) return("native")
  if (pm_fb_has_emmeans(model)) return("emmeans")
  if (pm_fb_default_ok(model)) return("default")
  if (requireNamespace("marginaleffects", quietly = TRUE) && requireNamespace("insight", quietly = TRUE)) {
    return("marginaleffects")
  }
  stop("Class '", class(model)[1], "' is not handled: install emmeans or marginaleffects (they may support it), ",
       "or write pm_coef(), pm_vcov() and pm_basis() methods for it (see ?pm_coef).", call. = FALSE)
}

pm_fb_has_method <- function(generic, model) {
  any(vapply(setdiff(class(model), c("default", "pm_foreign")),
             function(cl) !is.null(utils::getS3method(generic, cl, optional = TRUE)), logical(1)))
}
pm_fb_user_adapter <- function(model) any(vapply(pm_adapter_generics, pm_fb_has_method, logical(1), model = model))
## (found as emmeans finds them: a method in any loaded namespace, registered or not, e.g. emmeans' own for
## betareg and mmrm's for mmrm)
pm_fb_has_emmeans <- function(model) {
  requireNamespace("emmeans", quietly = TRUE) &&
    any(vapply(setdiff(class(model), c("default", "pm_foreign")),
               function(cl) !is.null(utils::getS3method("emm_basis", cl, optional = TRUE, envir = asNamespace("emmeans"))) ||
                 length(utils::getAnywhere(paste0("emm_basis.", cl))$objs) > 0, logical(1)))
}

## The default methods agree: named coefficients and a covariance of their size (Kmatrix() then checks that the
## coefficients are columns of the design, as before)
pm_fb_default_ok <- function(model) {
  isTRUE(tryCatch({
    b <- stats::coef(model)
    V <- as.matrix(stats::vcov(model))
    # (as pm_model_parm(): vcov() of lm keeps the aliased ones, as NA)
    is.numeric(b) && !is.null(names(b)) && (all(dim(V) == length(b)) || all(dim(V) == sum(!is.na(b))))
  }, error = function(e) FALSE))
}

## Level 2: emmeans' basis. emm_basis() gives the design rows for any grid, so predictmeans keeps its own grid,
## weights and empty-cell rules; the factor levels are those of the fit (predictmeans' xlev first).
pm_fb_emmeans <- function(model) {
  rd <- emmeans::recover_data(model)
  if (!is.data.frame(rd)) stop("emmeans could not recover the data of the model: ", paste(rd, collapse = " "),
                               call. = FALSE)
  trms <- attr(rd, "terms")
  misc <- attr(rd, "misc")
  cl <- intersect(class(model), names(pm_fb_emm_args))
  args <- if (length(cl)) pm_fb_emm_args[[cl[1]]] else list()
  mf <- stats::model.frame(trms, rd, na.action = stats::na.omit)
  is_lev <- vapply(mf, function(z) is.factor(z) || is.character(z), logical(1))
  xlev0 <- lapply(mf[is_lev], function(z) if (is.factor(z)) levels(z) else sort(unique(z)))
  emm <- function(grid, xlev = NULL) {
    xl <- c(xlev, xlev0[setdiff(names(xlev0), names(xlev))])
    pm_fb_quiet_contrasts(do.call(emmeans::emm_basis, c(list(model, trms, xl, grid, misc = misc, options = list()),
                                                         args)))
  }
  b <- emm(rd)
  p <- length(b$bhat)
  if (length(b$post.beta) && !all(is.na(b$post.beta))) {
    stop("Class '", class(model)[1], "' is a Bayesian fit: its means come from posterior draws; use emmeans for it.",
         call. = FALSE)
  }
  b1 <- emm(rd[1, , drop = FALSE])
  if (ncol(b$X) != p || ncol(b1$X) != p || !identical(b1$bhat, b$bhat)) {
    stop("For class '", class(model)[1], "', emmeans gives a basis that is not linear in the model's coefficients ",
         "(response-scale means by the delta method): predictmeans cannot use it. Use emmeans for this class, or ",
         "write pm_coef(), pm_vcov() and pm_basis() methods (see ?pm_coef).", call. = FALSE)
  }
  nm <- colnames(b$X)
  if (is.null(nm) || anyNA(nm) || anyDuplicated(nm)) nm <- if (!is.null(names(b$bhat))) names(b$bhat) else paste0("b", seq_len(p))
  bhat <- stats::setNames(as.numeric(b$bhat), nm)
  V <- as.matrix(b$V)
  if (!all(dim(V) == sum(!is.na(bhat)))) {
    stop("emmeans gives a covariance that does not match the coefficients of class '", class(model)[1], "'.",
         call. = FALSE)
  }
  dimnames(V) <- list(nm[!is.na(bhat)], nm[!is.na(bhat)])
  est <- !is.na(bhat)
  df_row <- function(k) if (all(k == 0)) Inf else as.numeric(b$dffun(k, b$dfargs))
  df <- function(L) {
    L <- rbind(L)
    if (ncol(L) == sum(est)) {                       # (columns of the estimable coefficients: emmeans' rows have all)
      full <- matrix(0, nrow(L), p)
      full[, est] <- L
      L <- full
    }
    vapply(seq_len(nrow(L)), function(i) df_row(L[i, ]), numeric(1))
  }
  d1 <- df_row(b$X[1, ])
  tran <- b$misc$tran
  linkinv <- if (is.list(tran) && is.function(tran$linkinv)) {
    tran$linkinv
  } else if (is.character(tran)) {
    tryCatch(stats::make.link(tran)$linkinv, error = function(e) NULL)
  }
  list(coef = bhat, vcov = V,
       basis = function(newdata, xlev = NULL) {
         X <- emm(newdata, xlev)$X
         if (ncol(X) != p) stop("emmeans' basis for these rows has ", ncol(X), " columns, not ", p, ".", call. = FALSE)
         colnames(X) <- nm
         X
       },
       df = df, df_label = if (is.finite(d1)) "emmeans" else "asymptotic (z)",
       linkinv = linkinv, tran = if (is.character(tran)) tran else if (!is.null(linkinv)) "link",
       inv_lbl = if (!is.null(linkinv) && is.character(b$misc$inv.lbl) && b$misc$inv.lbl != "response") b$misc$inv.lbl,
       mode = args$mode)
}

## Level 3: the exact Jacobian of marginaleffects' link-scale predictions. A linear predictor is checked on every
## grid: the second differences vanish and the predictions equal X b (no offset).
pm_fb_marginaleffects <- function(model) {
  b <- tryCatch(marginaleffects::get_coef(model), error = function(e) NULL)
  V <- tryCatch(as.matrix(marginaleffects::get_vcov(model)), error = function(e) NULL)
  if (!is.numeric(b) || is.null(names(b)) || anyNA(b) || !is.numeric(V) || !all(names(b) %in% rownames(V))) {
    stop("marginaleffects gives no coefficients and covariance that match for class '", class(model)[1],
         "': write pm_coef(), pm_vcov() and pm_basis() methods for it (see ?pm_coef).", call. = FALSE)
  }
  V <- V[names(b), names(b), drop = FALSE]
  pred <- function(bb, nd) {
    tryCatch(as.numeric(marginaleffects::get_predict(marginaleffects::set_coef(model, bb), newdata = nd,
                                                     type = "link")$estimate),
             error = function(e) stop("marginaleffects cannot predict class '", class(model)[1], "' on the link ",
                                      "scale (", conditionMessage(e), "): write pm_coef(), pm_vcov() and pm_basis() ",
                                      "methods for it (see ?pm_coef).", call. = FALSE))
  }
  basis <- function(newdata, xlev = NULL) {
    p0 <- pm_fb_quiet_contrasts(pred(b, newdata))
    h <- 1e-3 * pmax(1, abs(b))
    up <- dn <- matrix(0, length(p0), length(b))
    for (j in seq_along(b)) {
      e <- replace(numeric(length(b)), j, h[j])
      up[, j] <- pm_fb_quiet_contrasts(pred(b + e, newdata))
      dn[, j] <- pm_fb_quiet_contrasts(pred(b - e, newdata))
    }
    X <- sweep(up - dn, 2, 2 * h, "/")
    tol <- 1e-8 * max(1, abs(p0))
    if (any(abs(up + dn - 2 * p0) > tol) || any(abs(p0 - drop(X %*% b)) > tol)) {
      stop("For class '", class(model)[1], "', marginaleffects' link-scale predictions are not a linear function of ",
           "the coefficients (or hold an offset): predictmeans cannot use them. Write pm_coef(), pm_vcov() and ",
           "pm_basis() methods for this class (see ?pm_coef).", call. = FALSE)
    }
    dimnames(X) <- list(NULL, names(b))
    X
  }
  linkinv <- tryCatch(insight::link_inverse(model), error = function(e) NULL)
  list(coef = b, vcov = V, basis = basis, df = NULL, linkinv = if (is.function(linkinv)) linkinv)
}

## (model.frame() warns "contrasts dropped from factor" when a data column carries contrasts the formula does not use)
pm_fb_quiet_contrasts <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("contrasts dropped from factor", conditionMessage(w))) invokeRestart("muffleWarning")
  })
}

#' @exportS3Method pm_coef pm_foreign
pm_coef.pm_foreign <- function(model, ...) attr(model, "pm_foreign")$coef
#' @exportS3Method pm_vcov pm_foreign
pm_vcov.pm_foreign <- function(model, ...) attr(model, "pm_foreign")$vcov
#' @exportS3Method pm_basis pm_foreign
pm_basis.pm_foreign <- function(model, newdata, xlev = NULL, ...) attr(model, "pm_foreign")$basis(newdata, xlev)
#' @exportS3Method pm_df pm_foreign
pm_df.pm_foreign <- function(model, L, ...) {
  f <- attr(model, "pm_foreign")$df
  if (is.null(f)) NULL else structure(f(L), label = attr(model, "pm_foreign")$df_label)
}
#' @exportS3Method pm_linkinv pm_foreign
pm_linkinv.pm_foreign <- function(model, ...) attr(model, "pm_foreign")$linkinv

## The source of the basis, for settings$source: "model" (native or default methods), "emmeans", "marginaleffects"
pm_fb_label <- function(model) if (inherits(model, "pm_foreign")) attr(model, "pm_foreign")$source else "model"
