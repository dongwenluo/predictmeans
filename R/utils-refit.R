## Refit a model with changed arguments from inside the package.
##
## stats::update() evaluates the new call in the caller's frame, which here is
## package code: data fitted in a function (or under a name that also exists
## elsewhere on the search path, such as 'Oats') is then not found, or worse,
## a different data set with the same name is used. pm_refit() puts the data
## frame itself into the call and evaluates the call where the model was
## fitted. With check = TRUE it also verifies that the refit has the same
## coefficients as the original model.
pm_refit <- function(model, data = NULL, ..., check = FALSE) {
  # Replace arguments in the original call (formulas are never changed here).
  cl <- stats::getCall(model)
  args <- list(...)
  # a formula given as a variable (lmer(f, ...)): put the formula itself in
  # the call, as the variable may not exist where the call is evaluated
  fa <- intersect(c("formula", "fixed", "model"), names(cl))[1]
  if (!is.na(fa) && is.name(cl[[fa]]) && !fa %in% names(args)) {
    fo <- tryCatch(stats::formula(model), error = function(e) NULL)
    if (inherits(fo, "formula")) cl[[fa]] <- fo
  }
  # the same for a family given as a variable (glm(y ~ x, family = fam))
  if (is.name(cl$family) && !"family" %in% names(args)) {
    fam <- tryCatch(stats::family(model), error = function(e) NULL)
    if (inherits(fam, "family")) cl$family <- fam
  }
  for (nm in names(args)) cl[[nm]] <- args[[nm]]
  if (!is.null(data)) cl <- pm_call_data(cl, data)
  env <- pm_fit_env(model)
  fit <- eval(cl, env)
  if (check) {
    old <- names(pm_fixef(model))
    new <- names(pm_fixef(fit))
    if (!identical(old, new)) {
      stop("Refitting the model gave different coefficients from the fitted model; ",
           "please check that the data used in fitting are available.", call. = FALSE)
    }
  }
  fit
}

## The data for refits of a fit with a model frame (lm, glm, gam, lmer, glmer, glmmTMB; lme and gls: pm_get_data()): the
## rows the fit used, in its order, the one route of every refit (varcomp() tests, bootmodels(), CookD(), raw
## permutations). 'data': the user's data, else those of the fit; when these are gone or have changed, its model frame.
## Added as columns, so that they stay with their rows when rows are left out or permuted: the fit's weights and offset
## (.pm_w, .pm_off; always those of the fit, whatever the data hold now) and the formula's variables that are not in the
## data. The result is compared with the model frame: rows or values that are not those of the fit stop here.
pm_refit_data <- function(model, data = NULL) {
  fr <- suppressWarnings(stats::model.frame(model))
  if (!is.null(data)) return(pm_refit_columns(model, pm_used_rows(as.data.frame(data), model), fr))
  tryCatch({
    # (glm keeps its data)
    d <- if (inherits(model, "glm") && is.data.frame(model$data)) pm_used_rows(model$data, model) else
      pm_get_data(model)
    pm_refit_columns(model, as.data.frame(d), fr)
  }, error = function(e) {
    # (the model frame may lack a variable: the message is then that of the data)
    tryCatch(pm_refit_columns(model, as.data.frame(fr), fr),
             error = function(e2) stop(conditionMessage(e), call. = FALSE))
  })
}

## The columns added by pm_refit_data() to the rows 'data', and the comparison with the model frame 'fr'.
pm_refit_columns <- function(model, data, fr) {
  if (nrow(data) != nrow(fr)) {
    stop("The data have ", nrow(data), " rows for this fit, which used ", nrow(fr), ": give the data used in the fit ",
         "via 'data', or refit the model.", call. = FALSE)
  }
  cl <- stats::getCall(model)
  if (!is.null(cl$weights) && !is.null(fr[["(weights)"]])) data$.pm_w <- as.vector(fr[["(weights)"]])
  if (!is.null(cl$offset) && !is.null(fr[["(offset)"]])) data$.pm_off <- as.vector(fr[["(offset)"]])
  # glmmTMB's model frame holds the offset argument once more, as a term offset(O)
  again <- if (!is.null(cl$offset)) paste0("offset(", paste(deparse(cl$offset, 500L), collapse = ""), ")")
  own <- setdiff(names(fr), again)
  env <- pm_fit_env(model)
  vars <- unique(unlist(lapply(own[!grepl("^\\(", own)], function(nm) {
    if (nm %in% names(data)) return(NULL)
    tryCatch(all.vars(str2lang(nm)), error = function(e) NULL)
  })))
  # (a plain variable is in the model frame; one inside a function, log(z), is taken where the fit found it)
  for (v in setdiff(c(vars, own[!grepl("[^[:alnum:]._]", own)]), names(data))) {
    z <- if (!is.null(fr[[v]])) fr[[v]] else get0(v, envir = env)
    if (!is.null(z) && is.atomic(z) && NROW(z) == nrow(data)) data[[v]] <- z
  }
  pm_check_refit_data(data, fr[own], envir = env, outside = TRUE)
  data
}

## A fit's call with the rows of pm_refit_data() (or of an lme or gls fit) as data. They are the rows the fit used, so
## the call's subset is done (by position it would take other rows out).
pm_call_data <- function(cl, data) {
  cl$data <- data
  cl$subset <- NULL
  if (!is.null(data[[".pm_w"]])) cl$weights <- quote(.pm_w)
  if (!is.null(data[[".pm_off"]])) cl$offset <- quote(.pm_off)
  cl
}

## A model with fewer terms, fitted to the rows the full fit used. Refitted from the call it would take back the rows
## dropped for a missing value in a term it no longer has, and a likelihood ratio would then compare two data sets
## (2026-12-24: p 0.007, not 1, for a variance estimated at 0 whose factor had 4 missing values), or other values when
## the data have changed since the fit. 'refit(data)' fits it.
pm_refit_same_rows <- function(model, refit) {
  size <- function(m) length(stats::residuals(if (inherits(m, "pm_lm_reml")) m$fit else pm_unpad(m)))
  n <- size(model)
  fit <- refit(if (inherits(model, c("lme", "gls"))) as.data.frame(pm_get_data(model)) else pm_refit_data(model))
  if (size(fit) != n) {
    stop("The reduced model cannot be fitted to the ", n, " rows of the full fit (it has ", size(fit), "): leave the ",
         "rows with missing values out of the data and refit.", call. = FALSE)
  }
  pm_unpad(fit)                                        # (its call may say na.exclude)
}

## A fit made with na.action = na.exclude, as one made with na.omit (the same fit): its residuals, fitted values and
## weights are then those of the rows used, not padded with NA. For the front ends (pm_unsupported_stop()).
pm_unpad <- function(model) {
  om <- function(x) {
    a <- attr(x, "na.action")
    if (inherits(a, "exclude")) attr(x, "na.action") <- structure(a, class = "omit")
    x
  }
  if (inherits(model, "semireg")) {
    model$semer <- pm_unpad(model$semer)
  } else if (inherits(model, "merMod")) {
    if (inherits(attr(model@frame, "na.action"), "exclude")) model@frame <- om(model@frame)
  } else if (!isS4(model) && is.list(model)) {
    if (inherits(model$na.action, "exclude")) class(model$na.action) <- "omit"
    for (nm in intersect(c("model", "frame"), names(model))) {
      if (inherits(attr(model[[nm]], "na.action"), "exclude")) model[[nm]] <- om(model[[nm]])
    }
  }
  model
}

## Environment the model was fitted in. Most model classes record it in their
## terms (lm, glm, lme, merMod, glmmTMB). gls models don't, and mgcv's gam
## records the global environment whatever it was fitted in; so when the
## recorded environment does not hold the 'data' of the call, look up the
## call stack, innermost first and skipping this package's own functions, for
## the frame in which it exists.
pm_fit_env <- function(model) {
  env <- tryCatch(attr(model$terms, ".Environment"), error = function(e) NULL)
  if (!is.environment(env) && !inherits(model, "gls")) {
    env <- tryCatch(attr(terms(model), ".Environment"), error = function(e) NULL)
  }
  data_expr <- tryCatch(stats::getCall(model)$data, error = function(e) NULL)
  has_data <- function(e) is.data.frame(tryCatch(eval(data_expr, e), error = function(err) NULL))
  # a frame that holds the data itself (a name, not found by inheritance
  # from the global environment)
  has_own <- function(e) {
    if (is.name(data_expr)) exists(as.character(data_expr), envir = e, inherits = FALSE) && has_data(e) else has_data(e)
  }
  # gam records the global environment wherever it was fitted: a data set of
  # the same name there (another session object) is not evidence; look in the
  # calling frames first
  unreliable <- inherits(model, "gam") && identical(env, globalenv())
  if (!unreliable && is.environment(env) && (is.null(data_expr) || has_data(env))) return(env)
  if (!is.null(data_expr)) {
    own <- asNamespace("predictmeans")
    for (i in rev(seq_len(sys.nframe()))) {
      fn_env <- environment(sys.function(i))
      if (is.environment(fn_env) && identical(topenv(fn_env), own)) next
      f <- sys.frame(i)
      if (has_own(f)) return(f)
    }
    if (unreliable && has_data(globalenv())) return(globalenv())
  }
  if (is.environment(env)) env else globalenv()
}

## The data used to fit a model, the rows the fit used (subset and rows with
## missing values removed). 'data': the data the user gave (a front end's
## 'data' argument), used first; a gls or lme fit can also carry them as
## attr(model, "pm_data") (set by predictmeans() and covariatemeans(), so that
## every later reader, Kenward-Roger included, reads the same rows). Else the
## data an lme fit keeps (model$data), else the call's data where the model was fitted (nlme::getData() can find another
## data set of the same name, e.g. nlme's own Oats, when the model was fitted
## in a function), else nlme::getData(). The data of a gls or lme fit are
## checked against the fit (pm_check_nlme_data()): they have no model frame
## to compare with, and data changed after the fit gave other means without a
## word (outside review 2026-12-21, item 2).
pm_get_data <- function(model, data = NULL) {
  nlme_fit <- inherits(model, c("lme", "gls"))
  if (nlme_fit) {
    pd <- attr(model, "pm_data")
    # (rows found and checked once in this call: pm_attach_fit_rows())
    if (isTRUE(attr(pd, "pm_rows")) && (is.null(data) || identical(data, attr(pd, "pm_input")))) {
      return(structure(pd, pm_rows = NULL, pm_input = NULL))
    }
    if (is.null(data)) data <- pd
  }
  cl <- stats::getCall(model)
  d <- if (!is.null(data)) as.data.frame(data) else if (inherits(model, "lme") && is.data.frame(model$data)) {
    model$data                             # (lme keeps the data it was fitted to: keep.data = TRUE)
  } else if (inherits(model, "svyglm") && is.data.frame(model$data)) {
    model$data                             # (svyglm: the design's variables; its call has 'design', not 'data')
  } else if (is.null(cl$data)) NULL else tryCatch(eval(cl$data, pm_fit_env(model)), error = function(e) NULL)
  subset <- TRUE
  if (!is.data.frame(d)) {
    d <- tryCatch(nlme::getData(model), error = function(e) NULL)
    if (!is.data.frame(d)) {
      if (is.null(cl$data)) {
        stop("Can't find the data used to fit the model; please refit it with a 'data' argument.", call. = FALSE)
      }
      stop("Can't find the data used to fit the model; please supply them via 'data'.", call. = FALSE)
    }
    subset <- FALSE                        # (getData() applies the subset; gls keeps na.exclude rows)
  }
  d <- pm_used_rows(d, model, subset)
  if (nlme_fit) pm_check_nlme_data(d, model)
  d
}

## The rows of 'd' a fit used: its subset (when 'subset'), then without the
## rows its na.action dropped (na.omit and na.exclude), found by their row
## names when all are row names of 'd', else by position. Data that already
## have as many rows as the fit (the user's data without the rows left out by
## the subset or for missing values, row names renumbered or not) keep all
## their rows (a subset by position or row name that reorders the rows is
## applied).
pm_used_rows <- function(d, model, subset = TRUE) {
  cl <- stats::getCall(model)
  if (subset && !is.null(cl$subset)) {
    keep <- eval(cl$subset, d, pm_fit_env(model))
    reorders <- (is.numeric(keep) && all(keep > 0 & keep <= nrow(d), na.rm = TRUE)) ||
      (is.character(keep) && all(keep %in% rownames(d)))
    if (reorders || !identical(nrow(d), pm_fit_nrow(model))) d <- d[keep, , drop = FALSE]
  }
  na_act <- if (isS4(model)) pm_s4_na_action(model) else if (is.null(model$na.action))
    attr(model$frame, "na.action") else model$na.action                 # (glmmTMB: with its model frame)
  if (!is.null(na_act) && inherits(na_act, c("omit", "exclude")) && !identical(nrow(d), pm_fit_nrow(model))) {
    nm <- names(na_act)
    d <- if (!is.null(nm) && all(nm %in% rownames(d))) d[!rownames(d) %in% nm, , drop = FALSE] else
      d[-as.integer(na_act), , drop = FALSE]
  }
  d
}

## Number of rows a fit used (its fitted values or stored model frame); NULL when the fit does not say.
pm_fit_nrow <- function(model) {
  if (inherits(model, "lme")) return(NROW(model$fitted))
  if (inherits(model, "gls")) return(length(model$fitted))
  if (isS4(model)) return(if (methods::.hasSlot(model, "frame")) nrow(model@frame))
  fr <- if (is.data.frame(model$model)) model$model else model$frame
  if (is.data.frame(fr)) nrow(fr)
}

## predictmeans() and covariatemeans(): the user's data travel with the fit. MCMCglmm: as given (R/bayes-fits.R). gls and
## lme: the rows the fit used, found and checked once (pm_get_data()) and kept as attr(model, "pm_data"), which every
## later reader of the fit's data (Kenward-Roger included) takes without checking again. Data that do not match the
## fit stop here; data that cannot be found are left to the readers' own messages.
pm_attach_fit_rows <- function(model, data) {
  if (inherits(model, "MCMCglmm") && is.data.frame(data)) attr(model, "pm_data") <- data
  if (!inherits(model, c("lme", "gls"))) return(model)
  d <- tryCatch(pm_get_data(model, data), error = function(e) if (inherits(e, "pm_data_mismatch")) stop(e) else NULL)
  if (is.data.frame(d)) {
    attr(model, "pm_data") <- structure(d, pm_rows = TRUE, pm_input = data)
  } else if (is.data.frame(data)) attr(model, "pm_data") <- data
  model
}

## Stop unless 'd' (the rows a gls or lme fit used, in its order) are the
## data of the fit: the fixed part rebuilt from them (its terms with their
## saved bases, the fit's contrasts) times the coefficients equals the fit's
## fixed-effects fitted values, and the response equals those plus the
## fixed-effects residuals (both to 1e-8 relative). A part that cannot be
## rebuilt (a variable not in 'd') is not compared.
pm_check_nlme_data <- function(d, model) {
  lme <- inherits(model, "lme")
  f0 <- as.numeric(if (lme) model$fitted[, "fixed"] else model$fitted)
  r0 <- as.numeric(if (lme) model$residuals[, "fixed"] else model$residuals)
  b <- if (lme) nlme::fixef(model) else stats::coef(model)
  tt <- model$terms                         # (with the saved bases; not terms(): terms.gls() reads the data)
  if (is.null(tt)) return(invisible(TRUE))
  env <- pm_fit_env(model)
  why <- NULL
  if (nrow(d) != length(f0)) {
    why <- paste0(nrow(d), " rows found, ", length(f0), " in the fit")
  } else {
    X <- tryCatch({
      mf <- stats::model.frame(stats::delete.response(tt), d, na.action = stats::na.pass)
      stats::model.matrix(stats::delete.response(tt), mf, contrasts.arg = model$contrasts)
    }, error = function(e) NULL)
    y <- tryCatch(eval(attr(tt, "variables")[[attr(tt, "response") + 1]], d, env), error = function(e) NULL)
    tol <- function(v) 1e-8 * max(1, abs(v), na.rm = TRUE)
    if (!is.null(X)) {
      if (!all(names(b) %in% colnames(X))) {
        why <- "the fixed-effects columns rebuilt from them are not those of the fit"
      } else {
        xb <- as.numeric(X[, names(b), drop = FALSE] %*% b)
        if (anyNA(xb) || max(abs(xb - f0)) > tol(f0)) why <- "the fixed part rebuilt from them differs from the fit's"
      }
    }
    if (is.null(why) && is.numeric(y) && length(y) == length(f0) && (anyNA(y) || max(abs(y - f0 - r0)) > tol(y))) {
      why <- "their response differs from the fit's"
    }
  }
  if (!is.null(why)) {
    msg <- paste0("The data found for this ", class(model)[1], " fit are not those it was fitted to (", why,
                  "). Possible causes: the data changed after the fit, other rows or row order, a subset or rows ",
                  "with missing values handled otherwise, other contrasts, or a basis that depends on the data. Give ",
                  "the data used in the fit via 'data', or refit the model.")
    stop(structure(class = c("pm_data_mismatch", "error", "condition"), list(message = msg, call = NULL)))
  }
  invisible(TRUE)
}

## The rows an S4 fit dropped: its model frame's na.action, else its na.action slot (VGAM's model.frame() refits
## through vlm(), found only when VGAM is attached)
pm_s4_na_action <- function(model) {
  tryCatch(attr(stats::model.frame(model), "na.action"), error = function(e) {
    if (!methods::.hasSlot(model, "na.action")) return(NULL)
    na <- methods::slot(model, "na.action")
    if (is.list(na)) (if (length(na)) na[[1]]) else na
  })
}

## Fixed-effect estimates for any supported model class.
pm_fixef <- function(model) {
  if (inherits(model, "glmmTMB")) return(glmmTMB::fixef(model)$cond)
  if (inherits(model, "merMod")) return(lme4::fixef(model))
  if (inherits(model, "lme")) return(nlme::fixef(model))
  coef(model)
}

## The rows an lmer or glmer fit used: from the data of its call if they can
## be found, else the model frame stored in the fit (enough when the formula's
## variables are plain columns; transformed variables then need the data).
pm_mer_data <- function(model) {
  d <- tryCatch(pm_get_data(model), error = function(e) NULL)
  if (is.data.frame(d)) return(d)
  fr <- stats::model.frame(model)
  fr <- fr[, !grepl("^\\(", names(fr)), drop = FALSE]
  as.data.frame(lapply(fr, function(v) if (is.matrix(v)) as.vector(v) else v))
}

## lme4::refit() with a new response for the rows the fit used. lme4 1.1-35
## (and other versions before the fix) drops the fit's NA rows again from a
## response that has none ("replacement has 58 rows, data has 59"), unless
## the response carries an "na.action" attribute: so mark it as subset. All
## refits of lme4 fits with a new response go through here.
pm_mer_refit <- function(model, y, ...) {
  na <- attr(model@frame, "na.action")
  if (!is.null(na) && is.null(dim(y)) && is.null(attr(y, "na.action"))) attr(y, "na.action") <- na
  lme4::refit(model, newresp = y, ...)
}
