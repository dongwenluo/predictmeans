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
  fit <- pm_mer_unscale(eval(pm_refit_call(model, data, list(...)), pm_fit_env(model)))
  if (check) {
    old <- names(pm_fixef(model))
    new <- pm_refit_names(names(pm_fixef(fit)), data)
    if (!identical(old, new)) {
      stop("Refitting the model gave different coefficients from the fitted model; ",
           "please check that the data used in fitting are available.", call. = FALSE)
    }
    if (inherits(model, c("lme", "gls"))) pm_check_nlme_refit(model, data)
  }
  fit
}

## pm_refit() for many data sets with the columns of 'data' (resampled responses): the call is built once.
pm_refitter <- function(model, data, ...) {
  cl <- pm_refit_call(model, data, list(...))
  env <- pm_fit_env(model)
  function(data) {
    cl$data <- data
    pm_mer_unscale(eval(cl, env))
  }
}

## lme and gls: a correlation or variance structure taken from a variable (correlation = cs[[i]], in a loop) is
## evaluated again in a refit, and may be another one now: the refit to all rows must have the likelihood of the fit.
pm_check_nlme_refit <- function(model, data) {
  cl <- pm_fit_call(model)
  a <- c("random", "correlation", "weights")
  a <- a[vapply(a, function(k) pm_has_free_names(cl[[k]]), NA)]
  if (!length(a)) return(invisible(TRUE))
  fit <- pm_quiet(pm_refit(model, data = data))
  ll <- c(stats::logLik(model), stats::logLik(fit))
  if (!isTRUE(abs(diff(ll)) <= 1e-3)) {
    stop("The refit is another model than the fit: ", paste0("'", a, "'", collapse = " and "), " came from a variable ",
         "that has changed since. Write it out in the call of the fit, e.g. correlation = corAR1(form = ~ time | id).",
         call. = FALSE)
  }
  invisible(TRUE)
}

## The call of pm_refit(): the fit's call (pm_fit_call()) with the arguments 'args' (formulas are never changed here)
## and the 'data'.
pm_refit_call <- function(model, data = NULL, args = list()) {
  cl <- pm_fit_call(model)
  for (nm in names(args)) cl[[nm]] <- args[[nm]]
  # (a deviance function of the coefficients in the original units)
  if (isTRUE(args$devFunOnly) && !is.null(cl$control)) {
    cl$control <- pm_mer_plain_control(eval(cl$control, pm_fit_env(model)))
  }
  if (!is.null(data)) {
    # (lm, aov, glm: terms objects, which keep the names of the coefficients and tests)
    cl <- pm_call_data(cl, data, pm_fit_env(model),
                       as_terms = inherits(model, "lm") && !inherits(model, c("gam", "geeglm")))
  }
  cl
}

## The call of a fit for its refits, with what the fit stored in place of anything that would be evaluated again and
## could have changed (lm(fs[[i]], d) in a loop, a formula or family held in a variable, options(contrasts = )):
## the formulas, the family and the contrasts. Used by every refit that starts from the call.
pm_fit_call <- function(model) {
  cl <- stats::getCall(model)
  literal <- function(e) (is.call(e) && identical(e[[1]], quote(`~`))) || inherits(e, "formula")
  fa <- intersect(c("formula", "fixed", "model"), names(cl))[1]
  if (!is.na(fa) && !literal(cl[[fa]])) {
    fo <- tryCatch(if (inherits(model, c("lme", "gls"))) stats::formula(model$terms) else stats::formula(model),
                   error = function(e) NULL)
    if (inherits(fo, "formula") || (is.list(fo) && length(fo))) cl[[fa]] <- fo
  }
  if (length(all.vars(cl$family))) {                                   # (poisson, fam, fams[[i]]; not poisson())
    fam <- tryCatch(stats::family(model), error = function(e) NULL)
    if (inherits(fam, "family")) cl$family <- if (inherits(model, "gam")) as.call(list(pm_family_copy, fam)) else fam
  }
  if (inherits(model, "gam")) cl$etastart <- cl$mustart <- NULL        # (one per row; the fit does not need them)
  if (inherits(model, "lme") && pm_has_free_names(cl$random)) cl$random <- pm_lme_random(model)
  if (inherits(model, "glmmTMB")) {
    # ('~ .' in ziformula: the conditional formula, as glmmTMB put it in)
    for (nm in intersect(c("ziformula", "dispformula"), names(cl))) {
      fo <- model$modelInfo$allForm[[nm]]
      if (inherits(fo, "formula") && (!literal(cl[[nm]]) || "." %in% all.names(cl[[nm]]))) cl[[nm]] <- fo
    }
  }
  if (inherits(model, c("lm", "glmmTMB", "merMod")) && !inherits(model, c("gam", "svyglm")) &&
      !methods::is(model, "semerMod")) {
    ctr <- pm_fit_contrasts(model)
    cl$contrasts <- if (length(ctr) && !inherits(model, "geeglm")) ctr  # (geeglm() stops at them: with the factors)
    # (starting values, one per row: .pm_eta of pm_refit_data())
    cl$etastart <- cl$mustart <- NULL
  }
  cl
}

## An mgcv family for one more fit: nb(), tw(), scat(), ... keep their parameters in an environment, and a refit with
## the fit's own family wrote its theta into the user's fit (review of 2026-12-24).
pm_family_copy <- function(fam) {
  own <- function(f) {
    e <- if (is.function(f)) environment(f)
    is.environment(e) && !isNamespace(e) && !identical(e, globalenv()) && !identical(e, baseenv())
  }
  old <- new <- list()
  copy <- function(f) {
    if (!own(f)) return(f)
    k <- which(vapply(old, identical, NA, environment(f)))
    if (!length(k)) {
      old[[length(old) + 1]] <<- environment(f)
      new[[length(old)]] <<- list2env(as.list(environment(f), all.names = TRUE), parent = parent.env(environment(f)))
      k <- length(old)
      for (nm in ls(new[[k]], all.names = TRUE)) if (own(new[[k]][[nm]])) assign(nm, copy(new[[k]][[nm]]), new[[k]])
    }
    environment(f) <- new[[k]]
    f
  }
  fam[] <- lapply(fam, copy)
  # estimated again from the family's own start, as in the fit; nb() under its own name: the fit's, "Negative
  # Binomial(1.2)", is that of the older negbin() for mgcv, whose starting values can fail here
  if (inherits(fam, "extended.family") && grepl("^Negative Binomial\\(", fam$family)) fam$family <- "negative binomial"
  if (isTRUE(fam$n.theta > 0) && is.function(fam$putTheta) && length(fam$ini.theta)) fam$putTheta(fam$ini.theta)
  fam
}

## Does an argument of a call take a value from a variable (rs[[i]], ctr) outside its formulas?
pm_has_free_names <- function(e) {
  if (is.name(e)) return(nzchar(as.character(e)))
  if (!is.call(e) || identical(e[[1]], quote(`~`))) return(FALSE)
  if (is.call(e[[1]]) && !identical(e[[1]][[1]], quote(`::`))) return(TRUE)
  any(vapply(as.list(e)[-1], pm_has_free_names, NA))
}

## The random effects of an lme fit as its 'random' argument: classes and formulas, no values; the fit's own reStruct
## (as starting values) for a pdBlocked structure.
pm_lme_random <- function(model) {
  re <- model$modelStruct$reStruct
  if (any(vapply(re, inherits, NA, "pdBlocked"))) return(re)
  out <- lapply(re, function(p) do.call(getExportedValue("nlme", class(p)[1]), list(form = stats::formula(p))))
  rev(out)                                                             # (stored from the inner to the outer group)
}

## The contrasts a fit used, by the variables of its model frame, without those a refit would use anyway (the default
## of options("contrasts"), unless the factor carries its own, or may get one from pm_hidden_contrasts()).
pm_fit_contrasts <- function(model) {
  ctr <- if (inherits(model, "merMod")) attr(lme4::getME(model, "X"), "contrasts") else
    if (inherits(model, "glmmTMB")) {
      x <- tryCatch(attr(glmmTMB::getME(model, "X"), "contrasts"), error = function(e) NULL)
      z <- model$modelInfo$contrasts                                   # (also of the other formulas)
      c(x, z[setdiff(names(z), names(x))])
    } else model$contrasts
  if (!length(ctr)) return(NULL)
  fr <- tryCatch(suppressWarnings(stats::model.frame(model)), error = function(e) NULL)
  hidden <- pm_bar_parts(model)
  own <- vapply(names(ctr), function(v) {
    if (v %in% hidden) return(TRUE)
    default <- getOption("contrasts")[if (is.ordered(fr[[v]])) 2 else 1]
    !is.null(attr(fr[[v]], "contrasts")) || !identical(unname(ctr[[v]]), unname(default))
  }, logical(1))
  as.list(ctr[own])
}

## The variables (as the columns of the model frame) left of the bars of a merMod or glmmTMB fit.
pm_bar_parts <- function(model) {
  mer <- inherits(model, "merMod")
  if (!(mer || inherits(model, "glmmTMB"))) return(character(0))
  inside <- function(e) {
    if (!is.call(e)) return(character(0))
    if (identical(e[[1]], quote(`|`)) || identical(e[[1]], quote(`||`))) return(pm_expr_parts(e[[2]]))
    unlist(lapply(as.list(e)[-1], inside))
  }
  unlist(lapply(if (mer) list(stats::formula(model)) else model$modelInfo$allForm[pm_tmb_formulas], inside))
}
pm_tmb_formulas <- c("formula", "ziformula", "dispformula")

## Contrasts that a fit does not store: those of factors in the random terms of a merMod or glmmTMB fit (its
## 'contrasts' are those of the fixed part, and the argument sets only these: a factor in both has its random slopes
## coded by options("contrasts")), or in the zero-inflation or dispersion formula. They are found by trying: the
## design of the refit's call (nothing is fitted) under each usual coding, compared with that of the fit. 'data': from
## pm_refit_data(); returned with the contrasts on those factors, unchanged when it already gives the design of the fit.
pm_hidden_contrasts <- function(model, data) {
  mer <- inherits(model, "merMod")
  if (!(mer || inherits(model, "glmmTMB")) || methods::is(model, "semerMod")) return(data)
  used <- pm_bar_parts(model)
  if (!mer) used <- c(used, unlist(lapply(model$modelInfo$allForm[pm_tmb_formulas[-1]], pm_expr_parts)))
  cols <- pm_refit_columns(data)
  x <- if (mer) lme4::getME(model, "X") else tryCatch(glmmTMB::getME(model, "X"), error = function(e) NULL)
  fixed <- attr(x, "contrasts")
  v <- intersect(names(cols), used)
  v <- v[vapply(cols[v], function(k) pm_is_factor(data[[k]]) && is.null(attr(data[[k]], "contrasts")), NA)]
  if (!length(v)) return(data)
  design <- function(d) {
    cl <- pm_refit_call(model, d)
    cl$start <- NULL
    if (mer) {
      cl[[1]] <- if (inherits(model, "glmerMod")) quote(lme4::glFormula) else quote(lme4::lFormula)
      cl$control <- NULL
      p <- pm_quiet(eval(cl, pm_fit_env(model)))
      return(list(Matrix::t(p$reTrms$Zt)))
    }
    cl$doFit <- FALSE
    p <- pm_quiet(eval(cl, pm_fit_env(model)))
    p$data.tmb[c("Z", "Zzi", "Zdisp", "Xzi", "Xdisp")]
  }
  own <- if (mer) list(lme4::getME(model, "Z")) else model$obj$env$data[c("Z", "Zzi", "Zdisp", "Xzi", "Xdisp")]
  same <- function(d) {
    z <- tryCatch(design(d), error = function(e) NULL)
    if (is.null(z)) return(NA)
    all(mapply(pm_same_matrix, own, z))
  }
  first <- same(data)
  if (!isFALSE(first)) return(data)
  for (ctr in c("fixed", "contr.treatment", "contr.sum", "contr.helmert", "contr.SAS")) {
    d <- data
    for (u in v) {
      k <- cols[[u]]
      if (!is.factor(d[[k]])) d[[k]] <- factor(d[[k]])
      attr(d[[k]], "contrasts") <- if (ctr == "fixed") fixed[[u]] else if (is.ordered(d[[k]])) "contr.poly" else ctr
    }
    if (isTRUE(same(d))) return(d)
  }
  stop("The contrasts of ", paste(v, collapse = ", "), " in the random (or zero-inflation or dispersion) terms of ",
       "this fit are not known any more: options(contrasts = ) has changed since. Set it as it was, or refit ",
       "the model.",
       call. = FALSE)
}

## The variables and calls of an expression, each as model.frame() names it.
pm_expr_parts <- function(e) {
  if (is.name(e)) return(as.character(e))
  if (!is.call(e)) return(character(0))
  c(pm_term_text(e), unlist(lapply(as.list(e)[-1], pm_expr_parts)))
}

## Two design matrices, dense or sparse, are equal (a missing one: not compared).
pm_same_matrix <- function(x, y) {
  if (is.null(x) || is.null(y)) return(TRUE)
  if (!identical(dim(x), dim(y))) return(FALSE)
  if (!length(x) || !nrow(x) || !ncol(x)) return(TRUE)
  pm_same_cols(y, x)
}

## The columns of x equal those of 'ref', each to 1e-8 of its own size (a covariate in small units is a small column).
pm_same_cols <- function(x, ref) {
  s <- Matrix::colSums(abs(ref))
  isTRUE(all(Matrix::colSums(abs(x - ref)) <= 1e-8*s + 1e-13*max(s)))
}

## Stop unless a refit has the design of the fit: the same fixed-effects columns (of every part of a glmmTMB fit), or,
## with 'coefs', the same coefficients to a tenth of their standard error when it is a refit to all the rows. The guard
## of the refits: one that is another model gave wrong numbers without a word (Rule 1 reviews of 2026-12-24).
pm_check_refit <- function(model, fit, data = NULL, coefs = FALSE) {
  fit <- pm_mer_unscale(fit)
  other <- function() if (inherits(model, "geeglm") && !is.null(stats::getCall(model)$waves)) pm_gee_waves_stop() else
    stop("a refit to the rows of the fit is not the same model as the fit: please report this, with the call of the ",
         "model", call. = FALSE)
  if (coefs) {
    parm <- function(m) suppressWarnings(pm_model_parm(m, df = 0))
    old <- parm(model)
    b <- parm(fit)$coef
    names(b) <- pm_refit_names(names(b), data)
    old_names <- pm_refit_names(names(old$coef), data)
    if (!setequal(names(b), old_names)) other()
    off <- abs(b[old_names] - old$coef)
    # (an exact fit has standard errors of 0: rounding is no difference)
    if (any(off > pmax(0.1*sqrt(diag(as.matrix(old$vcov))), 1e-6*(1 + abs(old$coef))), na.rm = TRUE)) other()
    return(invisible(fit))
  }
  design <- function(m) {
    if (inherits(m, "glmmTMB")) {
      lapply(c("X", "Xzi", "Xdisp"), function(k) tryCatch(glmmTMB::getME(m, k), error = function(e) NULL))
    } else if (inherits(m, "merMod")) list(lme4::getME(m, "X")) else
      if (!anyNA(stats::coef(m))) list(stats::model.matrix(m))
  }
  a <- design(model)
  b <- design(fit)
  # (a glmmTMB fit's working lmer fit, an lmer fit's lm(): the first part)
  if (!is.null(b) && !all(mapply(pm_same_matrix, a[seq_along(b)], b))) other()
  invisible(fit)
}

## The data of the refits of a fit, after a refit to all of them gave the fit again (pm_check_refit()). A refit that
## fails here is left to the caller's own message.
pm_refit_data_checked <- function(model, data = NULL) {
  d <- pm_refit_data(model, data)
  fit <- tryCatch(pm_quiet(pm_refit(model, data = d)), error = function(e) NULL)
  if (!is.null(fit)) pm_check_refit(model, fit, d, coefs = TRUE)
  d
}

## The data of every refit (CookD(), bootmodels(), raw and Freedman-Lane permutations, varcomp() tests, permlmer(),
## ML and REML refits) of a fit with a model frame (lm, glm, gam, lmer, glmer, glmmTMB): the columns of that frame,
## i.e. the values the fit used, in its rows and order, with the terms as they were computed: log(x), poly(x, 2) or
## cut(x, 3) with the basis of the fit. Nothing is read again from the data, which may have changed since, and a basis
## made again from the rows left in a refit would be another model (until 2026-12-24 the refits read the data again).
## pm_call_data() makes a call's formulas use these columns. The fit's weights and offset are columns too (.pm_w,
## .pm_off), so that they stay with their rows. 'data': data the user gave; they must be those of the fit.
## (lme and gls keep no model frame: pm_get_data(), which has its own check.)
pm_refit_data <- function(model, data = NULL) {
  if (inherits(model, "svyglm")) {
    # (its refit took the design again, with all the rows: CookD() was 0 for every group)
    stop("svyglm fits can't be refitted to other rows or responses here: the survey design would have to change too. ",
         "Use the survey package's own tools (regTermTest(), replicate weights).", call. = FALSE)
  }
  if (inherits(model, "mlm")) stop("This function handles models with one response.", call. = FALSE)
  if (inherits(model, "geeglm") && !is.null(stats::getCall(model)$zcor)) {
    stop("geeglm fits with a 'zcor' of the user can't be refitted to other rows here: 'zcor' would have to change too.",
         call. = FALSE)
  }
  fr <- tryCatch(suppressWarnings(stats::model.frame(model)), error = function(e) {
    stop("Can't find the data used to fit the model (", conditionMessage(e), "): refit the model with its data at ",
         "hand.", call. = FALSE)
  })
  if (inherits(model, "lm") && !is.data.frame(model$model)) pm_check_refit_frame(fr, model)
  if (!is.null(data)) {
    d <- pm_used_rows(as.data.frame(data), model)
    if (nrow(d) != nrow(fr)) {
      stop("The data have ", nrow(d), " rows for this fit, which used ", nrow(fr), ": give the data used in the fit ",
           "via 'data', or refit the model.", call. = FALSE)
    }
    pm_check_refit_data(d, fr)
  }
  # other arguments with a value per row (id of geeglm(), AR.start of bam()): columns .pm_a_id
  extra <- grep("^\\(.+\\)$", setdiff(names(fr), c("(weights)", "(offset)")), value = TRUE)
  extra <- extra[gsub("[()]", "", extra) %in% names(stats::getCall(model))]
  out <- fr[!names(fr) %in% c("(weights)", "(offset)", extra) & !duplicated(names(fr))]
  attr(out, "terms") <- NULL
  for (nm in names(out)) {
    v <- out[[nm]]                       # (a basis as plain columns: poly() and ns() matrices carry their own methods)
    if (is.matrix(v) && is.numeric(v) && is.object(v) && !inherits(v, c("Surv", "AsIs"))) {
      out[[nm]] <- matrix(as.vector(v), nrow(v), dimnames = list(NULL, colnames(v)))
    }
  }
  # contrasts that are not the default and not an argument of the fitting function: with the factor
  ctr <- if (inherits(model, c("gam", "geeglm"))) pm_fit_contrasts(model)
  by <- if (inherits(model, "gam")) unlist(lapply(model$smooth, `[[`, "by"))
  for (v in names(ctr)) {
    # (a logical too, but not that of s(x, by = v): a factor there would be another smooth for each level)
    if (is.character(out[[v]]) || (is.logical(out[[v]]) && !v %in% by)) out[[v]] <- factor(out[[v]])
    if (is.factor(out[[v]]) && is.null(attr(out[[v]], "contrasts"))) attr(out[[v]], "contrasts") <- ctr[[v]]
  }
  # columns of terms get plain names (mgcv takes no others); .pm_frame says which column is which term, as its levels
  # (they stay when rows are left out or repeated, where an attribute of the data frame would be lost). A variable
  # named `C/N` is no term: the formula says which it is.
  labels <- names(out)
  plain <- Filter(is.name, as.list(attr(attr(fr, "terms"), "variables"))[-1])
  term <- which(!labels %in% vapply(plain, as.character, "") &
                  vapply(labels, function(s) is.call(tryCatch(str2lang(s), error = function(e) NULL)), logical(1)))
  names(out)[term] <- sprintf(".pm_v%d_", term)
  out$.pm_w <- if (!is.null(fr[["(weights)"]])) as.vector(fr[["(weights)"]])
  out$.pm_off <- if (!is.null(fr[["(offset)"]])) as.vector(fr[["(offset)"]])
  if (inherits(model, "glm") && !inherits(model, "gam") &&
      any(c("etastart", "mustart") %in% names(stats::getCall(model)))) {
    out$.pm_eta <- as.vector(model$linear.predictors)
  }
  for (k in extra) out[[paste0(".pm_a_", gsub("[()]", "", k))]] <- fr[[k]]
  if (inherits(model, "geeglm") && length(model$id) == nrow(out)) out$.pm_a_id <- model$id
  if (inherits(model, "geeglm")) out$.pm_a_waves <- pm_gee_waves(model, nrow(out))
  out$.pm_frame <- factor(rep(labels[1], nrow(out)), levels = labels)
  pm_hidden_contrasts(model, out)
}

## The column of each variable of a model frame in pm_refit_data(): names are the variables (log(x)), values the
## columns (.pm_v2_; the variable itself when it is plain). NULL for other data.
pm_refit_columns <- function(data) {
  v <- levels(data[[".pm_frame"]])
  if (length(v)) stats::setNames(names(data)[seq_along(v)], v)
}

## A variable of a formula as model.frame() names it.
pm_term_text <- function(e) paste(deparse(e, 500L, backtick = !is.name(e)), collapse = " ")

## A model frame made again from the data (lm or glm with model = FALSE) must be that of the fit: the same fitted
## values, response, weights and offset.
pm_check_refit_frame <- function(fr, model) {
  glm <- inherits(model, "glm")
  b <- stats::coef(model)
  eta <- tryCatch({
    X <- stats::model.matrix(stats::terms(model), fr, contrasts.arg = pm_contrasts_in(model$contrasts, fr))
    ok <- if (is.matrix(b)) !is.na(b[, 1]) else !is.na(b)
    e <- X[, ok, drop = FALSE] %*% (if (is.matrix(b)) b[ok, , drop = FALSE] else b[ok])
    e + if (is.null(model$offset)) 0 else model$offset
  }, error = function(e) NULL)
  fit <- if (glm) model$linear.predictors else model$fitted.values
  same <- function(a, b, size = 1) length(a) == length(b) && isTRUE(max(abs(a - b)) <= 1e-8*max(size, abs(b)))
  # the response and the weights of the fit; a binomial response as a proportion with its total
  y <- as.vector(model$fitted.values) + as.vector(model$residuals)*(if (glm) model$family$mu.eta(fit) else 1)
  w <- if (glm) model$prior.weights else model$weights
  y1 <- stats::model.response(fr)
  w1 <- fr[["(weights)"]]
  if (is.null(w1)) w1 <- rep(1, nrow(fr))
  if (glm && is.factor(y1)) y1 <- as.numeric(y1 != levels(y1)[1])
  if (glm && is.matrix(y1)) {
    N <- rowSums(y1)
    y1 <- ifelse(N > 0, y1[, 1]/N, 0)
    w1 <- w1*N
    y[N == 0] <- 0
  }
  o1 <- stats::model.offset(fr)
  # (to 1e-8 of the response's size, whatever its units; the linear predictor of a glm: of 1)
  sy <- max(abs(y))
  sl <- if (glm) 1 else sy
  if (is.null(eta) || !same(as.vector(eta), as.vector(fit), sl) || !same(as.vector(y1), y, sy) ||
      !same(as.vector(w1), if (is.null(w)) rep(1, nrow(fr)) else as.vector(w), 0) ||
      !same(if (is.null(o1)) 0 else as.vector(o1), if (is.null(o1) && is.null(model$offset)) 0 else model$offset, sl)) {
    stop("The data of the fit have changed since it was made. Refit the model.", call. = FALSE)
  }
}

## A fit's call with the rows of a refit as data: those of pm_refit_data(), or of an lme, gls or clmm fit. They are the
## rows the fit used, so the call's subset is done (by position it would take other rows out). With pm_refit_data() the
## formulas in the call name its columns (pm_frame_formula()).
pm_call_data <- function(cl, data, env = globalenv(), as_terms = FALSE) {
  cl$data <- data
  cl$subset <- NULL
  if (is.null(pm_refit_columns(data))) return(cl)
  if (!is.null(data[[".pm_w"]])) cl$weights <- quote(.pm_w)
  if (!is.null(data[[".pm_off"]])) cl$offset <- quote(.pm_off)
  if (!is.null(data[[".pm_eta"]])) cl$etastart <- quote(.pm_eta)
  for (k in grep("^\\.pm_a_", names(data), value = TRUE)) cl[[sub("^\\.pm_a_", "", k)]] <- as.name(k)
  # arguments that name the variables of the formula: with the names of the columns
  cols <- pm_refit_columns(data)
  if (!as_terms) for (nm in intersect(c("contrasts", "knots", "paraPen"), names(cl))) {
    cl[[nm]] <- pm_column_keys(eval(cl[[nm]], env), cols)
  }
  if (!is.null(cl$priors)) {                                           # (glmmTMB: a data frame, 'coef')
    v <- eval(cl$priors, env)
    if (!is.null(v$coef)) for (s in names(cols)[cols != names(cols)]) v$coef <- gsub(s, cols[[s]], v$coef, fixed = TRUE)
    cl$priors <- v
  }
  for (nm in intersect(c("formula", "ziformula", "dispformula"), names(cl))) {
    f <- eval(cl[[nm]], env)
    cl[[nm]] <- if (inherits(f, "formula")) pm_frame_formula(f, data, as_terms) else
      lapply(f, pm_frame_formula, data = data)                         # (gam with several linear predictors)
  }
  cl
}

## A list named by variables (contrasts, knots) with the names of their columns in pm_refit_data().
pm_column_keys <- function(v, cols) {
  hit <- names(v) %in% names(cols)
  names(v)[hit] <- cols[names(v)[hit]]
  v
}

## A formula that takes its variables from the columns of pm_refit_data(): each variable that is a term there (log(x),
## poly(x, 2), offset(log(n))) becomes that column's name, and '.' the plain variables. 'as_terms': the formula's terms
## with the columns as 'predvars' instead, so that names and labels stay as they are (lm, glm; lme4, glmmTMB and
## mgcv take their formulas apart and need the names in them: pm_refit_names()).
pm_frame_formula <- function(f, data, as_terms = FALSE) {
  cols <- pm_refit_columns(data)
  if (is.null(cols)) return(f)
  # 'change' gives the replacement of a name or call, NULL to look inside a call
  walk <- function(e, change) {
    hit <- change(e)
    if (!is.null(hit) || !is.call(e)) return(if (is.null(hit)) e else hit)
    for (i in seq_along(e)[-1]) if (is.call(e[[i]]) || (is.name(e[[i]]) && nzchar(as.character(e[[i]])))) {
      e[[i]] <- walk(e[[i]], change)
    }
    e
  }
  k <- length(f)
  if ("." %in% all.names(f[[k]])) {
    plain <- setdiff(names(cols)[names(cols) == cols], if (k == 3L) all.vars(f[[2]]))
    dots <- if (length(plain)) call("(", Reduce(function(a, b) call("+", a, b), lapply(plain, as.name))) else 1
    f[[k]] <- walk(f[[k]], function(e) if (identical(e, quote(.))) dots)
  }
  column <- function(e) {
    v <- if (is.call(e)) cols[pm_term_text(e)] else NA
    if (!is.na(v) && v != names(v)) as.name(v)
  }
  if (as_terms) {
    tt <- stats::terms(f)
    vars <- lapply(as.list(attr(tt, "variables"))[-1], function(e) if (is.null(column(e))) e else column(e))
    attr(tt, "predvars") <- as.call(c(quote(list), vars))
    return(tt)
  }
  for (i in seq_len(k)[-1]) f[[i]] <- walk(f[[i]], function(e) {
    v <- column(e)
    if (!is.null(v) && identical(e[[1]], quote(offset))) call("offset", v) else v
  })
  f
}

## Names of a refit to pm_refit_data() (coefficients), as in the fit: the column .pm_v2_ is the term log(x).
pm_refit_names <- function(nm, data, cols = pm_refit_columns(data)) {
  for (v in names(cols)[cols != names(cols)]) nm <- gsub(cols[[v]], v, nm, fixed = TRUE)
  nm
}

## An lmer fit refitted by ML or REML to its own rows, with the call and model frame of the fit. (The names of its
## coefficients are those of the refit, pm_refit_names(): set them where they are used.)
pm_lmer_reml <- function(model, REML) {
  if (methods::is(model, "semerMod")) return(pm_refit(model, REML = REML))
  data <- pm_refit_data(model)
  fit <- pm_check_refit(model, pm_refit(model, data = data, REML = REML))
  fit@cnms <- lapply(fit@cnms, pm_refit_names, data = data)
  fit@frame <- model@frame
  fit@call <- model@call
  fit@call$REML <- REML
  fit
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

## An lme4 fit made on rescaled fixed-effect columns (lmerControl(autoscale = TRUE) of lme4 2.1, or check.scaleX with
## "rescale") in the original units: the same fit, X, coefficients and their covariance of the data's own columns. lme4
## converts some of its results itself, but not all: fixef() and vcov() of a fit with one covariate, or after a column
## was dropped, are those of the scaled column, and X always is (0.24 for an SE of 0.72, and 0.3 for 12 df, before
## 2026-12-24). Centred columns without an intercept are another model: a stop. The fit as it was is kept for refits.
pm_mer_unscale <- function(model) {
  scaled <- model
  # (semireg() builds its own X, always in the original units: pm_mer_plain_control())
  if (!inherits(model, "merMod") || methods::is(model, "semerMod")) return(model)
  X <- lme4::getME(model, "X")
  j <- setdiff(seq_len(ncol(X)), match("(Intercept)", colnames(X)))[1]
  # (dropping columns loses lme4's attribute: a column with SD 1 tells)
  if (is.null(attr(X, "scaled:scale")) &&
      (is.null(attr(X, "col.dropped")) || is.na(j) || !isTRUE(abs(stats::sd(X[, j]) - 1) < 1e-10))) return(model)
  X0 <- tryCatch(stats::model.matrix(stats::formula(model, fixed.only = TRUE), model@frame, attr(X, "contrasts")),
                 error = function(e) NULL)
  if (is.null(X0) || !all(colnames(X) %in% colnames(X0))) {
    pm_adapter_stop("This model was fitted on rescaled columns (autoscale or check.scaleX in its control), and the ",
                    "original columns are not found from its model frame. Refit it without rescaling.")
  }
  Xr <- X
  Xr[] <- X0[, colnames(X), drop = FALSE]
  if (isTRUE(all.equal(Xr, X, tolerance = 1e-12, check.attributes = FALSE))) return(model)
  attr(Xr, "scaled:center") <- attr(Xr, "scaled:scale") <- NULL
  # X = (Xr - center) / size, by column; from the columns, not by regression: year and year^2 are nearly collinear
  int <- match("(Intercept)", colnames(X))
  col <- setdiff(seq_len(ncol(X)), int)
  size <- replace(rep(1, ncol(X)), col, apply(Xr[, col, drop = FALSE], 2, stats::sd) /
                    apply(X[, col, drop = FALSE], 2, stats::sd))
  center <- replace(colMeans(Xr) - size * colMeans(X), int[!is.na(int)], 0)
  center[abs(center) < 1e-10 * apply(abs(Xr), 2, max)] <- 0
  off <- max(abs(sweep(sweep(Xr, 2, center), 2, size, "/") - X))
  if (!isTRUE(off <= 1e-6 * max(abs(X))) || (is.na(int) && any(center != 0))) {
    pm_adapter_stop("This model was fitted on centred columns without an intercept (lmerControl(autoscale = TRUE)), ",
                    "which is not the model of its formula. Refit it without autoscale.")
  }
  J <- diag(size, nrow = length(size))                                 # d (scaled coefficients) / d (coefficients)
  if (!is.na(int)) J[int, col] <- center[col]
  b <- model@beta / size
  if (!is.na(int)) b[int] <- b[int] - sum(b[col] * center[col])
  old <- model@pp
  pp <- tryCatch({
    pp <- lme4::merPredD$new(X = pm_own_X(Xr), Zt = old$Zt, Lambdat = old$Lambdat, Lind = old$Lind,
                             theta = model@theta + 0, n = nrow(Xr))
    pp$updateXwts(old$Xwts + 0)
    pp$updateDecomp()
    pp
  }, error = function(e) NULL)
  if (is.null(pp)) {
    pm_adapter_stop("The covariates of this fit (autoscale or check.scaleX in its control) are collinear to rounding ",
                    "in their own units. Centre them in the data, e.g. year - 2000, and refit.")
  }
  pp$setDelb(b)
  pp$setDelu(model@u + 0)
  cmp <- model@devcomp$cmp
  shift <- pp$ldRX2() - cmp[["ldRX2"]]
  cmp[["ldRX2"]] <- pp$ldRX2()
  if (lme4::isREML(model)) cmp[["REML"]] <- cmp[["REML"]] + shift
  model@devcomp$cmp <- cmp
  model@beta <- b
  model@pp <- pp
  # (glmer: vcov() takes the Hessian of the optimiser, in theta and the coefficients)
  H <- model@optinfo$derivs$Hessian
  nth <- length(model@theta)
  if (is.matrix(H) && nrow(H) == nth + length(b)) {
    J <- as.matrix(Matrix::bdiag(diag(nth), J))
    model@optinfo$derivs$Hessian <- crossprod(J, H %*% J)
    model@optinfo$derivs$gradient <- drop(crossprod(J, model@optinfo$derivs$gradient))
  }
  attr(model, "pm_scaled") <- scaled                                   # (for pm_mer_refit())
  model
}

## The control of a fit without lme4's rescaling of the fixed-effect columns.
pm_mer_plain_control <- function(control) {
  if (isTRUE(control$checkControl$autoscale)) control$checkControl["autoscale"] <- list(NULL)
  if (any(grepl("rescale", control$checkControl$check.scaleX))) control$checkControl$check.scaleX <- "ignore"
  control
}

## A fit made with na.action = na.exclude, as one made with na.omit (the same fit): its residuals, fitted values and
## weights are then those of the rows used, not padded with NA. An lme4 fit on rescaled columns: in the original units.
## For the front ends (pm_unsupported_stop()).
pm_unpad <- function(model, unscale = TRUE) {
  om <- function(x) {
    a <- attr(x, "na.action")
    if (inherits(a, "exclude")) attr(x, "na.action") <- structure(a, class = "omit")
    x
  }
  if (inherits(model, "semireg")) {
    model$semer <- pm_unpad(model$semer, unscale = FALSE)
  } else if (inherits(model, "merMod")) {
    if (inherits(attr(model@frame, "na.action"), "exclude")) model@frame <- om(model@frame)
    if (unscale) model <- pm_mer_unscale(model)
  } else if (!isS4(model) && is.list(model)) {
    model <- pm_tmb_name_smooths(model)                      # (glmmTMB's own s(): R/foreign.R)
    if (inherits(model, "glmmTMB")) model <- pm_tmb_rescale(model)         # (raw years, large units: R/glmm-vcov.R)
    if (inherits(model, "clmm")) model <- pm_clmm_link(model)              # (the link it fitted: R/ordinal-engines.R)
    if (pm_tmb_is_ordinal(model)) class(model) <- union(class(model), "pm_tmb_ord")
    if (inherits(model, "glmmPQL")) model <- pm_pql_working(model)         # (the working lme fit: R/adapter-pql.R)
    if (inherits(model, "mmrm")) pm_mm_check(model)                        # (offsets: R/mmrm-parts.R)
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
  if (unreliable && !is.null(data_expr)) {                # (a list of formulas keeps the environment it was made in)
    f <- if (is.list(model$formula)) model$formula[[1]] else model$formula
    fe <- if (inherits(f, "formula")) environment(f)
    if (is.environment(fe) && !identical(fe, globalenv()) && has_own(fe)) return(fe)
  }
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
  if (inherits(model, "pm_mvfit")) return(pm_mv_recover(list(model = model, data = data))$data)   # (by response)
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
  if (nlme_fit) {
    pm_check_nlme_data(d, model)
    d <- pm_nlme_codings(d, model)
    # (a refit is the same model in any coding: one not found again is no reason to stop)
    if (inherits(model, "lme")) d <- tryCatch(pm_nlme_re_data(model, d), error = function(e) d)
  }
  d
}

## The data of an lme or gls fit with the contrasts of the fit (it stores them as matrices) on the factors whose
## contrasts are others now: options(contrasts = ) changed since the fit, and its design could not be made again.
pm_nlme_codings <- function(d, model) {
  for (v in intersect(names(model$contrasts), names(d))) {
    C <- model$contrasts[[v]]
    x <- d[[v]]
    if (!is.matrix(C) || is.null(rownames(C)) || !(is.factor(x) || is.character(x))) next
    if (!is.factor(x)) x <- factor(x)
    now <- stats::contrasts(x)
    lv <- rownames(now)
    if (!all(rownames(C) %in% lv)) next
    if (identical(dimnames(now)[[1]], dimnames(C)[[1]]) && identical(colnames(now), colnames(C)) &&
        isTRUE(all.equal(unname(now), unname(C), check.attributes = FALSE))) next
    if (length(lv) > nrow(C)) x <- factor(x, levels = rownames(C))     # (levels without data are not in the fit)
    attr(x, "contrasts") <- C[levels(x), , drop = FALSE]
    d[[v]] <- x
  }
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
  rows <- seq_len(nrow(d))                             # (row numbers: a tibble gives the rows of a subset new names)
  rn <- rownames(d)
  if (subset && !is.null(cl$subset)) {
    keep <- eval(cl$subset, d, pm_fit_env(model))
    reorders <- (is.numeric(keep) && all(keep > 0 & keep <= nrow(d), na.rm = TRUE)) ||
      (is.character(keep) && all(keep %in% rn))
    if (reorders || !identical(nrow(d), pm_fit_nrow(model))) {
      rows <- if (is.character(keep)) match(keep, rn) else rows[keep]
      rn <- make.unique(paste(rn[rows]))               # (as model.frame() names them)
    }
  }
  na_act <- if (isS4(model)) pm_s4_na_action(model) else if (is.null(model$na.action))
    attr(model$frame, "na.action") else model$na.action                 # (glmmTMB: with its model frame)
  if (!is.null(na_act) && inherits(na_act, c("omit", "exclude")) && !identical(length(rows), pm_fit_nrow(model))) {
    nm <- names(na_act)
    rows <- if (!is.null(nm) && all(nm %in% rn)) rows[!rn %in% nm] else rows[-as.integer(na_act)]
  }
  if (identical(rows, seq_len(nrow(d)))) d else d[rows, , drop = FALSE]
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
  if (inherits(model, "glmmPQL")) model <- pm_pql_working(model)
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
      stats::model.matrix(stats::delete.response(tt), mf, contrasts.arg = pm_contrasts_in(model$contrasts, mf))
    }, error = function(e) NULL)
    y <- if (inherits(model, "pm_pql")) d$zz else                        # (its working response: R/adapter-pql.R)
      tryCatch(eval(attr(tt, "variables")[[attr(tt, "response") + 1]], d, env), error = function(e) NULL)
    tol <- 1e-8 * max(abs(f0), abs(f0 + r0), na.rm = TRUE)              # (of the response's size, whatever its units)
    if (!is.null(X)) {
      if (!all(names(b) %in% colnames(X))) {
        why <- "the fixed-effects columns rebuilt from them are not those of the fit"
      } else {
        xb <- as.numeric(X[, names(b), drop = FALSE] %*% b)
        if (anyNA(xb) || max(abs(xb - f0)) > tol) why <- "the fixed part rebuilt from them differs from the fit's"
      }
    }
    if (is.null(why) && is.numeric(y) && length(y) == length(f0) && (anyNA(y) || max(abs(y - f0 - r0)) > tol)) {
      why <- "their response differs from the fit's"
    }
  }
  if (!is.null(why)) {
    # (nlme stores the contrasts of factors only)
    lgl <- names(Filter(is.logical, d[intersect(all.vars(stats::delete.response(tt)), names(d))]))
    if (length(lgl)) {
      why <- paste0(why, "; options(contrasts = ) may have changed since the fit, which does not keep them for the ",
                    "logical ", paste0("'", lgl, "'", collapse = ", "), ": set them as they were, or make it a factor ",
                    "and refit")
    }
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

## lme4::refit() with a new response for the rows the fit used. lme4 1.1-35
## (and other versions before the fix) drops the fit's NA rows again from a
## response that has none ("replacement has 58 rows, data has 59"), unless
## the response carries an "na.action" attribute: so mark it as subset. All
## refits of lme4 fits with a new response go through here.
##
## The search is that of the fit, so that the observed statistic and those of the resamples come from the same search:
## it starts at relative standard deviations of 1, and a GLMM goes through both stages of glmer(): theta with nAGQ = 0
## by bobyqa, then theta and beta from there. lme4::refit() starts at the fit's variances and runs only the second stage:
## - lmer: a variance estimated at 1e-9 instead of 0 (rounding of the machine decides) makes a first step of 1e-9, and
##   the search ends there, up to 5 units of log-likelihood short (CI on R-devel, 2026-12-24: a permutation p-value of
##   0.475 instead of 0.500);
## - glmer: the second stage (Nelder-Mead) from the fit's values stops up to 2.5 units short with random slopes, and
##   from 1 up to 17 (Rule 1 review of f8109f2), so it needs the first.
## semireg() fits: with the further searches of the fit (pm_sr_search_again()). An lmer refit leaves out the
## derivatives at the optimum (a quarter of its time), which only lme4's convergence check reads ('check = TRUE':
## permlmer() counts its warnings); vcov() of a glmer fit uses them.
pm_mer_refit <- function(model, y, check = FALSE) {
  scaled <- attr(model, "pm_scaled")                     # (the user's rescaling helps the search: pm_mer_unscale())
  if (!is.null(scaled)) return(pm_mer_unscale(pm_mer_refit(scaled, y, check)))
  na <- attr(model@frame, "na.action")
  if (!is.null(na) && is.null(dim(y)) && is.null(attr(y, "na.action"))) attr(y, "na.action") <- na
  if (lme4::isLMM(model) && !check) model@optinfo$derivs <- NULL
  from <- function(m, theta, ...) {
    m@pp <- model@pp$copy()                                            # (not in the user's fit)
    m@pp$setTheta(theta)
    lme4::refit(m, newresp = y, ...)
  }
  start <- pm_mer_start(model)
  if (lme4::isGLMM(model) && model@devcomp$dims[["nAGQ"]] > 0) {
    m <- model
    m@devcomp$dims[["nAGQ"]] <- 0L
    ctl <- lme4::glmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
    first <- tryCatch(from(m, start, control = ctl), error = function(e) {
      th <- pm_mer_inside(model)                                       # (from the fit's values, for cs() and ar1())
      if (is.null(th)) stop(e)
      from(m, th, control = ctl)
    })
    m <- model
    m@beta <- first@beta
    return(tryCatch(from(m, lme4::getME(first, "theta")), error = function(e) {
      th <- pm_mer_inside(first)
      if (is.null(th)) stop(e)
      from(m, th)
    }))
  }
  fit <- from(model, start)
  if (methods::is(model, "semerMod") && lme4::isLMM(model)) {
    # (from an optimum: nlminb() stays there, also next to a bound; refit() takes an optimiser by name only)
    keep <- function(par) {
      here <- lme4::lmerControl(calc.derivs = FALSE, optimizer = "nlminbwrap", optCtrl = list(iter.max = 150))
      suppressWarnings(now(from(model, par, control = here)))
    }
    now <- function(m) list(par = lme4::getME(m, "theta") + 0, dev = -2 * as.numeric(stats::logLik(m)), fit = m)
    terms <- pm_sr_terms(lme4::getME(fit, "Zt"), lme4::getME(fit, "Gp"), fit@cnms)
    search <- function() pm_lmm_search_devfun(function(X) pm_lmm_devfun(fit, X), lme4::getME(fit, "X"),
                                              lme4::isREML(fit))
    fit <- pm_sr_search_again(now(fit), lme4::getME(fit, "lower"), terms, function(start) now(from(model, start)),
                              keep, search())$fit
  }
  fit
}

## The theta of a fit with structured random effects (cs(), ar1(); lme4 2.0), its SDs and correlations moved 0.001
## inside their bounds: lme4::refit() reads its start from theta, which has no correlation when an SD is 0 and may be
## past a bound of the correlation by rounding, and stops then. NULL for other fits.
pm_mer_inside <- function(model) {
  up <- if (methods::.hasSlot(model, "upper")) model@upper
  if (!any(is.finite(up))) return(NULL)                                # (no correlation parameter)
  fun <- function(f) getExportedValue("lme4", f)                       # (not exported by lme4 before 2.0)
  covs <- fun("getReCovs")(model)
  term <- rep(seq_along(covs), vapply(covs, function(v) as.integer(fun("getParLength")(v)), 1L))
  i <- seq_along(term)
  par <- pmin(pmax(model@optinfo$val[i], lme4::getME(model, "lower")[i] + 1e-3), up[i] - 1e-3)
  unlist(lapply(seq_along(covs), function(k) fun("getTheta")(fun("setPar")(covs[[k]], par[term == k], 0L))))
}

## lme4's start: the relative covariance factor is the identity.
pm_mer_start <- function(model) {
  L <- model@pp$Lambdat                                                # (Lind: the parameter of each of its entries)
  on_diagonal <- L@i + 1L == rep(seq_len(ncol(L)), diff(L@p))
  theta <- numeric(length(model@theta))
  theta[model@pp$Lind[on_diagonal]] <- 1
  theta
}
