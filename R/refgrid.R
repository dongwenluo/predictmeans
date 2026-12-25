## Reference-grid engine used by Kmatrix() and semipred().
##
## A reference grid is a data frame of predictor values ("grid") plus a sparse
## weight matrix W. Row t of W averages the grid rows that belong to target
## level combination t (equal weights over the other factors' cells, and
## optional frequency weights over observed covariate values). Any basis that
## can be evaluated row by row on new data -- model.matrix(), an mgcv
## lpmatrix, or the smooth Z matrices of semireg() -- is averaged the same way
## with pm_refgrid_average(), so fixed and smooth parts always line up.

## TRUE for NULL, zero-length input, or the legacy "NULL"/"" strings.
pm_is_null <- function(x) {
  is.null(x) || length(x) == 0 ||
    (is.character(x) && all(x %in% c("NULL", "")))
}

## Variables wrapped in factor(), as.factor(), ordered() or as.ordered()
## anywhere in an expression, e.g. y ~ factor(dose) + x gives "dose".
pm_coerced_vars <- function(expr) {
  out <- character(0)
  walk <- function(e) {
    if (is.call(e)) {
      fn <- e[[1]]
      if (is.name(fn) &&
          as.character(fn) %in% c("factor", "as.factor", "ordered", "as.ordered")) {
        out <<- c(out, all.vars(e))
      } else {
        args <- as.list(e)[-1]                      # (x[, 1]: an empty argument, skipped)
        for (i in seq_along(args)) if (!identical(args[[i]], quote(expr = ))) walk(args[[i]])
      }
    }
  }
  walk(expr)
  unique(out)
}

## Map each component of a term label such as "factor(dose):A" to the
## variable it refers to ("dose", "A").
pm_term_vars <- function(labels) {
  vapply(labels, function(lb) {
    e <- tryCatch(str2lang(lb), error = function(err) NULL)
    if (is.call(e)) {
      v <- all.vars(e)
      if (length(v) == 1) return(v)
    }
    if (is.name(e)) return(as.character(e))            # ("`Trt level`")
    lb
  }, character(1), USE.NAMES = FALSE)
}

## Backtick-quote names so they can be pasted into a formula.
pm_bq <- function(x) paste0("`", gsub("`", "\\\\`", x), "`")

## Class-specific facts needed to build a reference grid.
pm_model_info <- function(model, data = NULL, exclude = NULL) {
  extra_vars <- character(0)
  data_first <- FALSE
  if (inherits(model, "semireg")) {
    # Covariates that are only in the smooths are not in the fixed formula.
    if (is.null(data)) data <- model$data
    data_first <- TRUE
    extra_vars <- setdiff(model$sm_vars, model$fomul_vars)
    model <- model$semer
  }

  # The model's facts come through the adapter generics (R/adapter.R):
  # coefficients, contrasts and the call. Only mgcv models build their basis
  # differently (the linear predictor matrix).
  builder <- if (pm_smooth_fit(model)) "gam" else "mm"          # (gam and scam: R/adapter-scam.R)
  if (builder == "gam") pm_need("mgcv", "'gam' models")
  if ((inherits(model, "mer") || inherits(model, "merMod")) && !lme4::isLMM(model) && !lme4::isGLMM(model)) {
    stop("Can't handle a nonlinear mixed model")
  }
  if (inherits(model, c("coxph", "survreg")) && !inherits(model, "coxme")) pm_surv_terms_check(model)
  # (an adapter's own stop, class "pm_adapter_error", says what is wrong: passed on as it is)
  coef_vals <- tryCatch(pm_coef(model), error = function(e) if (inherits(e, "pm_adapter_error")) stop(e) else NULL)
  if (!is.numeric(coef_vals) || is.null(names(coef_vals))) {
    stop("Can't handle a model of class ", sQuote(class(model)[1]),
         ": it needs named fixed-effect estimates from coef() or a pm_coef() method (see ?pm_coef).",
         call. = FALSE)
  }
  coef_names <- pm_coef_names(model, coef_vals)
  contrasts <- if (builder == "gam") NULL else pm_contrasts(model)
  thecall <- tryCatch(stats::getCall(model), error = function(e) NULL)

  # A fit is rank deficient if coefficients are aliased (NA), design
  # columns were dropped before fitting (lme4, glmmTMB), or (mgcv) its rank
  # is below the number of coefficients: mgcv zeroes an aliased parametric
  # coefficient in some fits (poisson) and splits it between the aliased
  # columns in others (gaussian), so the rank, not a zero, says it
  # (pm_gam_rank_deficient(), R/adapter.R; Rule 1 review 2026-12-21).
  coef_na <- any(is.na(coef_vals))
  rank_deficient <- function(full_cols) {
    if (builder == "gam") return(pm_gam_rank_deficient(model))
    coef_na || length(setdiff(full_cols, coef_names)) > 0
  }

  # (survival fits: the fixed part without strata/frailty terms, R/adapter-survival.R; other classes keep terms(),
  # whose 'predvars' rebuild poly()/scale() from the fit, not from the recovered data)
  own <- c("coxme", "mmes", "mmer", "dwreml")
  Terms_full <- if (pm_is_surv(model) || inherits(model, own)) pm_fixed_terms(model) else
    terms(model)
  envir <- attr(Terms_full, ".Environment")
  if (is.null(envir)) envir <- environment(formula(model))
  vars_expr <- attr(Terms_full, "variables")

  yname <- NULL
  if (attr(Terms_full, "response") > 0) {
    yname <- as.character(vars_expr)[[attr(Terms_full, "response") + 1]]
  }

  offset_vars <- character(0)
  if (!is.null(attr(Terms_full, "offset"))) {
    offset_vars <- unique(unlist(lapply(attr(Terms_full, "offset"),
                                        function(i) all.vars(vars_expr[[i + 1]]))))
  }

  Terms <- delete.response(Terms_full)
  # an offset of variables that are not columns of the data, offset(log(d$x)) or offset = O: the means leave the offset
  # out, so its variables are not needed
  if (length(offset_vars) && builder != "gam") {
    known <- unique(c(names(data), names(pm_model_frame(model)),
                      names(tryCatch(eval(thecall$data, pm_fit_env(model)), error = function(e) NULL))))
    if (length(known) && !all(offset_vars %in% known)) Terms <- pm_terms_no_offset(Terms)
  }
  rhs_vars <- all.vars(formula(Terms))
  resp_vars <- setdiff(all.vars(formula(Terms_full)), rhs_vars)

  # mgcv: smooth terms that are excluded from predictions (random effects by
  # default), and variables that only appear in those terms.
  gam_exclude <- character(0)
  excluded_only <- character(0)
  if (builder == "gam") {
    sm <- model$smooth
    sm_labels <- vapply(sm, function(s) s$label, character(1))
    if (is.null(exclude)) {
      is_random <- vapply(sm, function(s) {
        inherits(s, "random.effect") || inherits(s, "fs.interaction")
      }, logical(1))
      gam_exclude <- sm_labels[is_random]
    } else {
      bad <- setdiff(exclude, sm_labels)
      if (length(bad)) {
        stop("Unknown smooth term(s) in 'exclude': ", paste(bad, collapse = ", "),
             ". Available: ", paste(sm_labels, collapse = ", "))
      }
      gam_exclude <- exclude
    }
    sm_vars <- function(s) setdiff(c(s$term, s$by), "NA")
    kept_vars <- unique(c(all.vars(delete.response(model$pterms)),
                          unlist(lapply(sm[!sm_labels %in% gam_exclude], sm_vars))))
    excl_vars <- unique(unlist(lapply(sm[sm_labels %in% gam_exclude], sm_vars)))
    excluded_only <- setdiff(excl_vars, kept_vars)
  }

  list(model = model, builder = builder, semireg = data_first, thecall = thecall, contrasts = contrasts,
       coef_names = coef_names, rank_deficient = rank_deficient,
       Terms = Terms, envir = envir, yname = yname,
       offset_vars = offset_vars, rhs_vars = rhs_vars, resp_vars = resp_vars,
       extra_vars = extra_vars, data = data, data_first = data_first,
       gam_exclude = gam_exclude, excluded_only = excluded_only)
}

## Terms without their offsets, with the saved bases ('predvars') of the variables that stay.
## Everything else stays as it is, also the order of the variables, which the names of the coefficients follow (B2:Ab).
pm_terms_no_offset <- function(tt) pm_terms_drop(tt, attr(tt, "offset"))

## A terms object without the variables 'rows' (their numbers in it), the terms that hold them and all offsets.
## drop.terms() keeps the saved bases (predvars) by position but writes the variables in another order.
pm_terms_drop <- function(tt, rows) {
  rows <- union(rows, attr(tt, "offset"))
  if (!length(rows)) return(tt)
  at <- attributes(tt)
  text <- vapply(as.list(at$variables)[-1], pm_term_text, "")
  if (is.matrix(at$factors)) {
    keep <- colSums(at$factors[rows, , drop = FALSE]) == 0
    # (a variable only in terms that are left out goes with them)
    used <- rowSums(at$factors[, keep, drop = FALSE]) > 0
    rows <- union(rows, setdiff(which(!used & rowSums(at$factors) > 0), at$response))
    at$factors <- if (any(keep)) at$factors[-rows, keep, drop = FALSE] else integer(0)
    at$term.labels <- at$term.labels[keep]
    at$order <- at$order[keep]
  }
  for (nm in intersect(c("variables", "predvars"), names(at))) at[[nm]] <- at[[nm]][-(rows + 1)]
  if (length(at$dataClasses)) at$dataClasses <- at$dataClasses[!names(at$dataClasses) %in% text[rows]]
  at$offset <- at$specials <- NULL
  # the formula as it was written, without the parts left out; made from the terms when that cannot be (A*strata(s))
  strip <- function(e) {
    if (is.call(e) && (identical(e[[1]], quote(`+`)) || identical(e[[1]], quote(`(`)))) {
      parts <- Filter(Negate(is.null), lapply(as.list(e)[-1], strip))
      if (length(parts) < 2 && length(e) == 3) return(if (length(parts)) parts[[1]])
      return(if (length(parts)) as.call(c(e[[1]], parts)))
    }
    if (!any(pm_expr_parts(e) %in% text[rows])) e
  }
  out <- unclass(tt)
  attributes(out) <- NULL
  k <- length(out)
  body <- strip(out[[k]])
  if (is.null(body) || !setequal(all.vars(body), unlist(lapply(at$term.labels, function(s) all.vars(str2lang(s)))))) {
    body <- stats::reformulate(if (length(at$term.labels)) at$term.labels else "1", intercept = at$intercept == 1)[[2]]
  }
  out[[k]] <- body
  attributes(out) <- at
  out
}

## The model frame of a fit, or NULL when the class has none (an error, no rows: coxme; not a data frame: gee, whose
## model.frame() returns its settings list)
pm_model_frame <- function(model) {
  # (dwreml's model.frame() has the missing plots too: they would count in 'n' and in the weights)
  if (inherits(model, "dwreml")) return(pm_dw_base(model)$frame)
  f <- tryCatch(suppressWarnings(if (inherits(model, "vglm")) pm_vglm_frame(model) else stats::model.frame(model)),
                error = function(e) NULL)
  # (an lme fit has no model frame: model.frame() gives its data, with the rows it dropped)
  if (inherits(model, "lme") && is.data.frame(f)) f <- tryCatch(pm_get_data(model), error = function(e) NULL)
  if (is.data.frame(f) && nrow(f) > 0) f
}

## Recover the raw (untransformed) predictor data for the rows used in the fit.
pm_recover_data <- function(info) {
  model <- info$model
  if (inherits(model, "pm_mvfit")) return(pm_mv_recover(info))          # (stacked by response: R/multi-response.R)
  needed <- unique(c(info$rhs_vars, info$extra_vars))
  wanted <- unique(c(needed, info$resp_vars))
  safe <- function(expr) tryCatch(expr, error = function(e) NULL)
  frame <- pm_model_frame(model)
  is_nlme <- inherits(model, "lme") || inherits(model, "gls")
  is_mer <- inherits(model, "mer") || inherits(model, "merMod")

  # Possible sources of the raw data, tried in order (evaluated lazily); the user's data first for every class
  # (outside review 2026-12-21, item 2: an lmer fit with the right 'data' stopped, a gls one ignored them). gls and
  # lme: pm_get_data() takes the user's data, else finds them, keeps the fit's rows and checks them against the fit.
  cands <- list()
  if (is_nlme) {
    cands$getData <- function() pm_get_data(model, info$data)
  } else {
    if (!is.null(info$data)) cands$data <- function() info$data
    if (pm_data_has_method(model)) cands$pm_data <- function() pm_data(model)
    if (is_mer) cands$getData <- function() nlme::getData(model)
    # svyglm: the design's variables (its call has 'design', not 'data')
    if (inherits(model, "svyglm") && is.data.frame(model$data)) cands$survey <- function() model$data
  }
  if (is.null(info$data)) {
    if (!is.null(info$thecall$data)) {
      cands$call <- function() eval(info$thecall$data, info$envir)
    }
    cands$frame <- function() frame
    cands$env <- function() {
      get_all_vars(as.formula(paste("~", paste(pm_bq(needed), collapse = "+")), env = info$envir))
    }
  }

  # Names that are not data columns but in the formula's environment are constants, not variables: a scalar
  # ('pi' in I(pi * x)), or a vector that is not one value per row, such as the knots in ns(x, knots = KN): each
  # term with it still has a row for each row of the data 'd'.
  terms_of <- as.list(attr(if (is.null(frame)) NULL else attr(frame, "terms"), "variables"))[-1]
  is_const <- function(v, d) {
    val <- safe(get(v, envir = info$envir))
    if (is.null(val) || is.function(val)) return(FALSE)
    if (length(val) == 1) return(TRUE)
    with_v <- Filter(function(e) v %in% all.vars(e), terms_of)
    is.atomic(val) && length(val) != nrow(d) && length(with_v) > 0 && all(vapply(with_v, function(e) {
      identical(NROW(suppressWarnings(safe(eval(e, d, info$envir)))), nrow(d))
    }, NA))
  }

  # (mgcv's own predict() takes every name in the formula, also pi, for a variable, and stops)
  gam_vector <- paste("mgcv cannot predict from such a gam; write the values in the formula, e.g.",
                      "ns(x, knots = c(2, 5)), and refit.")

  dat <- NULL
  seen <- character(0)
  constants <- character(0)
  for (src in names(cands)) {
    # (data that do not match a gls or lme fit stop here: pm_check_nlme_data())
    d <- tryCatch(cands[[src]](), error = function(e) if (inherits(e, "pm_data_mismatch")) stop(e) else NULL)
    if (!(is.data.frame(d) || is.list(d))) next
    if (!is.data.frame(d)) d <- as.data.frame(d, check.names = FALSE)
    seen <- union(seen, names(d))
    miss <- setdiff(needed, names(d))
    if (length(miss) && all(vapply(miss, is_const, logical(1), d = d))) constants <- miss
    if (all(setdiff(needed, constants) %in% names(d))) {
      dat <- d
      from_getData <- src == "getData"
      dat_src <- src
      break
    }
  }
  if (is.null(dat)) {
    missing_v <- setdiff(needed, seen)
    if (length(missing_v) && all(missing_v %in% info$offset_vars)) {
      stop("The offset of this fit uses ", paste(sQuote(missing_v), collapse = ", "), ", not a column of the data: ",
           "write it with the data's own variables, e.g. offset(log(x)), and refit.", call. = FALSE)
    }
    # (a gam keeps no environment of its formula: one fitted inside a function has lost the vector)
    in_calls <- setdiff(missing_v, vapply(Filter(is.name, terms_of), as.character, ""))
    stop("Can't find the variable(s) ", paste(sQuote(missing_v), collapse = ", "),
         " used in the model. Please supply the data set used in model fitting via 'data'.",
         if (inherits(model, "gam") && length(in_calls)) {
           paste0(" If ", paste(in_calls, collapse = ", "), " is no variable but a vector such as knots: ", gam_vector)
         })
  }
  if (length(constants) && inherits(model, "gam")) {
    stop(paste(constants, collapse = ", "), " in the formula is not in the data: ", gam_vector, call. = FALSE)
  }
  needed <- setdiff(needed, constants)
  wanted <- setdiff(wanted, constants)

  # Keep only the rows that were used in the fit (gls, lme: pm_get_data() did; data found elsewhere are
  # brought to the fit's rows and checked the same way).
  if (is_nlme) {
    if (!from_getData) {
      dat <- pm_used_rows(dat, model)
      pm_check_nlme_data(dat, model)
    }
  } else if (inherits(model, "dwreml")) {
    if (dat_src != "pm_data") dat <- pm_dw_used_rows(dat, model)
  } else if (!is.null(frame) && nrow(frame) <= nrow(dat) && all(rownames(frame) %in% rownames(dat))) {
    dat <- dat[rownames(frame), , drop = FALSE]
  } else if (!is.null(frame) && identical(nrow(used <- safe(pm_used_rows(dat, model))), nrow(frame))) {
    dat <- used                                                        # (a subset that repeats rows)
  } else if (!is.null(info$thecall$subset)) {
    keep <- safe(eval(info$thecall$subset, dat, info$envir))
    if (is.logical(keep) && length(keep) == nrow(dat)) {
      dat <- dat[keep & !is.na(keep), , drop = FALSE]
    }
  }

  dat <- dat[, intersect(wanted, names(dat)), drop = FALSE]
  dat <- dat[complete.cases(dat), , drop = FALSE]
  # data read again from the call or the formula's environment must be those of the fit (2026-12-10, outside
  # review F03: a data frame changed after the fit gave other means without a word)
  # (the user's data too, outside review 2026-12-21, item 2: other values or a reordered copy gave other means)
  if (dat_src %in% c("data", "call", "env", "getData") && !is_nlme) {
    pm_check_refit_data(dat, frame, info$envir, constants)
  }
  list(data = droplevels(dat), needed = needed, constants = constants)
}

## Stop when data re-read for a fit differ from its model frame. Each column of the frame is computed again from the
## data: a raw variable as it is, a term such as log(x), factor(blk), poly(x, 2) or ns(x, 4) from its saved
## 'predvars' (the same knots and coefficients), and compared with the frame (factors as labels, numbers to 1e-10).
## 'constants', names in the formula that are no variables (the breaks B of cut(x, B)), have their values of now: when
## one was changed after the fit, the term differs too. The weights and offset columns are left alone, and those with
## variables that are neither.
pm_check_refit_data <- function(dat, frame, envir = globalenv(), constants = character(0)) {
  if (is.null(frame)) return(invisible(TRUE))
  tt <- attr(frame, "terms")
  lookup <- list()
  if (!is.null(tt) && !is.null(attr(tt, "predvars"))) {
    v_ <- as.list(attr(tt, "variables"))[-1]
    p_ <- as.list(attr(tt, "predvars"))[-1]
    if (length(v_) == length(p_)) lookup <- stats::setNames(p_, vapply(v_, function(e) paste(deparse(e, 500L), collapse = ""), ""))
  }
  expr_of <- function(nm) {
    if (!is.null(lookup[[nm]])) return(lookup[[nm]])
    if (nm %in% names(dat)) return(as.name(nm))                        # (also a name such as `my x`)
    tryCatch(str2lang(nm), error = function(e) NULL)
  }
  same <- function(a, b, term) {                                       # (a: the data now, b: the fit)
    if (is.numeric(b) && (is.factor(a) || is.character(a))) return(FALSE)  # (a covariate made a factor)
    if (is.factor(a) || is.factor(b) || is.character(a) || is.character(b)) {
      if (!identical(as.character(a), as.character(b))) return(FALSE)
      # (a variable with its levels in another order: with sum-to-zero contrasts the coefficients would go to other
      # levels; a term, factor(dose) or reorder(blk, y), keeps the order of the fit: pm_grid_basis())
      return(is.numeric(a) || term || identical(levels(factor(a)), levels(factor(b))))
    }
    if (inherits(a, c("Date", "POSIXct", "difftime"))) a <- as.numeric(a)
    if (!is.numeric(a) && !is.logical(a)) return(TRUE)
    if (!identical(NROW(a), NROW(b)) || !identical(NCOL(a), NCOL(b))) return(FALSE)
    isTRUE(all.equal(as.numeric(a), as.numeric(b), check.attributes = FALSE, tolerance = 1e-10))
  }
  bad <- character(0)
  for (nm in names(frame)[!names(frame) %in% c("(weights)", "(offset)")]) {
    e <- expr_of(nm)
    if (is.null(e) || !length(all.vars(e))) next
    if (!all(all.vars(e) %in% c(names(dat), constants))) next
    if (nrow(dat) != nrow(frame)) { bad <- c(bad, nm); next }
    val <- tryCatch(suppressWarnings(eval(e, dat, envir)), error = function(err) NULL)
    if (is.null(val) || is.function(val)) next
    if (!same(val, frame[[nm]], is.call(e))) bad <- c(bad, nm)
  }
  if (length(bad)) {
    changed <- intersect(constants, unlist(lapply(bad, function(nm) all.vars(expr_of(nm)))))
    if (length(changed) && nrow(dat) == nrow(frame)) {
      stop("The term(s) ", paste(sQuote(bad), collapse = ", "), " computed again differ from those of the fit: ",
           paste(sQuote(changed), collapse = ", "), ", or the data, have changed since the fit was made. Refit the ",
           "model; with the values written in the formula this cannot happen.", call. = FALSE)
    }
    # (cut(x, 3) keeps no breaks with the fit: from the rows used alone it can come out differently)
    whole <- c("cut", "quantile", "rank", "ave", "mean", "median", "sd", "min", "max", "range")
    of_all <- bad[vapply(bad, function(nm) any(all.names(expr_of(nm)) %in% whole), logical(1))]
    if (length(of_all) && setequal(of_all, bad)) {
      stop("The term(s) ", paste(sQuote(of_all), collapse = ", "), " cannot be computed again from the rows the fit ",
           "used (they depend on all rows, or the data have changed): make them variables of the data and refit ",
           "the model.", call. = FALSE)
    }
    stop("The data of the fit have changed since it was made (", paste(sQuote(bad), collapse = ", "),
         if (nrow(dat) != nrow(frame)) paste0(": ", nrow(dat), " rows now, ", nrow(frame), " in the fit"),
         "). Refit the model, or give the data used in the fit via 'data'.", call. = FALSE)
  }
  invisible(TRUE)
}

## The dimensions of a reference grid: one per variable (its values), except
## the jointly specified covariate points ('joint') and the observed
## covariate profiles to average over ('profiles', weights 'prof_w'), which
## are one dimension each. Each is list(vars, values (data frame), w).
pm_grid_dims <- function(baselevs, joint = NULL, profiles = NULL, prof_w = NULL) {
  dims <- list()
  for (v in names(baselevs)) {
    dims[[v]] <- list(vars = v, values = setNames(data.frame(baselevs[[v]], stringsAsFactors = FALSE), v))
  }
  if (!is.null(joint)) {
    for (v in names(joint)) dims[[v]] <- NULL
    dims[[".joint"]] <- list(vars = names(joint), values = joint)
  }
  if (!is.null(profiles)) {
    for (v in names(profiles)) dims[[v]] <- NULL
    dims[[".profile"]] <- list(vars = names(profiles), values = profiles, w = prof_w)
  }
  dims
}

## The target rows (the rows of K): the combinations of the dimensions that
## hold the variables 'facs'; the first one varies slowest, as in Kmatrix()
## 1.x. Returns list(target, tdims, tsizes, strides, tidx): row r of 'target'
## is at position tidx[r, k] of target dimension k, and has the number
## 1 + sum_k (tidx[r, k] - 1) * strides[k].
pm_grid_target <- function(dims, facs) {
  sizes <- vapply(dims, function(d) nrow(d$values), integer(1))
  tdims <- names(dims)[vapply(dims, function(d) any(d$vars %in% facs), logical(1))]
  tdims <- tdims[order(vapply(tdims, function(nm) min(match(dims[[nm]]$vars, facs), na.rm = TRUE),
                              numeric(1)))]
  tsizes <- sizes[tdims]
  strides <- rev(cumprod(rev(c(tsizes[-1], 1))))
  tidx <- do.call(expand.grid, c(lapply(rev(tsizes), seq_len), KEEP.OUT.ATTRS = FALSE))
  tidx <- tidx[, rev(seq_along(tsizes)), drop = FALSE]
  names(tidx) <- tdims
  target <- do.call(cbind, unname(lapply(tdims, function(nm) {
    dims[[nm]]$values[tidx[[nm]], , drop = FALSE]
  })))
  target <- target[, intersect(facs, names(target)), drop = FALSE]
  rownames(target) <- NULL
  list(target = target, tdims = tdims, tsizes = tsizes, strides = strides, tidx = tidx)
}

## Build the reference grid: every combination of the dimensions.
##   facs        variables defining the target rows (factors and/or varied covariates)
##   dims        pm_grid_dims()
##   matdat      matrix covariates (their column means)
##   present     function(grid) -> weight for each grid row's factor cell (logical
##               TRUE/FALSE for usable/unusable cells, or numeric cell weights)
pm_make_refgrid <- function(facs, dims, matdat, present = NULL) {
  sizes <- vapply(dims, function(d) nrow(d$values), integer(1))
  idx <- do.call(expand.grid, c(lapply(sizes, seq_len), KEEP.OUT.ATTRS = FALSE))
  grid <- do.call(cbind, unname(lapply(names(dims), function(nm) {
    dims[[nm]]$values[idx[[nm]], , drop = FALSE]
  })))
  rownames(grid) <- NULL
  for (nm in names(matdat)) {
    grid[[nm]] <- matrix(rep(matdat[[nm]], each = nrow(grid)), nrow = nrow(grid),
                         dimnames = list(NULL, names(matdat[[nm]])))
  }

  tg <- pm_grid_target(dims, facs)
  target <- tg$target
  key <- rep(1L, nrow(grid))
  for (k in seq_along(tg$tdims)) key <- key + (idx[[tg$tdims[k]]] - 1L) * as.integer(tg$strides[k])

  w <- rep(1, nrow(grid))
  if (!is.null(dims[[".profile"]]$w)) w <- w * dims[[".profile"]]$w[idx[[".profile"]]]
  w0 <- w                                    # weights before dropping cells (R/empty-cells.R)
  if (!is.null(present)) w <- w * as.numeric(present(grid))
  tot <- as.vector(tapply(w, factor(key, levels = seq_len(nrow(target))), sum))
  tot[is.na(tot)] <- 0
  x <- as.vector(w / tot[key])
  keep <- w > 0
  W <- Matrix::sparseMatrix(i = key[keep], j = which(keep), x = x[keep],
                            dims = c(nrow(target), nrow(grid)))
  # key: the target row of each grid row; idx: each grid row's position in
  # each dimension (dimension names in 'dim_vars'); used by R/empty-cells.R
  structure(list(grid = grid, W = W, target = target, empty = as.vector(tot == 0),
                 key = key, w0 = w0, idx = idx, tdims = tg$tdims, strides = tg$strides,
                 dim_vars = lapply(dims, `[[`, "vars")),
            class = "pm_refgrid")
}

## Groups of dimensions that must be crossed with each other: dimensions are
## linked when some set of 'sets' (the variables of a model term, a pair of
## nested factors, the factors weighted jointly) has variables in both.
## Returns a list of character vectors of dimension names (a partition).
pm_dim_groups <- function(dims, sets) {
  dn <- names(dims)
  dim_of <- unlist(lapply(dn, function(nm) setNames(rep(nm, length(dims[[nm]]$vars)), dims[[nm]]$vars)))
  grp <- setNames(seq_along(dn), dn)
  for (s in sets) {
    d <- unique(unname(dim_of[intersect(s, names(dim_of))]))
    if (length(d) > 1) grp[grp %in% grp[d]] <- min(grp[d])
  }
  unname(split(dn, grp))
}

## The average of a row-wise basis over the reference grid without building
## the grid of all combinations. A column of the basis belongs to one model
## term, and the variables of a term lie in one group of pm_dim_groups(), so
## with the other groups held at a reference row 'ref' (the position of an
## observed combination in each dimension) a group's columns are averaged
## over its own combinations only: basis(ref) + sum over the groups of
## (average over the group's grid - basis(ref)). For y ~ Line + Block + Site
## the grids have 300, 90 and 4 rows instead of 108,000.
## Returns list(K, target, empty), as W %*% FUN(grid) of the whole grid.
pm_average_by_groups <- function(facs, dims, matdat, present, groups, ref, FUN) {
  tg <- pm_grid_target(dims, facs)
  one <- lapply(setNames(names(dims), names(dims)), function(nm) {
    d <- dims[[nm]]
    d$values <- d$values[ref[[nm]], , drop = FALSE]
    rownames(d$values) <- NULL
    d$w <- NULL
    d
  })
  r0 <- as.matrix(FUN(pm_make_refgrid(facs, one, matdat)$grid))
  nT <- nrow(tg$target)
  R0 <- matrix(rep(as.vector(r0), each = nT), nT, dimnames = list(NULL, colnames(r0)))
  K <- R0
  empty <- rep(FALSE, nT)
  sizes <- vapply(dims, function(d) nrow(d$values), integer(1))
  for (g in groups) {
    if (all(sizes[g] == 1L)) next
    dg <- one
    dg[g] <- dims[g]
    rg <- pm_make_refgrid(facs, dg, matdat, present)
    A <- as.matrix(pm_refgrid_average(rg, FUN))
    pos <- rep(1L, nT)                     # the group's target row of each target row
    for (k in which(tg$tdims %in% g)) pos <- pos + (tg$tidx[[k]] - 1L) * as.integer(rg$strides[k])
    K <- K + (A[pos, , drop = FALSE] - R0)
    empty <- empty | rg$empty[pos]
  }
  K[empty, ] <- NaN
  list(K = K, target = tg$target, empty = empty)
}

## Average a row-wise basis over the reference grid: W %*% FUN(grid).
## Large grids are processed in chunks of rows to bound memory.
pm_refgrid_average <- function(rg, FUN, chunk = 20000L) {
  n <- nrow(rg$grid)
  starts <- seq(1L, n, by = chunk)
  out <- NULL
  for (s in starts) {
    rows <- s:min(n, s + chunk - 1L)
    B <- FUN(rg$grid[rows, , drop = FALSE])
    part <- rg$W[, rows, drop = FALSE] %*% B
    out <- if (is.null(out)) part else out + part
  }
  if (any(rg$empty)) out[rg$empty, ] <- NaN
  colnames(out) <- colnames(B)
  out
}

## Stop with a clear message when an optional (Suggests) package is missing.
pm_need <- function(pkg, what) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package '%s' is needed for %s. Please install it.", pkg, what), call. = FALSE)
  }
  invisible(TRUE)
}

## glmmTMB is in Suggests (2026-12-10): a glmmTMB fit needs its namespace loaded, also when the fit was read with
## readRDS() in a session that has not loaded it (its vcov(), model.frame() and predict() methods)
pm_need_tmb <- function() pm_need("glmmTMB", "glmmTMB fits")
## A fit's own package loaded when the fit was read into a session without it (readRDS() of a glmmTMB fit): its
## methods of stats and lme4 generics (vcov, fitted, family, getME, ...) are registered only then. Called by the
## entry checks of every front end, pm_unsupported_stop() and pm_bayes_refuse() (Rule 1 review 2026-12-10).
pm_class_ns <- function(model) if (inherits(model, "glmmTMB")) pm_need_tmb()
## A glmmTMB fit's call made safe to evaluate where glmmTMB is not attached: glmmTMB(...) -> glmmTMB::glmmTMB(...)
pm_tmb_call <- function(cl) {
  if (identical(cl[[1]], as.name("glmmTMB"))) cl[[1]] <- quote(glmmTMB::glmmTMB)
  cl
}

## Which points lie inside a polygon (two-column matrices or data frames).
## Same winding-angle method as HRW::pointsInPoly() (GPL >= 2, Wand et al.),
## but an open polygon is closed by joining its last vertex to its first.
pm_points_in_poly <- function(points, polygon) {
  points <- as.matrix(points)
  polygon <- as.matrix(polygon)
  gap <- !stats::complete.cases(polygon)
  if (any(gap)) {
    # several rings separated by NA rows (semiboundary(), polygon()): inside
    # an odd number of them (holes and separate pieces)
    ring <- cumsum(gap)[!gap]
    k <- Reduce(`+`, lapply(split(seq_along(ring), ring), function(i)
      pm_points_in_poly(points, polygon[!gap, , drop = FALSE][i, , drop = FALSE])))
    return(k %% 2 == 1)
  }
  nv <- nrow(polygon)
  if (nv > 1 && all(polygon[1, ] == polygon[nv, ])) {
    polygon <- polygon[-nv, , drop = FALSE]
    nv <- nv - 1
  }
  x <- -outer(points[, 1], polygon[, 1], "-")
  y <- -outer(points[, 2], polygon[, 2], "-")
  i2 <- c(seq_len(nv)[-1], 1)
  theta <- atan2(x * y[, i2, drop = FALSE] - y * x[, i2, drop = FALSE],
                 x * x[, i2, drop = FALSE] + y * y[, i2, drop = FALSE])
  theta <- abs(rowSums(theta))
  as.vector(abs(theta - 2 * pi) < 1e-06)
}
