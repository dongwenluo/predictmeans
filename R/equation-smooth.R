## pm_equation() for models with smooth terms (mgcv gam/bam): the parametric part as for a glm, each smooth as a
## function f_j of its covariates with a sentence on its basis, a random-intercept smooth (bs = "re") as a random
## term. Parts field 'smooths': one entry per smooth term (by-factor smooths of one term grouped), each with the
## mgcv labels of its pieces (the columns of predict(type = "terms"), used by pm_eq_eval()).

#' @exportS3Method NULL
pm_eq_parts.gam <- function(model, ...) {
  fam <- stats::family(model)
  if (is.list(model$formula) || isTRUE(fam$nlp > 1)) {
    stop("pm_equation() does not write gam fits with several linear predictors (family ", fam$family, ") yet.",
         call. = FALSE)
  }
  if (!fam$family %in% pm_eq_families) {
    stop("pm_equation() does not write the gam family '", fam$family, "' yet.", call. = FALSE)
  }
  tt <- model$pterms
  mf <- stats::model.frame(model)
  np <- model$nsdf
  X <- stats::model.matrix(model)[, seq_len(np), drop = FALSE]
  attr(X, "assign") <- model$assign
  normal <- fam$family == "gaussian" && fam$link == "identity"
  sm <- model$smooth
  re <- vapply(sm, function(s) inherits(s, "random.effect") && length(s$term) == 1 && is.factor(mf[[s$term]]) &&
                 identical(s$by, "NA"), TRUE)
  random <- lapply(sm[re], function(s) {
    # (as mgcv::gam.vcomp(): the REML/ML scale when there is one, over the smoothing parameter)
    pm_eq_random(s$term, s$term, "(Intercept)", "single",
                 matrix((model$reml.scale %||% model$sig2) / model$sp[[s$first.sp]]))
  })
  smooths <- pm_eq_smooth_groups(model, sm[!re], mf)
  list(response = pm_eq_response(tt), family = if (!normal) fam, fixed = pm_eq_fixed(tt, mf),
       offsets = pm_eq_formula_offsets(tt), weights = if (!is.null(model$call$weights)) deparse1(model$call$weights),
       random = random, data = mf, terms = tt, levels_random = pm_eq_random_levels(random, mf),
       coef = stats::coef(model)[seq_len(np)], X = X, contrasts = model$contrast.arg %||% attr(X, "contrasts"),
       sigma = if (normal) sqrt(if (length(random)) model$reml.scale %||% model$sig2 else model$sig2),
       dispersion = model$sig2, smooths = smooths, mixed = length(random) > 0,
       smooth_method = model$method)
}

## mgcv basis classes in words.
pm_eq_smooth_basis <- function(s) {
  cl <- class(s)[1]
  switch(cl,
    tprs.smooth = "thin plate regression spline", ts.smooth = "thin plate regression spline with shrinkage",
    cr.smooth = "cubic regression spline", cs.smooth = "cubic regression spline with shrinkage",
    cyclic.smooth = "cyclic cubic regression spline", pspline.smooth = "P-spline", cpspline.smooth = "cyclic P-spline",
    Bspline.smooth = "B-spline", tensor.smooth = "tensor product smooth", t2.smooth = "tensor product smooth (t2)",
    gp.smooth = "Gaussian process smooth", mrf.smooth = "Markov random field", sos.smooth = "spline on the sphere",
    duchon.spline = "Duchon spline", ad.smooth = "adaptive smooth", fs.interaction = "factor-smooth interaction",
    sz.interaction = "factor-smooth difference (sz)", random.effect = "random effect",
    os.smooth = "O'Sullivan spline", ztps.smooth = "low-rank thin plate spline",
    sub("\\.smooth$", "", cl))
}

## Smooth terms of a gam, by-factor pieces of one term grouped: label(s), covariates, by variable (factor or numeric),
## basis words, basis size and effective df per piece.
pm_eq_smooth_groups <- function(model, sm, mf) {
  if (!length(sm)) return(list())
  key <- vapply(sm, function(s) paste(c(s$term, s$by, class(s)[1]), collapse = "\r"), "")
  lapply(unique(key), function(k) {
    ss <- sm[key == k]
    s <- ss[[1]]
    by <- if (!identical(s$by, "NA")) s$by
    list(labels = vapply(ss, `[[`, "", "label"), vars = s$term, by = by, fterm = s$fterm,
         by_factor = !is.null(by) && !is.null(s$by.level), levels = vapply(ss, function(z) z$by.level %||% "", ""),
         basis = pm_eq_smooth_basis(s), size = vapply(ss, function(z) z$last.para - z$first.para + 1, 1),
         edf = vapply(ss, function(z) sum(model$edf[z$first.para:z$last.para]), 1))
  })
}

## The smooth terms of the right side. Effects notation ('ix' given): one term per smooth, f_j indexed by the
## by-factor's index. Regression notation and fitted: one term per piece, a by-factor piece times its indicator.
pm_eq_smooth_rhs <- function(parts, sub, ix = NULL, fitted = FALSE) {
  sms <- parts$smooths
  unlist(lapply(seq_along(sms), function(j) {
    s <- sms[[j]]
    args <- lapply(s$vars, pm_eq_var, sub = sub)
    zb <- if (!is.null(s$by) && !s$by_factor) list(pm_eq_var(s$by, sub))
    if (!is.null(ix)) {
      fi <- if (s$by_factor && s$by %in% names(ix$id)) ix$id[[s$by]] else ""
      return(list(do.call(pm_eq_term, c(list(pm_eq_smooth(pm_eq_sym("f", fi, part_sub = as.character(j)), args,
                                                           s$labels)), zb))))
    }
    lapply(seq_along(s$labels), function(p) {
      f <- if (s$by_factor) pm_eq_sym("f", paste0(j, ",", s$levels[p]), hat = fitted, subtext = TRUE) else
        pm_eq_sym("f", part_sub = as.character(j), hat = fitted)
      ind <- if (s$by_factor) list(pm_eq_ind(s$by, s$levels[p], sub))
      do.call(pm_eq_term, c(list(pm_eq_smooth(f, args, s$labels[p])), ind, zb))
    })
  }), recursive = FALSE)
}

pm_eq_smooth <- function(sym, args, label) list(k = "smooth", sym = sym, args = args, label = label)

## What each smooth is, one sentence each, and how the smooths are identified and estimated.
pm_eq_smooth_where <- function(parts, fitted = FALSE) {
  sms <- parts$smooths
  if (!length(sms)) return(list())
  s1 <- lapply(seq_along(sms), function(j) {
    s <- sms[[j]]
    v <- paste(s$vars, collapse = " and ")
    fs <- s$basis == "factor-smooth interaction"
    what <- if (fs) paste0(": a random smooth function of ", paste(setdiff(s$vars, s$fterm), collapse = " and "),
                           " for each level of ", s$fterm) else
      if (is.null(s$by)) paste0(": a smooth function of ", v) else if (s$by_factor)
      paste0(": a smooth function of ", v, " for each level of ", s$by) else
      paste0(": a smooth coefficient of ", s$by, " that varies with ", v)
    num <- paste0(", basis dimension ", s$size[1], if (length(s$size) > 1) " each")
    if (fitted) num <- paste0(num, "; effective df ", if (s$by_factor)
      paste(paste0(s$levels, ": ", signif(s$edf, 3)), collapse = ", ") else signif(s$edf, 3))
    list(pm_eq_sym("f", part_sub = as.character(j), hat = fitted), what, " (", s$basis, num, ").")
  })
  m <- parts$smooth_method
  nb <- any(vapply(sms, function(s) !is.null(s$by) && !s$by_factor || s$basis == "factor-smooth interaction", TRUE))
  c(s1, list(list(paste0("The smooths are penalised splines centred to sum to zero over the data",
                         if (nb) " (not the random smooths or those with a numeric by variable)",
                         if (!is.null(m) && nzchar(m)) paste0("; smoothing parameters estimated by ", m), "."))))
}
