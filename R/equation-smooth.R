## pm_equation() for models with smooth terms (mgcv gam/bam): the parametric part as for a glm, each smooth as a
## function f_j of its covariates with a sentence on its basis, a random-intercept smooth (bs = "re") as a random
## term. Parts field 'smooths': one entry per smooth term (by-factor smooths of one term grouped), each with the
## mgcv labels of its pieces (the columns of predict(type = "terms"), used by the tests' pm_eq_eval()).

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
  bad <- vapply(sm, function(s) inherits(s, "random.effect"), TRUE) & !re
  if (any(bad)) {
    stop("pm_equation() writes a gam random-effect smooth (bs = \"re\") of one factor only; ",
         sm[[which(bad)[1]]]$label, " (random slopes, or a 'by' variable) is not written yet.", call. = FALSE)
  }
  random <- lapply(sm[re], function(s) {
    # (as mgcv::gam.vcomp(): the REML/ML scale when there is one, over the smoothing parameter)
    pm_eq_random(s$term, s$term, "(Intercept)", "single",
                 matrix((model$reml.scale %||% model$sig2) / model$sp[[s$first.sp]]))
  })
  smooths <- pm_eq_smooth_groups(model, sm[!re], mf)
  list(response = pm_eq_response(tt), family = if (!normal) fam, fixed = pm_eq_fixed(tt, mf),
       offsets = pm_eq_offsets(tt, model$call), weights = pm_eq_weights(model$call),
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
  if (isTRUE(parts$smooth_mixed)) return(pm_eq_smooth_where_mixed(parts, fitted))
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

## semireg(): an lmer (or glmmTMB) fit in which each smooth's penalised part is a block of random effects (group
## names in fit$smooths$maps) and its unpenalised part is among the fixed columns. The blocks leave the random terms
## and become smooth terms f_j with their variance.
#' @exportS3Method NULL
pm_eq_parts.semireg <- function(model, ...) {
  p <- pm_eq_parts(model$semer)
  # (the 'weights' and 'offset' of the call by their own names: the fit has them as columns .pm_weights and .pm_offset)
  if (length(p$offsets) && !is.null(model$call$offset)) {
    p$offsets[p$offsets == ".pm_offset"] <- deparse1(model$call$offset)
  }
  if (identical(as.character(p$weights), ".pm_weights")) p$weights <- pm_eq_weights(model$call)
  maps <- model$smooths$maps
  sms <- model$smooths$sms
  blocks <- names(maps)
  vb <- stats::setNames(lapply(blocks, function(b) {
    r <- Filter(function(z) identical(z$group, b), p$random)
    if (length(r)) r[[1]]$V[1, 1] else NA_real_
  }), blocks)
  p$random <- Filter(function(z) !z$group %in% blocks, p$random)
  p$levels_random <- pm_eq_random_levels(p$random, p$data)
  p$data <- p$data[, setdiff(names(p$data), blocks), drop = FALSE]
  pieces <- unlist(lapply(blocks, function(b) lapply(maps[[b]], function(m) {
    s <- sms[[m$sm]]
    list(s = s, block = b, size = ncol(m$A), var = vb[[b]])
  })), recursive = FALSE)
  key <- vapply(pieces, function(z) paste(c(z$s$term, z$s$by, class(z$s)[1]), collapse = "\r"), "")
  p$smooths <- lapply(unique(key), function(k) {
    zz <- pieces[key == k]
    s <- zz[[1]]$s
    by <- if (!identical(s$by, "NA")) s$by
    list(labels = vapply(zz, function(z) z$s$label, ""), vars = s$term, by = by, fterm = s$fterm,
         by_factor = !is.null(by) && !is.null(s$by.level),
         levels = vapply(zz, function(z) z$s$by.level %||% "", ""), basis = pm_eq_smooth_basis(s),
         size = vapply(zz, `[[`, 1, "size"), var = vapply(zz, `[[`, 1, "var"), edf = NULL)
  })
  p$smooth_mixed <- TRUE
  p$mixed <- TRUE
  p
}

## The variance symbol of a mixed-model smooth (piece p of smooth j).
pm_eq_smooth_var_sym <- function(s, j, p = 1, hat = FALSE) {
  pm_eq_sym("sigma", paste0("f", j, if (length(s$labels) > 1) paste0(",", s$levels[p])), sup = "2", hat = hat,
            subtext = TRUE)
}

## The estimated variances of the smooths of a semireg fit, as lines.
pm_eq_smooth_var_lines <- function(parts) {
  if (!isTRUE(parts$smooth_mixed)) return(list())
  unlist(lapply(seq_along(parts$smooths), function(j) {
    s <- parts$smooths[[j]]
    lapply(seq_along(s$labels), function(p) pm_eq_line(pm_eq_smooth_var_sym(s, j, p, hat = TRUE),
                                                       list(pm_eq_term(pm_eq_num(s$var[p])))))
  }), recursive = FALSE)
}

## What each smooth of a semireg fit is: the penalised part of its basis, coefficients as random effects.
pm_eq_smooth_where_mixed <- function(parts, fitted) {
  sms <- parts$smooths
  normal <- is.null(parts$family)
  c(lapply(seq_along(sms), function(j) {
    s <- sms[[j]]
    v <- paste(s$vars, collapse = " and ")
    lev <- if (s$by_factor) paste0(" for each level of ", s$by) else
      if (!is.null(s$by)) paste0(" (a coefficient of ", s$by, ")") else ""
    vs <- pm_eq_sym("sigma", paste0("f", j, if (length(s$labels) > 1) ",b"), sup = "2", subtext = TRUE)
    c(list(pm_eq_sym("f", part_sub = as.character(j), hat = fitted),
           paste0(": the penalised part of the ", s$basis, " of ", v, lev, ": ", s$size[1], " basis functions",
                  if (length(s$size) > 1) " each", " whose coefficients are independent N(0, "), vs,
           if (length(s$labels) > 1) ") random effects (b: the level)" else ") random effects"),
      if (normal) list("; the smoothing parameter is ", pm_eq_sym("sigma", sup = "2"), "/", vs), list("."))
  }), list(list("The unpenalised part of each smooth is among the fixed terms; the variances of the smooths are ",
                "estimated with the other variance components.")))
}

## The coefficient table of a semireg fit's fixed part: the covariance and df of semireg's means
## (pm_sr_coef_cov(): with the smoothing-parameter correction by its default rule; pm_sr_ddf(): Satterthwaite for
## normal errors, inner-outer otherwise).
pm_eq_sr_coefs <- function(model, parts, conf_level) {
  semer <- model$semer
  b <- pm_sr_beta(semer)
  p <- length(b)
  cc <- pm_sr_coef_cov(model, character(0))
  V <- as.matrix(cc$V) * stats::sigma(semer)^2
  L <- diag(p)
  dimnames(L) <- list(names(b), names(b))
  asg <- attr(parts$X, "assign")
  tl <- attr(parts$terms, "term.labels")
  terms <- vapply(seq_len(p), function(k) if (is.null(asg) || asg[k] == 0) "(Intercept)" else tl[asg[k]], "")
  dfs <- pm_sr_ddf(model, L, seq_len(p), terms)
  level <- pm_conf_alpha(conf_level)
  d <- pm_eq_coef_rows(list(mp = list(coef = b, vcov = V), df = local({
    k <- 0
    function(l, term) { k <<- k + 1; as.numeric(dfs)[k] }
  })), L, as.list(terms), level, rep(TRUE, p))
  list(coefficients = d, settings = list(level = level, df_method = attr(dfs, "method"),
                                         vcov = if (cc$unc[["used"]]) "with the smoothing-parameter correction"))
}
