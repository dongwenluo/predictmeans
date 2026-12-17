## pm_equation(type = "by"): one fitted equation per level of factors, in covariates (design: dev/review-equations.md,
## part C). The linear predictor at a level c is eta_c(x) = K_c(x) b, with K_c from Kmatrix() (its averaging,
## estimability and covariate rules). It is a sum of known functions g_m(x) of the covariates, read from the model's
## terms (powers for poly() and I(x^2), log(x) as log(x)). With G the g_m at N >= M points, G A_c = K_c is solved by QR,
## so every coefficient is an exact linear function A_c b of the model's coefficients, with its SE and df from
## pm_inference() as any contrast. When K_c is not exactly a combination of the g_m (a spline basis), it stops.

## The functions of the covariates 'cv' an expression of a model term is a combination of: a list of exponent maps
## (named numeric vectors: name = a base expression as text, value = its power; numeric(0) = the constant). NULL when
## the expression is not closed-form in 'cv' (a spline basis, a function of several variables).
## The products of two lists of exponent maps (every map of 'a' times every map of 'b': powers add).
pm_eq_by_prod <- function(a, b) {
  out <- list()
  for (p in a) for (q in b) {
    nm <- union(names(p), names(q))
    out <- c(out, list(stats::setNames(vapply(nm, function(n) sum(p[n], q[n], na.rm = TRUE), 1), nm)))
  }
  out
}

pm_eq_by_funs <- function(e, cv, ncol = 1) {
  one <- function(m) list(m)
  prod2 <- pm_eq_by_prod
  opaque <- function(e) {
    v <- all.vars(e)
    if (!length(intersect(v, cv))) return(one(numeric(0)))          # (no covariate: a constant at the reference)
    if (length(setdiff(v, cv)) || ncol > 1) return(NULL)
    one(stats::setNames(1, deparse1(e)))
  }
  rec <- function(e) {
    if (is.name(e)) return(if (as.character(e) %in% cv) one(stats::setNames(1, as.character(e))) else one(numeric(0)))
    if (is.numeric(e) || is.logical(e)) return(one(numeric(0)))
    if (!is.call(e)) return(NULL)
    f <- deparse1(e[[1]])
    if (!length(intersect(all.vars(e), cv))) return(one(numeric(0)))
    if (f %in% c("(", "I") && length(e) == 2) return(rec(e[[2]]))
    if (f %in% c("+", "-") && length(e) == 3) {
      a <- rec(e[[2]]); b <- rec(e[[3]])
      return(if (is.null(a) || is.null(b)) NULL else c(a, b))
    }
    if (f %in% c("+", "-") && length(e) == 2) return(rec(e[[2]]))
    if (f == "*" && length(e) == 3) {
      a <- rec(e[[2]]); b <- rec(e[[3]])
      return(if (is.null(a) || is.null(b)) NULL else prod2(a, b))
    }
    if (f == "/" && length(e) == 3) {
      if (!length(intersect(all.vars(e[[3]]), cv))) return(rec(e[[2]]))
      b <- rec(e[[3]])
      if (!length(intersect(all.vars(e[[2]]), cv)) && length(b) == 1 && length(b[[1]])) return(one(-b[[1]]))
      return(opaque(e))
    }
    if (f == "^" && length(e) == 3 && !length(all.vars(e[[3]]))) {
      k <- tryCatch(eval(e[[3]], baseenv()), error = function(err) NA)
      if (!is.numeric(k) || length(k) != 1 || !is.finite(k)) return(opaque(e))
      a <- rec(e[[2]])
      if (is.null(a)) return(NULL)
      if (length(a) == 1) return(one(a[[1]] * k))
      if (k == round(k) && k >= 1 && k <= 6) return(Reduce(prod2, rep(list(a), k)))
      return(opaque(e))
    }
    if (f %in% c("poly", "stats::poly")) {
      # poly(x, 2) or poly(x, degree = 2, raw = TRUE): powers 1..degree of x (orthogonal ones are combinations of
      # them); several variables (polym) are not handled here
      a <- as.list(e)[-1]
      nm <- if (is.null(names(a))) rep("", length(a)) else names(a)
      un <- a[!nzchar(nm)]
      if (!length(un) || !is.name(un[[1]]) || length(un) > 2) return(NULL)
      d <- if (!is.null(a$degree)) a$degree else if (length(un) == 2) un[[2]] else 1
      d <- tryCatch(eval(d, baseenv()), error = function(err) NULL)
      if (!is.numeric(d) || length(d) != 1 || d < 1) return(NULL)
      return(lapply(seq_len(d), function(p) stats::setNames(p, as.character(un[[1]]))))
    }
    if (f %in% c("scale", "base::scale") && length(e) >= 2) return(rec(e[[2]]))   # (affine in its argument)
    opaque(e)
  }
  rec(e)
}

## Unique exponent maps in the order of the equation: the constant, then each covariate's functions by degree, then
## products of several.
pm_eq_by_unique <- function(maps, covariate) {
  maps <- lapply(maps, function(m) {
    m <- m[m != 0]
    if (length(m)) m[order(names(m))] else numeric(0)
  })
  key <- vapply(maps, function(m) paste(names(m), m, sep = "^", collapse = "*"), "")
  maps <- maps[!duplicated(key)]
  key <- key[!duplicated(key)]
  deg <- vapply(maps, function(m) sum(abs(m)), 1)
  nv <- vapply(maps, function(m) length(unique(unlist(lapply(names(m), function(n) all.vars(str2lang(n)))))), 1)
  first <- vapply(maps, function(m) if (length(m)) min(match(all.vars(str2lang(names(m)[1])), covariate)) else 0, 1)
  maps[order(nv, first, deg, key)]
}

## A map as an R expression (text) of one function (a product of powers) and as the variable nodes of a term.
pm_eq_by_base <- function(n, p) {
  if (p == 1) return(n)
  b <- if (grepl("^[A-Za-z._][A-Za-z0-9._]*$", n) || grepl("^[A-Za-z._][A-Za-z0-9._]*\\(.*\\)$", n)) n else
    paste0("(", n, ")")
  paste0(b, "^", format(p))
}
pm_eq_by_label <- function(m) {
  if (!length(m)) return("(Intercept)")
  paste(mapply(pm_eq_by_base, names(m), m), collapse = ":")
}
pm_eq_by_value <- function(m, pts) {
  if (!length(m)) return(rep(1, nrow(pts)))
  Reduce(`*`, lapply(names(m), function(n) eval(str2lang(n), pts, baseenv())^m[[n]]), rep(1, nrow(pts)))
}

## The equations by level: coefficients (A b), their SEs, df and limits, and the lines.
pm_eq_by <- function(model, parts, by, covariate, at, weights, conf_level, df_method, vcov_adjust,
                     vcov_adjust_default, max_lines) {
  if (isTRUE(parts$strata)) {
    stop("pm_equation(type = \"by\") of an aov with Error() strata: its estimates combine the strata (use ",
         "covariatemeans() for the lines); type = \"model\" writes the model.", call. = FALSE)
  }
  level <- pm_conf_alpha(conf_level)
  dat <- parts$data
  fx <- parts$fixed
  # the covariates the terms are written in (their variables, numeric in the data; offsets are not terms)
  cov_exprs <- unique(unlist(lapply(fx$terms, `[[`, "covs")))
  cvars <- unique(unlist(lapply(cov_exprs, function(s) all.vars(str2lang(s)))))
  full <- if (!is.null(parts$bayes)) parts$data else pm_get_data(model)    # (an MCMCglmm fit: its stored data)
  cvars <- cvars[vapply(cvars, function(v) is.numeric(full[[v]]), logical(1))]
  # covariates in smooth terms: no closed form in them (also when they are in parametric terms too, as x in
  # f * x + s(x) and in every semireg smooth, whose unpenalised part is among the fixed terms). In a gam they are held
  # at their means (or 'at'); a semireg smooth's penalised part is a random effect, outside the K matrix, so a
  # semireg fit with smooths stops.
  sall <- unique(unlist(lapply(parts$smooths, function(s) c(s$vars, if (!s$by_factor) s$by))))
  sall <- sall[vapply(sall, function(v) is.numeric(dat[[v]]), logical(1))]
  if (length(sall) && isTRUE(parts$smooth_mixed)) {
    stop("pm_equation(type = \"by\") of a semireg fit with smooths: the smooths (", paste(sall, collapse = ", "),
         ") have no closed form; use semipred() for the curves.", call. = FALSE)
  }
  svars <- setdiff(sall, cvars)
  if (!is.null(covariate) && any(covariate %in% sall)) pm_eq_by_stop(intersect(covariate, sall))
  if (is.null(covariate)) {
    covariate <- setdiff(cvars, sall)
    if (!length(covariate) && length(sall)) pm_eq_by_stop(sall)
  }
  if (!length(cvars)) {
    stop("The model has no covariate: type = \"by\" writes equations in covariates; use predictmeans() for the ",
         "means of factor levels.", call. = FALSE)
  }
  if (!is.character(covariate) || !all(covariate %in% cvars)) {
    stop("'covariate' must name covariates of the model's terms: ", paste(cvars, collapse = ", "), ".", call. = FALSE)
  }
  if (length(covariate) > 3) stop("type = \"by\" writes equations in at most 3 covariates.", call. = FALSE)
  in_cov <- function(s) length(intersect(all.vars(str2lang(s)), covariate)) > 0
  facs <- names(fx$levels)
  if (is.null(by)) {
    by <- unique(unlist(lapply(fx$terms, function(t) if (any(vapply(t$covs, in_cov, logical(1)))) t$factors)))
    by <- facs[facs %in% by]
  }
  if (length(by) && (!is.character(by) || !all(by %in% facs))) {
    stop("'by' must name factors of the model's fixed terms: ", paste(facs, collapse = ", "), ".", call. = FALSE)
  }
  others <- c(setdiff(cvars, covariate), svars)
  if (!is.null(at) && (!is.list(at) || is.null(names(at)) || !all(names(at) %in% others) ||
                       !all(lengths(at) == 1) || !all(vapply(at, is.numeric, logical(1))))) {
    stop("'at' must be a named list of one value for covariates not in the equation (",
         if (length(others)) paste(others, collapse = ", ") else "none: 'covariate' names those in it", ").",
         call. = FALSE)
  }

  # the functions g_m of the covariates: from each term, the products of its covariate expressions' functions
  maps <- list(numeric(0))
  for (t in fx$terms) {
    ex <- Filter(in_cov, t$covs)
    if (!length(ex)) next
    fs <- lapply(ex, function(s) pm_eq_by_funs(str2lang(s), covariate, fx$ncol[[s]]))
    if (any(vapply(fs, is.null, logical(1)))) pm_eq_by_stop(covariate)
    maps <- c(maps, Reduce(pm_eq_by_prod, fs))
  }
  maps <- pm_eq_by_unique(maps, covariate)

  # points: equally spaced over each covariate's observed range (all combinations for several)
  rng <- lapply(covariate, function(v) range(full[[v]], na.rm = TRUE))
  if (any(vapply(rng, function(r) !all(is.finite(r)) || r[2] <= r[1], logical(1)))) {
    stop("A covariate of the equation has no range in the data.", call. = FALSE)
  }
  M <- length(maps)
  k <- if (length(covariate) == 1) max(2 * M, 10) else min(max(M + 2, 6), 15)
  pts <- stats::setNames(lapply(rng, function(r) seq(r[1], r[2], length.out = k)), covariate)
  modelterm <- paste(c(by, covariate), collapse = ":")
  for (v in setdiff(svars, names(at))) at[[v]] <- mean(dat[[v]])
  km <- Kmatrix(model, modelterm, covariate = c(pts, at), weights = weights)
  inf <- pm_inference(model, df_method, vcov_adjust, vcov_adjust_default, NULL)     # R/inference.R
  mp <- inf$mp
  K <- pm_K_cols(km$K, mp)
  ek <- attr(km$K, "estimable")
  ek <- if (is.null(ek)) rep(TRUE, nrow(K)) else as.vector(ek)
  fn <- km$fctnames
  G <- vapply(maps, pm_eq_by_value, numeric(nrow(fn)), pts = fn[covariate])
  G <- matrix(G, nrow(fn))
  # functions that are combinations of others (log(exp(x)) and x) are dropped; the columns scaled for the QR
  sc <- pmax(apply(abs(G), 2, max), 1e-300)
  grp <- if (length(by)) do.call(paste, c(lapply(fn[by], as.character), sep = "\r")) else rep("", nrow(fn))
  g1 <- grp == grp[1]
  q <- qr(sweep(G[g1, , drop = FALSE], 2, sc, "/"))
  keep <- sort(q$pivot[seq_len(q$rank)])
  maps <- maps[keep]; G <- G[, keep, drop = FALSE]; sc <- sc[keep]
  levs <- unique(grp)
  A <- lapply(levs, function(l) {
    r <- grp == l
    Kc <- K[r, , drop = FALSE]
    Ac <- qr.coef(qr(sweep(G[r, , drop = FALSE], 2, sc, "/")), Kc) / sc
    res <- G[r, , drop = FALSE] %*% Ac - Kc
    # (relative to the size of the terms G A: powers of a covariate far from 0, year^2, are large and cancel)
    if (max(abs(res)) > 1e-8 * max(1, abs(Kc), abs(G[r, , drop = FALSE]) %*% abs(Ac))) pm_eq_by_stop(covariate)
    rownames(Ac) <- vapply(maps, pm_eq_by_label, "")
    Ac
  })
  # functions with coefficient 0 in every level by the model (a term that does not reach them) are left out
  used <- Reduce(`|`, lapply(A, function(a) rowSums(abs(a)) > 1e-10 * max(1, abs(a))))
  used[1] <- TRUE
  maps <- maps[used]
  G <- G[, used, drop = FALSE]
  A <- lapply(A, function(a) a[used, , drop = FALSE])

  # the coefficients, as contrasts of the model's coefficients
  health <- pm_fit_health(model)
  cov_terms <- unique(unlist(lapply(fx$terms, function(t) if (any(vapply(t$covs, in_cov, logical(1)))) t$label)))
  lab0 <- fn[!duplicated(grp), by, drop = FALSE]
  rownames(lab0) <- NULL
  coefs <- do.call(rbind, lapply(seq_along(levs), function(i) {
    Ac <- A[[i]]
    r <- grp == levs[i]
    ok <- all(ek[r]) && !any(pm_separated_rows(K[r, , drop = FALSE], health))
    tm <- c(list(if (length(by)) paste(by, collapse = ":") else cov_terms), rep(list(cov_terms), nrow(Ac) - 1))
    d <- if (is.null(parts$bayes)) pm_eq_coef_rows(inf, Ac, tm, level, rep(ok, nrow(Ac))) else
      pm_eq_bayes_rows(parts$bayes$draws, Ac, level, ok)
    if (length(by)) cbind(lab0[rep(i, nrow(d)), , drop = FALSE], d) else d
  }))
  rownames(coefs) <- NULL
  check <- lapply(seq_along(levs), function(i) list(E = G[grp == levs[i], , drop = FALSE],
                                                    b = coefs$estimate[(i - 1) * length(maps) + seq_along(maps)]))
  refs <- fn[1, intersect(others, names(fn)), drop = FALSE]
  settings <- list(by = by, covariate = covariate, at = as.list(refs), weights = weights, level = level,
                   df_method = if (is.null(parts$bayes)) inf$label, averaged = setdiff(facs, by), maps = maps,
                   bayes = !is.null(parts$bayes), draws = parts$bayes$n)
  c(pm_eq_by_lines(parts, coefs, settings, max_lines), list(coefficients = coefs, settings = settings, check = check))
}

pm_eq_by_stop <- function(covariate) {
  stop("The linear predictor is not a closed-form equation in ", paste(covariate, collapse = " and "),
       " (a spline basis, or a function of several variables): use covariatemeans() or semipred() for the curves.",
       call. = FALSE)
}

## The lines of the equations by level, 'where' sentences and notes.
pm_eq_by_lines <- function(parts, coefs, s, max_lines) {
  by <- s$by
  key <- if (length(by)) do.call(paste, c(lapply(coefs[by], as.character), sep = "\r")) else rep("", nrow(coefs))
  levs <- unique(key)
  lab <- if (length(by)) vapply(levs, function(l) {
    r <- coefs[match(l, key), by, drop = FALSE]
    paste0(paste(by, "=", vapply(r, as.character, ""), collapse = ", "), ": ")
  }, "") else ""
  lab <- formatC(lab, width = max(nchar(lab)), flag = "-")
  lhs <- pm_eq_link_lhs(parts, "", hat = TRUE)
  shown <- utils::head(seq_along(levs), max_lines)
  lines <- lapply(shown, function(i) {
    d <- coefs[key == levs[i], , drop = FALSE]
    l <- if (length(by)) list(pm_eq_txt(lab[i]), lhs) else lhs
    if (!d$estimable[1]) return(pm_eq_line(pm_eq_txt(trimws(lab[i])), list(pm_eq_term(pm_eq_txt("not estimable"))),
                                           rel = ""))
    rhs <- lapply(seq_len(nrow(d)), function(j) {
      m <- s$maps[[j]]
      do.call(pm_eq_term, c(list(pm_eq_num(d$estimate[j])),
                            lapply(names(m), function(n) pm_eq_var(pm_eq_by_base(n, m[[n]])))))
    })
    pm_eq_line(l, rhs)
  })
  fam <- parts$family
  where <- list()
  if (!is.null(parts$kind)) {
    where <- list(list(pm_eq_sym("eta", hat = TRUE), if (parts$kind == "cox")
      paste0(": the log hazard ratio against the average linear predictor of the data (the reference of the means ",
             "of predictmeans() for Cox models).") else
        paste0(": the location of ", parts$family$link, "(", parts$surv$time, ").")))
  } else if (!is.null(fam) && fam$link != "identity") {
    eta <- pm_eq_sym("eta", hat = TRUE)
    inv <- switch(fam$link, log = list("exp(", eta, ")"), logit = list("1/(1 + exp(-", eta, "))"),
                  probit = list(pm_eq_sym("Phi"), "(", eta, ")"), cloglog = list("1 - exp(-exp(", eta, "))"),
                  inverse = list("1/", eta), sqrt = list(eta, "^2"), "1/mu^2" = list("1/sqrt(", eta, ")"),
                  list("the inverse link of ", eta))
    where <- list(c(list("On the response scale (exactly): ", pm_eq_glm_mean(fam, "", hat = TRUE), " = "), inv,
                    list(", with ", eta, " the right side of the equation.")))
  }
  fmt <- function(v) format(signif(unlist(v), 4), trim = TRUE)
  wtxt <- switch(s$weights, equal = "equal weights", proportional = "weights proportional to their numbers",
                 paste0("weights = \"", s$weights, "\""))
  notes <- c(if (isTRUE(s$bayes)) "Estimates rounded to {digits} significant digits; their posterior SDs and credible intervals: pm_publish() of the result." else
               "Estimates rounded to {digits} significant digits; their SEs, df and limits: pm_publish() of the result.",
             if (length(s$averaged)) paste0("Averaged over ", paste(s$averaged, collapse = ", "), " (", wtxt, ")."),
             if (length(s$at)) paste0("At ", paste(names(s$at), "=", fmt(s$at), collapse = ", "), "."),
             if (!is.null(parts$lp_zi)) paste0("The equations are of the count part; with zero inflation the mean ",
                                               "response is (1 - p) times its mean (p: the probability of a ",
                                               "structural zero)."),
             if (length(parts$offsets)) paste0("Without the offset (", paste(parts$offsets, collapse = ", "), ")."),
             if (length(parts$random)) paste0("Equations of a typical unit (random effects 0)", if (!is.null(fam))
               ", not the population average", "."),
             if (any(!coefs$estimable)) paste0("Not estimable: a level whose coefficients cannot be estimated from these data (e.g. a covariate ",
                    "with one value at that level)."),
             if (length(levs) > max_lines) paste0("The first ", max_lines, " of ", length(levs),
                                                  " equations (max_lines); all coefficients in pm_publish() of the result."))
  list(lines = lines, where = where, notes = notes)
}

## Rows of a coefficient table: the estimates L b, SEs, df (by the terms each row belongs to), t statistics, p-values
## and limits, from the covariance and df of pm_inference(); rows not estimable ('ok' FALSE) are NA. Rows that use
## a completely separated level ('health', pm_fit_health()) have no finite estimate: their limit, no SE (as every
## front end, R/fit-health.R).
pm_eq_coef_rows <- function(inf, L, terms, level, ok, health = NULL) {
  mp <- inf$mp
  est <- drop(L %*% mp$coef)
  se <- sqrt(pmax(rowSums((L %*% as.matrix(mp$vcov)) * L), 0))
  dfs <- vapply(seq_len(nrow(L)), function(j) as.numeric(inf$df(L[j, , drop = FALSE], terms[[j]])), 1)
  est[!ok] <- se[!ok] <- NA
  if (!is.null(health)) {
    sa <- pm_separated_apply(L, health, est, se)
    est <- sa$est
    se <- sa$se
  }
  data.frame(term = rownames(L), pm_wald_cols(est, se, dfs, level), estimable = ok, stringsAsFactors = FALSE,
             row.names = NULL)
}

## The coefficient table of a fitted equation (type = "fitted"): the model's coefficients with their SEs and df.
pm_eq_fitted_coefs <- function(model, parts, conf_level, df_method, vcov_adjust, vcov_adjust_default) {
  if (isTRUE(parts$kind %in% c("ordinal", "multinom"))) return(pm_eq_cat_coefs(model, parts, conf_level))
  if (inherits(model, "semireg")) return(pm_eq_sr_coefs(model, parts, conf_level))
  if (!is.null(parts$bayes)) return(pm_eq_bayes_coefs(parts, conf_level))
  inf <- pm_inference(pm_means_model(model), df_method, vcov_adjust, vcov_adjust_default, NULL)
  b <- inf$mp$coef
  L <- diag(length(b))
  dimnames(L) <- list(names(b), names(b))
  asg <- attr(parts$X, "assign")
  tl <- attr(parts$terms, "term.labels")
  j <- match(names(b), colnames(parts$X))
  terms <- lapply(j, function(k) if (is.na(k) || is.null(asg) || asg[k] == 0) "(Intercept)" else tl[asg[k]])
  if (length(parts$smooths) || length(parts$random) && inherits(model, "gam")) {  # (gam: parametric part only)
    keep <- !is.na(j)
    L <- L[keep, , drop = FALSE]
    terms <- terms[keep]
  }
  d <- pm_eq_coef_rows(inf, L, terms, pm_conf_alpha(conf_level), rep(TRUE, nrow(L)),
                       tryCatch(pm_fit_health(model), error = function(e) NULL))
  list(coefficients = d, settings = list(level = pm_conf_alpha(conf_level), df_method = inf$label))
}
