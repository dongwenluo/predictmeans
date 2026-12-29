## pm_equation() of dwreml fits: random terms and residuals of any variance structure. A term is a direct product of
## one covariance matrix per factor, u ~ N(0, sigma^2 Sigma_A (x) Sigma_B); which matrix is read from the fit's G.param
## and R.param, as in varcomp() (R/varcomp-dwreml.R), never from parameter names.
##  * independent effects (one variance, or a variance per level: diag(), at()) keep the scalar form of the other
##    classes, u_jk ~ N(0, sigma^2_j);
##  * anything else is written with the vector of the effects, and a sentence on each matrix;
##  * str(~ id + id:x, ~ us(2):id(n)) is lmer's (x | id): random intercepts and slopes, one covariance matrix.

## What each variance model of one factor is: 'cor' its correlations are parameters rho (else a general matrix), 'name'
## of the matrix, 'text' its elements. In 'text' the correlation parameter stands for %r.
pm_dw_eq_models <- list(
  ar1 = list(cor = TRUE, name = "AR(1)", text = "between levels r and s, in the order of the levels"),
  sar = list(cor = TRUE, name = "SAR(1)", text = "simultaneous autoregression (competition)"),
  ear = list(cor = TRUE, name = "EAR(1)", text = "simultaneous autoregression with correlated errors (competition)"),
  cor = list(cor = TRUE, name = "uniform", text = "between any two levels"),
  corg = list(cor = TRUE, name = "general", text = "one for each pair of levels"),
  toep = list(cor = TRUE, name = "Toeplitz", text = "between levels r and s, one for each distance in their order"),
  us = list(cor = FALSE, name = "unstructured"), chol = list(cor = FALSE, name = "unstructured"),
  ante = list(cor = FALSE, name = "antedependence"), rr = list(cor = FALSE), vm = list(cor = FALSE))

## The factors of one entry of G.param or R.param: name, model without its variance part ('base'), 'v' ("v": one
## variance, "h": one per level, "": none), its levels and the places of its parameters.
pm_dw_eq_factors <- function(L, nm) {
  lapply(L[names(L) != "variance"], function(z) {
    model <- unname(z$model)
    base <- switch(model, idv = , id0 = , ide = "id", idh = "diag", sub("[vh]$", "", model))
    if (!base %in% c("id", "diag", "at", names(pm_dw_eq_models))) {
      stop("pm_equation() does not write the variance model ", model, "() of dwreml yet.", call. = FALSE)
    }
    par <- match(names(z$initial)[!is.na(z$initial)], nm)
    list(factor = names(z$model), base = base, model = model, levels = z$levels, par = par[!is.na(par)],
         v = if (base == "diag") "h" else if (model %in% c("idv", paste0(base, "v")) && base != "id0") "v" else
           if (model == paste0(base, "h")) "h" else "",
         k = z$argv)
  })
}

## A random term as a part of pm_eq_parts(): the factors that index its effects (observations: units), a covariate as
## the effect, and 'struct', the matrices of its covariance.
pm_dw_eq_random <- function(m, tm, L, data) {
  nm <- names(m$vparameters)
  x <- replace(unname(m$vparameters), pm_dw_at_bound(m) & m$vparameters.type == "V", 0)
  s2 <- pm_dw_s2(m)
  f <- unname(pm_dw_eq_factors(L, nm))
  if (length(tm$parts) > 1) return(pm_dw_eq_str(tm, f, x, s2, data))
  cov <- vapply(f, function(z) z$base == "id" && !z$factor %in% "units" && is.numeric(data[[z$factor]]) &&
                  length(z$levels) <= 1, NA)
  effects <- vapply(f[cov], `[[`, "", "factor")
  f <- f[!cov]
  at <- vapply(f, function(z) z$base == "at", NA)
  if (length(effects) > 1) stop("pm_equation() writes random slopes of one covariate; '", tm$term, "' has two.",
                                call. = FALSE)
  units <- vapply(f, function(z) z$factor == "units", NA)
  bad <- setdiff(vapply(f[!units], `[[`, "", "factor"), names(data))
  if (length(bad)) stop("pm_equation() needs the factors of the random terms in the data; '", bad[1], "' is not.",
                        call. = FALSE)
  if (any(at)) f[at] <- lapply(f[at], function(z) {
    z$levels <- levels(factor(data[[z$factor]]))[as.integer(z$levels)] %||% z$levels
    z
  })
  list(term = tm$term, name = tm$name, mats = f, at = at, units = any(units), effects = c(effects, "(Intercept)")[1],
       var = if (length(tm$var)) x[tm$var] * s2, x = x, s2 = s2)
}

## str(): the joint covariance of (intercept, slopes) of one factor, as lme4's random terms
pm_dw_eq_str <- function(tm, f, x, s2, data) {
  a <- f[[1]]
  lab <- tm$labels
  if (length(f) < 2 || lab[1] != "(Intercept)" || length(a$levels) != length(lab) || !tm$name %in% names(data) ||
      !all(lab[-1] %in% names(data))) {
    stop("pm_equation() writes str() terms of random intercepts and slopes, str(~ id + id:x, ~ us(2):id(n)); not '",
         tm$term, "'.", call. = FALSE)
  }
  pm_eq_check_effects(lab, data, tm$name)
  p <- length(lab)
  R <- diag(p)
  v <- x[a$par]
  V <- switch(a$base,
    us = , chol = , ante = , rr = pm_dw_vc_matrix(a$base, v, p),
    diag = , id = diag(rep_len(v, p), p),
    cor = , corg = {
      q <- if (a$base == "cor") 1 else p * (p - 1)/2
      R[upper.tri(R)] <- v[seq_len(q)]
      R[lower.tri(R)] <- t(R)[lower.tri(R)]
      sd <- sqrt(rep_len(if (nzchar(a$v)) v[-seq_len(q)] else x[tm$var], p))
      R * outer(sd, sd)
    },
    stop("pm_equation() does not write str() with ", a$model, "() yet.", call. = FALSE)) * s2
  cov <- switch(a$base, diag = "independent", id = "identity",
                cor = if (a$v == "h") "heterogeneous compound symmetry" else "compound symmetry", "unstructured")
  pm_eq_random(tm$name, tm$name, lab, cov, V)
}

## The terms at(Site, A):Rep, at(Site, B):Rep, ... as one term with a variance per level of Site (none: no effect)
pm_dw_eq_merge_at <- function(r) {
  key <- vapply(r, function(t) {
    if (is.null(t$at) || !any(t$at)) return("")
    paste(c(t$effects, vapply(t$mats, function(z) paste(z$factor, z$base), "")), collapse = ":")
  }, "")
  out <- list()
  for (i in seq_along(r)) {
    same <- if (nzchar(key[i])) which(key == key[i]) else i
    if (same[1] < i) next
    t <- r[[i]]
    if (nzchar(key[i])) {
      a <- which(t$at)[1]
      if (sum(t$at) > 1 || any(vapply(t$mats, function(z) length(z$par) > 0, NA))) {
        stop("pm_equation() writes at() terms with one variance per level; not '", t$term, "'.", call. = FALSE)
      }
      z <- t$mats[[a]]
      z$levels <- vapply(r[same], function(u) u$mats[[a]]$levels, "")
      z$base <- "diag"
      z$v <- "h"
      t$mats[[a]] <- z
      t$name <- paste(vapply(t$mats, `[[`, "", "factor"), collapse = ":")
      t$values <- vapply(r[same], `[[`, 1, "var")
      t$var <- NULL
    }
    out <- c(out, list(t))
  }
  out
}

## The covariance matrix of one factor of a direct product: its symbol (node) and a sentence on it (where). 'sect': the
## index of a section of the residual, whose parameters are its own.
pm_dw_eq_matrix <- function(z, sect = "") {
  d <- pm_dw_eq_models[[z$base]]
  of <- paste0(" of ", z$factor)
  if (z$base %in% c("id", "at")) return(list(node = pm_eq_mat("I", z$factor)))
  # (its variances or covariances are those of the section too; a correlation matrix has it at its rho)
  S <- pm_eq_mat(switch(z$base, rr = "Lambda", vm = "K", diag = "D", "Sigma"), z$sub,
                 idx = if (nzchar(z$v) || z$base %in% c("us", "chol", "ante", "corg", "diag")) sect else "")
  own <- switch(z$v, h = "a variance for each level", v = "one variance", "")
  rho <- pm_eq_sym("rho", z$sub, sup = if (z$base == "ar1") "|r - s|" else "", subtext = TRUE,
                   idx = if (z$base == "toep") "|r - s|" else sect)
  where <- switch(z$base,
    rr = list(paste0(": the loadings of the levels", of, " on ", length(z$levels), " factor",
                     if (length(z$levels) > 1) "s", ".")),
    vm = list(paste0(": the known relationship (covariance) matrix", of, ", given to vm().")),
    diag = list(paste0(": a diagonal matrix, a variance for each level", of, ".")),
    if (d$cor) c(list(if (!nzchar(own)) paste0(": the ", d$name, " correlation matrix", of) else
                   paste0(": the covariance matrix", of, ": ", own, ", and ", d$name, " correlations")),
                 if (z$base %in% c("ar1", "cor", "toep")) list(": ", rho, " ") else list(", "), list(d$text, ".")) else
      list(paste0(": the ", d$name, " covariance matrix", of, ".")))
  node <- if (z$base == "rr") pm_eq_prod(S, pm_eq_mat("Lambda", z$sub, hat = "t")) else
    if (isTRUE(d$cor) && z$base != "corg") {
      pm_eq_smooth(S, list(pm_eq_sym("rho", z$sub, subtext = TRUE, idx = sect)), "")
    } else S
  list(node = node, where = c(list(S), where))
}

## One random term: its lines and sentences. syms: the scalar symbol; sub1(v): the index of factor v
pm_eq_struct_random <- function(r, sym, vec, index) {
  s <- r$struct
  f <- s$mats
  diagonal <- vapply(f, function(z) z$base %in% c("id", "diag"), NA)
  zero <- pm_eq_num(0)
  s2 <- pm_eq_sym("sigma", r$group, sup = "2", subtext = TRUE)
  if (all(diagonal)) {
    by <- Filter(function(z) z$base == "diag", f)
    if (length(by)) s2 <- pm_eq_sym("sigma", r$group, sup = "2", subtext = TRUE,
                                    idx = paste(index[vapply(by, `[[`, "", "factor")], collapse = ""))
    miss <- if (length(by) == 1) setdiff(s$all, by[[1]]$levels)
    note <- paste0(": a variance for each level of ", paste(vapply(by, `[[`, "", "factor"), collapse = " and "),
                   if (length(miss)) paste0(" (no such effects at ", paste(miss, collapse = ", "), ")"), ".")
    return(list(line = pm_eq_line(sym, list(pm_eq_term(pm_eq_dist("N", list(zero, s2)))), "~"),
                where = if (length(by)) list(list(s2, note))))
  }
  m <- lapply(f, pm_dw_eq_matrix)
  fac <- vapply(f, `[[`, "", "factor")
  list(line = pm_dw_eq_normal(vec, if (s$one) s2, m),
       where = c(list(list(vec, ": the vector of the effects ", sym, pm_dw_eq_order(fac), ".")), pm_dw_eq_where(m)))
}
## vec ~ N(0, s2 M1 (x) M2 ...) of the matrices 'm' of pm_dw_eq_matrix(), and their sentences; 'after' the line's end
pm_dw_eq_normal <- function(vec, s2, m, after = NULL) {
  K <- pm_eq_kron(lapply(m, `[[`, "node"))
  d <- pm_eq_dist("N", list(pm_eq_num(0), if (is.null(s2)) K else pm_eq_prod(s2, K)))
  pm_eq_line(vec, list(do.call(pm_eq_term, c(list(d), after))), "~")
}
pm_dw_eq_where <- function(m) Filter(Negate(is.null), lapply(m, `[[`, "where"))

## The residual of the fit: 'sections' of dsum() (one without it), each its factors, overall variance and values
pm_dw_eq_residual <- function(m, tm) {
  nm <- names(m$vparameters)
  x <- unname(m$vparameters)
  s2 <- pm_dw_s2(m)
  R <- m$R.param
  if (!pm_dw_has_s2(m) && pm_dw_known_s2(m)) s2 <- m$sigma2
  s <- lapply(seq_along(R), function(i) {
    f <- unname(pm_dw_eq_factors(R[[i]], nm))
    own <- vapply(f, function(z) nzchar(z$v) || z$base %in% c("us", "chol", "ante", "rr"), NA)
    one <- length(tm[[i]]$var) > 0
    # (idv(units), ar1v(Row): the variance in front of the product)
    v <- which(vapply(f, function(z) z$v == "v", NA))
    if (length(v)) {
      q <- f[[v[1]]]$par
      q <- q[m$vparameters.type[q] == "V"]
      f[[v[1]]]$par <- setdiff(f[[v[1]]]$par, q)
      f[[v[1]]]$v <- ""
      own[v[1]] <- FALSE
    }
    list(name = names(R)[i], mats = f, one = !any(own),
         var = if (!any(own)) prod(x[c(tm[[i]]$var, if (length(v)) q)]) * s2)
  })
  by <- if (length(s) > 1) sub("!scale$", "", names(R[[1]]$variance$model))
  list(sections = s, by = by, plain = all(vapply(s, function(z) all(vapply(z$mats, `[[`, "", "base") == "id"), NA)))
}

## The lines and sentences of the residuals; sub: the subscript of an observation
pm_eq_struct_resid <- function(r, sub, random) {
  sect <- if (length(r$by)) "s"
  e <- pm_eq_sym("epsilon", sub)
  s2 <- pm_eq_sym("sigma", sect %||% "", sup = "2")
  where <- if (length(sect)) list(list(pm_eq_sym("s"), paste0(": the level of ", r$by, " of the observation (",
    pm_dw_eq_list(vapply(r$sections, `[[`, "", "name")), "); errors of different levels are independent.")))
  indep <- if (random) "; random effects and errors are independent"
  if (r$plain) {
    return(list(lines = list(pm_eq_line(e, list(pm_eq_term(pm_eq_dist("N", list(pm_eq_num(0), s2)))), "~")),
                where = c(list(list(e, ": independent errors", if (length(sect)) paste0(
                  " with a variance for each level of ", r$by), paste0(indep, "."))), where)))
  }
  vec <- pm_eq_mat("epsilon", sect %||% "")
  sig <- vapply(r$sections, function(s) paste(s$one, paste(vapply(s$mats, function(z) paste(z$factor, z$model), ""),
                                                          collapse = ":")), "")
  groups <- split(seq_along(sig), factor(sig, unique(sig)))
  seen <- character(0)
  part <- lapply(groups, function(i) {
    s <- r$sections[[i[1]]]
    mm <- lapply(s$mats, function(z) pm_dw_eq_matrix(z, sect %||% ""))
    only <- if (length(groups) > 1) list(pm_eq_txt(paste0(" for s = ", pm_dw_eq_list(vapply(r$sections[i], `[[`, "",
                                                                                            "name")))))
    list(line = pm_dw_eq_normal(vec, if (s$one) s2, mm, only), where = pm_dw_eq_where(mm),
      order = vapply(s$mats, `[[`, "", "factor"),
      product = sum(vapply(s$mats, function(z) isTRUE(pm_dw_eq_models[[z$base]]$cor), NA)) > 1)
  })
  o <- part[[1]]$order
  w <- unlist(lapply(part, `[[`, "where"), FALSE)
  same <- function(z) lapply(z, function(n) if (is.list(n)) n[c("k", "name", "sub")] else n)
  w <- unname(w[!duplicated(lapply(w, same))])
  list(lines = unname(lapply(part, `[[`, "line")),
       where = c(list(list(vec, ": the vector of the errors ", e, if (length(sect)) paste0(" of level s of ", r$by),
                           pm_dw_eq_order(o), paste0(indep, "."))), where, w,
                 if (any(vapply(part, `[[`, NA, "product"))) list(list(paste0(
                   "The correlation of two errors is the product of those of their levels of ",
                   paste(o, collapse = " and "), " (separable).")))))
}
## The order of the elements of a vector: the last factor changes fastest
pm_dw_eq_order <- function(f) if (length(f) > 1) paste0(" (", f[length(f)], " within ", paste(f[-length(f)],
                                                                                              collapse = " and "), ")")
pm_dw_eq_list <- function(l) paste(if (length(l) > 6) c(l[1:5], "...", l[length(l)]) else l, collapse = ", ")

## The estimated parameters of a structure as lines: variances and correlations; of a matrix of more than 5 levels, and
## of the loadings, only where to find them (notes). s: a random term or a section of the residual
pm_dw_eq_values <- function(s, x, s2, group, type, sect = "") {
  line <- function(sym, sub, v, sup = "") {
    pm_eq_line(pm_eq_sym(sym, sub, hat = TRUE, sup = sup, subtext = TRUE), list(pm_eq_term(pm_eq_num(v))))
  }
  tag <- function(l) paste0(c(group[nzchar(group)], l), collapse = if (nzchar(group)) ": " else "")
  out <- if (!is.null(s$var)) list(line("sigma", tag(NULL), s$var, "2")) else list()
  notes <- NULL
  if (!is.null(s$values)) out <- c(out, lapply(seq_along(s$values), function(i) {
    line("sigma", tag(s$mats[[which(vapply(s$mats, `[[`, "", "base") == "diag")]]$levels[i]), s$values[i], "2")
  }))
  for (z in s$mats) if (length(z$par)) {
    lev <- z$levels
    first <- if (nzchar(group)) "" else paste0(z$factor, " ")             # (errors: "Age 8")
    if (z$base == "rr") {
      notes <- c(notes, paste0("The loadings of ", s$name, " are given by pm_fa() (principal axes), its variances and ",
                               "covariances by varcomp()."))
      next
    }
    if (z$base %in% c("us", "chol", "ante")) {
      V <- if (is.null(z$V)) pm_dw_vc_matrix(z$base, x[z$par], length(lev)) * s2 else z$V
      sd <- sqrt(diag(V))
      out <- c(out, lapply(seq_along(lev), function(i) line("sigma", tag(paste0(first, lev[i])), V[i, i], "2")))
      if (length(lev) <= 5) {
        for (b in seq_len(length(lev) - 1)) for (a in (b + 1):length(lev)) {
          out <- c(out, list(line("rho", tag(paste0(first, lev[b], ", ", lev[a])), V[a, b]/(sd[a] * sd[b]))))
        }
      } else notes <- c(notes, paste0("The covariances of ", s$name, " (", length(lev), " levels of ", z$factor,
                                      ") are given by varcomp()."))
      next
    }
    V <- z$par[type[z$par] == "V"]
    r <- setdiff(z$par, V)
    out <- c(out, lapply(seq_along(V), function(i) {
      line("sigma", tag(if (length(V) > 1) paste0(first, lev[i])), x[V[i]] * s2, "2")
    }))
    if (z$base == "corg") {
      ij <- which(upper.tri(diag(length(lev))), arr.ind = TRUE)
      if (length(lev) <= 5) {
        out <- c(out, lapply(seq_along(r), function(i) {
          line("rho", tag(paste0(first, lev[ij[i, 1]], ", ", lev[ij[i, 2]])), x[r[i]])
        }))
      } else notes <- c(notes, paste0("The correlations of ", s$name, " are given by varcomp()."))
    } else {
      out <- c(out, lapply(seq_along(r), function(i) line("rho", paste0(z$sub, if (nzchar(sect)) paste0(", ", sect),
                                                                       if (length(r) > 1) paste0(", ", i)), x[r[i]])))
    }
  }
  list(lines = out, notes = notes)
}

#' @exportS3Method NULL
pm_eq_parts.dwreml <- function(model, ...) {
  p <- pm_dw_parts(model)
  base <- pm_dw_base(model)
  tm <- pm_dw_vc_terms(model)
  data <- base$data
  type <- model$vparameters.type
  r <- lapply(seq_along(tm$G), function(i) pm_dw_eq_random(model, tm$G[[i]], model$G.param[[i]], data))
  r <- pm_dw_eq_merge_at(r)
  res <- pm_dw_eq_residual(model, tm$R)
  # the subscript of a matrix is its factor; with its term where a factor has matrices in several terms
  key <- function(z, sect = NULL) if (!z$base %in% c("id", "at", "diag")) z$factor
  all <- c(unlist(lapply(r, function(t) lapply(t$mats, key))),
           unique(unlist(lapply(res$sections, function(s) lapply(s$mats, key)))))
  twice <- all[duplicated(all)]
  mark <- function(f, name) lapply(f, function(z) {
    z$sub <- if (z$factor %in% twice) paste0(z$factor, "; ", name) else z$factor
    z
  })
  notes <- NULL
  # a term is named by its factors (as in varcomp() where two terms have the same)
  factors <- function(t) vapply(t$mats, `[[`, "", "factor")
  short <- vapply(r, function(t) if (is.null(t$mats)) t$group else paste(factors(t), collapse = ":"), "")
  random <- lapply(seq_along(r), function(k) {
    t <- r[[k]]
    if (is.null(t$mats)) return(t)                                                            # (str(): as lme4's)
    t$mats <- mark(t$mats, t$name)
    diagonal <- all(vapply(t$mats, function(z) z$base == "id", NA))
    group <- if (short[k] %in% short[-k]) t$name else short[k]
    fac <- factors(t)
    if (length(t$var) && any(vapply(t$mats, function(z) z$base == "rr", NA))) t$var <- NULL
    v <- pm_dw_eq_values(t, t$x, t$s2, group, type)
    notes <<- c(notes, v$notes)
    t$one <- length(t$var) > 0 || any(vapply(t$mats, `[[`, "", "v") == "v")
    t$all <- if (any(t$at)) levels(factor(data[[fac[t$at][1]]]))
    # (ar1v(Row): the variance in front of the product)
    t$mats <- lapply(t$mats, function(z) if (z$v == "v") replace(z, "v", "") else z)
    list(group = group, by = short[k], factors = setdiff(fac, "units"), obs = t$units, effects = t$effects,
         cov = if (diagonal && t$effects == "(Intercept)") "single" else "structured", struct = t, fitted = v$lines)
  })
  one <- length(res$sections) == 1
  res$sections <- lapply(res$sections, function(s) {
    s$mats <- mark(s$mats, "errors")
    s$name2 <- s$name
    s$name <- "the errors"
    v <- pm_dw_eq_values(s, unname(model$vparameters), pm_dw_s2(model), if (one) "" else s$name2, type,
                         if (one) "" else s$name2)
    notes <<- c(notes, v$notes)
    s$name <- s$name2
    s$fitted <- v$lines
    s
  })
  list(response = pm_eq_response(base$terms), family = NULL, fixed = pm_eq_fixed(base$terms, base$frame),
       offsets = character(0), weights = NULL, random = random,
       data = cbind(base$frame, data[setdiff(names(data), names(base$frame))]),
       levels_random = pm_eq_random_levels(random, data), terms = base$terms, coef = p$coef, X = base$X,
       contrasts = pm_contrasts(model), sigma = NULL, residual = list(struct = res), mixed = length(random) > 0,
       fitted_notes = unique(notes))
}
