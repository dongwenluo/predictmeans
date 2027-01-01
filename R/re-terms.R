## Random-effect terms of a fitted lmer/glmer or glmmTMB model (conditional
## model), in the column order of Z. For each term: the grouping factor, the
## names of its components (e.g. "(Intercept)", "Days"), its number of levels,
## its covariance matrix (from VarCorr()) and its columns in Z. Within a term
## the columns run by level, then component, so component k of a term with nc
## components is every nc-th column.
pm_re_terms <- function(model) {
  if (inherits(model, "glmmTMB")) {
    vc <- VarCorr(model)$cond
    rs <- model$modelInfo$reStruc$condReStruc
    nl <- vapply(rs, function(r) as.numeric(r$blockReps), numeric(1))
    groups <- trimws(sub(".*\\|", "", names(rs)))
  } else {
    vc <- pm_mer_varcorr(model)
    cnms <- getME(model, "cnms")
    nl <- diff(getME(model, "Gp")) / lengths(cnms)
    groups <- names(cnms)
  }
  start <- 0
  out <- vector("list", length(vc))
  for (j in seq_along(vc)) {
    v <- vc[[j]]
    v <- matrix(as.numeric(v), nrow(v), dimnames = list(rownames(v), colnames(v)))
    q <- nl[j] * nrow(v)
    out[[j]] <- list(group = groups[j], comps = rownames(v), nl = nl[j], vcov = v,
                     cols = start + seq_len(q))
    start <- start + q
  }
  out
}

## The mean square of the Z column(s) of each random-effect component, named "group.component" as in varcomp(): the
## variance of a slope has the units y^2/x^2, so it is compared with the other variances as variance x mean square,
## its share of the variance of an observation (1 for intercepts). 'terms' of pm_re_terms(); NULL when unknown.
## Attribute "ref": the residual variance, what pm_var_zero() measures a share against (linear mixed models; with a
## dispersion model in glmmTMB the mean over the rows, with dispformula = ~0 none).
pm_re_ms <- function(model, terms = NULL) {
  ms <- pm_re_ms_cols(model, terms)
  if (is.null(ms)) return(NULL)
  linear <- inherits(model, "lme") || methods::is(model, "lmerMod") ||
    (inherits(model, "glmmTMB") && stats::family(model)$family == "gaussian" &&
       stats::family(model)$link == "identity")
  structure(ms, ref = if (linear && inherits(model, "glmmTMB")) pm_working_ref(model) else if (linear)
    tryCatch(stats::sigma(model)^2, error = function(e) NULL))
}

## The variance of the working response of a glmmTMB or glmer fit, as the mean information of a row; NULL when unknown.
pm_working_ref <- function(model) {
  v <- tryCatch(if (inherits(model, "glmmTMB")) pm_tmb_moments(model)$resvar else pm_working(model)$resvar,
                error = function(e) NULL)
  if (!is.null(v)) 1 / mean(1 / v)
}

pm_re_ms_cols <- function(model, terms) {
  tryCatch({
    if (inherits(model, "lme")) {
      dat <- pm_get_data(model)
      rs <- model$modelStruct$reStruct
      return(unlist(lapply(names(rs), function(g) {
        Z <- pm_nlme_re_design(rs[[g]], dat)
        stats::setNames(colMeans(Z^2), paste(g, colnames(Z), sep = "."))
      })))
    }
    if (is.null(terms)) terms <- pm_re_terms(model)
    Z <- lme4::getME(model, "Z")
    ss <- Matrix::colSums(Z^2) / nrow(Z)
    unlist(lapply(terms, function(tm) {
      nc <- length(tm$comps)
      x <- stats::setNames(rowSums(matrix(ss[tm$cols], nrow = nc)), paste(tm$group, tm$comps, sep = "."))
      # (one variance for all components: "group.var" of varcomp())
      c(x, if (nc > 1) stats::setNames(sum(x), paste0(tm$group, ".var")))
    }))
  }, error = function(e) NULL)
}

## The mean squares of the components 'nm' ("group.component"), 1 where not known.
pm_re_ms_of <- function(ms, nm) {
  out <- if (is.null(ms)) rep(NA_real_, length(nm)) else unname(ms[match(nm, names(ms))])
  replace(out, !is.finite(out) | out <= 0, 1)
}

## Is a variance zero? The one rule: its share of the variance of an observation (variance x pm_re_ms()) is at most
## 1e-6 of the residual variance 'ref'. An optimiser stops a little above a bound (nlme never reaches it), and so small
## a variance cannot be told from 0 (with 10 groups of 10,000 rows its SE is 45 times larger). Never against the largest
## variance where 'ref' is known: animals of SD 1500 would make a residual SD of 1 zero. No 'ref' (generalised
## models): the largest, on the link scale.
pm_var_zero <- function(share, ref = NULL) {
  if (!(length(ref) == 1 && is.finite(ref) && ref > 0)) ref <- max(c(share, 1e-300), na.rm = TRUE)
  is.finite(share) & share >= 0 & share <= 1e-6 * ref
}

## Which variances 'v' of the components 'nm' ("group.component") of a fit are zero, for functions that show random
## effects: pm_var_zero(), for lmer fits also pm_re_zero(). The residual variance of a generalised fit is that of its
## working response, on the link scale (R/working.R), at most 1 on a log or logit scale: with counts of millions or a
## Gamma mean of 3000 +- 1 it is small, and so are real random effects. Families without one: 1 on such a scale, else
## beside the largest.
## 'ms': pm_re_ms() of the fit, or its equivalent for other classes.
pm_ranef_zero <- function(model, nm, v, ms = pm_re_ms(model)) {
  ref <- attr(ms, "ref")
  if (is.null(ref) && inherits(model, c("glmerMod", "glmmTMB"))) {
    ref <- pm_working_ref(model)
    if (pm_health_scale_free(pm_health_link(model))) ref <- min(ref, 1)
  }
  zero <- pm_var_zero(v * pm_re_ms_of(ms, nm), ref)
  if (methods::is(model, "lmerMod")) zero <- zero | nm %in% names(which(pm_re_zero(model)))
  zero
}

## The components ("group.component") of an lme4, glmmTMB or lme fit whose variance is zero by that rule
pm_ranef_zero_names <- function(model) {
  v <- if (inherits(model, "lme")) {
    rs <- model$modelStruct$reStruct
    unlist(lapply(names(rs), function(g) {
      d <- diag(as.matrix(nlme::pdMatrix(rs[[g]]))) * model$sigma^2
      stats::setNames(d, paste(g, nlme::Names(rs[[g]]), sep = "."))
    }))
  } else if (inherits(model, c("merMod", "glmmTMB"))) {
    unlist(lapply(pm_re_terms(model), function(tm) {
      stats::setNames(diag(tm$vcov), paste(tm$group, tm$comps, sep = "."))
    }))
  }
  if (length(v)) names(v)[pm_ranef_zero(model, names(v), v)]
}

## Per parameter of an lme4 fit (pm_mer_par(): its theta, unless a term is cs() or ar1()): the SDs relative to the
## residual SD, given the components before, as SDs of an observation (x root mean square of the Z columns). NA for the
## elements off the diagonal of a "us" term. For a correlation: what is left of the term's SD at its bound, x
## sqrt(distance to the bound).
pm_theta_sd <- function(model, cov = pm_mer_cov(model)) {
  par <- pm_mer_par(model, cov)
  cnms <- lme4::getME(model, "cnms")
  ms <- pm_re_ms(model)
  out <- rep(NA_real_, length(par))
  for (k in seq_along(cov)) {
    tm <- cov[[k]]
    m <- pm_re_ms_of(ms, paste(names(cnms)[k], cnms[[k]], sep = "."))
    if (tm$code == "us") {
      i <- tm$par[cumsum(c(1, tm$nc:1))[seq_len(tm$nc)]]
      out[i] <- par[i] * sqrt(m)
    } else {
      sd <- unique(tm$sd)
      out[sd] <- par[sd] * sqrt(as.vector(rowsum(m, tm$sd)))
      if (!is.null(tm$rho)) {
        out[tm$rho] <- sqrt(sum(par[tm$sd]^2 * m) * max(min(par[tm$rho] - tm$lower, 1 - par[tm$rho]), 0))
      }
    }
  }
  out
}

## Which variances of an lmer or semireg fit are zero? The one rule for Kenward-Roger, varcomp(), the BLUPs, the
## straight smooths and the advice: pm_var_zero(), and above its limit the fit's own criterion (REML or ML). lme4's
## default optimiser can stop short of 0 (14 of 2,378 random fits, at up to 1e-4 of the residual variance): such a
## variance counted as estimated, and Kenward-Roger gave 9 df where 51 are right. So a variance of at most 1e-3 of the
## residual one is zero too when the criterion with it at 0 is at least as good. lme4 makes this comparison itself, but
## only for SDs below 1e-5 (boundary.tol of lmerControl()). (lme() stops within 1e-6: none of 348 zero variances was
## missed.)
## 'share': the variances relative to the residual one (as pm_var_zero()); 'par': lme4's parameters; 'at0(par, i)': them
## with variance i at 0 (a correlation at its bound).
pm_lmm_zero <- function(model, share, par, at0) {
  zero <- pm_var_zero(share, 1)
  try <- which(!zero & share <= 1e-3)
  if (!length(try) || !methods::is(model, "lmerMod")) return(zero)
  better <- tryCatch({
    f <- if (methods::is(model, "semerMod")) pm_sr_devfun(model) else pm_lmm_devfun(model)
    d <- vapply(try, function(i) f(at0(par, i)), numeric(1))
    d <= f(par)                                         # (last: a stored function is left at the fit)
  }, error = function(e) FALSE)
  replace(zero, try, better %in% TRUE)
}

## Per parameter of an lme4 fit (pm_mer_par()): an SD at 0 given the components before, so also a correlation of +-1 (a
## singular fit). FALSE off the diagonal of a "us" term.
pm_theta_zero <- function(model) {
  cov <- pm_mer_cov(model)
  bound <- numeric(sum(lengths(lapply(cov, `[[`, "par"))))
  par <- pm_mer_par(model, cov)
  for (tm in cov) if (!is.null(tm$rho)) bound[tm$rho] <- if (par[tm$rho] - tm$lower < 1 - par[tm$rho]) tm$lower else 1
  pm_lmm_zero(model, pm_theta_sd(model, cov)^2, par, function(par, i) replace(par, i, bound[i]))
}

## Per component of an lmer or semireg fit, named "group.component" as pm_re_ms() and varcomp(): its variance is 0.
pm_re_zero <- function(model) {
  cov <- pm_mer_cov(model)
  cnms <- lme4::getME(model, "cnms")
  nm <- paste(rep(names(cnms), lengths(cnms)), unlist(cnms), sep = ".")
  v <- unlist(lapply(pm_mer_varcorr(model, cov), function(v) diag(as.matrix(v))), use.names = FALSE)
  share <- v * pm_re_ms_of(pm_re_ms(model), nm) / stats::sigma(model)^2
  # the parameters behind each component: its row of T, or its SD (one for all components with hom = TRUE, whose
  # shares then count together)
  sets <- unlist(lapply(cov, function(tm) {
    if (tm$code != "us") return(as.list(tm$sd))
    Tk <- matrix(0, tm$nc, tm$nc)
    Tk[lower.tri(Tk, diag = TRUE)] <- tm$par
    lapply(seq_len(tm$nc), function(i) Tk[i, seq_len(i)])
  }), recursive = FALSE)
  term <- rep(seq_along(cov), lengths(cnms))
  for (k in which(vapply(cov, function(tm) tm$nc > 1 && length(unique(tm$sd)) == 1, NA))) {
    share[term == k] <- sum(share[term == k])
  }
  stats::setNames(pm_lmm_zero(model, share, pm_mer_par(model, cov), function(par, i) replace(par, sets[[i]], 0)), nm)
}

## Did the search of a gaussian lme4 fit stop where the criterion (REML or ML) still falls? With a correlation of +-1 it
## can: a diagonal element of lme4's factor is 0 there, the elements below it have either sign for the same covariance
## matrix, and the search sees only one of them (39 of 603 random fits, all with a term of two or more components, up to
## 2.4 in the deviance; dev/sim-lmer-optimum.R). The exact first-order test: at an optimum no variance t w w' added to
## the covariance matrix G of a term lowers the criterion, so its derivative D by G has no negative eigenvalue. D is
## found from the directions e_i and e_i + e_j (matrices that stay covariance matrices), nc (nc + 1) / 2 evaluations per
## term. Every term is tested, not only one at its bound: close to it the criterion has a saddle point where one
## parameter at a time gains nothing (pm_par_gain()); of 1,275 semireg fits one stopped there, 0.15 short.
## 'f': the criterion by the parameters 'u' of pm_par_basis() (value 'd0'); 'terms' of pm_us_terms(). The best point
## along the steepest direction, as a start for a new search; NULL when nothing is gained.
pm_cov_descent <- function(f, u, terms, d0 = f(u)) {
  start <- NULL
  best <- d0 - 1e-4
  for (tm in terms) {
    p <- length(tm$one)
    low <- lower.tri(diag(p), diag = TRUE)
    L <- matrix(0, p, p)
    L[low] <- u[tm$par]
    G <- tcrossprod(L)
    add <- function(w, t) replace(u, tm$par, pm_chol_lower(G + t * tcrossprod(w))[low])
    slope <- function(k) (f(add(replace(numeric(p), k, 1), 1e-4)) - d0) / 1e-4
    D <- diag(vapply(seq_len(p), slope, numeric(1)), nrow = p)
    for (i in seq_len(p)) for (j in seq_len(i - 1)) D[i, j] <- D[j, i] <- (slope(c(i, j)) - D[i, i] - D[j, j]) / 2
    if (!all(is.finite(D))) next
    e <- eigen(D, symmetric = TRUE)
    if (e$values[p] >= 0) next
    for (t in c(1e-3, 1e-2, 1e-1)) {
      new <- add(e$vectors[, p], t)
      d <- f(new)
      if (is.finite(d) && d < best) {
        best <- d
        start <- new
      }
    }
  }
  start
}

## The random terms of an lme4 model for the search below, from 'cov' of pm_mer_cov(): 'par', where the factor of a
## covariance matrix is among the parameters; 'one', the relative SDs that add the residual SD to an observation; and
## 'base', which takes the factor in an orthonormal basis of the term's columns (mean square 1, mean products 0) to
## lme4's. (x | id) is the same model for any units and any origin of x, so the search must not see them: with x a year
## the intercept is the value at year 0, its SD 2,000 times the slope's and their correlation -0.99999. 'base' is lower
## triangular: with the mean products M = A A', A upper triangular, the factor A' L is lower triangular as L is, with
## the same bounds. Each SD of a diag(), cs() or ar1() term counts as a term of its own (its variance alone can grow).
pm_us_terms <- function(Zt, Gp, cnms, cov) {
  n <- ncol(Zt)
  ss <- Matrix::rowSums(Zt^2) / n
  terms <- lapply(seq_along(cnms), function(k) {
    tm <- cov[[k]]
    rows <- seq(Gp[k] + 1, Gp[k + 1])
    ms <- rowSums(matrix(ss[rows], nrow = tm$nc))
    one <- function(ms) 1 / sqrt(ifelse(ms > 0, ms, 1))
    if (tm$code == "us") {
      base <- if (tm$nc > 1) pm_term_base(Zt[rows, , drop = FALSE], tm$nc, one(ms)) else matrix(one(ms))
      return(list(list(par = tm$par, one = one(ms), base = base)))
    }
    lapply(unique(tm$sd), function(i) {
      list(par = i, one = one(sum(ms[tm$sd == i])), base = matrix(one(sum(ms[tm$sd == i]))))
    })
  })
  unlist(terms, recursive = FALSE)
}

## 'base' of a term with 'nc' components, 'Zt' its rows, 'one' its scales; only the scales when its columns are
## collinear.
pm_term_base <- function(Zt, nc, one) {
  z <- Matrix::summary(methods::as(Zt, "CsparseMatrix"))
  Z <- matrix(0, nc, ncol(Zt))                             # (one level per observation: its row of the term's columns)
  Z[cbind((z$i - 1) %% nc + 1, z$j)] <- z$x
  M <- tcrossprod(Z * one) / ncol(Zt)
  rev <- nc:1
  U <- tryCatch(chol(M[rev, rev]), error = function(e) NULL)
  if (is.null(U) || min(diag(U)) < 1e-7) return(diag(one))
  one * forwardsolve(t(t(U)[rev, rev]), diag(nc))
}

## lme4's parameters from those of the search: par = B u, 'u' the factors in the orthonormal bases of pm_us_terms()
## (a correlation is itself).
pm_par_basis <- function(terms, n) {
  B <- diag(n)
  for (tm in terms) {
    p <- length(tm$one)
    low <- which(lower.tri(diag(p), diag = TRUE))
    B[tm$par, tm$par] <- kronecker(diag(p), tm$base)[low, low]
  }
  B
}

## Do the random effects leave no residual variation? Then the criterion 'f' has no finite optimum: the search has come
## to SDs over 5e6 times the residual one (the squares differ by more than 1e13: rounding error), or over 1e5 times and
## lme4 cannot compute it when they are three times larger. A residual SD that is only small, 1e-6 beside random SDs of
## 1, has its optimum before that.
pm_no_residual <- function(f, u, terms) {
  at <- unlist(lapply(terms, `[[`, "par"))
  size <- sqrt(sum(u[at]^2))
  size > 5e6 || (size > 1e5 && !is.finite(f(replace(u, at, 3 * u[at]))))
}

## About how much the criterion 'f' (value 'd0') falls from 'par' to its optimum, one parameter at a time: the Newton
## step's gain g^2 / (2 h) from f a little to both sides (h: at least that of a flat criterion), or the fall itself next
## to a bound. 'size' (pm_theta_size()): the same in any units of a covariate, which lme4's search is not.
pm_par_gain <- function(f, par, d0, lower, upper, size) {
  sum(vapply(seq_along(par), function(i) {
    e <- 1e-3 * size[i]
    d <- vapply(par[i] + c(-e, e), function(v) if (v < lower[i] || v > upper[i]) NA_real_ else f(replace(par, i, v)),
                numeric(1)) - d0
    if (!all(is.finite(d))) return(max(0, -d[is.finite(d)]))
    ((d[2] - d[1]) / 2e-3)^2 / (2 * max(sum(d) / 1e-6, 1e-2))
  }, numeric(1)))
}

## Can lme4's search stop short with these terms? Only with two or more components in a term (a correlation), or a slope
## whose covariate has a root mean square not near 1 (2 of 2,289 fits with units 3 to 8 times off). Random intercepts,
## smooth blocks and other independent terms alone cost no evaluation.
pm_us_hard <- function(terms) any(vapply(terms, function(tm) length(tm$one) > 1 || abs(log2(tm$one)) > 1, NA))

## An lmer() fit that stopped short of its optimum: at a correlation of +-1 (pm_cov_descent()), or on the way there,
## mostly with a random slope whose covariate has very large or small units (pm_par_gain()). The log-likelihood of the
## fit and the one found by searching on in unit-free parameters, and the parameters there, rounded, as a start for
## lmer(); NULL when the fit is at its optimum, for a difference below 0.01 in the deviance (a tenth of an SE of a
## variance parameter) and for other classes (semireg() searches again itself: pm_sr_restart()).
pm_lmm_short <- function(model) {
  scaled <- attr(model, "pm_scaled")                     # (the user's fit: its logLik and the units of its start)
  if (!is.null(scaled)) model <- scaled
  if (!methods::is(model, "lmerMod") || methods::is(model, "semerMod")) return(NULL)
  tryCatch({
    g <- function(nm) lme4::getME(model, nm)
    cov <- pm_mer_cov(model)
    terms <- pm_us_terms(g("Zt"), g("Gp"), g("cnms"), cov)
    if (!pm_us_hard(terms)) return(NULL)
    f <- pm_lmm_search_devfun(function(X) pm_lmm_devfun(model, X), g("X"), lme4::isREML(model))
    found <- pm_lmm_search_on(f, pm_mer_par(model, cov), pm_mer_bounds(cov), terms)
    if (found$first - found$dev < 0.01) return(NULL)
    rho <- pm_mer_has_rho(cov)
    # as few digits as keep the optimum (three, but with x a year the parts of a random line nearly cancel)
    for (digits in c(if (!rho) 3, 5, 7, 10, 15)) {
      start <- signif(if (digits < 10) found$short else found$par, digits)
      for (tm in cov) if (!is.null(tm$rho)) start[tm$rho] <- min(max(start[tm$rho], tm$lower + 1e-4), 1 - 1e-4)
      best <- f(start)                                                # (the refit starts here, or stays: 'rho')
      if (is.finite(best) && best < found$dev + 2e-3) break
    }
    if (!is.finite(best) || found$first - best < 0.01) return(NULL)
    other <- !identical(model@optinfo$optimizer, "nloptwrap")          # (it can be a function)
    list(fit = -found$first / 2, best = -best / 2, start = start, reml = lme4::isREML(model), stay = rho,
         control = if (rho || other) pm_nlminb_control(model@call$control, rho))
  }, error = function(e) NULL)
}

## The 'control' of a refit that must stay near its start, from the user's own settings: lme4's nlminbwrap. For a fit by
## another optimiser than the default: "bobyqa" moves away from a start at the optimum and stops short again (20 of 614
## suggested calls, all with "bobyqa"). 'stay': no further search, for a cs() or ar1() term: one trial step to a
## correlation at its bound leaves lme4's fit with NaN coefficients, whatever the optimiser (49 to 118 of 680 short fits
## with a cs() term; none when only the start is evaluated).
pm_nlminb_control <- function(control, stay = FALSE) {
  opt <- if (stay) quote(list(iter.max = 0))                           # (not the settings of the other optimiser)
  own <- is.call(control) && identical(sub(".*::", "", deparse(control[[1]])[1]), "lmerControl")
  if (!is.null(control) && !own) {                                     # (a variable, control = my)
    if (is.null(opt)) opt <- quote(list())
    return(bquote(replace(.(control), c("optimizer", "optCtrl"), list("nlminbwrap", .(opt)))))
  }
  control <- if (own) match.call(lme4::lmerControl, control) else quote(lmerControl())
  control$optimizer <- "nlminbwrap"
  control$optCtrl <- opt
  control
}

## The search itself, from 'par': list(par, dev, first, short), 'short' being 'par' without its negligible parts (for
## printing). Without a gain it costs about three evaluations of the criterion 'f' per parameter. nlminb(): the first
## step of lme4's default optimiser is the distance to the bound, so next to a bound it hardly moves. 'bounds' of
## pm_mer_bounds(), 'terms' of pm_us_terms().
pm_lmm_search_on <- function(f, par, bounds, terms) {
  B <- pm_par_basis(terms, length(par))
  # (lme4 stops, or gives NaN, where there is nearly no residual variation or a correlation is at its bound)
  fu <- function(u) {
    d <- tryCatch(f(drop(B %*% u)), error = function(e) Inf)
    if (is.nan(d)) Inf else d
  }
  unit <- lapply(terms, function(tm) list(par = tm$par, one = rep(1, length(tm$one))))
  u <- forwardsolve(B, par)
  first <- dev <- f(par)
  at <- unlist(lapply(unit, `[[`, "par"))
  # (nlminb() can stop on the way to a very small residual variance, or to none: then on from three times the SDs while
  # that is better. Without a finite optimum the parameters stay as they were: a point on the way is none)
  for (i in 1:20) {
    size <- pm_par_size(u, unit)                                       # (again: it can have moved far)
    start <- if (dev < first) replace(u, at, 3 * u[at])
    if (is.null(start) || !(fu(start) < dev - 1e-4)) start <- pm_cov_descent(fu, u, unit, dev)
    if (is.null(start)) {
      if (!(pm_par_gain(fu, u, dev, bounds$lower, bounds$upper, size) > 1e-3)) break
      start <- u
    }
    o <- stats::nlminb(start / size, function(v) fu(v * size), lower = bounds$lower / size, upper = bounds$upper / size)
    now <- fu(start)
    if (now < o$objective) o <- list(par = start / size, objective = now)      # (it can end above its start)
    if (!(o$objective < dev - 1e-4)) break
    u <- o$par * size
    if (pm_no_residual(fu, u, unit)) return(list(par = par, dev = first, first = first, short = par))
    dev <- o$objective
  }
  short <- ifelse(abs(u) < 1e-4 * pm_par_size(u, unit), 0, u)
  list(par = drop(B %*% u), dev = dev, first = first, short = drop(B %*% short))
}

## The criterion for the search: 'make(X)' builds lme4's for a fixed-effects matrix. With nearly collinear columns (a
## date beside the intercept) its rounding errors, 1e-4 and more, stop a search far from the optimum: then the
## criterion of their orthonormal basis (pm_x_basis()), plus the constant by which REML differs between the two.
pm_lmm_search_devfun <- function(make, X, reml) {
  basis <- pm_x_basis(X)
  if (is.null(basis)) return(make(X))
  f <- make(basis$Q)
  add <- if (reml) 2 * as.numeric(determinant(basis$R)$modulus) else 0
  function(par) f(par) + add
}

## The deviance function (REML or ML) of a gaussian merMod fit from what the fit holds, no refit from its call: at
## its parameters pm_mer_par(). 'X': another basis of the fixed effects (pm_x_basis()). Copies: lme4 writes into theta
## and Lambdat.
pm_lmm_devfun <- function(model, X = NULL) {
  g <- function(nm) lme4::getME(model, nm)
  rt <- pm_re_parts(g)
  th <- rt$theta
  f <- lme4::mkLmerDevfun(model@frame, pm_own_X(if (is.null(X)) g("X") else X), rt, REML = lme4::isREML(model),
                          start = th)
  f(th)
  cov <- pm_mer_cov(model)
  if (!pm_mer_has_rho(cov)) return(f)
  e <- environment(f)
  pm_devfun_par(f, pm_mer_theta_fun(model, cov), e$pp, e$resp)
}

## The fixed-effects matrix for lme4's makers of deviance functions, in memory that stays where it is. lme4's C++ code
## keeps the address of X. After a change of its attributes R holds a large matrix as a "wrapper" around shared data
## (ALTREP), which it moves to a new address when the data are asked for again; the old memory is freed and used for
## something else, and the deviance function goes on with those numbers (2026-12-29, R 4.4: SEs of semipred() with
## unconditional = TRUE of 5.9 instead of 0.85, from the X of another fit). A sum is an ordinary matrix.
pm_own_X <- function(X) X + 0

## The random-effect pieces of a fit for lme4's makers of deviance functions, in memory of their own
pm_re_parts <- function(g) {
  Lt <- g("Lambdat")
  Lt@x <- Lt@x + 0
  list(Zt = g("Zt"), theta = g("theta") + 0, Lind = g("Lind"), Lambdat = Lt, lower = g("lower"), flist = g("flist"),
       cnms = g("cnms"), Gp = g("Gp"))
}

## The deviance function of a glmer fit from its own X and Z (weights and offset from its model frame): of (theta,
## beta), or of theta for nAGQ = 0
pm_glmm_devfun <- function(model) {
  g <- function(nm) lme4::getME(model, nm)
  rt <- pm_re_parts(g)
  nAGQ <- g("devcomp")$dims[["nAGQ"]]
  fr <- model@frame
  # (a copy: lme4 writes offset + X beta into the memory of the offset it is given, here the fit's own)
  if (!is.null(fr[["(offset)"]])) fr[["(offset)"]] <- fr[["(offset)"]] + 0
  f <- lme4::mkGlmerDevfun(fr, pm_own_X(g("X")), rt, family = stats::family(model), nAGQ = 0L)
  f(rt$theta)
  if (nAGQ > 0) lme4::updateGlmerDevfun(f, rt, nAGQ = nAGQ) else f
}

## The deviance function 'f' of theta as one of other parameters; its environment holds 'pp' and 'resp' as lme4's does.
pm_devfun_par <- function(f, theta, pp, resp) {
  force(pp)
  force(resp)
  function(par) f(theta(par))
}

## The size of each of lme4's parameters: of theta (the lower triangle of the relative factor T of each term, by
## column) the relative SD of its component, sqrt((T T')_ii), or for an SD at 0 one that would add the residual SD to an
## observation; 1 for a correlation. For steps and for comparisons that do not depend on the units of the response or
## of a covariate.
pm_theta_size <- function(model, cov = pm_mer_cov(model)) {
  par <- pm_mer_par(model, cov)
  tryCatch({
    g <- function(nm) lme4::getME(model, nm)
    out <- pm_par_size(par, pm_us_terms(g("Zt"), g("Gp"), g("cnms"), cov))
    if (all(is.finite(out))) out else rep(1, length(par))
  }, error = function(e) rep(1, length(par)))
}

## The same from the terms of pm_us_terms().
pm_par_size <- function(par, terms) {
  out <- rep(1, length(par))
  for (tm in terms) {
    p <- length(tm$one)
    Tk <- matrix(0, p, p)
    low <- lower.tri(Tk, diag = TRUE)
    Tk[low] <- par[tm$par]
    sd <- sqrt(rowSums(Tk^2))
    out[tm$par] <- ifelse(sd > 1e-4 * tm$one, sd, tm$one)[row(Tk)[low]]
  }
  out
}

## Lower-triangular L with L L' = v, for a covariance matrix v that may be
## singular (a zero variance, or a correlation of +-1): a column with no
## variance left is set to zero instead of failing as chol() does.
pm_chol_lower <- function(v) {
  k <- nrow(v)
  L <- matrix(0, k, k)
  tol <- 1e-12 * max(diag(v), 0)
  for (j in seq_len(k)) {
    p <- seq_len(j - 1)
    d <- v[j, j] - sum(L[j, p]^2)
    if (d > tol) {
      L[j, j] <- sqrt(d)
      for (i in seq_len(k - j) + j) {
        L[i, j] <- (v[i, j] - sum(L[i, p] * L[j, p])) / L[j, j]
      }
    }
  }
  L
}

## Relative covariance factor Lambda of the random effects of a glmmTMB fit
## (G = sigma^2 Lambda Lambda', as getME(<merMod>, "Lambda")), built from
## VarCorr(). glmmTMB's own theta can't be used: its correlation parameters
## are on another scale, and glmmTMB >= 1.1.12 no longer stores Lambdat.
## 's' = 1: G = Lambda Lambda' (a dispersion model has no one sigma).
pm_tmb_lambda <- function(model, terms = pm_re_terms(model), s = sigma(model)) {
  blocks <- lapply(terms, function(tm) {
    L <- Matrix::Matrix(pm_chol_lower(tm$vcov) / s, sparse = TRUE)
    kronecker(Matrix::Diagonal(tm$nl), L)
  })
  Matrix::bdiag(blocks)
}

## ---- Random terms in formulas ----

## findbars() moved from lme4 to reformulas; use reformulas when installed.
pm_findbars <- function(f) {
  if (requireNamespace("reformulas", quietly = TRUE)) reformulas::findbars(f) else lme4::findbars(f)
}

pm_nobars <- function(f) {
  g <- if (requireNamespace("reformulas", quietly = TRUE)) reformulas::nobars(f) else lme4::nobars(f)
  # a covariance-structure term (ar1(x | g)) that nobars() left: dropped too
  if (inherits(g, "formula")) {
    tt <- stats::terms(g)
    bad <- grepl("|", attr(tt, "term.labels"), fixed = TRUE)
    if (any(bad)) {
      g2 <- stats::formula(stats::drop.terms(tt, which(bad), keep.response = length(g) == 3))
      environment(g2) <- environment(g)
      g <- g2
    }
  }
  g
}

## glmmTMB's covariance-structure terms: ar1(time + 0 | id), ou(), cs(),
## toep(), exp(), ... findbars() returns only the bar inside such a term, so
## a formula rebuilt from findbars() alone turns ar1() into an unstructured
## term. pm_special_terms(): these terms whole, as written;
## pm_plain_bars(): the other bars; pm_random_terms(): all random terms as
## text ("(1 | g)", "ar1(time + 0 | id)"), for rebuilding a formula.
pm_cov_structs <- c("diag", "us", "cs", "ar1", "ou", "exp", "gau", "mat", "toep", "rr", "homdiag", "hetar1",
                    "propto", "equalto")

pm_special_terms <- function(f) {
  out <- list()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    h <- as.character(e[[1]])[1]
    if (h %in% pm_cov_structs && length(e) >= 2 && is.call(e[[2]]) && as.character(e[[2]][[1]])[1] %in% c("|", "||")) {
      out[[length(out) + 1L]] <<- e
      return(invisible())
    }
    # (an empty argument, as in x[, 1], is the empty symbol: skipped, not passed on)
    args <- as.list(e)[-1]
    for (i in seq_along(args)) if (!identical(args[[i]], quote(expr = ))) walk(args[[i]])
  }
  walk(f[[length(f)]])
  out
}

pm_plain_bars <- function(f, specials = pm_special_terms(f)) {
  bars <- pm_findbars(f)
  if (!length(specials) || !length(bars)) return(bars)
  dp <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = " ")
  drop <- c(vapply(specials, function(s) dp(s[[2]]), ""), vapply(specials, dp, ""))
  bars[!vapply(bars, dp, "") %in% drop]
}

pm_random_terms <- function(f) {
  dp <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = " ")
  sp <- pm_special_terms(f)
  c(vapply(pm_plain_bars(f, sp), function(b) paste0("(", dp(b), ")"), ""), vapply(sp, dp, ""))
}
