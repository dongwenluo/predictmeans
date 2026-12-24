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
## Attribute "ref": the residual variance, what pm_var_zero() measures a share against (linear mixed models).
pm_re_ms <- function(model, terms = NULL) {
  ms <- pm_re_ms_cols(model, terms)
  if (is.null(ms)) return(NULL)
  linear <- inherits(model, "lme") || methods::is(model, "lmerMod") ||
    (inherits(model, "glmmTMB") && stats::family(model)$family == "gaussian" &&
       stats::family(model)$link == "identity")
  structure(ms, ref = if (linear) tryCatch(stats::sigma(model)^2, error = function(e) NULL))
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

## The deviance function (REML or ML) of a gaussian merMod fit from what the fit holds, no refit from its call: at
## its parameters pm_mer_par(). 'X': another basis of the fixed effects (pm_x_basis()). Copies: lme4 writes into theta
## and Lambdat.
pm_lmm_devfun <- function(model, X = NULL) {
  g <- function(nm) lme4::getME(model, nm)
  th <- g("theta") + 0
  Lt <- g("Lambdat")
  Lt@x <- Lt@x + 0
  rt <- list(Zt = g("Zt"), theta = th, Lind = g("Lind"), Lambdat = Lt, lower = g("lower"), flist = g("flist"),
             cnms = model@cnms, Gp = g("Gp"))
  f <- lme4::mkLmerDevfun(model@frame, if (is.null(X)) g("X") else X, rt, REML = lme4::isREML(model), start = th)
  f(th)
  cov <- pm_mer_cov(model)
  if (!pm_mer_has_rho(cov)) return(f)
  e <- environment(f)
  out <- function(par) of_theta(theta(par))
  environment(out) <- list2env(list(of_theta = f, theta = pm_mer_theta_fun(model, cov), pp = e$pp, resp = e$resp),
                               parent = baseenv())
  out
}

## The size of each of lme4's parameters: of theta (the lower triangle of the relative factor T of each term, by
## column) the relative SD of its component, sqrt((T T')_ii), or for an SD at 0 one that would add the residual SD to an
## observation; 1 for a correlation. For steps and for comparisons that do not depend on the units of the response or
## of a covariate.
pm_theta_size <- function(model, cov = pm_mer_cov(model)) {
  par <- pm_mer_par(model, cov)
  tryCatch({
    cnms <- lme4::getME(model, "cnms")
    ms <- pm_re_ms(model)
    out <- rep(1, length(par))
    for (k in seq_along(cov)) {
      tm <- cov[[k]]
      one <- 1 / sqrt(pm_re_ms_of(ms, paste(names(cnms)[k], cnms[[k]], sep = ".")))
      sd <- if (tm$code != "us") par[tm$sd] else {
        Tk <- matrix(0, tm$nc, tm$nc)
        low <- lower.tri(Tk, diag = TRUE)
        Tk[low] <- par[tm$par]
        sqrt(rowSums(Tk^2))
      }
      sd <- ifelse(sd > 1e-4 * one, sd, one)
      if (tm$code == "us") out[tm$par] <- sd[row(Tk)[low]] else out[tm$sd] <- sd
    }
    if (all(is.finite(out))) out else rep(1, length(par))
  }, error = function(e) rep(1, length(par)))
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
pm_tmb_lambda <- function(model, terms = pm_re_terms(model)) {
  s <- sigma(model)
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
