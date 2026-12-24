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
    vc <- VarCorr(model)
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
      stats::setNames(rowSums(matrix(ss[tm$cols], nrow = nc)), paste(tm$group, tm$comps, sep = "."))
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

## lme4's theta on the diagonal of T (SDs relative to the residual SD, given the components before) as SDs of an
## observation: x root mean square of the Z column. NA for the elements off the diagonal.
pm_theta_sd <- function(model) {
  th <- unname(lme4::getME(model, "theta"))
  diagonal <- lme4::getME(model, "lower") == 0
  cnms <- lme4::getME(model, "cnms")
  nm <- paste(rep(names(cnms), lengths(cnms)), unlist(cnms), sep = ".")
  out <- replace(th, !diagonal, NA_real_)
  # (another parameterisation, e.g. a structured term: theta as it is)
  if (sum(diagonal) == length(nm)) out[diagonal] <- th[diagonal] * sqrt(pm_re_ms_of(pm_re_ms(model), nm))
  out
}

## Which variances of an lmer or semireg fit are zero? The one rule for Kenward-Roger, varcomp(), the BLUPs, the
## straight smooths and the advice: pm_var_zero(), and above its limit the fit's own criterion (REML or ML). lme4's
## default optimiser can stop short of 0 (14 of 2,378 random fits, at up to 1e-4 of the residual variance): such a
## variance counted as estimated, and Kenward-Roger gave 9 df where 51 are right. So a variance of at most 1e-3 of the
## residual one is zero too when the criterion with it at 0 is at least as good. lme4 makes this comparison itself, but
## only for SDs below 1e-5 (boundary.tol of lmerControl()). (lme() stops within 1e-6: none of 348 zero variances was
## missed.)
## 'share': the variances relative to the residual one (as pm_var_zero()); 'sets': the elements of theta that make
## each.
pm_lmm_zero <- function(model, share, sets) {
  zero <- pm_var_zero(share, 1)
  try <- which(!zero & share <= 1e-3)
  if (!length(try) || !methods::is(model, "lmerMod") || pm_mer_structured(model)) return(zero)
  th <- lme4::getME(model, "theta")
  better <- tryCatch({
    f <- if (methods::is(model, "semerMod")) pm_sr_devfun(model) else pm_lmm_devfun(model)
    d <- vapply(sets[try], function(i) f(replace(th, i, 0)), numeric(1))
    d <= f(th)                                          # (last: a stored function is left at the fit)
  }, error = function(e) FALSE)
  replace(zero, try, better %in% TRUE)
}

## Per element of theta (FALSE off the diagonal of T): an SD at 0 given the components before, so also a correlation
## of +-1 (a singular fit).
pm_theta_zero <- function(model) {
  share <- pm_theta_sd(model)^2
  pm_lmm_zero(model, share, as.list(seq_along(share)))
}

## Per component of an lmer or semireg fit, named "group.component" as pm_re_ms() and varcomp(): its variance is 0.
pm_re_zero <- function(model) {
  cnms <- lme4::getME(model, "cnms")
  nm <- paste(rep(names(cnms), lengths(cnms)), unlist(cnms), sep = ".")
  v <- unlist(lapply(lme4::VarCorr(model), function(v) diag(as.matrix(v))), use.names = FALSE)
  share <- v * pm_re_ms_of(pm_re_ms(model), nm) / stats::sigma(model)^2
  stats::setNames(pm_lmm_zero(model, share, pm_theta_rows(model)), nm)
}

## The elements of theta in each component's row of T (its variance is the sum of their squares).
pm_theta_rows <- function(model) {
  Lt <- lme4::getME(model, "Lambdat")
  Lt@x <- as.numeric(lme4::getME(model, "Lind"))
  Gp <- lme4::getME(model, "Gp")
  nc <- lengths(lme4::getME(model, "cnms"))
  unlist(lapply(seq_along(nc), function(k) {
    j <- Gp[k] + seq_len(nc[k])
    apply(as.matrix(Lt[j, j, drop = FALSE]), 2, function(i) i[i > 0], simplify = FALSE)
  }), recursive = FALSE)
}

## A term with a structured covariance (cs(), ar1(); lme4 >= 2.0): its elements of theta are not free.
pm_mer_structured <- function(model) {
  rc <- attr(model, "reCovs")
  !all(vapply(rc, function(r) inherits(r, c("Covariance.us", "Covariance.diag")), NA))
}

## The deviance function (REML or ML) of a gaussian merMod fit from what the fit holds, no refit from its call: at
## its theta. 'X': another basis of the fixed effects (pm_x_basis()). Copies: lme4 writes into theta and Lambdat.
pm_lmm_devfun <- function(model, X = lme4::getME(model, "X")) {
  g <- function(nm) lme4::getME(model, nm)
  th <- g("theta") + 0
  Lt <- g("Lambdat")
  Lt@x <- Lt@x + 0
  rt <- list(Zt = g("Zt"), theta = th, Lind = g("Lind"), Lambdat = Lt, lower = g("lower"), flist = g("flist"),
             cnms = model@cnms, Gp = g("Gp"))
  f <- lme4::mkLmerDevfun(model@frame, X, rt, REML = lme4::isREML(model), start = th)
  f(th)
  f
}

## The size of each of lme4's theta (the lower triangle of the relative factor T of each term, by column): the
## relative SD of its component, sqrt((T T')_ii), or for an SD at 0 one that would add the residual SD to an
## observation. For steps and for comparisons that do not depend on the units of the response or of a covariate.
pm_theta_size <- function(model) {
  theta <- unname(lme4::getME(model, "theta"))
  tryCatch({
    cnms <- lme4::getME(model, "cnms")
    ms <- pm_re_ms(model)
    pos <- 0
    out <- lapply(seq_along(cnms), function(k) {
      nc <- length(cnms[[k]])
      Tk <- matrix(0, nc, nc)
      low <- lower.tri(Tk, diag = TRUE)
      Tk[low] <- theta[pos + seq_len(sum(low))]
      pos <<- pos + sum(low)
      one <- 1 / sqrt(pm_re_ms_of(ms, paste(names(cnms)[k], cnms[[k]], sep = ".")))
      sd <- sqrt(rowSums(Tk^2))
      ifelse(sd > 1e-4 * one, sd, one)[row(Tk)[low]]
    })
    out <- unlist(out)
    if (length(out) == length(theta) && all(is.finite(out))) out else rep(1, length(theta))
  }, error = function(e) rep(1, length(theta)))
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
