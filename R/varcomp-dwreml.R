## varcomp() of dwreml fits. The structure of every term is read from the fit's G.param and R.param (the variance model
## of each factor of the term with its parameters), never guessed from parameter names. dwreml holds variances relative
## to sigma^2 when it estimated sigma^2 (pm_dw_has_s2()); the table has the variances themselves:
##  * variances and correlations: diag(), idh(), ar1(), sar(), ear(), cor(), corg(), also with "v" (one variance) and
##    "h" (a variance per level);
##  * every variance and covariance: us(), chol(), ante(), rr() (LL', (UDU')^-1, Lambda Lambda'); the parameters of the
##    last three are no variances. (dwreml's summary() multiplies the elements of chol() by sigma^2, not by sigma: its
##    "component" is not that of the matrix; dev/review-dwreml.md);
##  * anything else (mvar1(), the weights of hm(), vw(), pvm()): the parameter as dwreml holds it, with a message.
## SEs by the delta method from the covariance of the variance parameters (pm_dw_varpar_vcov(), as for the df).

pm_dw_cor_models <- c("ar1", "sar", "ear", "cor", "corg")

## Terms of the fit: name for the table, the parameters (indices of m$vparameters) of its overall variance and of each
## factor's variance model. str(~ id + id:x, ~ us(2):id(27)) gets the names of lmer's (x | id): group "id", terms
## "(Intercept)" and "x"; 'parts' are the terms its matrix is for.
pm_dw_vc_terms <- function(m) {
  nm <- names(m$vparameters)
  one <- function(L, term, name) {
    idx <- function(z) if (is.list(z)) match(names(z$initial)[!is.na(z$initial)], nm) else NA
    f <- L[names(L) != "variance"]
    f <- lapply(f, function(z) {
      i <- idx(z)
      list(factor = names(z$model), model = unname(z$model), levels = z$levels, par = i[!is.na(i)])
    })
    v <- idx(L$variance)
    parts <- strsplit(term, "+", fixed = TRUE)[[1]]
    labels <- parts
    head <- paste0(parts[1], ":")
    if (length(parts) > 1 && all(startsWith(parts[-1], head))) {
      name <- parts[1]
      labels <- c("(Intercept)", substring(parts[-1], nchar(head) + 1))
    }
    list(term = term, name = name, parts = parts, labels = labels, var = v[!is.na(v)],
         factors = unname(f[lengths(lapply(f, `[[`, "par")) > 0]))
  }
  G <- lapply(names(m$G.param), function(g) one(m$G.param[[g]], g, g))
  R <- m$R.param
  sect <- if (length(R) > 1) paste0(".", sub("!R$", "", vapply(R, function(r) names(r$variance$initial)[1], "")))
  R <- lapply(seq_along(R), function(i) one(R[[i]], names(R)[i], paste0("residual", sect[i])))
  list(G = G, R = R)
}

## The covariance matrix of us(), chol(), ante(), rr() from their parameters 'x' (lower triangles by row; ante: the
## diagonal of D, then U band by band; rr: the loadings by column), relative to sigma^2 as the parameters are
pm_dw_vc_matrix <- function(model, x, p) {
  tri <- function() {
    L <- matrix(0, p, p)
    L[upper.tri(L, TRUE)] <- x
    t(L)
  }
  switch(model,
         us = {
           L <- tri()
           L + t(L) - diag(diag(L), p)
         },
         chol = tcrossprod(tri()),
         rr = tcrossprod(matrix(x, p)),
         ante = {
           U <- diag(p)
           k <- p
           for (b in seq_len(p - 1)) for (i in seq_len(p - b)) if (k < length(x)) U[i, i + b] <- x[k <- k + 1]
           solve(U %*% (x[seq_len(p)] * t(U)))
         })
}

## Names of the levels of a factor's matrix: its levels; for rr() from the names of the loadings ("term!level!rr1"); for
## str() the terms of its formula (pm_dw_vc_terms())
pm_dw_vc_levels <- function(tm, f, nm) {
  if (f$model == "rr") return(unique(sub("!rr[0-9]+$", "", substring(nm[f$par], nchar(tm$term) + 2))))
  if (length(tm$parts) > 1 && length(tm$parts) == length(f$levels)) tm$labels else f$levels
}

## The rows of one term as a list of blocks: value(x) gives their components (as pm_vc_entries()) at the parameters x
## (the last one sigma^2, or 1), 'par' the parameters behind them, 'cor' that of each row that is one
## (a correlation).
## A term whose factors both have variances (dwreml fits it only when some are fixed) is the product of the two: sigma^2
## goes with the first, the second is given as dwreml holds it.
pm_dw_vc_blocks <- function(tm, m, residual = FALSE) {
  nm <- names(m$vparameters)
  type <- m$vparameters.type
  s2 <- length(nm) + 1
  rows <- function(names, kind, par, label = NULL) {
    if (!is.null(label)) label <- stats::setNames(paste0(tm$name, ": ", label), names)
    force(names); force(kind); force(par); force(label)                      # (called in the loop over the factors)
    list(value = function(x) structure(stats::setNames(x[par] * if (kind == "var") x[[s2]] else 1, names),
                                       type = rep(kind, length(par)), pair = list(), label = label),
         par = par, cor = if (kind != "var") par else rep(NA, length(par)))
  }
  mat <- function(f, lev) {
    force(f); force(lev)
    list(value = function(x) {
      M <- pm_dw_vc_matrix(f$model, x[f$par], length(lev)) * x[[s2]]
      dimnames(M) <- list(lev, lev)
      pm_vc_entries(stats::setNames(list(M), tm$name))
    }, par = f$par, cor = rep(NA, length(lev) * (length(lev) + 1)/2))
  }
  # (a section of dsum() whose factors have variances of their own: dwreml fixes its overall variance at 1)
  own <- vapply(tm$factors, function(f) f$model %in% c("us", "chol", "ante", "rr") || any(type[f$par] == "V"), NA)
  one <- m$vparameters.con[tm$var] == "F" & m$vparameters[tm$var] == 1
  out <- if (length(tm$var) && !(any(own) && all(one))) list(rows(tm$name, "var", tm$var))
  scaled <- length(out) > 0
  for (f in tm$factors) {
    lev <- pm_dw_vc_levels(tm, f, nm)
    base <- sub("[vh]$", "", f$model)
    V <- f$par[type[f$par] == "V"]
    full <- f$model %in% c("us", "chol", "ante", "rr")
    second <- scaled && (full || length(V))
    if (full && !second) {
      out <- c(out, list(mat(f, lev)))
    } else if (!second && (f$model %in% c("diag", "idh", "idv", "hmv") || base %in% pm_dw_cor_models)) {
      if (length(V)) {
        vn <- if (f$model == "hmv") paste0("vp", seq_along(V)) else lev
        out <- c(out, list(if (length(V) == 1) rows(tm$name, "var", V) else
          rows(paste(tm$name, vn, sep = "."), "var", V, label = vn)))
      }
      r <- setdiff(f$par, V)
      if (length(r)) {
        of <- if (length(tm$parts) == 1) paste0(".", f$factor)                # (str(): the terms say it)
        if (base == "corg") {
          ij <- which(upper.tri(diag(length(lev))), arr.ind = TRUE)
          a <- lev[ij[, 1]]
          b <- lev[ij[, 2]]
          vn <- paste0(of, ".", b, ".", a)
          lab <- paste0("cor(", a, ", ", b, ")")
        } else {
          lag <- if (length(r) > 1) seq_along(r)
          vn <- paste0(of, if (length(r) > 1) paste0(".", lag))
          lab <- paste0("correlation", if (length(r) > 1) paste0(" ", lag), " (", f$factor, ")")
        }
        out <- c(out, list(rows(paste0("cor.", tm$name, vn), "cor", r, label = lab)))
      }
    } else {
      message("The parameters of ", f$model, "() in '", tm$term, "' are given as dwreml holds them (rows 'par.'): ",
              "they are not the variances or correlations of the term.")
      out <- c(out, list(rows(paste0("par.", nm[f$par]), "par", f$par)))
    }
    scaled <- scaled || full || length(V) > 0
  }
  # (the residual variances after the correlations, as for the other classes)
  if (residual) out[order(vapply(out, function(b) all(is.na(b$cor)), NA))] else out
}

## The residual variance (the mean of several): beside it a variance is zero (pm_var_zero())
pm_dw_resvar <- function(m) mean(pm_dw_resvars(m))
pm_dw_resvars <- function(m) {
  b <- suppressMessages(c(unlist(lapply(pm_dw_vc_terms(m)$R, pm_dw_vc_blocks, m = m, residual = TRUE), FALSE),
                          pm_dw_vc_sigma2(m)))
  v <- do.call(pm_vc_c, lapply(b, function(b) b$value(c(unname(m$vparameters), pm_dw_s2(m)))))
  v[attr(v, "type") == "var"]
}

## The residual variance when it is no parameter of its own: sigma^2, estimated or given (dispersion =)
pm_dw_vc_sigma2 <- function(m) {
  if (!pm_dw_has_s2(m) && !pm_dw_known_s2(m)) return(NULL)
  last <- length(m$vparameters) + 1
  est <- pm_dw_has_s2(m)
  list(list(value = function(x) structure(c(residual = if (est) x[[last]] else m$sigma2), type = "var", pair = list()),
            par = integer(0), cor = NA))
}

## The components as a function 'fun' of the parameters (the last one sigma^2, or 1), its value at the fit's own 'x0'
pm_dw_vc_fun <- function(m) {
  tm <- pm_dw_vc_terms(m)
  blocks <- c(unlist(lapply(tm$G, pm_dw_vc_blocks, m = m), FALSE),
              unlist(lapply(tm$R, pm_dw_vc_blocks, m = m, residual = TRUE), FALSE), pm_dw_vc_sigma2(m))
  list(tm = tm, blocks = blocks, x0 = c(unname(m$vparameters), pm_dw_s2(m)),
       fun = function(x) do.call(pm_vc_c, lapply(blocks, function(b) b$value(x))))
}

## Covariance of those parameters from W (pm_dw_varpar_vcov(); NULL: not known), 0 for the ones not estimated
pm_dw_vc_vcov <- function(m, W) {
  k <- length(m$vparameters)
  est <- c(pm_dw_free(m), if (pm_dw_has_s2(m)) k + 1)
  Vx <- matrix(if (is.null(W)) NA_real_ else 0, k + 1, k + 1)
  if (!is.null(W)) Vx[est, est] <- unclass(W)
  Vx
}

pm_vc_dwreml <- function(m, ci, level, information) {
  base <- pm_dw_base(m)
  p <- pm_dw_parts(m)                               # (a fit that cannot be evaluated again, or ignored weights: stops)
  vf <- pm_dw_vc_fun(m)
  tm <- vf$tm
  blocks <- vf$blocks
  fun <- vf$fun
  x0 <- vf$x0
  runs <- 2 * length(pm_dw_free(m)) * (information == "observed" && is.null(pm_dw_entry(m)$W[[information]]))
  if (runs * p$time > 30) {
    message("SEs of the variance components: ", runs, " evaluations of the dwreml fit, about ",
            signif(runs * p$time, 1), " s, once per fit (information = \"average\" skips them).")
  }
  W <- tryCatch(pm_dw_varpar_vcov(m, information), error = function(e) {
    message("No SEs: ", conditionMessage(e), ".")
    NULL
  })
  Vx <- pm_dw_vc_vcov(m, W)
  bound <- c(pm_dw_at_bound(m), FALSE)
  val <- fun(x0)
  # a correlation at its bound is known; that of a term whose variances are all at theirs has no value
  of <- unlist(lapply(c(tm$G, tm$R), function(t) {
    p <- unlist(c(t$var, lapply(t$factors, `[[`, "par")))
    v <- p[m$vparameters.type[p] == "V"]
    stats::setNames(rep(length(v) > 0 && all(bound[v]), length(p)), p)
  }))
  cor <- unlist(lapply(blocks, `[[`, "cor"))
  known <- ifelse(is.na(cor), FALSE, bound[cor])
  known[!is.na(cor) & of[as.character(cor)] %in% TRUE] <- NA
  size <- pmax(abs(x0), sqrt(pmax(diag(Vx), 0)), na.rm = TRUE)
  tab <- pm_vc_delta(fun, x0, Vx, ci, level, size = size, out = bound, known = known,
                     ms = pm_dw_vc_ms(names(val), tm$G, base$data, pm_dw_resvar(m)))
  # (parameters dwreml found singular: nothing is known of their precision)
  lost <- setdiff(which(!pm_dw_at_bound(m) & m$vparameters.con != "F"), pm_dw_free(m))
  gone <- rep(vapply(blocks, function(b) any(b$par %in% lost), NA), vapply(blocks, function(b) length(b$cor), 1L))
  tab[gone, setdiff(names(tab), "vcov")] <- NA_real_
  tab
}

## pm_re_ms() for a dwreml fit: the mean square of the covariate a variance multiplies (rows of random slopes), and the
## residual variance as 'ref', beside which a variance is zero
pm_dw_vc_ms <- function(nm, G, data, ref) {
  ms <- function(term) {
    v <- intersect(strsplit(term, ":", fixed = TRUE)[[1]], names(data))
    v <- v[vapply(data[v], function(z) is.numeric(z) && !is.factor(z), NA)]
    if (length(v)) mean(Reduce(`*`, data[v])^2, na.rm = TRUE) else 1
  }
  out <- stats::setNames(rep(1, length(nm)), nm)
  for (t in G) {
    if (length(t$parts) == 1) out[nm == t$name] <- ms(t$term) else
      for (i in seq_along(t$parts)) out[nm == paste(t$name, t$labels[i], sep = ".")] <- ms(t$parts[i])
  }
  structure(out, ref = ref)
}
