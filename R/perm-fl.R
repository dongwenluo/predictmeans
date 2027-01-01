## Freedman-Lane permutation tests (permmodels(method = "freedman-lane")) for
## every model class, from one linear model:
##   lm, aov      the (weighted) least-squares model itself;
##   lmer, lme,   the GLS model with the covariance of the data V fixed at
##   gls          the fit: X and y decorrelated with the order-invariant
##                square root of V (R/whiten.R), so least squares on them
##                gives the GLS estimates and the model's Wald F and t;
##   glm, glmer,  the working (link-scale) model of pm_working(), decorrelated
##   glmmTMB      the same way (V = A A' + diag(working variances)).
## For each test (a term of the ANOVA table, or one coefficient) the reduced
## model without it (for type I and II tests also without the terms that
## contain it) gives fitted values and residuals; the residuals are
## permuted, added back, and the statistic computed again. The statistics
## come from QR projections of whole blocks of permuted responses, so no model
## is refitted. The same permutations are used for every test. The result
## has 'perm', a permutation object with which predictmeans() and
## contrastmeans() test pairs and contrasts in the same way (pm_perm_fl_t()).
## dev/permutation-plan.md, steps 3 and 6-8.

## The linear model for the permutations: X (non-aliased columns), z, the
## term each column belongs to (assign), the terms, and 'ord' when the rows
## were reordered (nlme models, by group).
pm_fl_design <- function(model) UseMethod("pm_fl_design")

#' @exportS3Method NULL
pm_fl_design.default <- function(model) {
  stop("method = \"freedman-lane\" is available for lm, aov, glm, lme, gls, mmrm, lmer, glmer and glmmTMB models.",
       call. = FALSE)
}

#' @exportS3Method NULL
pm_fl_design.lm <- function(model) {
  mf <- stats::model.frame(model)
  y <- stats::model.response(mf)
  if (!is.null(dim(y))) stop("method = \"freedman-lane\" needs a single response.", call. = FALSE)
  X <- stats::model.matrix(model)
  asgn <- attr(X, "assign")
  b <- stats::coef(model)
  ok <- !is.na(b)
  X <- X[, ok, drop = FALSE]
  asgn <- asgn[ok]
  off <- stats::model.offset(mf)
  z <- if (is.null(off)) y else y - off
  w <- stats::weights(model)
  if (!is.null(w)) {
    keep <- w > 0
    X <- X[keep, , drop = FALSE] * sqrt(w[keep])
    z <- z[keep] * sqrt(w[keep])
  }
  return(list(X = X, z = as.vector(z), asgn = asgn, Terms = stats::terms(model), ord = NULL, kind = "lm"))
}

#' @exportS3Method NULL
pm_fl_design.glm <- function(model) {
  wk <- pm_working(model)
  X0 <- if (inherits(model, "glm")) stats::model.matrix(model) else lme4::getME(model, "X")
  asgn <- attr(X0, "assign")[match(colnames(wk$X), colnames(X0))]
  # rows with zero prior weight carry no information
  keep <- is.finite(wk$resvar) & wk$resvar > 0
  Xk <- wk$X[keep, , drop = FALSE]
  zk <- wk$z[keep]
  if (ncol(wk$A)) {
    W <- pm_whiten(wk$A[keep, , drop = FALSE], wk$resvar[keep])
    X <- W$solve(Xk)
    z <- W$solve(zk)
  } else {
    X <- Xk / sqrt(wk$resvar[keep])
    z <- zk / sqrt(wk$resvar[keep])
  }
  colnames(X) <- colnames(wk$X)
  return(list(X = X, z = as.vector(z), asgn = asgn, Terms = stats::terms(model), ord = NULL, kind = "working"))
}

## gam and bam: the smooths as the mixed model they are, V = phi (W^-1 + B S^- B') with the smoothing parameters fixed
## at the fit: the penalised part of a smooth (all of a bs = "re" term) is in the covariance, its unpenalised part
## (the straight line of s(x)) in X, as columns that are not tested ('skip'). The GLS estimates of the parametric
## coefficients and their covariance are then those of the fit (checked). 'map': from contrasts of the fit's
## coefficients to those of X (pm_perm_L()).
#' @exportS3Method NULL
pm_fl_design.gam <- function(model) {
  if (is.list(model$formula)) {
    stop("permmodels() handles gam fits with one linear predictor.", call. = FALSE)
  }
  not_fit <- function() {
    stop("permmodels() cannot write this gam fit as a linear mixed model with its smoothing parameters (paraPen, H, ",
         "min.sp, correlated errors, or a family without a variance function): use anova(model).", call. = FALSE)
  }
  if (!is.function(stats::family(model)$variance)) not_fit()
  b <- stats::coef(model)
  p <- length(b)
  wk <- pm_working(model)
  sp <- if (is.null(model$full.sp)) model$sp else model$full.sp
  in_smooth <- unlist(lapply(model$smooth, function(s) s$first.para:s$last.para))
  para <- setdiff(seq_len(p), in_smooth)
  U0 <- list(diag(p)[, para, drop = FALSE])                      # unpenalised directions of the coefficients
  Up <- list(matrix(0, p, 0))                                    # penalised ones, scaled to variance phi
  nm <- names(b)[para]
  for (s in model$smooth) {
    j <- s$first.para:s$last.para
    k <- if (length(s$S) && s$last.sp >= s$first.sp) s$first.sp:s$last.sp else integer(0)
    if (length(k) != length(s$S) && !isTRUE(s$fixed)) not_fit()
    use <- if (length(k) == length(s$S)) which(sp[k] > 0) else integer(0)
    E <- diag(length(j))
    n0 <- length(j)
    if (length(use)) {
      e <- eigen(Reduce(`+`, lapply(use, function(i) s$S[[i]] / max(abs(s$S[[i]])))), symmetric = TRUE)
      E <- e$vectors
      n0 <- sum(e$values < max(e$values) * 1e-9)
    }
    q <- length(j) - n0
    put <- function(M) {
      out <- matrix(0, p, ncol(M))
      out[j, ] <- M
      out
    }
    if (n0) {
      U0 <- c(U0, list(put(E[, q + seq_len(n0), drop = FALSE])))
      nm <- c(nm, paste0(s$label, ".line", if (n0 > 1) seq_len(n0)))
    }
    if (q) {
      E <- E[, seq_len(q), drop = FALSE]
      D <- Reduce(`+`, lapply(use, function(i) sp[k[i]] * crossprod(E, s$S[[i]] %*% E)))
      e <- eigen((D + t(D)) / 2, symmetric = TRUE)
      if (min(e$values) <= 0) not_fit()
      Up <- c(Up, list(put(E %*% e$vectors %*% diag(1 / sqrt(e$values), q))))
    }
  }
  U0 <- do.call(cbind, U0)
  Up <- do.call(cbind, Up)
  X0 <- wk$X %*% U0
  colnames(X0) <- nm
  # (x + s(x): the straight line of the smooth is x: out)
  qx <- qr(X0)
  ok <- sort(qx$pivot[seq_len(qx$rank)])
  M <- qr.coef(qr(X0[, ok, drop = FALSE]), X0)
  keep <- is.finite(wk$resvar) & wk$resvar > 0
  W <- pm_whiten(sqrt(model$sig2) * (wk$X[keep, , drop = FALSE] %*% Up), wk$resvar[keep])
  X <- W$solve(X0[keep, ok, drop = FALSE])
  colnames(X) <- nm[ok]
  z <- as.vector(W$solve(wk$z[keep]))
  # the check: estimates and standard errors of what the data can tell apart are those of the fit
  R <- qr(X)
  own <- intersect(which(ok <= length(para)), which(rowSums(abs(M[, -ok, drop = FALSE]) > 1e-7) == 0))
  if (length(own)) {
    se <- sqrt(diag(pm_xtx_inv(R)))[own]
    se_fit <- sqrt(diag(model$Vp))[para][ok[own]]
    d <- abs(qr.coef(R, z)[own] - b[para][ok[own]])
    if (anyNA(d) || any(d > 0.05 * se) || any(abs(se / se_fit - 1) > 0.1)) not_fit()
  }
  asgn <- c(model$assign, rep(0L, ncol(X0) - length(para)))[ok]
  return(list(X = X, z = z, asgn = asgn, Terms = model$pterms, ord = NULL, kind = "gam",
              skip = which(ok > length(para)), map = list(U0 = U0, Up = Up, ok = ok, M = M)))
}

#' @exportS3Method NULL
pm_fl_design.glmerMod <- pm_fl_design.glm

#' @exportS3Method NULL
pm_fl_design.glmmTMB <- pm_fl_design.glm

#' @exportS3Method NULL
pm_fl_design.lmerMod <- function(model) {
  X0 <- lme4::getME(model, "X")
  resp <- model@resp
  W <- pm_mer_whiten(model)
  X <- W$solve(as.matrix(X0))
  colnames(X) <- colnames(X0)
  return(list(X = X, z = as.vector(W$solve(resp$y - resp$offset)), asgn = attr(X0, "assign"),
              Terms = stats::terms(model), ord = NULL, kind = "gls"))
}

#' @exportS3Method NULL
pm_fl_design.lme <- function(model) {
  d <- as.data.frame(pm_get_data(model))
  Terms <- stats::terms(model)
  X0 <- stats::model.matrix(Terms, d)
  b <- pm_fixef(model)
  X <- X0[, names(b), drop = FALSE]
  asgn <- attr(X0, "assign")[match(names(b), colnames(X0))]
  y <- as.numeric(nlme::getResponse(model))
  if (nrow(X) != length(y)) stop("Please remove missing values from the data and refit the model.", call. = FALSE)
  nw <- pm_nlme_whiten(model, cbind(X, y))
  ord <- nw$ord
  W <- nw$W
  Xw <- W$solve(nw$B[, colnames(X), drop = FALSE])
  colnames(Xw) <- colnames(X)
  return(list(X = Xw, z = as.vector(W$solve(nw$B[, "y"])), asgn = asgn, Terms = Terms, ord = ord, kind = "gls"))
}

#' @exportS3Method NULL
pm_fl_design.gls <- pm_fl_design.lme

pm_perm_fl <- function(model, nperm, type, exact, seed, perms = NULL, refit = FALSE, ncore = 1) {
  if (refit && inherits(model, c("lmerMod", "lme", "gls", "mmrm", "glmerMod", "glmmTMB"))) {
    return(pm_perm_fl_refit(model, nperm, type, exact, seed, perms, ncore))
  }
  des <- pm_fl_design(model)
  X <- des$X
  z <- des$z
  asgn <- des$asgn
  n <- nrow(X)
  df_res <- n - ncol(X)
  if (df_res < 1) stop("residual df = 0", call. = FALSE)
  if (!is.null(perms) && !is.null(des$ord)) {
    # the rows were reordered by group: map the user's permutations
    perms <- pm_perm_check_index(perms, n)
    perms <- matrix(order(des$ord)[perms[des$ord, , drop = FALSE]], nrow = n)
  }

  Terms <- des$Terms
  labs <- attr(Terms, "term.labels")
  fac <- attr(Terms, "factors")
  all_cols <- seq_len(ncol(X))
  cols_of <- function(terms) which(asgn %in% terms)
  qr_cache <- list()
  get_qr <- function(cols) {
    key <- paste(if (is.matrix(cols)) "N", paste(cols, collapse = ","))
    if (is.null(qr_cache[[key]])) qr_cache[[key]] <<- qr(pm_fl_cols(X, cols))
    qr_cache[[key]]
  }
  rss <- function(cols, Y) {
    if (!length(cols)) return(colSums(Y^2))
    colSums(qr.resid(get_qr(cols), Y)^2)
  }
  rank_of <- function(cols) if (length(cols)) get_qr(cols)$rank else 0L

  ## one test: columns of the reduced model (red) and the two nested models
  ## whose difference in RSS is the test's sum of squares (A within B)
  tests <- list()
  H3 <- if (type %in% c("III", "3")) pm_fl_type3(model, colnames(X), labs)
  for (j in seq_along(labs)) {
    if (!any(asgn == j) || (!is.null(H3) && is.null(H3[[j]]))) next
    rel <- pm_relatives(labs[j], labs, fac)
    red <- setdiff(all_cols, cols_of(c(j, rel)))
    AB <- switch(type,
      I = , "1" = list(cols_of(0:(j - 1)), cols_of(0:j)),
      II = , "2" = list(red, setdiff(all_cols, cols_of(rel))),
      list(H3[[j]]$N, all_cols))
    if (!is.null(H3)) red <- AB[[1]]
    tests[[labs[j]]] <- list(red = red, A = AB[[1]], B = AB[[2]], L = H3[[j]]$L)
  }
  for (k in setdiff(all_cols, des$skip)) {
    if (colnames(X)[k] == "(Intercept)") next
    tests[[paste0("coef:", colnames(X)[k])]] <- list(red = setdiff(all_cols, k), A = setdiff(all_cols, k), B = all_cols)
  }
  stat <- function(tst, Y) {
    dfk <- rank_of(tst$B) - rank_of(tst$A)
    rB <- rss(tst$B, Y)
    rF <- if (length(tst$B) == length(all_cols)) rB else rss(all_cols, Y)
    ((rss(tst$A, Y) - rB) / dfk) / (rF / df_res)
  }
  for (k in names(tests)) {
    r <- tests[[k]]$red
    f0 <- if (length(r)) qr.fitted(get_qr(r), z) else rep(0, n)
    tests[[k]]$f0 <- f0
    tests[[k]]$e0 <- z - f0
    tests[[k]]$value <- stat(tests[[k]], matrix(z))
    tests[[k]]$df <- rank_of(tests[[k]]$B) - rank_of(tests[[k]]$A)
  }

  # the permuted statistics of every test (kept for permstats() and permcombine())
  Tm <- matrix(NA_real_, length(tests), nperm, dimnames = list(names(tests), NULL))
  perms <- pm_perm_source(n, seed, perms)
  chunk <- max(1L, min(nperm, floor(2e6 / n)))
  done <- 0L
  while (done < nperm) {
    m <- min(chunk, nperm - done)
    idx <- perms(m)
    for (k in names(tests)) {
      tk <- tests[[k]]
      Tm[k, done + seq_len(m)] <- stat(tk, tk$f0 + matrix(tk$e0[idx], n))
    }
    done <- done + m
  }
  obs <- vapply(tests, `[[`, numeric(1), "value")
  pval <- stats::setNames(pm_perm_p(obs, Tm, exact), names(tests))

  tabs <- if (des$kind == "lm") pm_fl_tables_lm(model, type, pval) else {
    pm_fl_tables(X, z, df_res, tests, pval, type, des$kind, des$skip, names(H3)[lengths(H3) == 0])
  }
  COEF <- tabs$COEF
  ANOVA <- tabs$ANOVA
  perm <- pm_perm_fl_object(X, z, nperm, exact, attr(perms, "start"),
                            if (is.null(des$map)) colnames(X) else pm_perm_coef_names(model), attr(perms, "matrix"))
  perm$map <- des$map
  # coefficients: |t| (the F of one column is t^2)
  cf <- startsWith(names(tests), "coef:")
  Ls <- lapply(tests, function(tk) if (is.null(tk$L)) diag(ncol(X))[setdiff(tk$B, tk$A), , drop = FALSE] else tk$L)
  obs[cf] <- sqrt(pmax(obs[cf], 0))                # (an F of 0 can come out as -1e-16)
  Tm[cf, ] <- sqrt(pmax(Tm[cf, ], 0))
  perm$stats <- pm_perm_statset(model, obs, Tm, pval, vapply(tests, `[[`, numeric(1), "df"),
                                ifelse(cf, "t", "F"), Ls, df_res, n)
  out <- pm_permmodels_result(
    list(permlist = NULL, COEFFICENTS = COEF, ANOVA = ANOVA, perm = perm),
    paste("Note: Perm_p_value of t test is obtained using", sQuote(nperm), "Freedman-Lane permutations."),
    paste("Note: Perm_p_value of F test is obtained using", sQuote(nperm), "Freedman-Lane permutations."),
    nperm = nperm, exact = exact, model = model)
  if (!inherits(model, "mmrm")) return(out)
  q <- vapply(tests[!cf], `[[`, 0, "df")
  k <- mapply(function(term, q) pm_mm_k_term(model, term, q), names(q), q)
  pm_add_advice(out, pm_advice_mmrm_joint(model, q, k, fixed = TRUE))                                # (R/advice.R)
}

## Columns of a (whitened) design: a set of them, or their combinations X N (the design of a hypothesis).
pm_fl_cols <- function(X, cols) if (is.matrix(cols)) X %*% cols else X[, cols, drop = FALSE]

## Type III hypotheses of the terms for Freedman-Lane tests: those of pm_type3_map() (sum-to-zero contrasts, whatever
## the model's own), as list(L, N) per term, N a basis of {b: L b = 0} (the reduced model is X N); NULL for a term
## without one. 'cols': the coefficients of the design (for gam also the lines of the smooths: not tested).
pm_fl_type3 <- function(model, cols, labs) {
  own <- intersect(cols, pm_perm_coef_names(model))
  map <- pm_type3_map(model, own)
  lapply(stats::setNames(seq_along(labs), labs), function(j) {
    H <- pm_type3_hyp(map, j)
    if (!nrow(H)) return(NULL)
    L <- matrix(0, nrow(H), length(cols), dimnames = list(NULL, cols))
    L[, own] <- H
    q <- qr(t(L))
    list(L = pm_indep_rows(L), N = qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE])
  })
}

## Tables for lm and aov: the model's own coefficient and ANOVA tables with
## the permutation p-values added (the statistics are the same).
pm_fl_tables_lm <- function(model, type, pval) {
  COEF <- NULL
  if (!inherits(model, "aov")) {        # as with method = "raw"
    ctab <- stats::coef(summary(model))
    COEF <- round(cbind(ctab, Perm_p_value = unname(pval[paste0("coef:", rownames(ctab))])), 4)
  }
  aT <- if (type %in% c("I", "1")) stats::anova(model) else pm_anova(model, type = type, test_statistic = "F")
  ANOVA <- round(cbind(aT, Perm_p_value = unname(pval[rownames(aT)])), 4)
  attr(ANOVA, "heading") <- attr(aT, "heading")          # (NA cells stay numeric: blank only in print)
  list(COEF = COEF, ANOVA = ANOVA)
}

## Tables for the other classes, from the decorrelated linear model: the
## GLS (or working-scale) estimates, standard errors and t values, and for
## each term its F statistic, which is the one permuted. For lmer, lme and
## gls these equal the model's Wald t and F tests (unadjusted covariance;
## type I: sequential in the GLS metric, as anova() of lme4 and nlme); for
## GLMs and GLMMs they are Wald tests on the working scale with the
## dispersion estimated from the working residuals.
pm_fl_tables <- function(X, z, df_res, tests, pval, type, kind, skip = NULL, untested = character(0)) {
  q <- qr(X)
  b <- qr.coef(q, z)
  s2 <- sum(qr.resid(q, z)^2) / df_res
  se <- sqrt(diag(chol2inv(qr.R(q))))[order(q$pivot)] * sqrt(s2)
  tv <- b / se
  p_coef <- unname(pval[paste0("coef:", colnames(X))])
  COEF <- round(cbind(Estimate = b, "Std. Error" = se, "t value" = tv, Perm_p_value = p_coef), 4)
  rownames(COEF) <- colnames(X)
  if (length(skip)) COEF <- COEF[-skip, , drop = FALSE]
  terms <- names(tests)[!startsWith(names(tests), "coef:")]
  ANOVA <- data.frame(Df = vapply(tests[terms], `[[`, numeric(1), "df"),
                      "F value" = round(vapply(tests[terms], `[[`, numeric(1), "value"), 4),
                      Perm_p_value = round(unname(pval[terms]), 4), check.names = FALSE, row.names = terms)
  # (Type III: a term without a hypothesis the data can estimate)
  if (length(untested)) ANOVA[untested, ] <- list(0, NA_real_, NA_real_)
  tl <- c(I = "I", "1" = "I", II = "II", "2" = "II", III = "III", "3" = "III")[[type]]
  attr(ANOVA, "heading") <- if (kind == "refit") {
    paste0("Type ", tl, " F tests (Freedman-Lane permutations; the model refitted to each permuted data set)")
  } else if (kind == "refit-working") {
    paste0("Type ", tl, " F tests on the working (link) scale (Freedman-Lane permutations; the working linear ",
           "mixed model refitted to each permuted data set)")
  } else {
    paste0("Type ", tl, " F tests ", if (kind == "working") "on the working (link) scale, " else "",
           "with the covariance of the data fixed at the fitted model",
           if (kind == "gam") " (the smooths, with their smoothing parameters, are in it: anova(model) tests them)")
  }
  list(COEF = COEF, ANOVA = ANOVA)
}
