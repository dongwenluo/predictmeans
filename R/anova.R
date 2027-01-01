## Type II and III tests for the model terms, as car::Anova() computes them.
##
## predictmeans uses these in permmodels(); they are ported from package car
## (Fox & Weisberg, GPL >= 2) for the model classes predictmeans supports, so
## car is not needed. The results equal car::Anova() (see the tests). Classes
## other than lm, glm, lme, gls and merMod get Wald chi-square tests from
## pm_coef() and pm_vcov(), so this also works through the model adapter.
## Kenward-Roger F tests (lmer, test_statistic = "F") use the observed
## information, as everywhere in predictmeans (R/inference.R);
## kr_information = "expected" gives car's (pbkrtest's) values. 'type3_map':
## pm_type3_map() of a fit with the same design, which permutation refits
## (only the response changes) compute once.

## The type of the tests, the one place it is decided: "I"/"II"/"III",
## 1/2/3 or "1"/"2"/"3" (any case) give "I", "II" or "III". 'allowed' limits
## the types a caller supports. Callers pass type[1] (the default vector's first).
pm_anova_type <- function(type, allowed = c("I", "II", "III")) {
  if (length(type) != 1 || is.na(type)) stop("'type' must be one of I, II, III (or 1, 2, 3).", call. = FALSE)
  t <- toupper(trimws(as.character(type)))
  t <- c("1" = "I", "2" = "II", "3" = "III", I = "I", II = "II", III = "III")[t]
  if (is.na(t)) stop("'type' must be one of I, II, III (or 1, 2, 3), not '", type, "'.", call. = FALSE)
  if (!t %in% allowed) {
    stop("Type ", t, " tests are not available here; use type ", paste(allowed, collapse = " or "), ".", call. = FALSE)
  }
  unname(t)
}

pm_anova <- function(model, type = c("II", "III", "2", "3"),
                     test_statistic = c("Chisq", "F", "LR", "Wald"), kr_information = "observed",
                     type3_map = NULL, ddf = c("Kenward-Roger", "Satterthwaite", "KR-average")) {
  ddf <- match.arg(ddf)
  type <- pm_anova_type(type[1], c("II", "III"))
  test_statistic <- match.arg(test_statistic)

  if (inherits(model, c("svyglm", "gee"))) return(pm_anova_gee(model, type, type3_map))
  if (inherits(model, "glm")) {
    if (!test_statistic %in% c("LR", "Wald", "F")) test_statistic <- "LR"
    return(switch(test_statistic,
                  LR = if (type == "II") pm_anova_glm_II(model, "LR") else pm_anova_glm_III(model, "LR", type3_map),
                  F = if (type == "II") pm_anova_glm_II(model, "F") else pm_anova_glm_III(model, "F", type3_map),
                  Wald = pm_anova_wald(model, type, layout = "default", type3_map = type3_map)))
  }
  if (inherits(model, "lm")) return(pm_anova_lm(model, type, type3_map))
  if (inherits(model, "dwreml")) return(pm_anova_dwreml(model, type, ddf))                      # (R/anova-dwreml.R)
  if (inherits(model, "lme")) return(pm_anova_wald(model, type, layout = "lme", type3_map = type3_map))
  if (inherits(model, "merMod")) {
    test <- if (test_statistic == "F") "F" else "Chisq"
    return(pm_anova_wald(model, type, layout = "mer", test = test, kr_information = kr_information,
                         type3_map = type3_map, ddf = ddf))
  }
  pm_anova_wald(model, type, layout = "default", type3_map = type3_map)
}

## car::relatives(): the other terms that contain 'term'.
pm_relatives <- function(term, names, factors) {
  is_relative <- function(term1, term2) all(!(factors[, term1] & (!factors[, term2])))
  if (length(names) == 1) return(NULL)
  which_term <- which(term == names)
  (seq_along(names))[-which_term][vapply(names[-which_term], function(t2) is_relative(term, t2), logical(1))]
}

## car::ConjComp(): basis of the part of span(Z) conjugate to span(X) under 'ip'.
pm_conj_comp <- function(X, Z = diag(nrow(X)), ip = diag(nrow(X))) {
  xq <- qr(t(Z) %*% ip %*% X)
  if (xq$rank == 0) return(Z)
  Z %*% qr.Q(xq, complete = TRUE)[, -(1:xq$rank), drop = FALSE]
}

## Type II hypothesis matrix for one term (car's hyp.term()).
pm_type2_hyp <- function(term, names, assign, fac, I.p, not_aliased, V) {
  which_term <- which(term == names)
  subs_term <- which(assign == which_term)
  rel <- pm_relatives(term, names, fac)
  subs_rel <- unlist(lapply(rel, function(r) which(assign == r)))
  h1 <- I.p[subs_rel, , drop = FALSE][, not_aliased, drop = FALSE]
  h2 <- I.p[c(subs_rel, subs_term), , drop = FALSE][, not_aliased, drop = FALSE]
  H <- if (nrow(h1) == 0) h2 else t(pm_conj_comp(t(h1), t(h2), V))
  H[!apply(H, 1, function(x) all(x == 0)), , drop = FALSE]
}

pm_wald_chisq <- function(H, b, V) pm_wald_quad(H, b, V)

## The Type II or III hypotheses H b = 0 of the terms (b: the estimable coefficients), a matrix per term, without rows
## when nothing can be tested; attribute "map": pm_type3_map() of Type III. assign: the term of each coefficient (NA:
## aliased); V: their covariance (Type II).
pm_anova_hyps <- function(model, type, tt, b_all, assign, V, type3_map = NULL) {
  labs <- labels(tt)
  kept <- !is.na(b_all)
  if (type == "II") {
    I.p <- diag(length(b_all))
    return(lapply(stats::setNames(labs, labs), pm_type2_hyp, labs, assign, attr(tt, "factors"), I.p, kept, V))
  }
  map <- if (is.null(type3_map)) pm_type3_map(model, names(b_all)[kept]) else type3_map
  # (sum-to-zero coding, whatever the model's; with empty cells no intercept test)
  j <- if (attr(tt, "intercept") == 1 && !isTRUE(map$cells)) c(0, seq_along(labs)) else seq_along(labs)
  structure(stats::setNames(lapply(j, function(k) pm_type3_hyp(map, k)), c("(Intercept)", labs)[j + 1]), map = map)
}

## The wording of the F tests in the heading, from the label of their df
pm_anova_f_kind <- function(ddf) {
  switch(ddf, "KR-average" = "Wald F tests (unadjusted F) with Kenward-Roger df, average information",
         "asymptotic (z)" = "Wald F tests with infinite df: chi-square / df",
         paste0("Wald F tests with ", ddf, " df"))
}

pm_response_name <- function(model) deparse(attr(stats::terms(model), "variables")[[2]])

pm_anova_result <- function(df, row_names, col_names, heading) {
  names(df) <- col_names
  row.names(df) <- row_names
  class(df) <- c("anova", "data.frame")
  attr(df, "heading") <- heading
  df
}

## Wald tests: lme (Chisq, Df, Pr), mer (Chisq or KR F), others (Df, Chisq, Pr).
pm_anova_wald <- function(model, type, layout = c("default", "lme", "mer"), test = "Chisq",
                          kr_information = "observed", type3_map = NULL, ddf = "Kenward-Roger") {
  layout <- match.arg(layout)
  tt <- stats::terms(model)
  b_all <- pm_coef(model)
  not_aliased <- !is.na(b_all)
  b <- b_all[not_aliased]
  V <- if (layout == "default" && inherits(model, "glm") && !inherits(model, "gee")) {
    as.matrix(stats::vcov(model))
  } else {
    pm_vcov(model)
  }
  V <- as.matrix(V)
  if (nrow(V) == length(b_all) && length(b) < length(b_all)) V <- V[not_aliased, not_aliased, drop = FALSE]
  PhiA <- NULL
  satt <- layout == "mer" && test == "F" && ddf == "Satterthwaite"
  # "KR-average" (Genstat): Wald/q from the unadjusted covariance, df Kenward-Roger with the average
  # information; "expected": as car::Anova() (pbkrtest). A failed adjustment: Satterthwaite, with a message.
  kr_avg <- layout == "mer" && test == "F" && ddf == "KR-average"
  if (layout == "mer" && test == "F" && !satt) {
    PhiA <- pm_try_vcov_kr(model, if (kr_avg) "average" else kr_information)
    if (is.null(PhiA)) {
      satt <- TRUE; kr_avg <- FALSE; ddf <- "Satterthwaite"
    } else if (!kr_avg) {
      V <- as.matrix(PhiA)
      attributes(V) <- attributes(V)[c("dim", "dimnames")]
    }
  }
  # Satterthwaite: the unadjusted covariance, df by lmerTest's rule (pm_inference())
  inf_s <- if (satt) pm_inference(model, df_method = "Satterthwaite", vcov_adjust = FALSE)
  ftest <- function(H, term) {
    if (satt) {
      r <- inf_s$ftest(H, term)
      return(c(stat = r[[3]], ddf = r[[2]]))
    }
    kr <- pm_kr_ftest(model, H, PhiA)
    if (kr_avg) return(c(stat = pm_waldF(H, b, V), ddf = kr[["ddf"]]))
    c(stat = kr[["stat"]], ddf = kr[["ddf"]])
  }
  mm <- stats::model.matrix(model)
  assign <- attr(mm, "assign")
  if (layout == "lme") {
    valid <- colnames(mm) %in% names(stats::coef(model))
    assign[!not_aliased[seq_along(assign)]] <- NA
    assign <- assign[valid]
  } else {
    assign[!not_aliased] <- NA
  }
  hyps <- pm_anova_hyps(model, type, tt, b_all, assign, V, type3_map)
  map <- attr(hyps, "map")
  names <- names(hyps)
  df <- vapply(hyps, nrow, 1L, USE.NAMES = FALSE)
  res <- vapply(seq_along(hyps), function(i) {
    if (!df[i]) return(c(NA, 0))
    if (test == "F") ftest(hyps[[i]], names[i])[c("stat", "ddf")] else c(pm_wald_chisq(hyps[[i]], b, V), 0)
  }, numeric(2))
  stat <- res[1, ]
  res_df <- res[2, ]
  pval <- if (test == "F") stats::pf(stat, df, res_df, lower.tail = FALSE) else stats::pchisq(stat, df, lower.tail = FALSE)
  resp <- paste("Response:", pm_response_name(model))

  if (layout == "mer") {
    kind <- if (test != "F") "Wald chisquare tests" else pm_anova_f_kind(ddf)
    heading <- c(paste0("Analysis of Deviance Table (Type ", type, " ", kind, ")\n"), resp, pm_cells_note(map))
    if (test == "F") {
      return(pm_anova_result(data.frame(stat, df, res_df, pval), names, c("F", "Df", "Df.res", "Pr(>F)"), heading))
    }
    return(pm_anova_result(data.frame(stat, df, pval), names, c("Chisq", "Df", "Pr(>Chisq)"), heading))
  }
  heading <- c(paste0("Analysis of Deviance Table (Type ", type, " tests)\n"), resp, pm_cells_note(map))
  if (layout == "lme") {
    return(pm_anova_result(data.frame(stat, df, pval), names, c("Chisq", "Df", "Pr(>Chisq)"), heading))
  }
  keep <- df > 0
  pm_anova_result(data.frame(df[keep], stat[keep], pval[keep]), names[keep], c("Df", "Chisq", "Pr(>Chisq)"), heading)
}

## lm: F tests with sums of squares (car's Anova.II.lm / Anova.III.lm).
pm_anova_lm <- function(model, type, type3_map = NULL) {
  if (stats::df.residual(model) == 0) stop("residual df = 0")
  if (stats::deviance(model) < sqrt(.Machine$double.eps)) stop("residual sum of squares is 0 (within rounding error)")
  if (any(is.na(stats::coef(model))) && type == "II") {
    # aliased coefficients: sums of squares by model comparison, as car does
    out <- pm_anova_glm_II(model, "F")
    attr(out, "heading") <- c("Anova Table (Type II tests)\n", attr(out, "heading")[2])
    return(out)
  }
  tt <- stats::terms(model)
  fac <- attr(tt, "factors")
  intercept <- attr(tt, "intercept") == 1
  b_all <- stats::coef(model)
  not_aliased <- !is.na(b_all)
  b <- b_all[not_aliased]
  V <- as.matrix(stats::vcov(model))
  if (nrow(V) == length(b_all)) V <- V[not_aliased, not_aliased, drop = FALSE]
  s2 <- stats::summary.lm(model)$sigma^2                               # (summary() of an aov fit has no sigma)
  map <- NULL
  if (type == "III") map <- if (is.null(type3_map)) pm_type3_map(model, names(b)) else type3_map
  assign <- model$assign
  assign[!not_aliased] <- NA
  I.p <- diag(length(b_all))
  error_df <- stats::df.residual(model)
  error_SS <- stats::deviance(model)
  term_names <- labels(tt)
  if (type == "II") {
    names <- term_names
    SS <- df <- rep(0, length(names))
    for (i in seq_along(names)) {
      H <- pm_type2_hyp(names[i], names, assign, fac, I.p, not_aliased, V)
      if (nrow(H) == 0) { SS[i] <- NA; df[i] <- 0; next }
      SS[i] <- s2 * pm_wald_chisq(H, b, V)
      df[i] <- nrow(H)
    }
    error_SS <- s2 * error_df
  } else {
    off <- intercept && !isTRUE(map$cells)               # empty cells: no intercept test
    names <- if (off) c("(Intercept)", term_names) else term_names
    SS <- df <- rep(0, length(names))
    for (term in seq_along(names)) {
      H <- pm_type3_hyp(map, term - off)       # sum-to-zero coding, whatever the model's
      if (nrow(H) == 0) { SS[term] <- NA; df[term] <- 0; next }
      SS[term] <- s2 * pm_wald_chisq(H, b, V)
      df[term] <- nrow(H)
    }
  }
  f <- (SS/df)/(error_SS/error_df)
  pval <- stats::pf(f, df, error_df, lower.tail = FALSE)
  res <- data.frame(c(SS, error_SS), c(df, error_df), c(f, NA), c(pval, NA))
  pm_anova_result(res, c(names, "Residuals"), c("Sum Sq", "Df", "F value", "Pr(>F)"),
                  c(paste0("Anova Table (Type ", type, " tests)\n"), paste("Response:", pm_response_name(model)),
                    pm_cells_note(map)))
}

## Pieces of a glm (or lm treated as a gaussian glm) needed for refits.
pm_glm_parts <- function(model) {
  X <- stats::model.matrix(model)
  y <- model$y
  if (is.null(y)) y <- stats::model.response(stats::model.frame(model), "numeric")
  wt <- model$prior.weights
  if (is.null(wt)) wt <- stats::weights(model)
  if (is.null(wt)) wt <- rep(1, length(y))
  fam <- if (inherits(model, "glm")) model$family else stats::gaussian()
  ctrl <- if (!is.null(model$control)) model$control else stats::glm.control()
  list(X = X, y = y, wt = wt, offset = model$offset, family = fam, control = ctrl, asgn = attr(X, "assign"))
}

## glm type II: LR or F tests by refitting without the term (car's
## Anova.II.LR.glm / Anova.II.F.glm; F uses the Pearson error estimate).
pm_anova_glm_II <- function(model, test = c("LR", "F")) {
  test <- match.arg(test)
  tt <- stats::terms(model)
  fac <- attr(tt, "factors")
  names <- labels(tt)
  g <- pm_glm_parts(model)
  which_nms <- function(name) which(g$asgn == which(names == name))
  fit <- function(exclude) {
    stats::glm.fit(g$X[, -exclude, drop = FALSE], g$y, g$wt, offset = g$offset,
                   family = g$family, control = g$control)
  }
  n <- length(names)
  stat <- df <- rep(0, n)
  if (test == "LR") {
    dispersion <- summary(model, corr = FALSE)$dispersion
  } else {
    df_res <- stats::df.residual(model)
    error_SS <- sum(stats::residuals(model, "pearson")^2, na.rm = TRUE)
    dispersion <- error_SS/df_res
  }
  for (term in seq_len(n)) {
    rels <- names[pm_relatives(names[term], names, fac)]
    mod1 <- fit(as.vector(unlist(lapply(c(names[term], rels), which_nms))))
    dev1 <- stats::deviance(mod1)
    if (length(rels) == 0) {
      dev2 <- stats::deviance(model)
      dfres2 <- stats::df.residual(model)
    } else {
      mod2 <- fit(as.vector(unlist(lapply(rels, which_nms))))
      dev2 <- stats::deviance(mod2)
      dfres2 <- stats::df.residual(mod2)
    }
    df[term] <- stats::df.residual(mod1) - dfres2
    stat[term] <- if (df[term] == 0) NA else (dev1 - dev2)
  }
  resp <- paste("Response:", pm_response_name(model))
  if (test == "LR") {
    LR <- stat/dispersion
    p <- stats::pchisq(LR, df, lower.tail = FALSE)
    return(pm_anova_result(data.frame(LR, df, p), names, c("LR Chisq", "Df", "Pr(>Chisq)"),
                           c("Analysis of Deviance Table (Type II tests)\n", resp)))
  }
  f <- stat/(dispersion * df)
  p <- stats::pf(f, df, df_res, lower.tail = FALSE)
  res <- data.frame(c(stat, error_SS), c(df, df_res), c(f, NA), c(p, NA))
  pm_anova_result(res, c(names, "Residuals"), c("Sum Sq", "Df", "F value", "Pr(>F)"),
                  c("Analysis of Deviance Table (Type II tests)\n", resp,
                    "Error estimate based on Pearson residuals \n"))
}

## glm type III: LR or F tests from drop1() (car's Anova.III.LR.glm / Anova.III.F.glm).
## The term's columns are dropped from the sum-to-zero design (pm_type3_map()),
## so the tests do not depend on the model's contrasts.
pm_anova_glm_III <- function(model, test = c("LR", "F"), type3_map = NULL) {
  test <- match.arg(test)
  if (any(is.na(stats::coef(model)))) {
    stop("Type III likelihood ratio tests need a complete design; with empty cells (aliased coefficients) use ",
         "test_statistic = \"Wald\" (the hypotheses on the cells with data) or type = \"II\".", call. = FALSE)
  }
  Source <- labels(stats::terms(model))
  n <- length(Source)
  stat <- df <- rep(0, n)
  g <- pm_glm_parts(model)
  map <- if (is.null(type3_map)) pm_type3_map(model, names(stats::coef(model))) else type3_map
  for (term in seq_len(n)) {
    drop <- map$assign == term
    f1 <- stats::glm.fit(map$Xs[, !drop, drop = FALSE], g$y, g$wt, offset = g$offset, family = g$family,
                         control = g$control)
    df[term] <- sum(drop)
    stat[term] <- stats::deviance(f1)
  }
  resp <- paste("Response:", pm_response_name(model))
  if (test == "LR") {
    dispersion <- summary(model, corr = FALSE)$dispersion
    LR <- ifelse(df == 0, NA, stat/dispersion - stats::deviance(model)/dispersion)
    p <- stats::pchisq(LR, df, lower.tail = FALSE)
    return(pm_anova_result(data.frame(LR, df, p), Source, c("LR Chisq", "Df", "Pr(>Chisq)"),
                           c("Analysis of Deviance Table (Type III tests)\n", resp)))
  }
  df_res <- stats::df.residual(model)
  error_SS <- sum(stats::residuals(model, "pearson")^2, na.rm = TRUE)
  dispersion <- error_SS/df_res
  SS <- stat - stats::deviance(model)
  f <- ifelse(df == 0, NA, (SS/df)/dispersion)
  p <- stats::pf(f, df, df_res, lower.tail = FALSE)
  res <- data.frame(c(SS, error_SS), c(df, df_res), c(f, NA), c(p, NA))
  pm_anova_result(res, c(Source, "Residuals"), c("Sum Sq", "Df", "F values", "Pr(>F)"),
                  c("Analysis of Deviance Table (Type III tests)\n", resp,
                    "Error estimate based on Pearson residuals \n"))
}

## Type I (sequential) hypotheses of lmerTest: for each term, the rows of the
## Doolittle factor of X'X in the term's columns, i.e. the rows of the
## Cholesky factor R of X'X scaled to a unit diagonal (the scaling does not
## change a Wald F, but the Satterthwaite df of several rows depend on it).
## Returns a list of L matrices named by term.
pm_type1_L <- function(X, labels, asgn = attr(X, "assign")) {
  R <- chol(crossprod(as.matrix(X)))
  R <- R / diag(R)
  out <- lapply(seq_along(labels), function(j) R[asgn == j, , drop = FALSE])
  names(out) <- labels
  out[vapply(out, nrow, 1L) > 0]
}

## The tables lmerTest prints for an lmer fit, from predictmeans' own
## Satterthwaite df (R/satterthwaite.R; equal to lmerTest's): the
## coefficients (Estimate, Std. Error, df, t value, Pr(>|t|)) and the type I
## ANOVA (Sum Sq, Mean Sq, NumDF, DenDF, F value, Pr(>F); sums of squares as
## lmerTest's, F x sigma^2 x NumDF). No lmerTest object is needed.
pm_lmer_tables <- function(model) {
  b <- lme4::fixef(model)
  V <- as.matrix(stats::vcov(model))
  parts <- pm_satt_parts(model)
  se <- sqrt(diag(V))
  dfc <- pm_satt_ddf(diag(length(b)), parts)
  tv <- b/se
  coefT <- cbind(Estimate = b, "Std. Error" = se, df = dfc, "t value" = tv, "Pr(>|t|)" = 2*stats::pt(-abs(tv), dfc))
  rownames(coefT) <- names(b)
  list(coef = coefT, anova = pm_lmer_type1(model, "Satterthwaite", parts = parts))
}

## Type I (sequential) F tests of an lmer fit. basis = "design" (default):
## hypotheses built from X'X (pm_type1_L()), as SAS PROC MIXED HTYPE=1 and
## lmerTest; they depend on the design only. basis = "fitted": from
## X'V^-1X, the GLS fit (the rows of the Cholesky factor of vcov^-1 that go
## with each term), as Genstat's "sequentially adding terms": each term
## after the earlier ones in the mixed model's own fit; the parts add up to
## the whole Wald statistic, and the hypotheses move with the estimated
## variances. The two always agree for the last term, and for a term
## orthogonal to the random effects (replicates in dev/sas/type1-exam8.2.sas). ddf: "Kenward-Roger" (adjusted covariance and
## scaled F, = SAS DDFM=KR), "Satterthwaite" (= SAS DDFM=SATTERTHWAITE),
## "KR-average" (Wald/q unadjusted with Kenward-Roger df from the average
## information, as Genstat). A failed adjustment falls back to Satterthwaite.
pm_lmer_type1 <- function(model, ddf = "Kenward-Roger", basis = "design", parts = NULL) {
  X <- lme4::getME(model, "X")
  labs <- attr(stats::terms(model), "term.labels")
  b <- lme4::fixef(model)
  V <- as.matrix(stats::vcov(model))
  Ls <- if (basis == "fitted") pm_type1_L_fitted(V, attr(X, "assign"), labs) else pm_type1_L(X, labs)
  PhiA <- switch(ddf, "Kenward-Roger" = pm_try_vcov_kr(model),
                 "KR-average" = pm_try_vcov_kr(model, "average"), NULL)
  if (is.null(PhiA)) ddf <- "Satterthwaite"
  if (ddf == "Satterthwaite" && is.null(parts)) parts <- pm_satt_parts(model)
  ft <- vapply(Ls, function(L) {
    if (ddf == "Satterthwaite") return(c(pm_waldF(L, b, V), nrow(L), pm_satt_Fddf(L, parts)))
    k <- pm_kr_ftest(model, L, PhiA)
    c(if (ddf == "KR-average") pm_waldF(L, b, V) else k[["stat"]], k[["ndf"]], k[["ddf"]])
  }, numeric(3))
  Fv <- ft[1, ]; q <- ft[2, ]; dd <- ft[3, ]
  ms <- Fv * stats::sigma(model)^2
  aT <- data.frame(ms * q, ms, q, dd, Fv, stats::pf(Fv, q, dd, lower.tail = FALSE), row.names = names(Ls))
  names(aT) <- c("Sum Sq", "Mean Sq", "NumDF", "DenDF", "F value", "Pr(>F)")
  method <- switch(ddf, "Kenward-Roger" = "Kenward-Roger's method",
                   "KR-average" = "Kenward-Roger df (average information), unadjusted F",
                   "Satterthwaite's method")
  attr(aT, "heading") <- paste0("Type I Analysis of Variance Table with ", method,
                                if (basis == "fitted") "\nSequential hypotheses from the fitted model (X'V^-1 X), as Genstat")
  class(aT) <- c("anova", "data.frame")
  aT
}

## The upper triangular R with R'R = V^-1. V is not inverted: V = U U' with U upper triangular (Cholesky from the last
## coefficient to the first), R = U^-1. With raw years as covariate chol(solve(V)) had sequential F values wrong by 0.7%
## (1.2% on another machine), and with values near 20000 it stopped; this way the error is below 1e-4 there.
pm_inv_chol <- function(V) {
  V <- as.matrix(V)
  r <- rev(seq_len(nrow(V)))
  U <- t(chol(V[r, r, drop = FALSE]))[r, r, drop = FALSE]
  R <- backsolve(U, diag(nrow(V)))
  dimnames(R) <- dimnames(V)
  R
}

## Type I hypotheses from the GLS fit: with R the upper Cholesky factor of
## vcov^-1 (= X'V^-1X / sigma^2), (R b)[term k] are the sequential parts, so
## the rows of R for term k are its hypothesis. 'assign': term of each
## coefficient (0 = intercept).
pm_type1_L_fitted <- function(V, assign, labs) {
  # (rows with a unit diagonal, as pm_type1_L(): with R V R' = I the eigen-directions, and so the Satterthwaite df,
  # were those of the rounding error)
  R <- pm_inv_chol(V)
  R <- R/diag(R)
  dimnames(R) <- list(colnames(V), colnames(V))
  k <- sort(unique(assign[assign > 0]))
  stats::setNames(lapply(k, function(j) R[assign == j, , drop = FALSE]), labs[k])
}

## Wald F of each hypothesis L b = 0 (q = rows of L), with covariance V.
## Returns a one-column matrix "F value" with a row per hypothesis.
pm_type1_F <- function(Ls, b, V) {
  V <- as.matrix(V)
  Fv <- vapply(Ls, function(L) pm_waldF(L, b, V), numeric(1))
  matrix(Fv, ncol = 1, dimnames = list(names(Ls), "F value"))
}

## Type III hypotheses that do not depend on the model's contrasts.
##
## A term's Type III hypothesis is that its coefficients are zero when the
## factors are coded with sum-to-zero contrasts (SAS's Type 3 for complete
## data; car::Anova() gives it only for models fitted with such contrasts:
## with R's default treatment contrasts it tests each main effect at the
## first level of the other factors). Both codings span the same fitted
## values, so the sum-to-zero coefficients are a linear function of the
## model's own, beta_sum = B beta with B = (X_sum' X_sum)^-1 X_sum' X, and the
## hypothesis of term j is B[term j, ] beta = 0: no refit.
## Returns list(B, assign (term of each row of B; 0 = intercept), Xs (the
## sum-to-zero design, rows as the model frame)).
pm_type3_map <- function(model, coef_names, cells = FALSE) {
  tt <- pm_fixed_only_terms(model)
  tt <- stats::delete.response(tt)
  # an offset is not part of any hypothesis, and glmmTMB's frame does not hold
  # its variables (only "offset(o)"): leave it out of the rebuilt design
  if (!is.null(attr(tt, "offset"))) tt <- pm_terms_no_offset(tt)
  dat <- pm_design_data(model)
  # (log(x), scale(x): taken from the model frame, not computed again: it does not hold x, and another x could be found)
  v <- vapply(as.list(attr(tt, "variables"))[-1], pm_term_text, "")
  if (!inherits(model, pm_data_classes) && length(v) && all(v %in% names(dat))) {
    attr(tt, "predvars") <- as.call(c(quote(list), lapply(v, as.name)))
  }
  # (a level without data is not in the fit: lme and gls keep contrasts of the levels they used)
  mf <- stats::model.frame(tt, dat, na.action = stats::na.omit, drop.unused.levels = TRUE)
  facs <- names(mf)[vapply(mf, pm_is_factor, logical(1))]
  ctr <- pm_contrasts(model)
  if (inherits(model, "merMod")) ctr <- attr(lme4::getME(model, "X"), "contrasts")
  ctr <- ctr[intersect(names(ctr), facs)]
  X <- stats::model.matrix(tt, mf, contrasts.arg = if (length(ctr)) ctr)
  if (!all(coef_names %in% colnames(X))) stop("cannot rebuild the model matrix for Type III tests", call. = FALSE)
  Xf <- X                                                     # (with the columns of aliased coefficients)
  X <- X[, coef_names, drop = FALSE]
  Xs <- stats::model.matrix(tt, mf, contrasts.arg = if (length(facs)) stats::setNames(rep(list("contr.sum"), length(facs)), facs))
  qs <- qr(Xs)
  # empty cells (aliased coefficients): no sum-to-zero map; the hypotheses
  # on the cells with data instead
  # (cells = TRUE: the same way for a design without empty cells, to check it)
  if (cells || qs$rank < ncol(Xs) || qr(X)$rank < ncol(Xs)) {
    return(pm_type3_map_cells(model, coef_names, tt, mf, facs, ctr, Xf))
  }
  B <- qr.coef(qs, X)
  if (!pm_same_cols(Xs %*% B, X)) stop("cannot map the model's coefficients to sum-to-zero contrasts")
  dimnames(B) <- list(colnames(Xs), coef_names)
  list(B = B, assign = attr(Xs, "assign"), Xs = Xs)
}

## The terms of the fixed effects: without the random terms (lmer) or the variables of the smooths (gam).
pm_fixed_only_terms <- function(model) {
  if (inherits(model, "merMod")) return(stats::terms(model, fixed.only = TRUE))
  if (inherits(model, c("gam", "scam")) && inherits(model$pterms, "terms")) return(model$pterms)
  if (inherits(model, "gam") && is.list(model$pterms)) return(model$pterms[[1]])       # (the first linear predictor)
  if (inherits(model, "dwreml")) return(pm_fixed_terms(model))
  stats::terms(model)
}

## The rows of the fit with the variables of the fixed effects: the data for lme, gls and dwreml, else the model frame
## (where log(x) is a column). And the design matrix of the fixed effects, with its "assign".
pm_data_classes <- c("lme", "gls", "dwreml")
pm_design_data <- function(model) {
  if (inherits(model, "dwreml")) return(pm_data(model))
  if (inherits(model, pm_data_classes)) return(pm_get_data(model))
  mf <- stats::model.frame(model)
  if (is.data.frame(mf)) mf else pm_fit_rows(model)                  # (gee::gee())
}
pm_design_X <- function(model) {
  if (inherits(model, "dwreml")) return(pm_dw_base(model)$X)
  if (inherits(model, "merMod")) lme4::getME(model, "X") else stats::model.matrix(model)
}

## The Type III hypothesis matrix of term j (0 = intercept), from pm_type3_map().
pm_type3_hyp <- function(map, j) {
  if (isTRUE(map$cells)) return(if (j == 0) matrix(0, 0, length(map$coef)) else map$hyp[[j]])
  H <- map$B[map$assign == j, , drop = FALSE]
  H[apply(abs(H), 1, max) > 1e-12, , drop = FALSE]
}

## Type III contrasts of a nested term, as SAS's B(A): the factors of the
## term that are nested in other factors of the model are compared within
## each combination of those (outer) factors, on the estimable cells
## (combinations absent by design are not empty cells). Nested by the model:
## a factor of the term without a lower-order term (contcompf:standard without
## standard, A + A:B). Nested in the data only: a main effect T whose levels
## each occur with one level of another main effect G (y ~ G + T, 'nested' from
## pm_nested_pairs()); T is then tested within G, as in G/T, not as the
## equality of all its levels, which would include the differences of G.
## NULL for a term that is not nested (the crossed rule).
pm_type3_nested_C <- function(term, labs, fct, est, nested = list(), dat = NULL) {
  vars <- unlist(strsplit(term, ":"))
  if (length(vars) < 2) {
    outer <- unique(vapply(Filter(function(p) p$b == vars && p$a %in% labs, nested), `[[`, "", "a"))
    if (!length(outer) || is.null(dat)) return(NULL)
    lk <- unique(dat[c(vars, outer)])
    i <- match(as.character(fct[[vars]]), as.character(lk[[vars]]))
    key <- do.call(paste, c(lapply(lk[i, outer, drop = FALSE], as.character), sep = "\r"))
  } else {
    lower <- labs[vapply(strsplit(labs, ":"), function(s) length(s) < length(vars) && all(s %in% vars), logical(1))]
    outer <- intersect(vars, unlist(strsplit(lower, ":")))
    if (length(outer) == length(vars)) return(NULL)
    key <- if (length(outer)) do.call(paste, c(lapply(fct[outer], as.character), sep = "\r")) else rep("", length(est))
  }
  rows <- lapply(unique(key[est]), function(g) {
    i <- which(est & key == g)
    if (length(i) < 2) return(NULL)
    m <- matrix(0, length(i) - 1, length(est))
    for (k in seq_len(length(i) - 1)) m[k, i[c(k, k + 1)]] <- c(1, -1)
    m
  })
  do.call(rbind, c(list(matrix(0, 0, length(est))), rows))
}

## Type III hypotheses of the terms with covariates (x, A:x) of a rank-deficient fit. The coefficients with the same
## covariates (x, A:x, B:x) are a factor model of the slopes, so the sum-to-zero map of pm_type3_map() is found on a
## grid of all levels of their factors, which has no empty cells. A hypothesis is kept when the data can estimate it
## (Xf: the design with its aliased columns); of a term within no other, the part of it that the data can estimate.
## Returns a list of hypothesis matrices by term (NULL: none).
pm_type3_numeric <- function(tt, mf, facs, ctr, Xf, coef_names) {
  labs <- attr(tt, "term.labels")
  fac <- pm_frame_factors(tt, mf)
  if (!length(labs)) return(list())
  asgn <- attr(Xf, "assign")
  num <- lapply(labs, function(k) setdiff(rownames(fac)[fac[, k] > 0], facs))
  key <- vapply(num, paste, "", collapse = "\r")
  alias <- pm_alias_null(Xf)
  out <- list()
  for (g in setdiff(unique(key), "")) {
    block <- which(key == g)
    v <- num[[block[1]]]
    fv <- intersect(facs, rownames(fac)[rowSums(fac[, block, drop = FALSE]) > 0])
    rows <- which(!duplicated(mf[v]))
    rows <- rows[unique(round(seq(1, length(rows), length.out = 25)))]
    grid <- expand.grid(c(list(.row = rows), lapply(mf[fv], function(x) match(unique(x), x))))
    if (nrow(grid) > 1e5) next
    d <- mf[grid$.row, , drop = FALSE]
    for (k in fv) d[[k]] <- mf[[k]][grid[[k]]]
    attr(d, "terms") <- attr(mf, "terms")
    cols <- which(asgn %in% block)
    G <- stats::model.matrix(tt, d, contrasts.arg = if (length(ctr)) ctr)
    if (!identical(colnames(G), colnames(Xf))) next
    Gs <- stats::model.matrix(tt, d, contrasts.arg = if (length(facs)) {
      stats::setNames(rep(list("contr.sum"), length(facs)), facs)
    })
    as <- attr(Gs, "assign")
    Gs <- Gs[, as %in% block, drop = FALSE]
    as <- as[as %in% block]
    qs <- qr(Gs)
    B <- qr.coef(qs, G[, cols, drop = FALSE])
    if (qs$rank < ncol(Gs) || !pm_same_cols(Gs %*% B, G[, cols, drop = FALSE])) next
    for (j in block) {
      L <- matrix(0, sum(as == j), ncol(Xf), dimnames = list(NULL, colnames(Xf)))
      L[, cols] <- B[as == j, , drop = FALSE]
      est <- pm_estimable_part(L, alias)
      if (!identical(est, L)) {
        if (length(pm_relatives(labs[j], labs, fac))) next
        L <- est
      }
      if (nrow(L)) out[[labs[j]]] <- pm_indep_rows(L)[, coef_names, drop = FALSE]
    }
  }
  out
}

## The null space of a design with aliased columns, on the scale of its columns (a column of zeros, the cell without
## data of an interaction, keeps scale 1). The columns are aliased as lm() and lme4 decide it, by qr() with a
## tolerance of 1e-7: the eigenvalues of X'X took year and year^2 of 2001 to 2004 as aliased, which lm() estimates.
pm_alias_null <- function(X) {
  scale <- sqrt(colSums(X^2))
  scale[scale == 0] <- 1
  Z <- sweep(X, 2, scale, "/")
  q <- qr(Z)
  drop <- q$pivot[seq_len(ncol(X)) > q$rank]
  keep <- q$pivot[seq_len(q$rank)]
  N <- matrix(0, ncol(X), length(drop))
  if (!length(drop)) return(list(scale = scale, Null = N))
  N[keep, ] <- -backsolve(qr.R(q)[seq_along(keep), seq_along(keep), drop = FALSE],
                          qr.qty(q, Z[, drop, drop = FALSE])[seq_along(keep), , drop = FALSE])
  N[cbind(drop, seq_along(drop))] <- 1
  list(scale = scale, Null = qr.Q(qr(N)))
}

## The part of the hypotheses in the rows of L (coefficients of the design) that the data can estimate: L itself when
## they can estimate all of it.
pm_estimable_part <- function(L, alias) {
  Z <- sweep(L, 2, alias$scale, "/")
  size <- sqrt(rowSums(Z^2))
  size[size == 0] <- 1
  off <- (Z / size) %*% alias$Null
  if (!any(abs(off) > 1e-7)) return(L)
  e <- svd(off, nu = nrow(L))
  crossprod(e$u[, setdiff(seq_len(nrow(L)), which(e$d > 1e-7)), drop = FALSE], L / size)
}

## The 'factors' of a terms object with its rows named as the columns of the model frame (a variable `my x` has
## backticks in the first only).
pm_frame_factors <- function(tt, mf) {
  fac <- attr(tt, "factors")
  if (is.matrix(fac)) rownames(fac) <- names(mf)[seq_len(nrow(fac))]
  fac
}

## The heading line of a Type III table on the cells with data.
pm_cells_note <- function(map) {
  if (!isTRUE(map$cells) || isFALSE(map$empty)) return(character(0))
  "\nEmpty cells: each term is tested on the cells with data (see ?anova.lmerMod)"
}

## Type III hypotheses when cells are empty (aliased coefficients), where the
## sum-to-zero map does not exist. Each term's hypothesis is written on its
## means (Kmatrix(), equal weights), as for complete data:
##  * its contrasts: for each factor of the term the differences of
##    consecutive levels, multiplied across the factors (main effects: the
##    differences among the term's means; interactions: the interaction
##    contrasts of the cells);
##  * those of them that use no empty cell of the term (an interaction with
##    an empty cell loses one df per independent empty cell, as SAS Type III
##    and IV);
##  * means that average over empty cells of other factors: compared on the
##    cells all the means have (pm_common_rows(), R/empty-cells.R), the
##    hypotheses of pm_joint().
## Everything is done on the design alone: the factor terms are fitted to the
## cells with data (factors made in the formula, such as factor(dose), are
## columns like the others), and each hypothesis is written in the columns of
## the fit. Terms with covariates: pm_type3_numeric(). A term whose means have
## no cell in common is not tested (NA). Returns list(cells = TRUE, hyp (per term, in the
## columns 'coef_names'), coef, over (the common cells, per term)).
pm_type3_map_cells <- function(model, coef_names, tt, mf, facs, ctr, Xf) {
  labs <- attr(tt, "term.labels")
  written <- rownames(attr(tt, "factors"))                             # (`my A`: in the names of the coefficients)
  fac <- pm_frame_factors(tt, mf)
  is_fac <- vapply(labs, function(k) all(rownames(fac)[fac[, k] > 0] %in% facs), NA)
  numeric_hyp <- pm_type3_numeric(tt, mf, facs, ctr, Xf, coef_names)
  # The factor terms alone, on the cells with data: their means are those at covariate = 0, as in the sum-to-zero map of
  # a full-rank fit. Factors made in the formula (factor(dose)) are columns like the others, under plain names.
  fvars <- facs[facs %in% rownames(fac)[rowSums(fac[, is_fac, drop = FALSE]) > 0]]
  plain <- stats::setNames(sprintf(".pm_f%d_", seq_along(fvars)), fvars)
  dat <- as.data.frame(lapply(stats::setNames(fvars, plain), function(v) {
    x <- if (is.factor(mf[[v]])) mf[[v]] else factor(mf[[v]])
    attr(x, "contrasts") <- ctr[[v]]
    x
  }), optional = TRUE)
  dat <- if (length(fvars)) unique(dat) else data.frame(row.names = 1)          # (covariates only: one cell)
  dat <- dat[rep(seq_len(nrow(dat)), 2), , drop = FALSE]
  dat$.pm_y <- as.numeric(seq_len(nrow(dat)))
  vars_of <- lapply(stats::setNames(labs, labs), function(k) rownames(fac)[fac[, k] > 0])
  short <- vapply(vars_of[is_fac], function(v) paste(plain[v], collapse = ":"), "")
  cells <- stats::lm(stats::reformulate(if (length(short)) unname(short) else "1", ".pm_y",
                                        intercept = attr(tt, "intercept") == 1), data = dat)
  short[] <- labels(stats::terms(cells))                              # (its order of the variables: B:A may be A:B)
  # its coefficients as those of the design: by name, whatever the order of the variables in an interaction
  asgn <- attr(Xf, "assign")
  own <- which(asgn == 0 | asgn %in% which(is_fac))
  Xc <- stats::model.matrix(cells)
  written <- written[match(fvars, rownames(fac))]
  parts <- function(nm, from) vapply(strsplit(nm, ":", fixed = TRUE), function(s) {
    if (from) s <- Reduce(function(a, k) sub(plain[[k]], written[k], a, fixed = TRUE), seq_along(plain), s)
    paste(sort(s), collapse = ":")
  }, "")
  pos <- match(parts(as.character(colnames(Xc)), TRUE), parts(colnames(Xf)[own], FALSE))    # (~ 0 + x: no columns)
  own <- own[pos]
  kept <- !is.na(stats::coef(cells))
  M <- if (!anyNA(pos) && !anyDuplicated(pos)) qr.coef(qr(Xc[, kept, drop = FALSE]), Xc)
  alias <- pm_alias_null(Xf)
  # a hypothesis on the coefficients of 'cells' as one on those of the model: the part of it the data can estimate
  to_model <- function(H) {
    H[abs(H) < 1e-10 * max(1, abs(H))] <- 0
    H <- H[rowSums(abs(H)) > 0, , drop = FALSE]
    if (!nrow(H)) return(none)
    L <- matrix(0, nrow(H), ncol(Xf), dimnames = list(NULL, colnames(Xf)))
    L[, own] <- H %*% M
    L <- pm_estimable_part(L, alias)
    L[abs(L) < 1e-10] <- 0
    L <- L[rowSums(abs(L)) > 0, coef_names, drop = FALSE]
    if (nrow(L)) pm_indep_rows(L) else none
  }
  none <- matrix(0, 0, length(coef_names), dimnames = list(NULL, coef_names))
  model_labs <- labs
  labs <- unname(short)
  fvars <- unname(plain)
  nested <- pm_nested_pairs(dat, fvars)                        # b nested in a, from the data
  over <- stats::setNames(rep(NA_character_, length(labs)), labs)
  cell_names <- names(stats::coef(cells))[kept]
  hyp <- lapply(labs, function(term) {
    vars <- unlist(strsplit(term, ":"))
    km <- tryCatch(suppressWarnings(suppressMessages(Kmatrix(cells, term))), error = function(e) NULL)
    if (is.null(km) || is.null(M)) return(none)
    K <- km$K
    if (!all(cell_names %in% colnames(K))) return(none)
    K <- K[, cell_names, drop = FALSE]
    est <- attr(km$K, "estimable")
    if (is.null(est)) est <- rep(TRUE, nrow(K))
    est <- est & !apply(K, 1, function(r) any(is.na(r)))
    K[!est, ] <- 0
    fct <- km$fctnames[vars]
    C <- pm_type3_nested_C(term, labs, fct, est, nested, dat)
    if (is.null(C)) {
      # the term's contrasts: differences of consecutive levels, multiplied
      D <- lapply(vars, function(v) {
        lv <- levels(factor(fct[[v]]))
        m <- matrix(0, length(lv) - 1, length(lv))
        if (length(lv) > 1) for (k in seq_len(length(lv) - 1)) m[k, c(k, k + 1)] <- c(1, -1)
        list(m = m, idx = match(as.character(fct[[v]]), lv))
      })
      combos <- expand.grid(lapply(D, function(d) seq_len(nrow(d$m))))
      if (!nrow(combos)) return(none)
      C <- t(vapply(seq_len(nrow(combos)), function(r) {
        Reduce(`*`, lapply(seq_along(D), function(f) D[[f]]$m[combos[r, f], D[[f]]$idx]))
      }, numeric(nrow(K))))
      if (nrow(K) == 1) C <- matrix(C, ncol = 1)
      # only the contrasts that use no empty cell of the term
      if (any(!est)) {
        W <- MASS::Null(C[, !est, drop = FALSE])
        if (!ncol(W)) return(none)
        C <- t(W) %*% C
      }
    } else if (!nrow(C)) {
      return(none)
    }
    # means over empty cells of other factors: on the cells all of them have
    cr <- pm_common_rows(km$empty_cells, C, C %*% K, cell_names, together = TRUE)
    if (any(cr$na)) {
      over[term] <<- "none"
      return(none)
    }
    if (any(cr$sub)) over[term] <<- cr$over[which(cr$sub)[1]]
    to_model(cr$L)
  })
  # by the terms of the model; 'over' names the factors as the model does
  for (k in names(plain)) over <- gsub(plain[[k]], k, over, fixed = TRUE)
  all_hyp <- lapply(model_labs, function(k) {
    if (is_fac[[k]]) hyp[[match(short[[k]], labs)]] else if (is.null(numeric_hyp[[k]])) none else numeric_hyp[[k]]
  })
  all_over <- stats::setNames(rep(NA_character_, length(model_labs)), model_labs)
  all_over[is_fac] <- unname(over)
  list(cells = TRUE, hyp = all_hyp, coef = coef_names, over = all_over,
       empty = identical(as.vector(pm_design_balance(model)), "empty"))
}

#' ANOVA Tables for lmer and dwreml Fits with Kenward-Roger or Satterthwaite df
#'
#' @description
#' \code{anova()} of a single \code{lmer} fit (and of a gaussian \code{\link{semireg}} fit, \code{fit$semer}), or of
#' a \code{dwreml} fit (ASReml-R syntax, any variance structure), gives
#' F tests with denominator degrees of freedom, computed by the package's own code: Type III tests with
#' Kenward-Roger df by default, as SAS PROC MIXED \code{DDFM=KR}. This replaces the tables of \pkg{lmerTest}, which
#' predictmeans attached before 2.0. With several models, \code{anova(m1, m2)} is lme4's likelihood ratio comparison,
#' unchanged. The method is registered when predictmeans is loaded (also by \code{predictmeans::}), so from then on
#' \code{anova()} of one \code{lmerMod} fit gives this table in place of lme4's (no df, no p-values) for the whole
#' session; lme4's own table (sequential sums of squares, no df) stays available as \code{lme4:::anova.merMod(fit)}.
#' @details
#' Type III hypotheses do not depend on the contrasts the model was fitted with (sum-to-zero coding, as SAS Type 3).
#' With empty cells (aliased coefficients) each term is tested on the cells with data: an interaction by its
#' contrasts that use no empty cell (one df fewer per empty cell), a main effect whose means average over empty
#' cells on the cells its means share, as \code{\link{pm_joint}}; the table says so, and the intercept is not tested. A
#' covariate, and its interactions, are tested as with complete data where the data can estimate the hypothesis, else
#' the row is NA (two covariates that measure the same thing);
#' Type II are those of \code{car::Anova()}; Type I (sequential) are by default those of SAS (\code{HTYPE=1}) and
#' lmerTest, built from \eqn{X'X}, so they depend on the design only. Genstat's "sequentially adding terms" builds
#' them from \eqn{X'V^{-1}X} (\code{type1_basis = "fitted"}): each term after the earlier ones in the mixed model's
#' own fit, with parts that add up to the whole Wald statistic, but hypotheses that move with the estimated
#' variances. With unbalanced data the two can differ for every term but the last.
#' Kenward-Roger F tests use the adjusted covariance of the fixed effects (\code{pbkrtest}'s, observed information);
#' a variance component estimated as zero is left out of the adjustment, as in SAS. \code{ddf = "lme4"} gives lme4's
#' own table (sums of squares and F values without df or p-values).
#'
#' With \pkg{lmerTest} attached, \code{lmer()} is lmerTest's and its fits are of class \code{lmerModLmerTest}: their
#' \code{anova()} and \code{summary()} are lmerTest's (Satterthwaite by default), and this method applies to fits of
#' \code{lme4::lmer()}. Everything else in predictmeans works the same with either class.
#' @param object An \code{lmer} fit (class \code{lmerMod}) or a \code{dwreml} fit.
#' @param ... \code{lmer}: other fitted models, then lme4's comparison of the models. \code{dwreml}: not used.
#' @param type \code{"III"} (default), \code{"II"} or \code{"I"}; also \code{3}, \code{2}, \code{1}.
#' @param ddf \code{"Kenward-Roger"} (default; adjusted covariance and scaled F, as SAS \code{DDFM=KR}),
#'   \code{"Satterthwaite"}, \code{"KR-average"} (F = Wald/numerator df from the unadjusted covariance, with
#'   Kenward-Roger df from the average information, as Genstat), \code{"lme4"} (\code{lmer} only) or
#'   \code{"residual"} (\code{dwreml} only).
#' @param type1_basis For \code{type = "I"}: \code{"design"} (default) builds the sequential hypotheses from
#'   \eqn{X'X}, as SAS and lmerTest; \code{"fitted"} from \eqn{X'V^{-1}X}, as Genstat's "sequentially adding
#'   terms". \code{type = "I", type1_basis = "fitted", ddf = "KR-average"} gives Genstat's Wald and F
#'   statistics, and \code{type = "II", ddf = "KR-average"} its "dropping individual terms". Genstat prints every
#'   term's Type II d.d.f. in its sequential table too; here each test has the d.d.f. of its own hypothesis.
#' @param advice Logical: add a note on the choice of type when the data are unbalanced or have empty cells
#'   (default \code{TRUE}).
#' @section dwreml fits:
#' The hypotheses are those of an \code{lmer} fit and the tables equal those of \code{lmer} where it can fit the model;
#' covariance and df are those of \code{\link{predictmeans}} for these fits: Kenward-Roger without its second-derivative
#' term (SAS \code{DDFM=KR(FIRSTORDER)}). dwreml's own \code{Wald()} gives chi-square tests, too liberal in small
#' trials; its statistics are \code{Df * F} with \code{ddf = "KR-average"}: the sequential ones of \code{type = "I",
#' type1_basis = "fitted"}, the conditional ones of \code{type = "II"}. \code{ddf = "residual"} skips the
#' evaluations Kenward-Roger df need: quick in a large trial, but the SEs are unadjusted and the tests liberal. To
#' compare the variance models of two fits with the same fixed effects use \code{dwreml::lrt()}.
#' @section Which type of test:
#' With balanced data (equal numbers in all cells) Types I, II and III give the same tests. With unbalanced data:
#' \describe{
#' \item{Type I}{sequential: each term adjusted for the terms before it, so the order in the formula matters. Use
#'   it when the order is meaningful, e.g. a block or a covariate to be removed first.}
#' \item{Type II}{each term adjusted for all terms that do not contain it (the principle of marginality). The most
#'   powerful tests of main effects when the interactions are negligible; with an interaction present the main
#'   effects are not well defined.}
#' \item{Type III}{each term adjusted for all others, testing equally weighted cell means; meaningful with an
#'   interaction present, and here independent of the model's contrasts. A covariate in an interaction makes the
#'   other terms be tested at covariate = 0: centre it.}
#' }
#' With empty cells no type answers the question of a main effect over all cells: Type III uses the cells with
#' data (and says so). State the comparisons of interest on the cell means instead, with \code{\link{pm_joint}} or
#' \code{\link{predictmeans}}.
#' @return An \code{anova} table: for each term the numerator df, the denominator df (column heading names the
#'   method), the F value and its p-value. With \code{advice = TRUE} a note on the type is kept in
#'   \code{attr(, "advice")} (read it with \code{\link{advice}}).
#' @seealso \code{\link{anova.semireg}}, \code{\link{pm_joint}}, \code{\link{df_term}}, \code{\link{permmodels}}
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#' anova(fm)
#' anova(fm, ddf = "Satterthwaite")
#' anova(fm, type = "I")
#' @exportS3Method anova lmerMod
anova.lmerMod <- function(object, ..., type = c("III", "II", "I"),
                          ddf = c("Kenward-Roger", "Satterthwaite", "KR-average", "lme4"),
                          type1_basis = c("design", "fitted"), advice = TRUE) {
  # several models: lme4's comparison, by NextMethod() so that lme4 sees the
  # original call (model names), also when lmerTest's anova() hands on to here
  if (length(list(...))) return(NextMethod())
  object <- pm_unpad(object)
  type <- pm_anova_type(type[1])
  ddf <- pm_anova_ddf(object, match.arg(ddf))
  type1_basis <- match.arg(type1_basis)
  if (ddf == "lme4") return(utils::getS3method("anova", "merMod", envir = asNamespace("lme4"))(object))
  out <- if (type == "I") pm_anova_type1(object, ddf, type1_basis) else pm_anova(object, type = type, test_statistic = "F", ddf = ddf)
  if (isTRUE(advice)) out <- pm_anova_add_advice(out, object, type)
  out
}

## The df method of anova() for an lmer fit: Kenward-Roger needs a REML fit
## (as pm_df_rule.lmerMod() decides for means); an ML fit gets Satterthwaite,
## with a message, never a Kenward-Roger label on an ML table.
pm_anova_ddf <- function(model, ddf) {
  if (ddf %in% c("Kenward-Roger", "KR-average") && !lme4::getME(model, "is_REML")) {
    message("The model was fitted by ML: Kenward-Roger needs REML; using Satterthwaite df.")
    ddf <- "Satterthwaite"
  }
  ddf
}

## Type I (sequential) table of a mixed model: lmer, pm_lmer_type1();
## other models, sequential Wald chi-square tests on the hypotheses of
## pm_type1_L() (no refits).
pm_anova_type1 <- function(model, ddf = "Kenward-Roger", basis = "design") {
  if (inherits(model, "lmerMod")) return(pm_lmer_type1(model, ddf, basis))
  X <- pm_design_X(model)
  tl <- attr(pm_fixed_terms(model), "term.labels")
  b <- pm_coef(model)
  b <- b[!is.na(b)]
  V <- as.matrix(pm_vcov(model))
  Ls <- pm_type1_L(X[, names(b), drop = FALSE], tl, attr(X, "assign")[match(names(b), colnames(X))])
  q <- vapply(Ls, nrow, 1L)
  chi <- pm_type1_F(Ls, b, V)[, 1] * q
  pm_anova_result(data.frame(chi, q, stats::pchisq(chi, q, lower.tail = FALSE)), names(Ls),
                  c("Chisq", "Df", "Pr(>Chisq)"),
                  c("Analysis of Deviance Table (Type I Wald chisquare tests)\n",
                    paste("Response:", pm_response_name(model))))
}

## Balance of the fixed factors' cells: "balanced" (all cells observed,
## equal counts), "unbalanced" or "empty" (a cell of the crossed fixed
## factors has no data). NA when there are fewer than two factors in the
## fixed terms (one factor: types I, II and III agree for it anyway).
## Attribute "covariate": a numeric variable is in an interaction term.
pm_design_balance <- function(model) {
  tt <- tryCatch(pm_fixed_terms(model), error = function(e) NULL)
  if (is.null(tt)) return(NA_character_)
  dat <- tryCatch(pm_design_data(model), error = function(e) NULL)
  if (is.null(dat)) return(NA_character_)
  vars <- intersect(all.vars(stats::delete.response(tt)), names(dat))
  isfac <- vapply(dat[vars], pm_is_factor, logical(1))
  facs <- vars[isfac]
  inter <- grep(":", attr(tt, "term.labels"), value = TRUE)
  cov_in <- any(vapply(vars[!isfac], function(v) any(vapply(strsplit(inter, ":"), function(s) v %in% s,
                                                            logical(1))), logical(1)))
  out <- if (length(facs) < 2) NA_character_ else {
    n <- table(lapply(dat[facs], factor))
    # empty: a cell of an interaction term without data; combinations of
    # factors that only have main effects together, or of nested factors
    # (absent by design), are not cells
    nested <- pm_nested_pairs(dat, facs)
    empty <- any(vapply(pm_term_sets(tt), function(v) {
      v <- intersect(v, facs)
      if (length(v) < 2) return(FALSE)
      g <- as.data.frame(table(lapply(dat[v], factor)), stringsAsFactors = FALSE)
      any(g$Freq == 0 & !pm_absent_by_design(g, nested))
    }, logical(1)))
    # balance: equal counts over the combinations that can exist
    nn <- as.vector(n)[!pm_absent_by_design(as.data.frame(n, stringsAsFactors = FALSE), nested)]
    if (empty) "empty" else if (length(unique(nn)) == 1) "balanced" else "unbalanced"
  }
  # factors nested in another in the data but not in the model (y ~ G + T, no G:T term)
  in_data <- if (length(facs) >= 2) {
    sets <- pm_term_sets(tt)
    Filter(function(p) !any(vapply(sets, function(v) all(c(p$a, p$b) %in% v), logical(1))), nested)
  }
  structure(out, covariate = cov_in, counts = if (length(facs) >= 2) n, nested_in_data = in_data)
}

## Plain-language advice on the type of tests, for the design at hand; one
## place for the wording (anova(), pm_check()). Rows of pm_advice() (R/advice.R).
pm_anova_advice_rows <- function(model, type) {
  bal <- pm_design_balance(model)
  rows <- list()
  if (isTRUE(attr(bal, "covariate")) && type == "III") {
    rows$cov <- pm_advice("anova_covariate_zero", paste(
      "A numeric covariate is in an interaction: Type III tests of the other terms are at",
      "covariate = 0; centre the covariate if 0 is not a meaningful value."), "caution")
  }
  if (!is.na(bal) && bal != "balanced") {
    rows$type <- pm_advice(paste0("anova_unbalanced_type", type), switch(type,
      I = paste("Unbalanced data: Type I tests are sequential, each term adjusted only for the terms before it, so",
                "the order of the terms in the formula changes the results. Use them only when that order is meaningful",
                "(e.g. a covariate or block first); otherwise Type II or III."),
      II = paste("Unbalanced data: Type II tests each term adjusted for all terms that do not contain it. They are the",
                 "more powerful tests of main effects when the interactions are negligible; when an interaction is",
                 "present the main effects are hard to interpret, so look at the interaction first."),
      III = paste("Unbalanced data: Type III tests compare equally weighted cell means (contrasts as sum-to-zero),",
                  "meaningful with an interaction present. With no interaction, Type II tests of main effects are",
                  "more powerful.")), if (type == "I") "caution" else "note")
    if (bal == "empty") {
      rows$empty <- pm_advice("anova_empty_cells", paste(
        "Empty cells: no type of test answers the question of a main effect over all cells.",
        "Type III tests use the cells with data; better, state the comparisons of interest",
        "on the cell means (pm_joint(), predictmeans(adj = 'none'))."), "caution")
    }
  }
  nd <- attr(bal, "nested_in_data")
  if (length(nd) && type != "I") {
    p <- nd[[1]]
    rows$nested <- pm_advice("anova_nested_in_data", paste0(
      p$b, " is nested in ", p$a, " in the data, but the model has no ", p$a, ":", p$b, " term: ",
      if (type == "III") paste0(p$b, " is tested within ", p$a, " (as with ", p$a, "/", p$b, ")") else
        paste0("the Type II test of ", p$a, " is not well defined (", p$b, " holds all of ", p$a, "'s differences)"),
      "; write the model as ", p$a, "/", p$b, " to say so."), "caution")
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, unname(rows))
}

## Store the advice on an anova table (and the fit's health, R/fit-health.R); it is printed below the table by
## print.pm_anova(), so options(predictmeans.advice = FALSE) is read when the table is printed.
pm_anova_add_advice <- function(tab, model, type, health_model = model) {
  rows <- tryCatch(pm_anova_advice_rows(model, type), error = function(e) NULL)
  # (health_model: the semireg fit for anova.semireg(), so its smooth blocks are not counted as random factors)
  health <- pm_health_advice(health_model)
  if (length(health)) rows <- rbind(rows, do.call(rbind, unname(health)))
  own <- pm_advice_dwreml(model, tab$Df.res, "ddf = \"Kenward-Roger\"")
  if (length(own)) rows <- rbind(rows, do.call(rbind, unname(own)))
  if (!inherits(tab, "pm_anova")) class(tab) <- c("pm_anova", class(tab))    # (tidy.pm_anova(), R/tidy-methods.R)
  if (is.null(rows) || !nrow(rows)) return(tab)
  pm_add_advice(tab, rows)
}

#' @exportS3Method print pm_anova
print.pm_anova <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  NextMethod(digits = digits)
  pm_print_advice(x)
  invisible(x)
}

## lme4's own table for one model (sequential sums of squares and F values,
## no df), whatever anova.lmerMod() gives: the permutation and bootstrap code
## compare these F values. Other models: stats::anova().
pm_anova_seq <- function(model, ...) {
  if (inherits(model, "merMod")) return(utils::getS3method("anova", "merMod", envir = asNamespace("lme4"))(model, ...))
  if (inherits(model, "mmrm")) return(pm_mm_anova_seq(model))                                      # (R/mmrm-parts.R)
  stats::anova(model, ...)
}
