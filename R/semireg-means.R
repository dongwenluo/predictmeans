## predictmeans() for semireg() fits: means of a factor term including the
## smooth terms (fixed part plus the smooth's random effects, as semipred()),
## with covariates at their means or at the values in 'covariate' (a named
## numeric vector), and pairwise comparisons, with the df of pm_sr_ddf()
## (gaussian fits: Satterthwaite for the combinations of fixed and smooth
## coefficients; generalized fits: inner-outer df of the design's strata, z
## without strata), as semipred(). Returns the stable tables (means, pairs,
## settings).
pm_semireg_means <- function(semireg, modelterm, covariate = NULL, level = 0.05, adj = "none", atvar = NULL,
                             unconditional = getOption("predictmeans.semi_unconditional"), vcov_adjust = TRUE,
                             trans = NULL, bias_adjust = FALSE, sigma = NULL, cov_reduce = mean, df = NULL, compare = TRUE,
                             equivalence = NULL) {
  adj <- pm_match_adj(adj)
  g <- pm_srm_design(semireg, modelterm, covariate, unconditional, cov_reduce)
  d <- pm_srm_df(semireg, g, modelterm, vcov_adjust)
  if (!is.null(df)) {                     # the user's df for every mean and pair (as predictmeans(df_method = 10))
    d$dfs[] <- df
    d$df_label <- paste0("user (", df, ")", if (!is.null(d$kr)) "; Kenward-Roger adjusted SEs of the pairs")
    d$df_cases <- NULL
  }
  # (fit health once: means and pairs of a completely separated level get NA SEs, R/fit-health.R)
  h <- pm_fit_health(semireg)
  # (the means' limits are kept apart: the pairs are computed from the finite estimates)
  sa <- pm_separated_apply(g$D, h, g$est, g$se)
  g$se <- sa$se
  g$est_lim <- sa$est
  fam <- tryCatch(stats::family(g$des$semer), error = function(e) NULL)
  # the back-transformation: one rule with covariatemeans() and semipred()
  # (pm_cov_back(): 'trans', else the inverse link, else the inverse of a
  # response transformed in the formula; bias_adjust over the random effects
  # other than the smooths, each mean its own variance with random slopes or
  # curves)
  bt <- pm_cov_back(g$des$semer, trans, bias_adjust, sigma, exclude = names(semireg$smooths$maps),
                    smooths = semireg$smooths, rg = g$des$KK$refgrid)
  means <- pm_srm_means(g, d, bt, level)
  pairs <- NULL
  if (g$n > 1) {
    pt <- pm_srm_pairs(g, d, fam, level, adj, atvar, h, pm_equiv_margins(equivalence))
    pairs <- pt$pairs
    if (!is.null(pt$group) && compare) means <- pm_set_letters(means, pt$group)       # (R/tidy.R; letters only when asked)
  }
  zi <- pm_zi_component(semireg)
  if (!is.null(zi)) message(attr(zi, "note"))
  settings <- list(modelterm = modelterm, level = level, adjust = adj, compare = compare, letter_ci = FALSE, atvar = atvar,
                   df_method = d$df_label,
                   equivalence = pm_equiv_margins(equivalence),
                   vcov = "model", source = "model", bias_adjust = bt$sd,
                   back_transform = pm_curve_back_label(g$des$semer, trans, bt),     # (R/curves.R, as semipred)
                   df_cases = if (is.null(d$df_cases)) NA_character_ else d$df_cases,
                   vcov_adjust = !is.null(d$kr), nperm = NA_integer_,
                   covariates = pm_cov_fixed(g$des$KK$fctnames, unlist(strsplit(modelterm, ":"))),   # (as predictmeans)
                   weights = "equal", weights_by = NA_character_, cov_reduce = pm_cov_reduce_label(cov_reduce),
                   component = if (is.null(pm_zi_component(semireg))) NA_character_ else "conditional", model_class = "semireg",
                   version = as.character(utils::packageVersion("predictmeans")))
  vars <- unlist(strsplit(modelterm, ":"))
  V <- g$V
  if (length(atvar)) {               # (as predictmeans(): the means grouped by the levels of 'atvar')
    o <- do.call(order, unname(as.list(means[c(atvar, setdiff(vars, atvar))])))
    means <- means[o, , drop = FALSE]
    rownames(means) <- NULL
    if (!is.null(V)) V <- V[o, o, drop = FALSE]
    byl <- unique(do.call(paste, c(lapply(means[atvar], as.character), sep = " : ")))
    if (is.data.frame(pairs) && !is.null(pairs$by)) pairs <- pairs[order(match(pairs$by, byl)), , drop = FALSE]
  }
  means <- pm_col_order(means, c(atvar, setdiff(vars, atvar)))                    # (R/tidy.R)
  pairs <- pm_pairs_tidy(pairs, vars, atvar)
  out <- structure(list(means = means, pairs = pairs, settings = settings), vcov = V,
                   class = c("pm_semimeans", "predictmeans"))
  # (no singular-fit line: a smooth at a straight line is a variance at 0, not random effects to simplify)
  # (ntests 0: the pairs are always built here, not asked for)
  rows <- pm_advice_common(semireg$semer, c(means$df, if (is.data.frame(pairs)) pairs$df), 0, adj, "pairs",
                           settings$df_cases, singular = FALSE, health = FALSE)
  rows$bias_ratio <- pm_advice_bias_ratio(out)
  rows$conv <- pm_sr_fit_conv_advice(semireg, h)
  rows <- Filter(Negate(is.null), rows)
  if (length(rows)) out <- pm_add_advice(out, do.call(rbind, unname(rows)))
  out
}

## pm_semireg_means() step 1: the rows of the means (pm_semi_design()), their
## estimates and covariance; cells without data marked.
pm_srm_design <- function(semireg, modelterm, covariate, unconditional, cov_reduce = mean) {
  mod_df <- semireg$data
  cov_names <- covV <- NULL
  if (!is.null(covariate)) {
    if (!is.numeric(covariate) || is.null(names(covariate))) {
      stop("For semireg models 'covariate' must be a named numeric vector, e.g. c(construction.date = 1980).",
           call. = FALSE)
    }
    cov_names <- names(covariate)
    covV <- covariate
    covV <- if (length(covV) == 1) unname(covV) else matrix(covV, nrow = 1, dimnames = list(NULL, cov_names))
  }
  des <- pm_semi_design(semireg, modelterm, cov_names, covV, NULL, mod_df, unconditional = unconditional,
                        cov_reduce = cov_reduce)
  vars <- unlist(strsplit(modelterm, ":"))
  lab <- des$pred_df[vars]
  rownames(lab) <- NULL
  levs <- do.call(paste, c(lapply(lab, as.character), sep = ":"))
  D <- as.matrix(des$D_mx)
  C <- as.matrix(des$sig.epsHat^2 * des$sm_Cov)
  # a cell without data (no covariate values to average: NaN in its row) is not estimable here: NA, said once
  empty <- apply(is.na(D), 1, any)
  if (any(empty)) {
    message(sum(empty), " mean(s) of ", sQuote(modelterm), " are for cells without data (",
            paste(utils::head(do.call(paste, c(lapply(des$pred_df[empty, vars, drop = FALSE], as.character), sep = ":")),
                              5), collapse = ", "), if (sum(empty) > 5) ", ..." else "",
            "): not estimable from a semireg fit, given as NA.")
    D[empty, ] <- 0
  }
  est <- as.numeric(D %*% des$beta_u)
  V <- D %*% C %*% t(D)
  dimnames(V) <- list(levs, levs)
  n <- length(est)
  list(des = des, lab = lab, levs = levs, D = D, empty = empty, est = est, V = V, se = sqrt(diag(V)), n = n,
       CM = if (n > 1) pm_pair_matrix(n))
}

## pm_semireg_means() step 2: df of the means and of their differences (one
## computation for both); pairs that are contrasts of the fixed effects only
## (the smooth parts cancel, as between levels of a factor added to the
## smooth): Kenward-Roger adjusted SEs and df of the gaussian REML fit, as
## predictmeans() of an lmer fit (decision of 2026-11-26); means, which use
## the smooth's random coefficients, keep Satterthwaite.
pm_srm_df <- function(semireg, g, modelterm, vcov_adjust) {
  n <- g$n; CM <- g$CM; D <- g$D; des <- g$des
  dfs <- if (!is.null(des$cov_idx)) pm_sr_ddf(semireg, rbind(D, if (n > 1) CM %*% D), des$cov_idx, modelterm) else
    structure(rep(Inf, n + if (n > 1) nrow(CM) else 0), method = "normal (semireg)")
  df_label <- attr(dfs, "method")
  df_cases <- attr(dfs, "df_cases")
  dfs <- as.numeric(dfs)
  dfs[is.na(dfs)] <- Inf
  bad <- if (n > 1) { pi0 <- pm_pair_index(n); g$empty[pi0$j] | g$empty[pi0$i] } else logical(0)  # pairs with an empty cell
  Lp <- if (n > 1) CM %*% D
  if (any(bad)) Lp[bad, ] <- NA                           # (not estimable: no KR, not in the families)
  kr <- if (isTRUE(vcov_adjust) && n > 1 && !is.null(des$cov_idx)) pm_sr_kr(semireg, Lp, des$cov_idx)
  if (!is.null(kr)) {
    pd <- dfs[-seq_len(n)]
    pd[kr$rows] <- kr$df
    dfs[-seq_len(n)] <- pd
    df_label <- paste0("Kenward-Roger (", if (all(kr$rows)) "pairs" else paste0(sum(kr$rows), " of ", length(kr$rows),
                       " pairs, those of fixed effects only"), "; adjusted SEs); ", df_label,
                       if (all(kr$rows)) " (means)" else " (means, other pairs)")
  }
  list(dfs = dfs, df_label = df_label, df_cases = df_cases, bad = bad, kr = kr)
}

## pm_semireg_means() step 3: the means table (with the response scale of a
## link other than identity).
pm_srm_means <- function(g, d, bt, level) {
  n <- g$n; est <- if (is.null(g$est_lim)) g$est else g$est_lim; se <- g$se; empty <- g$empty
  df_m <- d$dfs[seq_len(n)]
  df_m[empty] <- NA
  tq <- stats::qt(1 - level/2, df_m)
  means <- cbind(g$lab, estimate = est, std.error = se, df = df_m, conf.low = est - tq*se, conf.high = est + tq*se,
                 estimable = rep(TRUE, n))           # (the column of predictmeans()' means; summary() reads it)
  rownames(means) <- NULL
  if (any(empty)) {
    means[empty, c("estimate", "std.error", "conf.low", "conf.high")] <- NA
    means$estimable[empty] <- FALSE
  }
  if (!is.null(bt$h)) {
    # (on the estimable means; with row variances, those of the same rows)
    at <- function(f, fv, x) {
      out <- rep(NA_real_, length(x))
      i <- !is.na(x)                     # (-Inf/+Inf: a separated mean's limit, exactly 0 or 1, R/fit-health.R)
      if (any(i)) out[i] <- pm_limit_fix(x[i], if (is.null(bt$v)) f(x[i]) else fv(x[i], bt$v[i]), bt$h)
      out
    }
    # (the limits back-transformed from the model scale, with the domain and pole of the transformation, as
    # predictmeans(): R/tidy.R, pm_back_ci() in R/back-transform.R)
    dom <- attr(bt$h, "domain")
    hx <- pm_trans_attr(function(x) at(bt$h, bt$hv, x), dom, attr(bt$h, "pole"))
    means$response <- hx(pm_clamp(est, dom))
    means$response.std.error <- ifelse(is.na(se), NA_real_, abs(at(bt$d, bt$dv, est))*se)
    means$response.std.error[pm_outside(est, dom)] <- NA_real_
    ci <- pm_back_ci(hx, means$conf.low, means$conf.high, means$response)
    means$response.conf.low <- ci$low
    means$response.conf.high <- ci$high
  }
  means
}

## pm_semireg_means() step 4: the pairs table (the columns of
## predictmeans()$pairs; families and adjustment, R/p-adjust.R) and the letters
## among all means (no atvar).
pm_srm_pairs <- function(g, d, fam, level, adj, atvar, health = NULL, eqm = NULL) {
  n <- g$n; CM <- g$CM; levs <- g$levs; lab <- g$lab; bad <- d$bad; kr <- d$kr; dfs <- d$dfs
  pp <- pm_pair_index(n)
  df_p <- dfs[-seq_len(n)]
  pe <- drop(CM %*% g$est)
  # unadjusted SEs without the pairs x pairs covariance (n(n-1)/2 squared: 3.2 GB at 200 means; outside review F09);
  # the full covariance only for adj = "mvt", which needs its correlation
  CV <- CM %*% g$V
  pse <- sqrt(rowSums(CV * CM))
  if (!is.null(kr)) pse[kr$rows] <- kr$se                 # (KR-adjusted SEs of the fixed-effect pairs)
  pe[bad] <- pse[bad] <- NA
  sa <- pm_separated_apply(CM %*% g$D, health, pe, pse)   # (pairs that use separated rows: their limit, no SE)
  pe <- sa$est
  pse <- sa$se
  stat <- pe/pse
  p <- 2*stats::pt(-abs(stat), df_p)
  pairs <- data.frame(level1 = levs[pp$j], level2 = levs[pp$i], stringsAsFactors = FALSE)
  by <- rep(NA_character_, length(p))
  if (!is.null(atvar)) {
    A <- lab[pp$j, atvar, drop = FALSE]
    B <- lab[pp$i, atvar, drop = FALSE]
    same <- Reduce(`&`, lapply(atvar, function(v) as.character(A[[v]]) == as.character(B[[v]])))
    by[same] <- do.call(paste, c(lapply(A[same, , drop = FALSE], as.character), sep = " : "))
    pairs$by <- by
  }
  pairs$estimate <- pe
  pairs$std.error <- pse
  pairs$df <- df_p
  pairs$statistic <- stat
  pairs$p.value <- p
  # all the pairs, or the pairs within each level of atvar (R/p-adjust.R)
  fams <- pm_families(if (is.null(atvar)) rep("all", length(p)) else by, est = !is.na(stat),
                      ij = cbind(pp$j, pp$i), L = CM %*% g$D)
  R <- if (adj == "mvt") {
    out <- bad | sa$sep
    pV0 <- as.matrix(tcrossprod(CV, CM))
    pV0[out, ] <- 0
    pV0[, out] <- 0
    diag(pV0)[out] <- 1
    stats::cov2cor(pV0)
  }
  p_adj <- pm_adjust_p(adj, stat, p, df_p, fams, R = R)
  pairs$p.adj <- p_adj
  if (!is.null(eqm)) pairs$p.equiv <- pm_tost(pe, pse, df_p, eqm)      # (TOST, R/vcov.R; as predictmeans())
  # limits of each pair, and the simultaneous limits that agree with p.adj
  ct <- stats::qt(1 - level/2, df_p)
  pairs$conf.low <- pe - ct*pse
  pairs$conf.high <- pe + ct*pse
  pairs$lsd <- ct*pse
  crit_adj <- pm_adjust_crit(adj, level, df_p, fams, R = R)
  if (!is.null(crit_adj)) {
    pairs$adj.conf.low <- pe - crit_adj*pse
    pairs$adj.conf.high <- pe + crit_adj*pse
  }
  if (any(bad)) pairs[bad, vapply(pairs, is.numeric, logical(1))] <- NA   # (pairs with a cell without data)
  pairs$p.method <- if (adj == "tukey") "tukey" else if (any(is.finite(dfs))) "t" else "z"
  # a log link: ratios of the means; a logit link: odds ratios
  kind <- if (is.list(fam)) switch(fam$link, log = "ratio", logit = "odds.ratio", NULL)
  pairs <- pm_ratio_cols(pairs, kind)
  group <- NULL
  if (is.null(atvar)) {             # letters among all means
    P <- matrix(1, n, n, dimnames = list(levs, levs))
    P[cbind(pp$j, pp$i)] <- P[cbind(pp$i, pp$j)] <- p_adj
    group <- unname(pm_letter_groups(P, !g$empty & !is.na(g$se), level))   # (no letter without an SE)
  }
  list(pairs = pairs, group = group)
}

#' @exportS3Method print pm_semimeans
print.pm_semimeans <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  cat("Predicted means of", sQuote(x$settings$modelterm), "from a semireg model (smooth terms included)\n\n")
  print(x$means, digits = digits, row.names = FALSE)
  if (!is.null(x$pairs)) {
    cat("\nPairwise comparisons (", if (any(is.finite(x$pairs$df))) paste0("t tests, ", x$settings$df_method, " df")
        else "normal-based",
        "; p.adj: ", x$settings$adjust, ")\n\n", sep = "")
    print(x$pairs, digits = digits, row.names = FALSE)
  }
  pm_print_advice(x)
  invisible(x)
}
