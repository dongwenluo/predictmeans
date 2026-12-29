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
  bs <- pm_sr_basis(semireg, g, modelterm, vcov_adjust, df)         # (the rule of df and SEs: R/semireg-basis.R)
  d <- pm_srm_df(g, bs)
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
                    smooths = semireg$smooths, rg = g$des$KK$refgrid, rows = g$des$keep)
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
                   back_transform = pm_curve_back_label(g$des$semer, trans, bt, random = pm_sr_design_re(semireg)),   # (R/curves.R, as semipred)
                   response = pm_response_label_info(g$des$semer, trans, isTRUE(bt$link_scale), !is.null(means$response),
                                                     from_formula = is.null(trans)),     # (the scales' labels, R/pm-data.R)
                   df_cases = bs$df_cases,
                   vcov_adjust = any(d$kr$rows), nperm = NA_integer_,
                   covariates = pm_cov_fixed(g$des$KK$fctnames, unlist(strsplit(modelterm, ":"))),   # (as predictmeans)
                   weights = "equal", weights_by = NA_character_, cov_reduce = pm_cov_reduce_label(cov_reduce),
                   component = if (is.null(pm_zi_component(semireg))) NA_character_ else "conditional", model_class = "semireg",
                   version = as.character(utils::packageVersion("predictmeans")))
  vars <- unlist(strsplit(modelterm, ":"))
  V <- g$V
  if (any(g$ne)) V[g$ne, ] <- V[, g$ne] <- NA              # (vcov() of means that cannot be estimated: NA, as predictmeans())
  if (length(atvar)) {               # (as predictmeans(): the means grouped by the levels of 'atvar')
    o <- do.call(order, unname(as.list(means[c(atvar, setdiff(vars, atvar))])))
    bs$order <- o
    means <- means[o, , drop = FALSE]
    rownames(means) <- NULL
    if (!is.null(V)) V <- V[o, o, drop = FALSE]
    byl <- unique(do.call(paste, c(lapply(means[atvar], as.character), sep = " : ")))
    if (is.data.frame(pairs) && !is.null(pairs$by)) pairs <- pairs[order(match(pairs$by, byl)), , drop = FALSE]
  }
  means <- pm_col_order(means, c(atvar, setdiff(vars, atvar)))                    # (R/tidy.R)
  pairs <- pm_pairs_tidy(pairs, vars, atvar)
  out <- structure(list(means = means, pairs = pairs, settings = settings), vcov = V,
                   df_basis = pm_sr_basis_keep(bs, semireg),
                   class = c("pm_semimeans", "predictmeans"))
  # (no singular-fit line: a smooth at a straight line is a variance at 0, not random effects to simplify)
  # (ntests 0: the pairs are always built here, not asked for)
  rows <- pm_advice_common(semireg$semer, c(means$df, if (is.data.frame(pairs)) pairs$df), 0, adj, "pairs",
                           settings$df_cases, singular = FALSE, health = FALSE)
  rows$bias_ratio <- pm_advice_bias_ratio(out)
  rows$conv <- pm_sr_fit_conv_advice(semireg, h)
  if (!is.null(g$cells)) rows$empty <- pm_advice_empty_cells(g$levs[!is.na(g$over)])
  if (any(g$ne)) rows$na <- pm_advice("nonestimable_means", pm_nonestimable_text(sum(g$ne), "mean(s)",
                                      "Their estimable differences are kept; see vignette(\"missing-cells\")."), "caution")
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
  # a cell without data (no covariate values to average: NaN in its row) is left out of the means, as
  # predictmeans() does for other models (pm_estimate_means(), R/predictmeans-stages.R; vignette("missing-cells"));
  # des$keep: the rows kept (bias_adjust variances, pm_cov_back())
  empty <- apply(is.na(D), 1, any)
  if (all(empty)) stop("No mean of ", sQuote(modelterm), " has data to estimate it from.", call. = FALSE)
  keep <- which(!empty)
  if (any(empty)) {
    des$keep <- keep
    D <- D[keep, , drop = FALSE]
    lab <- lab[keep, , drop = FALSE]
    rownames(lab) <- NULL
    levs <- levs[keep]
    if (NROW(des$KK$fctnames) == length(empty)) des$KK$fctnames <- des$KK$fctnames[keep, , drop = FALSE]
  }
  est <- as.numeric(D %*% des$beta_u)
  V <- D %*% C %*% t(D)
  dimnames(V) <- list(levs, levs)
  n <- length(est)
  CM <- if (n > 1) pm_pair_matrix(n)
  g <- c(list(des = des, lab = lab, levs = levs, D = D, est = est, V = V, se = sqrt(diag(V)), n = n, CM = CM),
         pm_srm_estimable(des$KK$K, keep, length(empty), CM))
  # the pairs: contrasts 'C' of 'b' (covariance 'V'), L their rows in the coefficients. Of the means; with means over
  # empty cells, of the coefficients: such pairs are made on the cells both means have (R/empty-cells.R)
  ec <- des$KK$empty_cells
  if (n > 1) g$pr <- list(C = CM, b = est, V = V, L = CM %*% D)
  if (!is.null(ec) && any(ec$affected[keep])) {
    g$cells <- pm_srm_common(des, D, keep, length(empty))
    g$over <- unname(ec$over[keep])
    g$cov_beta <- C
    if (n > 1) {
      cc <- g$cells(CM)
      g$pr <- list(C = cc$L, b = as.numeric(des$beta_u), V = C, L = cc$L, over = cc$over)
      g$ne_pair[cc$sub] <- cc$na[cc$sub]
    }
  }
  g
}

## Comparisons on common cells for a semireg() fit whose means D average over empty cells: function(C, together) of
## contrasts C of these means -> their rows L in the coefficients (fixed and smooth), sub, na and over, the rule of
## pm_common_rows() (R/empty-cells.R) for every other class. 'keep', 'nall': the means kept of Kmatrix()'s rows
pm_srm_common <- function(des, D, keep, nall) {
  function(C, together = FALSE) {
    C <- unname(as.matrix(C))
    Cf <- matrix(0, nrow(C), nall)
    Cf[, keep] <- C
    cc <- des$KK$empty_cells$compare(Cf, together = together)
    L <- C %*% D
    ok <- cc$sub & !cc$na
    if (any(ok)) L[ok, ] <- pm_sr_grid_rows(des, cc$W)[ok, ]
    list(L = L, sub = cc$sub, na = cc$na | (cc$sub & !cc$estimable), over = cc$over)
  }
}

## Means and pairs of a semireg fit that cannot be estimated (a covariate aliased with a factor: the fit drops a
## column, and a mean at another value of the covariate is not identified), from Kmatrix()'s flags, as
## predictmeans() does for other models (pm_estimate_means(), pm_compare_sed(), R/predictmeans-stages.R): a pair of
## two such means is kept when its difference is estimable. K: Kmatrix()$K of all 'nall' rows, 'keep' those kept.
pm_srm_estimable <- function(K, keep, nall, CM) {
  n <- length(keep)
  ef <- attr(K, "estimable")
  ne <- if (length(ef) == nall) !ef[keep] else rep(FALSE, n)
  ne[is.na(ne)] <- TRUE
  ne_pair <- if (is.null(CM)) logical(0) else { pp <- pm_pair_index(n); ne[pp$j] | ne[pp$i] }
  np <- attr(K, "null_proj")
  if (any(ne_pair) && !is.null(np) && nrow(np) == nall) {
    pd <- as.matrix(CM %*% np[keep, , drop = FALSE])
    attr(pd, "scale") <- attr(np, "scale")
    ne_pair <- !pm_estimable_rows(pd, CM %*% as.matrix(K)[keep, , drop = FALSE])
  }
  list(ne = ne, ne_pair = ne_pair)
}

## pm_semireg_means() step 2: df of the means and of their differences, and the Kenward-Roger adjusted SEs of the pairs
## of fixed effects only, from the basis (R/semireg-basis.R); means, which use the smooths' random coefficients, keep
## their own df.
pm_srm_df <- function(g, bs) {
  n <- g$n
  bm <- bs
  bm$kr <- NULL
  r <- pm_sr_basis_rows(bm, if (is.null(bs$D)) diag(n) else g$D)
  dfs <- r$df
  rows <- list(kr = logical(0), failed = r$failed)
  kr <- NULL
  if (n > 1) {
    rp <- pm_sr_basis_rows(bs, g$pr$C)
    rp$kr[g$ne_pair] <- FALSE                              # (not estimable: no KR, not in the families)
    dfs <- c(dfs, rp$df)
    kr <- list(rows = rp$kr, se = rp$se[rp$kr])
    rows <- list(kr = rp$kr, failed = c(r$failed, rp$failed))
  }
  dfs[c(g$ne, g$ne_pair)] <- NA
  list(dfs = dfs, df_label = pm_sr_basis_label(bs, rows, "pairs", means = TRUE), kr = kr)
}

## pm_semireg_means() step 3: the means table (with the response scale of a
## link other than identity).
pm_srm_means <- function(g, d, bt, level) {
  n <- g$n; est <- if (is.null(g$est_lim)) g$est else g$est_lim; se <- g$se
  est[g$ne] <- se[g$ne] <- NA                              # (not estimable: NA on every scale)
  df_m <- d$dfs[seq_len(n)]
  tq <- stats::qt(1 - level/2, df_m)
  lab <- g$lab
  if (any(!is.na(g$over))) lab$over <- g$over                # (the cells a mean over empty cells averages)
  means <- cbind(lab, estimate = est, std.error = se, df = df_m, conf.low = est - tq*se, conf.high = est + tq*se,
                 estimable = !g$ne)                  # (the column of predictmeans()' means; summary() reads it)
  rownames(means) <- NULL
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
  pm_mask_nonestimable(means, names(g$lab))                # (R/tidy.R)
}

## pm_semireg_means() step 4: the pairs table (the columns of
## predictmeans()$pairs; families and adjustment, R/p-adjust.R) and the letters
## among all means (no atvar).
pm_srm_pairs <- function(g, d, fam, level, adj, atvar, health = NULL, eqm = NULL) {
  n <- g$n; levs <- g$levs; lab <- g$lab; kr <- d$kr; dfs <- d$dfs
  pp <- pm_pair_index(n)
  df_p <- dfs[-seq_len(n)]
  pr <- g$pr
  pe <- drop(pr$C %*% pr$b)
  # unadjusted SEs without the pairs x pairs covariance (n(n-1)/2 squared: 3.2 GB at 200 means; outside review F09);
  # adj = "mvt": the correlation one family at a time (pm_cor_rows())
  pse <- sqrt(rowSums((pr$C %*% pr$V) * pr$C))
  if (!is.null(kr)) pse[kr$rows] <- kr$se                 # (KR-adjusted SEs of the fixed-effect pairs)
  pe[g$ne_pair] <- pse[g$ne_pair] <- NA
  sa <- pm_separated_apply(pr$L, health, pe, pse)   # (pairs that use separated rows: their limit, no SE)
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
  if (any(!is.na(pr$over))) pairs$over <- pr$over            # (compared on the cells both means have)
  pairs$estimate <- pe
  pairs$std.error <- pse
  pairs$df <- df_p
  pairs$statistic <- stat
  pairs$p.value <- p
  # all the pairs, or the pairs within each level of atvar (R/p-adjust.R)
  fams <- pm_families(if (is.null(atvar)) rep("all", length(p)) else by, est = !is.na(stat),
                      ij = cbind(pp$j, pp$i), L = if (adj == "scheffe") pr$L, need_rank = adj == "scheffe")
  # (the pairs in a family have an SE: non-estimable and separated pairs are left out by pm_families())
  R <- if (adj == "mvt") pm_cor_rows(pr$C, pr$V)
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
  if (any(g$ne_pair)) pairs[g$ne_pair, vapply(pairs, is.numeric, logical(1))] <- NA   # (pairs not estimable)
  pairs$p.method <- if (adj == "tukey") "tukey" else if (any(is.finite(dfs))) "t" else "z"
  # a log link: ratios of the means; a logit link: odds ratios
  kind <- if (is.list(fam)) switch(fam$link, log = "ratio", logit = "odds.ratio", NULL)
  pairs <- pm_ratio_cols(pairs, kind)
  group <- NULL
  if (is.null(atvar)) {             # letters among all means
    P <- matrix(1, n, n, dimnames = list(levs, levs))
    P[cbind(pp$j, pp$i)] <- P[cbind(pp$i, pp$j)] <- p_adj
    group <- unname(pm_letter_groups(P, !g$ne & !is.na(g$se), level))   # (no letter without an SE)
  }
  list(pairs = pairs, group = group)
}


## Equivalence margins of semireg means (R/vcov.R): ratios on a log or logit link (or trans = exp), as the pairs'
## ratio columns; the pairs have no response-scale differences, so "response" stops.
pm_semireg_equiv <- function(semireg, equivalence, scale, trans = NULL) {
  if (is.null(equivalence)) return(NULL)
  if (identical(scale, "response")) {
    stop("equivalence_scale = \"response\" is not available for semireg fits: their pairs are differences on the ",
         "model scale; give the margins there (or as ratios on a log or logit link).", call. = FALSE)
  }
  fam <- tryCatch(stats::family(semireg$semer), error = function(e) NULL)
  link <- if (is.list(fam)) fam$link else ""
  kind <- if (!is.null(trans)) (if (identical(trans, exp)) "log") else switch(link, log = "log", logit = "logit", NULL)
  pm_equiv_arg(equivalence, scale, kind = kind)
}
