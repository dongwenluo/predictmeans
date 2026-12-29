## Stable, flat result tables for predictmeans().
##
## predictmeans() keeps its legacy list slots unchanged and adds three slots
## with fixed names, built here from the values it has already computed:
##   means     one row per predicted mean
##   pairs     one row per pairwise comparison
##   settings  the options that produced them
## Values are not rounded; rounding is left to printing.

## 'e': the results of the stages of predictmeans() in one list (pm_flat()).
pm_tidy_parts <- function(e) {
  if (!is.null(e$atvar) && all(e$atvar %in% c("NULL", ""))) e$atvar <- NULL
  m <- pm_tidy_means(e)                          # the means, and what their response scale was made with
  V <- pm_tidy_vcov(e, m$means$estimable)
  # with 'atvar' the means are grouped by its levels: their order (o) in every table and in the df basis
  o <- if (is.null(e$atvar)) seq_len(nrow(m$means)) else
    do.call(order, unname(as.list(m$means[c(e$atvar, setdiff(e$vars, e$atvar))])))
  # what contrastmeans(result) and pm_joint(result) need for the model's df (R/df-basis.R): made in the final order
  # (its pieces are in the space of the means or of the coefficients, so they can't be put in order afterwards)
  df_basis <- if (!is.null(V)) tryCatch(pm_df_basis(e$inf, e$K[o, , drop = FALSE], e$model, m$df[o], e$modelterm,
                                                    perm = is.list(e$permlist),
                                                    Df_user = if (isTRUE(e$df_user)) e$Df),
                                        error = function(e) NULL)
  if (!is.null(df_basis)) df_basis$response <- pm_basis_response(e, m, o, df_basis)
  pairs <- pm_tidy_pairs(e, m)
  settings <- pm_tidy_settings(e, m)
  means <- m$means
  # with 'atvar': the means grouped by its levels (atvar first, then the
  # other factors, in modelterm order), the pairs by level in the same order;
  # pairs across levels are in no family (no p.adj): left out of the table
  # (the legacy matrices keep them, from the pair table)
  atvar <- e$atvar
  if (!is.null(atvar)) {
    means <- means[o, , drop = FALSE]
    rownames(means) <- NULL
    if (!is.null(V)) V <- V[o, o, drop = FALSE]
    if (!is.null(pairs)) {
      by_lev <- unique(do.call(paste, c(lapply(means[atvar], as.character), sep = " : ")))
      po <- order(match(pairs$by, by_lev), match(pairs$level1, rownames(e$K)[o]), match(pairs$level2, rownames(e$K)[o]),
                  na.last = TRUE)
      pairs <- pairs[po, , drop = FALSE]
    }
  }
  means <- pm_col_order(means, c(atvar, setdiff(e$vars, atvar)))
  pairs <- pm_pairs_tidy(pairs, e$vars, atvar)

  list(means = means, pairs = pairs, settings = settings, vcov = V, df_basis = df_basis)
}

## The table of the means, unrounded, with the values the pairs and the settings need from its response scale
## (pm_tidy_response()) and the df of the means.
pm_tidy_means <- function(e) {
  vars <- e$vars
  K <- e$K
  mt <- e$mt
  perm <- is.list(e$permlist)
  nK <- nrow(K)
  est <- as.vector(mt$pm)
  se <- as.vector(mt$ses)
  df <- if (perm) {
    rep(NA_real_, nK)
  } else if (!is.null(e$pm_df_raw)) {
    as.vector(e$pm_df_raw)
  } else if (!is.null(mt$Df)) {
    rep_len(as.numeric(mt$Df), nK)
  } else {
    rep(NA_real_, nK)
  }
  # with a permlist the tests are of comparisons: the limits of each mean are
  # the model's t limits at conf_level with the model's df ('ci_df' of
  # pm_compare(), pm_perm_ci_df()); 'df' stays NA, as no test uses it
  ci_df <- if (perm) e$ci_df
  if (perm && is.null(ci_df)) ci_df <- rep(Inf, nK)
  crit <- pm_ci_crit(e$slevel, if (perm) ci_df else df)
  means <- e$label
  rownames(means) <- NULL
  for (v in names(means)) if (is.matrix(means[[v]])) means[[v]] <- as.vector(means[[v]])
  # means over empty cells (R/empty-cells.R): the cells each one averages, as
  # 'over' of the pairs (NA: all its cells)
  ec_over <- e$ctr.matrix$empty_cells$over
  if (any(!is.na(ec_over))) means$over <- unname(ec_over[rownames(K)])
  means$estimate <- est
  means$std.error <- se
  means$df <- df
  means$conf.low <- est - crit*se
  means$conf.high <- est + crit*se
  # comparison intervals (R/comparison.R): overlap answers the pairwise tests
  cmp <- e$cmp_int
  if (!is.null(cmp)) {
    means$comparison.low <- est - cmp$mult*se
    means$comparison.high <- est + cmp$mult*se
    # none for means over empty cells: their pairs are compared on common
    # cells, which no interval around the mean can show (R/comparison.R)
    off <- rownames(K) %in% cmp$left_out
    means$comparison.low[off] <- means$comparison.high[off] <- NA_real_
  }

  r <- pm_tidy_response(e, means, crit)
  means <- r$means

  key <- function(df) do.call(paste, c(lapply(df[vars], as.character), sep = "\r"))
  key_m <- key(means)
  mtab <- e$meanTable
  if (is.list(mtab) && !is.data.frame(mtab)) mtab <- mtab$Table
  if (is.data.frame(mtab) && !is.null(mtab$LetterGrp)) {
    means <- pm_set_letters(means, as.character(mtab$LetterGrp)[match(key_m, key(mtab))])
  }
  ndf <- e$ndf
  if (is.data.frame(ndf)) means$n <- ndf$Freq[match(key_m, key(ndf))]
  est_flag <- attr(e$KK, "estimable")
  means$estimable <- if (is.null(est_flag)) TRUE else unname(est_flag[rownames(K)])
  means <- pm_mask_nonestimable(means, vars)
  r$means <- means
  c(r, list(df = df))
}

## The response scale of the means: the back-transformation with delta-method SEs, the bias adjustment and the average
## of back-transformed cells (R/response-scale.R). Returns the means with their response columns, and
##   average, bias     the average used; pm_bias_setup() and the SD(s) averaged over (bias_sigma)
##   deriv             the derivatives of the back-transformation at the means (rows of d mu / d b = deriv * K)
##   grad, grad_vcov   or the gradient of the response means and the covariance it goes with: for the pairs'
##                     differences on the response scale
pm_tidy_response <- function(e, means, crit) {
  trans <- e$trans
  model <- e$model
  K <- e$K
  link_scale <- isTRUE(e$link_scale)
  est <- means$estimate
  se <- means$std.error
  back <- function(x) {
    y <- if (identical(trans, stats::make.link("log")$linkinv) || identical(trans, exp)) exp(x) else as.numeric(trans(x))
    pm_limit_fix(x, y)                      # (a separated mean at -Inf/+Inf: exactly 0 or 1, R/fit-health.R)
  }
  # back-transformed when there is a transformation, known from what it is, not from its values (a sqrt mean of 1
  # is its own square; 2026-12-10, outside review F04)
  back_on <- is.function(trans) && !identical(trans, I)
  rd_d <- w <- NULL                                          # (w: the working scale of the response means)
  pole <- if (back_on) attr(trans, "pole")
  dom <- if (back_on) attr(trans, "domain")
  if (back_on) {
    resp <- back(pm_clamp(est, dom))            # (a sqrt-scale mean below 0: 0 on the response scale, no SE)
    means$response <- resp
    # delta method: SE on the response scale = |d back / d eta| x SE; none outside the transformation's domain
    # (a sqrt-scale mean below 0: the derivative is not defined there)
    rd_d <- pm_back_deriv(trans, est, model, link_scale)
    means$response.std.error <- abs(rd_d)*se
    means$response.std.error[pm_outside(est, dom)] <- NA_real_
    ci <- pm_back_ci(back, means$conf.low, means$conf.high, resp, pole, dom)
    means$response.conf.low <- ci$low
    means$response.conf.high <- ci$high
  }
  # bias adjustment and averaging on the response scale (R/response-scale.R)
  rd_J <- rd_Vb <- NULL
  avg <- if (is.null(e$average)) "link" else e$average
  bs <- pm_bias_setup(e$bias_adjust, e$sigma, model, link_scale,
                      need = !is.null(means$response))
  ba <- bs$on
  ba_sigma <- NA_real_
  if (ba || identical(avg, "response")) {
    if (is.null(means$response)) {
      warning("'bias_adjust' and 'average = \"response\"' apply to back-transformed means (a non-identity link ",
              "or 'trans'); ignored.", call. = FALSE)
      avg <- "link"
    } else {
      bf <- pm_back_funs(back, trans, model, link_scale)
      rows_ <- match(rownames(K), rownames(e$KK))
      # the variance of the random part: one, or one per mean with random
      # slopes or curves (pm_bias_rows(), R/response-scale.R)
      v_ <- if (ba) pm_bias_rows(bs, e$ctr.matrix$refgrid, rows_) else 0
      # (settings: the SD averaged over; one per mean when it depends on the row)
      # (average = "response" with random slopes: each grid cell its own SD, none of them the means': NA)
      if (ba) ba_sigma <- if (identical(avg, "response") && length(bs$terms)) NA_real_ else
        if (length(unique(v_)) == 1L) sqrt(v_[1]) else sqrt(v_)
      # the mean of the back-transformed response (R/back-transform.R)
      bias <- pm_bias_funs(bf, bs$s2, bs$method)
      hb <- bias$h
      db <- bias$d
      if (identical(avg, "response")) {
        mp_ <- e$mp
        health <- if (!is.null(e$health_rows)) e$health_rows else e$health
        svy <- e$svy
        hfun <- function(x, ...) pm_limit_fix(x, hb(x, ...), back)
        if (is.null(svy$aug)) svy <- NULL
        ra <- pm_response_average(e$ctr.matrix$refgrid, rows_, if (is.null(svy)) mp_$coef else svy$b,
                                  if (is.null(svy)) mp_$vcov else svy$V, hfun, db, bs = bs, health = health)
        if (!is.null(svy)) {                       # survey margins: the covariate part on the response scale
          # (no bias adjustment for svyglm: the inverse itself, cheap on the replicates' n x R predictors)
          ra$Vb <- svy$aug(if (isTRUE(all(bs$s2 == 0))) back else hfun, t(ra$J), rows_)
          ra$J <- cbind(ra$J, diag(length(rows_)))
          ra$se <- ifelse(is.na(ra$se), NA_real_, sqrt(pmax(rowSums((ra$J %*% ra$Vb) * ra$J), 0)))
        }
        ra$se[pm_separated_rows(K, health)] <- NA
        if (any(attr(ra, "partial"))) {
          warning("average = \"response\": some cells of the means' grid cannot be estimated (factor combinations ",
                  "that do not occur: factors confounded in the data). Those means average the back-transformed ",
                  "cells that can (", paste(utils::head(rownames(K)[attr(ra, "partial")], 5), collapse = ", "),
                  "). To average over all combinations, give the nesting in the formula (G/T) or leave out the ",
                  "aliased factor.", call. = FALSE)
        }
        means$response <- ra$mu
        means$response.std.error <- ra$se
        rd_J <- ra$J
        rd_Vb <- if (is.null(ra$Vb)) mp_$vcov else ra$Vb
        # (random slopes with bias_adjust: each cell its own variance, none of them the means': the inverse itself)
        vw <- if (ba && !length(bs$terms)) v_
        w <- pm_work_scale(ra$mu, ra$se, pm_clamp(est, dom), se, trans, function(x) if (is.null(vw))
          pm_back_deriv(trans, x, model, link_scale) else db(x, vw), solve = TRUE, v = vw, method = bs$method)
        # (the average is another function of the coefficients than the link-scale mean: the df of its own gradient, as
        # the contrasts of these means, unless the user gave the df; permutation results keep the model's)
        if (!is.list(e$permlist) && !isTRUE(e$df_user)) {
          d <- pm_resp_df(e)(ra$J)
          d[is.na(d)] <- means$df[is.na(d)]
          if (!isTRUE(all.equal(d, means$df))) {
            means$response.df <- d
            crit <- pm_ci_crit(e$slevel, d)
          }
        }
        # (limits on the link scale of the average: inside the range of the response, R/response-limits.R)
        ci <- pm_back_ci(function(x) pm_work_h(w)$exact(x, seq_along(x)), w$m - crit*w$s, w$m + crit*w$s, NULL,
                         pole, dom)
        means$response.conf.low <- ci$low
        means$response.conf.high <- ci$high
      } else {
        means$response <- pm_limit_fix(est, hb(est, v_), back)
        means$response.std.error <- abs(db(est, v_))*se
        means$response.std.error[pm_outside(est, dom)] <- NA_real_
        rd_d <- db(est, v_)
        ci <- pm_back_ci(function(x) hb(x, v_), means$conf.low, means$conf.high, means$response, pole, dom)
        means$response.conf.low <- ci$low
        means$response.conf.high <- ci$high
      }
    }
  }
  if (back_on && is.null(w)) {
    w <- pm_work_scale(means$response, NULL, pm_clamp(est, dom), se, trans, NULL, v = if (ba) v_, method = bs$method)
  }
  list(means = means, average = avg, bias = bs, bias_sigma = ba_sigma, deriv = rd_d, grad = rd_J,
       grad_vcov = rd_Vb, work = w)
}

## The df of response-scale means or differences from the model's df rule, as a function of their gradients (rows of D):
## not those of the model scale when they are another function of the coefficients.
pm_resp_df <- function(e) {
  function(D) tryCatch(as.numeric(e$inf$df(D, e$modelterm)), error = function(e) rep(NA_real_, nrow(D)))
}

## Covariance of the means (model scale), for coef() and vcov(); NULL without the coefficients' covariance.
pm_tidy_vcov <- function(e, estimable) {
  K <- e$K
  if (is.null(e$vcovm) || ncol(K) != ncol(e$vcovm)) return(NULL)
  V <- K %*% tcrossprod(as.matrix(e$vcovm), K)
  V[!estimable, ] <- NA
  V[, !estimable] <- NA
  dimnames(V) <- list(rownames(K), rownames(K))
  V
}

## The table of the pairs: every statistic from the pair table of the compare stage (pm_pair_table(),
## R/predictmeans-stages.R), as the printed matrices; 'm' from pm_tidy_means(). NULL for one mean.
pm_tidy_pairs <- function(e, m) {
  pt <- e$pair_tab
  K <- e$K
  if (nrow(K) < 2 || !is.data.frame(pt)) return(NULL)
  means <- m$means
  model <- e$model
  adj <- e$adj
  perm <- is.list(e$permlist)
  cm <- pt$estimate
  rnK <- rownames(K)
  pairs <- data.frame(level1 = rnK[pt$j], level2 = rnK[pt$i], stringsAsFactors = FALSE)
  if (!is.null(e$atvar)) pairs$by <- pt$by
  po <- e$pair_over
  if (length(po) == nrow(pairs) && any(!is.na(po))) pairs$over <- po   # compared on common cells
  pairs$estimate <- cm
  pairs$std.error <- pt$std.error
  pairs$df <- pt$df
  pairs$statistic <- pt$statistic
  pairs$p.value <- pt$p.value
  pairs$p.adj <- pt$p.adj
  # equivalence tests (TOST); with a permlist they are t-based too
  eqm <- pm_equiv_margins(e$equivalence)
  if (!is.null(eqm) && !identical(attr(eqm, "scale"), "response")) {      # (response scale: below)
    tdf <- if (perm) {
      dd <- e$Df_diff
      if (length(dd)) rep_len(as.numeric(dd), length(cm)) else Inf
    } else pt$df
    pairs$p.equiv <- pm_tost(cm, pt$std.error, tdf, eqm)
  }
  # limits of each pair (t, or the permutation quantile of |t|), and the
  # simultaneous limits that agree with p.adj (R/p-adjust.R)
  crit <- pt$crit
  ci_se <- pt$ci_se              # HC3 SEs with a robust permlist
  pairs$conf.low <- cm - crit*ci_se
  pairs$conf.high <- cm + crit*ci_se
  pairs$lsd <- crit*ci_se
  if (!is.null(pt$crit_adj)) {
    pairs$adj.conf.low <- cm - pt$crit_adj*ci_se
    pairs$adj.conf.high <- cm + pt$crit_adj*ci_se
  }
  pairs$p.method <- if (perm) {
    if (identical(attr(e$permlist, "resampling"), "parametric bootstrap")) "bootstrap" else "permutation"
  } else if (adj == "tukey") "tukey" else "t"

  # log scale: the difference is the log of the ratio of the means;
  # logit scale: the log of the odds ratio
  pairs <- pm_ratio_cols(pairs, pm_ratio_kind(e$trans, model, isTRUE(e$link_scale)))
  # back-transformed means: the differences of the means shown (probabilities, counts), with profile limits
  if (!is.null(means$response)) {
    rd_J <- m$grad
    rd_Vb <- m$grad_vcov
    if (is.null(rd_J) && !is.null(m$deriv) && !is.null(e$vcovm) && ncol(K) == ncol(e$vcovm)) {
      rd_W <- as.matrix(K)                    # (the gradient of the means on their working scale)
      rd_J <- as.vector(m$deriv) * rd_W
      rd_Vb <- e$vcovm
    } else if (!is.null(rd_J)) rd_W <- rd_J/m$work$d
    if (!is.null(rd_J)) {
      # the df of the response difference D (not proportional to the model-scale difference: it carries the
      # variance of the means, e.g. whole-plot strata) from the model's df rule; the user's df as given; inner-outer
      # df belong to the stratum of the difference, whatever its scale (R/df-innerouter.R)
      rd_df <- if (perm) NULL else if (isTRUE(e$df_user) || !is.null(e$inf$io)) pairs$df else pm_resp_df(e)
      on_resp <- identical(attr(eqm, "scale"), "response")
      pairs <- pm_response_diff_cols(pairs, means$response[pt$j] - means$response[pt$i],
                                     rd_J[pt$j, , drop = FALSE] - rd_J[pt$i, , drop = FALSE], rd_Vb,
                                     bad = is.na(means$response.std.error[pt$i]) | is.na(means$response.std.error[pt$j]),
                                     df = rd_df, level = e$slevel, adj = adj, fams = attr(pt, "families"),
                                     dist = pm_dist_pairs(m$work, pt$j, pt$i, rowSums(
                                       (rd_W %*% as.matrix(rd_Vb))[pt$j, , drop = FALSE] * rd_W[pt$i, , drop = FALSE])),
                                     eqm = if (on_resp) eqm,
                                     parts = means$response.std.error[pt$j] + means$response.std.error[pt$i],
                                     low_df = function(r) {
                                       a <- rd_W[pt$j[r], , drop = FALSE]
                                       b <- rd_W[pt$i[r], , drop = FALSE]
                                       pmin(rd_df(a), rd_df(b), rd_df(a - b), na.rm = TRUE)
                                     })
    }
  }
  if (!is.null(eqm) && identical(attr(eqm, "scale"), "response") && is.null(pairs$response)) {
    stop("equivalence_scale = \"response\": the pairs have no response-scale differences here; give the ",
         "margins on the scale of the comparisons.", call. = FALSE)
  }
  # class probabilities (R/categorical.R): pairs of two classes compare different things, left out
  cv <- if (inherits(model, "pm_catfit")) model$var
  if (!is.null(cv) && cv %in% names(e$label)) {
    cl <- as.character(e$label[[cv]])
    pairs <- pairs[cl[pt$i] == cl[pt$j], , drop = FALSE]
  }
  pairs
}

## The settings: what was done, by name, for printing, advice and other code; 'm' from pm_tidy_means().
pm_tidy_settings <- function(e, m) {
  means <- m$means
  vars <- e$vars
  model <- e$model
  trans <- e$trans
  permlist <- e$permlist
  perm <- is.list(permlist)
  avg <- m$average
  ba <- m$bias$on
  # class probabilities (R/categorical.R) are averaged on the probability (response) scale
  if (inherits(model, "pm_catfit") && model$what != "link") avg <- "response"
  df_method <- if (perm) {
    "permutation"
  } else if (length(e$Df) && isTRUE(e$df_user)) {
    "user"
  } else {
    e$inf$label              # R/inference.R
  }
  cov_cols <- setdiff(names(e$label), vars)
  settings <- list(
    modelterm = e$modelterm,
    level = e$slevel,
    adjust = e$adj,
    compare = isTRUE(e$compare),          # comparisons asked for (adj, atvar, permlist, letter_ci): the one flag of pm_setup()
    letter_ci = isTRUE(e$letter_ci),
    atvar = e$atvar,
    df_method = df_method,
    df_cases = pm_df_cases(e$inf, user = perm || identical(df_method, "user")),           # inner-outer: what the residual stratum counts (R/df-innerouter.R)
    vcov_adjust = isTRUE(e$vcov_adjust),
    vcov = if (is.null(e$vcov_label)) "model" else e$vcov_label,
    source = pm_fb_label(model),                 # where the basis comes from (R/foreign.R)
    equivalence = pm_equiv_margins(e$equivalence),
    comparison = e$cmp_int,
    back_transform = pm_back_label(means, e$trans_by, isTRUE(e$link_scale), model, ba, avg,
                                   over = if (identical(pm_weights_label(e$weights), "rows")) "the data rows" else
                                     pm_over_factors(model, e$ctr.matrix$preddf, vars), bias_method = m$bias$method,
                                   trans = if (identical(e$trans_by, "trans")) trans),
    response = pm_response_label_info(model, trans, isTRUE(e$link_scale), !is.null(means$response),
                                      from_formula = grepl("model formula", paste(e$trans_by, collapse = ""))),
    bias_adjust = m$bias_sigma,
    singular = pm_singular(model),
    average = avg,
    weights = if (is.null(e$weights)) "equal" else pm_weights_label(e$weights),   # how cells are weighted
    weights_by = e$ctr.matrix$weights_by,     # what "proportional" etc. count: rows or frequency weights
    cov_reduce = if (identical(pm_weights_label(e$weights), "rows")) "rows" else   # (weights = "rows": each row's)
      pm_cov_reduce_label(e$cov_reduce),   # covariates not given in 'covariate' (no effect without any)
    nperm = if (perm) pm_perm_n(permlist) else NA_integer_,
    covariates = if (length(cov_cols)) unique(e$label[cov_cols]) else NULL,
    component = if (is.null(pm_zi_component(model)) && !pm_is_ziplss(model)) NA_character_ else e$mean_type,
    model_class = pm_class_label(model),
    version = as.character(utils::packageVersion("predictmeans"))
  )
  settings[c("response_factor", "responses")] <- pm_mv_settings(model)        # (several responses: R/multi-response.R)
  settings$user_weights <- e$ctr.matrix$user_weights   # (weights = your own: combinations, scaled weights)
  # whose mean each row is, in one line (B3; NULL when there is nothing to say)
  settings$estimand <- pm_estimand(settings, pm_over_factors(model, e$ctr.matrix$preddf, vars),
                                   if (!is.null(means$response)) names(tryCatch(pm_re_levels(model), error = function(e) NULL)),
                                   given = e$covariate,
                                   ba = ba)
  # survey margins (R/survey-margins.R): what their SEs include
  if (pm_svy_margins_wanted(model, settings$weights, e$permlist, e$vcov)) {
    svy <- e$svy
    if (is.null(svy$aug)) svy <- NULL
    settings$survey_margins <- if (is.null(svy)) "covariate mix fixed" else svy$kind
    settings$estimand <- sub("\\.$", paste0("; ", pm_survey_text(settings$survey_margins, settings$weights)),
                             settings$estimand)
  }
  zi <- pm_zi_component(model)
  if (!is.null(zi)) {
    message(if (identical(e$mean_type, "overall")) paste0(
      "The model has zero inflation: the means are the overall means (1 - pi) mu (mean_type = \"overall\"), ",
      "averaged over the cells of the grid; 'estimate' is their log, the ratios are of these means.") else
      paste(attr(zi, "note"), "mean_type = \"overall\" gives the overall means."))
  }
  settings
}

## Derivative of the back-transformation at the means (link scale): the
## family's mu.eta for a non-identity link, exp for a log, else the user's
## 'trans' by central differences (R/deriv.R). The one place for h' (also
## pm_back_funs()).
pm_back_deriv <- function(trans, eta, model, link_scale) {
  if (link_scale) {
    fam <- pm_means_family(model)
    link <- if (is.list(fam)) fam$link else NULL
    if (is.character(link) && link %in% c("logit", "probit", "cauchit", "cloglog", "identity", "log", "sqrt",
                                          "1/mu^2", "inverse")) {
      return(stats::make.link(link)$mu.eta(eta))
    }
    if (is.list(fam) && is.function(fam$mu.eta)) return(fam$mu.eta(eta))
  }
  if (identical(trans, exp) || identical(trans, stats::make.link("log")$linkinv)) return(exp(eta))
  # (a 'trans' without known edges or pole, and small means: the step on the scale of the means)
  own <- is.null(attr(trans, "domain")) && is.null(attr(trans, "pole"))
  big <- suppressWarnings(max(abs(eta[is.finite(eta)])))
  d <- pm_fd_fun(function(x) as.numeric(trans(x)), scale = if (own && is.finite(big)) max(min(big, 1), 1e-6) else 1,
                 room = pm_fd_room(trans))
  vapply(eta, function(e) if (is.na(e)) NA_real_ else d(e), numeric(1))
}

## The letter groups as column 'group' of the means, or '.group' when a factor of the means is itself named 'group'
## (as emmeans' cld()). Every front end with letters.
pm_letters_of <- function(means) {             # (the letters of a means table, or NULL; readers use this)
  g <- if (is.character(means$.group)) means$.group else means$group
  if (is.null(g) || is.factor(g)) NULL else g
}
pm_set_letters <- function(means, grp) {
  means[[if ("group" %in% names(means)) ".group" else "group"]] <- trimws(grp)   # (stored trimmed: pm_letters_align())
  means
}

## The pairs of every front end (2026-12-18): with 'atvar' only the pairs within a level (the families; pairs across
## levels have no adjusted p-value), a 'contrast' label ("A:L - B:L"; within a level without the atvar factors, which
## 'by' names: "A - B"), and the column order of pm_col_order().
pm_pairs_tidy <- function(pairs, vars = NULL, atvar = NULL) {
  if (!is.data.frame(pairs) || is.null(pairs$level1)) return(pm_col_order(pairs, c("by", "contrast")))
  within <- !is.null(pairs$by) & !is.na(if (is.null(pairs$by)) NA else pairs$by)
  if (length(atvar) && !is.null(pairs$by)) {
    pairs <- pairs[within, , drop = FALSE]
    within <- rep(TRUE, nrow(pairs))
  }
  short <- function(l) {
    keep <- !(vars %in% atvar)
    p <- strsplit(as.character(l), ":", fixed = TRUE)
    vapply(p, function(z) if (length(z) == length(vars) && any(keep) && !all(keep)) paste(z[keep], collapse = ":") else
      paste(z, collapse = ":"), "")
  }
  a <- as.character(pairs$level1)
  b <- as.character(pairs$level2)
  if (any(within) && length(atvar)) {
    a[within] <- short(a[within])
    b[within] <- short(b[within])
  }
  if (is.null(pairs$contrast)) pairs$contrast <- paste(a, "-", b)
  rownames(pairs) <- NULL
  pm_col_order(pairs, c("by", "contrast", "level1", "level2"))
}

## The second-scale blocks of a table (each a value with its SE and limits), as pm_col_order() places them.
pm_second_scales <- c("response", pm_ratio_prefixes, "prediction")

## One column order for every result table (2026-12-18): the keys first (with 'atvar' the atvar factors, then the
## other factors; pairs: by, contrast, level1, level2; then covariates), the model-scale statistics, each
## second-scale block whole (response, ratio, ... with its SE and limits), then the letters and bookkeeping.
## Columns it does not know keep their order: before the statistics they are keys, after them statistics (pd, ...).
pm_col_order <- function(tab, keys = NULL) {
  if (!is.data.frame(tab)) return(tab)
  nm <- names(tab)
  keys <- intersect(keys, nm)
  # the estimate with its precision and limits, then its test (the limits describe the estimate; df serves both)
  stats <- c("estimate", "std.error", "posterior.sd", "df", "conf.low", "conf.high", "adj.conf.low", "adj.conf.high",
             "comparison.low", "comparison.high", "statistic", "p.value", "p.adj", "p.equiv", "lsd")
  sc <- unlist(lapply(pm_second_scales, function(q)
    paste0(q, c("", ".std.error", ".posterior.sd", ".df", ".conf.low", ".conf.high", ".adj.conf.low", ".adj.conf.high"))))
  tail <- c("group", ".group", "n", "estimable", "p.method", "scale")
  # columns before the first statistic are keys too (factors, covariates), in their order after 'keys'
  k1 <- match(TRUE, nm %in% c(stats, sc), nomatch = length(nm) + 1L)
  keys <- c(keys, setdiff(nm[seq_len(k1 - 1L)], c(keys, sc, tail)))
  other <- setdiff(nm, c(keys, stats, sc, tail))
  tab[c(keys, intersect(stats, nm), other, intersect(sc, nm), intersect(setdiff(tail, keys), nm))]
}

## The ratio columns of a pairs or contrasts table whose estimates are log
## ratios: the ratio exp(estimate), its SE by the delta method (exp(estimate)
## x std.error, as emmeans' type = "response"; none for Bayesian tables), and
## exp() of every set of limits the table has (pointwise and simultaneous;
## exact: exp is monotone, as for the posterior median).
## 'pre' is the column prefix ("ratio", "odds.ratio", ...), or the kind of
## pm_ratio_kind() ("log", "logit", "hazard", "time"); NULL adds nothing.
pm_ratio_cols <- function(tab, pre) {
  if (is.null(pre)) return(tab)
  pre <- switch(pre, log = "ratio", logit = "odds.ratio", hazard = "hazard.ratio", time = "time.ratio", pre)   # (pm_ratio_prefixes)
  r <- exp(tab$estimate)
  tab[[pre]] <- r
  if (!is.null(tab$std.error)) tab[[paste0(pre, ".std.error")]] <- r*tab$std.error   # (Bayesian: no SE)
  for (s in c("conf.low", "conf.high", "adj.conf.low", "adj.conf.high")) {
    if (!is.null(tab[[s]])) tab[[paste0(pre, ".", s)]] <- exp(tab[[s]])
  }
  tab
}

## "log" when differences of the means are log ratios (log link or
## trans = exp), "logit" for log odds ratios, "hazard" for log hazard ratios
## (Cox models), "time" for log time ratios (survreg on log time), else NULL.
pm_ratio_kind <- function(trans, model, link_scale) {
  ex <- link_scale || identical(trans, exp)
  if (inherits(model, c("coxph", "coxme"))) return(if (ex) "hazard")
  if (inherits(model, "survreg")) return(if (ex && !is.null(pm_linkinv.survreg(model))) "time")
  if (link_scale) {
    fam <- pm_means_family(model)
    link <- if (is.list(fam)) fam$link else ""
    if (identical(link, "log")) return("log")
    if (identical(link, "logit")) return("logit")
    return(NULL)
  }
  if (identical(trans, exp)) "log" else NULL
}

## (pm_finish(): add the stable slots and set the class.)
## The family of the scale the means are on, for the link's name and derivative: family(model), except for a
## gam with several linear predictors (pm_linkinv.gam(), R/adapter.R), whose means are of the first predictor
## (or the log overall means of ziplss): a log link where the means are back-transformed with exp, else none.
pm_means_family <- function(model) {
  if (inherits(model, "gam") && isTRUE(model$family$nlp > 1)) {
    return(if (pm_gam_lp(model) == 1L && model$family$family %in% c("twlss", "gammals", "ziplss")) list(link = "log"))
  }
  tryCatch(stats::family(model), error = function(e) NULL)
}

pm_finish <- function(outputlist, parts) {
  outputlist$means <- parts$means
  outputlist$pairs <- parts$pairs
  outputlist$settings <- parts$settings
  attr(outputlist, "vcov") <- parts$vcov
  attr(outputlist, "df_basis") <- parts$df_basis
  class(outputlist) <- c("predictmeans", "pdmlist")
  outputlist
}

## The means (model scale) and their covariance matrix, named by the mean
## labels ("level1:level2"). With these, multcomp::glht() and
## marginaleffects::hypotheses() can test any contrast of the means.
#' @exportS3Method coef predictmeans
coef.predictmeans <- function(object, ...) {
  stats::setNames(object$means$estimate, rownames(attr(object, "vcov")))
}
#' @exportS3Method vcov predictmeans
vcov.predictmeans <- function(object, ...) {
  V <- attr(object, "vcov")
  if (is.null(V)) stop("This result has no covariance matrix of the means.", call. = FALSE)
  V
}

## Methods for marginaleffects (registered when it is loaded), so that
## marginaleffects::hypotheses() works on the means; its delta method changes
## the coefficients with set_coef().
#' @exportS3Method marginaleffects::get_coef predictmeans
get_coef.predictmeans <- function(model, ...) coef.predictmeans(model)
#' @exportS3Method marginaleffects::set_coef predictmeans
set_coef.predictmeans <- function(model, coefs, ...) {
  model$means$estimate <- unname(coefs)
  model
}
#' @exportS3Method marginaleffects::get_vcov predictmeans
get_vcov.predictmeans <- function(model, ...) vcov.predictmeans(model)

#' @exportS3Method as.data.frame predictmeans
as.data.frame.predictmeans <- function(x, row.names = NULL, optional = FALSE,
                                       what = c("means", "pairs"), ...) {
  pm_result_table(x, if (!missing(what)) what, c("means", "pairs"), row.names)
}

## The tables of a classed result as data frames: tidy() and as.data.frame()
## of predictmeans(), covariatemeans() / semipred() (pm_curves), pm_slopes()
## and contrastmeans(), in one place. 'tables': the result's table names;
## without 'what', the first of them that the result has.
pm_result_table <- function(x, what, tables, row.names = NULL, scale = "model") {
  what <- if (is.null(what)) tables[!vapply(tables, function(t) is.null(x[[t]]), logical(1))][1] else
    match.arg(what, tables)
  out <- if (is.na(what)) NULL else x[[what]]
  if (is.null(out)) stop("There is no '", if (is.na(what)) tables[1] else what, "' table in this result.", call. = FALSE)
  if (!is.null(row.names)) rownames(out) <- row.names
  scale <- match.arg(scale, c("model", "response"))
  if (scale == "response" && !is.null(out$estimate)) {            # (joint tests: the same on every scale)
    out <- pm_tidy_scale(out, if (identical(x$settings$contr_scale, "response") || what == "means") "response")
  }
  out
}

## tidy(scale = "response"): the table with the back-transformed block in the standard heads. The block is
## 'response' (means; differences of back-transformed curves with contr_scale = "response") or, for pairs and
## contrasts, the ratio (ratio, odds.ratio, hazard.ratio, time.ratio), else 'response': its value becomes
## 'estimate' and each 'block.<x>' column '<x>' (std.error, posterior.sd, conf.low, ..., adj.conf.high). The
## model-scale estimate, its SE and limits, lsd and comparison limits are left out (no model-scale number under a
## response-scale head); the tests (df, statistic, p.value, p.adj, p.equiv) stay: a monotone transformation tests
## the same hypothesis. For a 'response' block 'statistic' is left out too (it is the model-scale estimate over its SE,
## not the response-scale ones); p.value stays the model-scale test. A 'scale' column names the block ('.scale' when a
## factor is named scale). Stops when the table has none.
pm_tidy_scale <- function(tab, prefer = NULL) {
  pre <- intersect(c(prefer, pm_ratio_col(tab), "response"), names(tab))[1]
  if (is.na(pre)) {
    stop("This table has one scale (no back-transformed or ratio columns): use scale = \"model\".", call. = FALSE)
  }
  nm <- names(tab)
  sub_cols <- nm[startsWith(nm, paste0(pre, "."))]
  suffix <- substring(sub_cols, nchar(pre) + 2L)
  second <- unlist(lapply(pm_second_scales, function(q) nm[nm == q | startsWith(nm, paste0(q, "."))]))
  drop <- c("std.error", "posterior.sd", "conf.low", "conf.high", "adj.conf.low", "adj.conf.high", "lsd",
            "comparison.low", "comparison.high", if (pre == "response") "statistic", second)
  # (the block's values in the standard heads, in place: unknown statistics such as pd stay after estimate)
  out <- tab
  out$estimate <- tab[[pre]]
  out[suffix] <- tab[sub_cols]
  out <- out[setdiff(names(out), setdiff(drop, suffix))]
  keys <- names(tab)[seq_len(match(TRUE, names(tab) %in% c("estimate", second), nomatch = 1L) - 1L)]
  out[[if ("scale" %in% keys) ".scale" else "scale"]] <- switch(pre, response = "response", ratio = "ratio", odds.ratio = "odds ratio",
                                                                hazard.ratio = "hazard ratio", time.ratio = "time ratio")
  pm_col_order(out, keys)
}

#' Predicted Means and Pairwise Comparisons as Data Frames
#'
#' @description
#' Return the \code{means} or \code{pairs} table of a \code{\link{predictmeans}} result (\code{glance()}: one row
#' describing it). The tables have fixed column
#' names (see the Value section of \code{\link{predictmeans}}) and unrounded values, which makes them easy to use in
#' further analysis, reports, Shiny apps or AI tools. \code{tidy()} is the generic from package \pkg{generics} (also
#' used by \pkg{broom}); \code{as.data.frame()} needs no other package.
#' \code{coef()} and \code{vcov()} return the means (on the model scale, as in the \code{estimate} column) and
#' their covariance matrix (Kenward-Roger adjusted when the means are), named by the mean labels. With them,
#' \code{multcomp::glht()} or \code{marginaleffects::hypotheses()} can test any contrast of the means, e.g.
#' \code{hypotheses(pm, hypothesis = "n2 - n0 = 0")} (normal-based). Recent versions of \pkg{marginaleffects} need
#' the class listed first: \code{options(marginaleffects_model_classes = "predictmeans")}.
#' @usage
#' \method{tidy}{predictmeans}(x, what = c("means", "pairs"), scale = c("model", "response"), ...)
#'
#' \method{glance}{predictmeans}(x, ...)
#'
#' \method{as.data.frame}{predictmeans}(x, row.names = NULL, optional = FALSE,
#'               what = c("means", "pairs"), ...)
#'
#' \method{coef}{predictmeans}(object, ...)
#'
#' \method{vcov}{predictmeans}(object, ...)
#' @param x A result of \code{\link{predictmeans}}.
#' @param object A result of \code{\link{predictmeans}}.
#' @param what Which table: \code{"means"} (the default) or \code{"pairs"}.
#' @param scale \code{"model"} (the default): the table as stored, \code{estimate} on the model (link) scale with the
#'   back-transformed columns beside it. \code{"response"}: the same rows with the back-transformed values in the
#'   standard columns (\code{estimate}, \code{std.error}, \code{conf.low}, \code{conf.high}, \code{adj.conf.*}) and
#'   a \code{scale} column saying which: \code{"response"} for means, the ratio for pairs (\code{"ratio"},
#'   \code{"odds ratio"}, \code{"hazard ratio"}, \code{"time ratio"}; else \code{"response"}). The model-scale
#'   estimate, SE and limits are left out; \code{df}, \code{statistic} and the p-values stay (a monotone
#'   back-transformation tests the same hypothesis). It stops when the table has one scale. The same argument works
#'   in \code{tidy()} of \code{\link{contrastmeans}}, \code{\link{covariatemeans}}, \code{\link{semipred}},
#'   \code{\link{pm_slopes}} (which only checks the scale the slopes were made on) and Bayesian results; joint tests
#'   are returned as they are.
#' @param row.names Optional row names for the result.
#' @param optional Not used.
#' @param \dots Not used.
#' @return
#' A data frame; for \code{coef()} a named vector and for \code{vcov()} a matrix. \code{glance()} gives one row:
#' \code{modelterm}, \code{n.means}, \code{n.pairs}, \code{nobs} (observations in the cells), \code{df.method},
#' \code{adjust}, \code{level}, \code{vcov}, \code{vcov.adjust}, \code{sed.min}, \code{sed.mean}, \code{sed.max}
#' (standard errors of the differences), \code{lsd.mean}, \code{nperm} and \code{model.class}.
#' @seealso \code{\link{predictmeans}}, \code{\link{autoplot.predictmeans}}, \code{\link{advice}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#'   library(predictmeans)
#'   Oats <- as.data.frame(nlme::Oats)
#'   Oats$nitro <- factor(Oats$nitro)
#'   fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#'   pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
#'   summary(pm)
#'   as.data.frame(pm)
#'   head(as.data.frame(pm, what = "pairs"))
#'   glance(pm)
#'
#'   # Any contrast of the means from coef() and vcov(): Victory - Golden Rain at nitro 0.6
#'   b <- coef(pm)
#'   L <- (names(b) == "0.6:Victory") - (names(b) == "0.6:Golden Rain")
#'   c(estimate = sum(L*b), SE = sqrt(drop(L %*% vcov(pm) %*% L)))
#' @name tidy.predictmeans
#' @aliases as.data.frame.predictmeans coef.predictmeans vcov.predictmeans glance.predictmeans
NULL

#' @exportS3Method generics::tidy predictmeans
tidy.predictmeans <- function(x, what = c("means", "pairs"), scale = c("model", "response"), ...) {
  pm_result_table(x, if (!missing(what)) what, c("means", "pairs"), scale = match.arg(scale))
}

## One row describing a result (the generics/broom glance()).
#' @exportS3Method generics::glance predictmeans
glance.predictmeans <- function(x, ...) {
  s <- x$settings
  m <- x$means
  p <- x$pairs
  rng <- function(v) if (length(v) && any(is.finite(v))) range(v[is.finite(v)]) else c(NA_real_, NA_real_)
  sed <- rng(if (is.null(p)) NULL else p$std.error)
  lsd <- if (is.null(p) || is.null(p$lsd)) NA_real_ else mean(p$lsd[is.finite(p$lsd)])
  num <- function(v) if (is.null(v) || !length(v)) NA_real_ else as.numeric(v)[1]
  chr <- function(v) if (is.null(v) || !length(v)) NA_character_ else paste(v, collapse = ", ")
  data.frame(modelterm = chr(s$modelterm), n.means = nrow(m), n.pairs = if (is.null(p)) 0L else nrow(p),
             nobs = if (is.null(m$n)) NA_real_ else sum(m$n, na.rm = TRUE), df.method = chr(s$df_method),
             adjust = chr(s$adjust), level = num(s$level), vcov = chr(s$vcov), vcov.adjust = isTRUE(s$vcov_adjust),
             sed.min = sed[1], sed.mean = if (is.null(p)) NA_real_ else mean(p$std.error[is.finite(p$std.error)]),
             sed.max = sed[2], lsd.mean = lsd, nperm = num(s$nperm), model.class = chr(s$model_class),
             stringsAsFactors = FALSE) |>
    pm_mv_glance(s)
}

## Means that cannot be estimated: NA in every column computed from them (estimate, SE, df, limits and comparison
## limits on both scales, letters); the keys 'vars' (a factor may be called "group": the letters are then
## ".group", pm_set_letters()), covariate values and n stay. One rule for every front end (outside reviews F01 of
## 2026-12-10 and 2026-12-21).
pm_mask_nonestimable <- function(means, vars = character(0)) {
  ne <- means$estimable %in% FALSE
  if (!any(ne)) return(means)
  cols <- grep("^(estimate|std\\.error|df$|conf\\.|comparison\\.|response|lsd$)", names(means), value = TRUE)
  cols <- c(setdiff(cols, vars), intersect(setdiff(c("group", ".group"), vars), names(means)))
  means[ne, cols] <- NA
  means
}

## The covariates of a reference grid held at fixed values (for settings$covariates): its numeric columns other
## than 'exclude' (the factors of the term, the covariate of a curve or slope), one row per distinct set; NULL
## when there is none.
pm_cov_fixed <- function(grid, exclude = character(0)) {
  if (is.null(grid)) return(NULL)
  keep <- vapply(grid, function(v) is.numeric(v) && !is.matrix(v), logical(1)) & !names(grid) %in% exclude
  if (!any(keep)) return(NULL)
  out <- unique(grid[keep])
  rownames(out) <- NULL
  out
}

## What 'cov_reduce' did, for the settings (outside review F10, 2026-12-10): "mean", "median", "average"
## (the observed profiles) or another function the user gave, as its code on one line ("function (x) quantile(x,
## 0.75)"; outside review 2026-12-21, item 5: "function" did not say which)
pm_cov_reduce_label <- function(cr) {
  if (is.null(cr) || identical(cr, mean)) return("mean")
  if (identical(cr, "average")) return("average")
  if (identical(cr, stats::median)) return("median")
  if (is.function(cr)) return(paste(trimws(deparse(cr, width.cutoff = 500L)), collapse = " "))
  "function"
}

## Whose mean each row is, in one line (B3; the 2026-12-21 review, item 5): the random effects (a typical cluster, or
## the average over them with bias_adjust; said only when the means are back-transformed: on a linear scale the two
## are the same), the fixed factors averaged over with their weights, and how the covariates are set. NULL when the
## mean averages over nothing. 's': the settings; 'over': pm_over_factors(); 're': names of the grouping factors;
## 'given': covariates whose values the user gave.
## The covariates whose values the user gave ('covariate' of predictmeans()): the names of a list or named vector,
## or, for an unnamed numerical vector (one value per covariate, in their order), the model's covariates 'cv'
pm_given_covariates <- function(given, cv) {
  if (is.null(given)) return(NULL)
  if (!is.null(names(given))) return(names(given))
  if (is.numeric(given)) return(cv[seq_len(min(length(given), length(cv)))])
  if (is.character(given)) given
}

pm_estimand <- function(s, over, re = NULL, given = NULL, ba = NULL) {
  w <- if (is.null(s$weights)) "equal" else s$weights
  wtxt <- switch(w, equal = "equal weights", proportional = "weights proportional to their frequencies",
                 outer = "the products of each factor's frequencies", cells = "each mean's own cell frequencies",
                 flat = "equal weights over the cells with data",
                 user = "your weights (equal weights over the factors they do not name)", w)
  cv <- names(s$covariates)
  given <- pm_given_covariates(given, cv)
  rest <- setdiff(cv, given)
  parts <- c(
    if (length(re)) {
      # (ba: bias_adjust on; settings$bias_adjust is NA with random slopes and average = "response")
      on <- if (!is.null(ba)) isTRUE(ba) else !is.null(s$bias_adjust) && !anyNA(s$bias_adjust)
      if (on) paste0("averaged over the random effects of ",
                                                                    paste(re, collapse = " and ")) else
        paste0("for a typical ", paste(re, collapse = " and "), " (random effects at 0)")
    },
    if (identical(w, "rows")) paste0("averaged over the data rows, each keeping its values of the variables not in ",
                                     "the term", if (length(given)) paste0(" (", paste(given, collapse = ", "),
                                                                           " as given)")) else
      if (length(over)) paste0("averaged over ", paste(over, collapse = ", "), " with ", wtxt),
    if (length(rest) && !identical(w, "rows")) {
      paste0(if (length(given)) "other covariates" else "covariates", if (identical(s$cov_reduce, "average"))
        " averaged over their observed values" else paste0(" at their ", s$cov_reduce))
    })
  if (!length(parts)) return(NULL)
  paste0("Each mean: ", paste(parts, collapse = "; "), ".")
}

## The fixed factors a mean averages over (for the back-transformation note): those of the fixed formula
## (pm_fixed_factors(), R/advice.R) that are not in the term, without the variables of random-effect smooths of a
## gam (s(block, bs = "re"): left out of the means, not averaged over).
pm_over_factors <- function(model, data, vars) {
  f <- tryCatch(pm_fixed_factors(model, data), error = function(e) character(0))
  re <- if (pm_smooth_fit(model)) unlist(lapply(model$smooth, function(sm) if (inherits(sm, "random.effect")) sm$term))
  setdiff(f, c(vars, pm_term_vars(vars), re))          # (a term written factor(trt) is the variable trt)
}
