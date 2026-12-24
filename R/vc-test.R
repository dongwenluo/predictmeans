## Tests of variance components, one per row of the varcomp() table
## (varcomp(test = TRUE); dev/predictmeans-2.0-plan.md). Each row's
## hypothesis is a model one would fit, refitted:
##   a term with one variance ((1 | g), a smooth block)     the term dropped              kind "drop"
##   the variance of a slope in (1 + x | g)                  (1 | g)                       "reduce"
##   the intercept variance of (1 + x | g), or a variance    the whole term dropped        "drop_term"
##     of a structured term (ar1(), cs(), ...)
##   a covariance of (1 + x | g)                             (1 + x || g), diag() in glmmTMB "zero_cov"
##   the correlation of ar1(), ou(), cs()                    homdiag() / diag()            "zero_cor"
##   the residual variance                                   no test                       "none"
## Step 1 (this file): the hypotheses, the refits and the likelihood ratio
## statistics. 'kind' and 'npar' (the number of covariance parameters set
## to zero) say which reference distribution a p-value needs (boundary
## mixtures, or the exact restricted LRT for one variance of a linear mixed
## model).

## The model behind a fit: "semireg" (semireg()/semireg_tmb(), refitted by
## pm_sr_refit()), "mer" (lmer/glmer), "glmmTMB"; NULL for other classes.
pm_vc_engine <- function(model) {
  if (inherits(model, "semireg")) return("semireg")
  if (inherits(model, "merMod")) return("mer")
  if (inherits(model, "glmmTMB")) return("glmmTMB")
  NULL
}

pm_vc_dp <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = " ")

## The random terms of a model formula as written: text, left-hand side,
## grouping text, components (column names of the term's design; NULL when
## they can't be computed) and structure ("us" for a plain bar).
pm_vc_formula_terms <- function(f, mf) {
  sp <- pm_special_terms(f)
  bars <- pm_plain_bars(f, sp)
  one <- function(e, special) {
    bar <- if (special) e[[2]] else e
    lhs <- bar[[2]]
    comps <- tryCatch(colnames(stats::model.matrix(stats::as.formula(paste("~", pm_vc_dp(lhs))), mf)),
                      error = function(err) NULL)
    list(text = if (special) pm_vc_dp(e) else paste0("(", pm_vc_dp(bar), ")"), lhs = lhs, group = pm_vc_dp(bar[[3]]),
         comps = comps, struct = if (special) as.character(e[[1]]) else "us")
  }
  c(lapply(bars, one, special = FALSE), lapply(sp, one, special = TRUE))
}

## The fitted random terms, each with its varcomp() group name, structure
## code and the formula term it comes from (matched by grouping and
## components). For a semireg fit the smooth blocks are marked.
pm_vc_terms <- function(model) {
  eng <- pm_vc_engine(model)
  fit <- if (eng == "semireg") model$semer else model
  if (eng == "semireg") {
    f <- model$refit$formula
    blocks <- names(model$refit$smoothZ)
    mf <- model$refit$data
  } else {
    f <- stats::formula(fit)
    blocks <- character(0)
    mf <- tryCatch(stats::model.frame(fit), error = function(e) NULL)
  }
  ft <- pm_vc_formula_terms(f, mf)
  re <- pm_re_terms(fit)
  tmb <- inherits(fit, "glmmTMB")
  cov <- if (!tmb) pm_mer_cov(fit)                              # (lme4 terms: R/mer-cov.R)
  vc_names <- if (tmb) names(glmmTMB::VarCorr(fit)$cond) else pm_vc_mer_groups(fit, cov)
  codes <- if (tmb) vapply(glmmTMB::VarCorr(fit)$cond, function(v) names(attr(v, "blockCode")), "") else
    vapply(cov, `[[`, "", "code")
  used <- logical(length(ft))
  terms <- vector("list", length(re))
  for (j in seq_along(re)) {
    tm <- re[[j]]
    cand <- which(!used & vapply(ft, function(x) identical(x$group, tm$group), logical(1)))
    if (length(cand) > 1) {
      exact <- cand[vapply(ft[cand], function(x) identical(x$comps, tm$comps), logical(1))]
      size <- cand[vapply(ft[cand], function(x) length(x$comps) == length(tm$comps), logical(1))]
      cand <- if (length(exact)) exact else if (length(size)) size else cand
    }
    hit <- if (length(cand)) cand[1] else NA_integer_
    if (!is.na(hit)) used[hit] <- TRUE
    npar <- if (tmb) pm_tmb_ntheta(fit$modelInfo$reStruc$condReStruc[[j]]) else length(cov[[j]]$par)
    terms[[j]] <- list(group = vc_names[j], comps = tm$comps, k = length(tm$comps), code = codes[j], npar = npar,
                       smooth = tm$group %in% blocks && length(tm$comps) == 1,
                       term = if (!is.na(hit)) ft[[hit]], index = hit)
  }
  # glmmTMB with dispformula = ~0: a structured term is the residual covariance
  resid_struct <- tmb && identical(pm_vc_dp(fit$modelInfo$allForm$dispformula), "~0")
  list(terms = terms, formula_terms = ft, formula = f, engine = eng, fit = fit, blocks = blocks,
       resid_struct = resid_struct)
}

## One hypothesis per varcomp() row: list(row, label, kind, npar, change,
## block); 'change' maps the formula's random-term texts to those of the
## reduced model, 'block' is a smooth block to drop (semireg).
pm_vc_hypotheses <- function(model) {
  info <- pm_vc_terms(model)
  tmb <- inherits(info$fit, "glmmTMB")
  out <- list()
  cur <- NA_integer_                      # the random term being worked on
  add <- function(row, label, kind, npar = NA, change = NULL, block = NULL) {
    out[[length(out) + 1L]] <<- list(row = row, label = label, kind = kind, npar = npar, change = change,
                                      block = block, term = cur)
  }
  for (cur in seq_along(info$terms)) {
    tm <- info$terms[[cur]]
    g <- tm$group
    k <- tm$k
    ft <- tm$term
    if (tm$smooth) {
      add(paste(g, tm$comps, sep = "."), paste("smooth", g, "dropped"), "drop", 1, block = g)
      next
    }
    if (is.null(ft)) {
      for (cn in tm$comps) add(paste(g, cn, sep = "."), "not available (term not found in the formula)", "none")
      next
    }
    # (made by factories: functions made in the loop itself would all see the
    # last term's index)
    drop_it <- pm_vc_drop_fun(tm$index)
    make <- function(new) pm_vc_replace_fun(tm$index, new)
    # (lme4 writes homdiag() as diag(, hom = TRUE))
    with_struct <- function(s) paste0(if (tmb) s else "diag", "(", pm_vc_dp(ft$lhs), " | ", ft$group,
                                      if (!tmb && s == "homdiag") ", hom = TRUE", ")")
    lab_drop <- paste("drop", ft$text)
    code <- tm$code
    # a supplied covariance: propto() estimates one multiplier (row as
    # pm_tmb_varcomp() names it; dropping the term puts it on its boundary, a
    # 50:50 mixture), equalto() nothing to test
    if (isTRUE(unname(code) == "propto")) {
      add(paste0(g, ".scale"), lab_drop, "drop", 1, drop_it)
      next
    }
    if (isTRUE(unname(code) == "equalto")) next
    if (k == 1 || code == "homdiag") {      # one variance: the term dropped
      add(if (k == 1) paste(g, tm$comps, sep = ".") else paste0(g, ".var"), lab_drop, "drop", 1, drop_it)
      next
    }
    if (code == "us") {                     # (1 + x | g): k components, unstructured
      tl <- tryCatch(stats::terms(stats::as.formula(paste("~", pm_vc_dp(ft$lhs)))), error = function(e) NULL)
      labs <- if (is.null(tl)) character(0) else attr(tl, "term.labels")
      int <- if (is.null(tl)) 1L else attr(tl, "intercept")
      for (cn in tm$comps) {
        row <- paste(g, cn, sep = ".")
        rest <- setdiff(labs, cn)
        if (cn == "(Intercept)" || (int == 0 && cn %in% labs && !length(rest))) {
          add(row, lab_drop, "drop_term", k*(k + 1)/2, drop_it)
        } else if (cn %in% labs) {
          new <- if (int == 1 && !length(rest)) paste0("(1 | ", ft$group, ")") else
            paste0("(", paste(c(if (int == 0) "0", rest), collapse = " + "), " | ", ft$group, ")")
          add(row, paste(ft$text, "->", new), "reduce", k, make(new))
        } else {
          add(row, "not available (a level of a factor in the term)", "none")
        }
      }
      # (lme4's || keeps the levels of a factor correlated: (A || g) is (A | g). The columns of the term instead, each
      # with a variance of its own: pm_vc_columns())
      split <- !tmb && k > 1 && !all(tm$comps %in% c("(Intercept)", labs))
      nocov <- if (tmb) with_struct("diag") else if (split) {
        paste0("(0 + ", pm_vc_column(cur, seq_len(k)), " | ", ft$group, ")", collapse = " + ")
      } else paste0("(", pm_vc_dp(ft$lhs), " || ", ft$group, ")")
      nocov_label <- if (split) with_struct("diag") else nocov
      for (b in seq_len(k - 1)) for (a in (b + 1):k) {
        add(paste(g, tm$comps[a], tm$comps[b], sep = "."), paste(ft$text, "->", nocov_label), "zero_cov", k*(k - 1)/2,
            make(nocov))
      }
      next
    }
    # a structured term: its variances by dropping the whole term;
    # the correlation of ar1(), ou(), cs() set to 0
    zero <- switch(code, ar1 = , ou = , homcs = with_struct("homdiag"), hetar1 = , cs = with_struct("diag"), NULL)
    if (code %in% c("ar1", "hetar1", "cs", "homcs", "toep", "diag")) {
      # rows as pm_tmb_varcomp() names them; with dispformula = ~0 the term is
      # the residual covariance, and its variances are not tested (as the
      # residual variance)
      vrows <- if (code %in% c("ar1", "homcs")) paste0(g, ".var") else paste(g, tm$comps, sep = ".")
      for (r in vrows) {
        if (info$resid_struct) add(r, "no test (the residual covariance: dispformula = ~0)", "none")
        else add(r, lab_drop, "drop_term", tm$npar, drop_it)
      }
      if (!is.null(zero)) add(paste0("cor.", g), paste(ft$text, "->", zero), "zero_cor", 1, make(zero))
      if (code == "toep") for (l in seq_len(k - 1)) add(paste0("cor.", g, ".lag", l), "not available for toep()", "none")
    } else {
      # the full matrix (ou(), exp(), ...): variances and covariances
      E <- pm_vc_entries(stats::setNames(list(matrix(1, k, k, dimnames = list(tm$comps, tm$comps))), g))
      for (r in seq_along(E)) {
        if (attr(E, "type")[r] == "var") {
          if (info$resid_struct) add(names(E)[r], "no test (the residual covariance: dispformula = ~0)", "none")
          else add(names(E)[r], lab_drop, "drop_term", tm$npar, drop_it)
        }
        else if (!is.null(zero)) add(names(E)[r], paste(ft$text, "->", zero), "zero_cor", 1, make(zero))
        else add(names(E)[r], paste("not available for", paste0(code, "()")), "none")
      }
    }
  }
  cur <- NA_integer_
  fam <- tryCatch(stats::family(info$fit)$family, error = function(e) "gaussian")
  if (identical(fam, "gaussian")) add("residual", "no test (the residual variance)", "none")
  structure(out, info = info)
}

## Column j of random term i of an lme4 fit, as a variable of a reduced model's data: its name, and the data with the
## columns that the random terms 'txt' name.
pm_vc_column <- function(i, j) paste0(".pm_z", i, "_", j)
pm_vc_columns <- function(data, fit, txt) {
  if (!any(grepl(".pm_z", txt, fixed = TRUE))) return(data)
  # (from Z: getME(fit, "mmList") is computed again, with the options(contrasts = ) of now)
  Z <- lme4::getME(fit, "Z")
  Gp <- lme4::getME(fit, "Gp")
  k <- lengths(lme4::getME(fit, "cnms"))
  for (i in seq_along(k)) for (j in seq_len(k[[i]])) {
    data[[pm_vc_column(i, j)]] <- as.vector(Matrix::rowSums(Z[, seq(Gp[i] + j, Gp[i + 1], by = k[[i]]), drop = FALSE]))
  }
  data
}

pm_vc_drop_fun <- function(i) {
  force(i)
  function(txt) txt[-i]
}
pm_vc_replace_fun <- function(i, new) {
  force(i)
  force(new)
  function(txt) {
    txt[i] <- new
    txt
  }
}

## Refit with the random terms 'txt' (texts as in the formula; for a semireg
## fit without the smooth placeholders, and 'drop_block' a smooth block to
## leave out). Returns the fit: merMod, glmmTMB, or lm/glm when no random
## term is left (an lm wrapped to give the REML log-likelihood of a REML fit).
pm_vc_refit <- function(model, info, txt, drop_block = NULL, whole = FALSE) {
  if (info$engine == "semireg") {
    if (any(grepl(".pm_z", txt, fixed = TRUE))) model$refit$data <- pm_vc_columns(model$refit$data, info$fit, txt)
    return(pm_sr_refit(model, drop = drop_block, random = txt, whole = whole))
  }
  # (on the rows of the full fit: a grouping factor left out may have missing values)
  pm_refit_same_rows(info$fit, function(data) pm_vc_refit_call(info, txt, data))
}

pm_vc_refit_call <- function(info, txt, data) {
  quiet <- pm_quiet
  fit <- info$fit
  f <- info$formula
  fixed <- pm_nobars(f)
  data <- pm_vc_columns(data, fit, txt)
  cl <- pm_fit_call(fit)
  env <- pm_fit_env(fit)
  if (!length(txt) && inherits(fit, "merMod")) {
    keep <- names(cl) %in% c("", "data", "weights", "subset", "offset", "na.action", "family", "contrasts")
    cl <- cl[keep]
    cl$formula <- fixed
    cl <- pm_call_data(cl, data, env)
    if (inherits(fit, "glmerMod")) {
      cl[[1]] <- quote(stats::glm)
      return(pm_check_refit(fit, quiet(eval(cl, env))))
    }
    cl[[1]] <- quote(stats::lm)
    return(structure(list(fit = pm_check_refit(fit, quiet(eval(cl, env)))), class = "pm_lm_reml",
                     REML = isTRUE(lme4::getME(fit, "is_REML"))))
  }
  f_new <- stats::as.formula(paste(pm_vc_dp(f[[2]]), "~", paste(c(pm_vc_dp(fixed[[3]]), txt), collapse = " + ")),
                             env = environment(f))
  if (methods::is(fit, "semerMod")) return(quiet(stats::update(fit, formula = f_new)))
  cl$formula <- f_new
  pm_check_refit(fit, quiet(eval(pm_call_data(cl, data, env), env)))
}

## The log-likelihood of a fit (glmmTMB: from its objective, which is there
## also when glmmTMB flags the Hessian and logLik() gives NA).
pm_vc_loglik <- function(m) {
  if (inherits(m, "glmmTMB")) return(-m$fit$objective)
  as.numeric(stats::logLik(m))
}

## The likelihood ratio of a full and a reduced fit; below 1e-6 it is 0: rounding made the p-value of a variance at 0
## 0.5 or 1 (the mixtures of pm_vc_pvalues() have mass at 0).
pm_lrt <- function(ll1, ll0) {
  x <- 2 * (ll1 - ll0)
  x[!is.na(x) & x < 1e-6] <- 0
  x
}

## The tests of the rows of varcomp(): hypotheses, refits (one per distinct
## reduced model) and likelihood ratio statistics. A data frame with one row
## per varcomp() row: row, hypothesis, kind, npar, logLik (full),
## logLik.null (reduced model), LRT.
pm_vc_test <- function(model, rows = NULL, method = c("auto", "mixture", "bootstrap"), nsim = 10000L,
                       seed = 2026L, nboot = 999L, ncore = 1L) {
  method <- match.arg(method)
  boot <- identical(method, "bootstrap")
  if (is.null(pm_vc_engine(model))) {
    stop("Tests of variance components are available for lmer, glmer, glmmTMB and semireg fits.", call. = FALSE)
  }
  # the glmmTMB fit inside a semireg_tmb() result: its call holds placeholders for the smooths (doFit = FALSE),
  # so a refit from it is another model
  if (inherits(model, "glmmTMB") && isFALSE(stats::getCall(model)$doFit))
    stop("This is the glmmTMB fit inside a semireg_tmb() result: test its variances on the result itself, ",
         "varcomp(fit, test = TRUE) or anova(fit).", call. = FALSE)
  hyp <- pm_vc_hypotheses(model)
  info <- attr(hyp, "info")
  if (!is.null(rows)) hyp <- hyp[vapply(hyp, function(h) h$row %in% rows, logical(1))]
  txt0 <- vapply(info$formula_terms, `[[`, "", "text")
  ph <- paste0("(1 | ", info$blocks, ")")       # smooth placeholders of a semireg fit
  ll_full <- pm_vc_loglik(info$fit)
  cache <- list()
  failed <- character(0)                         # why a reduced model could not be fitted, by row
  key0 <- function(h) {
    if (identical(h$kind, "none")) return(NA_character_)
    txt <- if (is.null(h$change)) txt0 else h$change(txt0)
    paste(c("model:", h$block, sort(txt[!txt %in% ph])), collapse = " ; ")
  }
  rows_out <- lapply(hyp, function(h) {
    ll0 <- NA_real_
    if (!identical(h$kind, "none")) {
      txt <- if (is.null(h$change)) txt0 else h$change(txt0)
      txt <- txt[!txt %in% ph]
      key <- paste(c("model:", h$block, sort(txt)), collapse = " ; ")     # (never "": an empty name can't be looked up)
      if (is.null(cache[[key]])) {
        red <- tryCatch(pm_vc_refit(model, info, txt, drop_block = h$block, whole = boot), error = function(e) e)
        why <- if (inherits(red, "error")) conditionMessage(red)
        if (!is.null(why)) red <- NULL
        cache[[key]] <<- list(why = why, ll = if (is.null(red)) NA_real_ else
          pm_vc_loglik(if (is.list(red) && !is.null(red$semer)) red$semer else red), fit = if (boot) red)
      }
      ll0 <- cache[[key]]$ll
      if (!is.null(cache[[key]]$why)) failed[h$row] <<- cache[[key]]$why
    }
    data.frame(row = h$row, hypothesis = h$label, kind = h$kind, npar = h$npar, term = h$term, logLik = ll_full,
               logLik.null = ll0, LRT = pm_lrt(ll_full, ll0), key = key0(h),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows_out)
  rownames(out) <- NULL
  if (length(failed)) {
    warning("No test for ", paste(names(failed), collapse = ", "), ": the model without it could not be fitted (",
            failed[[1]], ").", call. = FALSE)
  }
  if (!boot) return(pm_vc_pvalues(out[setdiff(names(out), "key")], info, method = method, nsim = nsim, seed = seed))
  out <- pm_vc_pvalues(out, info, method = "mixture")
  pm_vc_boot(model, info, out, cache, nboot = nboot, ncore = ncore, seed = seed)
}

## ---- step 2: p-values ----
##
## Each row's reference distribution (Self and Liang 1987; Stram and Lee
## 1994; Crainiceanu and Ruppert 2004):
##   drop       one variance: when it is the only random effect of a gaussian
##              lme4 REML fit, the exact null distribution of the restricted
##              LRT (simulated); otherwise 0.5 chi2(0) + 0.5 chi2(1). With
##              other random effects the exact distribution is not exact:
##              taken in the model with only the tested term (Greven et al.
##              2008) or with the other variances at their null estimates, it
##              rejected 7% in a crossed design and 0.5-4% for deviation curves
##              of s(x, f1*f2), where the mixture gave 5% and 0-2%; alone it
##              rejected 4.3%, the mixture 2-3% (dev/sim-vc-test.R)
##   drop_set   several variances (blocks of one smooth) at once: binomial(k, 1/2)
##              weights of chi2(0..k) (anova.semireg(joint = ))
##   reduce     a slope of a k-component term: 0.5 chi2(k-1) + 0.5 chi2(k)
##   drop_term  a whole multi-parameter term: chi2(npar), conservative (SAS
##              also reports a plain chi-square here)
##   zero_cov,  covariances / a correlation 0 (not on the boundary):
##   zero_cor   chi2(npar)
## Adds columns p.value and test (the distribution used).
pm_vc_pvalues <- function(tab, info, method = "auto", nsim = 10000L, seed = 2026L) {
  fit <- info$fit
  re <- if (inherits(fit, "lmerMod")) pm_re_terms(fit)
  exact_ok <- identical(method, "auto") && inherits(fit, "lmerMod") && isTRUE(lme4::getME(fit, "is_REML")) &&
    length(re) == 1
  pchi <- function(x, df) if (df == 0) as.numeric(x <= 0) else stats::pchisq(x, df, lower.tail = FALSE)
  mix <- function(x, d1, d2) 0.5*pchi(x, d1) + 0.5*pchi(x, d2)
  tab$p.value <- NA_real_
  tab$test <- NA_character_
  tab$note <- ""
  # where the reference distribution may be inaccurate (too liberal or too
  # conservative): few levels of the tested term; binary data in small
  # clusters (Laplace approximation)
  re_all <- tryCatch(pm_re_terms(fit), error = function(e) NULL)
  nobs <- tryCatch(stats::nobs(fit), error = function(e) NA_real_)
  fam <- tryCatch(stats::family(fit), error = function(e) NULL)
  binary <- !is.null(fam) && fam$family == "binomial" &&
    tryCatch(all(stats::model.response(stats::model.frame(fit)) %in% c(0, 1)), error = function(e) FALSE)
  for (i in seq_len(nrow(tab))) {
    x <- tab$LRT[i]
    k <- tab$kind[i]
    np <- tab$npar[i]
    if (is.na(x) || k == "none") next
    j <- tab$term[i]
    # (a smooth block or a propto() term: its "levels" are not those of a grouping factor)
    smooth <- !is.na(j) && (isTRUE(info$terms[[j]]$smooth) || isTRUE(unname(info$terms[[j]]$code) == "propto"))
    nl <- if (!is.na(j) && !is.null(re_all)) re_all[[j]]$nl else NA
    notes <- c(if (!smooth && !is.na(nl) && nl < 6) sprintf("%d levels: asymptotic reference", nl),
               if (binary && !smooth && !is.na(nl) && nobs/nl < 5) "binary data, small clusters (Laplace)")
    if (k == "drop" && exact_ok && !is.na(tab$term[i])) {
      Zt <- lme4::getME(fit, "Z")[, re[[tab$term[i]]]$cols, drop = FALSE]
      null <- pm_rlrt_null(lme4::getME(fit, "X"), Zt, w = stats::weights(fit), nsim = nsim, seed = seed)
      tab$p.value[i] <- (sum(null >= x - 1e-8) + 1)/(length(null) + 1)     # never 0
      tab$test[i] <- paste0("exact restricted LRT (", nsim, " simulations)")
      notes <- character(0)                         # exact whatever the number of levels
    } else if (k == "drop") {
      tab$p.value[i] <- mix(x, 0, 1)
      tab$test[i] <- "0.5 chi2(0) + 0.5 chi2(1)"
    } else if (k == "drop_set") {
      # np variances of one smooth on the boundary together: binomial(np, 1/2)
      # weights of chi2(0..np), exact for orthogonal blocks, conservative here
      # (dev/sim-semireg-joint.R)
      tab$p.value[i] <- sum(stats::dbinom(0:np, np, 0.5) * vapply(0:np, function(d) pchi(x, d), 0))
      tab$test[i] <- sprintf("binomial mixture of chi2(0..%d)", np)
    } else if (k == "reduce") {
      tab$p.value[i] <- mix(x, np - 1, np)
      tab$test[i] <- sprintf("0.5 chi2(%d) + 0.5 chi2(%d)", np - 1, np)
    } else if (k == "drop_term") {
      if (is.na(np)) next
      tab$p.value[i] <- pchi(x, np)
      tab$test[i] <- sprintf("chi2(%d), conservative", np)
    } else if (k %in% c("zero_cov", "zero_cor")) {
      tab$p.value[i] <- pchi(x, np)
      tab$test[i] <- sprintf("chi2(%d)", np)
    }
    tab$note[i] <- paste(notes, collapse = "; ")
  }
  tab
}

## The exact null distribution of the restricted likelihood ratio statistic
## for one variance component in a linear mixed model y = X b + Z u + e,
## u ~ N(0, lambda sigma^2 I) (Crainiceanu and Ruppert 2004, Theorem 1):
##   RLRT = sup_lambda (n - p) log(1 + N(lambda)/D(lambda)) - sum_s log(1 + lambda mu_s)
##   N = sum_s lambda mu_s/(1 + lambda mu_s) w_s^2,
##   D = sum_s w_s^2/(1 + lambda mu_s) + sum_{s > K} w_s^2,
## mu_s the eigenvalues of Z' P0 Z (P0 = I - X (X'X)^- X'), w_s iid N(0, 1).
## The supremum over a grid of lambda (log scale, by the range of mu), as
## RLRsim. Prior weights w: X and Z scaled by sqrt(w). nsim draws.
pm_rlrt_null <- function(X, Z, w = NULL, nsim = 10000L, seed = 2026L, ngrid = 200L) {
  X <- as.matrix(X)
  Z <- as.matrix(Z)
  if (!is.null(w) && length(w) == nrow(X)) {
    X <- X*sqrt(w)
    Z <- Z*sqrt(w)
  }
  qx <- qr(X)
  n <- nrow(X)
  p <- qx$rank
  R <- qr.resid(qx, Z)
  mu <- eigen(crossprod(R), symmetric = TRUE, only.values = TRUE)$values
  mu <- mu[mu > 1e-10*max(mu)]
  K <- length(mu)
  if (!K) return(rep(0, nsim))
  lam <- c(0, exp(seq(log(1e-5/max(mu)), log(1e5/min(mu)), length.out = ngrid)))
  # keep the caller's random numbers as they were
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  W <- matrix(stats::rchisq(nsim*K, 1), nsim, K)
  rest <- if (n - p - K > 0) stats::rchisq(nsim, n - p - K) else rep(0, nsim)
  best <- rep(0, nsim)
  for (l in lam[-1]) {
    a <- l*mu/(1 + l*mu)
    Nn <- drop(W %*% a)
    Dn <- drop(W %*% (1/(1 + l*mu))) + rest
    val <- (n - p)*log1p(Nn/Dn) - sum(log1p(l*mu))
    best <- pmax(best, val)
  }
  best
}

## ---- step 4: parametric bootstrap ----
##
## For each tested row: responses simulated from the reduced (null) fit, with
## new random effects; the reduced and the full model refitted to each
## (lme4::refit() for lme4 fits, which keeps a semireg fit's smooth bases;
## the fit's glmmTMB structure with the response replaced; lm.wfit /
## glm.fit when no random term is left); p = (#{LRT* >= LRT} + 1)/(b + 1).
## Sequential stopping (Besag and Clifford 1991): a row stops once 'h' = 20
## simulated statistics reach the observed one (its p-value is then clearly
## above 0.02), so only rows near or below the usual levels use all 'nboot'
## draws. One seed per draw: the same p-values with or without parallel
## cores. Each reduced model is simulated once for the rows that share it.

## Simulation from a fit and the log-likelihood of a fit of the same model
## to a new response: list(sim = function() y, ll = function(y) logLik).
pm_vc_boot_parts <- function(m) {
  # a semireg fit (or its refit): the fitted engine object, and for glmmTMB the structure it was built from
  if (is.list(m) && !is.null(m$semer)) return(pm_vc_boot_parts_fit(m$semer, m$tmbf))
  pm_vc_boot_parts_fit(m, NULL)
}

## The same by class of the fit; 'tmbf' is glmmTMB's structure (doFit = FALSE) when known.
pm_vc_boot_parts_fit <- function(m, tmbf) UseMethod("pm_vc_boot_parts_fit")
#' @exportS3Method NULL
pm_vc_boot_parts_fit.default <- function(m, tmbf) {
  stop("The parametric bootstrap is not available for this model.", call. = FALSE)
}
#' @exportS3Method NULL
pm_vc_boot_parts_fit.merMod <- function(m, tmbf) {
  quiet <- pm_quiet
  X <- lme4::getME(m, "X")
  Z <- lme4::getME(m, "Z")
  Lam <- lme4::getME(m, "Lambda")
  off <- lme4::getME(m, "offset")
  w <- stats::weights(m)
  fam <- stats::family(m)
  s <- stats::sigma(m)
  eta0 <- drop(X %*% lme4::fixef(m)) + off
  if (!fam$family %in% c("gaussian", "binomial", "poisson")) {
    stop("The parametric bootstrap is for gaussian, binomial and Poisson lme4 fits.", call. = FALSE)
  }
  sim <- function() {
    eta <- eta0 + drop(as.matrix(Z %*% (Lam %*% stats::rnorm(ncol(Z)))))
    switch(fam$family,
           gaussian = eta + s*stats::rnorm(length(eta))/sqrt(w),
           binomial = stats::rbinom(length(eta), size = w, prob = fam$linkinv(eta))/w,
           poisson = stats::rpois(length(eta), fam$linkinv(eta)))
  }
  # binomial with trials > 1: refit() needs cbind(successes, failures) (a
  # proportion would lose the weights)
  resp <- if (fam$family == "binomial" && any(w != 1)) function(y) cbind(round(y*w), round(w - y*w)) else
    function(y) y
  return(list(sim = sim, ll = function(y) as.numeric(stats::logLik(quiet(pm_mer_refit(m, resp(y)))))))
}
#' @exportS3Method NULL
pm_vc_boot_parts_fit.glmmTMB <- function(m, tmbf) {
  quiet <- pm_quiet
  if (is.null(tmbf)) {
    cl <- pm_tmb_call(pm_refit_call(m, pm_refit_data(m)))
    cl$doFit <- FALSE
    tmbf <- eval(cl, pm_fit_env(m))
  }
  par <- m$obj$env$last.par.best
  # an own TMB object (the fit's would be changed in place): for each new
  # response it is re-recorded with the data (retape()) and optimised from
  # glmmTMB's default start, as fitTMB() does (equal to fitTMB(); 5 times
  # faster; from the fitted values the optimiser could stop at a worse
  # optimum)
  obj <- quiet(glmmTMB::fitTMB(tmbf, doOptim = FALSE))
  p0 <- obj$par
  return(list(sim = function() m$obj$simulate(par = par)$yobs,
              ll = function(y) {
                obj$env$data$yobs <- y
                quiet(obj$retape())
                -quiet(stats::nlminb(p0, obj$fn, obj$gr, control = list(eval.max = 1000, iter.max = 1000)))$objective
              }))
}
#' @exportS3Method NULL
pm_vc_boot_parts_fit.pm_lm_reml <- function(m, tmbf) {
  f0 <- m$fit
  X <- stats::model.matrix(f0)
  w <- if (is.null(stats::weights(f0))) rep(1, nrow(X)) else stats::weights(f0)
  mu <- stats::fitted(f0)
  off <- if (is.null(f0$offset)) rep(0, nrow(X)) else f0$offset
  s <- stats::sigma(f0)
  reml <- isTRUE(attr(m, "REML"))
  return(list(sim = function() mu + s*stats::rnorm(length(mu))/sqrt(w),
              ll = function(y) {
                f <- stats::lm.wfit(X, y, w, offset = off)
                class(f) <- "lm"
                as.numeric(stats::logLik(f, REML = reml))
              }))
}
#' @exportS3Method NULL
pm_vc_boot_parts_fit.glm <- function(m, tmbf) {
  quiet <- pm_quiet
  X <- stats::model.matrix(m)
  w <- stats::weights(m, type = "prior")
  off <- if (is.null(m$offset)) rep(0, nrow(X)) else m$offset
  fam <- stats::family(m)
  mu <- stats::fitted(m)
  if (!fam$family %in% c("binomial", "poisson")) stop("The parametric bootstrap is for binomial and Poisson glm.",
                                                     call. = FALSE)
  return(list(sim = function() if (fam$family == "binomial") stats::rbinom(length(mu), w, mu)/w else
    stats::rpois(length(mu), mu),
    ll = function(y) {
      f <- quiet(stats::glm.fit(X, y, weights = w, offset = off, family = fam))
      f$rank - f$aic/2
    }))
}

## Parametric bootstrap p-values of the variance-component tests. Draw i
## uses its own seed seeds[i] (from 'seed'), so the draws, and the p-values,
## are the same for any 'ncore' and platform. The draws run in batches on
## 'ncore' cores through pm_perm_mapper() (R/perm-engine.R: forked processes on
## Unix, a socket cluster on Windows started once; before 2.0.0 Windows ran on one core),
## and stop early once h draws reach the observed statistic.
pm_vc_boot <- function(model, info, tab, cache, nboot = 999L, ncore = 1L, seed = 2026L, h = 20L) {
  full <- pm_vc_boot_parts(if (info$engine == "semireg") model else info$fit)
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  seeds <- sample.int(.Machine$integer.max, nboot)
  # one set of workers for every batch and key (pm_perm_mapper(), R/perm-engine.R);
  # a failed refit (NULL) is NA, left out of the p-value
  # workers load only the fit's engine (glmmTMB is in Suggests; outside review 2026-12-21)
  # (info$fit is the semer of a semireg fit)
  mapper <- pm_perm_mapper(ncore, packages = if (inherits(info$fit, "glmmTMB")) "glmmTMB" else "lme4", n = nboot)
  on.exit(mapper$stop(), add = TRUE)
  run <- function(fun, idx) {
    res <- mapper$map(idx, fun)
    vapply(res, function(r) if (is.numeric(r) && length(r) == 1) r else NA_real_, numeric(1))
  }
  for (key in unique(tab$key[!is.na(tab$key) & !is.na(tab$LRT)])) {
    rows <- which(tab$key == key)
    obs <- tab$LRT[rows[1]]
    red <- tryCatch(pm_vc_boot_parts(cache[[key]]$fit), error = function(e) NULL)
    if (is.null(red)) {
      tab$note[rows] <- "not bootstrapped: the reduced model cannot be simulated"
      next
    }
    one <- function(i) {
      set.seed(seeds[i])
      y <- red$sim()
      tryCatch(pm_lrt(full$ll(y), red$ll(y)), error = function(e) NA_real_)
    }
    vals <- numeric(0)
    b <- 0L
    stopped <- FALSE
    # a fixed batch: early stopping is checked at the same draws for any ncore,
    # so the p-value does not depend on it (a batch of 10 x ncore did)
    batch <- 40L
    while (b < nboot) {
      idx <- (b + 1L):min(nboot, b + batch)
      vals <- c(vals, run(one, idx))
      b <- max(idx)
      if (sum(vals >= obs - 1e-8, na.rm = TRUE) >= h) {
        stopped <- b < nboot
        break
      }
    }
    ok <- !is.na(vals)
    nok <- sum(ok)
    nfail <- length(vals) - nok
    # no valid draw: no p-value (never (0 + 1)/(0 + 1) = 1; outside review 2026-12-21, item 7)
    tab$p.value[rows] <- if (nok) (sum(vals[ok] >= obs - 1e-8) + 1)/(nok + 1) else NA_real_
    tab$test[rows] <- sprintf("parametric bootstrap (%d draws%s%s)", nok,
                              if (nfail) sprintf(", %d failed", nfail) else "", if (stopped) ", stopped early" else "")
    tab$note[rows] <- if (nok) "" else sprintf("not tested: all %d bootstrap refits failed", nfail)
  }
  tab[setdiff(names(tab), "key")]
}
