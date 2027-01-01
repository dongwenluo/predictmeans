## The inference choices of a call, made in one place: which covariance of the
## coefficients is used, which denominator df, and how they are reported.
## predictmeans(), contrastmeans(), pm_joint(), pm_slopes() and
## covariatemeans() all use pm_inference(), so a default or a rule is changed
## here only.
##
## The rules:
##  * df method (pm_df_method()): "auto" is Kenward-Roger for REML lmer, lme
##    and gls fits, Satterthwaite for ML fits (from the ML log-likelihood); "containment" for lme and gls is nlme's df (one df per term for
##    lme, the residual df for gls), as predictmeans 1.x; GLMMs (glmer,
##    glmmTMB) inner-outer df ("residual": the residual df, as 1.x); glm
##    with a known dispersion (Poisson, binomial, negative binomial) z tests
##    ("residual": t with the residual df, as 1.x); other models use the
##    residual df (or a pm_df() method, else normal-based).
##  * Kenward-Roger uses the observed information of the variance parameters
##    (as SAS DDFM=KR): in the simulations of dev/sim-df/ it was never worse
##    than the expected information (pbkrtest, emmeans; "KR-expected") and
##    held 5% where that gave 8.5% with missing values (Kenward and
##    Molenberghs 1998: with missing data only the observed information is
##    valid). "KR-average" uses the average information, as Genstat.
##  * covariance: the Kenward-Roger adjusted covariance when the df are
##    Kenward-Roger and vcov_adjust is TRUE; not with "containment" or
##    "between-within" unless vcov_adjust = TRUE is given (as SAS); not with a
##    permlist (the refits use the unadjusted covariance); the user's 'vcov'
##    (R/vcov.R) replaces the model's covariance.
##  * aov() models with Error(): analysed by strata (R/aovlist.R): stratum
##    mean squares and Satterthwaite df across strata ("multistratum").
##  * df of a row of L: per row with Kenward-Roger and Satterthwaite (and a
##    pm_df() method); with inner-outer df (GLMMs) the smallest df of the
##    coefficients the row uses (R/df-innerouter.R); with one df per term (containment, between-within,
##    nlme's lme rule) the df of the term the rows belong to ('terms'; the
##    smallest if several, e.g. the terms with the covariate for slopes); else
##    the residual df.

## Arguments: df_method as in predictmeans(); vcov_adjust and
## vcov_adjust_default (TRUE when the user left vcov_adjust at its default:
## then it is switched off quietly where it does not apply); vcov, the user's
## covariance; permlist; term_df: also compute the per-term df of lmer models
## (mp$df, for the legacy tables of predictmeans() and covariatemeans()).
##
## Value, a list of class "pm_inference":
##   mp           coefficients, the covariance used, the model's df, estimable flags (pm_model_parm())
##   df_type      "Kenward-Roger", "Satterthwaite", "containment", "between-within", or NULL (the model's own rule)
##   vcov_adj     Kenward-Roger adjusted covariance, or the Satterthwaite ingredients ("pm_satt")
##   vcov_adjust  TRUE when the adjusted covariance is used
##   vcov_label   label of the user's covariance, or NULL
##   per_row      TRUE when the df vary by row (Kenward-Roger, Satterthwaite, pm_df())
##   label        how the df are reported (settings$df_method, attr(pm_joint(), "df_method"))
##   df(L, terms)     df of each row of L (coefficient space)
##   ftest(L, terms)  F test of L beta = 0: c(df1, df2, F, p)
pm_inference <- function(model, df_method = "auto", vcov_adjust = TRUE, vcov_adjust_default = TRUE,
                         vcov = NULL, permlist = NULL, term_df = FALSE) {
  ## Bayesian fits: the posterior draws, no df (R/bayes-core.R)
  draws <- pm_draws(model)
  if (!is.null(draws)) return(pm_inference_posterior(model, draws, df_method, vcov, permlist))
  if (pm_perm_given(permlist)) model <- pm_mm_unadjusted(model)      # (mmrm: the covariance of the refits)
  ## covariance: which one
  if (df_method %in% c("containment", "between-within") && vcov_adjust_default) vcov_adjust <- FALSE
  vcov_adjust <- pm_perm_vcov_adjust(model, permlist, vcov_adjust, vcov_adjust_default)
  vcov <- pm_vcov_with_perm(vcov, permlist)
  if (!is.null(vcov)) vcov_adjust <- FALSE          # the user's covariance replaces the adjusted one

  ## df method and its ingredients (computed once, shared by all df)
  lmer <- inherits(model, "lmerMod")
  nlme <- inherits(model, c("lme", "gls", "dwreml"))  # (df from the parts in vcov_adj, pm_nlme_df())
  aovl <- inherits(model, "pm_aovlist")               # aov() with Error(): by strata (R/aovlist.R)
  if (aovl) {
    if (df_method != "auto") warning("'df_method' is not used for aov models with Error(): they are analysed by ",
                                     "strata.", call. = FALSE)
    if (!is.null(vcov)) warning("'vcov' is not used for aov models with Error().", call. = FALSE)
    vcov <- NULL
    sa <- pm_aov_strata(model)
    dfm <- list(df_type = "Satterthwaite", vcov_adj = sa$parts)
  } else {
    dfm <- pm_df_method(model, df_method)
    # (a gam with random effects and a covariance of the user's: the df that go with it, e.g. clusters - 1, unless
    # Satterthwaite was asked for; R/gam-random-df.R)
    if (!is.null(vcov) && identical(df_method, "auto") && !is.null(dfm$otherwise)) dfm <- dfm$otherwise
  }
  gam_re <- inherits(dfm$vcov_adj, "pm_gam_satt")
  df_type <- dfm$df_type
  vcov_adj <- dfm$vcov_adj
  if (any(df_type %in% c("containment", "between-within")) && vcov_adjust && lmer && lme4::getME(model, "is_REML"))
    vcov_adj <- pm_try_vcov_kr(model, fallback = "unadjusted SEs")

  ## coefficients and covariance
  # (lmer with inner-outer df: the terms' df come with them)
  io_df <- if (lmer && !is.null(dfm$io)) stats::na.omit(attr(dfm$io, "terms"))
  mp <- if (aovl) sa$mp else if (!is.null(io_df)) pm_model_parm(model, df = io_df) else
    if (lmer && !term_df) pm_model_parm(model, df = 0) else
    pm_model_parm(model, df_type = df_type, vcov_adj = vcov_adj)
  adjusted <- FALSE
  if (vcov_adjust) {
    if (is.null(vcov_adj) || inherits(vcov_adj, "pm_satt")) {
      # the default applies to REML fits with Kenward-Roger df only; say so only when asked for
      if (!vcov_adjust_default) warning("'vcov_adjust = TRUE' needs an lmer model fitted by REML; ignored.")
    } else {
      mp$vcov <- as.matrix(vcov_adj)
      adjusted <- TRUE
    }
  }
  V <- pm_vcov_resolve(model, vcov, names(mp$coef))
  if (is.null(V)) V <- pm_vcov_gam_default(model, names(mp$coef))
  if (!is.null(V)) mp$vcov <- V

  ## df
  one_df <- if (identical(df_type, "containment")) {
    pm_containment_df(model)
  } else if (identical(df_type, "between-within")) {
    pm_betwithin_df(model)
  } else if (is.null(df_type) && inherits(model, "lme") && !inherits(model, "pm_pql")) {
    stats::terms(model$fixDF)                          # nlme's df of each term
  }
  io <- dfm$io                                         # inner-outer df of each coefficient
  per_row_kr_satt <- any(df_type %in% c("Kenward-Roger", "Satterthwaite")) && (lmer || nlme || aovl || gam_re)
  resid_df <- if (identical(df_type, "asymptotic")) Inf else if (is.null(one_df) && !per_row_kr_satt && is.null(io)) {
    d <- mp$df
    if (is.numeric(d) && length(d) == 1 && is.finite(d) && d > 0) d else Inf    # normal-based when unknown
  }
  # cluster-robust covariance (vcov = ~ cluster): t tests with G - 1 df, clusters minus one. With the residual df a
  # 5% test rejected 12.9% (6 clusters), 8.8% (10), 6.9% (20); with G - 1 6.9%, 5.8%, 5.5%; normal tests worse
  # (dev/sim-cluster-df/results.md; Cameron and Miller 2015); for Poisson and binomial glm (z otherwise) z rejected
  # 17.2% / 13.5% with 6 clusters and 11.9% / 7.6% with 10, G - 1 9.0% / 5.8% and 7.0% / 5.5%.
  # df_method = "residual" keeps the residual df.
  G_cl <- attr(V, "clusters")
  cluster_df <- !is.null(G_cl) && is.null(one_df) && !per_row_kr_satt && is.null(io) &&
    !identical(df_method, "residual")
  if (cluster_df) resid_df <- G_cl - 1
  # (a pm_df() method gives the model's own df; df_method = "residual" keeps the residual df, unless the class's
  # rule says its own df are those (dfm$own: mmrm))
  df0 <- if (!cluster_df && (!identical(df_method, "residual") || isTRUE(dfm$own)) && is.null(one_df) && !per_row_kr_satt && is.null(io) &&
             !identical(df_type, "asymptotic")) {
    tryCatch(pm_df(model, matrix(0, 1, length(mp$coef))), error = function(e) NULL)
  }
  custom <- !is.null(df0)

  df <- function(L, terms) {
    L <- rbind(L)
    n <- nrow(L)
    if (!is.null(one_df)) {
      d <- pm_term_df(one_df, terms)                    # (R/checks.R)
      if (is.null(d)) stop("'", paste(terms, collapse = "', '"), "' is not a term of the model")
      return(rep(d, n))
    }
    if (!is.null(io)) {
      # contrasts: the smallest df of the coefficients a row uses; means (rows
      # with the intercept): the df of their term (R/df-innerouter.R)
      return(pm_io_row_df(io, names(mp$coef), L, terms))
    }
    if (per_row_kr_satt) {
      if (nlme || aovl || gam_re) return(as.numeric(pm_nlme_df(L, model, df_type, vcov_adj)))
      return(as.numeric(pm_df_term(model, ctrmatrix = L, type = df_type, vcov_adj = vcov_adj)))
    }
    if (custom) return(rep_len(as.numeric(pm_df(model, L)), n))
    rep(resid_df, n)
  }

  ftest <- function(L, terms) {
    r <- qr(t(L))
    q <- r$rank
    if (q == 0) return(c(0, NA, NA, NA))
    L <- L[r$pivot[seq_len(q)], , drop = FALSE]
    beta <- mp$coef
    b <- L %*% beta
    wald <- function(Vb) pm_wald_quad(L, beta, Vb, Lb = b)/q
    dj <- NULL
    if (identical(df_type, "Kenward-Roger") && !is.null(attr(vcov_adj, "P"))) {   # lmer, lme, gls
      kr <- pm_kr_ftest(model, L, PhiA = vcov_adj)
      ddf <- unname(kr["ddf"])
      Fv <- unname(kr["stat"])
    } else if (identical(df_type, "Satterthwaite") && inherits(vcov_adj, "pm_satt")) {
      # lmerTest's rule for several contrasts (contestMD): split L V L' into
      # its eigen-directions, each with a Satterthwaite df nu_m, and combine
      # E = sum(nu_m / (nu_m - 2)), df2 = 2E / (E - q)
      st <- pm_satt_ftest(L, beta, vcov_adj)
      ddf <- st[["ddf"]]
      Fv <- st[["F"]]
    } else {
      # a pm_df() method may give the df of the joint test (e.g. mmrm's df_md() through emmeans); else the smallest
      # (and its own F statistic: mmrm's Kenward-Roger F is scaled)
      # (a class's own stop, "pm_adapter_error", says that there is no such test: passed on)
      dj <- if (custom) tryCatch(pm_df(model, L, joint = TRUE),
                                 error = function(e) if (inherits(e, "pm_adapter_error")) stop(e) else NULL)
      ddf <- if (length(dj) == 1 && !is.na(dj)) as.numeric(dj) else min(df(L, terms))
      Fv <- if (length(dj) == 1 && is.numeric(attr(dj, "stat"))) attr(dj, "stat") else wald(mp$vcov)
    }
    # the given covariance, with the df of the model's own test (and its scale: Hotelling's T^2, R/multi-response.R)
    if (!is.null(V)) Fv <- wald(mp$vcov) * (if (is.numeric(attr(dj, "scale"))) attr(dj, "scale") else 1)
    c(q, ddf, Fv, stats::pf(Fv, q, ddf, lower.tail = FALSE))
  }

  label <- if (aovl) {
    "multistratum"                                  # stratum mean squares, Satterthwaite across strata
  } else if (cluster_df) {
    paste0("clusters - 1 (", G_cl, " clusters)")
  } else if (identical(df_type, "asymptotic")) {
    "asymptotic (z)"                                # glm with a known dispersion
  } else if (!is.null(dfm$label)) {
    dfm$label                                       # the information a class's rule used (dwreml)
  } else if (df_method %in% c("KR-expected", "KR-average") && identical(df_type, "Kenward-Roger")) {
    df_method                                       # Kenward-Roger with the expected or average information
  } else if (!is.null(df_type)) {
    df_type
  } else if (inherits(model, "lme") && !inherits(model, "pm_pql")) {
    "containment (nlme)"
  } else if (custom) {
    if (is.null(attr(df0, "label"))) "model (pm_df)" else attr(df0, "label")     # (e.g. "emmeans", R/foreign.R)
  } else {
    "residual"
  }
  structure(list(mp = mp, df_type = df_type, vcov_adj = vcov_adj, vcov_adjust = adjusted,
                 vcov_label = attr(V, "label"), per_row = per_row_kr_satt || custom || !is.null(io), label = label,
                 df = df, ftest = ftest, df_cases = if (!is.null(io)) attr(io, "count"), df_trials = attr(io, "trials_df"),
                 io = io),
            class = "pm_inference")
}

## Resolve the df method: "auto" is Kenward-Roger for REML fits (lmer, lme,
## gls), Satterthwaite for ML fits and for gam fits with random effects (R/gam-random-df.R);
## lme and gls also take "Satterthwaite", "KR-expected", "between-within" and
## "containment" (nlme's df); other models keep their own df. Kenward-Roger uses the observed
## information, "KR-expected" the expected one, "KR-average" the average one
## (Genstat). Returns list(df_type, vcov_adj).
pm_df_method <- function(model, df_method) {
  kr_info <- switch(df_method, "KR-expected" = "expected", "KR-average" = "average", "observed")
  # class means of multinomial and non-parallel fits (R/categorical.R): z, whatever df_method
  if (inherits(model, "pm_catfit")) return(pm_df_rule(model, df_method, kr_info))
  # (an ordinal() fit of glmmTMB without random effects: z, as clm)
  glmm <- inherits(model, c("glmerMod", "glmmTMB", "clmm", "pm_pql")) &&
    !(inherits(model, "pm_tmb_ord") && !length(model$modelInfo$reTrms$cond$flist))
  if (identical(df_method, "inner-outer") || (glmm && df_method %in% c("auto", "Kenward-Roger", "KR-expected",
                                                                         "KR-average", "Satterthwaite"))) {
    # df by grouping level (R/df-innerouter.R): the default for GLMMs, which have
    # no Kenward-Roger or Satterthwaite df here
    if (glmm && !df_method %in% c("auto", "inner-outer")) {
      warning("'df_method = \"", df_method, "\"' is not available for GLMMs; using \"inner-outer\".", call. = FALSE)
    }
    if (inherits(model, c("merMod", "glmmTMB", "clmm", "lme"))) {
      io <- tryCatch(pm_inner_outer_df(model), error = function(e) e)
      if (!inherits(io, "error")) return(list(df_type = "inner-outer", vcov_adj = NULL, io = io))
      if (df_method == "inner-outer") warning("inner-outer df not available (", conditionMessage(io), "); ignored.",
                                              call. = FALSE)
      else message("inner-outer df not available (", conditionMessage(io), "); using the residual df.")
      if (glmm) return(if (inherits(model, pm_ord_classes)) pm_df_rule(model, "auto", kr_info) else list(df_type = NULL, vcov_adj = NULL))
    } else if (pm_gam_has_re(model)) {
      return(pm_df_rule(model, df_method, kr_info))              # (says so: Satterthwaite, R/gam-random-df.R)
    } else {
      warning("'df_method = \"inner-outer\"' needs random effects (lmer, glmer, glmmTMB, clmm, lme); ignored.", call. = FALSE)
      return(list(df_type = NULL, vcov_adj = NULL))
    }
  }
  if (identical(df_method, "residual") && inherits(model, pm_ord_classes)) {
    # ordinal models have no residual variance: their own rule (z, or inner-outer for clmm above)
    warning("'df_method = \"residual\"' does not apply to ", class(model)[1], " models; using z.", call. = FALSE)
    return(pm_df_rule(model, "auto", kr_info))
  }
  if (identical(df_method, "residual")) {
    # (mmrm: the fit's own df, no df.residual(); dwreml: the residual df on request, with advice)
    if (inherits(model, c("mmrm", "dwreml"))) return(pm_df_rule(model, df_method, kr_info))
    if (inherits(model, c("lmerMod", "lme")) && !glmm) {
      warning("'df_method = \"residual\"' is for models without random effects and GLMMs; use \"containment\". ",
              "Ignored.", call. = FALSE)
      df_method <- "auto"
    } else return(list(df_type = NULL, vcov_adj = NULL))       # GLMMs as predictmeans 1.x; gls, lm, glm
  }
  pm_df_rule(model, df_method, kr_info)
}

## The df rule of each model class, after the rules for every class above
## ("inner-outer", "residual"). A method passes what it does not handle on
## with NextMethod(); the default warns that 'df_method' does not apply.
## Returns list(df_type, vcov_adj).
pm_df_rule <- function(model, df_method, kr_info) UseMethod("pm_df_rule")

#' @exportS3Method NULL
pm_df_rule.default <- function(model, df_method, kr_info) {
  if (identical(df_method, "between-within")) {
    warning("'df_method = \"between-within\"' applies to lmer, lme and gls models; ignored.")
    return(list(df_type = NULL, vcov_adj = NULL))
  }
  if (df_method != "auto") {
    warning("'df_method' applies to lmer models only (\"between-within\" and \"Satterthwaite\" also to lme and ",
            "gls); ignored.")
  }
  list(df_type = NULL, vcov_adj = NULL)
}

#' @exportS3Method NULL
pm_df_rule.glm <- function(model, df_method, kr_info) {
  if (!pm_fixed_dispersion(model)) return(NextMethod())
  # Poisson, binomial, negative binomial: the dispersion is known, so the
  # Wald tests are z (chi-square) tests, as emmeans and SAS GLIMMIX. In
  # dev/sim-df-glm/ t with the residual df rejected 0.3-4.5% of true nulls
  # at 5%, z 3.6-5.7%. "residual" (above) keeps the t tests of 1.x.
  if (df_method != "auto") {
    warning("'df_method = \"", df_method, "\"' does not apply to glm models; ignored.", call. = FALSE)
  }
  list(df_type = "asymptotic", vcov_adj = NULL)
}

#' @exportS3Method NULL
pm_df_rule.glmerMod <- function(model, df_method, kr_info) {
  if (df_method %in% c("containment", "between-within")) return(list(df_type = df_method, vcov_adj = NULL))
  NextMethod()
}

#' @exportS3Method NULL
pm_df_rule.glmmTMB <- function(model, df_method, kr_info) {
  if (inherits(model, "pm_tmb_ord")) return(pm_df_rule.polr(model, df_method, kr_info))
  if (df_method %in% c("containment", "between-within")) {
    warning("'df_method = \"", df_method, "\"' is not available for glmmTMB; using the residual df.", call. = FALSE)
    return(list(df_type = NULL, vcov_adj = NULL))
  }
  NextMethod()
}

#' @exportS3Method NULL
pm_df_rule.lme <- function(model, df_method, kr_info) {
  if (identical(df_method, "between-within")) return(list(df_type = "between-within", vcov_adj = NULL))
  # nlme models (R/satt-nlme.R). "auto": Kenward-Roger for REML fits (in the
  # simulations of dev/sim-df/ nlme's and the residual df reached 16-27% for
  # F tests of unstructured repeated measures); "containment": nlme's df
  # (lme) or the residual df (gls), as predictmeans 1.x
  if (df_method == "containment") return(list(df_type = NULL, vcov_adj = NULL))
  ml <- !identical(model$method, "REML")
  if (ml && df_method %in% c("Kenward-Roger", "KR-expected", "KR-average")) {
    warning("Kenward-Roger df need a REML fit: using Satterthwaite instead")
    df_method <- "Satterthwaite"
  }
  if (df_method == "auto" && ml) {
    # as for ML lmer fits: Satterthwaite from the ML log-likelihood
    message("The model was fitted by ML: using Satterthwaite df.")
    sp <- tryCatch(pm_satt_parts_nlme(model), error = function(e) e)
    if (!inherits(sp, "error")) return(list(df_type = "Satterthwaite", vcov_adj = sp))
    message("Satterthwaite df are not available for this model (", conditionMessage(sp), "); using ",
            if (inherits(model, "lme")) "nlme's df." else "the residual df.")
    return(list(df_type = NULL, vcov_adj = NULL))
  }
  if (df_method == "auto") {
    kr <- tryCatch(pm_vcov_kr_nlme(model, "observed"), error = function(e) e)
    if (!inherits(kr, "error")) return(list(df_type = "Kenward-Roger", vcov_adj = kr))
    # as pm_try_vcov_kr() for lmer: Satterthwaite df and unadjusted SEs, then the model's own df
    sp <- tryCatch(pm_satt_parts_nlme(model), error = function(e) e)
    if (!inherits(sp, "error")) {
      message("Kenward-Roger df are not available for this model (", conditionMessage(kr), "); using ",
              "Satterthwaite df and unadjusted SEs.")
      return(list(df_type = "Satterthwaite", vcov_adj = sp))
    }
    message("Kenward-Roger and Satterthwaite df are not available for this model (", conditionMessage(kr), "); using ",
            if (inherits(model, "lme")) "nlme's df." else "the residual df.")
    return(list(df_type = NULL, vcov_adj = NULL))
  }
  if (df_method == "Satterthwaite") return(list(df_type = "Satterthwaite", vcov_adj = pm_satt_parts_nlme(model)))
  if (df_method %in% c("Kenward-Roger", "KR-expected", "KR-average")) {
    return(list(df_type = "Kenward-Roger", vcov_adj = pm_vcov_kr_nlme(model, kr_info)))
  }
  NextMethod()
}

#' @exportS3Method NULL
pm_df_rule.gls <- pm_df_rule.lme

#' @exportS3Method NULL
pm_df_rule.lmerMod <- function(model, df_method, kr_info) {
  if (identical(df_method, "between-within")) return(list(df_type = "between-within", vcov_adj = NULL))
  reml <- lme4::getME(model, "is_REML")
  df_type <- switch(df_method, auto = if (reml) "Kenward-Roger" else "Satterthwaite", "KR-expected" = , "KR-average" = "Kenward-Roger",
                    df_method)
  if (df_type == "Kenward-Roger" && !reml) {
    warning("Kenward-Roger df need a REML fit: using Satterthwaite instead")
    df_type <- "Satterthwaite"
  }
  if (df_method == "auto" && !reml) message("The model was fitted by ML: using Satterthwaite df.")
  vcov_adj <- switch(df_type,
    "Kenward-Roger" = pm_try_vcov_kr(model, kr_info),
    "Satterthwaite" = pm_satt_parts(model),
    NULL)
  # Kenward-Roger failed: Satterthwaite df and unadjusted SEs, said once, so
  # that no result is labelled Kenward-Roger without the adjustment
  if (identical(df_type, "Kenward-Roger") && is.null(vcov_adj)) {
    df_type <- "Satterthwaite"
    vcov_adj <- pm_satt_parts(model)
  }
  list(df_type = df_type, vcov_adj = vcov_adj)
}



## The Kenward-Roger adjusted covariance of an lmer fit (pm_vcov_kr()), or
## NULL with a message naming the reason and the fallback when it cannot be
## computed. The one place where a failed Kenward-Roger fit is handled.
pm_try_vcov_kr <- function(model, information = "observed", fallback = "Satterthwaite df and unadjusted SEs") {
  tryCatch(pm_vcov_kr(model, information), error = function(e) {
    message("Kenward-Roger adjustment failed (", conditionMessage(e), "); using ", fallback, ".")
    NULL
  })
}

## The model terms that contain variable 'v' (e.g. the covariate of slopes).
pm_terms_with <- function(model, v) {
  tl <- tryCatch(attr(pm_fixed_terms(model), "term.labels"), error = function(e) NULL)     # (terms(), or the adapter's)
  if (is.null(tl)) tl <- tryCatch(attr(stats::terms(stats::formula(model)), "term.labels"), error = function(e) NULL)
  tl[vapply(strsplit(tl, ":"), function(x) v %in% x, logical(1))]
}

## TRUE for a glm whose dispersion is known (fixed at 1), not estimated:
## Poisson, binomial and negative binomial (MASS::glm.nb) families.
pm_fixed_dispersion <- function(model) {
  fam <- tryCatch(stats::family(model)$family, error = function(e) "")
  fam %in% c("poisson", "binomial") || grepl("^Negative Binomial", fam)
}

## The vocabulary of 2.0 (dev/review-options.md, D1, D2), for every front
## end. 'conf_level' gives the significance level the internal code uses;
## rounded so that conf_level = 0.95 gives exactly 0.05 (1 - 0.95 is not).
pm_conf_alpha <- function(conf_level) {
  if (!is.numeric(conf_level) || length(conf_level) != 1 || is.na(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be one number between 0 and 1, e.g. 0.95.", call. = FALSE)
  }
  if (conf_level < 0.5) {
    stop("conf_level = ", conf_level, " is a confidence level below 50%; for a significance level of ", conf_level,
         " use conf_level = ", 1 - conf_level, ".", call. = FALSE)
  }
  round(1 - conf_level, 12)
}

## 'df_method' as a name or as a number (a fixed df, 1.x's 'Df'): returns
## list(method, Df).
pm_df_arg <- function(df_method, choices) {
  if (is.numeric(df_method)) {
    if (length(df_method) != 1 || is.na(df_method) || df_method <= 0) {
      stop("'df_method' as a number is one positive df, e.g. df_method = 10.", call. = FALSE)
    }
    return(list(method = choices[1], Df = df_method))
  }
  list(method = match.arg(df_method, choices), Df = NULL)
}

## The Wald columns of a table of estimates: limits, statistic and p-value from the estimates, SEs and df (df Inf: z
## tests). One layout for every coefficient and slope table (as pm_col_order(), R/tidy.R): estimate, std.error, df,
## conf.low, conf.high, statistic, p.value ('level': 1 - the confidence level).
pm_wald_cols <- function(est, se, df, level) {
  crit <- stats::qt(1 - level/2, df)
  data.frame(estimate = est, std.error = se, df = df, conf.low = est - crit * se, conf.high = est + crit * se,
             statistic = est/se, p.value = 2 * stats::pt(-abs(est/se), df), row.names = NULL)
}
