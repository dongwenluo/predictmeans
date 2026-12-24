## Bayesian fits: the brms, rstanarm and MCMCglmm objects.
##
## pm_bayes_wrap() turns a fit into a "pm_bayesfit" (the fixed part of the mean, its data and draws, the link); the
## adapter methods of that class, the draws of any parameter (pm_bayes_par()), the random-effect components
## (pm_bayes_re()) and the convergence of the draws (pm_bayes_diag()). The tables: R/bayes-means.R.

## pm_means_model() turns a brmsfit or stanreg into a "pm_bayesfit": the fixed part of the mean (mu) as an ordinary
## formula, the data, the draws of its coefficients named as the columns of model.matrix() (brms names them
## "b_<name>", the intercept "Intercept"; rstanarm as lm), the link and the contrasts. Every predictmeans function
## that does not use the draws refuses it (pm_bayes_refuse()); stanreg inherits lm and lmerMod, so it must never
## reach their code.
pm_bayes_classes <- c("brmsfit", "stanreg", "MCMCglmm")
pm_bayes_ord_families <- c("cumulative", "sratio", "cratio", "acat")
## brms families whose mu is the mean of the response on the link scale (or, log-normal, the mean of its log), and
## the survival families; any other is refused (zero-inflated, hurdle, shifted, asymmetric Laplace, cox, ...)
pm_bayes_brms_families <- c("gaussian", "student", "skew_normal", "binomial", "bernoulli", "beta_binomial", "poisson",
                            "negbinomial", "geometric", "gamma", "inverse.gaussian", "beta", "lognormal", "weibull",
                            "exponential", "cox", "cumulative", "sratio", "cratio", "acat",
                            "zero_inflated_poisson", "zero_inflated_negbinomial", "zero_inflated_binomial",
                            "zero_inflated_beta", "hurdle_poisson", "hurdle_negbinomial", "hurdle_lognormal",
                            "hurdle_gamma", "categorical")

pm_bayes_wrap <- function(model) {
  cls <- class(model)[1]
  brms <- inherits(model, "brmsfit")
  r <- if (brms) pm_bayes_read_brms(model) else if (inherits(model, "MCMCglmm")) pm_bayes_read_mcmc(model) else
    pm_bayes_read_rstanarm(model)
  fe <- r$fe
  data <- r$data
  draws <- r$draws
  bnames <- r$bnames
  fam <- r$fam
  catf <- r$catf
  environment(fe) <- list2env(list(data = data), parent = environment(fe))
  # predvars (scale(), poly(), ns()) as the fit made them: rstanarm, as lm(), evaluates them on all the rows of its
  # data before dropping incomplete ones (unless 'subset' was given); brms on the rows it used
  base <- if (inherits(model, "stanreg") && is.null(stats::getCall(model)$subset)) model$data else data
  tt <- attr(stats::model.frame(fe, base, na.action = stats::na.omit), "terms")
  mf <- stats::model.frame(tt, data, na.action = stats::na.omit)
  X <- stats::model.matrix(tt, mf)
  no_int <- brms && fam$family %in% c(pm_bayes_ord_families, "cox")
  if (no_int) X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  if (ncol(X) != ncol(draws)) {
    stop("The design of the mean of this ", cls, " fit has ", ncol(X), " columns and the fit ", ncol(draws),
         " coefficients: predictmeans cannot match them. If a factor has levels without data, drop ",
         "them (droplevels()) and refit; else use emmeans for it.", call. = FALSE)
  }
  same <- function(a, b) gsub("[^[:alnum:]]", "", a) == gsub("[^[:alnum:]]", "", b)
  if (!all(same(sub("^\\(Intercept\\)$", "Intercept", colnames(X)), sub("^\\(Intercept\\)$", "Intercept", bnames)))) {
    stop("The coefficients of this ", cls, " fit (", paste(utils::head(bnames, 4), collapse = ", "), ") do not match ",
         "the columns of its design (", paste(utils::head(colnames(X), 4), collapse = ", "), ").", call. = FALSE)
  }
  colnames(draws) <- colnames(X)
  if (brms && !is.null(catf)) {
    catf$draws <- lapply(catf$draws, function(d) { d <- unclass(d)[, , drop = FALSE]; colnames(d) <- colnames(X); d })
  } else catf <- NULL
  linkinv <- if (is.function(fam$linkinv)) fam$linkinv else tryCatch(stats::make.link(fam$link)$linkinv,
                                                                     error = function(e) NULL)
  rhs <- all.vars(stats::delete.response(tt))
  xlev <- lapply(mf[vapply(names(mf), function(v) v %in% rhs && (is.factor(mf[[v]]) || is.character(mf[[v]])), NA)],
                 function(z) if (is.factor(z)) levels(z) else sort(unique(z)))
  # log-normal (brms): mu is the mean of log y, exp gives the median; survival: Weibull and exponential (log link
  # of the mean time), and log-normal with censoring
  lognormal <- brms && identical(fam$family, "lognormal")
  if (lognormal) linkinv <- exp
  surv <- if (brms && (fam$family %in% c("weibull", "exponential") || (lognormal && r$cens))) fam$family
  ord <- if (brms && fam$family %in% pm_bayes_ord_families) pm_bayes_read_ord(r) else r$ord
  structure(list(fit = model, formula = fe, terms = tt, data = data, draws = unclass(draws)[, , drop = FALSE],
                 vars = r$vars, family = fam, link = fam$link, no_int = no_int,
                 zih = if (brms) pm_bayes_read_zi(model, r), ord = ord,
                 cox = brms && fam$family == "cox",
                 centre = if (brms && fam$family == "cox") colMeans(X),
                 cat = catf,
                 linkinv = if (!is.null(ord) || !is.null(catf)) NULL else if (!identical(fam$link, "identity") || lognormal) linkinv,
                 surv = surv,
                 lognormal = lognormal, dpars = if (brms) r$dpars else character(0),
                 contrasts = attr(X, "contrasts"), xlev = xlev, class0 = cls,
                 random = if (brms) length(brms::ngrps(model)) > 0 else
                   if (inherits(model, "MCMCglmm")) length(setdiff(colnames(model$VCV), "units")) > 0 else
                     inherits(model, "lmerMod"),
                 call = call("pm_bayesfit", formula = fe, data = data)),
            class = "pm_bayesfit")
}

## The parts of a fit that pm_bayes_wrap() needs, one reader per package: 'fe' the fixed part of the mean as an
## ordinary formula, 'data', 'draws' of its coefficients with their names in the fit ('vars') and as the design names
## them ('bnames'), the family; for brms also the modelled distributional parameters 'dpars', censoring, the
## thresholds of ordinal models ('thr'), the parts of categorical and mixture models ('catf') and the brmsterms.
pm_bayes_read_brms <- function(model) {
  pm_need("brms", "brmsfit models")
  fam <- stats::family(model)
  mixf <- NULL
  if (inherits(fam, "mixfamily")) {
    mixf <- pm_bayes_read_mixture(model, fam)
    fam <- fam$mix[[1]]
  }
  if (is.null(mixf) && !fam$family %in% pm_bayes_brms_families) {
    stop("predictmeans handles the brms families ", paste(pm_bayes_brms_families, collapse = ", "), "; '",
         fam$family, "' is not one of them: use emmeans for it.", call. = FALSE)
  }
  bt <- brms::brmsterms(model$formula)
  catf <- NULL
  if (!is.null(mixf)) {
    catf <- list(dpars = mixf$dpars, mixture = mixf)
    bt$dpars$mu <- bt$dpars[[mixf$dpars[1]]]
  }
  if (identical(fam$family, "categorical")) {
    # categorical (F1, dev/review-bayes-2.md): one linear predictor mu<class> per class except the reference, all
    # with the same formula; the draws of each, named as the design columns below; the means are class
    # probabilities (softmax), so 'mu' is the first predictor's formula
    pn <- fam$dpars
    fes <- lapply(bt$dpars[pn], function(p) if (inherits(p, "btl")) stats::formula(p$fe))
    if (any(vapply(fes, is.null, NA)) || length(unique(vapply(fes, function(f) paste(deparse(f), collapse = ""), ""))) > 1 ||
        length(setdiff(names(bt$dpars), pn))) {
      stop("predictmeans handles brms categorical() models whose class predictors all have the same formula and ",
           "no other modelled parameters.", call. = FALSE)
    }
    catf <- list(dpars = pn, levels = fam$cats, reference = fam$refcat, response = all.vars(bt$respform)[1])
    bt$dpars$mu <- bt$dpars[[pn[1]]]
  }
  mu <- bt$dpars$mu
  if (!inherits(mu, "btl") || length(bt$responses) > 1 || !is.null(bt$terms)) {
    stop("predictmeans handles brms models with one response and one linear predictor of the mean; this one ",
         "is multivariate or non-linear: use emmeans for it.", call. = FALSE)
  }
  extra <- intersect(names(mu), c("sp", "cs", "sm", "gp", "ac", "offset"))
  if (length(extra)) {
    stop("predictmeans handles brms models whose mean has fixed and random effects only; this one has ",
         paste(c(sp = "special terms (mo(), me(), mi())", cs = "category-specific effects", sm = "smooths",
                 gp = "Gaussian processes", ac = "autocorrelation terms", offset = "an offset")[extra],
               collapse = ", "), ".", call. = FALSE)
  }
  rhs <- stats::formula(mu$fe)
  if ("Intercept" %in% all.vars(rhs)) {
    stop("Write the intercept of the brms formula in the usual way (1 + ...), not as brms' 'Intercept' term.",
         call. = FALSE)
  }
  fe <- stats::as.formula(paste(paste(deparse(bt$respform[[2]]), collapse = ""), "~",
                                paste(deparse(rhs[[length(rhs)]]), collapse = "")), env = environment(rhs))
  data <- model$data                                   # (brms keeps the rows it used)
  dpars <- setdiff(names(bt$dpars), c("mu", catf$dpars))   # modelled distributional parameters (sigma ~ x, ...)
  if ("disc" %in% dpars) stop("predictmeans needs brms ordinal models with disc = 1 (not modelled).", call. = FALSE)
  bnames <- rownames(brms::fixef(model))
  if (length(dpars)) bnames <- bnames[!grepl(paste0("^(", paste(dpars, collapse = "|"), ")_"), bnames)]
  if (!is.null(catf)) {
    # the coefficients of each class predictor (b_muMedium_x), the first class's as 'draws'
    pn <- catf$dpars
    bn <- lapply(pn, function(p) sub(paste0("^", p, "_"), "", bnames[startsWith(bnames, paste0(p, "_"))]))
    catf$draws <- lapply(seq_along(pn), function(i) {
      as.matrix(model, variable = paste0("b_", pn[i], "_", bn[[i]]))
    })
    bnames <- bn[[1]]
  }
  # cumulative: the thresholds Intercept[k] are not in the mean (the latent scale has no intercept); cox(): the
  # intercept goes with the baseline hazard
  thr <- NULL
  if (fam$family %in% pm_bayes_ord_families) {
    if (fam$family == "acat" && fam$link != "logit") {
      stop("predictmeans handles brms acat() models with the logit link.", call. = FALSE)
    }
    ti <- grepl("^Intercept\\[", bnames)
    if (any(grepl(",", bnames[ti], fixed = TRUE))) {
      stop("predictmeans needs brms ordinal models with one set of thresholds (not thres(gr = )).", call. = FALSE)
    }
    thr <- as.matrix(model, variable = paste0("b_", bnames[ti]))
    bnames <- bnames[!ti]
  }
  if (fam$family == "cox") bnames <- setdiff(bnames, "Intercept")
  vars <- paste0("b_", bnames)
  draws <- if (!is.null(catf)) catf$draws[[1]] else as.matrix(model, variable = vars)
  cens <- !is.null(bt$adforms$cens)
  list(fe = fe, data = data, draws = draws, bnames = bnames, vars = vars, fam = fam, dpars = dpars, cens = cens,
       thr = thr, catf = catf, terms = bt)
}

## brms mixture() (F5, dev/review-bayes-2.md): components mu1, mu2, ... each with its family and link, mixing
## proportions theta (fixed per draw, not modelled); the overall mean sum_k theta_k E_k per draw.
pm_bayes_read_mixture <- function(model, fam) {
  comp <- vapply(fam$mix, function(x) x$family, "")
  okf <- c("gaussian", "student", "poisson", "negbinomial", "binomial", "bernoulli", "gamma", "beta", "lognormal",
           "exponential", "weibull")
  if (!all(comp %in% okf)) {
    stop("predictmeans handles brms mixture() components of families ", paste(okf, collapse = ", "), "; this one ",
         "has ", paste(setdiff(comp, okf), collapse = ", "), ".", call. = FALSE)
  }
  bt0 <- brms::brmsterms(model$formula)
  pn <- paste0("mu", seq_along(comp))
  fes <- lapply(bt0$dpars[pn], function(p) if (inherits(p, "btl")) stats::formula(p$fe))
  if (any(vapply(fes, is.null, NA)) || length(unique(vapply(fes, function(f) paste(deparse(f), collapse = ""), ""))) > 1) {
    stop("predictmeans handles brms mixture() models whose components all have the same formula.", call. = FALSE)
  }
  if (any(grepl("^theta", names(bt0$dpars)))) {
    stop("predictmeans handles brms mixture() models with fixed mixing proportions (theta not modelled).",
         call. = FALSE)
  }
  # only lognormal's mean needs its sigma; a modelled sigma<k> of a lognormal component stops
  if (any(comp == "lognormal" & paste0("sigma", seq_along(comp)) %in% names(bt0$dpars))) {
    stop("predictmeans needs one sigma for the lognormal components of a brms mixture() (here it is modelled by ",
         "predictors).", call. = FALSE)
  }
  if (any(comp == "binomial") && !is.null(bt0$adforms$trials)) {
    stop("predictmeans handles binomial components of a brms mixture() as proportions (no trials(); the ",
         "overall mean of counts needs the number of trials of each cell).", call. = FALSE)
  }
  list(dpars = pn, families = comp, links = vapply(fam$mix, function(x) x$link, ""),
       ordered = !identical(fam$order, "none") && !isFALSE(fam$order),
       theta = as.matrix(model, variable = paste0("theta", seq_along(comp))),
       aux = lapply(seq_along(comp), function(k) {
         if (comp[k] == "lognormal") as.numeric(as.matrix(model, variable = paste0("sigma", k)))
       }))
}

## MCMCglmm: the fixed-effect draws are the first nfl columns of Sol; the data are the user's (the fit keeps none);
## families gaussian (identity), poisson (log), a binary logit ("categorical" with two classes, stored as
## "multinomial") and ordinal. Poisson and categorical have an additive residual ("units"): the means are those of a
## typical observation (units at zero), and bias_adjust averages over units and the random effects.
pm_bayes_read_mcmc <- function(model) {
  fam_name <- sub("^multinomial$", "categorical", unique(model$family))
  if (length(fam_name) != 1 || !fam_name %in% c("gaussian", "poisson", "categorical", "ordinal")) {
    stop("predictmeans handles MCMCglmm models with one response of family gaussian, poisson, categorical (two ",
         "classes) or ordinal; this one is ", paste(fam_name, collapse = ", "), ".", call. = FALSE)
  }
  fe <- model$Fixed$formula
  lhs <- fe[[2]]
  if (fam_name == "categorical" && is.call(lhs) && identical(lhs[[1]], as.name("cbind"))) {
    stop("predictmeans does not handle MCMCglmm multinomial models of several count columns (", deparse1(lhs),
         ", e.g. family = \"multinomial2\"); a binary response with family = \"categorical\" is handled.",
         call. = FALSE)
  }
  data <- if (is.data.frame(model$data)) model$data else attr(model, "pm_data")
  if (!is.data.frame(data)) {
    stop("An MCMCglmm fit keeps no data: give them (predictmeans(fit, ..., data = d)), or store them in the fit ",
         "once (fit$data <- d).", call. = FALSE)
  }
  if (fam_name == "categorical" && length(unique(stats::na.omit(data[[all.vars(fe)[1]]]))) != 2) {
    stop("predictmeans handles MCMCglmm categorical models with two classes (one latent trait); this response ",
         "has more.", call. = FALSE)
  }
  draws <- as.matrix(model$Sol)[, seq_len(model$Fixed$nfl), drop = FALSE]
  bnames <- colnames(draws)
  vars <- bnames
  fam <- switch(fam_name, gaussian = stats::gaussian(), poisson = stats::poisson(), categorical = stats::binomial(),
                ordinal = stats::binomial("probit"))
  mord <- if (fam_name == "ordinal") pm_mcmc_ord(model, data, fe)
  list(fe = fe, data = data, draws = draws, bnames = bnames, vars = vars, fam = fam, ord = mord)
}

pm_bayes_read_rstanarm <- function(model) {
  pm_need("rstanarm", "stanreg models")
  if (!is.null(model$stan_function) && !model$stan_function %in% c("stan_glm", "stan_glmer", "stan_lmer", "stan_lm",
                                                                     "stan_glm.nb", "stan_glmer.nb", "stan_aov")) {
    stop("predictmeans does not handle rstanarm '", model$stan_function, "' models: use emmeans for them.",
         call. = FALSE)
  }
  fe <- pm_nobars(stats::formula(model))
  # the rows rstanarm used (not those with a missing value or left out by 'subset')
  used <- rownames(stats::model.frame(model))
  data <- if (all(used %in% rownames(model$data))) model$data[used, , drop = FALSE] else model$data
  bnames <- names(if (inherits(model, "lmerMod")) lme4::fixef(model) else stats::coef(model))
  draws <- as.matrix(model, pars = bnames)
  vars <- bnames
  fam <- stats::family(model)
  list(fe = fe, data = data, draws = draws, bnames = bnames, vars = vars, fam = fam)
}

## Zero-inflated and hurdle brms families: mu is the mean of the count (or continuous) part; zi / hu the probability of
## an extra zero / of a zero, with their draws (NULL when modelled by predictors: no overall mean then).
pm_bayes_read_zi <- function(model, r) {
  fam <- r$fam
  if (!grepl("^(zero_inflated|hurdle)_", fam$family)) return(NULL)
  dpars <- r$dpars
  pz <- if (startsWith(fam$family, "hurdle")) "hu" else "zi"
  aux <- intersect(c("shape", "sigma"), r$terms$family$dpars)
  zih <- list(type = pz, dist = sub("^(zero_inflated|hurdle)_", "", fam$family),
              p = if (!pz %in% dpars) as.numeric(as.matrix(model, variable = pz)),
              aux = if (length(aux) && !aux[1] %in% dpars) as.numeric(as.matrix(model, variable = aux[1])))
  if (pz %in% dpars) {
    # zi / hu modelled by predictors: its own fixed formula, coefficient draws and link (random effects of that
    # part at zero)
    zfe <- stats::formula(r$terms$dpars[[pz]]$fe)
    zn <- grep(paste0("^b_", pz, "_"), posterior::variables(model), value = TRUE)
    zl <- fam[[paste0("link_", pz)]]
    zih$part <- list(formula = zfe, draws = as.matrix(model, variable = zn),
                     names = sub("^Intercept$", "(Intercept)", sub(paste0("^b_", pz, "_"), "", zn)),
                     linkinv = stats::make.link(if (is.null(zl)) "logit" else zl)$linkinv)
  }
  zih
}

## Ordinal brms families: the thresholds of each draw and the classes.
pm_bayes_read_ord <- function(r) {
  # the classes: the levels of a factor response (unused ones kept, as brms counts them), 1, ..., K of an integer
  # one (brms: K = the largest value)
  yr <- stats::model.response(stats::model.frame(stats::update(r$fe, . ~ 1), r$data))
  lev <- if (is.factor(yr)) levels(yr) else as.character(seq_len(ncol(r$thr) + 1))
  if (ncol(r$thr) != length(lev) - 1) {
    stop("predictmeans needs brms ordinal models with one threshold per cut point between the ", length(lev),
         " classes (threshold = \"flexible\"); this fit has ", ncol(r$thr), " thresholds.", call. = FALSE)
  }
  list(thr = unclass(r$thr)[, , drop = FALSE], link = r$fam$link, family = r$fam$family, levels = lev)
}

## Draws of named parameters of the fit (brms: variable names; rstanarm: pars), NULL when there are none
pm_bayes_par <- function(model, names = NULL, regex = NULL) {
  fit <- model$fit
  if (inherits(fit, "MCMCglmm")) {                    # (MCMCglmm: Sol and VCV)
    A <- cbind(as.matrix(fit$Sol), as.matrix(fit$VCV))
    cols <- if (is.null(regex)) intersect(names, colnames(A)) else grep(regex, colnames(A), value = TRUE)
    return(if (length(cols)) A[, cols, drop = FALSE])
  }
  tryCatch(if (inherits(fit, "brmsfit")) {
    if (is.null(regex)) as.matrix(fit, variable = names) else as.matrix(fit, variable = regex, regex = TRUE)
  } else {
    if (is.null(regex)) as.matrix(fit, pars = names) else as.matrix(fit, regex_pars = regex)
  }, error = function(e) NULL)
}

## The random-effect variance components of a brms or rstanarm fit, in one table: the varcomp() name (as the
## frequentist one: "<group>.<a>" for a variance, "<group>.<a>.<b>" for a covariance), the group, the two terms, and
## the draws (columns of 'draws'). rstanarm's groups are matched by name ("g2:g1" for nested ones), never split at
## the first colon.
pm_bayes_re <- function(model, part = NULL) {
  fit <- model$fit
  rows <- list()
  cross <- FALSE
  if (inherits(fit, "MCMCglmm")) {
    # random intercepts named by their grouping factor (random = ~ g); us(1 + x):g gives the full matrix as
    # "a:b.g" (both triangles), idh(1 + x):g the variances as "a.g" (F2, dev/review-bayes-2.md)
    V <- as.matrix(fit$VCV)
    g <- setdiff(colnames(V), "units")
    rf <- fit$Random$formula
    gv <- all.vars(rf)
    # the variance structures used: us() and idh() are read; corg(), corgh(), ante...(), cor() and others have names
    # like us()'s but other meanings (fixed correlations, antedependence parameters), so they stop here
    fn <- setdiff(all.names(rf), c(gv, "~", "+", ":", "(", "1", "-"))
    bad <- setdiff(fn, c("us", "idh"))
    if (length(bad)) {
      stop("predictmeans reads MCMCglmm random intercepts (random = ~ g) and us() / idh() structures; this fit uses ",
           paste0(bad, "()", collapse = ", "), ".", call. = FALSE)
    }
    rows <- list()
    for (k in g) {
      if (k %in% gv) {
        rows[[length(rows) + 1]] <- list(name = paste(k, "(Intercept)", sep = "."), group = k, a = "(Intercept)",
                                         b = "(Intercept)", draws = V[, k])
        next
      }
      m <- regmatches(k, regexec("^(.+)\\.([^.]+)$", k))[[1]]
      if (length(m) != 3 || !m[3] %in% gv) {
        stop("predictmeans reads MCMCglmm random intercepts (random = ~ g) and us() / idh() structures; this fit has ",
             "a term it cannot read (", k, ").", call. = FALSE)
      }
      ab <- strsplit(m[2], ":", fixed = TRUE)[[1]]
      if (length(ab) == 1) ab <- c(ab, ab)
      if (length(ab) != 2) stop("predictmeans cannot read the MCMCglmm random term '", k, "'.", call. = FALSE)
      if (ab[1] != ab[2] && any(vapply(rows, function(r) r$group == m[3] && r$a == ab[2] && r$b == ab[1], NA))) {
        next                                                    # (us(): the other triangle, already stored)
      }
      rows[[length(rows) + 1]] <- list(name = if (ab[1] == ab[2]) paste(m[3], ab[1], sep = ".") else
        paste(m[3], ab[1], ab[2], sep = "."), group = m[3], a = ab[1], b = ab[2], draws = V[, k])
    }
  } else if (inherits(fit, "brmsfit")) {
    A <- pm_bayes_par(model, regex = "^(sd|cor)_")
    if (is.null(A)) return(NULL)
    cf <- function(x) ifelse(x == "Intercept", "(Intercept)", x)
    # the part of each term: "mu", or a distributional parameter (sd_g__sigma_x, sd_g__zi_Intercept); part = NULL
    # keeps every term under its brms name (varcomp()), else the part's terms with the part's prefix removed
    dp <- c(model$dpars, model$cat$dpars)          # (categorical: the class predictors are parts, as muc2)
    part_of <- function(x) {
      hit <- dp[startsWith(x, paste0(dp, "_"))]
      if (length(hit)) hit[1] else "mu"
    }
    term <- function(x) cf(if (is.null(part) || part == "mu") x else sub(paste0("^", part, "_"), "", x))
    for (v in grep("^sd_", colnames(A), value = TRUE)) {
      p <- strsplit(sub("^sd_", "", v), "__", fixed = TRUE)[[1]]
      if (!is.null(part) && part_of(p[2]) != part) next
      rows[[length(rows) + 1]] <- list(name = paste(p[1], cf(p[2]), sep = "."), group = p[1], a = term(p[2]),
                                       b = term(p[2]), draws = A[, v]^2)
    }
    for (v in grep("^cor_", colnames(A), value = TRUE)) {
      p <- strsplit(sub("^cor_", "", v), "__", fixed = TRUE)[[1]]
      if (part_of(p[2]) != part_of(p[3])) cross <- TRUE           # (a correlation between two parts)
      if (!is.null(part) && (part_of(p[2]) != part || part_of(p[3]) != part)) next
      rows[[length(rows) + 1]] <- list(name = paste(p[1], cf(p[3]), cf(p[2]), sep = "."), group = p[1],
                                       a = term(p[3]), b = term(p[2]),
                                       draws = A[, v] * A[, paste0("sd_", p[1], "__", p[2])] *
                                         A[, paste0("sd_", p[1], "__", p[3])])
    }
  } else {
    A <- pm_bayes_par(model, regex = "^Sigma")
    if (is.null(A)) return(NULL)
    groups <- names(fit$glmod$reTrms$cnms)
    groups <- groups[order(-nchar(groups))]
    for (v in grep("^Sigma\\[", colnames(A), value = TRUE)) {
      inner <- sub("^Sigma\\[(.*)\\]$", "\\1", v)
      g <- groups[startsWith(inner, paste0(groups, ":"))][1]
      if (is.na(g)) next
      p <- strsplit(substring(inner, nchar(g) + 2), ",", fixed = TRUE)[[1]]
      rows[[length(rows) + 1]] <- list(name = if (p[1] == p[2]) paste(g, p[1], sep = ".") else paste(g, p[1], p[2], sep = "."),
                                       group = g, a = p[1], b = p[2], draws = A[, v])
    }
  }
  if (!length(rows)) return(if (cross) list(cross = TRUE))
  list(cross = cross, tab = data.frame(name = vapply(rows, `[[`, "", "name"), group = vapply(rows, `[[`, "", "group"),
                        a = vapply(rows, `[[`, "", "a"), b = vapply(rows, `[[`, "", "b"), stringsAsFactors = FALSE),
       draws = do.call(cbind, lapply(rows, `[[`, "draws")))
}

#' @exportS3Method stats::terms pm_bayesfit
terms.pm_bayesfit <- function(x, ...) x$terms
#' @exportS3Method stats::formula pm_bayesfit
formula.pm_bayesfit <- function(x, ...) x$formula
#' @exportS3Method stats::family pm_bayesfit
family.pm_bayesfit <- function(object, ...) object$family
#' @exportS3Method stats::model.frame pm_bayesfit
model.frame.pm_bayesfit <- function(formula, ...) stats::model.frame(formula$terms, formula$data, na.action = stats::na.omit)
#' @exportS3Method stats::nobs pm_bayesfit
nobs.pm_bayesfit <- function(object, ...) nrow(stats::model.frame(object))
#' @exportS3Method pm_coef pm_bayesfit
pm_coef.pm_bayesfit <- function(model, ...) colMeans(model$draws)
#' @exportS3Method pm_vcov pm_bayesfit
pm_vcov.pm_bayesfit <- function(model, ...) stats::cov(model$draws)
#' @exportS3Method pm_basis pm_bayesfit
pm_basis.pm_bayesfit <- function(model, newdata, xlev = NULL, ...) {
  tt <- stats::delete.response(model$terms)
  xl <- c(xlev, model$xlev[setdiff(names(model$xlev), names(xlev))])
  mf <- stats::model.frame(tt, newdata, xlev = xl, na.action = stats::na.pass)
  X <- stats::model.matrix(tt, mf, contrasts.arg = model$contrasts)
  if (isTRUE(model$no_int)) X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  # (cox(): relative to the data's average linear predictor, as coxph() means: R/adapter-survival.R)
  if (!is.null(model$centre)) X <- sweep(X, 2, model$centre[colnames(X)])
  X
}
#' @exportS3Method pm_contrasts pm_bayesfit
pm_contrasts.pm_bayesfit <- function(model, ...) model$contrasts
#' @exportS3Method pm_linkinv pm_bayesfit
pm_linkinv.pm_bayesfit <- function(model, ...) model$linkinv
#' @exportS3Method pm_data pm_bayesfit
pm_data.pm_bayesfit <- function(model, ...) model$data
#' @rdname pm_draws
#' @export
pm_draws.pm_bayesfit <- function(model, ...) model$draws
#' @rdname pm_draws
#' @export
pm_draws.brmsfit <- function(model, ...) {
  w <- pm_bayes_wrap(model)
  # (mixture: the draws of the first component's coefficients; predictmeans() reads every component itself)
  if (!is.null(w$cat$mixture)) attr(w$draws, "component") <- "mu1 (the first mixture component)"
  w$draws
}
#' @rdname pm_draws
#' @export
pm_draws.stanreg <- function(model, ...) pm_bayes_wrap(model)$draws
#' @rdname pm_draws
#' @export
pm_draws.MCMCglmm <- function(model, ...) as.matrix(model$Sol)[, seq_len(model$Fixed$nfl), drop = FALSE]

## Convergence of the draws of the coefficients: the largest Rhat and the smallest bulk ESS (posterior package), or
## NULL when they cannot be computed
pm_bayes_diag <- function(model) {
  if (!inherits(model, "pm_bayesfit") || !requireNamespace("posterior", quietly = TRUE)) return(NULL)
  tryCatch({
    a <- pm_bayes_chains(model)$array
    s <- posterior::summarise_draws(posterior::as_draws_array(a), "rhat", "ess_bulk", "ess_tail")
    list(rhat = max(s$rhat, na.rm = TRUE), ess = min(s$ess_bulk, s$ess_tail, na.rm = TRUE), chains = dim(a)[2])
  }, error = function(e) NULL)
}

## The classes and cut points of an MCMCglmm family = "ordinal" fit, as the 'ord' part of a pm_bayesfit (a cumulative
## probit model): P(Y <= k) = pnorm((tau_k - eta) / s), tau_1 = 0 fixed and the others in CP; s = sqrt(1 + units),
## the probit residual plus MCMCglmm's additive 'units' variance (folded in: the probabilities of an observation, the
## maintainer's decision of 2026-12-02; as predict.MCMCglmm). 'scale' holds s per draw.
pm_mcmc_ord <- function(model, data, fe) {
  yr <- stats::model.response(stats::model.frame(stats::update(fe, . ~ 1), data))
  lev <- if (is.factor(yr)) levels(droplevels(yr)) else as.character(sort(unique(yr)))
  cp <- if (is.null(model$CP)) NULL else as.matrix(model$CP)
  if (length(unique(sub("[.][0-9]+$", "", colnames(cp)))) > 1) {
    stop("predictmeans handles MCMCglmm ordinal models with one response.", call. = FALSE)
  }
  thr <- cbind(0, cp)
  if (ncol(thr) != length(lev) - 1) {
    stop("The MCMCglmm ordinal fit has ", ncol(thr), " cut points for ", length(lev), " classes.", call. = FALSE)
  }
  u <- as.numeric(as.matrix(model$VCV)[, "units"])
  # (the latent scale of an ordinal probit model is identified only with 'units' fixed: prior R = list(V = 1, fix = 1))
  if (stats::sd(u) > 1e-8 * max(1, abs(mean(u)))) {
    stop("The 'units' variance of this MCMCglmm ordinal fit is not fixed, so its latent scale is not identified: refit ",
         "with prior = list(R = list(V = 1, fix = 1), ...).", call. = FALSE)
  }
  list(thr = unname(thr), link = "probit", family = "cumulative", levels = lev, scale = sqrt(1 + u),
       units = TRUE)
}
