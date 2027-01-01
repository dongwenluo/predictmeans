## The same-model test (2026-12-30): one model written in two ways gives the same answers from every main function.
## Added because the same causes came back in new functions: each function that reads the response, the trials, the
## weights, the offset or the units by itself can get them wrong by itself. A new main function is added to
## pm_same_functions (or pm_messy_functions, helper-messy.R), a new way to write a model to pm_same_pairs.

## The data of pm_conf_data() with trials, weights and an offset
pm_same_data <- function() {
  d <- pm_conf_data()
  set.seed(4)
  d$n <- rep(c(4, 6, 9), length.out = nrow(d))
  d$k <- stats::rbinom(nrow(d), d$n, stats::plogis(-0.5 + 0.4 * as.numeric(d$A) - 0.4 * d$x +
                                                     stats::rnorm(8, 0, 0.6)[d$Blk]))
  d$o <- stats::rnorm(nrow(d))/3
  d$one <- 1
  d$w <- rep(c(1, 2, 0.5, 1.5), length.out = nrow(d))
  d$yes <- factor(c("no", "yes")[d$bin + 1])
  d$true <- d$bin == 1
  d
}

## The functions of the messy-data test and those that refit or test, all with their numbers
pm_same_functions <- c(
  pm_messy_functions[setdiff(names(pm_messy_functions), c("pm_data", "autoplot", "curve_plot", "residplot"))],
  pm_coding_functions[c("type3", "perm3_fixed", "perm3_raw", "perm3_robust", "perm_pairs")],
  list(
    varcomp_test = function(m, term) as.data.frame(varcomp(m, test = TRUE)),
    semipred = function(m, term) {
      if (inherits(m, "semireg")) as.data.frame(tidy(semipred(m, "A", "x", plot = FALSE)))
    },
    residuals = function(m, term) {
      f <- tryCatch(stats::family(m)$family, error = function(e) "")
      if (f %in% c("binomial", "poisson")) unname(pm_qresid(m, f, as.vector(stats::fitted(m))))
    }))

## What does not change with the units of y and x: df, test statistics, p-values, shares, and the estimates as
## multiples of their SEs.
pm_unit_functions <- local({
  free <- function(z) {
    z <- as.data.frame(z)
    z <- z[intersect(c("df", "df1", "df2", "statistic", "F.ratio", "p.value", "p.adj", "LRT"), names(z))]
    if ("statistic" %in% names(z)) z$statistic <- near0(z$statistic)
    z
  }
  near0 <- function(t) t + 5 * sign(t)                    # (a t of 0.148 or 0.153 is the same: 0.05 SE)
  # (sums of squares have the units of y; p-values of few draws move with one refit that fails or ties)
  tests <- function(z) z[grep("^(F|Chi|t|z|LR|Pr)", names(z))]
  # (the slopes' rows of the coefficients: the others are values at x = 0)
  resampled <- function(r) {
    b <- r$COEFFICENTS
    if (!is.null(b)) b <- tests(as.data.frame(b)[grepl("x", rownames(b)), , drop = FALSE])
    if (length(b)) b[[1]] <- near0(b[[1]])
    list(tests(r$ANOVA), b)
  }
  f <- pm_same_functions
  list(
    pairs = function(m, term) free(predictmeans(m, term, adj = "tukey")$pairs),
    rows = function(m, term) free(predictmeans(m, "A", weights = "rows", adj = "none")$pairs),
    contrastmeans = function(m, term) free(f$contrastmeans(m, term)),
    pm_joint = function(m, term) free(f$pm_joint(m, term)),
    pm_slopes = function(m, term) lapply(f$pm_slopes(m, term), free),
    curve = function(m, term) free(tidy(covariatemeans(m, term, "x"))),
    varcomp_test = function(m, term) free(f$varcomp_test(m, term)),
    se_ranef = function(m, term) {
      r <- as.data.frame(se_ranef(m))
      near0(r[["estimate"]]/r[["std.error"]])
    },
    R2_model = f$R2_model,
    pm_check = function(m, term) free(pm_check(m)),
    CookD = f$CookD,
    type3 = function(m, term) free(f$type3(m, term)),
    permmodels = function(m, term) resampled(permmodels(m, nperm = 9, seed = 1)),
    bootmodels = function(m, term) resampled(bootmodels(m, nsim = 5, seed = 1)))
})

## Two ways to write one model: name -> list(pkg, a, b, tol, not = functions left out, with the reason beside them).
pm_same_pairs <- local({
  A <- list()
  add <- function(name, a, b, pkg = NULL, not = character(0), tol = 1e-3) {
    A[[name]] <<- list(a = substitute(a), b = substitute(b), pkg = pkg, not = not, tol = tol)
  }
  # successes and failures, or proportions with the trials as weights
  add("trials glm", glm(cbind(k, n - k) ~ A * x + B, binomial, d), glm(k/n ~ A * x + B, binomial, d, weights = n))
  add("trials gam", mgcv::gam(cbind(k, n - k) ~ A * x + B + s(Blk, bs = "re"), binomial, d, method = "REML"),
      mgcv::gam(k/n ~ A * x + B + s(Blk, bs = "re"), binomial, d, weights = n, method = "REML"))
  add("trials glmer", lme4::glmer(cbind(k, n - k) ~ A * x + B + (1 | Blk), d, binomial),
      lme4::glmer(k/n ~ A * x + B + (1 | Blk), d, binomial, weights = n), "lme4")
  add("trials glmmTMB", glmmTMB::glmmTMB(cbind(k, n - k) ~ A * x + B + (1 | Blk), d, binomial),
      glmmTMB::glmmTMB(k/n ~ A * x + B + (1 | Blk), d, binomial, weights = n), "glmmTMB")
  add("trials semireg", semireg(cbind(k, n - k) ~ A + s(x, k = 5) + (1 | Blk), d, binomial),
      semireg(k/n ~ A + s(x, k = 5) + (1 | Blk), d, binomial, weights = n))
  add("trials semireg_tmb", semireg_tmb(cbind(k, n - k) ~ A + s(x, k = 5) + (1 | Blk), d, binomial),
      semireg_tmb(k/n ~ A + s(x, k = 5) + (1 | Blk), d, binomial, weights = n), "glmmTMB")
  # 0/1, two-level factor, logical
  add("binary glm", glm(bin ~ A * x + B, binomial, d), glm(yes ~ A * x + B, binomial, d))
  add("binary gam", mgcv::gam(bin ~ A * x + B, binomial, d), mgcv::gam(true ~ A * x + B, binomial, d))
  add("binary glmer", lme4::glmer(bin ~ A * x + B + (1 | Blk), d, binomial),
      lme4::glmer(yes ~ A * x + B + (1 | Blk), d, binomial), "lme4")
  add("binary glmmTMB", glmmTMB::glmmTMB(bin ~ A * x + B + (1 | Blk), d, binomial),
      glmmTMB::glmmTMB(yes ~ A * x + B + (1 | Blk), d, binomial), "glmmTMB")
  add("binary semireg", semireg(bin ~ A + s(x, k = 5) + (1 | Blk), d, binomial),
      semireg(yes ~ A + s(x, k = 5) + (1 | Blk), d, binomial))
  # the offset as an argument or in the formula
  add("offset lm", lm(y ~ A * x + B, d, offset = o), lm(y ~ A * x + B + offset(o), d))
  add("offset glm", glm(cnt ~ A * x + B, poisson, d, offset = o), glm(cnt ~ A * x + B + offset(o), poisson, d))
  add("offset lmer", lme4::lmer(y ~ A * x + B + (1 | Blk), d, offset = o),
      lme4::lmer(y ~ A * x + B + offset(o) + (1 | Blk), d), "lme4")
  add("offset glmer", lme4::glmer(cnt ~ A * x + B + (1 | Blk), d, poisson, offset = o),
      lme4::glmer(cnt ~ A * x + B + offset(o) + (1 | Blk), d, poisson), "lme4")
  add("offset glmmTMB", glmmTMB::glmmTMB(cnt ~ A * x + B + (1 | Blk), d, poisson, offset = o),
      glmmTMB::glmmTMB(cnt ~ A * x + B + offset(o) + (1 | Blk), d, poisson), "glmmTMB")
  add("offset semireg", semireg(y ~ A + s(x, k = 5) + (1 | Blk), d, offset = o),
      semireg(y ~ A + s(x, k = 5) + offset(o) + (1 | Blk), d))
  add("offset semireg poisson", semireg(cnt ~ A + s(x, k = 5) + (1 | Blk), d, poisson, offset = o),
      semireg(cnt ~ A + s(x, k = 5) + offset(o) + (1 | Blk), d, poisson))
  add("offset semireg_tmb", semireg_tmb(cnt ~ A + s(x, k = 5) + (1 | Blk), d, poisson, offset = o),
      semireg_tmb(cnt ~ A + s(x, k = 5) + offset(o) + (1 | Blk), d, poisson), "glmmTMB")
  # weights of 1 or none
  add("weights 1 lm", lm(y ~ A * x + B, d, weights = one), lm(y ~ A * x + B, d))
  add("weights 1 glm", glm(cnt ~ A * x + B, poisson, d, weights = one), glm(cnt ~ A * x + B, poisson, d))
  add("weights 1 lmer", lme4::lmer(y ~ A * x + B + (1 | Blk), d, weights = one),
      lme4::lmer(y ~ A * x + B + (1 | Blk), d), "lme4")
  add("weights 1 lme", nlme::lme(y ~ A * x + B, random = ~ 1 | Blk, data = d, weights = nlme::varFixed(~ one)),
      nlme::lme(y ~ A * x + B, random = ~ 1 | Blk, data = d))
  add("weights 1 glmer", lme4::glmer(cnt ~ A * x + B + (1 | Blk), d, poisson, weights = one),
      lme4::glmer(cnt ~ A * x + B + (1 | Blk), d, poisson), "lme4")
  add("weights 1 glmmTMB", glmmTMB::glmmTMB(cnt ~ A * x + B + (1 | Blk), d, poisson, weights = one),
      glmmTMB::glmmTMB(cnt ~ A * x + B + (1 | Blk), d, poisson), "glmmTMB")
  add("weights 1 semireg", semireg(y ~ A + s(x, k = 5) + (1 | Blk), d, weights = one),
      semireg(y ~ A + s(x, k = 5) + (1 | Blk), d))
  add("weights 1 mmrm", mmrm::mmrm(y ~ A * x + B + ar1(visit | subj), data = d, weights = d$one),
      mmrm::mmrm(y ~ A * x + B + ar1(visit | subj), data = d), "mmrm")
  add("weights 1 gam", mgcv::gam(y ~ A * x + B, data = d, weights = one), mgcv::gam(y ~ A * x + B, data = d))
  # weights and offset as columns, or as vectors outside the data (the equation shows their names)
  add("outside lmer", lme4::lmer(y ~ A + x + (1 | Blk), d, weights = w, offset = o),
      lme4::lmer(y ~ A + x + (1 | Blk), d, weights = d$w, offset = d$o), "lme4", not = "pm_equation")
  A
})

pm_same_quiet <- function(e) tryCatch(suppressWarnings(suppressMessages(e)), error = function(err) err)

## What differs between the results of 'functions' for the fits a and b (character(0): nothing). Both stop with one
## message: a refusal, tested elsewhere.
pm_same_compare <- function(a, b, what, functions, tol, term = "A") {
  bad <- character(0)
  if (inherits(a, "error") || inherits(b, "error")) {
    return(paste0(what, ": no fit: ", conditionMessage(if (inherits(a, "error")) a else b)))
  }
  for (fn in names(functions)) {
    ra <- pm_same_quiet(functions[[fn]](a, term))
    rb <- pm_same_quiet(functions[[fn]](b, term))
    msg <- if (inherits(ra, "error") && inherits(rb, "error")) {
      if (identical(conditionMessage(ra), conditionMessage(rb))) "" else
        paste("two messages:", conditionMessage(ra), "/", conditionMessage(rb))
    } else if (inherits(ra, "error")) paste("only the first stops:", conditionMessage(ra)) else
      if (inherits(rb, "error")) paste("only the second stops:", conditionMessage(rb)) else pm_messy_diff(ra, rb, tol)
    if (nzchar(msg)) bad <- c(bad, paste0(what, ", ", fn, ": ", msg))
  }
  bad
}

pm_same_run <- function(name) {
  p <- pm_same_pairs[[name]]
  d <- pm_same_data()
  a <- pm_same_quiet(eval(p$a))
  b <- pm_same_quiet(eval(p$b))
  pm_same_compare(a, b, name, pm_same_functions[setdiff(names(pm_same_functions), p$not)], p$tol)
}

## A class of the messy-data test fitted twice: x in other units ("x"), x as raw years ("origin") or
## 300 ("far"), y in other units ("y", gaussian fits): the same answers, or a word. A fitting function that cannot fit
## such data stops itself (glmer with raw years: hence "far"), or stops short, and then predictmeans says so (the advice
## optimum_not_reached, a stop of clmm fits, the warning of CookD(), the message of resampling whose refits all fail).
## A fit that stopped short has other estimates, but its SEs must still be near the right ones. Not the classes whose
## call uses the values of x itself (subset = x < 1.8).
pm_unit_not <- "_subset$|_outside$|^tmb_zi$|^stanreg$|^MCMCglmm$"
pm_unit_but <- c("coxph, origin, pm_check" = "cox.zph() of A:x alone, without A, depends on the origin by definition",
                 "coxph, far, pm_check" = "the same",
                 "tmb_nb, origin, CookD" = "warns: refits without overdispersion stop short by amounts that differ by machine",
                 "tmb_nb, far, CookD" = "the same")
pm_unit_change <- function(d, change) {
  switch(change, x = transform(d, x = 1000 * x), origin = transform(d, x = 2000 + x), far = transform(d, x = 300 + x),
         y = transform(d, y = 1000 * y))
}

## The SEs of the pairs and slopes of a fit; 'change': of the fit with that change, in the units of the first one
pm_unit_se <- function(m, change = "") {
  p <- as.data.frame(predictmeans(m, "A", adj = "none")$pairs)$std.error
  s <- if (!inherits(m, "multinom")) as.data.frame(pm_slopes(m, "x", "A")$slopes)$std.error        # (it has none)
  c(p, s * if (change == "x") 1000 else 1) / if (change == "y") 1000 else 1
}

pm_cook_near <- function(right, d) {
  is.numeric(right) && is.numeric(d) && length(right) == length(d) &&
    all(is.na(d) | (d > 0.98 * right & d < 10 * right), na.rm = TRUE) && !all(is.na(d))
}

## Of the differences 'bad' of a fit b, those that no word excuses
pm_unit_excuse <- function(bad, a, b, cls, change) {
  bad <- bad[!sub(": .*", "", bad) %in% names(pm_unit_but)]
  far <- character(0)                                                  # (distances that no word excuses)
  if (any(cook <- grepl(", CookD: ", bad))) {
    # its warning excuses what it describes: refits that fail (NA) or stop short (distances up to 10 times too large)
    word <- FALSE
    db <- pm_same_quiet(withCallingHandlers(pm_same_functions$CookD(b, "A"), warning = function(w) {
      if (grepl("^CookD.*entre or rescale it", conditionMessage(w))) word <<- TRUE
    }))
    near <- pm_cook_near(pm_same_quiet(pm_same_functions$CookD(a, "A")), db)
    if (is.numeric(db) && !near) far <- bad[cook]
    if (word && near) bad <- bad[!cook]
  }
  bad <- bad[!grepl("entre or rescale it", bad)]
  if (!length(bad)) return(bad)
  p <- pm_same_quiet(predictmeans(b, "A", adj = "none"))
  if (inherits(p, "error")) return(if (grepl("entre or rescale it", conditionMessage(p))) character(0) else bad)
  if (!"optimum_not_reached" %in% advice(p)$id) return(bad)
  if (cls == "coxph_frailty") return(character(0))                    # (the search failed: no estimates to compare)
  r <- pm_same_quiet(pm_unit_se(b, change) / pm_unit_se(a))
  if (!inherits(r, "error") && all(is.finite(r)) && all(abs(r - 1) < 0.25)) return(far)
  c(bad, paste0(cls, ", ", change, ": SEs over the right ones ", if (inherits(r, "error")) conditionMessage(r) else
    toString(signif(r, 3))))
}

pm_unit_classes <- function(change, part = 1, parts = 1) {
  cl <- pm_messy_installed()
  cl <- cl[!grepl(pm_unit_not, cl)]
  if (change == "y") {
    cl <- cl[vapply(cl, function(n) any(grepl("\\by ~", deparse(pm_messy_call(n, "na")))), NA)]
  }
  if (change == "far") cl <- cl[grepl("^(glmer|tmb|polr|multinom|clmm|coxph|aov)", cl)]
  cl[seq_along(cl) %% parts == part %% parts]
}

pm_unit_run <- function(cls, change = c("x", "origin", "far", "y")) {
  change <- match.arg(change)
  cl <- pm_messy_call(cls, "na")
  fit <- function(d) {
    utils::capture.output(m <- pm_same_quiet(eval(cl)))
    m
  }
  a <- fit(pm_conf_data())
  b <- fit(pm_unit_change(pm_conf_data(), change))
  if (inherits(b, "error")) {                                             # (the fitting function says so itself)
    ok <- change %in% c("origin", "far") && grepl("^glmer", cls) || cls == "polr"
    return(if (ok) character(0) else paste0(cls, ", ", change, ": no fit: ", conditionMessage(b)))
  }
  bad <- pm_same_compare(a, b, paste0(cls, ", ", change), pm_unit_functions, 1e-2)
  pm_unit_excuse(bad, a, b, cls, change)
}

## The names of pm_same_pairs whose packages are installed, in parts
pm_same_names <- function(part = 1, parts = 1) {
  ok <- vapply(pm_same_pairs, function(p) all(vapply(p$pkg, requireNamespace, NA, quietly = TRUE)), NA)
  nm <- names(pm_same_pairs)[ok]
  nm[seq_along(nm) %% parts == part %% parts]
}

pm_same_expect <- function(names, run) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  bad <- unlist(lapply(names, run))
  testthat::expect_true(length(names) > 0)
  testthat::expect_true(length(bad) == 0, info = paste(bad, collapse = "\n"))
}
