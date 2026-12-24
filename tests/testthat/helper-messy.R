## The messy-data test (2026-12-24): every model class against every main function, fitted to data as users have them
## and to the rows a fit can use. The two must agree, or the function must stop with a message listed in
## pm_messy_stops. The classes and the clean data are those of helper-conformance.R.

## list(messy, clean) of one kind:
##   na     missing responses, a missing covariate value, missing values in a column no model uses
##   level  a factor level whose rows have no response
##   cell   a combination of two factors whose rows have no response
pm_messy_data <- function(kind = c("na", "level", "cell")) {
  kind <- match.arg(kind)
  d <- pm_conf_data()
  resp <- c("y", "cnt", "bin", "prop", "ord", "cat", "time", "status")
  d$note <- seq_len(nrow(d))                                         # (used by no model)
  d$note[c(2, 60)] <- NA
  drop <- switch(kind, na = c(5, 20, 50), level = c(3, 40, 77), cell = which(d$A == "a2" & d$B == "b2"))
  if (kind == "level") {
    d$A <- factor(d$A, c(levels(d$A), "a4"))
    d$A[drop] <- "a4"
  }
  if (kind == "na") {
    d$x[20] <- NA
    d[c(5, 50), resp] <- NA
  } else d[drop, resp] <- NA
  list(messy = d, clean = droplevels(d[-drop, ]))
}

## More fits than the conformance matrix: na.exclude, subset, weights, transformed and two-column responses, other
## engines. In every fit A * x becomes A * B + x for the kind "cell".
pm_messy_classes <- c(pm_conf_classes, list(
  lm_exclude = list(fit = function(d) lm(y ~ A * x + B, d, na.action = na.exclude)),
  glm_exclude = list(fit = function(d) glm(cnt ~ A * x + B, poisson, d, na.action = na.exclude)),
  lmer_exclude = list(pkg = "lme4", fit = function(d) lme4::lmer(y ~ A * x + B + (1 | Blk), d, na.action = na.exclude)),
  lme_exclude = list(fit = function(d) nlme::lme(y ~ A * x + B, random = ~ 1 | Blk, data = d, na.action = na.exclude)),
  tmb_exclude = list(pkg = "glmmTMB",
                     fit = function(d) glmmTMB::glmmTMB(cnt ~ A * x + B + (1 | Blk), d, family = poisson,
                                                        na.action = na.exclude)),
  lm_subset = list(fit = function(d) lm(y ~ A * x + B, d, subset = x < 1.8)),
  lmer_subset = list(pkg = "lme4", fit = function(d) lme4::lmer(y ~ A * x + B + (1 | Blk), d, subset = x < 1.8)),
  lme_subset = list(fit = function(d) nlme::lme(y ~ A * x + B, random = ~ 1 | Blk, data = d, subset = x < 1.8)),
  gls_subset = list(fit = function(d) nlme::gls(y ~ A * x + B, data = d, subset = x < 1.8)),
  tmb_subset = list(pkg = "glmmTMB",
                    fit = function(d) glmmTMB::glmmTMB(y ~ A * x + B + (1 | Blk), d, subset = x < 1.8)),
  lm_weights = list(fit = function(d) lm(y ~ A * x + B, d, weights = as.numeric(Blk))),
  lmer_weights = list(pkg = "lme4",
                      fit = function(d) lme4::lmer(y ~ A * x + B + (1 | Blk), d, weights = as.numeric(Blk))),
  # weights and offsets that are not in the data
  lmer_outside = list(pkg = "lme4",
                      fit = function(d) lme4::lmer(y ~ A * x + B + (1 | Blk), d, weights = as.numeric(d$Blk))),
  glm_outside = list(fit = function(d) glm(cnt ~ A * x + B, poisson, d, offset = log(d$x + 1))),
  tmb_outside = list(pkg = "glmmTMB",
                     fit = function(d) glmmTMB::glmmTMB(cnt ~ A * x + B + (1 | Blk), d, family = poisson,
                                                        offset = log(d$x + 1))),
  lmer_log = list(pkg = "lme4", fit = function(d) lme4::lmer(log(y + 5) ~ A * x + B + (1 | Blk), d)),
  lm_log = list(fit = function(d) lm(log(y + 5) ~ A * x + B, d)),
  glm_cbind = list(fit = function(d) glm(cbind(cnt, 20 - pmin(cnt, 20)) ~ A * x + B, binomial, d)),
  tmb_zi = list(pkg = "glmmTMB",
                fit = function(d) glmmTMB::glmmTMB(cnt ~ A * x + B + (1 | Blk), ziformula = ~ 1, d, family = poisson)),
  bam = list(fit = function(d) mgcv::bam(y ~ A * x + B + s(Blk, bs = "re"), data = d)),
  gaulss = list(fit = function(d) mgcv::gam(list(y ~ A * x + B, ~ A), family = mgcv::gaulss(), data = d)),
  scam = list(pkg = "scam", fit = function(d) scam::scam(y ~ A + B + s(x, bs = "mpi", k = 5), data = d)),
  sommer = list(pkg = "sommer",
                fit = function(d) sommer::mmes(y ~ A * x + B, random = ~ sommer::vsm(sommer::ism(Blk)),
                                                   rcov = ~ sommer::vsm(sommer::ism(units)), data = d)),
  # (not on CRAN: found by name; it stops at a missing covariate unless told to leave the row out)
  dwreml = list(pkg = "dwreml", fit = function(d) {
    getExportedValue("dwreml", "dwreml")(y ~ A * x + B, random = ~ Blk, data = d, trace = FALSE,
                                         na.action = getExportedValue("dwreml", "na.method")(x = "omit"))
  }),
  # (their packages must be attached, or their functions are not found by their own methods)
  svyglm = list(pkg = "survey", fit = function(d) {
    survey::svyglm(y ~ A * x + B, survey::svydesign(~ Blk, weights = ~ as.numeric(Blk), data = d))
  }),
  geeglm = list(pkg = "geepack", fit = function(d) geepack::geeglm(y ~ A * x + B, id = Blk, data = d[order(d$Blk), ],
                                                                  corstr = "exchangeable")),
  MCMCglmm = list(pkg = "MCMCglmm", fit = function(d) {
    set.seed(1)
    MCMCglmm::MCMCglmm(y ~ A * x + B, random = ~ Blk, data = d[!is.na(d$y) & !is.na(d$x), ], verbose = FALSE,
                       nitt = 1300, burnin = 300, thin = 2)
  })
))

## The functions, each returning the tables to compare. 'term': "A", or "A:B" for the kind "cell". '...': data =
pm_messy_functions <- local({
  cm <- rbind(c(1, -1, 0), c(0, 1, -1))
  tab <- function(z) lapply(z[c("means", "pairs")], as.data.frame)
  layers <- function(p) lapply(ggplot2::ggplot_build(p)$data, function(l) {
    l <- l[intersect(c("x", "y", "ymin", "ymax"), names(l))]
    l[do.call(order, l), , drop = FALSE]
  })
  list(
    predictmeans = function(m, term, ...) tab(predictmeans(m, term, adj = "none", ...)),
    proportional = function(m, term, ...) tab(predictmeans(m, "A", weights = "proportional", adj = "none", ...)),
    cells = function(m, term, ...) tab(predictmeans(m, "A", weights = "cells", adj = "none", ...)),
    rows = function(m, term, ...) tab(predictmeans(m, "A", weights = "rows", adj = "none", ...)),
    covariatemeans = function(m, term, ...) as.data.frame(tidy(covariatemeans(m, term, "x", ...))),
    cov_as_is = function(m, term, ...) as.data.frame(tidy(covariatemeans(m, term, "x", as_is = TRUE, ...))),
    pm_data = function(m, term, ...) {
      z <- pm_data(m, ...)
      z <- z[intersect(c("x", "A", "B", ".y"), names(z))]
      z[order(z$x), ]                                                # (mmrm sorts its rows)
    },
    contrastmeans = function(m, term) as.data.frame(tidy(contrastmeans(m, "A", ctrmatrix = cm))),
    pm_joint = function(m, term) as.data.frame(tidy(pm_joint(m, "A"))),
    pm_slopes = function(m, term) lapply(pm_slopes(m, "x", "A")[c("slopes", "pairs")], as.data.frame),
    # (as shown, word by word, so that its numbers are compared as numbers)
    pm_equation = function(m, term) {
      unlist(strsplit(gsub("[(),]", " ", format(pm_equation(m, type = "fitted", digits = 8))), " +"))
    },
    autoplot = function(m, term) layers(ggplot2::autoplot(predictmeans(m, term, adj = "none"))),
    curve_plot = function(m, term) layers(ggplot2::autoplot(covariatemeans(m, term, "x"))),
    varcomp = function(m, term) as.data.frame(varcomp(m)),
    se_ranef = function(m, term) as.data.frame(se_ranef(m)),
    R2_model = function(m, term) unclass(R2_model(m)),
    pm_check = function(m, term) as.data.frame(pm_check(m)),
    residplot = function(m, term) {
      residplot(m)
      TRUE
    },
    CookD = function(m, term) as.numeric(CookD(m, group = "Blk", plot = FALSE)),
    permmodels = function(m, term) permmodels(m, nperm = 5, seed = 1)[c("COEFFICENTS", "ANOVA")],
    bootmodels = function(m, term) bootmodels(m, nsim = 5, seed = 1)[c("COEFFICENTS", "ANOVA")])
})
## (kinds "level" and "cell": the functions that work on the cells of the design and on refits; the others see the
## same rows as in kind "na", and glmer's bootstrap is slow)
pm_messy_use <- function(kind, cls) {
  use <- names(pm_messy_functions)
  if (kind != "na") use <- setdiff(use, c("autoplot", "curve_plot", "residplot", "CookD", "permmodels", "se_ranef"))
  if (kind != "na" && grepl("^glmer", cls)) use <- setdiff(use, "bootmodels")
  if (cls == "svyglm") use <- setdiff(use, "varcomp")                # (rows left out are a domain of the design)
  use
}
pm_messy_takes_data <- c("predictmeans", "proportional", "cells", "rows", "covariatemeans", "cov_as_is", "pm_data")

## The messages that may take the place of a result the clean data give: kind, class, how the data were given
## (regular expressions), and the message.
pm_messy_stops <- list(
  # rows of an lme or gls fit can't be matched to data in another order: it says so
  list(".*", "^(lme|gls)", "shuffled", "are not those it was fitted to"),
  # a dwreml fit keeps no row names: data in another order do not match it, and it says so
  list(".*", "^dwreml$", "shuffled", "The data of the fit have changed since it was made"),
  # a semireg fit keeps its data
  list(".*", "^semireg$", "data|shuffled", "'data' is not available for semireg|which has no 'data'"),
  # fits with an NA (or arbitrary) coefficient for the level without data: drop the level
  list("level", "^(coxph|coxph_frailty|survreg|mmrm)$", ".*", "levels without data, drop"),
  list("level", "^stanreg$", ".*", "levels without data, drop"),
  list("level", "^multinom$", ".*", "levels without data, drop"))

## Tables that differ from the clean fit's for a good reason: kind, class, function
pm_messy_differs <- list(
  # the coefficients of the level without data are named in the notes (multinom: written as 0)
  list("level", "^(coxph|survreg|multinom)$", "pm_equation"),
  # the clean fit's own test fails (survival::cox.zph()), or mmrm's aliased coefficients are reported
  list("level", "^(coxph_frailty|mmrm)$", "pm_check"))

pm_messy_stop_ok <- function(kind, cls, how, msg) {
  any(vapply(pm_messy_stops, function(s) grepl(s[[1]], kind) && grepl(s[[2]], cls) && grepl(s[[3]], how) &&
               grepl(s[[4]], msg), NA))
}

pm_messy_differ_ok <- function(kind, cls, fn) {
  any(vapply(pm_messy_differs, function(s) kind == s[[1]] && grepl(s[[2]], cls) && fn == s[[3]], NA))
}

## The values of a result, flat: numbers and text apart, factors as text.
pm_messy_values <- function(z) {
  z <- rapply(if (is.list(z)) lapply(z, function(v) if (is.matrix(v)) as.data.frame(v) else v) else list(z),
              function(v) if (is.factor(v)) as.character(v) else v, how = "unlist")
  num <- suppressWarnings(as.numeric(z))
  list(num = unname(num), text = unname(as.character(z)[is.na(num)]))
}

## "" when two results agree (numbers to 'tol', relative; mixed models are refitted on the same rows in the same
## order, so they agree too), else what differs.
pm_messy_diff <- function(a, b, tol = 1e-4) {
  a <- pm_messy_values(a)
  b <- pm_messy_values(b)
  if (length(a$num) != length(b$num)) return(paste("sizes", length(a$num), "and", length(b$num)))
  if (!identical(is.na(a$num), is.na(b$num))) return("missing values in other places")
  e <- abs(a$num - b$num)/pmax(1e-2, abs(a$num))
  i <- which.max(replace(e, is.na(e) | is.nan(e), 0))
  if (length(i) && isTRUE(e[i] > tol)) return(paste("numbers", signif(a$num[i], 6), "and", signif(b$num[i], 6)))
  k <- which(a$text != b$text)[1]
  if (is.na(k)) "" else paste("text", a$text[k], "and", b$text[k])
}

## The fit of a class as a user would write it: na.action = na.omit for nlme, A * B + x for the kind "cell".
pm_messy_call <- function(cls, kind) {
  walk <- function(e) {
    if (kind == "cell" && identical(e, quote(A * x))) return(quote(A * B + x))
    if (!is.call(e)) return(e)
    if (deparse(e[[1]])[1] %in% c("nlme::lme", "nlme::gls") && is.null(e$na.action)) e$na.action <- quote(na.omit)
    for (i in seq_along(e)[-1]) if (is.call(e[[i]])) e[[i]] <- walk(e[[i]])
    e
  }
  walk(body(pm_messy_classes[[cls]]$fit))
}

## Fits that the fitting function itself cannot make from messy data (kind, class); any other is reported.
pm_messy_no_fit <- list(
  c("na", "aovlist"),                                                # (aov() with Error() stops at a missing covariate)
  c("level", "coxme"),                                               # (coxme() stops at an aliased coefficient)
  c("na", "geeglm"), c("level", "geeglm"))                           # (geeglm() stops at both)

## Classes that cannot be fitted to the clean data either: an empty cell, and no rule for aliased coefficients
pm_messy_no_clean <- list(na = character(0), level = character(0),
                          cell = c("gls", "lme", "vglm", "betareg", "coxme", "rq", "lme_exclude", "lme_subset",
                                   "gls_subset", "sommer", "geeglm"))

## One class on one kind of data: a character vector of what is wrong (none: character(0)); NULL when the
## class is in pm_messy_no_clean or pm_messy_no_fit (any other class without a fit is reported, never left out
## silently).
pm_messy_run <- function(cls, kind, functions = pm_messy_use(kind, cls)) {
  sets <- pm_messy_data(kind)
  term <- if (kind == "cell") "A:B" else "A"
  try_q <- function(e) tryCatch(suppressWarnings(suppressMessages(e)), error = function(err) err)
  cl <- pm_messy_call(cls, kind)
  fit <- function(d) {                                               # (the data are 'd' in the frame of the fit)
    utils::capture.output(m <- try_q(eval(cl)))                      # (sommer prints its iterations)
    m
  }
  clean <- fit(sets$clean)
  messy <- fit(sets$messy)
  if (inherits(clean, "error")) {
    if (cls %in% pm_messy_no_clean[[kind]]) return(NULL)
    return(paste0(cls, ", ", kind, ": no fit to the clean data: ", conditionMessage(clean)))
  }
  if (inherits(messy, "error")) {
    if (any(vapply(pm_messy_no_fit, identical, NA, c(kind, cls)))) return(NULL)
    return(paste0(cls, ", ", kind, ": no fit: ", conditionMessage(messy)))
  }
  set.seed(3)
  shuffled <- sets$messy[sample(nrow(sets$messy)), ]
  bad <- character(0)
  for (fn in functions) {
    f <- pm_messy_functions[[fn]]
    ref <- try_q(f(clean, term))
    if (inherits(ref, "error")) next                                 # (a refusal: test-model-classes.R)
    if (!length(pm_messy_values(ref)$num)) bad <- c(bad, paste0(cls, ", ", kind, ", ", fn, ": an empty result"))
    for (how in c("none", if (fn %in% pm_messy_takes_data) c("data", "shuffled"))) {
      r <- try_q(switch(how, none = f(messy, term), data = f(messy, term, data = sets$messy),
                        shuffled = f(messy, term, data = shuffled)))
      msg <- if (!inherits(r, "error")) (if (pm_messy_differ_ok(kind, cls, fn)) "" else pm_messy_diff(ref, r)) else
        if (pm_messy_stop_ok(kind, cls, how, conditionMessage(r))) "" else paste("stops:", conditionMessage(r))
      if (nzchar(msg)) bad <- c(bad, paste0(cls, ", ", kind, ", ", fn, ", data ", how, ": ", msg))
    }
  }
  bad
}

## The classes whose packages are installed
pm_messy_installed <- function() {
  ok <- vapply(pm_messy_classes, function(k) all(vapply(as.character(k$pkg), requireNamespace, NA, quietly = TRUE)), NA)
  names(pm_messy_classes)[ok]
}

## The test of one kind (test-messy-*.R); part 1 or 2: every other class, so that two files share the time
pm_messy_expect <- function(kind, part = NULL) {
  classes <- pm_messy_installed()
  if (!is.null(part)) classes <- classes[seq_along(classes) %% 2 == part - 1]
  bad <- NULL
  n <- 0
  for (cls in classes) {
    b <- pm_messy_run(cls, kind)
    n <- n + !is.null(b)
    bad <- c(bad, b)
  }
  testthat::expect_identical(paste(bad, collapse = "\n"), "")
  testthat::expect_gt(n, length(classes)/2)                          # (most classes were fitted and compared)
}

## Results that must not depend on the contrasts of the fit: one class fitted with treatment and with sum-to-zero
## contrasts (options(contrasts = )), balanced data and data with unequal cells.
pm_coding_functions <- c(
  pm_messy_functions[c("predictmeans", "cells", "covariatemeans", "contrastmeans", "pm_joint", "pm_slopes", "varcomp",
                       "R2_model", "CookD")],
  list(
    # (the engine of anova(), pm_check() and the permutations: no result of their own for the other classes)
    type3 = function(m, term) {
      own <- inherits(m, c("lm", "lme", "gls", "merMod", "glmmTMB")) && !inherits(m, c("gam", "scam"))
      if (own) pm_anova(m, type = "III")
    },
    perm3 = function(m, term) permmodels(m, nperm = 9, seed = 1, type = "III")$ANOVA,
    perm3_fixed = function(m, term) permmodels(m, nperm = 9, seed = 1, type = "III", refit = FALSE)$ANOVA,
    perm3_raw = function(m, term) permmodels(m, nperm = 9, seed = 1, type = "III", method = "raw")$ANOVA,
    perm3_robust = function(m, term) permmodels(m, nperm = 9, seed = 1, type = "III", robust = TRUE)$ANOVA,
    boot3 = function(m, term) bootmodels(m, nsim = 9, seed = 1, type = "III")$ANOVA,
    perm_pairs = function(m, term) {
      as.data.frame(predictmeans(m, "A", adj = "tukey", permlist = permmodels(m, nperm = 9, seed = 1))$pairs)
    }))

## What a class is not meant to do: its own clear message (any other stop of both fits is reported, too)
pm_coding_not_for <- paste(sep = "|",
  "^(permmodels|bootmodels|varcomp|R2_model|CookD)\\(\\) (handles|does not handle|is not available)",
  "^robust = TRUE (is for|needs)", "^For (gam|glmer and glmmTMB) models use method", "^An MCMCglmm fit keeps no data",
  "^No main-effect term of this clmm", "need a glmmTMB model without zero inflation", "^For class 'scam'",
  "^svyglm fits can't be refitted", "have a vector of means: predictmeans\\(\\) gives their class prob",
  "gam.vcomp\\(\\) failed", "^For class '(mmes|dwreml)'", "^Type III likelihood ratio tests need a complete design",
  "^The design of the multinom fit is rank deficient")

## Both fits stop: right only when both messages say that the function is not for this class or design; "" then, else
## the messages.
pm_both_stop <- function(a, b, cls) {
  m <- unique(c(conditionMessage(a), conditionMessage(b)))
  known <- grepl(pm_coding_not_for, m) | (cls %in% pm_no_covariate & grepl("The model has no covariates", m))
  if (all(known)) "" else paste("both stop:", paste(m[!known], collapse = " / "))
}
## (the entries of the class list whose model has no covariate)
pm_no_covariate <- "tmb_outside"

## coxme and sommer fits do not store the contrasts of their factors, nor lme, gls and coxme fits those of a logical:
## read under other options(contrasts = ) they stop and say so
pm_coding_not_stored <- paste(sep = "|", "does not store the contrasts", "does not keep them for the logical",
                              "coefficients of the sommer fit .* were other contrasts set when it was fitted")

## Not in the coding checks: sampled fits (a prior on the coefficients is another model in another coding; an MCMCglmm
## fit keeps no data, so nothing would be compared).
pm_coding_no_class <- c("stanreg", "MCMCglmm")
## dwreml() itself stops at a character or logical variable
pm_no_text_class <- "dwreml"

## A logical variable gives the results of the factor made of it: one class, unequal cells: A * B + x ("cell"), or
## A * x with sum-to-zero contrasts for the logical fit only ("coding").
pm_logical_run <- function(cls, kind = c("cell", "coding")) {
  kind <- match.arg(kind)
  d <- pm_conf_data()[-c(1, 2, 3, 30, 47, 48, 90), ]
  lgl <- d
  lgl$B <- d$B == "b2"
  d$B <- factor(d$B == "b2")
  try_q <- function(e) tryCatch(suppressWarnings(suppressMessages(e)), error = function(err) err)
  cl <- pm_messy_call(cls, kind)
  fit <- function(d, ctr) {
    op <- options(contrasts = c(ctr, "contr.poly"))
    on.exit(options(op))
    utils::capture.output(m <- try_q(eval(cl)))
    m
  }
  a <- fit(d, "contr.treatment")
  b <- fit(lgl, if (kind == "cell") "contr.treatment" else "contr.sum")
  if (inherits(a, "error") || inherits(b, "error")) return(paste0(cls, ": no fit"))
  bad <- character(0)
  for (fn in c("predictmeans", "covariatemeans", "pm_joint", "pm_slopes", "CookD", "type3", "perm3")) {
    f <- pm_coding_functions[[fn]]
    ra <- try_q(f(a, "A"))
    rb <- try_q(f(b, "A"))
    msg <- if (inherits(ra, "error") && inherits(rb, "error")) pm_both_stop(ra, rb, cls) else
      if (inherits(rb, "error")) paste("logical stops:", conditionMessage(rb)) else
      if (inherits(ra, "error")) paste("factor stops:", conditionMessage(ra)) else pm_messy_diff(ra, rb, tol = 1e-2)
    if (kind == "coding" && grepl(pm_coding_not_stored, msg)) next
    if (nzchar(msg)) bad <- c(bad, paste0(cls, ", ", fn, ": ", msg))
  }
  bad
}

## The same model written in another way gives the same results: one class, with an empty cell (unequal cells for lme,
## gls, vglm, ..., which stop at aliased coefficients): A * B + x with factors, and B:A + x + B + A with character
## variables ('written').
pm_form_run <- function(cls, empty = TRUE) {
  d <- pm_conf_data()[-c(1, 2, 3, 30, 47, 48, 90), ]
  if (empty) d <- d[!(d$A == levels(d$A)[2] & d$B == levels(d$B)[1]), ]
  text <- d
  text$A <- as.character(d$A)
  text$B <- as.character(d$B)
  try_q <- function(e) tryCatch(suppressWarnings(suppressMessages(e)), error = function(err) err)
  written <- function(e) {
    if (identical(e, quote(A * B + x))) return(quote(B:A + x + B + A))
    for (i in seq_along(e)[-1]) if (is.call(e[[i]])) e[[i]] <- written(e[[i]])
    e
  }
  fit <- function(cl, d) {
    utils::capture.output(m <- try_q(eval(cl)))
    m
  }
  cl <- pm_messy_call(cls, "cell")
  a <- fit(cl, d)
  b <- fit(written(cl), text)
  if (inherits(a, "error") && inherits(b, "error")) {
    return(if (empty) pm_form_run(cls, FALSE) else paste0(cls, ": no fit"))
  }
  if (inherits(a, "error") || inherits(b, "error")) return(paste0(cls, ": one fit only"))
  terms_sorted <- function(tab) {                                      # (B:A is A:B)
    if (is.null(tab)) return(NULL)
    tab <- as.data.frame(tab)
    nm <- vapply(strsplit(rownames(tab), ":"), function(s) paste(sort(s), collapse = ":"), "")
    tab[order(nm), , drop = FALSE]
  }
  bad <- character(0)
  for (fn in c("predictmeans", "covariatemeans", "pm_joint", "pm_slopes", "CookD", "type3", "perm3")) {
    f <- pm_coding_functions[[fn]]
    if (fn %in% c("type3", "perm3")) f <- function(m, term) terms_sorted(pm_coding_functions[[fn]](m, term))
    # (glmer_bin: without row 42 the data are separated, the coefficient has no finite value and the distance is
    # where the optimiser stopped, 138 or 142)
    if (fn == "CookD") f <- function(m, term) pmin(pm_coding_functions[[fn]](m, term), 10)
    ra <- try_q(f(a, "A"))
    rb <- try_q(f(b, "A"))
    msg <- if (inherits(ra, "error") && inherits(rb, "error")) pm_both_stop(ra, rb, cls) else
      if (inherits(rb, "error")) paste("the other form stops:", conditionMessage(rb)) else
      if (inherits(ra, "error")) paste("only the other form works:", conditionMessage(ra)) else
        pm_messy_diff(ra, rb, tol = 1e-2)
    if (nzchar(msg)) bad <- c(bad, paste0(cls, ", ", fn, ": ", msg))
  }
  bad
}

pm_coding_run <- function(cls, functions = names(pm_coding_functions)) {
  d <- pm_conf_data()[-c(1, 2, 3, 30, 47, 48, 90), ]                 # (unequal cells)
  try_q <- function(e) tryCatch(suppressWarnings(suppressMessages(e)), error = function(err) err)
  cl <- pm_messy_call(cls, "coding")
  fit <- function(ctr) {
    op <- options(contrasts = c(ctr, "contr.poly"))
    on.exit(options(op))
    utils::capture.output(m <- try_q(eval(cl)))
    m
  }
  a <- fit("contr.treatment")
  b <- fit("contr.sum")
  if (inherits(a, "error") || inherits(b, "error")) return(paste0(cls, ": no fit"))
  bad <- character(0)
  for (fn in functions) {
    f <- pm_coding_functions[[fn]]
    ra <- try_q(f(a, "A"))
    rb <- try_q(f(b, "A"))
    msg <- if (inherits(ra, "error") && inherits(rb, "error")) {
      pm_both_stop(ra, rb, cls)
    } else if (inherits(rb, "error")) {
      paste("stops:", conditionMessage(rb))
    } else if (inherits(ra, "error")) paste("stops:", conditionMessage(ra)) else pm_messy_diff(ra, rb, tol = 1e-2)
    if (cls %in% c("coxme", "sommer") && grepl(pm_coding_not_stored, msg)) next
    if (nzchar(msg)) bad <- c(bad, paste0(cls, ", ", fn, ": ", msg))
  }
  bad
}
