## The package's own code keeps the rules of CLAUDE.md that say "only through ...": a call that goes around one is a
## fault even when no result is wrong yet (2026-12-30; the same causes had come back in new functions). The code is read
## from the installed functions, so the test runs everywhere and fails on any R version.
## A new function that has a good reason to make such a call is added to 'only' with that reason in 'why'.

code_rules <- list(
  list(calls = c("mkLmerDevfun", "mkGlmerDevfun", "merPredD"), needs = "pm_own_X",
       only = c("pm_lmm_devfun", "pm_glmm_devfun", "pm_sr_fit_lme4", "pm_mer_unscale"),
       why = "lme4 keeps the address of X, so it must get an X that R cannot move: pm_own_X()"),
  list(calls = "lme4::refit", only = "pm_mer_refit",
       why = "refits to a new response search as the fit did, on the user's scale: pm_mer_refit()"),
  list(calls = c("stats::simulate", "simulate"), only = "pm_simulate",
       why = "lme4 ignores the weights of lmer fits, and semireg fits have placeholder factors: pm_simulate()"),
  list(calls = c("numDeriv::hessian", "numDeriv::jacobian", "numDeriv::grad", "stats::optimHess", "nlme::fdHess"),
       only = c("pm_num_hessian", "pm_num_jacobian", "pm_tmb_rescale"),
       why = paste("the steps must follow the size of the parameters: pm_num_hessian(), pm_num_jacobian()",
                   "(pm_tmb_rescale(): optimHess() as glmmTMB uses it, along orthonormal columns)")),
  list(calls = "stats::vcov",
       only = c("pm_vcov.default", "pm_vcov.merMod", "pm_vcov.glmmTMB", "pm_tmb_vcov_full", "pm_ord_vcov",
                "pm_multinom_V",
                # exact covariances: lm, glm, lmer, nlme, survival, mmrm, betareg, gam, svyglm, clm, vglm
                "pm_anova_lm", "pm_anova_wald", "pm_clm_cat_parts", "pm_df_basis", "pm_health_blocks", "pm_lmer_tables",
                "pm_lmer_type1", "pm_lmer_varpar_exact", "pm_lmm_parts.default", "pm_lmm_parts.lmerMod",
                "pm_nlme_reml", "pm_r2_parts.glm", "pm_r2_parts.lm", "pm_r2_parts.lme", "pm_satt_parts", "pm_sr_kr",
                "pm_surv_aft", "pm_svy_margins", "pm_vcov_gam_default", "pm_vcov_kr", "pm_vcov_kr_nlme",
                "pm_vcov.betareg", "pm_vcov.pm_pql", "pm_vcov.coxme", "pm_vcov.mmrm", "pm_vcov.survreg",
                # (a check of the engine's own report, of the default methods, and results of predictmeans)
                "pm_fit_health_", "pm_fb_default_ok", "pm_contrastmeans_result", "pm_joint_result"),
       why = "the fit's own SEs of glmer, glmmTMB, polr, multinom and clmm can be wrong (R/glmm-vcov.R): pm_vcov()"),
  list(calls = "glmmTMB::family_params", only = c("pm_tmb_moments", "pm_tmb_var_t", "pm_eq_parts.glmmTMB"),
       why = "the variance of a glmmTMB family is written once: pm_tmb_moments()"),
  list(calls = "TMB::sdreport", only = "pm_tmb_joint",
       why = "its Hessian is wrong with a covariate far from 0: pm_tmb_joint(), pm_tmb_rescale()"),
  list(calls = c("lme4::isSingular", "isSingular"), only = character(0),
       why = "a variance is zero beside the residual one, in any units: pm_re_zero()"),
  list(calls = "lme4::VarCorr",
       only = c("pm_mer_varcorr", "pm_mer_scale", "pm_h2_components", "pm_sr_block_vars", "pm_sr_smooth_tests",
                "pm_sr_other_vc", "VarCorr.semireg"),
       why = "structured terms need pm_mer_varcorr(); the others read random intercepts and smooth variances only"),
  list(calls = c("stats::p.adjust", "stats::ptukey", "stats::qtukey", "p.adjust", "ptukey", "qtukey"),
       only = c("pm_adjust_p", "pm_adjust_crit", "pm_adjust_trials", "pm_check"),
       why = "multiplicity is decided in R/p-adjust.R (pm_check(): Holm over its Shapiro-Wilk tests)"),
  list(calls = c("mvtnorm::pmvt", "mvtnorm::qmvt"), only = c("pm_p_mvt", "pm_q_mvt"),
       why = "multiplicity is decided in R/p-adjust.R"),
  list(calls = "survey::svyrecvar", only = "pm_svy_margins",
       why = "the sampling error of survey margins has one influence function (R/survey-margins.R)"),
  list(calls = c("parallel::mclapply", "parallel::makeCluster", "parallel::parLapply", "parallel::clusterApply",
                 "mclapply", "makeCluster", "parLapply", "clusterApply"), only = "pm_perm_mapper",
       why = "parallel work gives the same numbers for any 'ncore': pm_perm_map(), pm_perm_mapper()"),
  list(calls = c("$Cinv", "$CinvFull"), only = character(0),
       why = "dwreml's Cinv is a partial inverse and CinvFull crashes R: pm_dw_eval()"),
  list(calls = c("mmrm::fit_single_optimizer", "mmrm::refit_multiple_optimizers"), only = "pm_mm_refit",
       why = "refits of mmrm fits keep the rows, weights and covariance of the fit: pm_mm_refit() (R/mmrm-parts.R)"),
  list(calls = "$tmb_object", only = c("pm_mm_cov", "pm_mm_theta_vcov"),
       why = "tmb_object$fn() and $gr() change the fit (its normalized residuals): pm_mm_cov(), pm_mm_theta_vcov()"),
  list(calls = c("lme4::getReCovs", "$reCovs", "\"getReCovs\"", "\"reCovs\""), only = c("pm_mer_cov", "pm_mer_inside"),
       why = "the structure of lme4's terms is read by pm_mer_cov()"),
  list(calls = c("lmerTest::lmer", "pbkrtest::KRmodcomp", "pbkrtest::vcovAdj"), only = character(0),
       why = "Kenward-Roger and Satterthwaite are predictmeans' own (R/kr.R, R/satterthwaite.R)"))

## The calls made in a function, its formals and the functions inside it: "pkg::f", "f" (not when f is defined or an
## argument there), "$name" and "\"text\"".
calls_in <- function(f) {
  out <- character(0)
  own <- character(0)
  walk <- function(e) {
    if (missing(e) || is.null(e)) return(invisible())
    if (is.function(e)) {
      own <<- c(own, names(formals(e)))
      walk(formals(e))
      return(walk(body(e)))
    }
    if (is.character(e)) out <<- c(out, paste0("\"", e, "\""))
    if (is.call(e)) {
      h <- e[[1]]
      if (is.name(h)) {
        h <- as.character(h)
        if (h %in% c("::", ":::")) {
          out <<- c(out, paste0(as.character(e[[2]]), "::", as.character(e[[3]])))
          return(invisible())
        }
        if (h %in% c("<-", "=") && is.name(e[[2]])) own <<- c(own, as.character(e[[2]]))
        if (h == "function") own <<- c(own, names(e[[2]]))
        if (h %in% c("$", "@")) {
          out <<- c(out, paste0("$", as.character(e[[3]])[1]))
          return(walk(e[[2]]))
        }
        out <<- c(out, h)
      }
    }
    if (is.call(e) || is.pairlist(e) || is.expression(e)) for (i in seq_along(e)) {
      if (!identical(e[[i]], quote(expr = ))) walk(e[[i]])
    }
  }
  walk(f)
  setdiff(unique(out), own)
}

## What breaks the rules in 'funs' (a named list of the functions' calls); 'complete': also entries of 'only' that are
## out of date. A rule's "pkg::f" is that form only, its "f" also any "pkg::f".
code_breaks <- function(funs, rules = code_rules, complete = TRUE) {
  bad <- character(0)
  for (r in rules) {
    used <- lapply(funs, function(v) v[v %in% r$calls | sub("^[a-zA-Z0-9.]+::", "", v) %in% r$calls])
    who <- names(funs)[lengths(used) > 0]
    for (f in setdiff(who, r$only)) bad <- c(bad, paste0(f, "() calls ", toString(used[[f]]), ": ", r$why))
    for (f in intersect(who, r$only)) if (!all(r$needs %in% funs[[f]])) {
      bad <- c(bad, paste0(f, "() does not use ", r$needs, "(): ", r$why))
    }
    if (complete) for (f in setdiff(r$only, who)) bad <- c(bad, paste0("out of date in code_rules: ", f, "()"))
  }
  bad
}

test_that("no function goes around a rule that has one place in the code", {
  skip_on_cran()
  ns <- asNamespace("predictmeans")
  nm <- ls(ns, all.names = TRUE)
  funs <- lapply(stats::setNames(nm, nm), function(n) get(n, ns))
  funs <- lapply(Filter(is.function, funs), calls_in)
  expect_gt(length(funs), 1000)
  expect_identical(paste(code_breaks(funs), collapse = "\n"), "")
})

test_that("every method of an exported generic is registered", {
  # '@exportS3Method NULL' is for internal generics only: R CMD check --as-cran gives a NOTE for the others
  ns <- asNamespace("predictmeans")
  own <- Filter(function(f) is.function(ns[[f]]) && isTRUE(as.logical(utils::isS3stdGeneric(ns[[f]]))),
                getNamespaceExports(ns))
  funs <- Filter(function(f) is.function(ns[[f]]), ls(ns, all.names = TRUE))
  known <- ls(ns[[".__S3MethodsTable__."]], all.names = TRUE)
  expect_true("pm_vcov" %in% own)
  missed <- unlist(lapply(own, function(g) setdiff(funs[startsWith(funs, paste0(g, "."))], known)))
  expect_identical(as.character(missed), character(0))
})

test_that("lme4's own working weights are not read: pm_glmer_resvar()", {
  ns <- asNamespace("predictmeans")
  funs <- Filter(function(f) is.function(ns[[f]]), ls(ns, all.names = TRUE))
  bad <- Filter(function(f) any(grepl("sqrtWrkWt", deparse(body(ns[[f]])), fixed = TRUE)), funs)
  expect_identical(bad, character(0))
})

test_that("no covariance is inverted only to be factored: pm_inv_chol()", {
  ns <- asNamespace("predictmeans")
  funs <- Filter(function(f) is.function(ns[[f]]), ls(ns, all.names = TRUE))
  code <- function(f) gsub("[[:space:]]", "", paste(deparse(body(ns[[f]])), collapse = ""))
  bad <- Filter(function(f) grepl("chol\\((base::)?solve\\(", code(f)), funs)
  expect_identical(bad, character(0))
})

test_that("the check of the rules sees a call that goes around one", {
  planted <- list(
    a = function(x) lapply(x, function(z) lme4::refit(z, 1)),
    b = function(fr, X, rt) lme4::mkLmerDevfun(fr, X, rt),
    c = function(p, adj = stats::p.adjust(p)) adj,
    d = function(m) if (TRUE) m$Cinv,
    e = function(m) do.call(lme4::mkGlmerDevfun, m),
    f = function(g) getExportedValue("lme4", "getReCovs")(g))
  found <- code_breaks(lapply(planted, calls_in), complete = FALSE)
  for (n in names(planted)) expect_true(any(startsWith(found, paste0(n, "()"))), label = n)
  # an allowed function that forgets the copy
  r <- code_breaks(list(pm_lmm_devfun = calls_in(planted$b)), complete = FALSE)
  expect_match(r, "does not use pm_own_X")
  # the function's own 'simulate' or 'refit' is not the other package's
  fine <- list(g = function(m, simulate) simulate(m), h = function(m) { refit <- pm_refit; refit(m) })
  expect_identical(code_breaks(lapply(fine, calls_in), complete = FALSE), character(0))
})

test_that("lme4's C++ objects made by the package hold an X that R cannot move, on any R version", {
  skip_on_cran()
  # (R moves the data of a matrix held as a wrapper: seen in R 4.4 only, but the form is the same in every version)
  movable <- function(X) grepl("wrapper", utils::capture.output(.Internal(inspect(X)))[1])
  set.seed(1)
  d <- expand.grid(r = 1:8, t = 1:10)
  d$A <- gl(2, 1, 80)
  d$g <- factor(d$r)
  d$x <- runif(80)
  d$y <- sin(6 * d$x) + rnorm(80) + rnorm(8)[d$g]
  d$z <- rpois(80, 3)
  l <- quiet(lme4::lmer(y ~ A + t + (1 | g), d))
  g <- quiet(lme4::glmer(z ~ A + (1 | g), d, family = poisson))
  s <- quiet(semireg(y ~ A + t + s(x) + (1 | g), data = d))$semer
  p <- quiet(semireg(z ~ A + s(x) + (1 | g), data = d, family = poisson))$semer
  u <- pm_mer_unscale(quiet(lme4::lmer(y ~ A + t + (1 | g), transform(d, t = 1e6 * t),
                                       control = lme4::lmerControl(check.scaleX = "warn+rescale"))))
  X <- list(semireg = s@pp$X, semireg_devfun = environment(s@semireg_info$devfun)$pp$X, semireg_poisson = p@pp$X,
            lmm = environment(pm_lmm_devfun(l))$pp$X, glmm = environment(pm_glmm_devfun(g))$pp$X, unscaled = u@pp$X)
  expect_identical(vapply(X, movable, NA), vapply(X, function(x) FALSE, NA))
})
