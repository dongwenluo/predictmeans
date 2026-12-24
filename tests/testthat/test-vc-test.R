## The engine of the tests of variance components (R/vc-test.R, step 1):
## each varcomp() row's hypothesis, its refit and the likelihood ratio
## statistic, checked against the reduced models fitted by hand (and
## lmerTest::ranova() where it applies).

ll <- function(m) as.numeric(logLik(m))
sleep <- function() {
  data(sleepstudy, package = "lme4", envir = environment())
  sleepstudy$g <- factor(rep(1:6, length.out = nrow(sleepstudy)))
  sleepstudy$tf <- factor(sleepstudy$Days)
  sleepstudy
}

test_that("lmer: drop a term, reduce (x | g) to (1 | g), covariance 0; rows as varcomp()", {
  d <- sleep()
  m <- quiet(lme4::lmer(Reaction ~ Days + (Days | Subject) + (1 | g), d))
  tt <- quiet(pm_vc_test(m))
  expect_setequal(tt$row, rownames(varcomp(m, ci = FALSE)))
  lr <- stats::setNames(tt$LRT, tt$row)
  expect_equal(lr[["Subject.(Intercept)"]], 2*(ll(m) - ll(quiet(lme4::lmer(Reaction ~ Days + (1 | g), d)))), tolerance = 1e-6)
  expect_equal(lr[["Subject.Days"]], 2*(ll(m) - ll(quiet(lme4::lmer(Reaction ~ Days + (1 | Subject) + (1 | g), d)))),
               tolerance = 1e-6)
  expect_equal(lr[["Subject.Days.(Intercept)"]],
               2*(ll(m) - ll(quiet(lme4::lmer(Reaction ~ Days + (Days || Subject) + (1 | g), d)))), tolerance = 1e-4)
  expect_equal(lr[["g.(Intercept)"]], 2*(ll(m) - ll(quiet(lme4::lmer(Reaction ~ Days + (Days | Subject), d)))),
               tolerance = 1e-6)
  kind <- stats::setNames(tt$kind, tt$row)
  expect_equal(unname(kind[c("Subject.(Intercept)", "Subject.Days", "Subject.Days.(Intercept)", "g.(Intercept)",
                             "residual")]), c("drop_term", "reduce", "zero_cov", "drop", "none"))
  skip_if_not_installed("lmerTest")
  rt <- lmerTest::ranova(lmerTest::as_lmerModLmerTest(m))
  expect_equal(lr[["Subject.Days"]], rt$LRT[2], tolerance = 1e-6)
})

test_that("glmer: dropping the only random term refits a glm; nested terms (1 | Block/Variety)", {
  data(cbpp, package = "lme4", envir = environment())
  g1 <- quiet(lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial, data = cbpp))
  tt <- quiet(pm_vc_test(g1))
  expect_equal(tt$row, "herd.(Intercept)")       # no residual row for a binomial model
  expect_equal(tt$LRT, 2*(ll(g1) - ll(glm(cbind(incidence, size - incidence) ~ period, binomial, cbpp))),
               tolerance = 1e-6)
  data(Oats, package = "nlme", envir = environment())
  Oats <- as.data.frame(Oats)
  o1 <- quiet(lme4::lmer(yield ~ Variety*factor(nitro) + (1 | Block/Variety), Oats))
  to <- quiet(pm_vc_test(o1))
  lr <- stats::setNames(to$LRT, to$row)
  expect_equal(lr[["Block.(Intercept)"]],
               2*(ll(o1) - ll(quiet(lme4::lmer(yield ~ Variety*factor(nitro) + (1 | Variety:Block), Oats)))), tolerance = 1e-6)
  expect_equal(lr[["Variety:Block.(Intercept)"]],
               2*(ll(o1) - ll(quiet(lme4::lmer(yield ~ Variety*factor(nitro) + (1 | Block), Oats)))), tolerance = 1e-6)
})

test_that("glmmTMB: unstructured terms, ar1() correlation; residual ar1 (dispformula = ~0) variances not tested", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- sleep()
  obj <- function(m) m$fit$objective
  t1 <- quiet(glmmTMB::glmmTMB(Reaction ~ Days + (Days | Subject) + (1 | g), d))
  tt <- quiet(pm_vc_test(t1))
  lr <- stats::setNames(tt$LRT, tt$row)
  expect_equal(lr[["Subject.Days"]], 2*(obj(quiet(glmmTMB::glmmTMB(Reaction ~ Days + (1 | Subject) + (1 | g), d))) - obj(t1)),
               tolerance = 1e-5)
  expect_equal(lr[["Subject.Days.(Intercept)"]],
               2*(obj(quiet(glmmTMB::glmmTMB(Reaction ~ Days + diag(Days | Subject) + (1 | g), d))) - obj(t1)), tolerance = 1e-4)
  t2 <- quiet(glmmTMB::glmmTMB(Reaction ~ Days + ar1(tf + 0 | Subject), dispformula = ~0, data = d))
  ta <- quiet(pm_vc_test(t2))
  k <- stats::setNames(ta$kind, ta$row)
  expect_equal(unname(k[c("Subject.var", "cor.Subject")]), c("none", "zero_cor"))
  expect_equal(ta$LRT[ta$row == "cor.Subject"],
               2*(obj(quiet(glmmTMB::glmmTMB(Reaction ~ Days + homdiag(tf + 0 | Subject), dispformula = ~0, data = d))) - obj(t2)),
               tolerance = 1e-5)
})

test_that("semireg: smooth blocks as anova(), other random terms by refit; semireg_tmb with ar1()", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- sleep()
  s1 <- quiet(semireg(Reaction ~ s(Days, bs = "os", k = 4) + (Days | Subject), data = d))
  tt <- quiet(pm_vc_test(s1))
  lr <- stats::setNames(tt$LRT, tt$row)
  sm <- anova(s1)$smooth
  expect_equal(lr[["s_Days.(Intercept)"]], sm$LRT[sm$term == "s_Days"], tolerance = 1e-6)
  red <- quiet(pm_sr_refit(s1, random = "(1 | Subject)"))
  expect_equal(lr[["Subject.Days"]], 2*(ll(s1$semer) - ll(red)), tolerance = 1e-6)
  expect_equal(tt$kind[tt$row == "Subject.Days"], "reduce")
  s2 <- quiet(semireg_tmb(Reaction ~ s(Days, bs = "os", k = 4) + ar1(tf + 0 | Subject), dispformula = ~0, data = d))
  t2 <- quiet(pm_vc_test(s2))
  expect_true(all(c("cor.Subject", "s_Days.(Intercept)") %in% t2$row))
  expect_true(is.finite(t2$LRT[t2$row == "cor.Subject"]))
  expect_error(pm_vc_test(lm(Reaction ~ Days, d)), "lmer, glmer, glmmTMB and semireg")
})

test_that("likelihood ratio statistics equal SAS PROC MIXED / GLIMMIX and Genstat REML (real runs, 2026-11-17)", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  # dev/sas/sas-results-2026-11-17-vctest.txt (pm-reference-vctest.sas),
  # dev/genstat/genstat-results-2026-11-17-run4.txt (pm-reference-4.gen):
  # differences of -2 (restricted) log-likelihoods of full and reduced fits
  data(Orthodont, package = "nlme", envir = environment())
  O <- as.data.frame(Orthodont)
  O$occ <- factor(O$age)
  O$agec <- O$age - 11                       # Genstat centres covariates
  lr <- function(m) { t <- quiet(pm_vc_test(m)); stats::setNames(t$LRT, t$row) }
  a <- lr(quiet(lme4::lmer(distance ~ age + (age | Subject), O)))
  expect_equal(a[["Subject.(Intercept)"]], 509.16949644 - 442.63668588, tolerance = 1e-6)
  expect_equal(a[["Subject.age"]], 447.00251560 - 442.63668588, tolerance = 1e-6)
  expect_equal(a[["Subject.age.(Intercept)"]], 443.31458017 - 442.63668588, tolerance = 1e-5)
  data(Oats, package = "nlme", envir = environment())
  Oa <- as.data.frame(Oats)
  Oa$N <- factor(Oa$nitro)
  b <- lr(quiet(lme4::lmer(yield ~ Variety*N + (1 | Block/Variety), Oa)))
  expect_equal(b[["Variety:Block.(Intercept)"]], 536.68996670 - 529.02850701, tolerance = 1e-6)
  expect_equal(b[["Block.(Intercept)"]], 534.00671108 - 529.02850701, tolerance = 1e-6)
  expect_equal(b[["Variety:Block.(Intercept)"]], 426.42 - 418.76, tolerance = 2e-3)   # Genstat, 2 decimals
  data(cbpp, package = "lme4", envir = environment())
  g <- lr(quiet(lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial, data = cbpp)))
  expect_equal(g[["herd.(Intercept)"]], 2*99.029199489 - 184.05256373, tolerance = 1e-4)   # Laplace, GLIMMIX
  # random intercept + AR(1) residuals; the AR(1) correlation 0
  ar <- lr(quiet(glmmTMB::glmmTMB(distance ~ age + (1 | Subject) + ar1(occ + 0 | Subject), dispformula = ~0, data = O,
                              REML = TRUE)))
  expect_equal(ar[["cor.Subject.1"]], 447.00251560 - 446.92550572, tolerance = 1e-4)
  # Genstat: intercept + uncorrelated slope of centred age; the slope variance 0
  gs <- lr(quiet(lme4::lmer(distance ~ age + (1 | Subject) + (0 + agec | Subject), O)))
  expect_equal(gs[["Subject.agec"]], 252.19 - 250.17, tolerance = 5e-3)
})

test_that("p-values: mixtures equal SAS GLIMMIX COVTEST; the exact restricted LRT has the known mass at 0", {
  skip_on_cran()
  # dev/sas/sas-results-2026-11-17-vctest.txt (4 decimals)
  data(Orthodont, package = "nlme", envir = environment())
  O <- as.data.frame(Orthodont)
  a <- quiet(pm_vc_test(lme4::lmer(distance ~ age + (age | Subject), O)))
  pa <- stats::setNames(a$p.value, a$row)
  expect_equal(pa[["Subject.age"]], 0.0747, tolerance = 6e-5/0.0747)          # 0.5 chi2(1) + 0.5 chi2(2)
  expect_equal(a$test[a$row == "Subject.age"], "0.5 chi2(1) + 0.5 chi2(2)")
  expect_equal(a$test[a$row == "Subject.(Intercept)"], "chi2(3), conservative")
  data(Oats, package = "nlme", envir = environment())
  Oa <- as.data.frame(Oats)
  Oa$N <- factor(Oa$nitro)
  m <- quiet(lme4::lmer(yield ~ Variety*N + (1 | Block/Variety), Oa))
  b <- quiet(pm_vc_test(m, method = "mixture"))
  pb <- stats::setNames(b$p.value, b$row)
  expect_equal(pb[["Block.(Intercept)"]], 0.0128, tolerance = 6e-5/0.0128)
  expect_equal(pb[["Variety:Block.(Intercept)"]], 0.0028, tolerance = 6e-5/0.0028)
  # with two random effects the default is the mixture (the exact distribution is exact only for one)
  expect_equal(quiet(pm_vc_test(m))$p.value, b$p.value)
  # one random effect: the exact restricted LRT, reproducible (fixed seed)
  m1 <- quiet(lme4::lmer(yield ~ Variety*N + (1 | Block), Oa))
  e1 <- quiet(pm_vc_test(m1))
  e2 <- quiet(pm_vc_test(m1))
  expect_identical(e1$p.value, e2$p.value)
  expect_match(e1$test[1], "exact restricted LRT")
  expect_true(e1$p.value[1] > 0 && e1$p.value[1] < 1)
  # balanced one-way design: P(RLRT = 0) = P(F(K - 1, K(J - 1)) < 1) under the null
  K <- 10; J <- 5
  Z <- stats::model.matrix(~ g - 1, data.frame(g = factor(rep(1:K, each = J))))
  null <- pm_rlrt_null(matrix(1, K*J, 1), Z, nsim = 20000)
  expect_equal(mean(null < 1e-8), stats::pf(1, K - 1, K*(J - 1)), tolerance = 4*sqrt(0.25/20000)/0.54)
  # GLMMs: the mixture
  data(cbpp, package = "lme4", envir = environment())
  g <- quiet(pm_vc_test(lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial, data = cbpp)))
  expect_equal(g$test, "0.5 chi2(0) + 0.5 chi2(1)")
  expect_lt(g$p.value, 1e-4)
})

test_that("varcomp(test = TRUE): LRT and p.value by row, hypotheses printed, one warning with guidance", {
  skip_if_not_installed("glmmTMB")
  data(Orthodont, package = "nlme", envir = environment())
  O <- as.data.frame(Orthodont)
  m <- quiet(lme4::lmer(distance ~ age + (age | Subject), O))
  v <- quiet(varcomp(m, test = TRUE))
  tt <- quiet(pm_vc_test(m))
  expect_s3_class(v, "pm_varcomp")
  expect_equal(v$p.value, signif(tt$p.value[match(rownames(v), tt$row)], 4))
  expect_true(is.na(v["residual", "p.value"]))
  expect_equal(attr(v, "tests")$row, rownames(v)[rownames(v) %in% tt$row])
  out <- capture.output(print(v))
  expect_true(any(grepl("(age | Subject) -> (1 | Subject); 0.5 chi2(1) + 0.5 chi2(2)", out, fixed = TRUE)))
  # without test = TRUE the table is as before
  expect_false("p.value" %in% names(quiet(varcomp(m))))
  # few levels: a warning that names the row and how to check
  set.seed(1)
  d <- expand.grid(g = factor(1:4), r = 1:6)
  d$y <- rbinom(nrow(d), 1, 0.4)
  g <- quiet(lme4::glmer(y ~ 1 + (1 | g), family = binomial, data = d))
  expect_warning(varcomp(g, test = TRUE), "g.\\(Intercept\\) \\(4 levels.*bootstrap")
  # classes without random effects: the table without tests, and a message
  expect_message(r <- varcomp(lm(distance ~ age, O), test = TRUE), "lmer, glmer, glmmTMB and semireg")
  expect_false("p.value" %in% names(r))
})

test_that("anova() of a semireg fit uses the same tests as varcomp(test = TRUE); one smooth: exact", {
  set.seed(2)
  d <- data.frame(x = runif(80))
  d$y <- sin(3*d$x) + rnorm(80, 0, 0.3)
  d$g <- gl(8, 10)
  fit <- quiet(semireg(y ~ s(x, bs = "os", k = 8) + (1 | g), data = d))
  a <- anova(fit)$smooth
  v <- quiet(varcomp(fit, test = TRUE))
  expect_equal(signif(a$p.value, 4), v["s_x.(Intercept)", "p.value"])
  expect_equal(a$test, "0.5 chi2(0) + 0.5 chi2(1)")       # with (1 | g): the mixture
  one <- quiet(semireg(y ~ s(x, bs = "os", k = 8), data = d))
  expect_match(anova(one)$smooth$test, "exact restricted LRT")
})

test_that("parametric bootstrap: reproducible, the same with several cores, near the asymptotic p-values", {
  skip_on_cran()                           # some 20 s of refits
  data(Oats, package = "nlme", envir = environment())
  Oa <- as.data.frame(Oats)
  Oa$N <- factor(Oa$nitro)
  m <- quiet(lme4::lmer(yield ~ Variety*N + (1 | Block/Variety), Oa))
  b1 <- quiet(pm_vc_test(m, method = "bootstrap", nboot = 99))
  b2 <- quiet(pm_vc_test(m, method = "bootstrap", nboot = 99))
  expect_identical(b1$p.value, b2$p.value)
  expect_match(b1$test[b1$kind == "drop"], "parametric bootstrap")
  expect_true(all(b1$p.value[b1$kind == "drop"] >= 1/100 & b1$p.value[b1$kind == "drop"] <= 1))
  if (.Platform$OS.type != "windows") {
    expect_identical(quiet(pm_vc_test(m, method = "bootstrap", nboot = 99, ncore = 2))$p.value, b1$p.value)
  }
  # a clearly non-significant row stops early (20 exceedances)
  set.seed(3)
  d <- expand.grid(a = factor(1:8), b = factor(1:6), r = 1:2)
  d$y <- rnorm(8, 0, 0.7)[d$a] + rnorm(nrow(d))
  f <- quiet(lme4::lmer(y ~ 1 + (1 | a) + (1 | b), d))
  bt <- quiet(pm_vc_test(f, rows = "b.(Intercept)", method = "bootstrap", nboot = 999))
  expect_match(bt$test, "stopped early")
  expect_gt(bt$p.value, 0.05)
  # glm null (the only random term dropped), binomial with trials > 1
  data(cbpp, package = "lme4", envir = environment())
  g <- quiet(lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial, data = cbpp))
  bg <- quiet(pm_vc_test(g, method = "bootstrap", nboot = 49))
  expect_equal(bg$p.value, 1/50)          # LRT 14: no simulated statistic reaches it
  # varcomp() passes it on, without the few-levels warning
  v <- quiet(varcomp(m, test = TRUE, test_method = "bootstrap", nboot = 49))
  tv <- attr(v, "tests")$test
  expect_true(all(grepl("parametric bootstrap", tv[!is.na(tv)])))
})

## Outside review 2026-12-21, item 7: failed draws, the label, and the count of draws.
test_that("parametric bootstrap: no valid draw gives no p-value; the label counts failed draws", {
  data("sleepstudy", package = "lme4", envir = environment())
  m <- quiet(lme4::lmer(Reaction ~ Days + (1 | Subject), sleepstudy))
  # the workers are replaced by a map in which the draws listed in 'fail' give no statistic
  fail_map <- function(fail) function(ncore = 1, packages = character(), n = Inf)
    list(map = function(X, FUN) lapply(X, function(i) if (fail(i)) NULL else FUN(i)),
         stop = function() invisible(NULL), ncore = 1L)
  local_mocked_bindings(pm_perm_mapper = fail_map(function(i) TRUE))
  b0 <- quiet(pm_vc_test(m, method = "bootstrap", nboot = 30))[1, ]              # (row 2: the residual, not tested)
  expect_true(is.na(b0$p.value))                                   # never (0 + 1)/(0 + 1) = 1
  expect_identical(b0$test, "parametric bootstrap (0 draws, 30 failed)")
  expect_match(b0$note, "all 30 bootstrap refits failed")
  expect_warning(varcomp(m, test = TRUE, test_method = "bootstrap", nboot = 30), "all 30 bootstrap refits failed")
  # half the draws fail: no "stopped early" (the stopping rule did not stop it; LRT far beyond every draw)
  local_mocked_bindings(pm_perm_mapper = fail_map(function(i) i %% 2 == 0))
  b1 <- quiet(pm_vc_test(m, method = "bootstrap", nboot = 30))[1, ]
  expect_identical(b1$test, "parametric bootstrap (15 draws, 15 failed)")
  expect_equal(b1$p.value, 1/16)
  # the number of draws: a positive whole number
  expect_error(varcomp(m, test = TRUE, test_method = "bootstrap", nboot = 0), "'nboot' must be a positive whole number")
  expect_error(varcomp(m, test = TRUE, test_method = "bootstrap", nboot = 2.5), "not 2.5")
  expect_error(varcomp(m, test = TRUE, nsim = NA), "'nsim' must be")
  fm <- lm(Reaction ~ Days, sleepstudy)
  expect_error(permmodels(fm, nperm = 2.5), "'nperm' must be a positive whole number")
  expect_error(bootmodels(fm, nsim = 0), "'nsim' must be")
  expect_error(permindex(sleepstudy, nsim = -1), "'nsim' must be")
  expect_error(heritability(m, "Subject", nboot = -1), "'nboot' must be a whole number >= 0")
})

test_that("varcomp() parametric bootstrap: the same p-values for any ncore, on every platform (pm_perm_mapper())", {
  skip_on_cran()
  set.seed(4419)
  d <- data.frame(g = gl(15, 8), h = gl(30, 4))
  d$y <- rpois(120, exp(0.5 + rnorm(15, sd = 0.3)[d$g] + rnorm(30, sd = 0.2)[d$h]))
  m <- lme4::glmer(y ~ 1 + (1 | g) + (1 | h), family = poisson, data = d)
  v1 <- varcomp(m, test = TRUE, test_method = "bootstrap", nboot = 99, ncore = 1)
  v2 <- varcomp(m, test = TRUE, test_method = "bootstrap", nboot = 99, ncore = 2)
  expect_identical(v1, v2)
  expect_true(all(!is.na(v1$p.value)))
})

test_that("pm_perm_mapper(): one set of workers for several calls; errors become NULL", {
  mp <- predictmeans:::pm_perm_mapper(2, n = 4)
  on.exit(mp$stop())
  expect_equal(unlist(mp$map(1:4, function(i) i^2)), (1:4)^2)
  expect_equal(unlist(mp$map(5:6, function(i) i + 1)), 6:7)
  res <- mp$map(1:3, function(i) if (i == 2) stop("no") else i)
  expect_null(res[[2]])
  expect_identical(predictmeans:::pm_perm_mapper(1)$ncore, 1L)
})

test_that("pm_perm_mapper() on Windows: a package the workers cannot load stops clearly, workers stopped", {
  skip_on_cran()
  # the socket-cluster branch, run here by pretending to be Windows
  mapper <- predictmeans:::pm_perm_mapper
  env <- new.env(parent = environment(mapper))
  env$.Platform <- replace(.Platform, "OS.type", "windows")
  environment(mapper) <- env
  n0 <- nrow(showConnections())
  expect_error(mapper(2, packages = "notapkg.pm", n = 3), "could not load package 'notapkg.pm'.*ncore = 1")
  expect_identical(nrow(showConnections()), n0)
  mp <- mapper(2, packages = "stats", n = 3)
  expect_equal(unlist(mp$map(1:3, function(i) i * 2)), c(2, 4, 6))
  mp$stop()
  expect_identical(nrow(showConnections()), n0)
  expect_identical(mapper(8, n = 1)$ncore, 1L)          # never more workers than tasks
})
