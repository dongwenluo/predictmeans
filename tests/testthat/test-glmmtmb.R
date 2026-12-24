# glmmTMB >= 1.1.12 stopped storing Lambdat, Lind and lower in its
# random-effect terms and renamed the dispersion parameter (betad ->
# betadisp). These tests cover the code that handles both versions.

test_that("r2_pct(R2_model()) on a gaussian glmmTMB fit equals the lmer result", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  f <- yield ~ nitro + Variety + (1 | Block/Variety)
  r_lmer <- r2_pct(R2_model(lme4::lmer(f, data = Oats)))
  # gaussian glmmTMB has a dispersion parameter (betad / betadisp)
  r_tmb <- r2_pct(R2_model(glmmTMB::glmmTMB(f, data = Oats, REML = TRUE)))
  pct <- function(x) as.numeric(sub("%", "", x))
  expect_equal(pct(r_tmb[1:3]), pct(r_lmer[1:3]), tolerance = 0.01)
})

test_that("glmmTMB random-effect covariance from VarCorr(): equals lmer's; blocks in the order of Z", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  # a correlated term, not singular, so both fits reach the same optimum
  f <- Reaction ~ Days + (Days | Subject)
  m1 <- lme4::lmer(f, data = lme4::sleepstudy, REML = FALSE)
  m2 <- glmmTMB::glmmTMB(f, data = lme4::sleepstudy, REML = FALSE)
  G1 <- sigma(m1)^2 * as.matrix(Matrix::tcrossprod(lme4::getME(m1, "Lambda")))
  G2 <- sigma(m2)^2 * as.matrix(Matrix::tcrossprod(predictmeans:::pm_tmb_lambda(m2)))
  expect_equal(G2, G1, tolerance = 2e-3, ignore_attr = TRUE)
  # two terms: each term's block of G is its VarCorr() matrix, at its columns
  # of Z, and the terms do not covary (checked against glmmTMB itself, as
  # lmer and glmmTMB versions can disagree on this nearly singular fit)
  m3 <- suppressWarnings(glmmTMB::glmmTMB(Reaction ~ Days + (Days | Subject) + (1 | Days), data = lme4::sleepstudy))
  re <- predictmeans:::pm_re_terms(m3)
  G3 <- sigma(m3)^2 * as.matrix(Matrix::tcrossprod(predictmeans:::pm_tmb_lambda(m3, re)))
  expect_identical(ncol(G3), ncol(lme4::getME(m3, "Z")))
  vc <- glmmTMB::VarCorr(m3)$cond
  for (j in seq_along(re)) {
    nc <- length(re[[j]]$comps)
    lev1 <- re[[j]]$cols[seq_len(nc)]
    expect_equal(G3[lev1, lev1], as.matrix(vc[[j]]), tolerance = 1e-8, ignore_attr = TRUE)
  }
  expect_true(all(G3[re[[1]]$cols, re[[2]]$cols] == 0))
  # a singular covariance (zero variance) gives a factor instead of an error
  expect_equal(predictmeans:::pm_chol_lower(matrix(c(4, 2, 2, 1), 2)), matrix(c(2, 1, 0, 0), 2))
})

test_that("r2_pct(R2_model()): glmmTMB with correlated terms equals lmer; components split by column", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  pct <- function(x) as.numeric(sub("%", "", x))
  f <- Reaction ~ Days + (Days | Subject)
  m1 <- lme4::lmer(f, data = lme4::sleepstudy, REML = FALSE)
  m2 <- glmmTMB::glmmTMB(f, data = lme4::sleepstudy, REML = FALSE)
  invisible(capture.output(r1 <- r2_pct(R2_model(m1)), r2 <- r2_pct(R2_model(m2))))
  expect_identical(names(r1), c("Total", "Fixed", "Random", "Subject", "Subject.Days"))
  expect_identical(names(r2), names(r1))
  expect_equal(pct(r2), pct(r1), tolerance = 1e-3)
  # components by hand: sigma_k^2 tr(Z_k' P Z_k), plus the covariance part,
  # make up the random-effect total
  d <- lme4::sleepstudy
  n <- nrow(d)
  P <- diag(n) - 1/n
  Zi <- model.matrix(~ 0 + Subject, d)
  Zs <- Zi * d$Days
  v <- as.matrix(lme4::VarCorr(m1)$Subject)
  parts <- c(v[1, 1] * sum(diag(t(Zi) %*% P %*% Zi)), v[2, 2] * sum(diag(t(Zs) %*% P %*% Zs)),
             2 * v[1, 2] * sum(diag(t(Zi) %*% P %*% Zs)))
  expect_equal(pct(r1[4:5]) / pct(r1[3]), parts[1:2] / sum(parts), tolerance = 1e-3)
})

test_that("r2_pct(R2_model()): glmmTMB with zero-inflation random effects or aliased columns", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(1)
  d <- data.frame(g = factor(rep(1:10, each = 20)), x = rnorm(200))
  d$y <- rpois(200, exp(0.5 + 0.3 * d$x + rnorm(10)[d$g])) * rbinom(200, 1, 0.8)
  m <- glmmTMB::glmmTMB(y ~ x + (1 | g), ziformula = ~ (1 | g), family = poisson, data = d)
  invisible(capture.output(r <- r2_pct(R2_model(m))))
  expect_true(all(is.finite(as.numeric(sub("%", "", r)))))
  # B is a copy of A: glmmTMB drops its columns; same R2 as without B
  set.seed(1)
  da <- data.frame(g = factor(rep(1:6, each = 8)), A = factor(rep(1:4, 12)))
  da$y <- rnorm(48) + rnorm(6)[da$g]
  da$B <- da$A
  ma <- suppressMessages(glmmTMB::glmmTMB(y ~ A + B + (1 | g), data = da))
  m0 <- glmmTMB::glmmTMB(y ~ A + (1 | g), data = da)
  invisible(capture.output(ra <- r2_pct(R2_model(ma)), r0 <- r2_pct(R2_model(m0))))
  expect_identical(ra, r0)
})

test_that("semireg_tmb() with predict_info and semipred() run, with r2_pct(R2_model())", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  skip_if_not_installed("HRW")
  data(WarsawApts, package = "HRW", envir = environment())
  W <- WarsawApts
  W$district <- factor(W$district)
  fit <- suppressWarnings(semireg_tmb(areaPerMzloty ~ s(construction.date, bs = "os", k = 25), data = W))
  sp <- semipred(fit, covariate = "construction.date")$pred_df
  expect_true(all(is.finite(sp$SE)) && all(sp$SE > 0))
  r2 <- r2_pct(R2_model(fit$semer))
  expect_true(all(is.finite(as.numeric(sub("%", "", r2)))))
  # with a correlated random term as well
  W$surf <- as.numeric(scale(W$surface))
  fit2 <- suppressWarnings(semireg_tmb(areaPerMzloty ~ s(construction.date, bs = "os", k = 10) + surf +
                                         (surf | district), data = W))
  sp2 <- semipred(fit2, covariate = "construction.date")$pred_df
  expect_true(all(is.finite(sp2$SE)) && all(sp2$SE > 0))
})

test_that("varcomp() for glmmTMB: lmer's variances and SEs, Wald CIs, fit left as it was", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  f <- Reaction ~ Days + (Days | Subject)
  m1 <- lme4::lmer(f, data = lme4::sleepstudy)
  m2 <- glmmTMB::glmmTMB(f, data = lme4::sleepstudy, REML = TRUE)
  v1 <- suppressMessages(varcomp(m1))
  v2 <- varcomp(m2)
  expect_identical(rownames(v2), rownames(v1))
  expect_equal(v2[, "vcov"], v1[, "vcov"], tolerance = 1e-4)
  expect_equal(v2[, "SE"], v1[, "SE"], tolerance = 1e-3)
  # variances, with ci_method = "Wald": glmmTMB's Wald CIs for the SDs, squared
  ci_sd <- confint(m2, parm = "theta_")[1:2, 1:2]
  v3 <- varcomp(m2, ci_method = "Wald")
  expect_equal(unname(as.matrix(v3[c(1, 3), 3:4])), unname(ci_sd^2), tolerance = 1e-4)
  expect_true(all(v2[, 3] < v2[, "vcov"] & v2[, "vcov"] < v2[, 4]))
  # the fitted model is unchanged
  expect_equal(as.numeric(glmmTMB::VarCorr(m2)$cond$Subject[1, 1]), v2[1, "vcov"], tolerance = 1e-6)
  expect_identical(colnames(varcomp(m2, ci = FALSE)), c("vcov", "SE"))
})

test_that("zero inflation: the means are the conditional ones, said in a message and in settings", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(7)
  d <- expand.grid(trt = factor(c("a", "b")), site = factor(1:10), r = 1:10)
  d$y <- ifelse(runif(nrow(d)) < ifelse(d$trt == "a", 0.2, 0.4), 0,
                rpois(nrow(d), exp(1.5 + 0.3 * (d$trt == "b") + rnorm(10, 0, 0.3)[d$site])))
  m <- glmmTMB::glmmTMB(y ~ trt + (1 | site), ziformula = ~trt, family = poisson, data = d)
  expect_message(pm <- predictmeans(m, "trt"), "conditional \\(count\\) part")
  expect_identical(pm$settings$component, "conditional")
  nd <- data.frame(trt = factor(c("a", "b")), site = NA)
  expect_equal(pm$means$response, unname(predict(m, nd, type = "conditional", re.form = NA, allow.new.levels = TRUE)),
               tolerance = 1e-6)
  m0 <- glmmTMB::glmmTMB(y ~ trt + (1 | site), family = poisson, data = d)
  expect_true(is.na(suppressMessages(predictmeans(m0, "trt"))$settings$component))
})

test_that("mean_type = 'overall': overall means (1 - pi) mu, equal to glmmTMB and emmeans", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(7)
  d <- expand.grid(trt = factor(c("a", "b")), dose = factor(c("lo", "hi")), site = factor(1:10), r = 1:6)
  d$y <- ifelse(runif(nrow(d)) < ifelse(d$trt == "a", 0.2, 0.4), 0,
                rpois(nrow(d), exp(1.5 + 0.3 * (d$trt == "b") + 0.2 * (d$dose == "hi") + rnorm(10, 0, 0.3)[d$site])))
  m <- glmmTMB::glmmTMB(y ~ trt * dose + (1 | site), ziformula = ~trt, family = poisson, data = d)
  pm <- suppressMessages(predictmeans(m, "trt:dose", mean_type = "overall"))
  nd <- data.frame(trt = pm$means$trt, dose = pm$means$dose, site = NA)
  expect_equal(pm$means$response, unname(predict(m, nd, type = "response", re.form = NA, allow.new.levels = TRUE)),
               tolerance = 1e-8)
  expect_identical(pm$settings$component, "overall")
  p1 <- suppressMessages(predictmeans(m, "trt", mean_type = "overall", adj = "none"))
  skip_if_not_installed("emmeans")
  em <- summary(emmeans::emmeans(m, ~ trt, component = "response"))
  expect_equal(p1$means$response, em$emmean, tolerance = 1e-6)
  expect_equal(p1$means$response.std.error, em$SE, tolerance = 1e-6)
  expect_equal(p1$pairs$ratio, p1$means$response[1] / p1$means$response[2], tolerance = 1e-8)
  # without zero inflation it is ignored, with a message
  m0 <- glmmTMB::glmmTMB(y ~ trt + (1 | site), family = poisson, data = d)
  expect_message(predictmeans(m0, "trt", mean_type = "overall"), "has none")
})

test_that("semireg_tmb() with zero inflation: the covariance accounts for the extra zeros", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  # the working weights of the count part alone gave SEs 5-20% too small; the
  # covariance now equals the inverse of the (beta, b) block of TMB's joint precision
  skip_if_not_installed("TMB")
  set.seed(7)
  d <- expand.grid(x = seq(0, 10, length = 25), trt = factor(c("a", "b")), site = factor(1:6))
  mu <- exp(1 + sin(d$x / 2) / 2 + 0.3 * (d$trt == "b") + rnorm(6, 0, 0.3)[d$site])
  d$y <- ifelse(runif(nrow(d)) < 0.3, 0, rpois(nrow(d), mu))
  f <- suppressWarnings(suppressMessages(semireg_tmb(y ~ s(x, by = trt, bs = "os", k = 6) + (1 | site), ziformula = ~1,
                                                     family = poisson, data = d)))
  m <- f$semer
  nb <- length(glmmTMB::fixef(m)$cond)
  V <- pm_tmb_cond_cov(m, ncol(lme4::getME(m, "Z")))
  expect_equal(unname(as.matrix(f$CovMat)) * sigma(m)^2, unname(V), tolerance = 1e-8)
  se <- sqrt(diag(V)[seq_len(nb)])
  expect_true(all(abs(se / sqrt(diag(vcov(m)$cond)) - 1) < 0.03))
})

test_that("mean_type = 'overall' in covariatemeans() and semipred(): curves and ratios of overall means", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(7)
  d <- expand.grid(x = seq(0, 10, length = 25), trt = factor(c("a", "b")), site = factor(1:6))
  d$y <- ifelse(runif(nrow(d)) < ifelse(d$trt == "a", 0.2, 0.4), 0,
                rpois(nrow(d), exp(1 + 0.08 * d$x + 0.3 * (d$trt == "b") + rnorm(6, 0, 0.3)[d$site])))
  m <- glmmTMB::glmmTMB(y ~ trt * x + (1 | site), ziformula = ~trt, family = poisson, data = d)
  xs <- c(2, 5, 8)
  pd <- quiet(covariatemeans(m, "trt", "x", at = xs, mean_type = "overall"))$pred_df
  expect_equal(pd$Mean, unname(predict(m, data.frame(x = pd$xvar, trt = pd$trt, site = NA), type = "response",
                                       re.form = NA, allow.new.levels = TRUE)), tolerance = 1e-8)
  skip_if_not_installed("emmeans")
  em <- summary(emmeans::emmeans(m, ~ trt | x, at = list(x = xs), component = "response"))
  o <- match(paste(em$trt, em$x), paste(pd$trt, pd$xvar))
  expect_equal(pd$Mean[o] * pd$ses[o], em$SE, tolerance = 1e-6)     # SE of m = m x SE of log m
  cc <- quiet(covariatemeans(m, "trt", "x", at = xs, contr = c("b", "a"), mean_type = "overall"))$pred_df
  emc <- summary(emmeans::contrast(emmeans::emmeans(m, ~ trt | x, at = list(x = xs), component = "response"),
                                   "revpairwise"))
  expect_equal(cc$response.diff, emc$estimate, tolerance = 1e-6)
  expect_equal(cc$response.ses, emc$SE, tolerance = 1e-6)
  # semipred() on semireg_tmb(): the overall curve is (1 - pi) x the conditional one
  f <- quiet(semireg_tmb(y ~ s(x, by = trt, bs = "os", k = 6) + (1 | site), ziformula = ~trt, family = poisson, data = d))
  pc <- quiet(semipred(f, "trt", "x", at = xs, unconditional = FALSE))$pred_df
  po <- quiet(semipred(f, "trt", "x", at = xs, unconditional = FALSE, mean_type = "overall"))$pred_df
  bz <- glmmTMB::fixef(f$semer)$zi
  expect_equal(po$y, (1 - plogis(bz[1] + bz[2] * (po$trt == "b"))) * pc$y, tolerance = 1e-8)
  cr <- quiet(semipred(f, "trt", "x", at = xs, contr = c("b", "a"), unconditional = FALSE, mean_type = "overall"))$pred_df
  expect_equal(cr$ratio, po$y[po$trt == "b"] / po$y[po$trt == "a"], tolerance = 1e-8)
  expect_error(quiet(semipred(f, "trt", "x", deriv = 1, mean_type = "overall")), "not their derivatives")
})

test_that("a rank-deficient glmmTMB fit (aliased columns dropped) gives the means of the lmer ML fit", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  # an empty cell aliases one interaction coefficient; glmmTMB drops it from
  # its model matrix but fixef() reports it as NA (seen with glmmTMB 1.1.8)
  set.seed(7)
  d <- expand.grid(A = factor(1:3), B = factor(1:2), blk = factor(1:6))
  d <- d[!(d$A == "3" & d$B == "2"), ]
  d$y <- rnorm(nrow(d), 10 + as.numeric(d$A)) + rnorm(6)[d$blk]
  f <- y ~ A * B + (1 | blk)
  mt <- suppressWarnings(glmmTMB::glmmTMB(f, d))
  ml <- lmer(f, d, REML = FALSE)
  a <- suppressWarnings(suppressMessages(predictmeans(mt, "A:B", adj = "none", atvar = "A")))
  b <- suppressWarnings(suppressMessages(predictmeans(ml, "A:B", adj = "none", atvar = "A", vcov_adjust = FALSE)))
  expect_equal(a$means$estimate, b$means$estimate, tolerance = 1e-4)
  expect_length(a$means$estimate, 5)
  expect_equal(a$means$std.error, b$means$std.error, tolerance = 1e-3)
  expect_equal(a$pairs$estimate, b$pairs$estimate, tolerance = 1e-4)
  mp <- predictmeans:::pm_model_parm(mt)
  X <- stats::model.matrix(mt)
  expect_identical(colnames(predictmeans:::pm_K_cols(X, mp)), names(mp$coef))
})

test_that("every front end loads glmmTMB first for a glmmTMB fit (a fit read with readRDS(); Rule 1 review 2026-12-10)", {
  skip_if_not_installed("glmmTMB")
  set.seed(1)
  d <- data.frame(A = factor(rep(1:3, 10)), blk = factor(rep(1:5, each = 6)), y = rpois(30, 4))
  m <- glmmTMB::glmmTMB(y ~ A + (1 | blk), family = poisson, data = d)
  # (glmmTMB stays loaded in a test session: the hook is checked by making it fail)
  local_mocked_bindings(pm_need_tmb = function() stop("hook called"), .package = "predictmeans")
  for (f in list(pm_check, residplot, varcomp, se_ranef, function(x) permmodels(x, nperm = 5),
                 function(x) predictmeans(x, "A"))) {
    expect_error(f(m), "hook called")
  }
})

test_that("no overdispersion: the SEs of a negative binomial fit are those of the poisson fit", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  # (the size runs to infinity, its second derivative is rounding error, which reached the SEs: 1.22 times too large)
  set.seed(1012)
  d <- expand.grid(A = gl(3, 1), B = gl(2, 1), g = gl(6, 1), r = 1:2)
  d$x <- rnorm(72)
  d$y <- rbinom(72, 8, plogis(-0.3 + 0.3 * rnorm(6)[d$g] + 0.2 * d$x))
  fit <- function(fam) quiet(glmmTMB::glmmTMB(y ~ A * B + x + (1 | g), d, family = fam))
  m <- fit(glmmTMB::nbinom2)
  p <- fit(poisson)
  expect_true(pm_tmb_disp_limit(m)$reached)
  expect_equal(diag(pm_vcov(m)), diag(pm_vcov(p)), tolerance = 1e-4)
  expect_equal(quiet(predictmeans(m, "A:B"))$pairs$std.error, quiet(predictmeans(p, "A:B"))$pairs$std.error,
               tolerance = 1e-4)
  expect_equal(pm_anova(m, type = "III")[["Chisq"]], pm_anova(p, type = "III")[["Chisq"]], tolerance = 1e-3)
  # the covariance given the size, checked on a matrix with a usable size
  o <- d
  set.seed(2)
  o$y <- rnbinom(72, size = 1, mu = 5)
  mo <- quiet(glmmTMB::glmmTMB(y ~ A * B + x + (1 | g), o, family = glmmTMB::nbinom2))
  expect_false(pm_tmb_disp_limit(mo)$reached)
  expect_identical(pm_vcov(mo), as.matrix(vcov(mo)$cond))
  V <- as.matrix(vcov(mo, full = TRUE))
  k <- which(startsWith(rownames(V), "disp~"))
  given <- solve(solve(V)[-k, -k])
  local_mocked_bindings(pm_tmb_disp_limit = function(model) list(reached = TRUE))
  expect_equal(pm_tmb_vcov_full(mo)[-k, -k], given, ignore_attr = TRUE, tolerance = 1e-6)
})

test_that("the limit without overdispersion of nbinom1, truncated and beta-binomial fits is named in the advice", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(1)
  d <- data.frame(A = gl(3, 40), y = pmax(rbinom(120, 8, 0.4), 1))
  text <- function(m) {
    a <- advice(quiet(predictmeans(m, "A")))
    a$text[a$id == "component_at_boundary"]
  }
  expect_match(text(quiet(glmmTMB::glmmTMB(y ~ A, d, family = glmmTMB::nbinom1))), "dispersion goes to zero.*= poisson")
  expect_match(text(quiet(glmmTMB::glmmTMB(y ~ A, d, family = glmmTMB::truncated_nbinom2))), "= truncated_poisson")
  d$y <- rep(c(2, 4, 6, 4), 30)                                            # (less varied than a binomial)
  expect_match(text(quiet(glmmTMB::glmmTMB(cbind(y, 8 - y) ~ A, d, family = glmmTMB::betabinomial))), "= binomial")
})
