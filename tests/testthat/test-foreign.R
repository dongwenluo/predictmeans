## Classes without an adapter in predictmeans, through emmeans' basis (level 2) or marginaleffects'
## predictions (level 3) (R/foreign.R). References: emmeans itself, and level 3 against level 2. betareg and mmrm
## (Step C) and survreg, coxph (Step C2) have native adapters; here the fallback is forced on them
## (pm_foreign(m, "emmeans")) and checked against emmeans and the native results.
fb <- function(m, source = "emmeans") predictmeans:::pm_foreign(m, source)


test_that("betareg: means, SEs and pairs equal emmeans' on the link and response scales", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  skip_if_not_installed("betareg")
  data("GasolineYield", package = "betareg")
  m0 <- betareg::betareg(yield ~ batch + temp, data = GasolineYield)
  m <- fb(m0)
  r <- quiet(predictmeans(m, "batch", adj = "none"))
  e <- as.data.frame(emmeans::emmeans(m, ~ batch, mode = "link"))
  er <- as.data.frame(emmeans::emmeans(m, ~ batch, mode = "link", type = "response"))
  p <- as.data.frame(pairs(emmeans::emmeans(m, ~ batch, mode = "link"), adjust = "none"))
  expect_equal(r$means$estimate, e$emmean, tolerance = 1e-6)
  expect_equal(r$means$std.error, e$SE, tolerance = 1e-6)
  expect_equal(r$means$df, e$df)
  expect_equal(r$means$response, er$response, tolerance = 1e-6)
  expect_equal(r$means$response.std.error, er$SE, tolerance = 1e-6)
  expect_equal(sort(r$pairs$std.error), sort(p$SE), tolerance = 1e-6)
  expect_equal(r$settings$source, "emmeans")
  expect_equal(r$settings$df_method, "asymptotic (z)")
  expect_true("foreign_basis" %in% advice(r)$id)
  # the same basis in the other front ends
  ct <- quiet(contrastmeans(m, "batch", ctrmatrix = rbind(c(1, -1, rep(0, 8)))))
  expect_equal(ct$contrasts$estimate, r$means$estimate[1] - r$means$estimate[2], tolerance = 1e-10)
  expect_equal(ct$contrasts$df, Inf)
  expect_equal(ncol(Kmatrix(m, "batch")$K), 11)          # the mean model only: no precision parameter
  # the native adapter gives the same
  rn <- quiet(predictmeans(m0, "batch", adj = "none"))
  expect_equal(rn$means[c("estimate", "std.error", "df", "response")], r$means[c("estimate", "std.error", "df", "response")],
               tolerance = 1e-10)
  expect_equal(rn$settings$source, "model")
})

test_that("level 3 (marginaleffects) equals level 2 (emmeans) for a linear predictor", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  skip_if_not_installed("marginaleffects")
  skip_if_not_installed("insight")
  skip_if_not_installed("betareg")
  data("GasolineYield", package = "betareg")
  m <- betareg::betareg(yield ~ batch + temp, data = GasolineYield)
  r2 <- quiet(predictmeans(fb(m), "batch", adj = "none"))
  r3 <- quiet(predictmeans(fb(m, "marginaleffects"), "batch", adj = "none"))
  expect_equal(r3$means$estimate, r2$means$estimate, tolerance = 1e-8)
  expect_equal(r3$means$std.error, r2$means$std.error, tolerance = 1e-8)
  expect_equal(r3$pairs$std.error, r2$pairs$std.error, tolerance = 1e-8)
  expect_equal(r3$means$response, r2$means$response, tolerance = 1e-8)
  expect_equal(r3$settings$source, "marginaleffects")
  expect_equal(r3$settings$df_method, "asymptotic (z)")       # betareg's own df rule (pm_df_rule.betareg)
})

test_that("rq and survreg: means, SEs and df equal emmeans'", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  skip_if_not_installed("quantreg")
  skip_if_not_installed("betareg")
  data("GasolineYield", package = "betareg")
  m <- quiet(quantreg::rq(yield ~ batch + temp, data = GasolineYield, tau = 0.5))
  r <- quiet(predictmeans(m, "batch"))
  e <- quiet(as.data.frame(emmeans::emmeans(m, ~ batch)))
  expect_equal(r$means$estimate, e$emmean, tolerance = 1e-6)
  expect_equal(r$means$std.error, e$SE, tolerance = 1e-6)
  expect_equal(r$means$df, e$df)
  expect_equal(r$settings$df_method, "emmeans (one df for all rows)")

  lu <- na.omit(survival::lung[, c("time", "status", "ph.ecog", "age")])
  lu$ecog <- factor(lu$ph.ecog)
  s <- survival::survreg(survival::Surv(time, status) ~ ecog + age, data = lu)
  r <- quiet(predictmeans(fb(s), "ecog"))                # (native since C2, with z tests; test-survival.R)
  e <- as.data.frame(emmeans::emmeans(s, ~ ecog))
  expect_equal(r$means$estimate, e$emmean, tolerance = 1e-6)
  expect_equal(r$means$std.error, e$SE, tolerance = 1e-6)
  expect_equal(r$means$df, rep(Inf, 4))              # (survreg's own df rule, z, applies even when forced)
  # coxph: emmeans' name of the back-transformed scale
  cx <- survival::coxph(survival::Surv(time, status) ~ ecog + age, data = lu)
  r <- quiet(predictmeans(fb(cx), "ecog"))
  e <- as.data.frame(emmeans::emmeans(cx, ~ ecog, type = "response"))
  expect_equal(r$means$response, e$response, tolerance = 1e-6)
  expect_equal(r$settings$back_transform$estimate, "hazard relative to the baseline (covariates at 0, first levels)")
})

test_that("mmrm: means equal emmeans', with mmrm's Satterthwaite df for every mean and pair", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  skip_if_not_installed("mmrm")
  fev <- mmrm::fev_data
  m <- fb(mmrm::mmrm(FEV1 ~ ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev))
  r <- quiet(predictmeans(m, "ARMCD:AVISIT", adj = "none"))
  em <- emmeans::emmeans(m, ~ ARMCD * AVISIT)
  e <- merge(r$means, as.data.frame(em), by = c("ARMCD", "AVISIT"))
  expect_equal(nrow(e), 8)
  expect_equal(e$estimate, e$emmean, tolerance = 1e-6)
  expect_equal(e$std.error, e$SE, tolerance = 1e-6)
  expect_equal(e$df.x, e$df.y, tolerance = 1e-6)
  p <- as.data.frame(pairs(em, adjust = "none"))
  expect_equal(sort(r$pairs$df), sort(p$df), tolerance = 1e-6)
  expect_equal(r$settings$df_method, "Satterthwaite (mmrm, through emmeans)")
  # the joint F test takes mmrm's df for several rows (df_md())
  L <- t(sapply(1:4, function(i) replace(numeric(8), c(2 * i - 1, 2 * i), c(-1, 1))))
  cj <- quiet(contrastmeans(m, "ARMCD:AVISIT", ctrmatrix = L, joint = TRUE))
  expect_equal(cj$joint$df2, mmrm::df_md(m, L %*% Kmatrix(m, "ARMCD:AVISIT")$K)$denom_df, tolerance = 1e-6)
  # df_method = "residual": an mmrm fit keeps its own df (it has no residual df)
  expect_equal(quiet(predictmeans(m, "ARMCD", df_method = "residual"))$means$df, quiet(predictmeans(m, "ARMCD"))$means$df)
  # an empty cell: emmeans' df functions take the estimable columns only
  fev2 <- fev[!(fev$ARMCD == "TRT" & fev$AVISIT == "VIS4"), ]
  m2 <- fb(mmrm::mmrm(FEV1 ~ ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev2))
  r2 <- quiet(predictmeans(m2, "ARMCD:AVISIT"))
  e2 <- merge(r2$means, as.data.frame(emmeans::emmeans(m2, ~ ARMCD * AVISIT)), by = c("ARMCD", "AVISIT"))
  expect_equal(nrow(e2), 7)
  expect_equal(e2$estimate, e2$emmean, tolerance = 1e-6)
  expect_equal(e2$df.x, e2$df.y, tolerance = 1e-6)
})

test_that("offsets, labels, bias_adjust and multivariate bases are said or refused", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  skip_if_not_installed("betareg")
  skip_if_not_installed("quantreg")
  data("GasolineYield", package = "betareg")
  g <- GasolineYield
  g$off <- seq(0, 1, length.out = nrow(g))
  mo <- fb(betareg::betareg(yield ~ batch + temp + offset(off), data = g))
  ro <- quiet(predictmeans(mo, "batch"))
  expect_match(advice(ro)$text[advice(ro)$id == "foreign_basis"], "offset is left out")
  # a transformed response of a quantile regression: no mean/median wording, no bias_adjust advice
  mq <- quiet(quantreg::rq(log(yield) ~ batch + temp, data = g, tau = 0.5))
  rq1 <- quiet(predictmeans(mq, "batch"))
  expect_match(rq1$settings$back_transform$estimate, "its own quantity")
  expect_false("bias_adjust" %in% advice(rq1)$id)
  expect_error(quiet(predictmeans(mq, "batch", bias_adjust = TRUE)), "give 'sigma'")
  # several quantiles: emmeans' basis has a row per quantile
  expect_error(quiet(predictmeans(quantreg::rq(yield ~ batch + temp, data = g, tau = c(0.25, 0.75)), "batch")),
               "multivariate fit")
})

test_that("native classes never use the fallback; a basis that is not linear stops", {
  skip_if_not_installed("emmeans")
  fit <- lm(breaks ~ wool * tension, data = warpbreaks)
  expect_equal(predictmeans:::pm_fb_source(fit), "native")
  expect_identical(predictmeans:::pm_means_model(fit), fit)
  # a made-up class whose emmeans basis is a response-scale pseudo basis (one column per grid row)
  pseudo <- structure(list(fit = fit, call = fit$call), class = "pm_pseudofit")
  ns <- asNamespace("emmeans")
  registerS3method("recover_data", "pm_pseudofit", function(object, ...) emmeans::recover_data(object$fit, ...), envir = ns)
  registerS3method("emm_basis", "pm_pseudofit", function(object, trms, xlev, grid, ...) {
    n <- nrow(grid)
    list(X = diag(n), bhat = rep(1, n), nbasis = matrix(NA), V = diag(n), dffun = function(k, dfargs) Inf,
         dfargs = list(), misc = list())
  }, envir = ns)
  expect_error(predictmeans:::pm_foreign(pseudo), "not linear")
  # the fallback is not forced on an S4 class
  expect_error(predictmeans:::pm_foreign(lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy), "emmeans"),
               "S4")
})
