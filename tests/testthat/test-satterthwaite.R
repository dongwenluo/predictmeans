test_that("vectorised Satterthwaite df equal lmerTest", {
  skip_if_not_installed("lmerTest")
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  set.seed(7)
  Ou <- Oats[-sample(nrow(Oats), 9), ]
  data("sleepstudy", package = "lme4", envir = environment())
  models <- list(lme4::lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Ou),
                 lme4::lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Ou, REML = FALSE),
                 lme4::lmer(Reaction ~ Days + (Days|Subject), data = sleepstudy))
  for (m in models) {
    L <- rbind(diag(length(lme4::fixef(m))), c(1, -1, rep(0, length(lme4::fixef(m)) - 2)))
    mt <- lmerTest::as_lmerModLmerTest(m)
    ref <- apply(L, 1, function(l) lmerTest::contest1D(mt, l)$df)
    new <- predictmeans:::pm_satt_ddf(L, predictmeans:::pm_satt_parts(m))
    expect_equal(unname(new), ref, tolerance = 1e-8)
    expect_equal(unname(df_term(m, ctrmatrix = L, df_method = "Satterthwaite")), ref, tolerance = 1e-8)
  }
})

test_that("df of variances without an estimated parameter are infinite, alone and in a joint test", {
  expect_equal(pm_kr_ddf_formula(0, 0, 3)$ddf, Inf)
  expect_equal(pm_satt_joint_ddf(c(Inf, Inf)), Inf)
  expect_equal(pm_satt_joint_ddf(c(10, Inf)), 18)               # (E = 10/8 + 1, df = 2 E/(E - 2))
  expect_equal(pm_satt_joint_ddf(c(6, 6)), 6)
  expect_true(is.na(pm_satt_joint_ddf(c(1, 1))))
  parts <- list(vcov_beta = diag(3), vcov_varpar = matrix(0.2), Jac_list = list(diag(c(1, 0, 0))))
  expect_equal(unname(pm_satt_ddf(diag(3), parts)), c(10, Inf, Inf))
  L <- diag(3)[1:2, ]
  expect_equal(unname(pm_satt_ftest(L, c(1, 2, 3), parts)), c(2.5, 18))
  expect_equal(pm_satt_Fddf(L, parts), 18)
})
