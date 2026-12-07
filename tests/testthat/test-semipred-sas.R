test_that("semipred() curves and differences of a semireg fit equal SAS PROC MIXED refitted from the design columns", {
  skip_on_cran()
  # dev/sas/semireg-reference.sas, model 1 (run by the maintainer in SAS OnDemand, 2026-12-07; values printed at
  # full precision, tests/testthat/_data/sas/semireg-gauss-proc-mixed.csv): the same mixed model (fixed columns,
  # one iid random-coefficient block per smooth, random intercept of id) fitted by REML. The curves and their
  # SEs are conditional on the variance estimates (unconditional = FALSE), as SAS's ESTIMATE statements.
  sas <- read.csv(test_path("_data", "sas", "semireg-gauss-proc-mixed.csv"))
  set.seed(812)
  dg <- data.frame(x = runif(240, -2, 2), A = gl(2, 120, labels = c("a", "b")), id = gl(12, 20))
  dg$y <- sin(dg$x) * (dg$A == "b") + 0.3 * dg$x + rnorm(12, 0, 0.3)[dg$id] + rnorm(240, sd = 0.3)
  fg <- suppressMessages(semireg(y ~ s(x, by = A, bs = "os", k = 6) + (1 | id), data = dg))
  vc <- as.data.frame(lme4::VarCorr(fg$semer))
  v <- setNames(vc$vcov, vc$grp)
  expect_equal(unname(v[c("s_x_Aa", "s_x_Ab", "id", "Residual")]), sas$estimate[1:4], tolerance = 1e-4)
  pr <- suppressWarnings(semipred(fg, "A", "x", at = c(-1, 0, 1), unconditional = FALSE))$pred_df
  pr <- pr[order(pr$A, pr$x), ]
  expect_equal(pr$y, sas$estimate[5:10], tolerance = 1e-4)
  expect_equal(pr$SE, sas$std.error[5:10], tolerance = 1e-4)
  d <- suppressWarnings(semipred(fg, "A", "x", at = c(-1, 0, 1), contr = c("b", "a"), unconditional = FALSE))$pred_df
  d <- d[order(d$x), ]
  expect_equal(d[[grep("^y$|diff", names(d))[1]]], sas$estimate[11:13], tolerance = 1e-4)
  expect_equal(d$SE_contr, sas$std.error[11:13], tolerance = 1e-4)
  # Satterthwaite df: SAS frees the smoothing variances, semipred holds them: the df are of the same order
  expect_true(all(abs(log(pr$df / sas$df[5:10])) < 0.5))
})
