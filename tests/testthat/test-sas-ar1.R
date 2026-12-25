## predictmeans against SAS PROC MIXED for AR(1) repeated measures with 5 of 48
## values missing (dev/sas/pm-reference-ar1.sas, run in SAS OnDemand on
## 2026-11-13; parsed results in _data/sas/proc-mixed-ar1.csv.gz). AR(1) is
## not linear in its parameter: SAS's default DDFM=KR adds second-derivative
## terms to the adjusted covariance, KR(FIRSTORDER) leaves them out (as
## predictmeans, which is then free of the parameterisation), KR2 is Kenward
## and Roger (2009). All three give the same df.

ar1_fit <- function() nlme::gls(Y ~ Group * Time, data = ar1_data(), correlation = nlme::corAR1(form = ~ t | Subj))

test_that("Kenward-Roger equals SAS DDFM=KR(FIRSTORDER) for AR(1): means, differences, SEs, df, F tests", {
  skip_on_cran()
  m <- ar1_fit()
  ref <- ar1_ref()
  S <- ref[ref$ddfm == "KR(FIRSTORDER)", ]
  cp <- S[S$table == "covparms", ]
  expect_equal(unname(coef(m$modelStruct$corStruct, unconstrained = FALSE)), as.numeric(cp$est[cp$effect == "AR(1)"]),
               tolerance = 2e-4)
  expect_equal(m$sigma^2, as.numeric(cp$est[cp$effect == "Residual"]), tolerance = 2e-4)
  res <- ar1_compare(m, S, "Kenward-Roger")
  expect_gt(nrow(res), 100)
  ar1_check(res, "KR(FIRSTORDER)")
  # SAS's default KR and KR2 give the same df, other standard errors (second-derivative terms)
  for (dd in c("KR", "KR2")) ar1_check(ar1_compare(m, ref[ref$ddfm == dd, ], "Kenward-Roger", se = FALSE), dd)
  kr <- ref[ref$ddfm == "KR" & ref$table == "lsmeans" & ref$effect == "Group", ]
  ours <- predictmeans(m, "Group", plot = FALSE)$means$std.error
  expect_true(all(ours > as.numeric(kr$se)))                     # 0.3538 against 0.3474
})

test_that("Satterthwaite and between-within equal SAS for AR(1) with missing values", {
  skip_on_cran()
  m <- ar1_fit()
  ref <- ar1_ref()
  ar1_check(ar1_compare(m, ref[ref$ddfm == "SATTERTHWAITE", ], "Satterthwaite"), "SATTERTHWAITE")
  ar1_check(ar1_compare(m, ref[ref$ddfm == "BETWITHIN", ], "between-within"), "BETWITHIN")
})
