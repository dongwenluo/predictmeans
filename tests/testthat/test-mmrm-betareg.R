## Native adapters for mmrm and betareg (R/adapter-mmrm-betareg.R), and glm.nb through glm.
## mmrm: SAS PROC MIXED runs of dev/sas/pm-reference.sas (unstructured, 3 times, runs 12 and 16) and
## dev/sas/pm-reference-ar1.sas (AR(1), 4 times, 5 of 48 values missing); betareg and glm.nb: emmeans.


## within one unit of SAS's last printed digit, or 0.1%
mm_agree <- function(r, s) {
  dec <- ifelse(grepl("\\.", s), nchar(sub("^[^.]*\\.", "", s)), 0)
  v <- as.numeric(s)
  !is.na(r) & (abs(r - v) <= 10^(-dec) * (1 + 1e-6) + 1e-9 | abs(r - v) <= 1e-3 * abs(v))
}
## means, differences (SE, df) and Type 3 F tests of Y ~ Group * Time against one SAS run
mm_compare <- function(m, S, ntime) {
  out <- list()
  add <- function(what, key, s, r) out[[length(out) + 1]] <<- data.frame(what = what, key = key, sas = s, r = r)
  for (eff in c("Group", "Time", "Group*Time")) {
    term <- sub("\\*", ":", eff)
    p <- quiet(predictmeans(m, term))
    vars <- strsplit(term, ":")[[1]]
    L <- S[S$table == "lsmeans" & S$effect == eff, ]
    key <- if (eff == "Group*Time") paste(L$level1, L$level2, sep = ":") else L$level1
    i <- match(key, do.call(paste, c(lapply(p$means[vars], as.character), sep = ":")))
    add("mean", key, L$est, p$means$estimate[i])
    add("mean se", key, L$se, p$means$std.error[i])
    add("mean df", key, L$df, p$means$df[i])
    D <- S[S$table == "diffs" & S$effect == eff, ]
    k1 <- if (eff == "Group*Time") paste(D$level1, D$level2, sep = ":") else D$level1
    k2 <- if (eff == "Group*Time") paste(D$level3, D$level4, sep = ":") else D$level2
    j <- match(paste(k1, k2), paste(p$pairs$level1, p$pairs$level2))
    add("diff se", paste(k1, k2), D$se, p$pairs$std.error[j])
    add("diff df", paste(k1, k2), D$df, p$pairs$df[j])
  }
  last <- cbind(diag(ntime - 1), -1)                 # SAS's basis: each level against the last
  jt <- rbind(quiet(pm_joint(m, "Group")), quiet(pm_joint(m, "Time")),
              quiet(pm_joint(m, "Group:Time", ctrmatrix = kronecker(rbind(c(1, -1)), last))))
  T3 <- S[S$table == "tests3", ]
  i <- match(T3$effect, c("Group", "Time", "Group*Time"))
  add("F", T3$effect, T3$F, jt$F.ratio[i])
  add("den df", T3$effect, T3$dendf, jt$df2[i])
  r <- do.call(rbind, out)
  r$ok <- mm_agree(r$r, r$sas)
  r
}
mm_check <- function(r, run) {
  bad <- r[!r$ok, ]
  expect(nrow(bad) == 0, paste0(run, ": ", nrow(bad), " of ", nrow(r), " values differ from SAS:\n",
                                paste(utils::capture.output(print(utils::head(bad, 10), row.names = FALSE)), collapse = "\n")))
}
mm_un_data <- function() {
  y <- c(20.1, 24.5, 28.2, 18.4, 22.0, 25.9, 22.3, 26.1, 30.4, 19.0, 23.4, 27.1, 21.5, 25.0, 29.0, 17.8, 21.2, 24.8,
         19.5, 21.0, 22.4, 21.0, 22.8, 23.9, 18.2, 19.5, 20.8, 20.4, 21.9, 23.1, 22.1, 23.5, 24.6, 19.0, 20.1, 21.5)
  data.frame(Subj = factor(rep(1:12, each = 3)), Group = factor(rep(c("TrtA", "TrtB"), each = 18)),
             Time = factor(rep(1:3, 12)), Y = y)
}
mm_ar1_data <- function() {
  d <- read.table(test_path("_data", "sas", "ar1.txt"), header = TRUE)
  d$Subj <- factor(d$Subj); d$Group <- factor(d$Group); d$Time <- factor(d$Time)
  d
}
mm_ref_un <- function() {
  r <- read.csv(test_path("_data", "sas", "proc-mixed-reference.csv.gz"), colClasses = "character")
  r[r$data == "REPEATEDLONG", ]
}
mm_ref_ar1 <- function() read.csv(test_path("_data", "sas", "proc-mixed-ar1.csv.gz"), colClasses = "character")

test_that("mmrm with Satterthwaite df equals SAS DDFM=SATTERTHWAITE (unstructured; AR(1) with missing values)", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  mu <- mmrm::mmrm(Y ~ Group * Time + us(Time | Subj), data = mm_un_data())
  r <- mm_compare(mu, mm_ref_un()[mm_ref_un()$ddfm == "SATTERTHWAITE", ], 3)
  expect_equal(nrow(r), 77)
  mm_check(r, "UN SATTERTHWAITE")
  ma <- mmrm::mmrm(Y ~ Group * Time + ar1(Time | Subj), data = mm_ar1_data())
  r <- mm_compare(ma, mm_ref_ar1()[mm_ref_ar1()$ddfm == "SATTERTHWAITE", ], 4)
  expect_equal(nrow(r), 118)
  mm_check(r, "AR1 SATTERTHWAITE")
  p <- quiet(predictmeans(ma, "Group"))
  expect_equal(p$settings$df_method, "Satterthwaite (mmrm)")
  expect_equal(p$settings$source, "model")
  expect_false(any(c("foreign_basis", "mmrm_kr_parametrisation") %in% advice(p)$id))
})

test_that("mmrm Kenward-Roger with vcov = \"Kenward-Roger-Linear\" equals SAS DDFM=KR (KR(FIRSTORDER) for AR(1))", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  mu <- mmrm::mmrm(Y ~ Group * Time + us(Time | Subj), data = mm_un_data(), method = "Kenward-Roger",
                   vcov = "Kenward-Roger-Linear")
  mm_check(mm_compare(mu, mm_ref_un()[mm_ref_un()$ddfm == "KR", ], 3), "UN KR")
  ma <- mmrm::mmrm(Y ~ Group * Time + ar1(Time | Subj), data = mm_ar1_data(), method = "Kenward-Roger",
                   vcov = "Kenward-Roger-Linear")
  mm_check(mm_compare(ma, mm_ref_ar1()[mm_ref_ar1()$ddfm == "KR(FIRSTORDER)", ], 4), "AR1 KR(FIRSTORDER)")
  p <- quiet(predictmeans(ma, "Group"))
  expect_equal(p$settings$df_method, "Kenward-Roger (mmrm, vcov = \"Kenward-Roger-Linear\")")
  expect_false("mmrm_kr_parametrisation" %in% advice(p)$id)
  # mmrm's default Kenward-Roger covariance depends on its parametrisation: SEs below the unadjusted ones here
  md <- mmrm::mmrm(Y ~ Group * Time + us(Time | Subj), data = mm_un_data(), method = "Kenward-Roger")
  pd <- quiet(predictmeans(md, "Group"))
  expect_lt(pd$means$std.error[1], 0.6902)                         # SAS: 0.6902 (KR = unadjusted here)
  expect_true("mmrm_kr_parametrisation" %in% advice(pd)$id)
})

test_that("mmrm: means equal emmeans', empty cells, joint test, df_method", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  skip_if_not_installed("emmeans")
  fev <- mmrm::fev_data
  m <- mmrm::mmrm(FEV1 ~ ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev)
  r <- quiet(predictmeans(m, "ARMCD:AVISIT", adj = "none"))
  em <- emmeans::emmeans(m, ~ ARMCD * AVISIT)
  e <- merge(r$means, as.data.frame(em), by = c("ARMCD", "AVISIT"))
  expect_equal(e$estimate, e$emmean, tolerance = 1e-6)
  expect_equal(e$std.error, e$SE, tolerance = 1e-6)
  expect_equal(e$df.x, e$df.y, tolerance = 1e-6)
  expect_equal(sort(r$pairs$df), sort(as.data.frame(pairs(em, adjust = "none"))$df), tolerance = 1e-6)
  # the joint F test: mmrm's df_md()
  L <- t(sapply(1:4, function(i) replace(numeric(8), c(2 * i - 1, 2 * i), c(-1, 1))))
  cj <- quiet(contrastmeans(m, "ARMCD:AVISIT", ctrmatrix = L, joint = TRUE))
  ref <- mmrm::df_md(m, L %*% Kmatrix(m, "ARMCD:AVISIT")$K)
  expect_equal(c(cj$joint$df2, cj$joint$F.ratio), c(ref$denom_df, ref$f_stat), tolerance = 1e-6)
  # an empty cell (an aliased coefficient)
  m2 <- mmrm::mmrm(FEV1 ~ ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev[!(fev$ARMCD == "TRT" & fev$AVISIT == "VIS4"), ])
  e2 <- merge(quiet(predictmeans(m2, "ARMCD:AVISIT"))$means, as.data.frame(emmeans::emmeans(m2, ~ ARMCD * AVISIT)),
              by = c("ARMCD", "AVISIT"))
  expect_equal(e2$estimate, e2$emmean, tolerance = 1e-6)
  expect_equal(e2$df.x, e2$df.y, tolerance = 1e-6)
  # another df method needs a refit; one mmrm does not offer is not available; "residual" keeps the fit's df
  expect_warning(predictmeans(m, "ARMCD", df_method = "Kenward-Roger"), "refit with mmrm")
  expect_warning(predictmeans(m, "ARMCD", df_method = "containment"), "not available for mmrm")
  own <- quiet(predictmeans(m, "ARMCD"))$means$df
  expect_equal(quiet(predictmeans(m, "ARMCD", df_method = "residual"))$means$df, own)
  mr <- mmrm::mmrm(FEV1 ~ ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev, method = "Residual")
  pr <- predictmeans(mr, "ARMCD", df_method = "residual")                       # no warning: the fit's method
  expect_true(all(is.finite(pr$means$df)))
  expect_equal(pr$settings$df_method, "Residual (mmrm, vcov = \"Empirical\")")   # mmrm's default vcov for "Residual"
  mb <- mmrm::mmrm(FEV1 ~ ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev, method = "Between-Within")
  expect_no_warning(predictmeans(mb, "ARMCD", df_method = "between-within"))
  # the KR advice only when its covariance gives the SEs
  mk <- mmrm::mmrm(FEV1 ~ ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev, method = "Kenward-Roger")
  expect_true("mmrm_kr_parametrisation" %in% advice(quiet(predictmeans(mk, "ARMCD")))$id)
  expect_false("mmrm_kr_parametrisation" %in% advice(quiet(predictmeans(mk, "ARMCD", vcov = as.matrix(vcov(m)))))$id)
})

test_that("betareg: the mean model, z tests, proportions; equal to emmeans with a precision model", {
  skip_on_cran()
  skip_if_not_installed("betareg")
  skip_if_not_installed("emmeans")
  data("GasolineYield", package = "betareg")
  m <- betareg::betareg(yield ~ batch + temp | temp, data = GasolineYield)
  r <- quiet(predictmeans(m, "batch", adj = "none"))
  e <- as.data.frame(emmeans::emmeans(m, ~ batch, mode = "link"))
  er <- as.data.frame(emmeans::emmeans(m, ~ batch, mode = "link", type = "response"))
  expect_equal(r$means$estimate, e$emmean, tolerance = 1e-6)
  expect_equal(r$means$std.error, e$SE, tolerance = 1e-6)
  expect_equal(r$means$response, er$response, tolerance = 1e-6)
  expect_equal(r$means$response.std.error, er$SE, tolerance = 1e-6)
  expect_equal(unique(r$means$df), Inf)
  expect_equal(r$settings[c("source", "df_method")], list(source = "model", df_method = "asymptotic (z)"))
  expect_equal(r$settings$back_transform$estimate, "mean")
  expect_warning(predictmeans(m, "batch", df_method = "Satterthwaite"), "betareg")
  # the inverse link of a model without random effects already is the mean: no bias adjustment
  expect_error(predictmeans(m, "batch", bias_adjust = TRUE), "already gives the mean")
  expect_error(predictmeans(glm(breaks ~ tension, poisson, data = warpbreaks), "tension", bias_adjust = TRUE,
                            sigma = 0.5), "already gives the mean")
})

test_that("glm.nb works through glm: means equal emmeans', z tests", {
  skip_if_not_installed("emmeans")
  m <- MASS::glm.nb(Days ~ Eth * Sex + Age, data = MASS::quine)
  r <- quiet(predictmeans(m, "Age"))
  e <- as.data.frame(emmeans::emmeans(m, ~ Age))
  er <- as.data.frame(emmeans::emmeans(m, ~ Age, type = "response"))
  expect_equal(r$means$estimate, e$emmean, tolerance = 1e-6)
  expect_equal(r$means$std.error, e$SE, tolerance = 1e-6)
  expect_equal(r$means$response, er$response, tolerance = 1e-6)
  expect_equal(r$settings$df_method, "asymptotic (z)")
})
