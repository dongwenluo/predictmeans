## varcomp(), R2_model(), CookD() and the normalized residuals of mmrm fits against SAS PROC MIXED: the maintainer's run
## of 2027-01-01 in SAS OnDemand (dev/sas/mmrm-varcomp.sas, results as text in dev/sas/, parsed by parse-sas-mmrm.py).
## Data: mmrm::fev_data. optimizer = "nlminb": mmrm's default (L-BFGS-B) stops a little short of the maximum, which
## moves a small correlation by up to 0.2%.

mmrm_ref <- function(run, table) {
  z <- read.csv(test_path("_data", "sas", "proc-mixed-mmrm.csv.gz"))
  z[z$run == run & z$table == table, ]
}
mmrm_fev <- function(cov, ...) {
  d <- mmrm::fev_data[!is.na(mmrm::fev_data$FEV1), ]
  quiet(mmrm::mmrm(as.formula(paste("FEV1 ~ RACE + ARMCD * AVISIT +", cov)), data = d, optimizer = "nlminb", ...))
}

test_that("mmrm: covariance parameters and SEs of ten structures equal PROC MIXED's", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  covs <- c(un = "us(AVISIT | USUBJID)", csh = "csh(AVISIT | USUBJID)", arh1 = "ar1h(AVISIT | USUBJID)",
            ar1 = "ar1(AVISIT | USUBJID)", toeph = "toeph(AVISIT | USUBJID)", ante1 = "adh(AVISIT | USUBJID)",
            sppow = "sp_exp(VISITN | USUBJID)", cs = "cs(AVISIT | USUBJID)", toep = "toep(AVISIT | USUBJID)",
            group = "ar1h(AVISIT | ARMCD/USUBJID)")
  for (r in names(covs)) {
    v <- quiet(varcomp(mmrm_fev(covs[[r]])))
    s <- mmrm_ref(r, "covparms")
    k <- nrow(s)
    if (r == "un") v <- v[c(1, 2, 5, 3, 6, 8, 4, 7, 9, 10), ]           # (SAS: row by row of the lower triangle)
    if (r %in% c("ar1", "sppow")) s <- s[2:1, ]                         # (SAS: the correlation first)
    if (r %in% c("cs", "toep")) {
      # SAS has covariances and the residual (cs) or total (toep) variance: to the variance and the correlations
      a <- mmrm_ref(r, "asycov")
      V <- matrix(0, k, k)
      V[upper.tri(V, diag = TRUE)] <- a$estimate                        # (its lower triangle, row by row)
      V <- V + t(V) - diag(diag(V))
      tot <- if (r == "cs") sum(s$estimate) else s$estimate[k]
      dtot <- if (r == "cs") rep(1, k) else as.numeric(seq_len(k) == k)
      J <- rbind(dtot, cbind(diag(k - 1), 0)/tot - outer(s$estimate[-k], dtot)/tot^2)
      s <- data.frame(estimate = c(tot, s$estimate[-k]/tot), se = sqrt(rowSums((J %*% V) * J)), lower = NA, upper = NA)
    }
    expect_equal(v$vcov, s$estimate, tolerance = 1e-4, info = r)
    expect_equal(v$SE, s$se, tolerance = 1e-4, info = r)
    # limits of the variances (SAS's limits of covariances and correlations are estimate +- z SE, another definition)
    i <- which(!grepl("^cor|[.]VIS[1-4][.]VIS", rownames(v)) & !is.na(s$lower))
    expect_equal(v[["2.5 %"]][i], round(s$lower[i], 3), tolerance = 1e-3, info = r)
    expect_equal(v[["97.5 %"]][i], round(s$upper[i], 3), tolerance = 1e-3, info = r)
  }
})

test_that("mmrm: R2, scaled residuals and Cook's distances by patient equal SAS's", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  m <- mmrm_fev("us(AVISIT | USUBJID)")
  expect_equal(unname(unclass(R2_model(m))[["Fixed"]]), mmrm_ref("un", "r2")$estimate, tolerance = 1e-5)
  s <- mmrm_ref("un", "scaledresid")
  f <- m$tmb_data$full_frame
  i <- match(s$row, paste(f$USUBJID, f$AVISIT))
  expect_equal(unname(pm_std_resid(m))[i], s$estimate, tolerance = 1e-5)
  s <- mmrm_ref("un", "cookd")
  cd <- quiet(CookD(m, group = "USUBJID", plot = FALSE))
  expect_length(cd, nrow(s))
  expect_equal(unname(cd[s$row]), s$estimate, tolerance = 1e-4)
  expect_lt(max(abs(cd[s$row]/s$estimate - 1)), 5e-4)                 # (0.002 with L-BFGS-B in the refits)
})
