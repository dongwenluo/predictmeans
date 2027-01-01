## varcomp(), R2_model(), CookD(), bootmodels(), permmodels(), df_term() and the residuals of mmrm fits
## (R/mmrm-parts.R). Reference: gls() of nlme, which fits the same model for the structures both have.

mm_data <- function() {
  d <- as.data.frame(mmrm::fev_data)
  d <- d[!is.na(d$FEV1), c("USUBJID", "ARMCD", "RACE", "AVISIT", "VISITN", "FEV1", "WEIGHT")]
  d$visit <- as.integer(d$AVISIT)
  droplevels(d[as.integer(d$USUBJID) <= 80, ])
}
mm_gls <- function(d, ...) {
  nlme::gls(FEV1 ~ RACE + ARMCD * AVISIT, data = d, control = nlme::glsControl(tolerance = 1e-9, msTol = 1e-10), ...)
}

test_that("varcomp() and R2_model() of mmrm fits equal those of gls", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  d <- mm_data()
  het <- nlme::varIdent(form = ~ 1 | AVISIT)
  pairs <- list(us = list(correlation = nlme::corSymm(form = ~ visit | USUBJID), weights = het),
                csh = list(correlation = nlme::corCompSymm(form = ~ 1 | USUBJID), weights = het),
                cs = list(correlation = nlme::corCompSymm(form = ~ 1 | USUBJID)),
                ar1 = list(correlation = nlme::corAR1(form = ~ visit | USUBJID)))
  for (k in names(pairs)) {
    m <- mmrm::mmrm(as.formula(paste0("FEV1 ~ RACE + ARMCD * AVISIT + ", k, "(AVISIT | USUBJID)")), data = d)
    g <- do.call(mm_gls, c(list(d), pairs[[k]]))
    vm <- varcomp(m)
    vg <- varcomp(g)
    v <- grepl("^cor", rownames(vm)) | grepl("[^.]+[.](VIS)[0-9][.]VIS", rownames(vm))
    w <- grepl("^cor", rownames(vg))
    # gls: the residual variance is that of the first visit in the data, the others are ratios of standard deviations
    s2 <- g$sigma^2/if (is.null(g$modelStruct$varStruct)) 1 else
      nlme::varWeights(g$modelStruct$varStruct)[match(levels(d$AVISIT), d$AVISIT)]^2
    expect_equal(vm[!v, 1], as.vector(s2), tolerance = 2e-3, info = k)
    i <- which.min(abs(vm[!v, 1] - g$sigma^2))
    expect_equal(vm[!v, 2][i], vg[nrow(vg), 2], tolerance = 5e-3, info = k)
    if (k != "us") {
      expect_equal(vm[v, 1], vg[w, 1], tolerance = 5e-3, info = k)
      expect_equal(vm[v, 2], vg[w, 2], tolerance = 1e-2, info = k)
    } else {
      S <- mmrm::VarCorr(m)
      expect_equal(vm[, 1], S[lower.tri(S, diag = TRUE)], tolerance = 1e-10)
    }
    expect_equal(unclass(R2_model(m))[1:2], unclass(R2_model(g))[1:2], tolerance = 1e-3, info = k)
  }
})

test_that("every covariance structure of mmrm, with and without groups: the covariance is that of the fit", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  d <- mm_data()
  d$visitn <- d$visit
  types <- c("us", "toep", "toeph", "ar1", "ar1h", "ad", "adh", "cs", "csh", "sp_exp", "sp_gau")
  for (k in types) for (grp in c("", "ARMCD / ")) {
    vis <- if (startsWith(k, "sp_")) "visitn" else "AVISIT"
    f <- as.formula(sprintf("FEV1 ~ RACE + ARMCD * AVISIT + %s(%s | %sUSUBJID)", k, vis, grp))
    m <- suppressWarnings(mmrm::mmrm(f, data = d, weights = d$WEIGHT))
    S <- as.matrix(pm_mm_sigma(m))
    X <- m$tmb_data$x_matrix
    expect_equal(unname(solve(crossprod(X, solve(S, X)))), unname(m$beta_vcov), tolerance = 1e-8, info = paste(k, grp))
    W <- pm_mm_whiten(m)
    y <- m$tmb_data$y_vector
    expect_equal(as.numeric(W$mult(W$solve(y))), as.numeric(y), tolerance = 1e-10)
    v <- quiet(varcomp(m))
    expect_true(all(is.finite(v[[1]])), info = paste(k, grp))
    expect_equal(sum(grepl(if (nzchar(grp)) "PBO:USUBJID" else "USUBJID", rownames(v))) > 0, TRUE)
    expect_equal(anyDuplicated(rownames(v)), 0)
  }
})

test_that("CookD() of mmrm fits: gls times n / (n - p), and a fit without the subject", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  d <- mm_data()
  m <- mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + ar1(AVISIT | USUBJID), data = d)
  cd <- quiet(CookD(m, group = "USUBJID", plot = FALSE))
  expect_length(cd, nlevels(d$USUBJID))
  # a variable of the data that is not in the model
  d$site <- factor(as.integer(d$USUBJID) %% 7)
  m7 <- mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + ar1(AVISIT | USUBJID), data = d[sample(nrow(d)), ])
  s7 <- quiet(CookD(m7, group = "site", plot = FALSE))
  expect_setequal(names(s7), levels(d$site))
  # by hand: maximum likelihood fits from the formula, with and without one subject
  a <- mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + ar1(AVISIT | USUBJID), data = d, reml = FALSE)
  for (s in names(sort(cd, decreasing = TRUE))[c(1, 10)]) {
    b <- mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + ar1(AVISIT | USUBJID), data = droplevels(d[d$USUBJID != s, ]),
                    reml = FALSE)
    e <- mmrm::component(b, "beta_est") - mmrm::component(a, "beta_est")
    V <- mmrm::component(a, "beta_vcov")
    expect_equal(unname(cd[s]), sum(e * solve(V, e))/length(e), tolerance = 1e-4)
  }
  b <- mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + ar1(AVISIT | USUBJID), data = droplevels(d[d$site != "3", ]),
                  reml = FALSE)
  e <- mmrm::component(b, "beta_est") - mmrm::component(a, "beta_est")
  expect_equal(unname(s7["3"]), sum(e * solve(mmrm::component(a, "beta_vcov"), e))/length(e), tolerance = 1e-4)
})

test_that("bootmodels() and permmodels() of mmrm fits", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  d <- mm_data()
  m <- mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + us(AVISIT | USUBJID), data = d)
  r0 <- stats::residuals(m, type = "normalized")
  X <- m$tmb_data$x_matrix
  # the observed F statistics: Wald tests with the model-based covariance
  Fval <- function(cols) pm_wald_quad(diag(ncol(X))[cols, ], m$beta_est, m$beta_vcov)/length(cols)
  int <- grep(":", colnames(X))
  b <- quiet(bootmodels(m, nsim = 19, type = "III", ncore = 1, seed = 1))
  expect_equal(b$ANOVA["ARMCD:AVISIT", "Boot_p_value"] > 0.05, TRUE)
  expect_equal(b$ANOVA["ARMCD:AVISIT", grep("^(F|Chi)", names(b$ANOVA))[1]],
               Fval(int) * if ("Chisq" %in% names(b$ANOVA)) length(int) else 1, tolerance = 1e-3)
  # the identity permutation gives the observed statistic: p = 1
  n <- nrow(d)
  id <- cbind(seq_len(n), seq_len(n))
  for (method in c("freedman-lane", "raw")) {
    p <- quiet(permmodels(m, nperm = 2, type = "III", method = method, perms = id, ncore = 1))
    expect_true(all(p$ANOVA[c("RACE", "ARMCD", "AVISIT", "ARMCD:AVISIT"), "Perm_p_value"] == 1), info = method)
  }
  fix <- quiet(permmodels(m, nperm = 99, type = "III", refit = FALSE, seed = 1))
  ref <- quiet(permmodels(m, nperm = 19, type = "III", ncore = 1, seed = 1))
  expect_equal(fix$ANOVA["ARMCD:AVISIT", 2], Fval(int), tolerance = 1e-3)
  expect_equal(ref$ANOVA["ARMCD:AVISIT", 2], Fval(int), tolerance = 1e-3)
  # one order of the rows for the user's permutations, whatever the order of the data
  d2 <- d[order(-seq_len(n)), ]
  m2 <- mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + us(AVISIT | USUBJID), data = d2)
  set.seed(3)
  pm <- replicate(29, sample(n))
  pm2 <- n + 1 - pm[n:1, ]
  f1 <- quiet(permmodels(m, nperm = 29, type = "III", refit = FALSE, perms = pm))
  f2 <- quiet(permmodels(m2, nperm = 29, type = "III", refit = FALSE, perms = pm2))
  expect_equal(f1$ANOVA$Perm_p_value, f2$ANOVA$Perm_p_value)
  # pair tests from the permutations, and the fit is as it was
  q <- quiet(predictmeans(m, "ARMCD:AVISIT", atvar = "AVISIT", permlist = ref))
  expect_true(all(q$pairs$p.method == "permutation" & q$pairs$p.value >= 0.05 - 1e-12))
  expect_identical(stats::residuals(m, type = "normalized"), r0)
  # Kenward-Roger fits: resampling compares model-based statistics
  k <- mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + us(AVISIT | USUBJID), data = d, method = "Kenward-Roger")
  fk <- quiet(permmodels(k, nperm = 99, type = "III", refit = FALSE, seed = 1))
  expect_equal(fk$ANOVA$Perm_p_value, fix$ANOVA$Perm_p_value)
})

test_that("refits of mmrm fits: fewer rows, a lost visit, a stored fit", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  d <- mm_data()
  m <- mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + us(AVISIT | USUBJID), data = d)
  # (rows of the fit are sorted by subject and visit)
  keep <- m$tmb_data$full_frame$AVISIT != "VIS4"
  a <- quiet(pm_mm_refit(m, rows = which(keep)))
  b <- quiet(mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + us(AVISIT | USUBJID),
                        data = droplevels(d[d$AVISIT != "VIS4", ])))
  expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)), tolerance = 1e-6)
  expect_equal(a$beta_est, b$beta_est, tolerance = 1e-3)
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f))
  saveRDS(m, f)
  m1 <- readRDS(f)
  expect_equal(varcomp(m1), varcomp(m))
  cook3 <- function(m) quiet(CookD(m, group = "USUBJID", plot = FALSE))[1:3]
  expect_equal(cook3(m1), cook3(m))
})

test_that("residuals of plots of mmrm fits are decorrelated", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  m <- mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + us(AVISIT | USUBJID), data = mm_data())
  expect_equal(as.vector(pm_std_resid(m)), as.vector(stats::residuals(m, type = "normalized")))
  expect_equal(pm_resid_kind(m)$rlab, "Normalized residuals")
})

test_that("df_term() of mmrm fits: the df of the fit; an intercept-only model has no test", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  d <- mm_data()
  m <- mmrm::mmrm(FEV1 ~ ARMCD * AVISIT + us(AVISIT | USUBJID), data = d)
  expect_equal(unname(df_term(m, "ARMCD:AVISIT")), quiet(predictmeans(m, "ARMCD:AVISIT"))$means$df)
  L <- rbind(a = c(0, 1, 0, 0, 0, 0, 0, 0))
  expect_equal(df_term(m, ctrmatrix = L), c(a = mmrm::df_1d(m, L[1, ])$df))
  expect_warning(df_term(m, "ARMCD", df_method = "Kenward-Roger"), "uses Satterthwaite df")
  m1 <- mmrm::mmrm(FEV1 ~ 1 + cs(AVISIT | USUBJID), data = d)
  expect_error(bootmodels(m1, nsim = 9), "only an intercept")
  expect_error(permmodels(lm(FEV1 ~ 1, d), nperm = 9), "only an intercept")
})

test_that("advice on joint tests of mmrm fits with few subjects", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  d <- mm_data()
  # (the 20 subjects with most visits: an unstructured covariance needs them)
  few <- droplevels(d[d$USUBJID %in% names(sort(-table(d$USUBJID)))[1:20], ])
  fit <- function(d, cv = "us", ...) {
    quiet(mmrm::mmrm(as.formula(paste0("FEV1 ~ ARMCD * AVISIT + ", cv, "(AVISIT | USUBJID)")), data = d, ...))
  }
  has <- function(x) "mmrm_few_subjects" %in% advice(x)$id
  m <- fit(few)
  j <- quiet(pm_joint(m, "ARMCD:AVISIT"))
  expect_true(has(j))
  expect_match(advice(j)$text[advice(j)$id == "mmrm_few_subjects"], "20 subjects .*Kenward-Roger-Linear")
  L <- cbind(diag(3), 0, 0, 0, 0, 0)
  L[, 7] <- -1
  expect_true(has(quiet(contrastmeans(m, "ARMCD:AVISIT", ctrmatrix = L, joint = TRUE))))
  expect_true(has(quiet(permmodels(m, nperm = 9, refit = FALSE, seed = 1))))
  # not: one difference, Kenward-Roger, enough subjects, one correlation, single tests
  expect_false(has(quiet(pm_joint(m, "ARMCD"))))
  expect_false(has(quiet(contrastmeans(m, "ARMCD:AVISIT", ctrmatrix = L))))
  expect_false(has(quiet(pm_joint(fit(few, method = "Kenward-Roger", vcov = "Kenward-Roger-Linear"), "ARMCD:AVISIT"))))
  expect_false(has(quiet(pm_joint(fit(d), "AVISIT"))))
  expect_false(has(quiet(pm_joint(fit(few, "ar1"), "ARMCD:AVISIT"))))
  expect_true(has(quiet(pm_joint(fit(few[few$USUBJID != few$USUBJID[1], ], "toep"),
                                       "ARMCD:AVISIT"))))
})

test_that("mmrm: plots, pm_check() and pm_data() use the rows of the fit when the data are sorted another way", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  set.seed(1)
  d <- expand.grid(id = factor(1:20), vis = factor(1:3))              # (by visit; mmrm sorts by subject)
  d$arm <- factor(ifelse(as.integer(d$id) <= 10, "A", "B"))
  d$y <- 10*as.integer(d$vis) + rnorm(20)[d$id] + rnorm(60)
  d$y[30] <- d$y[30] + 15
  m <- mmrm::mmrm(y ~ arm * vis + us(vis | id), d)
  r <- pm_std_resid(m)
  obs <- pm_resid_observed(m, 60)
  expect_equal(as.vector(obs), m$tmb_data$y_vector)
  expect_identical(attr(obs, "rows")[which.max(abs(r))], "30")
  expect_match(paste(format(as.data.frame(pm_check(m))), collapse = " "), "30 (", fixed = TRUE)
})

test_that("mmrm: CookD() by visit gives no distance where the lags of the covariance would change", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  d <- droplevels(mmrm::fev_data[!is.na(mmrm::fev_data$FEV1) & as.integer(mmrm::fev_data$USUBJID) <= 60, ])
  fit <- function(cv) mmrm::mmrm(as.formula(paste0("FEV1 ~ ARMCD * VISITN + ", cv, "(AVISIT | USUBJID)")), d)
  expect_warning(cd <- CookD(fit("ar1h"), group = "AVISIT", plot = FALSE), "lags of the covariance ar1h")
  expect_identical(unname(is.na(cd[paste0("VIS", 1:4)])), c(FALSE, TRUE, TRUE, FALSE))
  for (cv in c("ar1", "csh")) expect_false(anyNA(quiet(CookD(fit(cv), group = "AVISIT", plot = FALSE))))
})

test_that("mmrm: refits use the optimiser of the fit; a fit they do not reproduce stops", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  n0 <- mmrm::fev_data[!is.na(mmrm::fev_data$FEV1), ]
  n <- table(n0$USUBJID)
  set.seed(8)
  x <- droplevels(n0[n0$USUBJID %in% sample(names(n)[n >= 3], 12), ])
  # its likelihood has two maxima: nlminb stops at -104.19, mmrm's default at -103.19
  m <- mmrm::mmrm(FEV1 ~ ARMCD * AVISIT + us(AVISIT | USUBJID), x, optimizer = "nlminb")
  expect_equal(pm_mm_refit(m)$neg_log_lik, m$neg_log_lik, tolerance = 1e-6)
  p <- quiet(permmodels(m, perms = matrix(seq_len(nrow(x)), nrow(x), 3), type = "III"))
  expect_true(all(p$ANOVA$Perm_p_value == 1))
  m$neg_log_lik <- m$neg_log_lik + 1                                 # (as if the fit had stopped short)
  expect_error(bootmodels(m, nsim = 9), "another log-likelihood")
  expect_error(permmodels(m, nperm = 9), "another log-likelihood")
  expect_error(permmodels(m, nperm = 9, method = "raw"), "another log-likelihood")
})

test_that("mmrm: an offset stops (mmrm ignores it)", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  d <- droplevels(mmrm::fev_data[as.integer(mmrm::fev_data$USUBJID) <= 40, ])
  m <- quiet(mmrm::mmrm(FEV1 ~ ARMCD * AVISIT + offset(FEV1_BL) + ar1(AVISIT | USUBJID), d))
  for (f in list(varcomp, R2_model, bootmodels, permmodels, pm_check, function(m) predictmeans(m, "ARMCD"),
                 function(m) CookD(m, plot = FALSE), function(m) pm_joint(m, "ARMCD"), function(m) df_term(m, "ARMCD"),
                 function(m) contrastmeans(m, "ARMCD", ctrmatrix = c(1, -1)), residplot)) {
    expect_error(quiet(f(m)), "mmrm ignores offset")
  }
})

test_that("mmrm: the coefficient table of bootmodels() has the df of the fit, and says which covariance", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  d <- droplevels(mmrm::fev_data[as.integer(mmrm::fev_data$USUBJID) <= 40, ])
  for (a in list(c("Residual", "Asymptotic"), c("Between-Within", "Empirical"))) {
    m <- mmrm::mmrm(FEV1 ~ ARMCD * AVISIT + cs(AVISIT | USUBJID), d, method = a[1], vcov = a[2])
    b <- quiet(bootmodels(m, nsim = 9, seed = 1))
    expect_false(anyNA(b$COEFFICENTS[, "df"]))
    expect_identical(grepl("model-based covariance", b$notes$anova), a[2] == "Empirical")
  }
})

test_that("permmodels(): clear stops without a term to test or a reduced model", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  expect_error(permmodels(mgcv::gam(yield ~ s(nitro, k = 3), data = nlme::Oats), nperm = 9), "parametric terms")
  d <- droplevels(mmrm::fev_data[as.integer(mmrm::fev_data$USUBJID) <= 40 & !is.na(mmrm::fev_data$FEV1), ])
  m <- mmrm::mmrm(FEV1 ~ 0 + ARMCD + cs(AVISIT | USUBJID), d)
  g <- nlme::gls(FEV1 ~ 0 + ARMCD, d, correlation = nlme::corCompSymm(form = ~ 1 | USUBJID))
  for (f in list(m, g)) {
    expect_error(permmodels(f, nperm = 9), "nothing is left of the fixed part")
    expect_s3_class(quiet(permmodels(f, nperm = 9, refit = FALSE, seed = 1)), "pm_permmodels")
  }
})

test_that("advice mmrm_few_subjects: the level depends on the contrasts within subjects and the df method", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  set.seed(2)
  mk <- function(N, g, v = 4) {
    d <- data.frame(id = gl(N, v), arm = rep(factor(rep(letters[1:g], length.out = N)), each = v), vis = gl(v, 1, N*v))
    d$y <- rnorm(N*v) + rnorm(N)[d$id]
    d
  }
  text <- function(x) advice(x)$text[advice(x)$id == "mmrm_few_subjects"]
  fit <- function(d, ...) mmrm::mmrm(y ~ arm * vis + us(vis | id), d, ...)
  m5 <- fit(mk(20, 5))
  expect_length(text(quiet(pm_joint(m5, "arm"))), 0)                  # (means over the visits: exact)
  expect_length(text(quiet(pm_joint(m5, "arm:vis", by = "vis"))), 0)
  expect_length(text(quiet(pm_joint(m5, "vis"))), 1)
  expect_match(text(quiet(permmodels(fit(mk(20, 2)), nperm = 9, refit = FALSE, seed = 1))), "terms with 3 df")
  # interaction contrasts of 3 arms: 6 df, 3 contrasts within subjects (9.8% by simulation)
  m3 <- fit(mk(14, 3))
  cells <- quiet(predictmeans(m3, "arm:vis"))$means
  L <- t(vapply(1:6, function(i) {
    a <- c("b", "c")[(i - 1) %/% 3 + 1]
    t <- as.character((i - 1) %% 3 + 2)
    ((cells$arm == a) - (cells$arm == "a")) * ((cells$vis == t) - (cells$vis == "1"))
  }, numeric(12)))
  j <- quiet(contrastmeans(m3, "arm:vis", ctrmatrix = L, joint = TRUE, permlist = NULL))
  expect_match(text(j), "about 9%")
  # residual df: 14.2% by simulation; the formula 13.6%
  L2 <- cbind(0, 0, 0, 0, 0, diag(3))
  d2 <- mk(14, 2)
  r <- fit(d2, method = "Residual")
  a <- pm_advice_mmrm_joint(r, 3, 3, mmrm::df_md(r, L2)$denom_df)
  expect_match(a$text, "Residual df.*about 14%")
  expect_null(pm_advice_mmrm_joint(fit(d2, vcov = "Empirical-Jackknife"), 3, 3, 12))
  expect_match(pm_advice_mmrm_joint(fit(d2, vcov = "Empirical"), 3, 3, 12)$text, "more than about 9%")
})
