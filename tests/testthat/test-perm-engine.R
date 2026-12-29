## The shared permutation engine (R/perm-engine.R).

test_that("permutation indices: chunks give the same stream, seeds leave the user's stream alone", {
  s <- pm_perm_stream(7, seed = 3)
  chunked <- cbind(s(2), s(3))
  whole <- pm_perm_stream(7, seed = 3)(5)
  expect_identical(chunked, whole)
  expect_identical(dim(whole), c(7L, 5L))
  expect_true(all(apply(whole, 2, function(p) setequal(p, 1:7))))
  # same draws as set.seed() + sample.int(), the 1.x code
  set.seed(3)
  expect_identical(whole, vapply(1:5, function(i) sample.int(7), integer(7)))
  # with a seed the user's stream is not touched
  set.seed(10); a <- runif(1)
  set.seed(10); invisible(pm_perm_stream(7, seed = 3)(4)); b <- runif(1)
  expect_identical(a, b)
  # without one it draws from the user's stream
  set.seed(10); x <- pm_perm_stream(7)(2)
  set.seed(10); expect_identical(x, vapply(1:2, function(i) sample.int(7), integer(7)))
  expect_identical(dim(pm_perm_stream(1, seed = 1)(3)), c(1L, 3L))
})

test_that("p-values: +1 rule, exact, rounding, NAs", {
  sims <- rbind(c(1, 2, 3, 4), c(0, 0, 0, 5))
  expect_equal(pm_perm_p(c(2.5, 1), sims), c(3, 2) / 5)
  expect_equal(pm_perm_p(c(2.5, 1), sims, exact = TRUE), c(2, 1) / 4)
  # a row with an NA statistic is no longer the complete enumeration: +1 kept for that row only
  expect_equal(pm_perm_p(c(2.5, 1), rbind(c(1, 2, 3, NA), c(0, 0, 0, 5)), exact = TRUE), c(2/4, 1/4))
  # refits that failed: the +1 rule, with a warning
  expect_warning(expect_false(pm_perm_complete(TRUE, 2)), "2 refits failed")
  expect_true(pm_perm_complete(TRUE, 0))
  expect_false(pm_perm_complete(FALSE, 3))
  # vector of simulated values for one statistic
  expect_equal(pm_perm_p(2.5, c(1, 2, 3, 4)), 3 / 5)
  # noise below the rounding digits counts as a tie
  expect_equal(pm_perm_p(1e-9, c(0, 0, 0), digits = 4), 1)
  expect_equal(pm_perm_p(1e-9, c(0, 0, 0), digits = 12), 1 / 4)
  # NA simulated values are left out; an NA observed value gives NA
  expect_equal(pm_perm_p(2.5, c(1, NA, 3, 4)), 3 / 4)
  expect_identical(pm_perm_p(c(NA, 1), sims)[1], NA_real_)
  # no simulated values: no p-value (it was 1 before 2026-12-10, outside review F05)
  expect_true(is.na(pm_perm_p(1, numeric(0))))
})

test_that("refits: errors become failures and are counted", {
  res <- pm_perm_map(1:5, function(k) if (k %% 2 == 0) stop("boom") else k, ncore = 1)
  d <- pm_perm_drop(res)
  expect_identical(unlist(d$res), c(1L, 3L, 5L))
  expect_identical(d$failures, 2L)
  expect_identical(pm_perm_failnote(0), "")
  expect_match(pm_perm_failnote(2), "2 refits failed")
  skip_on_os("windows")
  skip_on_cran()
  expect_identical(pm_perm_map(1:4, function(k) k^2, ncore = 2), as.list((1:4)^2))
})

test_that("|t| of contrasts from a list of refits", {
  refits <- list(list(coef = c(1, 2, 3), vcov = diag(3)),
                 list(coef = c(-1, 0, 2), vcov = diag(c(1, 4, 9))))
  rK <- rbind(c(1, -1, 0), c(0, 1, -1))
  t1 <- abs(rK %*% refits[[1]]$coef) / sqrt(diag(rK %*% refits[[1]]$vcov %*% t(rK)))
  t2 <- abs(rK %*% refits[[2]]$coef) / sqrt(diag(rK %*% refits[[2]]$vcov %*% t(rK)))
  expect_equal(pm_perm_tstats(refits, rK), cbind(as.vector(t1), as.vector(t2)))
  expect_identical(dim(pm_perm_tstats(refits, rK[1, , drop = FALSE])), c(1L, 2L))
})

test_that("permmodels(): seeds, response variables, failures", {
  data(Drug, package = "predictmeans", envir = environment())
  m1 <- glm(cbind(R, N - R) ~ Drug + log10Dose, binomial, Drug)
  Drug$F <- Drug$N - Drug$R
  m2 <- glm(cbind(R, F) ~ Drug + log10Dose, binomial, Drug)
  r1 <- permmodels(m1, method = "raw", nperm = 19, seed = 1, ncore = 1)
  r2 <- permmodels(m2, method = "raw", nperm = 19, seed = 1, ncore = 1)
  # both columns of cbind(R, F) are permuted together (1.x permuted only F)
  expect_identical(r1$ANOVA$Perm_p_value, r2$ANOVA$Perm_p_value)
  expect_null(attr(r1, "failures"))
  # a transformed response is permuted on its variable, with 'data'
  Oats <- as.data.frame(nlme::Oats)
  m3 <- lm(log(yield) ~ nitro + Variety, Oats)
  r3 <- permmodels(m3, method = "raw", nperm = 19, seed = 1, ncore = 1, data = Oats)
  expect_true(all(as.numeric(r3$ANOVA[1:2, "Perm_p_value"]) > 0))
  # without 'data' the same, from the fit itself, also when its data are gone
  r4 <- permmodels(m3, method = "raw", nperm = 19, seed = 1, ncore = 1)
  expect_identical(r4$ANOVA$Perm_p_value, r3$ANOVA$Perm_p_value)
  gone <- Oats
  m4 <- lm(log(yield) ~ nitro + Variety, gone)
  rm(gone)
  r4 <- permmodels(m4, method = "raw", nperm = 19, seed = 1, ncore = 1)
  expect_identical(r4$ANOVA$Perm_p_value, r3$ANOVA$Perm_p_value)
  expect_error(permmodels(lm(cbind(yield, nitro) ~ Variety, Oats), method = "raw", nperm = 9, ncore = 1),
               "several responses")
  # a seed leaves the user's random number stream as it was
  set.seed(5); a <- runif(1)
  set.seed(5); invisible(permmodels(m3, method = "raw", nperm = 9, seed = 2, ncore = 1, data = Oats)); b <- runif(1)
  expect_identical(a, b)
})

test_that("permlmer() and bootmodels() keep the user's stream with a seed", {
  skip_on_cran()
  fm1 <- lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy)
  fm2 <- lme4::lmer(Reaction ~ Days + (Days || Subject), lme4::sleepstudy)
  set.seed(5); a <- runif(1)
  set.seed(5); p1 <- permlmer(fm1, fm2, nperm = 9, ncore = 1, seed = 3); b <- runif(1)
  expect_identical(a, b)
  expect_identical(p1$`Perm-p`[2], permlmer(fm1, fm2, nperm = 9, ncore = 1, seed = 3)$`Perm-p`[2])
  expect_null(attr(p1, "failures"))
})

test_that("refits work for models fitted in a function with formula and family variables", {
  Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
  fit_lmer <- function(f, d) lme4::lmer(f, data = d)
  m <- fit_lmer(yield ~ nitro + (1 | Block), Oats)
  r <- permmodels(m, method = "raw", nperm = 9, ncore = 1, seed = 1)
  expect_identical(length(r$permlist), 9L)
  data(Drug, package = "predictmeans", envir = environment())
  fit_glm <- function(f, fam, d) glm(f, family = fam, data = d)
  g <- fit_glm(cbind(R, N - R) ~ Drug + log10Dose, binomial, Drug)
  rg <- permmodels(g, method = "raw", nperm = 9, ncore = 1, seed = 1)
  expect_identical(length(rg$permlist), 9L)
})

test_that("exact = TRUE counts the observed statistic unless perms enumerate every permutation", {
  data("sleepstudy", package = "lme4", envir = environment())
  # random draws: exact = TRUE is ignored with a warning; p is never 0
  expect_snapshot(r <- permmodels(lm(Reaction ~ Days, sleepstudy), nperm = 19, seed = 1, exact = TRUE))
  expect_equal(r$COEFFICENTS["Days", "Perm_p_value"], 1/20)
  # all 24 permutations of 4 observations: the exact p-value, without the +1
  d4 <- data.frame(y = c(1.2, 3.1, 2.2, 5.3), x = 1:4)
  P <- do.call(cbind, perm_all(1:4))
  for (m in c("raw", "freedman-lane")) {
    e <- permmodels(lm(y ~ x, d4), perms = P, exact = TRUE, method = m)
    expect_equal(e$COEFFICENTS["x", "Perm_p_value"], 4/24, tolerance = 1e-3, label = m)
  }
  # repeated columns are not an enumeration (column 1, the identity, twice: 4 + 1 + 1 of 25 + 1)
  expect_snapshot(e <- permmodels(lm(y ~ x, d4), perms = cbind(P, P[, 1]), exact = TRUE, method = "raw"))
  expect_equal(e$COEFFICENTS["x", "Perm_p_value"], 6/26, tolerance = 1e-3)
})

test_that("permmodels() prints tiny model p-values as <1e-04 and notes the smallest attainable permutation p-value", {
  data("sleepstudy", package = "lme4", envir = environment())
  r <- permmodels(lm(Reaction ~ Days, sleepstudy), nperm = 19, seed = 1, method = "raw")
  # the stored tables keep numbers (scripts and tidy() read them)
  expect_type(r$COEFFICENTS[, "Pr(>|t|)"], "double")
  expect_equal(unname(r$COEFFICENTS["Days", "Pr(>|t|)"]), 0)
  expect_match(r$notes$coef, "smallest attainable p-value is 1/(19 + 1) = 0.05", fixed = TRUE)
  expect_match(r$notes$anova, "1/(19 + 1) = 0.05", fixed = TRUE)
  pt <- predictmeans:::pm_perm_print_table(r$COEFFICENTS)
  expect_identical(pt[["Pr(>|t|)"]], c("<1e-04", "<1e-04"))
  expect_identical(pt$Perm_p_value[1], "")                                           # the intercept: blank
  expect_equal(as.numeric(pt$Perm_p_value[2]), r$COEFFICENTS[2, "Perm_p_value"])     # floor, not rewritten
  expect_snapshot(print(r))
  # p-values above 1e-4 stay as they are; blanks stay blank
  tab <- data.frame(`Pr(>F)` = c(0.0276, 0, NA), check.names = FALSE)
  expect_identical(predictmeans:::pm_perm_print_table(tab)[["Pr(>F)"]], c("0.0276", "<1e-04", ""))
  # complete enumeration: the floor is 1/nperm
  r2 <- predictmeans:::pm_permmodels_result(list(), "a.", "b.", nperm = 24, exact = TRUE)
  expect_match(r2$notes$coef, "1/24 = 0.0417")
})

## Outside review of 2026-12-10, F05: no valid resampled statistic gives no p-value, never 1.
test_that("no valid draws: NA p-values, NA max-T, a stop when every refit failed", {
  expect_true(is.na(pm_perm_p(2, c(NA_real_, NA_real_))))
  expect_true(is.na(pm_perm_p(2, numeric(0))))
  expect_equal(pm_perm_p(c(2, 1), rbind(c(3, NA, 1), NA)), c(2/3, NA))
  expect_true(all(is.na(pm_perm_maxT(c(2, 3), matrix(NA_real_, 2, 4)))))
  expect_true(all(is.na(pm_perm_maxT(c(2, 3), matrix(NA_real_, 2, 4), stepdown = TRUE))))
  expect_error(pm_perm_drop(list(NULL, NULL)), "All 2 refits")
  expect_equal(pm_perm_drop(list(NULL, NULL), all_failed = "keep")$failures, 2)
  expect_equal(pm_perm_drop(list(NULL, 1))$failures, 1)
  # every refit fails inside the parallel map: the error reaches the user
  expect_error(pm_perm_drop(pm_perm_map(1:3, function(i) stop("no fit"))), "All 3 refits")
})

test_that("failed refits: advice when 5% or more are left out", {
  tab <- cbind(Estimate = 1, "Perm_p_value" = 0.2)
  out <- list(COEFFICENTS = tab)
  expect_null(pm_perm_advice(out, 999, failures = 10))
  a <- pm_perm_advice(out, 900, failures = 99)
  expect_equal(a$id, "failed_resamples")
  expect_match(a$text, "99 of 999 refits failed")
})

test_that("a refitted statistic near the observed one is the observed one", {
  obs <- c(4, 0.002)
  sims <- cbind(c(4 - 4e-4, 0.002 - 5e-6), c(3.99, 0.0019), c(4.001, 0.0021), c(NA, 1))
  z <- pm_perm_snap(sims, obs)
  expect_identical(z, cbind(obs, c(3.99, 0.0019), c(4, 0.0021), c(NA, 1), deparse.level = 0))
  expect_equal(pm_perm_p(obs, z), c(3/4, 4/5))
  expect_equal(pm_perm_p(obs, sims), c(2/4, 3/5))
})
