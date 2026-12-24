## Freedman-Lane permutations: Type III hypotheses whatever the contrasts of the fit, and gam fits (Rule 1 review of
## c16007e, 2026-12-24)

t3_data <- function() {
  set.seed(1)
  d <- expand.grid(A = factor(1:3), B = factor(1:2), r = 1:6)[-c(1, 2, 7, 20), ]
  d$x <- rnorm(nrow(d))
  d$b <- factor(d$r)
  d$y <- rnorm(nrow(d)) + as.numeric(d$A)*(d$B == 2) + 0.5*d$x
  d$cnt <- rpois(nrow(d), exp(1 + 0.2*as.numeric(d$A)))
  d
}

test_that("Type III permutation tests are of the F in the table, with treatment and sum-to-zero contrasts", {
  skip_on_cran()
  d <- t3_data()
  s <- list(A = "contr.sum", B = "contr.sum")
  P <- replicate(199, sample(nrow(d)))
  fits <- list(
    lm = function(ctr) lm(y ~ A*B + x, d, contrasts = ctr),
    glm = function(ctr) glm(cnt ~ A*B + x, poisson, d, contrasts = ctr),
    lmer = function(ctr) lme4::lmer(y ~ A*B + x + (1 | b), d, contrasts = ctr))
  for (k in names(fits)) for (rf in c(TRUE, FALSE)) {
    a <- quiet(permmodels(fits[[k]](NULL), type = "III", perms = P, refit = rf))$ANOVA
    b <- quiet(permmodels(fits[[k]](s), type = "III", perms = P, refit = rf))$ANOVA
    expect_equal(as.matrix(a), as.matrix(b), tolerance = 1e-3, info = paste(k, rf))
  }
  # by hand for lm: the residuals of the model without the sum-to-zero columns of A, permuted (Freedman and Lane)
  X <- model.matrix(~ A*B + x, d, contrasts.arg = s)
  red <- X[, attr(X, "assign") != 1]
  Fv <- function(y) {
    r1 <- sum(lm.fit(X, y)$residuals^2)
    (sum(lm.fit(red, y)$residuals^2) - r1)/2/(r1/(nrow(X) - ncol(X)))
  }
  f0 <- lm.fit(red, d$y)
  T <- apply(P, 2, function(p) Fv(f0$fitted.values + f0$residuals[p]))
  a <- quiet(permmodels(fits$lm(NULL), type = "III", perms = P))$ANOVA
  expect_equal(a["A", "Perm_p_value"], (sum(T >= Fv(d$y) - 1e-9) + 1)/200, tolerance = 1e-3)
  expect_equal(a["A", grep("^F", colnames(a))[1]], Fv(d$y), tolerance = 1e-3)
})

test_that("permmodels() of gam fits: bs = 're' is the random effect of lmer, estimates and SEs are the fit's", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  set.seed(2)
  n <- 96
  d <- data.frame(A = factor(rep(1:3, 32)), g = factor(rep(1:8, each = 12)), x = runif(n))
  d$y <- sin(5*d$x) + rnorm(8)[d$g] + 0.3*(d$A == 2) + rnorm(n)/2
  P <- replicate(99, sample(n))
  s <- mgcv::s
  a <- quiet(permmodels(mgcv::gam(y ~ A + x + s(g, bs = "re"), data = d, method = "REML"), perms = P))
  b <- quiet(permmodels(lme4::lmer(y ~ A + x + (1 | g), d), perms = P, refit = FALSE))
  expect_equal(a$ANOVA[["F value"]], b$ANOVA[["F value"]], tolerance = 1e-3)
  expect_equal(a$ANOVA$Perm_p_value, b$ANOVA$Perm_p_value, tolerance = 0.011)
  # a smooth, also with its own straight line in the formula (its SE was 4e13)
  for (f in list(y ~ A + s(x), y ~ A + x + s(x), y ~ A + s(x) + s(g, bs = "re"))) {
    m <- mgcv::gam(f, data = d, method = "REML")
    r <- quiet(permmodels(m, nperm = 9, seed = 1))
    est <- summary(m)$p.table
    expect_equal(unname(r$COEFFICENTS[c("A2", "A3"), 1:2]), unname(est[c("A2", "A3"), 1:2]), tolerance = 0.05)
    expect_true("A" %in% rownames(r$ANOVA) && is.finite(r$ANOVA["A", "Perm_p_value"]))
  }
  # its permutations in predictmeans(): the pairs of the parametric factor
  m <- mgcv::gam(y ~ A + s(x), data = d, method = "REML")
  pm <- quiet(predictmeans(m, "A", adj = "tukey", permlist = permmodels(m, nperm = 99, seed = 1)))
  expect_true(all(is.finite(pm$pairs$p.value)))
  # what cannot be done stops
  by <- mgcv::gam(y ~ A + s(x, by = A), data = d, method = "REML")
  pl <- quiet(permmodels(by, nperm = 9, seed = 1))
  expect_error(quiet(predictmeans(by, "A", atvar = NULL, permlist = pl)), "smooth terms")
  expect_error(quiet(permmodels(m, nperm = 9, robust = TRUE)), "lm, aov and glm")
  expect_error(quiet(permmodels(mgcv::gam(list(y ~ A + s(x), ~ 1), family = mgcv::gaulss(), data = d), nperm = 9)),
               "one linear predictor")
})
