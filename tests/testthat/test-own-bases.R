## predictmeans' own spline bases (bs = "os", "ztps", "user") in other fitters: with mgcv's sum-to-zero
## constraint (pm_sm_constraint()) gam, bam, gamm and gamm4 fit the model semireg() fits, and brms gets the
## intercept once (dev/review-splines-other-classes.md). semireg() builds them without the constraint.

own_bases_1d <- function() {
  set.seed(1)
  d <- data.frame(x = runif(150), f = gl(2, 1, 150))
  d$y <- sin(2 * pi * d$x) + (d$f == "2") + rnorm(150, sd = 0.3)
  d
}
own_bases_2d <- function() {
  set.seed(2)
  d <- cbind(expand.grid(col = 1:12, row = 1:10), trt = factor(sample(rep(1:6, 20))))
  d$y <- as.numeric(d$trt) / 2 + sin(d$col / 3) + cos(d$row / 4) + rnorm(120, sd = 0.3)
  d
}
own_curve <- function(m) {
  suppressMessages(covariatemeans(m, "f", covariate = "x", at = list(x = c(0.1, 0.3, 0.5, 0.7, 0.9))))$means
}
own_pairs <- function(m, cv) suppressMessages(predictmeans(m, "trt", adj = "none", covariate = cv))$pairs

test_that("gam and bam with bs = \"os\" fit semireg()'s model; semireg() keeps the unconstrained basis", {
  skip_on_cran()
  d <- own_bases_1d()
  sr <- suppressMessages(semireg(y ~ f + s(x, bs = "os"), data = d))
  ref <- own_curve(sr)
  g <- mgcv::gam(y ~ f + s(x, bs = "os"), data = d, method = "REML")
  expect_equal(g$rank, length(coef(g)))
  expect_equal(own_curve(g)$estimate, ref$estimate, tolerance = 1e-6)
  expect_equal(own_curve(g)$std.error, ref$std.error, tolerance = 1e-3)
  b <- mgcv::bam(y ~ f + s(x, bs = "os"), data = d, method = "REML")
  expect_equal(own_curve(b)$estimate, ref$estimate, tolerance = 1e-5)
  # semireg: the constant and x stay in the basis, no constraint absorbed
  sm <- sr$smooths$sms[[1]]
  expect_equal(nrow(sm$C), 0)
  expect_null(sm$qrc)
})

test_that("bs = \"ztps\" and bs = \"user\" in gam give semireg()'s treatment differences", {
  skip_on_cran()
  d <- own_bases_2d()
  fo <- list(y ~ trt + s(col, row, bs = "ztps"),
             y ~ trt + s(col, bs = "user", xt = list(basis = function(x) sapply(c(3, 6, 9), function(k) pmax(x - k, 0)^3))))
  cv <- list(c(col = 6.5, row = 5.5), c(col = 6.5))
  for (i in seq_along(fo)) {
    ref <- own_pairs(suppressMessages(semireg(fo[[i]], data = d)), cv[[i]])
    g <- mgcv::gam(fo[[i]], data = d, method = "REML")
    expect_equal(own_pairs(g, cv[[i]])$estimate, ref$estimate, tolerance = 1e-6)
  }
})

test_that("a user basis with a penalty whose unpenalised part holds the constant is constrained outside semireg", {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  set.seed(5)
  dp <- data.frame(x = runif(150, 0, 3), g = factor(rep(c("a", "b"), 75)))
  dp$y <- sin(2 * dp$x) + 0.5 * (dp$g == "b") + rnorm(150, 0, 0.3)
  kn <- seq(-0.75, 3.75, by = 0.25)
  bsp <- function(x) splines::splineDesign(kn, x, ord = 4, outer.ok = TRUE)
  P2 <- crossprod(diff(diag(length(kn) - 4), differences = 2))
  fo <- y ~ g + s(x, bs = "user", xt = list(basis = bsp, penalty = P2))
  mm <- function(m) suppressMessages(predictmeans(m, "g", covariate = c(x = 1.5)))$means$estimate
  ref <- mm(suppressMessages(semireg(fo, data = dp)))
  g <- mgcv::gam(fo, data = dp, method = "REML")
  expect_equal(g$rank, length(coef(g)))
  expect_equal(mm(g), ref, tolerance = 1e-6)
  expect_equal(mm(gamm4::gamm4(fo, data = dp)$gam), ref, tolerance = 1e-6)
  # an identity penalty (iid coefficients) leaves nothing unpenalised: no constraint
  sm <- mgcv::smoothCon(mgcv::s(x, bs = "user", xt = list(basis = bsp, null = "none")), data = dp)[[1]]
  expect_equal(nrow(sm$C), 0)
})

test_that("gamm and gamm4 fit models with bs = \"os\"", {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  d <- own_bases_1d()
  ref <- own_curve(suppressMessages(semireg(y ~ f + s(x, bs = "os"), data = d)))
  g4 <- gamm4::gamm4(y ~ f + s(x, bs = "os"), data = d, REML = TRUE)
  expect_equal(own_curve(g4$gam)$estimate, ref$estimate, tolerance = 1e-6)
  gm <- mgcv::gamm(y ~ f + s(x, bs = "os"), data = d)
  expect_equal(own_curve(gm$gam)$estimate, ref$estimate, tolerance = 1e-3)
})

test_that("brms gets the intercept once with bs = \"os\"", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- own_bases_1d()
  sd <- brms::make_standata(y ~ f + s(x, bs = "os"), data = d)
  expect_equal(ncol(sd$Xs), 1)
  expect_gt(stats::sd(sd$Xs[, 1]), 0)
})

## lvis and pspline2d: outside semireg the basis's constant has coefficient 0 (pm_psp_constraint()); their
## random-effect form follows mgcv's (trans.D/trans.U, type 1 for gamm()).
own_psp_formulas <- function() {
  grid <- list(col = 1:12, row = 1:10)
  list(lvis = y ~ trt + col * row + s(col, row, bs = "lvis", xt = list(grid = grid)),
       semi = y ~ trt + s(col, row, bs = "pspline2d", xt = list(grid = grid, nseg = c(6, 4), penalty = "semiconstrained")),
       lvis1 = y ~ trt + s(col, bs = "lvis", xt = list(grid = 1:12)),
       psp1 = y ~ trt + s(col, bs = "pspline2d", xt = list(grid = 1:12)))
}

test_that("gam and gamm4 with bs = \"lvis\" or \"pspline2d\" fit semireg()'s model", {
  skip_on_cran()
  skip_if_not_installed("gamm4")
  d <- own_bases_2d()
  fo <- own_psp_formulas()
  for (nm in names(fo)) {
    cv <- if (grepl("1$", nm)) c(col = 6.5) else c(col = 6.5, row = 5.5)
    sr <- suppressMessages(semireg(fo[[nm]], data = d))
    ref <- own_pairs(sr, cv)
    g <- mgcv::gam(fo[[nm]], data = d, method = "REML")
    expect_equal(g$rank, length(coef(g)))
    expect_equal(-as.numeric(g$gcv.ubre), as.numeric(stats::logLik(sr$semer)), tolerance = 1e-6)
    expect_equal(own_pairs(g, cv)$estimate, ref$estimate, tolerance = 1e-5)
    g4 <- gamm4::gamm4(fo[[nm]], data = d, REML = TRUE)
    expect_equal(own_pairs(g4$gam, cv)$estimate, ref$estimate, tolerance = 1e-5)
    # the SEs too (pen.ind in the order of gamm4's coefficients; review of 2026-12-23: up to 1.4 times gam's)
    expect_equal(own_pairs(g4$gam, cv)$std.error, own_pairs(g, cv)$std.error, tolerance = 1e-4)
  }
  # gamm4 with a factor 'by' (each level's blocks need their own term names)
  d$half <- factor(ifelse(d$row <= 5, "a", "b"))
  fb <- y ~ trt + half + s(col, by = half, bs = "lvis", xt = list(grid = 1:12))
  g4 <- gamm4::gamm4(fb, data = d, REML = TRUE)
  expect_equal(as.numeric(stats::logLik(g4$mer)), -as.numeric(mgcv::gam(fb, data = d, method = "REML")$gcv.ubre),
               tolerance = 1e-6)
  # semireg's own build makes no dense q x q permutation (it reads trans.A)
  op <- predictmeans:::pm_psp_state$semireg
  assign("semireg", TRUE, envir = predictmeans:::pm_psp_state)
  sm <- mgcv::smoothCon(mgcv::s(col, bs = "lvis", xt = list(grid = 1:12)), data = d)[[1]]
  r <- mgcv::smooth2random(sm, character(0), type = 2)
  assign("semireg", op, envir = predictmeans:::pm_psp_state)
  expect_null(r$trans.U)
  expect_identical(names(r$rand), names(sm$S))
})

test_that("gamm fits bs = \"lvis\" (nlme form of the random effects)", {
  skip_on_cran()
  d <- own_bases_2d()
  fo <- own_psp_formulas()$lvis1
  g <- mgcv::gam(fo, data = d, method = "REML")
  m <- mgcv::gamm(fo, data = d)
  # gamm stops within nlme's tolerance of the REML optimum, as it does for mgcv's own bases
  expect_equal(unname(m$gam$sp), unname(g$sp), tolerance = 0.05)
})

## A spline basis given as a random-effect matrix (P3): predictmeans sees the fixed part only, and says so
test_that("a numeric matrix in a random term gives advice random_matrix (lme, lmer, glmmTMB), and nothing else", {
  skip_on_cran()
  d <- own_bases_1d()
  d$one <- factor(1)
  d$g <- gl(10, 15)
  d$Zx <- ZOSull(d$x, intKnots = stats::quantile(unique(d$x), (1:20) / 21), range.x = c(-0.01, 1.01))
  ml <- nlme::lme(y ~ f + x, random = list(one = nlme::pdIdent(~ Zx - 1)), data = d)
  ids <- function(r) advice(r)$id
  a <- advice(covariatemeans(ml, "f", covariate = "x"))
  expect_true("random_matrix" %in% a$id)
  expect_match(a$text[a$id == "random_matrix"], "Zx uses a numeric matrix.*spline of 'x'.*straight-line")
  expect_identical(a$level[a$id == "random_matrix"], "caution")
  pm <- advice(predictmeans(ml, "f", covariate = c(x = 0.5)))
  expect_match(pm$text[pm$id == "random_matrix"], "hold it at 0")
  expect_identical(pm$level[pm$id == "random_matrix"], "note")
  expect_false("few_re_levels" %in% pm$id)          # the one-level group only carries the basis
  expect_true("random_matrix" %in% ids(pm_slopes(ml, "x", "f", at = 0.5)))
  d$Z3 <- d$Zx[, 1:3]
  mm <- suppressMessages(lme4::lmer(y ~ f + x + (0 + Z3 | one), data = d,
                                    control = lme4::lmerControl(check.nlev.gtr.1 = "ignore")))
  expect_identical(as.vector(pm_matrix_random(mm)), "Z3")
  expect_identical(attr(pm_matrix_random(mm), "groups"), "one")
  # random regression: a matrix in a group of many levels is each subject's deviation from the fixed curve
  d$L <- stats::poly(d$x, 2)
  expect_length(pm_matrix_random(suppressMessages(lme4::lmer(y ~ f + x + (0 + L | g), data = d))), 0)
  expect_length(pm_matrix_random(nlme::lme(y ~ f + x, random = list(g = nlme::pdDiag(~ L - 1)), data = d)), 0)
  # not for a random slope, a random intercept or a semireg fit
  expect_length(pm_matrix_random(lme4::lmer(y ~ f + x + (x | g), data = d)), 0)
  expect_length(pm_matrix_random(nlme::lme(y ~ f + x, random = ~ 1 | g, data = d)), 0)
  expect_length(pm_matrix_random(suppressMessages(semireg(y ~ f + s(x, bs = "os"), data = d))$semer), 0)
})

test_that("glmmTMB with homdiag(0 + Z | g) gives advice random_matrix", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- own_bases_1d()
  d$one <- factor(1)
  d$Zx <- ZOSull(d$x, intKnots = stats::quantile(unique(d$x), (1:20) / 21), range.x = c(-0.01, 1.01))
  mt <- glmmTMB::glmmTMB(y ~ f + x + homdiag(0 + Zx | one), data = d, REML = TRUE)
  expect_true("random_matrix" %in% advice(covariatemeans(mt, "f", covariate = "x"))$id)
})
