# sommer fits (mmes, and the deprecated mmer): single-trait gaussian means from the fit's fixed effects, the
# covariance from sommer's predict(), containment df (R/adapter-sommer.R). References: sommer's own predict() of the
# means, and lmer() of the same model (its unadjusted covariance and containment df).

pm_som_fit <- function(expr) {
  out <- NULL
  utils::capture.output(out <- suppressMessages(suppressWarnings(expr)))
  out
}

test_that("mmes: means equal sommer's predict(); SEs and df equal lmer's with containment df", {
  skip_on_cran()
  skip_if_not_installed("sommer", minimum_version = "4.4")
  data("DT_example", package = "enhancer", envir = environment())
  vsm <- sommer::vsm; ism <- sommer::ism; dsm <- sommer::dsm      # (the formula functions, without attaching sommer)
  d <- DT_example
  m <- pm_som_fit(sommer::mmes(Yield ~ Env, random = ~ vsm(ism(Name)) + vsm(ism(Env:Name)),
                               rcov = ~ vsm(ism(units)), data = d))
  p <- predictmeans(m, "Env")
  pv <- pm_som_fit(predict(m, D = "Env"))$pvals
  expect_equal(p$means$estimate, unname(pv$predicted.value), tolerance = 1e-8)
  expect_equal(p$means$std.error, unname(pv$std.error), tolerance = 1e-8)
  expect_equal(p$settings$df_method, "containment")
  l <- lme4::lmer(Yield ~ Env + (1 | Name) + (1 | Env:Name), data = d)
  pl <- predictmeans(l, "Env", df_method = "containment")
  expect_equal(p$means$df, pl$means$df)
  expect_equal(p$means$std.error, pl$means$std.error, tolerance = 1e-4)    # (variance components to ~1e-5)
  # a difference of means: the coefficient and its SE from the same covariance
  ct <- contrastmeans(m, "Env", ctrmatrix = c(CA.2011 = -1, CA.2012 = 1))
  expect_equal(ct$contrasts$estimate, unname(pm_coef(m)[2]), tolerance = 1e-8)
  expect_equal(ct$contrasts$std.error, sqrt(pm_vcov(m)[2, 2]), tolerance = 1e-8)
  jt <- pm_joint(m, "Env")
  expect_equal(jt$df1, 2)
  expect_equal(jt$df2, 51)
  # other contrasts at prediction time with the same column names (helmert and sum: Env1, Env2): a stop, not wrong means
  op <- options(contrasts = c("contr.helmert", "contr.poly"))
  mh <- pm_som_fit(sommer::mmes(Yield ~ Env, random = ~ vsm(ism(Name)), rcov = ~ vsm(ism(units)), data = d))
  options(contrasts = c("contr.sum", "contr.poly"))
  expect_error(predictmeans(mh, "Env"), "differs from the one built now")
  options(op)
  # functions that refit or use residuals: a clear stop
  expect_error(residplot(m, plot = FALSE), "For class 'mmes' \\(a sommer mixed model\\) predictmeans gives means")
  expect_error(varcomp(m), "sommer's own summary")
})

test_that("mmes: a covariate and two factors; the deprecated mmer gives the same means", {
  skip_on_cran()
  skip_if_not_installed("sommer", minimum_version = "4.4")
  data("DT_example", package = "enhancer", envir = environment())
  vsm <- sommer::vsm; ism <- sommer::ism; dsm <- sommer::dsm      # (the formula functions, without attaching sommer)
  d <- DT_example
  set.seed(3); d$x <- rnorm(nrow(d)); d$B <- factor(rep(c("p", "q"), length.out = nrow(d)))
  m <- pm_som_fit(sommer::mmes(Yield ~ Env * B + x, random = ~ vsm(ism(Name)), rcov = ~ vsm(ism(units)), data = d))
  p <- predictmeans(m, "Env:B")
  X <- stats::model.matrix(~ Env * B + x, expand.grid(Env = levels(factor(d$Env)), B = c("p", "q"), x = mean(d$x)))
  b <- pm_coef(m)
  expect_equal(p$means$estimate, as.vector(X %*% b)[order(rep(1:3, 2), rep(1:2, each = 3))], tolerance = 1e-8)
  expect_equal(p$means$std.error, unname(sqrt(rowSums((X %*% pm_vcov(m)) * X)))[order(rep(1:3, 2), rep(1:2, each = 3))],
               tolerance = 1e-8)
  sl <- pm_slopes(m, "x", "Env")
  expect_equal(sl$slopes$estimate, rep(unname(b["x"]), 3), tolerance = 1e-8)
  mm <- pm_som_fit(sommer::mmer(Yield ~ Env, random = ~ Name + Env:Name, rcov = ~ units, data = d))
  me <- pm_som_fit(sommer::mmes(Yield ~ Env, random = ~ vsm(ism(Name)) + vsm(ism(Env:Name)),
                                rcov = ~ vsm(ism(units)), data = d))
  expect_equal(predictmeans(mm, "Env")$means$estimate, predictmeans(me, "Env")$means$estimate, tolerance = 1e-5)
  expect_equal(predictmeans(mm, "Env")$means$df, predictmeans(me, "Env")$means$df)
})

test_that("containment from the data: plots labelled 1..12 (not within treatment) give the whole-plot df", {
  skip_on_cran()
  skip_if_not_installed("sommer", minimum_version = "4.4")
  vsm <- sommer::vsm; ism <- sommer::ism
  set.seed(7)
  d <- expand.grid(sub = 1:5, rep = 1:3, trt = factor(LETTERS[1:4]))
  d$plot <- factor(as.integer(interaction(d$trt, d$rep)))
  d$y <- as.numeric(d$trt) + stats::rnorm(12)[d$plot] + stats::rnorm(60)
  d <- d[-c(3, 17, 30, 44), ]
  m <- pm_som_fit(sommer::mmes(y ~ trt, random = ~ vsm(ism(plot)), rcov = ~ vsm(ism(units)), data = d))
  expect_equal(predictmeans(m, "trt")$means$df, rep(8, 4))          # 12 plots - 4 treatments (was 44)
  # the same rule for lmer: plot or trt:rep coding, both 8; Kenward-Roger 7.9-8.0
  l <- lme4::lmer(y ~ trt + (1 | plot), data = d)
  expect_equal(predictmeans(l, "trt", df_method = "containment")$means$df, rep(8, 4))
  expect_equal(predictmeans(l, "trt")$means$df, rep(8, 4), tolerance = 0.02)
  d$rp <- factor(d$rep)
  l2 <- lme4::lmer(y ~ trt + (1 | trt:rp), data = d)
  expect_equal(predictmeans(l2, "trt", df_method = "containment")$means$df, rep(8, 4))
})

test_that("mmes with a relationship matrix (Gu): means equal sommer's predict()", {
  skip_on_cran()
  skip_if_not_installed("sommer", minimum_version = "4.4")
  data("DT_example", package = "enhancer", envir = environment())
  vsm <- sommer::vsm; ism <- sommer::ism
  d <- DT_example
  nm <- levels(factor(d$Name))
  set.seed(8)
  G <- crossprod(matrix(stats::rnorm(length(nm) * 60), 60)) / 60 + diag(0.1, length(nm))
  dimnames(G) <- list(nm, nm)
  Gi <- solve(G); attr(Gi, "inverse") <- TRUE                    # (sommer's Henderson solver takes the inverse)
  m <- pm_som_fit(sommer::mmes(Yield ~ Env, random = ~ vsm(ism(Name), Gu = Gi), rcov = ~ vsm(ism(units)), data = d))
  p <- predictmeans(m, "Env")
  pv <- pm_som_fit(predict(m, D = "Env"))$pvals
  expect_equal(p$means$estimate, unname(pv$predicted.value), tolerance = 1e-8)
  expect_equal(p$means$std.error, unname(pv$std.error), tolerance = 1e-8)
})

test_that("mmes: dropped columns are not estimable; other df methods warn; a non-factor random term gives z", {
  skip_on_cran()
  skip_if_not_installed("sommer", minimum_version = "4.4")
  data("DT_example", package = "enhancer", envir = environment())
  vsm <- sommer::vsm; ism <- sommer::ism; dsm <- sommer::dsm      # (the formula functions, without attaching sommer)
  d <- DT_example
  d$Year <- factor(d$Year)
  m <- pm_som_fit(sommer::mmes(Yield ~ Env + Year, random = ~ vsm(ism(Name)), rcov = ~ vsm(ism(units)), data = d,
                               control = sommer::mmes_control(representation = list(fixedRank = "drop"))))
  b <- pm_coef(m)
  expect_true(all(is.na(b[c("Year2012", "Year2013")])))
  # the covariance of the kept coefficients = that of the fit without the dropped columns
  m0 <- pm_som_fit(sommer::mmes(Yield ~ Env, random = ~ vsm(ism(Name)), rcov = ~ vsm(ism(units)), data = d))
  expect_equal(pm_vcov(m), pm_vcov(m0), tolerance = 1e-6)
  expect_warning(p1 <- predictmeans(m, "Env"), "'Env' and 'Year' are confounded")   # (the same partition here)
  expect_equal(p1$means$std.error, predictmeans(m0, "Env")$means$std.error, tolerance = 1e-6)
  expect_warning(predictmeans(m0, "Env", df_method = "Kenward-Roger"), "not available for sommer fits")
  set.seed(4); d$x <- rnorm(nrow(d))
  m2 <- pm_som_fit(sommer::mmes(Yield ~ Env, random = ~ vsm(ism(Name)) + vsm(dsm(x), ism(Name)),
                                rcov = ~ vsm(ism(units)), data = d))
  p2 <- predictmeans(m2, "Env")
  expect_true(all(is.infinite(p2$means$df)))
  expect_true("sommer_df" %in% advice(p2)$id)
})

test_that("mmes with a spline basis as a random matrix gives advice random_matrix", {
  skip_on_cran()
  skip_if_not_installed("sommer", minimum_version = "4.4")
  vsm <- sommer::vsm; ism <- sommer::ism
  set.seed(1)
  d <- data.frame(x = runif(150), f = gl(2, 1, 150), g = gl(10, 15))
  d$y <- sin(2 * pi * d$x) + (d$f == "2") + rnorm(150, sd = 0.3)
  Zx <- ZOSull(d$x, intKnots = stats::quantile(unique(d$x), (1:20) / 21), range.x = c(-0.01, 1.01))
  m <- pm_som_fit(sommer::mmes(y ~ f + x, random = ~ vsm(ism(Zx)) + g, rcov = ~ units, data = d))
  expect_identical(as.vector(pm_matrix_random(m)), "Zx")                  # found from the fit, not from this environment
  expect_true("random_matrix" %in% advice(pm_som_fit(covariatemeans(m, "f", covariate = "x")))$id)
  m2 <- pm_som_fit(sommer::mmes(y ~ f + x, random = ~ g, rcov = ~ units, data = d))
  expect_length(pm_matrix_random(m2), 0)
})
