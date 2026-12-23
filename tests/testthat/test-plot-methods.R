test_that("plot() draws what autoplot() returns, for every class with an autoplot() method", {
  m <- getNamespaceInfo("predictmeans", "S3methods")
  auto <- m[m[, 1] == "autoplot", 2]
  expect_setequal(setdiff(auto, m[m[, 1] == "plot", 2]), character(0))
  # the methods pass their arguments on and return the ggplot invisibly
  oats <- as.data.frame(nlme::Oats); oats$nitro <- factor(oats$nitro)
  pm <- predictmeans(lm(yield ~ nitro * Variety, data = oats), "nitro:Variety", adj = "none")
  pdf(NULL); on.exit(grDevices::dev.off())
  expect_invisible(p <- plot(pm, type = "bar", interval = "ci"))
  g <- ggplot2::autoplot(pm, type = "bar", interval = "ci")
  expect_identical(lapply(p$layers, function(l) class(l$geom)), lapply(g$layers, function(l) class(l$geom)))
  expect_equal(ggplot2::layer_data(p, 1), ggplot2::layer_data(g, 1))
  lung <- transform(survival::lung, sex = factor(sex))
  sm <- survmeans(survival::coxph(survival::Surv(time, status) ~ sex, data = lung), "sex")
  expect_invisible(ps <- plot(sm, limits = FALSE))
  expect_equal(ggplot2::layer_data(ps, 1), ggplot2::layer_data(ggplot2::autoplot(sm, limits = FALSE), 1))
  rp <- residplot(lm(yield ~ nitro * Variety, data = oats), plot = FALSE)
  expect_invisible(plot(rp))
})

test_that("plot() of contrasts, slopes, random effects, variance components, permutations and variograms", {
  skip_on_cran()
  O <- oats_fac()
  O$x <- as.numeric(as.character(O$nitro))
  m <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = O)
  mx <- lme4::lmer(yield ~ x * Variety + (1 | Block/Variety), data = O)
  res <- list(contrastmeans = quiet(contrastmeans(m, "nitro", ctrmatrix = "trt.vs.ctrl", adj = "none")),
              slopes = quiet(pm_slopes(mx, "x", "Variety")), ranef = quiet(se_ranef(m)), varcomp = quiet(varcomp(m)),
              permmodels = quiet(permmodels(lm(yield ~ nitro + Variety, O), nperm = 19, seed = 1)),
              permlmer = quiet(permlmer(lme4::lmer(yield ~ nitro + (1 | Block), O), m, nperm = 9, seed = 1)),
              variogram = quiet(residvariogram(lm(yield ~ nitro, O), plot = FALSE,
                                               coords = cbind(rep(1:12, 6), rep(1:6, each = 12)))))
  pdf(NULL)
  on.exit(grDevices::dev.off())
  for (n in names(res)) {
    expect_invisible(p <- plot(res[[n]]))
    expect_equal(quiet(ggplot2::layer_data(p, 1)), quiet(ggplot2::layer_data(ggplot2::autoplot(res[[n]]), 1)),
                 label = n)
  }
  v <- tidy(res$variogram)
  expect_identical(class(v), "data.frame")
  expect_equal(v$gamma, res$variogram$gamma)
})
