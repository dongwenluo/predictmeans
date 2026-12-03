test_that("plot() draws what autoplot() returns, for every class with an autoplot() method", {
  m <- getNamespaceInfo("predictmeans", "S3methods")
  auto <- m[m[, 1] == "autoplot", 2]
  expect_setequal(setdiff(auto, m[m[, 1] == "plot", 2]), character(0))
  # the methods pass their arguments on and return the ggplot invisibly
  oats <- as.data.frame(nlme::Oats); oats$nitro <- factor(oats$nitro)
  pm <- predictmeans(lm(yield ~ nitro * Variety, data = oats), "nitro:Variety", pairwise = TRUE)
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
