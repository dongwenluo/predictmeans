## contrastmeans() adjusts within each group of contrast_family(by = ) (A3, dev/review-competitive-2026-12-22.md).
## Reference: emmeans' contrast() with 'by' (adjusts within each by group).
cf_fit <- function() {
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  lm(yield ~ Block + nitro * Variety, data = Oats)
}

test_that("adjustment within each group: holm, bonferroni, sidak, scheffe as emmeans by; one family without the mark", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  fm <- cf_fit()
  K2 <- Kmatrix(fm, "nitro:Variety")
  cf <- contrast_family(K2, "trt.vs.ctrl", by = "Variety")
  expect_equal(attr(cf, "family_by"), "Variety")
  emm <- emmeans::emmeans(fm, ~ nitro | Variety)
  for (a in c("holm", "bonferroni", "sidak", "scheffe")) {
    cm <- contrastmeans(fm, "nitro:Variety", ctrmatrix = cf, adj = a)
    e <- as.data.frame(summary(emmeans::contrast(emm, "trt.vs.ctrl"), adjust = a))
    key <- paste0(e$Variety, ": ", gsub("nitro", "", e$contrast))
    expect_equal(cm$contrasts$p.adj, e$p.value[match(cm$contrasts$contrast, key)], tolerance = 1e-8, info = a)
  }
  # simultaneous limits within each group (bonferroni: level/(2 m), m = 3 per group)
  cb <- contrastmeans(fm, "nitro:Variety", ctrmatrix = cf, adj = "bonferroni")
  tab <- cb$contrasts
  expect_equal(tab$adj.conf.high - tab$estimate, qt(1 - 0.05/6, tab$df)*tab$std.error, tolerance = 1e-10)
  expect_match(paste(capture.output(print(cb)), collapse = " "), "within each level of Variety (3 families)", fixed = TRUE)
  # without the mark: all 9 rows one family
  cf1 <- cf
  attr(cf1, "family") <- NULL
  c1 <- contrastmeans(fm, "nitro:Variety", ctrmatrix = cf1, adj = "bonferroni")$contrasts
  expect_equal(c1$p.adj, pmin(1, 9*c1$p.value), tolerance = 1e-12)
  expect_equal(cb$contrasts$p.adj, pmin(1, 3*cb$contrasts$p.value), tolerance = 1e-12)
})

test_that("mvt within each group agrees with emmeans to the integration error", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  skip_if_not_installed("mvtnorm")
  fm <- cf_fit()
  cf <- contrast_family(Kmatrix(fm, "nitro:Variety"), "trt.vs.ctrl", by = "Variety")
  set.seed(1)
  cm <- contrastmeans(fm, "nitro:Variety", ctrmatrix = cf, adj = "mvt")$contrasts
  set.seed(1)
  e <- as.data.frame(summary(emmeans::contrast(emmeans::emmeans(fm, ~ nitro | Variety), "trt.vs.ctrl"), adjust = "mvt"))
  key <- paste0(e$Variety, ": ", gsub("nitro", "", e$contrast))
  expect_equal(cm$p.adj, e$p.value[match(cm$contrast, key)], tolerance = 2e-3)
})

test_that("permutation p-values are adjusted within each group too", {
  skip_on_cran()
  fm <- cf_fit()
  cf <- contrast_family(Kmatrix(fm, "nitro:Variety"), "trt.vs.ctrl", by = "Variety")
  pl <- suppressMessages(permmodels(fm, nperm = 49, seed = 1, ncore = 1))
  cp <- suppressMessages(contrastmeans(fm, "nitro:Variety", ctrmatrix = cf, adj = "bonferroni", permlist = pl))$contrasts
  expect_equal(cp$p.adj, pmin(1, 3*cp$p.value), tolerance = 1e-12)
})
