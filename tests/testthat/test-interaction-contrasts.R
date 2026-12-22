## Interaction contrasts (C2, dev/review-competitive-2026-12-22.md): emmeans' contrast(interaction = ).
ic_fit <- function() {
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  lm(yield ~ Block + nitro * Variety, data = Oats)
}

test_that("coefficients are products of one contrast per factor; estimates by hand", {
  fm <- ic_fit()
  K2 <- Kmatrix(fm, "nitro:Variety")
  ci <- contrast_family(K2, interaction = c("poly", "pairwise"), max_degree = 2)
  expect_equal(nrow(ci), 2 * 3)
  expect_true("linear by Golden Rain - Marvellous" %in% rownames(ci))
  expect_equal(unname(rowSums(ci)), rep(0, 6))
  # linear trend in Golden Rain minus that in Marvellous, by hand from the cell means
  m <- predictmeans(fm, "nitro:Variety")$means
  lin <- c(-3, -1, 1, 3)
  mu <- function(v) m$estimate[m$Variety == v][order(m$nitro[m$Variety == v])]
  cm <- contrastmeans(fm, "nitro:Variety", ctrmatrix = ci)$contrasts
  expect_equal(cm$estimate[cm$contrast == "linear by Golden Rain - Marvellous"],
               sum(lin * mu("Golden Rain")) - sum(lin * mu("Marvellous")), tolerance = 1e-10)
  expect_error(contrast_family(K2, interaction = "poly"), "one family per factor")
  expect_error(contrast_family(levels(nlme::Oats$Variety), interaction = "pairwise"), "needs a Kmatrix")
  # with by: the remaining factor's family alone
  cb <- contrast_family(predictmeans(lm(breaks ~ wool * tension, warpbreaks), "wool:tension"), by = "wool",
                        interaction = "trt.vs.ctrl")
  expect_equal(rownames(cb), c("A: M - L", "A: H - L", "B: M - L", "B: H - L"))
})

test_that("interaction contrasts equal emmeans contrast(interaction = )", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  fm <- ic_fit()
  K2 <- Kmatrix(fm, "nitro:Variety")
  emm <- emmeans::emmeans(fm, ~ nitro * Variety)
  for (fams in list(c("poly", "pairwise"), c("trt.vs.ctrl", "consec"), c("consec", "eff"))) {
    ci <- contrast_family(K2, interaction = fams)
    cm <- contrastmeans(fm, "nitro:Variety", ctrmatrix = ci)$contrasts
    e <- as.data.frame(emmeans::contrast(emm, interaction = fams))
    key <- paste(e[[1]], e[[2]], sep = " by ")
    i <- match(cm$contrast, key)
    expect_false(anyNA(i), info = paste(fams, collapse = ","))
    expect_equal(cm$estimate, e$estimate[i], tolerance = 1e-10, info = paste(fams, collapse = ","))
    expect_equal(cm$std.error, e$SE[i], tolerance = 1e-10)
  }
})
