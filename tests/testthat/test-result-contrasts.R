## contrastmeans() and pm_joint() of a predictmeans() result (C1): the numbers of the model, df included.
rc_check <- function(fit, term, C, info, joint = TRUE, ...) {
  pm <- predictmeans(fit, term, ...)
  f <- tempfile(fileext = ".rds")
  saveRDS(pm, f)
  pm2 <- readRDS(f)                                  # (no model needed)
  a <- contrastmeans(fit, term, ctrmatrix = C, adj = "holm", ...)$contrasts
  b <- contrastmeans(pm2, ctrmatrix = C, adj = "holm")$contrasts
  cols <- intersect(c("estimate", "std.error", "df", "statistic", "p.value", "p.adj", "conf.low", "adj.conf.low"),
                    names(a))
  expect_equal(b[cols], a[cols], tolerance = 1e-10, info = info)
  if (joint) {
    ja <- pm_joint(fit, term, ctrmatrix = C, ...)
    jb <- pm_joint(pm2, ctrmatrix = C)
    expect_equal(unlist(jb[c("df1", "df2", "statistic", "p.value")]), unlist(ja[c("df1", "df2", "statistic", "p.value")]),
                 tolerance = 1e-10, info = paste(info, "joint"))
  }
}

test_that("lm, glm and gam: the residual (or asymptotic) df", {
  skip_on_cran()
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  fm <- lm(yield ~ Block + nitro * Variety, data = Oats)
  C <- contrast_family(Kmatrix(fm, "nitro:Variety"), interaction = c("poly", "pairwise"), max_degree = 2)
  rc_check(fm, "nitro:Variety", C, "lm")
  g <- glm(breaks ~ wool * tension, poisson, data = warpbreaks)
  rc_check(g, "tension", contrast_family(Kmatrix(g, "tension"), "pairwise"), "glm")
  gm <- mgcv::gam(breaks ~ wool + tension + s(rep(1:9, 6), k = 4), family = poisson, data = warpbreaks)
  rc_check(gm, "tension", contrast_family(Kmatrix(gm, "tension"), "trt.vs.ctrl"), "gam")
})

test_that("lmer (Kenward-Roger, Satterthwaite, containment), lme and gls: the model's df", {
  skip_on_cran()
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats)
  K2 <- Kmatrix(fm, "nitro:Variety")
  C <- contrast_family(K2, "poly", by = "Variety", max_degree = 2)
  rc_check(fm, "nitro:Variety", C, "lmer KR")
  rc_check(fm, "nitro:Variety", C, "lmer S", df_method = "Satterthwaite")
  rc_check(fm, "nitro:Variety", C, "lmer containment", df_method = "containment")
  # by-families and atvar ordering of the result
  pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety")
  a <- contrastmeans(fm, "nitro:Variety", ctrmatrix = C, adj = "bonferroni")$contrasts
  b <- contrastmeans(pm, ctrmatrix = C, adj = "bonferroni")$contrasts
  expect_equal(b$p.adj, a$p.adj, tolerance = 1e-10)
  # slices: pm_joint(by =) of the result = of the model
  ja <- pm_joint(fm, "nitro:Variety", by = "Variety")
  jb <- pm_joint(pm, by = "Variety")
  expect_equal(jb$df2, ja$df2, tolerance = 1e-10)
  expect_equal(jb$statistic, ja$statistic, tolerance = 1e-10)
  l <- nlme::lme(yield ~ nitro * Variety, random = ~ 1 | Block/Variety, data = Oats)
  rc_check(l, "nitro:Variety", C, "lme KR")
  gl <- nlme::gls(yield ~ nitro * Variety, correlation = nlme::corCompSymm(form = ~ 1 | Block), data = Oats)
  rc_check(gl, "nitro:Variety", C, "gls KR")
  gg <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), binomial, data = lme4::cbpp)
  rc_check(gg, "period", contrast_family(Kmatrix(gg, "period"), "consec"), "glmer")
})

test_that("a result without a df basis asks for the model; settings can't be changed", {
  fm <- lm(breaks ~ wool * tension, data = warpbreaks)
  pm <- predictmeans(fm, "tension")
  C <- rbind("L - M" = c(1, -1, 0))
  expect_error(contrastmeans(pm, ctrmatrix = C, df_method = "residual"), "can't be given here")
  expect_error(contrastmeans(pm, "wool", ctrmatrix = C), "holds the means of")
  attr(pm, "df_basis") <- NULL
  expect_error(contrastmeans(pm, ctrmatrix = C), "Pass the model and the term instead")
  expect_error(pm_joint(pm), "Pass the model and the term instead")
})

test_that("a user df: the joint test of the model path, pm_joint() and the result path agree", {
  skip_on_cran()
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  fl <- lm(yield ~ nitro * Variety + Block, data = Oats)
  C <- rbind(c(1, -1, 0, 0), c(0, 1, -1, 0), c(1, 1, -1, -1))
  colnames(C) <- c("0", "0.2", "0.4", "0.6")
  a <- contrastmeans(predictmeans(fl, "nitro", adj = "none", df_method = 12), ctrmatrix = C, joint = TRUE)$joint
  b <- contrastmeans(fl, "nitro", ctrmatrix = C, joint = TRUE, df_method = 12)$joint
  j <- pm_joint(fl, "nitro", df_method = 12)
  expect_equal(b$df2, 12)
  expect_equal(unlist(a[c("df1", "df2", "statistic", "p.value")]), unlist(b[c("df1", "df2", "statistic", "p.value")]),
               tolerance = 1e-10)
  expect_equal(j$df2, 12)
  expect_identical(attr(j, "df_method"), "user")
})

test_that("results of other functions stop with 'pass the model'", {
  fm <- lm(breaks ~ wool + tension, data = warpbreaks)
  cm <- contrastmeans(fm, "tension", ctrmatrix = rbind(c(1, -1, 0)))
  expect_error(contrastmeans(cm, ctrmatrix = rbind(c(1, -1, 0))), "not a contrastmeans result")
  expect_error(pm_joint(structure(list(), class = "pm_bayesmeans"), "tension"), "not a pm_bayesmeans result")
})

test_that("KR and Satterthwaite pieces in the space of the means: the model path's df, a smaller basis", {
  skip_on_cran()
  set.seed(19)
  d <- expand.grid(A = factor(1:6), B = factor(1:4), blk = factor(1:5))
  d$y <- rnorm(nrow(d)) + rnorm(5)[d$blk] + rnorm(30)[interaction(d$blk, d$A)]
  fm <- lme4::lmer(y ~ A * B + (1 | blk/A), data = d)
  C <- rbind(c(1, -1, 0, 0, 0, 0), c(1, 1, -2, 0, 0, 0), c(1, 1, 1, -1, -1, -1) / 3)
  colnames(C) <- levels(d$A)
  for (dm in c("Kenward-Roger", "Satterthwaite")) {
    r <- predictmeans(fm, "A", adj = "none", df_method = dm)
    expect_identical(attr(r, "df_basis")$space, "means")
    a <- contrastmeans(r, ctrmatrix = C, joint = TRUE)
    b <- contrastmeans(fm, "A", ctrmatrix = C, joint = TRUE, df_method = dm)
    expect_equal(a$contrasts$df, b$contrasts$df, tolerance = 1e-10)
    expect_equal(a$joint$df2, b$joint$df2, tolerance = 1e-10)
    expect_equal(a$joint$statistic, b$joint$statistic, tolerance = 1e-10)
  }
})

test_that("a result with 'atvar' and fewer means than coefficients: the df pieces are in the order of its means", {
  skip_on_cran()
  # unbalanced, so that a wrong order changes the df (the pieces were kept in modelterm order: df up to 10 too large,
  # joint p 0.13 for 0.011; 2026-12-23)
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  set.seed(4)
  d <- d[-sample(72, 14), ]
  d$x <- rnorm(58)
  d$z <- factor(rep(1:4, length.out = 58))
  fm <- quiet(lmer(yield ~ nitro * Variety + z + x + (1 | Block/Variety), data = d))
  C <- contrast_family(Kmatrix(fm, "nitro:Variety"), "pairwise", by = "Variety")
  for (dfm in c("Kenward-Roger", "Satterthwaite")) {
    pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "none", df_method = dfm)
    expect_identical(attr(pm, "df_basis")$space, "means")
    a <- contrastmeans(fm, "nitro:Variety", C, df_method = dfm)$contrasts
    expect_gt(diff(range(a$df)), 1)
    expect_equal(contrastmeans(pm, ctrmatrix = C)$contrasts[names(a)], a, tolerance = 1e-9, info = dfm)
    ja <- pm_joint(fm, "nitro:Variety", by = "Variety", df_method = dfm)
    nj <- c("Variety", "df1", "df2", "statistic", "p.value")
    expect_equal(as.data.frame(pm_joint(pm, by = "Variety"))[nj], as.data.frame(ja)[nj], tolerance = 1e-9, info = dfm)
  }
})
