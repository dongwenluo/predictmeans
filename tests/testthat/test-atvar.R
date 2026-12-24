oats_fit <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  d
}

test_that("atvar is checked early: misspelt names, all factors, 'A:B' and NULL spellings", {
  d <- oats_fit()
  fm <- lm(yield ~ nitro * Variety, data = d)
  expect_error(predictmeans(fm, "nitro:Variety", atvar = "Varety"), "must name factors of modelterm")
  expect_error(predictmeans(fm, "nitro:Variety", atvar = c("nitro", "Variety")), "no pairs would be left")
  a <- predictmeans(fm, "nitro:Variety", atvar = "Variety")
  expect_identical(a$pairs, predictmeans(fm, "nitro:Variety", atvar = c("Variety", "NULL"))$pairs)
  expect_null(predictmeans(fm, "nitro:Variety", atvar = "")$settings$atvar)
  expect_null(pm_check_atvar("Variety", "nitro"))
  expect_identical(pm_check_atvar("B:A", c("A", "B", "C")), c("B", "A"))
})

test_that("with atvar the LSDs are those of the pairs within its levels, with each family's critical value", {
  d <- oats_fit()
  set.seed(5172)
  d <- d[-sample(nrow(d), 9), ]                    # unequal SEDs
  fm <- lm(yield ~ nitro * Variety, data = d)
  pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
  fl <- attr(pm$LSD, "Within levels of atvar")
  w <- pm$pairs[!is.na(pm$pairs$by), ]
  lsd <- (w$adj.conf.high - w$adj.conf.low) / 2
  expect_equal(unname(pm$LSD[c("Max.LSD", "Min.LSD", "Aveg.LSD")]), c(max(lsd), min(lsd), mean(lsd)),
               tolerance = 1e-4)
  # Tukey HSD of 4 means with the residual df
  expect_equal(fl$crit, rep(qtukey(0.95, 4, df.residual(fm)) / sqrt(2), 3), tolerance = 1e-8)
  expect_equal(fl$pairs, rep(6L, 3))
  expect_equal(fl$max.LSD[1], max(lsd[w$by == fl$by[1]]), tolerance = 1e-8)
  # pairs across levels are not in any LSD
  expect_true(all(is.na(pm$pairs$by[-seq_len(18)])))
  # the table by level of atvar holds the LSDs by factor (no table with an empty column)
  expect_null(attr(pm$LSD, "For the Same Level of Factor"))
})

test_that("pm$LSD follows the pairs, each with its own df (Kenward-Roger), also without atvar", {
  skip_on_cran()
  skip_if_not_installed("pbkrtest")
  d <- oats_fit()
  m <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = d)
  for (a in c("none", "tukey", "holm")) {
    pm <- suppressMessages(predictmeans(m, "nitro:Variety", adj = a))
    l <- pm_pairs_lsd(pm$pairs)
    expect_equal(unname(pm$LSD[c("Max.LSD", "Min.LSD", "Aveg.LSD")]), c(max(l), min(l), mean(l)), tolerance = 1e-4)
    expect_equal(unname(attr(pm$LSD, "Degree of freedom")), round(range(pm$pairs$df), 2))
    # pairs within a level of Variety: their own LSDs
    s <- attr(pm$LSD, "For the Same Level of Factor")
    w <- l[sub(".*:", "", pm$pairs$level1) == sub(".*:", "", pm$pairs$level2)]
    expect_equal(s[c("Max.LSD", "Min.LSD"), "Variety"], c(Max.LSD = max(w), Min.LSD = min(w)),
                 tolerance = 1e-4)
  }
  expect_true(any(diff(pm$pairs$df) != 0))          # the df differ between pairs
  # residual df: one df, LSD = t x SED as before
  fm <- lm(yield ~ nitro * Variety, data = d)
  pl <- predictmeans(fm, "nitro:Variety", adj = "none")
  expect_equal(attr(pl$LSD, "Degree of freedom"), df.residual(fm))
  expect_equal(pl$LSD[["Aveg.LSD"]], qt(0.975, df.residual(fm)) * pl[["Standard Error of Differences"]][["Aveg.SED"]], tolerance = 1e-6)
})

test_that("means and pairs follow atvar's order; meandecr sorts within its levels", {
  d <- oats_fit()
  fm <- lm(yield ~ nitro * Variety, data = d)
  pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety", meandecr = TRUE)
  expect_identical(as.character(pm$means$Variety), rep(levels(d$Variety), each = 4))
  expect_identical(unique(pm$pairs$by[!is.na(pm$pairs$by)]), levels(d$Variety))
  expect_equal(unname(coef(pm)), pm$means$estimate)
  tab <- pm$mean_table$Table
  expect_identical(names(tab)[1:2], c("Variety", "nitro"))
  for (v in levels(d$Variety)) expect_false(is.unsorted(rev(tab$Mean[tab$Variety == v])))
})

test_that("back-transformed columns stay with their means when the table is reordered", {
  d <- oats_fit()
  fm <- lm(log(yield) ~ nitro * Variety, data = d)
  pm <- suppressMessages(predictmeans(fm, "nitro:Variety", atvar = "Variety", meandecr = TRUE))
  tab <- pm$mean_table$Table
  expect_equal(tab$Bk_Mean, round(exp(tab$Mean), 4), tolerance = 1e-3)
})

test_that("an 'atvar' that is not character stops for one factor too, and for semireg fits", {
  O <- as.data.frame(nlme::Oats)
  m <- lm(yield ~ Variety + nitro, O)
  # (at = list() is matched to atvar)
  expect_error(predictmeans(m, "Variety", at = list(nitro = 0.2)), "vector of factor names.*covariate = c\\(x = 1\\)")
  expect_error(predictmeans(m, "Variety", atvar = 1), "vector of factor names")
  skip_on_cran()
  O$x <- seq_len(72)
  s <- semireg(yield ~ Variety + s(x, k = 5), data = O)
  expect_error(predictmeans(s, "Variety", at = list(nitro = 0.2)), "vector of factor names")
  expect_error(predictmeans(s, "Variety", atvar = 1), "vector of factor names")
})
