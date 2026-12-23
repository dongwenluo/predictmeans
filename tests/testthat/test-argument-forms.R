# Arguments in the forms users give them: the same answer, or a stop that says what to give (whole-package review,
# 2026-12-23: R/checks.R, pm_pairs_atvar(), contrast_family()).

form_data <- function() {
  set.seed(7)
  d <- expand.grid(A = c("a1", "a2", "a3"), B = c("b1", "b2"), rep = 1:6)
  d$x <- rnorm(nrow(d), 5, 2)
  d$dose <- rep(c(0, 10, 20), length.out = nrow(d))
  d$y <- as.numeric(d$A) + 0.5 * as.numeric(d$B) * as.numeric(d$A) + 0.3 * d$x + rnorm(nrow(d))
  d[-(1:2), ]
}

test_that("character variables give the pairs, letters and matrices of factors within 'atvar'", {
  d <- form_data()
  dc <- transform(d, A = as.character(A), B = as.character(B))
  for (fit in list(function(z) lm(y ~ A * B + x, z), function(z) nlme::gls(y ~ A * B + x, z))) {
    f <- predictmeans(fit(d), "A:B", atvar = "B", adj = "tukey")
    ch <- predictmeans(fit(dc), "A:B", atvar = "B", adj = "tukey")
    expect_equal(ch$pairs, f$pairs)
    expect_equal(ch$mean_table$Table$LetterGrp, f$mean_table$Table$LetterGrp)
    expect_equal(ch$p_valueMatrix, f$p_valueMatrix)
  }
})

test_that("'modelterm' is read as the formula spells it", {
  d <- form_data()
  m <- lm(y ~ A * B + x, d)
  ref <- predictmeans(m, "A:B", adj = "none")
  expect_equal(predictmeans(m, " A : B ", adj = "none")$pairs, ref$pairs)
  k <- lm(y ~ factor(dose) * x, d)
  ref <- predictmeans(k, "factor(dose)", adj = "none")
  expect_equal(predictmeans(k, "dose", adj = "none")$means, ref$means)
  expect_equal(contrastmeans(k, "dose", "poly")$contrasts, contrastmeans(k, "factor(dose)", "poly")$contrasts)
  # curves and slopes keep the name given for the factor's column (as 2.0.2), with the same numbers and advice
  s1 <- pm_slopes(k, "x", "dose")
  s2 <- pm_slopes(k, "x", "factor(dose)")
  expect_equal(s1$slopes, setNames(s2$slopes, sub("factor(dose)", "dose", names(s2$slopes), fixed = TRUE)))
  expect_identical(names(s1$slopes)[1], "dose")
  expect_identical(advice(s1)$id, advice(s2)$id)
  for (ct in list(NULL, 1:2)) {
    c1 <- covariatemeans(k, "dose", "x", contr = ct, plot_args = list(plotord = "dose"))
    c2 <- covariatemeans(k, "factor(dose)", "x", contr = ct)
    expect_equal(as.data.frame(c1), as.data.frame(c2), ignore_attr = TRUE)
    expect_identical(c1$settings$modelterm, "dose")
    expect_identical(advice(c1)$id, advice(c2)$id)
    if (is.null(ct)) expect_identical(names(c1$means)[1], "dose")
    expect_no_error(ggplot2::ggplot_build(ggplot2::autoplot(c1)))
  }
  names(d)[names(d) == "A"] <- "Trt level"
  b <- lm(y ~ `Trt level` + B, d)
  expect_equal(predictmeans(b, "`Trt level`")$means, predictmeans(b, "Trt level")$means)
  # a variable the model also has as a covariate keeps its message
  expect_error(predictmeans(lm(y ~ dose + factor(dose), d), "dose"), "is a covariate")
  expect_error(predictmeans(m, "A*B"), "Join the factors of a term with \":\"", fixed = TRUE)
})

test_that("contrasts by family name, list or data frame equal those of the matrix", {
  d <- form_data()
  m <- lm(y ~ A * B + x, d)
  K <- Kmatrix(m, "A")
  ref <- contrastmeans(m, "A", contrast_family(K, "trt.vs.ctrl"), adj = "holm")
  saved <- predictmeans(m, "A")
  expect_equal(contrastmeans(m, "A", "trt.vs.ctrl", adj = "holm")$contrasts, ref$contrasts)
  expect_equal(contrastmeans(saved, ctrmatrix = "trt.vs.ctrl", adj = "holm")$contrasts, ref$contrasts)
  expect_equal(pm_joint(m, "A", ctrmatrix = "poly")$statistic, pm_joint(m, "A")$statistic)
  cm <- rbind("2 - 1" = c(-1, 1, 0), "3 - 1" = c(-1, 0, 1))
  ref <- contrastmeans(m, "A", cm)
  expect_equal(contrastmeans(m, "A", as.data.frame(cm))$contrasts, ref$contrasts)
  expect_equal(contrastmeans(m, "A", list("2 - 1" = c(-1, 1, 0), "3 - 1" = c(a3 = 1, a1 = -1)))$contrasts, ref$contrasts)
  expect_error(contrastmeans(m, "A", "dunnett"), "\"trt.vs.ctrl\"", fixed = TRUE)
  expect_error(contrastmeans(m, "A", c(1, NA, -1)), "without missing values")
  expect_error(contrastmeans(m, "A", c(1, -1)), "one column for each of the 3 means")
  expect_error(contrast_family("trt.vs.ctrl"), "is a family, not the means")
})

test_that("contrast families count the factors of the term, not the model's covariates", {
  d <- form_data()
  m <- lm(y ~ A * B + x, d)
  K <- Kmatrix(m, "A:B")
  expect_equal(rownames(contrast_family(K, "trt.vs.ctrl", by = "B")),
               c("b1: a2 - a1", "b1: a3 - a1", "b2: a2 - a1", "b2: a3 - a1"))
  ci <- contrast_family(K, interaction = c("consec", "consec"))
  expect_equal(ci, contrast_family(predictmeans(m, "A:B"), interaction = c("consec", "consec")))
  # the interaction contrasts of a 3 x 2 term tested together are its interaction F test
  expect_equal(pm_joint(m, "A:B", ctrmatrix = ci)$statistic, anova(lm(y ~ A + B + x, d), m)$F[2], tolerance = 1e-8)
  # level names with ": " keep their own family
  levels(d$B) <- c("site: 1", "site: 2")
  cf <- contrast_family(Kmatrix(lm(y ~ A * B, d), "A:B"), "pairwise", by = "B")
  expect_equal(unique(attr(cf, "family")), c("site: 1", "site: 2"))
})

test_that("pm_slopes() takes a number as df, as predictmeans() does", {
  m <- lm(y ~ A * x, form_data())
  s <- pm_slopes(m, "x", "A", df_method = 7, adj = "none")
  s0 <- pm_slopes(m, "x", "A", adj = "none")
  expect_equal(s$slopes$conf.high, s0$slopes$estimate + qt(0.975, 7) * s0$slopes$std.error)
  expect_equal(s$pairs$p.value, 2 * pt(-abs(s0$pairs$statistic), 7))
  expect_equal(s$settings$df_method, "user")
})

test_that("a wrong model, 'trans' or class stops with what to give", {
  d <- form_data()
  m <- lm(y ~ A + x, d)
  expect_error(predictmeans(d, "A"), "must be a fitted model")
  expect_error(contrastmeans(NULL, "A", "poly"), "must be a fitted model")
  expect_error(predictmeans(m, "A", trans = "exp"), "trans = exp")
  expect_error(covariatemeans(m, "A", "x", trans = "exp"), "trans = exp")
  expect_error(semipred(m, "A", "x"), "takes a semireg() or semireg_tmb() fit", fixed = TRUE)
})

test_that("the note on combinations that are not terms is given for those only", {
  d <- form_data()
  names(d)[names(d) == "A"] <- "Trt level"
  expect_no_message(predictmeans(lm(y ~ `Trt level` + B, d), "Trt level"))
  expect_message(predictmeans(lm(y ~ `Trt level` + B, d), "Trt level:B"), "is not a term of the model")
})
