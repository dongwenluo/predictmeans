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

test_that("factors inside another call of the formula: the same means as with the factor itself", {
  d <- form_data()
  d$y[3] <- NA
  d$ch <- as.character(d$A)
  d$k <- as.integer(d$A)
  m0 <- lm(y ~ A * B, d)
  same <- function(f, v, by = "B") {
    a <- quiet(predictmeans(f, paste0(v, ":", by), atvar = by, adj = "tukey"))
    b <- quiet(predictmeans(m0, "A:B", atvar = "B", adj = "tukey"))
    num <- function(x) x[vapply(x, is.double, NA)]
    expect_equal(num(a$means), num(b$means))
    expect_equal(num(a$pairs), num(b$pairs))
  }
  l2 <- levels(d$A)[2]
  same(eval(bquote(lm(y ~ relevel(A, ref = .(l2)) * B, d))), "A")          # (was "object 'A' not found")
  same(lm(y ~ interaction(A, B), d), "A")
  # a label with ":" inside: levels = 1:3 is not two factors
  f <- eval(bquote(lm(y ~ factor(k, levels = 1:.(nlevels(d$A))) * B, d)))
  same(f, "k")
  C <- rbind(c(1, -1, rep(0, nlevels(d$A) - 2)))
  expect_equal(quiet(contrastmeans(f, "k", C))$contrasts$estimate, quiet(contrastmeans(m0, "A", C))$contrasts$estimate)
  fx <- eval(bquote(lm(y ~ factor(k, levels = 1:.(nlevels(d$A))) * x, d)))
  expect_equal(quiet(pm_slopes(fx, "x", "k"))$slopes$estimate, quiet(pm_slopes(lm(y ~ A * x, d), "x", "A"))$slopes$estimate)
  # interaction(A, B): the factors do interact, so no note that they do not; nor for part of a larger term
  note <- "is not a term of the model"
  for (v in c("A:B", "A")) expect_no_message(predictmeans(lm(y ~ interaction(A, B), d), v), message = note)
  expect_no_message(predictmeans(lm(y ~ A + A:B:ch, transform(d, ch = factor(k %% 2))), "A:B", weights = "cells"),
                    message = note)
  expect_message(predictmeans(lm(y ~ A + B, d), "A:B"), note)
  # a combination without data, and a covariate cut into classes: what to write instead
  d1 <- d[!(d$A == l2 & d$B == levels(d$B)[1]), ]
  f1 <- lm(y ~ interaction(A, B), d1)
  for (v in c("A:B", "A")) {
    expect_error(quiet(predictmeans(f1, v)), "Give the factors themselves, A * B", fixed = TRUE)
  }
  expect_error(contrastmeans(f1, "A", "pairwise"), "Give the factors themselves", fixed = TRUE)
  expect_error(quiet(predictmeans(lm(y ~ cut(x, 3), d), "x")), "data$f <- cut(x, 3)", fixed = TRUE)
  # ... a numeric variable inside interaction() is a class for each value: A * dose would be another model
  f2 <- lm(y ~ interaction(A, dose), d)
  expect_error(quiet(predictmeans(f2, "A")), "Give the factors themselves, A * factor(dose)", fixed = TRUE)
  expect_equal(fitted(lm(y ~ A * factor(dose), d)), fitted(f2))
  # ... a name with a space (in the term, or elsewhere in the formula), and a gam
  d1$`my f` <- d1$A
  d1$z <- d1$x
  expect_error(quiet(predictmeans(lm(y ~ `my f` + interaction(A, B), d1), "A:B")), "themselves, A * B", fixed = TRUE)
  expect_error(quiet(predictmeans(lm(y ~ z + interaction(`my f`, B), d1), "B")), "themselves, `my f` * B", fixed = TRUE)
  expect_error(quiet(predictmeans(mgcv::gam(y ~ interaction(A, B) + s(z), data = d1), "A:B", data = d1)),
               "themselves, A * B", fixed = TRUE)
  # a covariate inside a call is a covariate
  expect_error(predictmeans(lm(y ~ poly(x, 2) * B, d), "x"), "'x' is a covariate", fixed = TRUE)
})

test_that("contrast weights with some wrong or repeated names stop: never used by position", {
  m <- lm(y ~ A, form_data())
  lev <- levels(form_data()$A)
  w <- c(1, -1, rep(0, length(lev) - 2))
  ok <- quiet(contrastmeans(m, "A", stats::setNames(w, rev(lev))))$contrasts$estimate
  expect_equal(ok, quiet(contrastmeans(m, "A", rev(w)))$contrasts$estimate)
  bad <- stats::setNames(w, c(rev(lev)[-length(lev)], "nolevel"))
  expect_error(contrastmeans(m, "A", bad), "'nolevel' is not a level of the means", fixed = TRUE)
  expect_error(contrastmeans(m, "A", stats::setNames(w, c(lev[1], lev[-length(lev)]))), "is given twice", fixed = TRUE)
  expect_equal(quiet(contrastmeans(m, "A", stats::setNames(w, paste0("w", seq_along(w)))))$contrasts$estimate,
               quiet(contrastmeans(m, "A", w))$contrasts$estimate)                    # (no level names: by position)
})
