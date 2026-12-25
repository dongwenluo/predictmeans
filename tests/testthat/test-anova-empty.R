## Type III tests with empty cells (aliased coefficients): hypotheses on the
## cells with data (pm_type3_map_cells(), R/anova.R); the same contrasts as
## dev/sas/pm-reference-emptycells.sas.

oats_empty <- function() {
  O <- as.data.frame(nlme::Oats); O$N <- factor(O$nitro)
  list(full = O, empty = subset(O, !(Variety == "Victory" & N == "0.6")))
}
# the contrasts of the SAS script, on the 12 N:Variety means (Victory:0.6 not used)
sas_contrasts <- function(levs) {
  cell <- function(v, n) as.numeric(levs == paste(n, v, sep = ":"))
  G <- function(n) cell("Golden Rain", n); M <- function(n) cell("Marvellous", n); V <- function(n) cell("Victory", n)
  list(Variety = rbind(G("0") + G("0.2") + G("0.4") - V("0") - V("0.2") - V("0.4"),
                       M("0") + M("0.2") + M("0.4") - V("0") - V("0.2") - V("0.4")),
       N = rbind(G("0") - G("0.6") + M("0") - M("0.6"), G("0.2") - G("0.6") + M("0.2") - M("0.6"),
                 G("0.4") - G("0.6") + M("0.4") - M("0.6")),
       NxV = rbind(G("0") - G("0.6") - M("0") + M("0.6"), G("0.2") - G("0.6") - M("0.2") + M("0.6"),
                   G("0.4") - G("0.6") - M("0.4") + M("0.6"), G("0") - G("0.4") - V("0") + V("0.4"),
                   G("0.2") - G("0.4") - V("0.2") + V("0.4")))
}

test_that("anova() of an lmer fit with an empty cell: each term on the cells with data, = pm_joint()", {
  skip_on_cran()
  d <- oats_empty()
  fm <- quiet(lme4::lmer(yield ~ N * Variety + (1 | Block/Variety), data = d$empty))
  a <- anova(fm)
  expect_equal(rownames(a), c("N", "Variety", "N:Variety"))
  expect_equal(a$Df, c(3, 2, 5))                              # 6 - 1 interaction df: one empty cell
  expect_match(paste(attr(a, "heading"), collapse = " "), "Empty cells")
  levs <- rownames(quiet(Kmatrix(fm, "N:Variety"))$K)
  cs <- sas_contrasts(levs)
  for (k in 1:3) {
    term <- c("Variety", "N", "N:Variety")[k]
    jt <- quiet(pm_joint(fm, "N:Variety", ctrmatrix = cs[[k]]))
    expect_equal(a[term, "F"], jt$F.ratio, tolerance = 1e-8)
    expect_equal(a[term, "Df.res"], jt$df2, tolerance = 1e-6)
    expect_equal(a[term, "Df"], jt$df1)
  }
  # main effects: the common-cell tests of pm_joint() on the term's own means
  expect_equal(a["Variety", "F"], quiet(pm_joint(fm, "Variety"))$F.ratio, tolerance = 1e-8)
  expect_equal(a["N", "F"], quiet(pm_joint(fm, "N"))$F.ratio, tolerance = 1e-8)
  # Satterthwaite too
  s <- anova(fm, ddf = "Satterthwaite")
  expect_equal(s$Df, c(3, 2, 5))
  expect_true(all(is.finite(s$F)))
})

test_that("the hypotheses on the cells equal the sum-to-zero Type III ones when no cell is empty", {
  ff <- quiet(lme4::lmer(yield ~ N * Variety + (1 | Block/Variety), data = oats_empty()$full))
  a <- anova(ff)
  m <- pm_type3_map(ff, names(lme4::fixef(ff)), cells = TRUE)
  PhiA <- pm_vcov_kr(ff)
  for (j in 1:3) {
    kr <- pm_kr_ftest(ff, m$hyp[[j]], PhiA)
    expect_equal(kr[["stat"]], a[j + 1, "F"], tolerance = 1e-8)
    expect_equal(kr[["ddf"]], a[j + 1, "Df.res"], tolerance = 1e-6)
  }
})

test_that("lm with an empty cell: Type III interaction = the model comparison; permmodels and glm", {
  e <- oats_empty()$empty
  fl <- lm(yield ~ Block + N * Variety, data = e)
  a <- pm_anova(fl, "III")
  cmpr <- stats::anova(lm(yield ~ Block + N + Variety, data = e), fl)
  expect_equal(a["N:Variety", "Sum Sq"], cmpr[2, "Sum of Sq"], tolerance = 1e-8)
  expect_equal(a["N:Variety", "Df"], 5)
  expect_equal(a["Variety", "F value"], quiet(pm_joint(fl, "Variety"))$F.ratio, tolerance = 1e-8)
  pr <- quiet(permmodels(fl, nperm = 19, type = "III", seed = 1, ncore = 1))
  expect_true(all(c("N", "Variety", "N:Variety") %in% rownames(pr$ANOVA)))
  # glm: Wald tests on the cells; likelihood ratio tests need a complete design
  g <- glm(round(yield) ~ N * Variety, family = poisson, data = e)
  expect_equal(pm_anova(g, "III", test_statistic = "Wald")$Df, c(3, 2, 5))
  expect_error(pm_anova(g, "III"), "complete design")
})

test_that("empty cell: equal to the SAS run (dev/sas/sas-results-2026-11-18-emptycells.txt)", {
  e <- oats_empty()$empty
  # PROC GLM, Block fixed (= SAS Type IV for the factorial model)
  a <- pm_anova(lm(yield ~ Block + N * Variety, data = e), "III")
  expect_equal(a[c("Variety", "N", "N:Variety"), "Sum Sq"], c(1628.11111, 12077.72917, 296.22917), tolerance = 1e-8)
  expect_equal(a["Residuals", "Sum Sq"], 11955.75758, tolerance = 1e-8)
  expect_equal(round(a[c("Variety", "N", "N:Variety"), "F value"], 2), c(3.40, 16.84, 0.25))
  # PROC MIXED, DDFM=KR and Satterthwaite (the same values at SAS's printed
  # digits); mixed-model references to 2%: lme4's optimum (Block 205.14,
  # Block:Variety 79.84, residual 179.80) and SAS's (205.18, 79.76, 179.82)
  # have the same -2 REML log-likelihood, 484.539
  fm <- quiet(lme4::lmer(yield ~ N * Variety + (1 | Block/Variety), data = e))
  for (ddf in c("Kenward-Roger", "Satterthwaite")) {
    m <- anova(fm, ddf = ddf)
    expect_equal(m[c("Variety", "N", "N:Variety"), "F"], c(1.94, 22.39, 0.33), tolerance = 0.02)
    expect_equal(m[c("Variety", "N", "N:Variety"), "Df.res"], c(11.9, 40.1, 40.1), tolerance = 0.02)
    expect_equal(m[c("Variety", "N:Variety"), "Pr(>F)"], c(0.1864, 0.8922), tolerance = 0.02)
  }
})

test_that("empty cell: the interaction test equals Genstat's REML Wald test (dev/genstat run 2, pattern B)", {
  e <- oats_empty()$empty
  fm <- suppressWarnings(suppressMessages(lme4::lmer(yield ~ N * Variety + (1 | Block/Variety), data = e)))
  m <- anova(fm)
  # Genstat: Variety.Nitro F 0.33 on 5 and 40.0 df, p 0.892 (dropping it from the full model); Genstat gives
  # only sequential tests for the main effects (marginality), so SAS is the reference for those
  expect_equal(m["N:Variety", "F"], 0.33, tolerance = 0.02)
  expect_equal(m["N:Variety", "Df"], 5)
  expect_equal(m["N:Variety", "Df.res"], 40.0, tolerance = 0.02)
  expect_equal(m["N:Variety", "Pr(>F)"], 0.892, tolerance = 0.02)
})

test_that("whichever cell is empty and whatever the reference levels, the Type III tests are the same", {
  skip_on_cran()
  set.seed(11)
  d <- expand.grid(A = factor(letters[1:3]), B = factor(1:3), r = 1:8)
  d$x <- rnorm(72)
  d$xA <- c(3, 7, 8)[d$A]                                              # (aliased with A)
  d$y <- rnorm(72) + d$x*(d$A == "c")
  tab <- function(m) as.data.frame(pm_anova(m, type = "III"))[attr(terms(m), "term.labels"), c("Df", "F value")]
  # (until 2026-12-24 a column of zeros, an empty cell away from the reference levels, made everything look estimable)
  for (f in list(y ~ A*B*x, y ~ A*B + xA + x, y ~ xA + A*B + x)) for (i in 1:9) {
    a <- levels(d$A)[(i - 1) %% 3 + 1]
    b <- levels(d$B)[(i - 1) %/% 3 + 1]
    e <- d[!(d$A == a & d$B == b), ]
    e2 <- transform(e, A = relevel(A, a), B = relevel(B, b))
    ref <- tab(lm(f, e))
    expect_equal(tab(lm(f, e2)), ref, tolerance = 1e-6)
    expect_equal(tab(lm(f, e, contrasts = list(A = "contr.sum", B = "contr.helmert"))), ref, tolerance = 1e-6)
  }
  e <- d[!(d$A == "b" & d$B == "2"), ]
  ref <- tab(lm(y ~ A*B*x, e))
  expect_identical(rownames(ref)[ref$Df == 0], c("x", "A:x", "B:x"))
  # A:B:x: 3 df, the comparison with the model without it
  expect_equal(ref["A:B:x", "F value"], anova(lm(y ~ (A + B + x)^2, e), lm(y ~ A*B*x, e))[2, "F"])
  # names that need backticks
  e$`my x` <- e$x
  e$`my A` <- e$A
  expect_equal(pm_anova(lm(y ~ `my A`*B*`my x`, e), type = "III")[1:7, "F value"], ref[["F value"]])
  expect_equal(pm_anova(lm(y ~ `my A`*B + `my x`, e), type = "III")[1:4, "F value"],
               pm_anova(lm(y ~ A*B + x, e), type = "III")[1:4, "F value"])
})

test_that("an offset, and an interaction written before its main effects", {
  set.seed(3)
  d <- expand.grid(A = factor(letters[1:3]), B = factor(1:2), r = 1:6)[-(1:4), ]
  d$o <- runif(nrow(d))
  d$y <- rnorm(nrow(d))
  d$z <- d$y - d$o
  d$n <- rpois(nrow(d), 4)
  o <- d$o
  f3 <- function(m) unname(as.matrix(pm_anova(m, type = "III")))
  expect_equal(f3(lm(y ~ B:A + A + offset(o) + B, d)), f3(lm(z ~ B:A + A + B, d)))
  g <- glm(n ~ B:A + offset(o) + A + B, poisson, d[names(d) != "o"])
  h <- glm(n ~ B:A + offset(o) + A + B, poisson, d)
  expect_equal(quiet(predictmeans(g, "A"))$means, quiet(predictmeans(h, "A"))$means)
})

test_that("a raw polynomial of the year is tested as the centred one (lm()'s tolerance for aliased columns)", {
  set.seed(4)
  d <- expand.grid(A = factor(1:3), B = factor(1:3), year = 2001:2004, r = 1:2)
  d <- d[!(d$A == "2" & d$B == "3"), ]
  d$c <- d$year - 2002.5
  d$y <- rnorm(nrow(d))
  f <- function(m) {
    square <- grep("2)", labels(terms(m)), value = TRUE, fixed = TRUE)
    unlist(pm_anova(m, type = "III")[c("A", "B", "A:B", square), c("Df", "F value")], use.names = FALSE)
  }
  # (until 2026-12-24: "not testable", 0 df, with an empty cell)
  expect_equal(f(lm(y ~ A*B + year + I(year^2), d)), f(lm(y ~ A*B + c + I(c^2), d)), tolerance = 1e-6)
})

test_that("Type III with an aliased covariate and no factor in the model", {
  # (it stopped with lm()'s "0 (non-NA) cases" before 2026-12-24)
  s <- lme4::sleepstudy
  s$x2 <- as.integer(s$Subject)
  s$x3 <- 2 * s$Days
  a <- quiet(anova(lme4::lmer(Reaction ~ Days + x3 + x2 + (1 | Subject), s), advice = FALSE))
  r <- quiet(anova(lme4::lmer(Reaction ~ Days + x2 + (1 | Subject), s), advice = FALSE))
  expect_equal(unlist(a["x2", ]), unlist(r["x2", ]), tolerance = 1e-6)
  expect_equal(a[c("Days", "x3"), "Df"], c(0, 0))                      # (each is the other's multiple: as SAS Type III)
  b <- pm_anova(lm(Reaction ~ 0 + Days + x3 + x2, s), "III")
  expect_equal(b["x2", "F value"], drop1(lm(Reaction ~ 0 + Days + x2, s), . ~ ., test = "F")["x2", "F value"],
               tolerance = 1e-6)
})
