# anova() and df_term() of dwreml fits (R/anova-dwreml.R). References: anova() of the same lmer fit (itself checked
# against lmerTest, SAS and Genstat), gls and lme fits with AR(1), and dwreml's own Wald statistics.

an_same <- function(m, l, ddf = c("Kenward-Roger", "Satterthwaite", "KR-average")) {
  for (ty in c("I", "fitted", "II", "III")) for (dd in ddf) {
    basis <- if (ty == "fitted") "fitted" else "design"
    ty1 <- if (ty == "fitted") "I" else ty
    a <- as.data.frame(anova(m, type = ty1, ddf = dd, type1_basis = basis, advice = FALSE))
    b <- as.data.frame(anova(l, type = ty1, ddf = dd, type1_basis = basis, advice = FALSE))
    if (ty1 == "I") b <- setNames(b[c("F value", "NumDF", "DenDF", "Pr(>F)")], names(a))
    expect_equal(a, b[rownames(a), ], tolerance = 1e-4, label = paste("type", ty, dd), ignore_attr = "heading")
    expect_identical(nrow(a), nrow(b))
  }
}

test_that("anova() of a dwreml fit equals that of the lmer fit: every type and df method, missing plots, empty cells", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  O$x <- seq_len(72) %% 7
  O$y[c(3, 17, 40)] <- NA
  S <- droplevels(O[!is.na(O$y), ])
  m <- dw_fit(y ~ Variety * N + x, random = ~ Block + Block:Variety, data = O, na.action = dw_na())
  l <- dw_lmer(y ~ Variety * N + x + (1 | Block) + (1 | Block:Variety), S)
  an_same(m, l)
  a <- anova(m)
  expect_s3_class(a, "pm_anova")
  expect_match(attr(a, "heading")[1], "Type III Wald F tests with Kenward-Roger df")
  expect_equal(tidy(a)$df2, a$Df.res)
  expect_identical(advice(a)$id, "anova_unbalanced_typeIII")
  # an empty cell; an aliased covariate; no intercept
  E <- droplevels(S[!(S$Variety == "Victory" & S$N == "0.2"), ])
  m <- dw_fit(y ~ Variety * N, random = ~ Block + Block:Variety, data = E)
  an_same(m, dw_lmer(y ~ Variety * N + (1 | Block) + (1 | Block:Variety), E), ddf = "Kenward-Roger")
  expect_true("anova_empty_cells" %in% advice(anova(m))$id)
  E$z <- E$nitro * 2
  an_same(dw_fit(y ~ nitro + z + Variety, random = ~ Block, data = E),
          dw_lmer(y ~ nitro + z + Variety + (1 | Block), E), ddf = "Kenward-Roger")
  an_same(dw_fit(y ~ 0 + Variety + nitro, random = ~ Block, data = S),
          dw_lmer(y ~ 0 + Variety + nitro + (1 | Block), S), ddf = "Satterthwaite")
})

test_that("anova() of dwreml fits: residual df say so, other models stop, one variance gives lm's tests", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  m <- dw_fit(y ~ Variety * N, random = ~ Block + Block:Variety, data = O)
  a <- anova(m, ddf = "residual")
  expect_equal(a$Df.res, rep(60, 4))
  expect_match(advice(a)$text[advice(a)$id == "dwreml_df"], "ddf = \"Kenward-Roger\" gives Kenward-Roger SEs")
  expect_error(anova(m, m), "dwreml::lrt")
  f <- dw_fit(y ~ Variety * N, data = O)
  b <- anova(lm(y ~ Variety * N, O))
  a <- anova(f, type = "I")
  expect_equal(a$F, b[["F value"]][1:3], tolerance = 1e-6)
  expect_equal(a$Df.res, rep(60, 3), tolerance = 1e-6)
  expect_false("dwreml_df" %in% advice(a)$id)
})

test_that("anova() of dwreml fits: Df x F with KR-average are dwreml's own Wald statistics", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  O$x <- seq_len(72) %% 7
  O <- droplevels(O[-c(3, 17, 40), ])
  opt <- getExportedValue("dwreml", "dwreml.options")
  utils::capture.output(opt(typeI = TRUE, typeII = ~ .))
  on.exit(utils::capture.output(opt(typeI = FALSE, typeII = ~ NULL)))
  m <- dw_fit(y ~ x + Variety * N, random = ~ Block + Block:Variety, data = O)
  w <- getExportedValue("dwreml", "Wald")(m)
  same <- function(a, w) expect_equal(a$F * a$Df, unname(w[rownames(a), "Wald statistic"]), tolerance = 1e-6)
  same(anova(m, type = "I", type1_basis = "fitted", ddf = "KR-average"), w$incremental)
  same(anova(m, type = "II", ddf = "KR-average"), w$conditional)
})

test_that("df_term() of a dwreml fit: the df of the lmer fit, contrasts, and what is not available", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  O <- droplevels(O[-c(3, 17, 40), ])
  m <- dw_fit(y ~ Variety * N, random = ~ Block + Block:Variety, data = O)
  l <- dw_lmer(y ~ Variety * N + (1 | Block) + (1 | Block:Variety), O)
  for (k in c("Kenward-Roger", "Satterthwaite", "KR-average")) {
    expect_equal(df_term(m, "Variety:N", df_method = k), df_term(l, "Variety:N", df_method = k), tolerance = 1e-4)
  }
  C <- rbind(v = replace(numeric(12), 2, 1), n = replace(numeric(12), 4, 1))
  expect_equal(df_term(m, ctrmatrix = C), df_term(l, ctrmatrix = C), tolerance = 1e-4)
  expect_warning(df_term(m, "N", df_method = "containment"), "not available for dwreml fits")
  expect_error(df_term(nlme::gls(y ~ N, O), "N"), "takes an lmer\\(\\) or dwreml\\(\\) fit")
  # a mean that cannot be estimated: NA
  E <- O[!(O$Variety == "Victory" & O$N == "0.2"), ]
  d <- df_term(dw_fit(y ~ Variety * N, random = ~ Block, data = E), "Variety:N")
  expect_identical(sum(is.na(d)), 1L)
})

# (the arithmetic on a stored run: dw_replay(), helper-dwreml.R)
test_that("anova() of the stored dwreml run with AR(1) errors equals the joint tests of the gls fit", {
  r <- readRDS(test_path("_data", "dwreml-ar1.rds"))
  dw_replay(r)
  d <- r$data
  d$t <- as.integer(d$Time)
  g <- nlme::gls(y ~ Group * Time, d, correlation = nlme::corAR1(form = ~ t | Subj), na.action = na.omit,
                 control = nlme::glsControl(tolerance = 1e-10, msTol = 1e-12))
  a <- anova(r$fit, advice = FALSE)
  for (k in c("Group", "Time")) {
    j <- pm_joint(g, k, advice = FALSE)
    expect_equal(c(a[k, "F"], a[k, "Df.res"], a[k, "Pr(>F)"]), c(j$statistic, j$df2, j$p.value), tolerance = 1e-3)
  }
  expect_equal(df_term(r$fit, "Group:Time"), unname(pm_inference(g)$df(Kmatrix(g, "Group:Time")$K, "Group:Time")),
               tolerance = 1e-3, ignore_attr = TRUE)
})

test_that("type = \"I\" from the fitted model with Satterthwaite df does not depend on rounding", {
  skip_on_cran()
  O <- dw_oats()[-c(3, 17, 40), ]
  l <- dw_lmer(y ~ 0 + Variety + nitro + (1 | Block), O)
  a <- anova(l, type = "I", type1_basis = "fitted", ddf = "Satterthwaite")
  O$y <- O$y * (1 + 1e-13)
  b <- anova(dw_lmer(y ~ 0 + Variety + nitro + (1 | Block), O), type = "I", type1_basis = "fitted",
             ddf = "Satterthwaite")
  expect_equal(a$DenDF, b$DenDF, tolerance = 1e-5)
  # by hand: each sequential contrast (a row of the Cholesky factor of X'V^-1 X) with its own df
  R <- chol(solve(as.matrix(vcov(l))))
  nu <- pm_inference(l, "Satterthwaite", vcov_adjust = FALSE)$df((R/diag(R))[1:3, ], "Variety")
  E <- sum(nu/(nu - 2))
  expect_equal(a["Variety", "DenDF"], 2 * E/(E - 3), tolerance = 1e-6)
})
