## anova() of lmer fits (anova.lmerMod, R/anova.R): the package's own F tests
## replace the tables of lmerTest, which predictmeans attached before 2.0.

test_that("anova() of an lmer fit: Type III/I with Satterthwaite df equal lmerTest; KR default; comparisons by lme4", {
  skip_if_not_installed("lmerTest")
  O <- transform(as.data.frame(nlme::Oats), nitro = factor(nitro))
  fm <- lme4::lmer(yield ~ nitro*Variety + (1 | Block/Variety), data = O)
  lt <- lmerTest::as_lmerModLmerTest(fm)
  a3 <- anova(fm, ddf = "Satterthwaite")
  r3 <- anova(lt, type = "III")
  expect_equal(a3[rownames(r3), "F"], r3[["F value"]], tolerance = 1e-6)
  expect_equal(a3[rownames(r3), "Df.res"], r3[["DenDF"]], tolerance = 1e-4)
  a1 <- anova(fm, type = "I")
  r1 <- anova(lt, type = "I")
  expect_equal(a1[["F value"]], r1[["F value"]], tolerance = 1e-6)
  expect_equal(a1[["DenDF"]], r1[["DenDF"]], tolerance = 1e-4)
  # the default: Type III with Kenward-Roger df (balanced: the same df here)
  ak <- anova(fm)
  expect_match(attr(ak, "heading")[1], "Kenward-Roger")
  expect_equal(ak[rownames(r3), "Df.res"], r3[["DenDF"]], tolerance = 1e-4)
  # several models: lme4's likelihood ratio comparison, with the models' names
  f0 <- lme4::lmer(yield ~ nitro + Variety + (1 | Block/Variety), data = O, REML = FALSE)
  f1 <- lme4::lmer(yield ~ nitro*Variety + (1 | Block/Variety), data = O, REML = FALSE)
  cmp <- anova(f0, f1)
  expect_equal(rownames(cmp), c("f0", "f1"))
  expect_true("Chisq" %in% names(cmp))
  # lme4's own table on request
  expect_true("Sum Sq" %in% names(anova(fm, ddf = "lme4")))
})

test_that("with lmerTest loaded too: its fits keep its anova(), comparisons keep names, ranova() refits semireg smooths", {
  skip_if_not_installed("lmerTest")
  skip_on_cran()
  O <- transform(as.data.frame(nlme::Oats), nitro = factor(nitro))
  lt0 <- lmerTest::lmer(yield ~ nitro + Variety + (1 | Block/Variety), data = O, REML = FALSE)
  lt1 <- lmerTest::lmer(yield ~ nitro*Variety + (1 | Block/Variety), data = O, REML = FALSE)
  expect_match(attr(anova(lt1), "heading")[1], "Satterthwaite")
  expect_equal(rownames(anova(lt0, lt1)), c("lt0", "lt1"))   # lmerTest -> anova.lmerMod -> lme4
  data(Dialyzer, package = "nlme", envir = environment())
  fit <- suppressWarnings(semireg(rate ~ s(pressure, k = 6) + QB + (1 | Subject), data = Dialyzer))
  rt <- suppressWarnings(suppressMessages(lmerTest::ranova(fit$semer)))
  a <- anova(fit)$smooth
  expect_equal(rt[["LRT"]][rownames(rt) == "(1 | s_pressure)"], a$LRT, tolerance = 1e-6)
  expect_error(update(fit$semer), "new random part")
})

test_that("a factor nested in another only in the data is tested within it (as G/T), with a note", {
  skip_on_cran()
  set.seed(3)
  d <- expand.grid(blk = factor(1:4), G = factor(1:3), Tw = 1:3)
  d$T <- factor(paste0(d$G, ".", d$Tw)); d$y <- rnorm(nrow(d)) + as.integer(d$G) + d$Tw/2
  d <- d[-c(1, 5, 30), ]
  m <- suppressMessages(lme4::lmer(y ~ G + T + (1 | blk), d))
  m2 <- suppressMessages(lme4::lmer(y ~ G/T + (1 | blk), d))
  a <- anova(m, type = "III"); b <- anova(m2, type = "III", advice = FALSE)
  expect_equal(a$Df, c(2, 6))
  expect_equal(unname(unlist(a[, c("F", "Df.res")])), unname(unlist(b[, c("F", "Df.res")])), tolerance = 1e-8)
  expect_true("anova_nested_in_data" %in% advice(a)$id)
  expect_false("anova_empty_cells" %in% advice(a)$id)
})

test_that("a balanced nested design is balanced; an ML fit gets Satterthwaite, not a Kenward-Roger label", {
  skip_on_cran()
  set.seed(1)
  b <- expand.grid(blk = factor(1:4), A = factor(1:3), Bw = 1:3)
  b$B <- factor(paste0(b$A, ".", b$Bw)); b$y <- rnorm(36) + as.integer(b$A)
  mb <- suppressMessages(lme4::lmer(y ~ A/B + (1 | blk), b))
  expect_identical(as.vector(pm_design_balance(mb)), "balanced")
  # (no advice on the type; only that blk has 4 levels, few_re_levels)
  expect_identical(advice(anova(mb, type = "I"))$id, "few_re_levels")
  ml <- suppressMessages(lme4::lmer(y ~ A/B + (1 | blk), b, REML = FALSE))
  expect_message(a1 <- anova(ml, type = "I", advice = FALSE), "fitted by ML")
  expect_match(attr(a1, "heading"), "Satterthwaite")
  expect_message(a3 <- anova(ml, type = "III", advice = FALSE), "fitted by ML")
  expect_match(attr(a3, "heading")[1], "Satterthwaite")
})

## Outside review F11 (2026-12-10): loading predictmeans (not attaching it) changes anova() of one lmer fit for the
## session, as documented in ?anova.lmerMod; checked in a fresh R process
test_that("loading predictmeans registers anova.lmerMod: lme4's table before, F tests with df after", {
  skip_on_cran()
  skip_if(!nzchar(system.file(package = "predictmeans")), "predictmeans is not installed")
  code <- paste("suppressMessages(library(lme4)); f <- lmer(Reaction ~ Days + (1 | Subject), sleepstudy);",
                "a <- anova(f); invisible(loadNamespace('predictmeans')); b <- anova(f);",
                "cat('Pr(>F)' %in% names(a), 'Pr(>F)' %in% names(b), 'Df.res' %in% names(b))")
  ## the code goes through a file and the variable through the parent (system2's env = and -e quoting do not work
  ## on Windows)
  tf <- tempfile(fileext = ".R"); writeLines(code, tf)
  old <- Sys.getenv("RENV_CONFIG_AUTOLOADER_ENABLED", unset = NA)
  Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")
  on.exit({
    if (is.na(old)) Sys.unsetenv("RENV_CONFIG_AUTOLOADER_ENABLED") else
      Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = old)
    unlink(tf)
  }, add = TRUE)
  out <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(tf)), stdout = TRUE, stderr = TRUE)
  expect_true("FALSE TRUE TRUE" %in% out, info = paste(out, collapse = "\n"))
})

test_that("Type III tests of terms such as log(x) and scale(x): those of the same model with plain variables", {
  skip_on_cran()
  d <- pm_conf_data()
  d$lx <- log(d$x + 1)
  d$sx <- as.vector(scale(d$x))
  x <- rnorm(96)                                                     # (another x: not to be used)
  F3 <- function(m, ...) unname(as.matrix(as.data.frame(quiet(pm_anova(m, type = "III", ...)))))
  expect_equal(F3(lm(y ~ A*log(x + 1), d)), F3(lm(y ~ A*lx, d)))
  expect_equal(F3(glm(cnt ~ A*scale(x), poisson, d), test_statistic = "Wald"),
               F3(glm(cnt ~ A*sx, poisson, d), test_statistic = "Wald"))
  expect_equal(F3(lme4::lmer(y ~ A*log(x + 1) + (1 | Blk), d)), F3(lme4::lmer(y ~ A*lx + (1 | Blk), d)),
               tolerance = 1e-5)
  # empty cells and an aliased covariate
  d$dose <- rep(c(0, 1, 2, 2), 24)
  d$fd <- factor(d$dose)
  e <- d[!(d$A == "a1" & d$dose == 0), ]
  a <- F3(lm(y ~ A*factor(dose), e))
  expect_equal(a, F3(lm(y ~ A*fd, e)))
  expect_false(anyNA(a[1:3, 4]))
  d$lx2 <- 2*d$lx
  expect_equal(F3(lm(y ~ A + log(x + 1) + lx2, d)), F3(lm(y ~ A + lx + lx2, d)))
  expect_equal(F3(lm(y ~ A + log(x + 1) + lx2, d))[1, 3], anova(lm(y ~ lx, d), lm(y ~ lx + A, d))$F[2])
})

test_that("Type III with empty cells: factors made in the formula, covariates, aliased covariates", {
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(A = factor(letters[1:3]), B = factor(1:2), C = factor(1:2), r = 1:8)
  d$dose <- sample(0:2, 96, TRUE)
  d$x <- rnorm(96) + 2
  d$x2 <- 2*d$x
  d$y <- rnorm(96) + as.numeric(d$A)*(d$B == 2) + 0.4*d$x
  d$hi <- factor(d$dose > 0)
  d$s <- interaction(d$C, d$dose)
  d$ab <- interaction(d$A, d$B)
  e <- d[!(d$A == "a" & d$B == 1), ]
  f3 <- function(m) {
    a <- as.data.frame(pm_anova(m, type = "III"))
    a <- a[!rownames(a) %in% c("(Intercept)", "Residuals"), ]
    stats::setNames(a[["F value"]], rownames(a))
  }
  # the same model with the factor as a column of the data
  expect_equal(unname(f3(lm(y ~ A*B + factor(dose > 0), e))), unname(f3(lm(y ~ A*B + hi, e))))
  expect_equal(unname(f3(lm(y ~ A*B + interaction(C, dose), e))), unname(f3(lm(y ~ A*B + s, e))))
  # an aliased covariate (x2) changes nothing for the other terms: the full-rank map is the reference
  a <- f3(lm(y ~ A*x*B + x2, d))
  b <- f3(lm(y ~ A*x*B, d))
  expect_equal(a[c("A", "B", "A:x", "A:B", "x:B", "A:x:B")], b[c("A", "B", "A:x", "A:B", "x:B", "A:x:B")])
  expect_true(all(is.na(a[c("x", "x2")])))
  # a covariate beside an empty cell: the comparison of the models with and without it
  m <- lm(y ~ A*B + x, e)
  expect_equal(f3(m)[["x"]], anova(lm(y ~ A*B, e), m)$F[2])
  # and none of it depends on the contrasts of the fit
  ctr <- list(A = "contr.sum", B = "contr.helmert")
  expect_equal(f3(lm(y ~ A*B*C + x, e, contrasts = ctr)), f3(lm(y ~ A*B*C + x, e)))
})

test_that("permmodels() of aov fits: Type II and III tables are those of lm", {
  skip_on_cran()
  d <- pm_conf_data()[-c(1, 2, 3, 30), ]
  P <- replicate(19, sample(nrow(d)))
  for (ty in c("II", "III")) {
    expect_equal(quiet(permmodels(aov(y ~ A*B, d), type = ty, perms = P))$ANOVA,
                 quiet(permmodels(lm(y ~ A*B, d), type = ty, perms = P))$ANOVA)
  }
})
