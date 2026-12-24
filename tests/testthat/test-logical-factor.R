## A logical variable is a factor with two levels: every function gives the results of the fit with factor(v)
## (helper-messy.R). Until 2026-12-24 Type III tests took it as a covariate: the other factors were tested at FALSE.

test_that("Type III tests with a logical in an interaction do not depend on the contrasts; car's values", {
  set.seed(11)
  d <- expand.grid(A = factor(letters[1:3]), r = 1:24)[-(1:9), ]
  d$hot <- d$r > 12
  d$y <- rnorm(nrow(d)) + d$hot*as.integer(d$A)
  f3 <- function(m) pm_anova(m, type = "III")[c("A", "hot", "A:hot"), "F value"]
  op <- options(contrasts = c("contr.sum", "contr.poly"))
  m <- lm(y ~ A * hot, d)
  ref <- stats::drop1(m, ~ ., test = "F")[c("A", "hot", "A:hot"), "F value"]     # (sum-to-zero: Type III)
  options(op)
  expect_equal(f3(m), ref)
  expect_equal(f3(lm(y ~ A * hot, d)), ref)
  expect_equal(f3(lm(y ~ A * hot, transform(d, hot = factor(hot)))), ref)
  g <- suppressMessages(nlme::gls(y ~ A * hot, d))
  expect_equal(pm_anova(g, type = "III")["A", "Chisq"]/2, ref[1], tolerance = 1e-6)
})

test_that("every class and function: a logical gives the results of the factor (unequal cells)", {
  skip_on_cran()
  bad <- unlist(lapply(setdiff(pm_messy_installed(), pm_coding_no_class), pm_logical_run))
  expect_identical(as.character(bad), character(0))
})

test_that("a logical with sum-to-zero contrasts read under treatment contrasts: the same results, or a stop", {
  skip_on_cran()
  cls <- intersect(c("lm", "glm_pois", "gam", "gaulss", "scam", "geeglm", "lmer", "tmb_pois", "lme", "gls"),
                   pm_messy_installed())
  bad <- unlist(lapply(cls, pm_logical_run, kind = "coding"))
  expect_identical(as.character(bad), character(0))
})
