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
  bad <- unlist(lapply(setdiff(pm_messy_installed(), c(pm_coding_no_class, pm_no_text_class)), pm_logical_run))
  expect_identical(as.character(bad), character(0))
})

test_that("a logical with sum-to-zero contrasts read under treatment contrasts: the same results, or a stop", {
  skip_on_cran()
  cls <- intersect(c("lm", "glm_pois", "gam", "gaulss", "scam", "geeglm", "lmer", "tmb_pois", "lme", "gls"),
                   pm_messy_installed())
  bad <- unlist(lapply(cls, pm_logical_run, kind = "coding"))
  expect_identical(as.character(bad), character(0))
})

test_that("lme random slopes of a logical: the contrasts of the fit are found with a large mean too", {
  skip_on_cran()
  set.seed(3)
  d <- expand.grid(A = factor(1:3), r = 1:6, g = factor(1:12))
  d$L <- d$r > 3
  d$y <- 1e6 + 0.3 * (rnorm(12)[d$g] + 1.5 * rnorm(12)[d$g] * d$L + rnorm(nrow(d), 0, 0.4))
  op <- options(contrasts = c("contr.sum", "contr.poly"))
  m <- nlme::lme(y ~ A, random = ~ L | g, data = d, control = nlme::lmeControl(opt = "optim"))
  a <- unlist(Filter(is.numeric, as.list(R2_model(m))))
  options(op)
  expect_equal(unlist(Filter(is.numeric, as.list(R2_model(m)))), a)      # (0.867 for 0.920 before)
})
