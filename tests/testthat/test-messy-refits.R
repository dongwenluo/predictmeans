## Refits with missing values: the rows of the full fit (2026-12-24)

test_that("a reduced model is fitted to the rows of the full fit (missing values in the term left out)", {
  skip_on_cran()
  d <- pm_conf_data()
  d$g <- factor(rep(1:12, 8))
  d$g[c(5, 9, 30, 31)] <- NA
  fits <- list(
    lmer = function(d) lme4::lmer(y ~ A + (1 | Blk) + (1 | g), d),
    exclude = function(d) lme4::lmer(y ~ A + (1 | Blk) + (1 | g), d, na.action = na.exclude),
    glmmTMB = function(d) glmmTMB::glmmTMB(y ~ A + (1 | Blk) + (1 | g), d))
  if (!requireNamespace("glmmTMB", quietly = TRUE)) fits$glmmTMB <- NULL
  for (f in fits) {
    v <- quiet(as.data.frame(varcomp(f(d), test = TRUE)))
    w <- quiet(as.data.frame(varcomp(f(d[!is.na(d$g), ]), test = TRUE)))
    expect_equal(v, w, tolerance = 1e-4)
    # (a variance estimated at 0: LRT 0 and p 1; from the refit on all rows it was 6.1 and 0.007)
    expect_equal(v["g.(Intercept)", "p.value"], 1, tolerance = 1e-3)
  }
})

test_that("permutations and refits use the rows of the fit: missing values, subset by position, unused columns", {
  skip_on_cran()
  d <- pm_conf_data()
  d$x[c(5, 9)] <- NA
  d$cnt[60] <- NA
  cl <- d[-c(5, 9, 60), ]
  tab <- function(m, ...) quiet(permmodels(m, nperm = 19, method = "raw", seed = 1, ...))[c("COEFFICENTS", "ANOVA")]
  m <- glm(cnt ~ A + x, poisson, d)
  ref <- tab(glm(cnt ~ A + x, poisson, cl))
  expect_equal(tab(m), ref)
  expect_equal(tab(m, data = d), ref)
  # subset by position: the data of a refit are the rows used, so the subset is not applied again
  d <- pm_conf_data()
  s <- nlme::lme(y ~ A * x, random = ~ 1 | Blk, data = d, subset = -(1:10))
  r <- nlme::lme(y ~ A * x, random = ~ 1 | Blk, data = d[-(1:10), ])
  expect_equal(quiet(CookD(s, plot = FALSE)), quiet(CookD(r, plot = FALSE)), tolerance = 1e-5)
  expect_equal(tab(s), tab(r), tolerance = 1e-5)
  # a missing value in a column the model does not use drops no row
  d$note <- NA
  expect_equal(tab(nlme::lme(y ~ A * x, random = ~ 1 | Blk, data = d)),
               tab(nlme::lme(y ~ A * x, random = ~ 1 | Blk, data = pm_conf_data())), tolerance = 1e-5)
})
