## Refusals by class, moved into internal generics in Step A (dev/review-classes-2.md): each still stops with its
## message, and the R2 of 0/1 data with a link that has no fixed latent variance uses the working variance.
test_that("classes refused by permmodels() and varcomp() say so (pm_perm_check(), pm_vc_by_class())", {
  set.seed(1)
  d <- data.frame(b = gl(4, 6), a = gl(3, 2, 24), y = rnorm(24), y2 = rnorm(24), cnt = rpois(24, 3))
  fa <- aov(y ~ a + Error(b), data = d)
  expect_error(permmodels(fa, nperm = 5), "does not handle aov models with Error")
  expect_error(permmodels(fa, nperm = 5, method = "freedman-lane"), "does not handle aov models with Error")
  fg <- suppressWarnings(suppressMessages(lme4::glmer(cnt ~ a + (1 | b), data = d, family = poisson)))
  expect_error(permmodels(fg, nperm = 5, method = "raw"), "use method = \"freedman-lane\"")
  expect_error(varcomp(lm(cbind(y, y2) ~ a, data = d)), "varcomp\\(\\) handles")
  expect_error(varcomp(aov(cbind(y, y2) ~ a, data = d)), "varcomp\\(\\) handles")
})

test_that("R2_model() of 0/1 data with a cauchit link: the working variance, not a residual variance of 0", {
  set.seed(1)
  d <- data.frame(g = gl(20, 10), x = runif(200))
  d$y <- rbinom(200, 1, plogis(-0.5 + d$x + rnorm(20, sd = 0.7)[d$g]))
  m <- suppressWarnings(suppressMessages(lme4::glmer(y ~ x + (1 | g), data = d, family = binomial("cauchit"))))
  r <- R2_model(m)
  expect_lt(r[["Total"]], 0.5)          # it was 1 (100%): no residual variance
  expect_null(pm_r2_latent_var("cauchit"))
  expect_equal(pm_r2_latent_var("logit"), pi^2/3)
})
