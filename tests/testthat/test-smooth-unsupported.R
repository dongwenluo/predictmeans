# Smooths that predictmeans cannot use stop with the way out: glmmTMB's own s() (semireg_tmb() fits the same model),
# bs = "ad" and "sz" in semireg() (mgcv::gam() fits them); functions that need no basis take glmmTMB's smooths

test_that("glmmTMB fits with their own s(): means stop with the semireg_tmb() call, the rest names the smooths", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(2)
  d <- data.frame(x = runif(200), A = factor(rep(c("a", "b"), 100)), g = factor(sample(1:10, 200, TRUE)))
  d$n <- rpois(200, exp(1 + sin(5*d$x) + rnorm(10, 0, .3)[d$g]))
  f <- quiet(glmmTMB::glmmTMB(n ~ A + s(x) + (1 | g), data = d, family = poisson, REML = TRUE))
  call <- "semireg_tmb(formula = n ~ A + s(x) + (1 | g), data = d, family = poisson, REML = TRUE)"
  for (e in list(quote(predictmeans(f, "A")), quote(contrastmeans(f, "A", "pairwise")),
                 quote(covariatemeans(f, "A", "x")),
                 quote(pm_joint(f, "A")), quote(pm_slopes(f, "x")), quote(pm_equation(f)))) {
    expect_error(eval(e), call, fixed = TRUE)
  }
  # the call in the message runs and is the same model
  s <- quiet(eval(str2lang(call)))
  expect_equal(quiet(R2_model(f))[["Total"]], quiet(R2_model(s))[["Total"]], tolerance = 1e-3)
  expect_equal(quiet(R2_model(f))[["s(x)"]], quiet(R2_model(s))[["s_x"]], tolerance = 1e-3)
  v <- quiet(varcomp(f))
  expect_equal(rownames(v), c("s(x).var", "g.(Intercept)"))
  expect_false("few_re_levels" %in% ids_of(v))
  expect_true(all(quiet(se_ranef(f))$group %in% c("s(x)", "g")))
})

test_that("bs = \"ad\" and \"sz\" in semireg() stop with what to use, and that works", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = runif(120), A = factor(rep(c("a", "b"), 60)))
  d$y <- sin(6*d$x) + rnorm(120, 0, .3)
  expect_error(semireg(y ~ A + s(x, bs = "ad"), data = d), "mgcv::gam()", fixed = TRUE)
  expect_error(semireg(y ~ s(x) + s(A, x, bs = "sz"), data = d), "s(x) + s(x, A, bs = \"fs\")", fixed = TRUE)
  expect_s3_class(quiet(semireg(y ~ A + s(x, bs = "os", k = 20), data = d)), "semireg")
  expect_s3_class(quiet(semireg(y ~ s(x) + s(x, A, bs = "fs"), data = d)), "semireg")
  g <- mgcv::gam(y ~ s(x) + s(A, x, bs = "sz"), data = d, method = "REML")
  p <- quiet(predictmeans(g, "A", covariate = c(x = .5)))$means
  expect_equal(p$estimate, as.vector(predict(g, data.frame(x = .5, A = c("a", "b")))), tolerance = 1e-8)
})
