## lme4 fits made on rescaled fixed-effect columns (lmerControl(autoscale = TRUE) of lme4 2.1, check.scaleX with
## "rescale"): every result is that of the plain fit, in the data's units (pm_mer_unscale(), R/utils-refit.R).
## The reference is the plain fit of the same model.
num_cols <- function(x) {
  x <- as.data.frame(x)
  x[vapply(x, is.numeric, NA)]
}
sleep3 <- function() {
  s <- transform(lme4::sleepstudy, g = factor(as.integer(Subject) %% 3), x2 = as.integer(Subject) * 1000 + Days)
  s$x3 <- 2 * s$Days
  s
}
lmer_tight <- function(...) lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-9), ...)
has_autoscale <- "autoscale" %in% names(formals(lme4::lmerControl))

test_that("an lmer() fit on rescaled columns has the results of the plain fit", {
  skip_on_cran()
  skip_if_not(has_autoscale)
  s <- sleep3()
  controls <- list(lmer_tight(autoscale = TRUE), lmer_tight(check.scaleX = "silent.rescale"))
  same <- function(f, results) {
    environment(f) <- environment()                                    # (where a refit finds 'ct')
    r <- quiet(lme4::lmer(f, s, control = lmer_tight()))
    for (ct in controls) {
      m <- quiet(lme4::lmer(f, s, control = ct))
      for (g in results) expect_equal(quiet(g(m)), quiet(g(r)), tolerance = 1e-4, ignore_attr = TRUE)
    }
  }
  slopes <- function(m) num_cols(pm_slopes(m, "Days")$slopes)
  # one covariate, and one dropped (lme4 converts neither back itself)
  same(Reaction ~ Days + (1 | Subject), list(slopes))
  same(Reaction ~ Days + x3 + x2 + (1 | Subject), list(function(m) num_cols(pm_slopes(m, "x2")$slopes),
                                                       function(m) num_cols(varcomp(m))))
  same(Reaction ~ g * Days + x2 + (1 | Subject), list(
    slopes, function(m) num_cols(predictmeans(m, "g", adj = "none")$pairs),
    function(m) num_cols(anova(m, advice = FALSE)), function(m) num_cols(varcomp(m)),
    function(m) num_cols(se_ranef(m)), function(m) unlist(num_cols(R2_model(m))),
    function(m) num_cols(permmodels(m, nperm = 9, seed = 1)$COEFFICENTS),
    function(m) num_cols(bootmodels(m, nsim = 9, seed = 1)$COEFFICENTS)))
})

test_that("centred columns without an intercept are another model: a stop", {
  skip_if_not(has_autoscale)
  m <- quiet(lme4::lmer(Reaction ~ 0 + g + Days + (1 | Subject), sleep3(), control = lmer_tight(autoscale = TRUE)))
  expect_error(quiet(predictmeans(m, "g")), "centred columns without an intercept")
})

test_that("a glmer() fit on rescaled columns: SEs from its Hessian, refits on the user's scale", {
  skip_on_cran()
  skip_if_not(has_autoscale)
  set.seed(5)
  d <- expand.grid(i = 1:10, g = factor(1:20))
  d$trt <- factor(as.integer(d$g) %% 2)
  d$x <- rnorm(200, 5, 3)
  d$y <- rpois(200, exp(0.3 + 0.1 * d$x + 0.3 * (d$trt == "1") + 0.4 * rnorm(20)[d$g]))
  d$x300 <- 300 * d$x                                                  # (lme4::refit() of the plain fit fails)
  fit <- function(f, ...) {
    quiet(lme4::glmer(f, d, family = poisson, control = lme4::glmerControl(optimizer = "bobyqa",
                                                                           optCtrl = list(rhoend = 1e-9), ...)))
  }
  r <- fit(y ~ trt * x + (1 | g))
  m <- fit(y ~ trt * x + (1 | g), autoscale = TRUE)
  w <- fit(y ~ trt * x300 + (1 | g), autoscale = TRUE)
  pairs_of <- function(m) num_cols(quiet(predictmeans(m, "trt", adj = "none"))$pairs)
  expect_equal(pairs_of(m), pairs_of(r), tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(pairs_of(w), pairs_of(r), tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(quiet(varcomp(m))$SE, quiet(varcomp(r))$SE, tolerance = 1e-4)
  b <- function(m) unname(lme4::fixef(quiet(pm_mer_refit(pm_unpad(m), d$y + 1))))
  expect_equal(b(m), b(r), tolerance = 1e-4)
  expect_equal(b(w) * c(1, 1, 300, 300), b(r), tolerance = 1e-4)
})

test_that("semireg() with a rescaling control is the plain fit", {
  skip_on_cran()
  skip_if_not(has_autoscale)
  s <- sleep3()
  s$z <- rep(seq(0, 1, length.out = 60), 3)
  fit <- function(ct) quiet(semireg(Reaction ~ g * Days + s(z, bs = "os") + (1 | Subject), data = s, control = ct))
  p <- function(m) num_cols(quiet(predictmeans(m, "g", adj = "none"))$pairs)
  expect_equal(p(fit(lmer_tight(autoscale = TRUE))), p(fit(lmer_tight())), tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("rescaled raw years: year^2 has the results of the centred year, year^3 stops with what to do", {
  skip_on_cran()
  skip_if_not(has_autoscale)
  set.seed(2)
  d <- expand.grid(year = 2000:2011, id = factor(1:15))
  d$trt <- factor(as.integer(d$id) %% 3)
  d$yc <- d$year - 2005
  d$y <- 1 + 0.2 * d$yc - 0.03 * d$yc^2 + rnorm(15)[d$id] + rnorm(180)
  m <- quiet(lme4::lmer(y ~ trt + year + I(year^2) + (1 | id), d, control = lmer_tight(autoscale = TRUE)))
  r <- quiet(lme4::lmer(y ~ trt + yc + I(yc^2) + (1 | id), d, control = lmer_tight()))
  p <- function(m) num_cols(quiet(predictmeans(m, "trt", adj = "none"))$pairs)
  expect_equal(p(m), p(r), tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(num_cols(quiet(pm_slopes(m, "year"))$slopes), num_cols(quiet(pm_slopes(r, "yc"))$slopes),
               tolerance = 1e-4, ignore_attr = TRUE)
  m <- quiet(lme4::lmer(y ~ trt + year + I(year^2) + I(year^3) + (1 | id), d, control = lmer_tight(autoscale = TRUE)))
  expect_error(quiet(predictmeans(m, "trt")), "Centre them in the data")
})
