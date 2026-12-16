# pm_equation() and pm_publish(): fixes of the Rule 1 review of 2026-12-16.

test_that("type = 'by' stops where a covariate of the equation is in a smooth; other smooths held at a value", {
  skip_on_cran()
  set.seed(2)
  d <- data.frame(f = gl(2, 100), x = runif(200), z = runif(200))
  d$y <- sin(4 * d$x) + d$z * (d$f == "2") + rnorm(200, 0, .3)
  d$cnt <- rpois(200, exp(sin(4 * d$x)))
  fp <- semireg(cnt ~ s(x, bs = "os", k = 10), data = d, family = poisson)
  expect_error(pm_equation(fp, type = "by"), "semireg fit with smooths")
  g1 <- mgcv::gam(y ~ f * x + s(x), data = d)
  expect_error(pm_equation(g1, type = "by"), "not a closed-form equation in x")
  g2 <- mgcv::gam(y ~ f * z + s(x), data = d)
  e <- pm_equation(g2, type = "by")
  co <- e$coefficients
  nd <- data.frame(f = factor(c("1", "2")), z = 0.5, x = mean(d$x))
  eq <- co$estimate[co$term == "(Intercept)"] + 0.5 * co$estimate[co$term == "z"]
  expect_equal(eq, as.vector(predict(g2, nd)), tolerance = 1e-10)
})

test_that("digits are raised until the printed equation gives the fitted values (a covariate far from 0)", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(f = gl(2, 42), year = rep(2000:2020, 4))
  d$y <- 5 + 0.3 * (d$year - 2010) + rnorm(84)
  m <- lm(y ~ f * (year + I(year^2)), d)
  e <- pm_equation(m, type = "by")
  expect_gt(e$digits, 4)
  expect_match(e$notes[1], "4 would not reproduce the fitted values")
  co <- e$coefficients[e$coefficients$f == "1", "estimate"]
  yr <- c(2000, 2010, 2020)
  shown <- signif(co[1], e$digits) + signif(co[2], e$digits) * yr + signif(co[3], e$digits) * yr^2
  expect_equal(shown, unname(predict(m, data.frame(f = factor("1", levels = 1:2), year = yr))), tolerance = 1e-3)
  expect_gt(pm_equation(m, type = "fitted")$digits, 4)
  # an orthogonal polynomial in year is the same quadratic (no 'spline' stop)
  ep <- pm_equation(lm(y ~ f * poly(year, 2), d), type = "by")
  expect_equal(ep$coefficients$estimate, e$coefficients$estimate, tolerance = 1e-6)
  # pm_publish(): each coefficient to the precision of its SE (year^2 is not 0.00)
  p <- pm_publish(e)
  v <- p$cells$value[p$cells$col == "est"]
  dg <- pm_publish_cell_digits(p)[p$cells$col == "est"]
  expect_true(all(round(v, dg) != 0))
  # an ordinary fit keeps the digits asked
  fo <- lm(yield ~ Variety * nitro, transform(nlme::Oats, Variety = factor(Variety, ordered = FALSE)))
  expect_identical(pm_equation(fo, type = "fitted")$digits, 4)
})

test_that("a separated level: no SE in the coefficient table, the fit's advice stored and printed", {
  set.seed(1)
  d <- data.frame(f = gl(3, 20), x = runif(60))
  d$s <- rbinom(60, 1, 0.5)
  d$s[d$f == "2"] <- 1
  m <- suppressWarnings(glm(s ~ f + x, binomial, d))
  e <- pm_equation(m, type = "fitted")
  r <- e$coefficients[e$coefficients$term == "f2", ]
  expect_identical(r$estimate, Inf)
  expect_true(is.na(r$std.error) && is.na(r$p.value))
  expect_true("param_at_boundary" %in% advice(e)$id)
  expect_output(print(e), "Advice")
  expect_true(any(grepl("^Caution", format(pm_publish(e)))))
})

test_that("glmmTMB Gamma dispersion model is written for the shape (glmmTMB's parameter)", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(1)
  d <- data.frame(x = runif(200), f = gl(2, 100))
  d$z <- rgamma(200, shape = c(3, 6)[d$f], rate = c(3, 6)[d$f] / exp(0.5 + d$x))
  m0 <- glmmTMB::glmmTMB(z ~ x, family = Gamma(link = "log"), data = d)
  expect_equal(unname(glmmTMB::fixef(m0)$disp), -log(sigma(m0)^2), tolerance = 1e-8)   # (log shape = -log phi)
  m <- glmmTMB::glmmTMB(z ~ x, family = Gamma(link = "log"), dispformula = ~ f, data = d)
  e <- pm_equation(m)
  expect_true(e$parts$lp_disp$shape)
  txt <- format(e)
  expect_true(any(grepl("log(\u03bd_i)", txt, fixed = TRUE)) || any(grepl("log(nu_i)", txt, fixed = TRUE)))
  expect_true(any(grepl("the shape of the gamma distribution", txt)))
})

test_that("offsets and weights given as arguments are written (gam, betareg)", {
  skip_on_cran()
  set.seed(5)
  d <- data.frame(f = gl(3, 30), x = runif(90), t = runif(90, 1, 5))
  d$cnt <- rpois(90, d$t * exp(d$x))
  g <- mgcv::gam(cnt ~ f + s(x), offset = log(t), family = poisson, data = d)
  expect_identical(pm_equation(g)$parts$offsets, "log(t)")
  skip_if_not_installed("betareg")
  d$p <- rbeta(90, 2, 3)
  b <- betareg::betareg(p ~ f + x, data = d, offset = log(t))
  expect_identical(pm_equation(b)$parts$offsets, "log(t)")
})

test_that("rstanarm offsets and weights are written", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  set.seed(5)
  d <- data.frame(f = gl(3, 30), x = runif(90), t = runif(90, 1, 5), w = runif(90, 0.5, 2))
  d$cnt <- rpois(90, d$t * exp(d$x))
  d$y <- rnorm(90, d$x, 1 / sqrt(d$w))
  m <- suppressWarnings(rstanarm::stan_glm(cnt ~ f + x, offset = log(t), family = poisson, data = d, chains = 1,
                                           iter = 300, refresh = 0, seed = 1))
  expect_identical(pm_equation(m)$parts$offsets, "log(t)")
  m2 <- suppressWarnings(rstanarm::stan_glm(y ~ f + x, weights = w, data = d, chains = 1, iter = 300, refresh = 0,
                                            seed = 1))
  expect_identical(pm_equation(m2)$parts$weights, "w")
})

test_that("corSymm correlations are named by their positions and equal nlme's", {
  g <- nlme::gls(distance ~ age, nlme::Orthodont, correlation = nlme::corSymm(form = ~ 1 | Subject))
  e <- pm_equation(g, type = "fitted")
  est <- e$parts$residual$cor$est
  expect_identical(names(est), c("1,2", "1,3", "1,4", "2,3", "2,4", "3,4"))
  C <- nlme::corMatrix(g$modelStruct$corStruct)[[1]]
  expect_equal(unname(est), C[upper.tri(C)][c(1, 2, 4, 3, 5, 6)], tolerance = 1e-12)
  expect_output(print(e), "1,2")
})

test_that("wording: a slope per level without a common slope; indicator coding without intercept", {
  d <- transform(nlme::Oats, nitro = as.numeric(as.character(nitro)), Variety = factor(Variety, ordered = FALSE),
                 Block = factor(Block, ordered = FALSE))
  w1 <- paste(format(pm_equation(lm(yield ~ Variety + Variety:nitro, d))), collapse = " ")
  expect_match(w1, ": the slope of nitro for each level of Variety", fixed = TRUE)
  w2 <- paste(format(pm_equation(lm(yield ~ Variety * nitro, d))), collapse = " ")
  expect_match(w2, "the deviation of the slope of nitro for each level of Variety", fixed = TRUE)
  n3 <- pm_equation(lm(yield ~ 0 + Variety + Block, d))$notes
  expect_match(n3, "Variety: an indicator for every level", fixed = TRUE)
  expect_match(n3, "Block: contr.treatment", fixed = TRUE)
  # nested A + A:B: B is coded by its contrasts within each level of A (R's terms), as the note says
  n4 <- pm_equation(lm(yield ~ Block + Block:Variety, d))$notes
  expect_match(n4, "Block, Variety: contr.treatment", fixed = TRUE)
})

test_that("clear stops: gam random slopes, clm equidistant thresholds, MCMCglmm rcov, anova of the intercept only", {
  skip_on_cran()
  set.seed(4)
  d <- data.frame(g = gl(12, 10), x = runif(120))
  d$y <- rnorm(12)[d$g] * d$x + rnorm(120)
  expect_error(pm_equation(mgcv::gam(y ~ x + s(g, x, bs = "re"), data = d)), "of one factor only")
  skip_if_not_installed("ordinal")
  expect_error(pm_equation(ordinal::clm(rating ~ temp, data = ordinal::wine, threshold = "equidistant")),
               "threshold = \"equidistant\"")
  a <- anova(lme4::lmer(Reaction ~ 1 + (1 | Subject), lme4::sleepstudy), type = 3)
  expect_error(pm_publish(a), "intercept = TRUE keeps it")
  skip_if_not_installed("MCMCglmm")
  set.seed(1)
  o <- as.data.frame(nlme::Oats)
  o$Block <- factor(o$Block, ordered = FALSE)
  o$Variety <- factor(o$Variety, ordered = FALSE)
  mc <- MCMCglmm::MCMCglmm(yield ~ nitro, random = ~ Block, rcov = ~ idh(Variety):units, data = o, verbose = FALSE,
                           nitt = 1300, burnin = 300)
  mc$data <- o
  expect_error(pm_equation(mc), "rcov = ~units")
})
