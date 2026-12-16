## pm_equation(type = "by"): the coefficients of each level's equation are exact linear functions of the model's
## coefficients; references: the same model in the per-level parameterisation (y ~ f/x - 1), separate fits,
## pm_slopes(), glm and lmer fits.

eqby_data <- function() {
  set.seed(11)
  d <- data.frame(f = gl(3, 12, labels = c("a", "b", "c")), g = gl(2, 1, 36), x = runif(36, 1, 5), z = rnorm(36))
  d$y <- 1 + as.numeric(d$f) * d$x - 0.2 * d$x^2 + d$z + rnorm(36)
  d$n <- rpois(36, exp(0.5 + 0.3 * as.numeric(d$f) * log(d$x)))
  d
}

eqby_ref <- function(eq, ref, names) {
  cf <- summary(ref)$coefficients
  d <- eq$coefficients
  expect_equal(d$estimate, unname(cf[names, 1]), tolerance = 1e-8)
  expect_equal(d$std.error, unname(cf[names, 2]), tolerance = 1e-8)
}

test_that("ANCOVA y ~ f*x: one line per level = y ~ f/x - 1 (estimates, SEs, df) and separate fits", {
  skip_on_cran()
  d <- eqby_data()
  fl <- lm(y ~ f * x, data = d)
  eq <- pm_equation(fl, type = "by")
  expect_identical(eq$settings$by, "f")
  ref <- lm(y ~ f/x - 1, data = d)
  eqby_ref(eq, ref, c("fa", "fa:x", "fb", "fb:x", "fc", "fc:x"))
  expect_equal(eq$coefficients$df, rep(df.residual(fl), 6))
  for (l in levels(d$f)) {
    expect_equal(eq$coefficients$estimate[eq$coefficients$f == l], unname(coef(lm(y ~ x, d, subset = f == l))),
                 tolerance = 1e-8)
  }
  s <- pm_slopes(fl, "x", "f")$slopes
  expect_equal(eq$coefficients$std.error[eq$coefficients$term == "x"], s$std.error, tolerance = 1e-6)
  txt <- format(eq)
  expect_length(grep("^f = [abc]: ", txt), 3)
})

test_that("poly(x, 2) is written in powers of x: = y ~ f/(x + I(x^2)) - 1, other factor averaged, z held", {
  d <- eqby_data()
  fq <- lm(y ~ f * poly(x, 2) + g + z, data = d)
  eq <- pm_equation(fq, type = "by", covariate = "x")
  expect_identical(unique(eq$coefficients$term), c("(Intercept)", "x", "x^2"))
  # the same fit, parameterised per level; g averaged with equal weights and z at its mean in the intercepts
  ref <- lm(y ~ f/(x + I(x^2)) - 1 + g + z, data = d, contrasts = list(g = "contr.sum"))
  b <- coef(ref)
  V <- vcov(ref)
  for (l in levels(d$f)) {
    L <- matrix(0, 3, length(b), dimnames = list(NULL, names(b)))
    L[1, c(paste0("f", l), "z")] <- c(1, mean(d$z))
    L[2, paste0("f", l, ":x")] <- 1
    L[3, paste0("f", l, ":I(x^2)")] <- 1
    r <- eq$coefficients[eq$coefficients$f == l, ]
    expect_equal(r$estimate, unname(drop(L %*% b)), tolerance = 1e-8)
    expect_equal(r$std.error, unname(sqrt(diag(L %*% V %*% t(L)))), tolerance = 1e-8)
  }
  expect_true(any(grepl("Averaged over g", eq$notes)))
  expect_true(any(grepl("At z = ", eq$notes)))
  # raw and orthogonal polynomials give the same equations
  eq2 <- pm_equation(lm(y ~ f * poly(x, 2, raw = TRUE) + g + z, data = d), type = "by", covariate = "x")
  expect_equal(eq2$coefficients$estimate, eq$coefficients$estimate, tolerance = 1e-8)
})

test_that("a covariate in thousands and a cubic: exact (the QR is scaled)", {
  d <- eqby_data()
  d$w <- 1000 * d$x
  fc <- lm(y ~ f * poly(w, 3), data = d)
  eq <- pm_equation(fc, type = "by")
  ref <- lm(y ~ f/(w + I(w^2) + I(w^3)) - 1, data = d)
  p <- c("", ":w", ":I(w^2)", ":I(w^3)")
  eqby_ref(eq, ref, as.vector(t(outer(paste0("f", levels(d$f)), p, paste0))))
})

test_that("glm: log link in log(x), response form noted; = the per-level fit with z tests", {
  d <- eqby_data()
  g1 <- glm(n ~ f * log(x), family = poisson, data = d)
  eq <- pm_equation(g1, type = "by")
  ref <- glm(n ~ f/log(x) - 1, family = poisson, data = d)
  eqby_ref(eq, ref, c("fa", "fa:log(x)", "fb", "fb:log(x)", "fc", "fc:log(x)"))
  expect_true(all(is.infinite(eq$coefficients$df)))
  expect_true(any(grepl("exp(", format(eq), fixed = TRUE)))
  pp <- pm_publish(eq)
  expect_false("df" %in% pp$cols$label)
})

test_that("lmer: Kenward-Roger SEs and df as pm_slopes(); typical-unit note", {
  skip_on_cran()
  fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = Oats)
  eq <- pm_equation(fm, type = "by")
  s <- pm_slopes(fm, "nitro", "Variety")$slopes
  r <- eq$coefficients[eq$coefficients$term == "nitro", ]
  expect_equal(r$estimate, s$estimate, tolerance = 1e-8)
  expect_equal(r$std.error, s$std.error, tolerance = 1e-6)
  expect_equal(r$df, s$df, tolerance = 1e-6)
  # the intercepts are the means at nitro = 0
  pm <- predictmeans(fm, "Variety", covariate = c(nitro = 0))$means
  expect_equal(eq$coefficients$estimate[eq$coefficients$term == "(Intercept)"], pm$estimate, tolerance = 1e-8)
  expect_equal(eq$coefficients$std.error[eq$coefficients$term == "(Intercept)"], pm$std.error, tolerance = 1e-6)
  expect_true(any(grepl("typical unit", eq$notes)))
})

test_that("no interaction: one equation, factors averaged; no covariate or a spline stops", {
  d <- eqby_data()
  eq <- pm_equation(lm(y ~ f + x, data = d), type = "by")
  expect_length(eq$lines, 1)
  expect_identical(eq$settings$by, character(0))
  expect_error(pm_equation(lm(y ~ f, data = d), type = "by"), "no covariate")
  expect_error(pm_equation(lm(y ~ f * splines::ns(x, 3), data = d), type = "by"), "not a closed-form")
  expect_error(pm_equation(lm(y ~ f * x, data = d), type = "by", by = "g"), "'by' must name")
  expect_error(pm_equation(lm(y ~ f * x, data = d), type = "by", covariate = "q"), "'covariate' must name")
})

test_that("max_lines limits the lines, not the table; pm_publish of a fitted equation", {
  d <- eqby_data()
  eq <- pm_equation(lm(y ~ f * x, data = d), type = "by", max_lines = 2)
  expect_length(eq$lines, 2)
  expect_true(any(grepl("first 2 of 3", eq$notes)))
  expect_equal(nrow(eq$coefficients), 6)
  ft <- pm_equation(lm(y ~ f * x, data = d), type = "fitted")
  ref <- summary(lm(y ~ f * x, data = d))$coefficients
  expect_equal(ft$coefficients$estimate, unname(ref[, 1]), tolerance = 1e-10)
  expect_equal(ft$coefficients$std.error, unname(ref[, 2]), tolerance = 1e-10)
  expect_equal(ft$coefficients$p.value, unname(ref[, 4]), tolerance = 1e-10)
  expect_s3_class(pm_publish(ft), "pm_publish")
  expect_error(pm_publish(pm_equation(lm(y ~ f * x, data = d))), "has no coefficient table")
})

test_that("a level whose slope is aliased is not estimable (never another level's slope)", {
  d <- eqby_data()
  d$x[d$f == "c"] <- 3
  eq <- pm_equation(lm(y ~ f * x, data = d), type = "by")
  r <- eq$coefficients
  expect_true(all(is.na(r$estimate[r$f == "c"])))
  expect_false(any(r$estimable[r$f == "c"]))
  expect_equal(r$estimate[r$f == "a"], unname(coef(lm(y ~ x, d, subset = f == "a"))), tolerance = 1e-8)
  expect_true(any(grepl("not estimable", format(eq))))
  expect_true(any(grepl("\u2013 : not estimable", format(pm_publish(eq)), fixed = TRUE)) ||
                any(grepl("not estimable", pm_publish(eq)$notes$text)))
})
