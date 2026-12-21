## Means that cannot be estimated, in every model class (outside review 2026-12-21, item 1): NA on every scale
## (estimate, SE, df, limits, response columns, letters, vcov), their non-estimable pairs NA, the others kept.

pm_ne_data <- function() {
  set.seed(1)
  d <- expand.grid(A = factor(c("a1", "a2", "a3")), Blk = factor(1:8), r = 1:3)
  d$z <- as.numeric(d$A == "a3")                     # z aliased with level a3
  d$x <- stats::runif(nrow(d))
  u <- stats::rnorm(8, sd = 0.3)
  d$y <- exp(1 + 0.3 * as.numeric(d$A) + u[d$Blk] + stats::rnorm(nrow(d), sd = 0.2))
  d$cnt <- stats::rpois(nrow(d), d$y)
  d
}

pm_ne_check <- function(r) {
  m <- r$means
  ne <- !m$estimable
  expect_identical(which(ne), 3L)                      # a3 at z = 0: not identified
  cols <- grep("^(estimate|std\\.error|df$|conf\\.|comparison\\.|response)", names(m), value = TRUE)
  expect_true(all(is.na(as.matrix(m[ne, cols]))))
  expect_false(anyNA(as.matrix(m[!ne, cols])))
  if (!is.null(m$group)) expect_true(is.na(m$group[ne]))
  V <- vcov(r)
  expect_true(all(is.na(V[ne, ])) && all(is.na(V[, ne])))
  tr <- tidy(r, scale = if (is.null(m$response)) "model" else "response")
  expect_true(is.na(tr$estimate[ne]))
  p <- r$pairs
  one <- p$level1 == "a1" & p$level2 == "a2"
  expect_false(is.na(p$estimate[one]))                 # the estimable pair is kept
  expect_true(all(is.na(p$estimate[!one])))
  expect_true("nonestimable_means" %in% advice(r)$id)
}

test_that("a level aliased with a covariate fixed elsewhere: NA in every class, gam and semireg included", {
  skip_on_cran()
  d <- pm_ne_data()
  q <- function(e) suppressWarnings(suppressMessages(e))
  fits <- list(lm = lm(log(y) ~ A + z + x, d), glm = glm(cnt ~ A + z + x, poisson, d),
               lmer = q(lme4::lmer(log(y) ~ A + z + x + (1 | Blk), d)),
               glmer = q(lme4::glmer(cnt ~ A + z + x + (1 | Blk), d, family = poisson)),
               gam = mgcv::gam(cnt ~ A + z + s(x), data = d, family = poisson),
               semireg = q(semireg(log(y) ~ A + z + s(x) + (1 | Blk), data = d)),
               semireg_pois = q(semireg(cnt ~ A + z + s(x) + (1 | Blk), data = d, family = poisson)))
  if (requireNamespace("glmmTMB", quietly = TRUE))
    fits$tmb <- glmmTMB::glmmTMB(cnt ~ A + z + x + (1 | Blk), d, family = poisson)
  for (nm in names(fits)) {
    r <- q(predictmeans(fits[[nm]], "A", covariate = c(z = 0)))
    pm_ne_check(r)
  }
  # gam: the estimable means are those of predict.gam(); a3 is estimable at its own z = 1 only
  g <- fits$gam
  r0 <- q(predictmeans(g, "A", covariate = c(z = 0)))
  nd <- data.frame(A = factor(c("a1", "a2"), levels(d$A)), z = 0, x = mean(d$x))
  expect_equal(r0$means$estimate[1:2], as.vector(predict(g, nd)), tolerance = 1e-10)
  r1 <- q(predictmeans(g, "A", covariate = c(z = 1)))
  expect_identical(r1$means$estimable, c(FALSE, FALSE, TRUE))
  expect_equal(r1$means$estimate[3], as.vector(predict(g, data.frame(A = factor("a3", levels(d$A)), z = 1,
                                                                       x = mean(d$x)))), tolerance = 1e-10)
  # by default each level takes its own value of z: all estimable, the same as at those values
  rd <- q(predictmeans(g, "A"))
  expect_true(all(rd$means$estimable))
  expect_equal(rd$means$estimate, c(r0$means$estimate[1:2], r1$means$estimate[3]), tolerance = 1e-10)
  # a gam whose parametric part is identified: no null space, nothing changes
  expect_length(pm_gam_dropped(mgcv::gam(cnt ~ A + s(x), data = d, family = poisson)), 0)
  # (which of the two aliased columns mgcv zeroes depends on the platform's pivoting: Aa3 here, z on macOS)
  expect_length(pm_gam_dropped(g), 1)
  expect_true(pm_gam_dropped(g) %in% c("Aa3", "z"))
})

test_that("gaussian gam: an aliased level is found from the rank (mgcv splits its coefficient, no zero)", {
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(2)
  d <- data.frame(g = factor(rep(1:4, each = 15)), z = runif(60))
  d$x2 <- as.numeric(d$g == "4")
  d$y <- as.numeric(d$g) + sin(3*d$z) + rnorm(60, sd = .3)
  m <- mgcv::gam(y ~ g + x2 + s(z), data = d)
  expect_length(pm_gam_dropped(m), 0)                        # (no zeroed coefficient: the old trigger missed it)
  expect_true(pm_gam_rank_deficient(m))
  r0 <- q(predictmeans(m, "g", covariate = c(x2 = 0)))
  expect_identical(r0$means$estimable, c(TRUE, TRUE, TRUE, FALSE))
  expect_true(is.na(r0$means$estimate[4]))
  nd <- data.frame(g = factor(1:4), x2 = c(0, 0, 0, 1), z = mean(d$z))
  rd <- q(predictmeans(m, "g"))                              # each level at its own x2, as lm
  expect_equal(rd$means$estimate, as.vector(predict(m, nd)), tolerance = 1e-10)
  expect_true("aliased_covariate" %in% advice(rd)$id)
  expect_false(pm_gam_rank_deficient(mgcv::gam(y ~ g + s(z), data = d)))
})

test_that("semireg: cells without data are left out (were response 1 with SE 0), on both scales", {
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(f = factor(1:2), g = factor(1:2), rep = 1:30)
  d <- subset(d, !(f == 2 & g == 2))
  d$x <- stats::runif(nrow(d))
  d$y <- exp(1 + sin(6 * d$x) + as.numeric(d$f) + stats::rnorm(nrow(d), sd = 0.2))
  d$z <- stats::rpois(nrow(d), d$y)
  for (fit in list(suppressMessages(semireg(log(y) ~ f * g + s(x), data = d)),
                   suppressMessages(semireg(z ~ f * g + s(x), data = d, family = poisson)))) {
    r <- suppressMessages(predictmeans(fit, "f:g", adj = "none"))
    expect_identical(paste(r$means$f, r$means$g), c("1 1", "1 2", "2 1"))
    expect_true(all(r$means$estimable) && !anyNA(r$means$response) && all(r$means$response.std.error > 0))
    expect_identical(dim(vcov(r)), c(3L, 3L))
    expect_equal(nrow(r$pairs), 3)
    expect_false(anyNA(tidy(r, scale = "response")$estimate))
    expect_equal(nrow(r$settings$covariates), 1)       # x held at one value, not "at the value of each level"
  }
})

test_that("pm_mask_nonestimable(): every derived column NA, keys and n kept", {
  m <- data.frame(A = c("a", "b"), x = c(1, 1), estimate = c(1, 2), std.error = 1, df = 5, conf.low = 0,
                  conf.high = 3, comparison.low = 0, comparison.high = 2, response = 3, response.std.error = 1,
                  response.conf.low = 1, response.conf.high = 4, group = c("a", "b"), n = c(4L, 0L),
                  estimable = c(TRUE, FALSE))
  out <- pm_mask_nonestimable(m)
  expect_identical(out[1, ], m[1, ])
  expect_true(all(is.na(out[2, c("estimate", "std.error", "df", "conf.low", "conf.high", "comparison.low",
                                 "comparison.high", "response", "response.std.error", "response.conf.low",
                                 "response.conf.high", "group")])))
  expect_identical(out[2, c("A", "x", "n", "estimable")], m[2, c("A", "x", "n", "estimable")])
  # a factor called "group" is a key; the letters are then ".group"
  g <- data.frame(group = factor(c("a", "b")), estimate = 1:2, .group = c("a", "b"), estimable = c(TRUE, FALSE))
  out <- pm_mask_nonestimable(g, "group")
  expect_identical(out$group, g$group)
  expect_identical(out$.group, c("a", NA))
})
