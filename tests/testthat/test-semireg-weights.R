# predictmeans() of semireg() fits with weights, average = "response", response-scale differences and overall
# zero-inflated means (gap 4 of the review of 2026-12-29): one code with the other classes, so lmer(), gam() and
# semipred() are the references

sw_data <- function(n = 300) {
  set.seed(2)
  d <- data.frame(x = runif(n), A = factor(sample(c("a", "b", "c"), n, TRUE)),
                  B = factor(sample(c("p", "q"), n, TRUE, c(.7, .3))), g = factor(sample(1:12, n, TRUE)), w = rnorm(n))
  d$eta <- 1 + d$x + .4*(d$A == "b") + .6*(d$B == "q")*(d$A == "c") + rnorm(12, 0, .3)[d$g] +
    rnorm(12, 0, .3)[d$g]*d$x
  d$y <- exp(d$eta + rnorm(n, 0, .3))
  d
}
resp_cols <- c("response", "response.std.error", "response.conf.low", "response.conf.high")

test_that("weights and average = \"response\" equal lmer()'s where the smooth is a straight line", {
  skip_on_cran()
  d <- sw_data()
  f <- quiet(semireg(log(y) ~ A*B + x + s(w, k = 4) + (1 + x | g), data = d))
  expect_lt(attr(lme4::VarCorr(f$semer)$s_w, "stddev"), 1e-4)
  m <- quiet(lme4::lmer(log(y) ~ A*B + x + w + (1 + x | g), data = d))
  for (av in c("link", "response")) for (w in list("equal", "proportional", "cells", "rows", c(p = 1, q = 3))) {
    for (ba in c(FALSE, TRUE)) {
      a <- quiet(predictmeans(f, "A", average = av, weights = w, bias_adjust = ba))
      b <- quiet(predictmeans(m, "A", average = av, weights = w, bias_adjust = ba, vcov_adjust = FALSE,
                              df_method = "Satterthwaite"))
      k <- c("estimate", "std.error", "df", "conf.low", "conf.high", resp_cols)
      expect_equal(a$means[k], b$means[k], tolerance = 1e-3, ignore_attr = TRUE)
      expect_equal(a$pairs[c("estimate", resp_cols)], b$pairs[c("estimate", resp_cols)], tolerance = 1e-3,
                   ignore_attr = TRUE)
      expect_equal(a$settings[c("weights", "weights_by", "average", "estimand")],
                   b$settings[c("weights", "weights_by", "average", "estimand")])
    }
  }
  # equivalence on the response scale, atvar, and the contrasts of a result
  r <- quiet(predictmeans(f, "A:B", atvar = "B", average = "response", equivalence = c(-3, 3),
                          equivalence_scale = "response"))
  b <- quiet(predictmeans(m, "A:B", atvar = "B", average = "response", equivalence = c(-3, 3),
                          equivalence_scale = "response", vcov_adjust = FALSE, df_method = "Satterthwaite"))
  expect_equal(r$pairs$p.equiv, b$pairs$p.equiv, tolerance = 0.01)
  r <- quiet(predictmeans(f, "A:B", atvar = "B", average = "response"))
  C <- rbind(c(1, -1, 0, 0, 0, 0), c(0, 0, 0, 1, 0, -1))
  k <- c("estimate", resp_cols)
  expect_equal(quiet(contrastmeans(r, ctrmatrix = C))$contrasts[k], r$pairs[c(1, 5), k], tolerance = 1e-6,
               ignore_attr = TRUE)
})

test_that("weights with a curved smooth equal gam()'s with the same basis", {
  skip_on_cran()
  d <- sw_data()
  d$y <- log(d$y) + sin(6*d$x)
  f <- quiet(semireg(y ~ A*B + s(x, k = 8) + (1 | g), data = d))
  g <- mgcv::gam(y ~ A*B + s(x, k = 8) + s(g, bs = "re"), data = d, method = "REML")
  old <- options(predictmeans.semi_unconditional = FALSE)
  on.exit(options(old))
  for (w in c("equal", "proportional", "outer", "cells", "flat", "rows")) {
    a <- quiet(predictmeans(f, "A", weights = w))
    b <- quiet(predictmeans(g, "A", weights = w))
    expect_equal(a$means$estimate, b$means$estimate, tolerance = 1e-4)
    expect_equal(a$means$std.error, b$means$std.error, tolerance = 5e-3)
    expect_equal(a$pairs$estimate, b$pairs$estimate, tolerance = 1e-3)
  }
  expect_warning(a <- suppressMessages(predictmeans(f, "A", average = "response")), "back-transformed means")
  expect_equal(a$settings$average, "link")
})

test_that("over empty cells: the means average what exists on both scales, their pairs only common cells", {
  skip_on_cran()
  e <- subset(sw_data(), !(A == "c" & B == "q"))
  f <- quiet(semireg(log(y) ~ A*B + s(x, k = 6) + (1 | g), data = e))
  r <- quiet(predictmeans(f, "A", average = "response"))
  expect_equal(r$means$over, c(NA, NA, "B p"))
  expect_equal(is.na(r$pairs$response), c(FALSE, TRUE, TRUE))
  one <- quiet(predictmeans(f, "A:B"))$means
  expect_equal(r$means$response[3], one$response[one$A == "c" & one$B == "p"], tolerance = 1e-6)
})

test_that("overall means of zero-inflated semireg_tmb() fits: (1 - pi) mu, as semipred() and as computed by hand", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- sw_data()
  set.seed(3)
  d$z <- rpois(nrow(d), exp(d$eta))*rbinom(nrow(d), 1, ifelse(d$B == "q", .6, .8))
  f <- quiet(semireg_tmb(z ~ A*B + s(x, k = 6) + (1 | g), data = d, family = poisson, ziformula = ~ B))
  r <- quiet(predictmeans(f, "A:B", covariate = c(x = .3), mean_type = "overall"))
  s <- quiet(semipred(f, "A:B", covariate = "x", at = .3, mean_type = "overall"))$means
  k <- match(paste(r$means$A, r$means$B), paste(s$A, s$B))
  expect_equal(r$means$response, s$response[k], tolerance = 1e-6)
  expect_equal(r$means$response.std.error, s$response.std.error[k], tolerance = 1e-6)
  zi <- stats::plogis(unname(glmmTMB::fixef(f$semer)$zi) %*% rbind(1, c(0, 1)))
  mu <- quiet(predictmeans(f, "A:B", covariate = c(x = .3)))$means
  expect_equal(r$means$response, mu$response*(1 - zi[as.integer(mu$B)]), tolerance = 1e-6)
  # over B: the average of the cells' overall means, and its ratios
  a <- quiet(predictmeans(f, "A", covariate = c(x = .3), mean_type = "overall"))
  expect_equal(a$means$response, as.vector(tapply(r$means$response, r$means$A, mean)), tolerance = 1e-6)
  expect_equal(a$pairs$ratio[1], a$means$response[1]/a$means$response[2], tolerance = 1e-6)
  expect_equal(a$settings$component, "overall")
  expect_error(quiet(predictmeans(f, "A", mean_type = "overall", bias_adjust = TRUE)), "cannot be combined")
  e <- subset(d, !(A == "c" & B == "q"))
  fe <- quiet(semireg_tmb(z ~ A*B + s(x, k = 6) + (1 | g), data = e, family = poisson, ziformula = ~ 1))
  expect_error(quiet(predictmeans(fe, "A", mean_type = "overall")), "empty cells")
  # no zero inflation: the usual means, with a message
  expect_message(suppressWarnings(predictmeans(quiet(semireg(y ~ A + s(x, k = 5), data = d)), "A",
                                               mean_type = "overall")),
                 "has none")
})
