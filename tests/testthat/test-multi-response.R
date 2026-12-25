## Several responses (R/multi-response.R): lm(cbind(y1, y2) ~ ...) and VGAM::vglm() fits whose means are linear
## predictors. References: the fits of each response on its own, lm(y1 - y2) for differences between responses,
## manova() for Hotelling's T^2, glm(), glm.nb() and betareg() for vglm.

mr_data <- function() {
  set.seed(1)
  d <- data.frame(g = gl(3, 10, labels = c("a", "b", "c")), b = gl(2, 1, 30), x = rnorm(30))
  d$y1 <- 10 + as.integer(d$g) + rnorm(30)
  d$y2 <- 100 * (d$y1 / 2 + rnorm(30))
  d$n1 <- rpois(30, 3 + 2 * as.integer(d$g))
  d$n2 <- rpois(30, 8)
  d
}
cols <- c("estimate", "std.error", "df", "conf.low", "conf.high")

test_that("lm of several responses: means, pairs, limits and letters of each response's own fit", {
  d <- mr_data()
  d$y2[3] <- NA                                         # (left out of both responses by lm())
  w <- d$w <- rep(1:3, 10)
  m <- lm(cbind(y1, y2) ~ g + b + x, d, weights = w)
  r <- predictmeans(m, "g", adj = "tukey")
  expect_equal(r$settings$modelterm, "trait:g")
  expect_equal(r$settings$atvar, "trait")
  for (y in c("y1", "y2")) {
    one <- predictmeans(lm(reformulate(c("g", "b", "x"), y), d, subset = !is.na(y2), weights = w), "g", adj = "tukey")
    i <- r$means$trait == y
    expect_equal(r$means[i, cols], one$means[cols], ignore_attr = TRUE)
    expect_equal(trimws(r$means$group[i]), trimws(one$means$group))
    j <- r$pairs$by == y
    p <- c(cols, "statistic", "p.value", "p.adj", "adj.conf.low", "adj.conf.high", "lsd")
    expect_equal(r$pairs[j, p], one$pairs[p], ignore_attr = TRUE)
  }
  expect_equal(nrow(r$pairs), 6)
  # aov, df_method = "residual", the user's own covariance: the same numbers
  expect_equal(predictmeans(aov(cbind(y1, y2) ~ g + b + x, d, weights = w), "g")$means[cols], r$means[cols])
  expect_equal(predictmeans(m, "g", df_method = "residual")$means[cols], r$means[cols])
  m0 <- lm(cbind(y1, y2) ~ g + b + x, d)
  expect_equal(predictmeans(m0, "g", vcov = vcov)$means[cols], predictmeans(m0, "g")$means[cols])
  expect_error(predictmeans(m, "g", vcov = "HC3"), "Robust covariances are not available")
  # without a comparison asked for: none reported
  expect_false(predictmeans(m, "g")$settings$compare)
})

test_that("differences between responses: exact t of lm(y1 - y2), Satterthwaite df otherwise", {
  d <- mr_data()
  m <- lm(cbind(y1, y2) ~ g + b + x, d)
  r <- predictmeans(m, "trait:g", adj = "none")
  one <- predictmeans(lm(y1 - y2 ~ g + b + x, d), "g")$means
  p <- r$pairs
  for (k in c("a", "b", "c")) {
    i <- which(p$level1 == paste0("y1:", k) & p$level2 == paste0("y2:", k))
    expect_equal(p[i, cols], one[one$g == k, cols], ignore_attr = TRUE)
  }
  # y1:a - y2:b: 2 E^2 / Var of the estimated variance, from the Wishart distribution of S
  i <- which(p$level1 == "y1:b" & p$level2 == "y2:a")
  X <- model.matrix(m)
  S <- crossprod(residuals(m)) / 25
  K1 <- predictmeans::Kmatrix(lm(y1 ~ g + b + x, d), "g")$K
  A <- cbind(K1[2, ], -K1[1, ])
  M <- S %*% crossprod(A, solve(crossprod(X), A))
  expect_equal(p$std.error[i], sqrt(sum(diag(M))))
  expect_equal(p$df[i], 25 * sum(diag(M))^2 / sum(M * t(M)))
  expect_true(all(p$df >= 25 - 1e-8))
  expect_true("across_responses" %in% advice(r)$id)
  expect_false("across_responses" %in% advice(predictmeans(m, "g", adj = "none"))$id)
  expect_error(predictmeans(m, "trait:g", adj = "scheffe"), "within one response")
  expect_error(contrastmeans(r, ctrmatrix = rbind(c(1, 0, 0, -1, 0, 0), c(0, 1, 0, 0, 0, -1)), adj = "scheffe"),
               "within one response")
})

test_that("joint tests: F of each response, Hotelling's T^2 for one contrast over responses, else a stop", {
  d <- mr_data()
  m <- lm(cbind(y1, y2) ~ b + x + g, d)
  j <- pm_joint(m, "g")
  expect_equal(as.character(j$trait), c("y1", "y2"))
  for (y in 1:2) {
    a <- anova(lm(reformulate(c("b", "x", "g"), paste0("y", y)), d))["g", ]
    expect_equal(c(j$df1[y], j$df2[y], j$statistic[y], j$p.value[y]), c(a$Df, 25, a$`F value`, a$`Pr(>F)`))
  }
  d2 <- subset(d, g != "c")
  m2 <- lm(cbind(y1, y2) ~ b + x + g, d2)
  C <- rbind(c(1, -1, 0, 0), c(0, 0, 1, -1))
  h <- pm_joint(m2, "trait:g", ctrmatrix = C)
  ref <- summary(manova(cbind(y1, y2) ~ b + x + g, d2), test = "Hotelling")$stats["g", ]
  expect_equal(c(h$statistic, h$df1, h$df2, h$p.value), unname(ref[c("approx F", "num Df", "den Df", "Pr(>F)")]))
  # the same from the result, and with the model's covariance given
  expect_equal(pm_joint(predictmeans(m2, "trait:g"), ctrmatrix = C)$statistic, h$statistic)
  expect_equal(pm_joint(m2, "trait:g", ctrmatrix = C, vcov = vcov(m2))$statistic, h$statistic)
  expect_equal(contrastmeans(m2, "trait:g", ctrmatrix = C, joint = TRUE)$joint$p.value, h$p.value)
  expect_error(pm_joint(m, "trait:g"), "multivariate tests of anova")
})

test_that("contrasts, slopes and curves by response equal those of each response's own fit", {
  d <- mr_data()
  m <- lm(cbind(y1, y2) ~ g * x, d)
  f <- list(y1 = lm(y1 ~ g * x, d), y2 = lm(y2 ~ g * x, d))
  ct <- contrastmeans(m, "g", ctrmatrix = "pairwise", adj = "holm", joint = TRUE)
  expect_equal(ct$settings$families$n, 2)
  expect_equal(ct$contrasts$contrast[1], "y1: a - b")
  sl <- pm_slopes(m, "x", "g", adj = "tukey")
  expect_equal(nrow(sl$pairs), 6)
  cv <- covariatemeans(m, "g", "x", at = c(-1, 0, 1))
  for (y in 1:2) {
    c1 <- contrastmeans(f[[y]], "g", ctrmatrix = "pairwise", adj = "holm", joint = TRUE)
    k <- c(cols, "p.value", "p.adj")
    expect_equal(ct$contrasts[(y - 1) * 3 + 1:3, k], c1$contrasts[k], ignore_attr = TRUE)
    expect_equal(ct$joint$statistic[y], c1$joint$statistic)
    s1 <- pm_slopes(f[[y]], "x", "g", adj = "tukey")
    expect_equal(sl$slopes[(y - 1) * 3 + 1:3, cols], s1$slopes[cols], ignore_attr = TRUE)
    expect_equal(sl$pairs[(y - 1) * 3 + 1:3, k], s1$pairs[k], ignore_attr = TRUE)
    v1 <- covariatemeans(f[[y]], "g", "x", at = c(-1, 0, 1))
    expect_equal(cv$means[cv$means$trait == names(f)[y], cols], v1$means[cols], ignore_attr = TRUE)
  }
  expect_equal(contrastmeans(m, "g", ctrmatrix = c(1, -1, 0))$contrasts$contrast, c("y1: contrast 1", "y2: contrast 1"))
})

test_that("the transformation in the formula is undone when it is the same for every response", {
  d <- mr_data()
  one <- predictmeans(lm(log(y2) ~ g, d), "g")$means
  for (m in list(lm(log(cbind(y1, y2)) ~ g, d), lm(cbind(log(y1), log(y2)) ~ g, d))) {
    r <- suppressMessages(predictmeans(m, "g"))$means
    expect_equal(r$response[4:6], one$response)
    expect_equal(r$response.conf.high[4:6], one$response.conf.high)
  }
  expect_message(r <- predictmeans(lm(cbind(log(y1), y2) ~ g, d), "g"), "transformed in different ways")
  expect_null(r$means$response)
  expect_error(suppressMessages(predictmeans(lm(log(cbind(y1, y2)) ~ g, d), "g", bias_adjust = TRUE)),
               "several responses")
})

test_that("missing cells, a covariate named trait, many responses and offsets", {
  d <- mr_data()
  d$b[d$g == "c"] <- "1"
  m <- lm(cbind(y1, y2) ~ g * b, d)
  r <- suppressWarnings(predictmeans(m, "g:b"))$means
  one <- suppressWarnings(predictmeans(lm(y2 ~ g * b, d), "g:b"))$means
  expect_equal(r[r$trait == "y2", c("estimable", cols)], one[c("estimable", cols)], ignore_attr = TRUE)
  expect_equal(nrow(r), 10)                              # (g:b has five cells)
  d$trait <- d$x
  r <- predictmeans(lm(cbind(y1, y2) ~ g + trait, d), "g")
  expect_equal(names(r$means)[1:2], c("trait_1", "g"))
  expect_equal(r$means$estimate[1:3], predictmeans(lm(y1 ~ g + x, d), "g")$means$estimate)
  expect_error(predictmeans(lm(cbind(y1, y2) ~ g + offset(cbind(x, x)), d), "g"), "offset")
})

test_that("functions for one response stop and say so", {
  d <- mr_data()
  m <- lm(cbind(y1, y2) ~ g, d)
  for (f in list(varcomp, residplot, pm_check, R2_model, pm_equation)) expect_error(f(m), "several responses")
})

test_that("print, tables, glance and plots keep the responses apart", {
  skip_on_cran()
  d <- mr_data()
  m <- lm(cbind(y1, y2) ~ g + x, d)
  r <- predictmeans(m, "g", adj = "tukey")
  out <- capture.output(print(r))
  expect_true(any(grepl("^SED of y1: ", out)) && any(grepl("^LSD \\(5%, tukey\\) of y2: ", out)))
  g <- generics::glance(r)
  expect_true(all(is.na(g[c("sed.min", "sed.mean", "sed.max", "lsd.mean")])))
  txt <- paste(pm_publish(r)$notes$text, collapse = " ")
  expect_match(txt, "y1: SED 0")
  out <- capture.output(print(contrastmeans(m, "g", ctrmatrix = "pairwise", joint = TRUE)))
  expect_equal(sum(grepl("^Joint F test \\(y[12]\\): F\\(2, 26\\)", out)), 2)
  free <- function(p) p$facet$params$free
  expect_true(free(ggplot2::autoplot(r))$y)
  expect_true(free(ggplot2::autoplot(r, type = "ci"))$x)
  expect_true(free(ggplot2::autoplot(r, type = "pairs"))$x)
  expect_true(free(ggplot2::autoplot(covariatemeans(m, "g", "x")))$y)
  expect_false(free(ggplot2::autoplot(covariatemeans(m, "g", "x"), scales = "fixed"))$y)
  expect_true(free(ggplot2::autoplot(contrastmeans(m, "g", ctrmatrix = "pairwise")))$x)
  # letters stand as far above the bars in each panel, in the panel's own scale
  p <- ggplot2::autoplot(r, type = "bar", letters = TRUE)
  tx <- ggplot2::layer_data(p, 2)
  expect_equal(tx$y - r$means$estimate, 0.03 * rep(tapply(r$means$estimate, r$means$trait, max), each = 3),
               ignore_attr = TRUE)
})

test_that("emmeans gives the same means and pairs within a response", {
  skip_if_not_installed("emmeans")
  d <- mr_data()
  m <- lm(cbind(y1, y2) ~ g + b + x, d)
  em <- emmeans::emmeans(m, ~ g | rep.meas)
  r <- predictmeans(m, "g", adj = "none")
  s <- summary(em)
  expect_equal(r$means$estimate, s$emmean)
  expect_equal(r$means$std.error, s$SE)
  expect_equal(r$means$df, s$df)
  expect_equal(r$pairs$p.value, summary(emmeans::contrast(em, "pairwise", adjust = "none"))$p.value)
})

test_that("vglm Poisson and binomial fits of several responses equal glm() of each", {
  skip_if_not_installed("VGAM")
  d <- mr_data()
  vc <- VGAM::vglm.control(epsilon = 1e-12)
  v <- VGAM::vglm(cbind(n1, n2) ~ g + x, VGAM::poissonff, d, control = vc)
  r <- predictmeans(v, "g", adj = "holm")
  d$k1 <- d$n1 > 6
  d$k2 <- d$n2 > 8
  b <- VGAM::vglm(cbind(k1, k2) ~ x + b, VGAM::binomialff(multiple.responses = TRUE), d, control = vc)
  b <- predictmeans(b, "b")
  k <- c("estimate", "std.error", "response", "response.conf.low", "response.conf.high")
  for (y in 1:2) {
    one <- predictmeans(glm(reformulate(c("g", "x"), paste0("n", y)), poisson, d, epsilon = 1e-12), "g", adj = "holm")
    expect_equal(r$means[(y - 1) * 3 + 1:3, k], one$means[k], tolerance = 1e-6, ignore_attr = TRUE)
    expect_equal(r$pairs[(y - 1) * 3 + 1:3, c("p.adj", "ratio")], one$pairs[c("p.adj", "ratio")], tolerance = 1e-6,
                 ignore_attr = TRUE)
    one <- predictmeans(glm(reformulate(c("x", "b"), paste0("k", y)), binomial, d, epsilon = 1e-12), "b")$means
    expect_equal(b$means[(y - 1) * 2 + 1:2, k], one[k], tolerance = 1e-6, ignore_attr = TRUE)
  }
  expect_true(all(is.infinite(r$means$df)))
  # one g effect for both responses: the constraint matrices, against a glm() of the stacked data
  vp <- VGAM::vglm(cbind(n1, n2) ~ g, VGAM::poissonff(parallel = TRUE ~ g - 1), d, control = vc)
  st <- data.frame(y = c(d$n1, d$n2), trait = gl(2, 30, labels = c("n1", "n2")), g = rep(d$g, 2))
  one <- predictmeans(glm(y ~ trait + g, poisson, st, epsilon = 1e-12), "trait:g") |> suppressMessages()
  expect_equal(predictmeans(vp, "g")$means[k], one$means[k], tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("vglm fits of one response: the mean's linear predictor, as in other packages", {
  skip_on_cran()
  skip_if_not_installed("VGAM")
  d <- mr_data()
  set.seed(2)
  d2 <- rbind(d, d)
  d2$nb <- rnbinom(60, mu = 6 + as.integer(d2$g), size = 2)
  vc <- VGAM::vglm.control(epsilon = 1e-11, maxit = 100)
  r <- predictmeans(VGAM::vglm(nb ~ g, VGAM::negbinomial, d2, control = vc), "g")$means
  one <- predictmeans(MASS::glm.nb(nb ~ g, d2, control = glm.control(epsilon = 1e-12)), "g")$means
  expect_equal(names(r)[1], "g")
  expect_equal(r$response, one$response, tolerance = 1e-5)
  expect_equal(r$std.error, one$std.error, tolerance = 1e-3)     # (observed against expected information of size)
  if (requireNamespace("betareg", quietly = TRUE)) {
    d2$p <- plogis(rnorm(60, as.integer(d2$g) / 4))
    # (betaff has g in the precision too)
    r <- predictmeans(VGAM::vglm(p ~ g, VGAM::betaff, d2), "g")$means
    one <- predictmeans(betareg::betareg(p ~ g | g, d2), "g")$means
    k <- c("estimate", "std.error", "response", "response.std.error", "response.conf.low", "response.conf.high")
    expect_equal(r[k], one[k], tolerance = 1e-5)
  }
  # normal families: ML standard deviations, said so; lm() is exact
  u <- predictmeans(suppressWarnings(VGAM::vglm(y1 ~ g, VGAM::uninormal, d, control = vc)), "g")   # (half steps)
  ex <- predictmeans(lm(y1 ~ g, d), "g")$means
  expect_equal(u$means$std.error, ex$std.error * sqrt(27 / 30), tolerance = 1e-5)
  a <- advice(u)
  expect_match(a$text[a$id == "vglm_normal"], paste0(round(100 * (1 - qnorm(.975) * sqrt(.9) / qt(.975, 27))), "%"))
})

test_that("vglm fits without a linear predictor of the mean, and offsets, stop", {
  skip_if_not_installed("VGAM")
  d <- mr_data()
  d$z <- d$n1 * rep(0:1, 15)
  v <- VGAM::vglm(z ~ g, VGAM::zipoisson, d)
  expect_error(predictmeans(v, "g"), "the mean is not one of the linear predictors")
  v <- VGAM::vglm(n1 ~ g + offset(x), VGAM::poissonff, d)
  expect_error(predictmeans(v, "g"), "offset")
})

test_that("dwreml: responses stacked as 'trait' follow the same rule and give the results of lm(cbind())", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- mr_data()
  st <- data.frame(d[rep(1:30, each = 2), c("g", "b", "x")], trait = factor(rep(c("y1", "y2"), 30)),
                   plot = factor(rep(1:30, each = 2)), y = as.vector(rbind(d$y1, d$y2 / 50)))
  d$y2 <- d$y2 / 50
  m <- lm(cbind(y1, y2) ~ g + x, d)
  w <- dw_fit(y ~ trait + trait:g + trait:x, residual = ~ id(plot):us(trait), data = st)
  r <- predictmeans(m, "g", adj = "holm")
  s <- quiet(predictmeans(w, "g", adj = "holm"))
  expect_equal(s$settings[c("modelterm", "atvar", "response_factor", "responses")],
               r$settings[c("modelterm", "atvar", "response_factor", "responses")])
  expect_equal(s$means[cols], r$means[cols], tolerance = 1e-5)
  expect_equal(s$means$group, r$means$group)
  expect_equal(s$pairs[c(cols, "p.adj")], r$pairs[c(cols, "p.adj")], tolerance = 1e-5)
  k <- c("df1", "df2", "statistic", "p.value")
  expect_equal(quiet(pm_joint(w, "g"))[k], pm_joint(m, "g")[k], tolerance = 1e-4)
  C <- c(1, -1, 0)
  expect_equal(quiet(contrastmeans(w, "g", ctrmatrix = C))$contrasts[c("contrast", "estimate", "p.value")],
               contrastmeans(m, "g", ctrmatrix = C)$contrasts[c("contrast", "estimate", "p.value")], tolerance = 1e-5)
  expect_equal(quiet(pm_slopes(w, "x"))$slopes[cols], pm_slopes(m, "x")$slopes[cols], tolerance = 1e-5)
  expect_equal(quiet(covariatemeans(w, "g", "x", at = 0:1))$means[cols],
               covariatemeans(m, "g", "x", at = 0:1)$means[cols], tolerance = 1e-5)
  # between the responses: the same estimates and SEs, the advice; df from the REML information, near those of lm
  a <- predictmeans(m, "trait:g", adj = "none")
  b <- quiet(predictmeans(w, "trait:g", adj = "none"))
  expect_equal(b$pairs[c("estimate", "std.error")], a$pairs[c("estimate", "std.error")], tolerance = 1e-4)
  expect_equal(b$pairs$df, a$pairs$df, tolerance = 0.05)
  expect_true("across_responses" %in% advice(b)$id)
  a <- ggplot2::autoplot(s)
  expect_true(a$facet$params$free$y)
  expect_match(a$labels$title, "Means of y1, y2 for", fixed = TRUE)
})

test_that("plots of several responses: names, one LSD per panel, letters on ordinary bar charts", {
  skip_on_cran()
  d <- mr_data()
  p <- predictmeans(lm(cbind(y1, y2) ~ g, d), "g", adj = "tukey")
  a <- ggplot2::autoplot(p)
  expect_match(a$labels$title, "Means of y1, y2 for 'trait:g'", fixed = TRUE)
  expect_false(grepl("range from", a$labels$caption))                # (equal within each response)
  # one panel: the letters stand above the bars (a panel without a name)
  one <- ggplot2::autoplot(predictmeans(lm(y1 ~ g, d), "g", adj = "tukey"), type = "bar", letters = TRUE)
  l <- Filter(function(l) inherits(l$geom, "GeomText"), one$layers)[[1]]$data
  expect_true(all(l$.ly > l$y))
})

test_that("strata with several responses stop; the observations and the band of a difference go by response", {
  skip_on_cran()
  d <- mr_data()
  expect_error(predictmeans(aov(cbind(y1, y2) ~ g + Error(b), d), "g"), "several responses, cbind\\(\\)")
  m <- lm(cbind(y1, y2) ~ g * x, d)
  p <- ggplot2::autoplot(predictmeans(m, "g", adj = "none"), data = d)
  expect_equal(max(vapply(p$layers, function(l) NROW(l$data), 0L)), 60L)          # (30 rows, two responses)
  r <- covariatemeans(m, "g", "x", contr = c("y2:a", "y2:b"), plot = FALSE)
  one <- covariatemeans(lm(y2 ~ g * x, d), "g", "x", contr = c("a", "b"), plot = FALSE)
  cr <- tidy(r)
  co <- tidy(one)
  v <- intersect(c("x", cols), names(co))
  expect_gt(length(v), 4)
  expect_equal(as.data.frame(cr)[v], as.data.frame(co)[v], ignore_attr = TRUE)
})

test_that("vglm fits of binomial counts, cbind(successes, failures), equal glm()", {
  skip_on_cran()
  skip_if_not_installed("VGAM")
  d <- data.frame(g = gl(3, 4), s = c(3, 5, 4, 6, 8, 9, 7, 8, 2, 1, 3, 2))
  d$f <- 10 - d$s
  a <- predictmeans(VGAM::vglm(cbind(s, f) ~ g, VGAM::binomialff, d), "g", adj = "none")
  b <- predictmeans(glm(cbind(s, f) ~ g, binomial, d), "g", adj = "none")
  v <- c("g", cols, "response", "response.conf.low", "response.conf.high")
  expect_equal(a$means[v], b$means[v], ignore_attr = TRUE, tolerance = 1e-6)
  expect_equal(a$pairs$p.value, b$pairs$p.value, tolerance = 1e-6)
})
