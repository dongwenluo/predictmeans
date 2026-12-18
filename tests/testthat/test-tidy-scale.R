# tidy(scale = "response"): the back-transformed block in the standard columns; joint tests name the
# F statistic 'statistic' ($F.ratio still reads it).

ts_data <- function() {
  d <- data.frame(A = gl(4, 10, labels = c("a1", "a2", "a3", "a4")), B = gl(2, 5, 40))
  set.seed(3)
  d$y <- rpois(40, c(3, 5, 8, 4)[d$A])
  d$s <- rbinom(40, 10, c(.2, .4, .5, .3)[d$A])
  d
}

test_that("tidy(scale = 'response') of predictmeans: means and ratios in the standard columns", {
  skip_if_not_installed("emmeans")
  d <- ts_data()
  g <- glm(y ~ A + B, family = poisson, data = d)
  pm <- predictmeans(g, "A", adj = "tukey")
  m <- tidy.predictmeans(pm, scale = "response")
  expect_identical(tidy.predictmeans(pm), pm$means)                 # the default: as stored
  expect_equal(m$estimate, pm$means$response)
  expect_equal(m$std.error, pm$means$response.std.error)
  expect_equal(m$conf.low, pm$means$response.conf.low)
  expect_equal(unique(m$scale), "response")
  expect_false(any(grepl("^response|^comparison", names(m))))
  expect_identical(names(m)[1], "A")
  e <- summary(emmeans::emmeans(g, ~A), type = "response")           # outside reference
  expect_equal(m$estimate, e$rate[match(m$A, e$A)], tolerance = 1e-10)
  expect_equal(m$std.error, e$SE[match(m$A, e$A)], tolerance = 1e-10)
  p <- tidy.predictmeans(pm, "pairs", scale = "response")
  expect_equal(p$estimate, pm$pairs$ratio)
  expect_equal(p$std.error, pm$pairs$ratio.std.error)
  expect_equal(p$adj.conf.high, pm$pairs$ratio.adj.conf.high)
  expect_equal(p$p.adj, pm$pairs$p.adj)                               # tests are the same on both scales
  expect_equal(unique(p$scale), "ratio")
  expect_false(any(c("lsd", "ratio", "ratio.std.error") %in% names(p)))
  # rows of both scales bind
  expect_equal(nrow(rbind(transform(pm$pairs[names(p)[names(p) != "scale"]], scale = "log ratio"), p)),
               2*nrow(p))
})

test_that("tidy(scale = 'response') stops on a table with one scale; joint tests come back as they are", {
  d <- ts_data()
  pm <- predictmeans(lm(y ~ A + B, data = d), "A")
  expect_error(tidy.predictmeans(pm, scale = "response"), "one scale")
  g <- glm(cbind(s, 10 - s) ~ A + B, family = binomial, data = d)
  cm <- contrastmeans(g, "A", ctrmatrix = rbind(c(1, -1, 0, 0), c(1, 0, -1, 0)), joint = TRUE)
  ct <- tidy.contrastmeans(cm, scale = "response")
  expect_equal(ct$estimate, cm$contrasts$odds.ratio)
  expect_equal(unique(ct$scale), "odds ratio")
  expect_identical(tidy.contrastmeans(cm, "joint", scale = "response"), cm$joint)
})

test_that("pm_slopes: tidy() checks the scale the slopes were made on", {
  skip_on_cran()
  d <- ts_data()
  d$x <- rep(seq(0, 1, length.out = 10), 4)
  g <- glm(y ~ A*x, family = poisson, data = d)
  s <- pm_slopes(g, "x", "A")
  expect_identical(tidy.pm_slopes(s, scale = "model"), s$slopes)
  expect_error(tidy.pm_slopes(s, scale = "response"), "pm_slopes\\(\\.\\.\\., scale = \"response\"\\)")
  sr <- pm_slopes(g, "x", "A", scale = "response")
  expect_identical(tidy.pm_slopes(sr, scale = "response"), sr$slopes)
  expect_identical(tidy.pm_slopes(sr), sr$slopes)                     # no 'scale' given: the table as made
})

test_that("a response-scale difference keeps the model-scale p but not its statistic; pd stays after estimate", {
  skip_on_cran()
  d <- ts_data()
  d$x <- rep(seq(0, 1, length.out = 10), 4)
  g <- glm(y ~ A*x, family = poisson, data = d)
  cv <- covariatemeans(g, "A", covariate = "x", contr = c("a2", "a1"), contr_scale = "response")
  tp <- tidy(cv, "pairs", scale = "response")
  expect_false("statistic" %in% names(tp))
  expect_equal(tp$p.value, cv$pairs$p.value)
  expect_equal(tp$estimate, cv$pairs$response)
  # an unknown statistic of the table (here a made-up 'pd') keeps its place after estimate
  tab <- transform(cv$pairs, pd = 0.9)
  out <- predictmeans:::pm_tidy_scale(tab)
  expect_identical(match("pd", names(out)) > match("estimate", names(out)), TRUE)
})

test_that("the ratio block chosen has the table's simultaneous limits", {
  tab <- data.frame(contrast = "b - a", estimate = 0.2, conf.low = 0.1, conf.high = 0.3, adj.conf.low = 0.05,
                    adj.conf.high = 0.35, hazard.ratio = 0.8, hazard.ratio.conf.low = 0.7, hazard.ratio.conf.high = 0.9,
                    time.ratio = 1.22, time.ratio.conf.low = 1.1, time.ratio.conf.high = 1.35,
                    time.ratio.adj.conf.low = 1.05, time.ratio.adj.conf.high = 1.42)
  expect_identical(predictmeans:::pm_ratio_col(tab), "time.ratio")
  expect_identical(predictmeans:::pm_ratio_col(tab[setdiff(names(tab), c("adj.conf.low", "adj.conf.high"))]), "hazard.ratio")
  expect_equal(predictmeans:::pm_tidy_scale(tab)$adj.conf.high, 1.42)
})

test_that("joint F tests: the F statistic is 'statistic'; $F.ratio and [['F.ratio']] still read it", {
  d <- ts_data()
  fl <- lm(y ~ A + B, data = d)
  j <- pm_joint(fl, "A")
  expect_true("statistic" %in% names(j))
  expect_false("F.ratio" %in% names(j))
  expect_identical(j$F.ratio, j$statistic)
  expect_identical(j[["F.ratio"]], j$statistic)
  expect_equal(j$statistic, anova(lm(y ~ B + A, data = d))["A", "F value"], tolerance = 1e-10)
  cm <- contrastmeans(fl, "A", ctrmatrix = rbind(c(1, -1, 0, 0), c(1, 0, -1, 0)), joint = TRUE)
  expect_true("statistic" %in% names(cm$joint))
  expect_output(print(cm), "Joint F test: F\\(2, ")
})
