## GEE and survey fits (E1, dev/review-competitive-2026-12-22.md): geeglm and svyglm take the glm route (their vcov()
## is the sandwich and the design-based covariance), gee its robust.variance with z tests; references: emmeans.
gs_cmp <- function(pm, em, term, df = TRUE) {
  em <- as.data.frame(em)
  expect_equal(pm$means$estimate, em$emmean, tolerance = 1e-8)
  expect_equal(pm$means$std.error, em$SE, tolerance = 1e-8)
  if (df) expect_equal(pm$means$df, em$df)
}

test_that("geeglm: the sandwich covariance and emmeans' numbers (gaussian: residual df; binomial: z)", {
  skip_on_cran()
  skip_if_not_installed("geepack")
  skip_if_not_installed("emmeans")
  data(dietox, package = "geepack")
  dietox$Cu <- factor(dietox$Cu)
  g <- geepack::geeglm(Weight ~ Time + Cu, id = Pig, data = dietox, corstr = "exchangeable")
  pm <- suppressWarnings(predictmeans(g, "Cu"))
  gs_cmp(pm, summary(emmeans::emmeans(g, "Cu")), "Cu")
  expect_equal(unique(pm$means$df), 857)
  # the robust (sandwich) SE, not the model-based one
  K <- Kmatrix(g, "Cu")$K
  expect_equal(pm$means$std.error, unname(sqrt(rowSums((K %*% vcov(g)) * K))), tolerance = 1e-10)
  data(ohio, package = "geepack")
  ohio$smoke <- factor(ohio$smoke)
  gb <- geepack::geeglm(resp ~ age + smoke, id = id, data = ohio, family = binomial, corstr = "exchangeable")
  pb <- suppressWarnings(predictmeans(gb, "smoke"))
  gs_cmp(pb, summary(emmeans::emmeans(gb, "smoke")), "smoke", df = FALSE)
  expect_true(all(is.infinite(pb$means$df)))
})

test_that("gee: robust.variance and z tests, as emmeans", {
  skip_on_cran()
  skip_if_not_installed("gee")
  skip_if_not_installed("geepack")
  skip_if_not_installed("emmeans")
  data(dietox, package = "geepack")
  dietox$Cu <- factor(dietox$Cu)
  utils::capture.output(g <- suppressMessages(gee::gee(Weight ~ Time + Cu, id = Pig, data = dietox,
                                                        corstr = "exchangeable", silent = TRUE)))
  pm <- predictmeans(g, "Cu")
  gs_cmp(pm, summary(emmeans::emmeans(g, "Cu")), "Cu")
  expect_equal(pm$settings$df_method, "asymptotic (z)")
  cm <- contrastmeans(g, "Cu", ctrmatrix = rbind("Cu175 - Cu000" = c(-1, 0, 1)))$contrasts
  ec <- as.data.frame(emmeans::contrast(emmeans::emmeans(g, "Cu"), list("Cu175 - Cu000" = c(-1, 0, 1))))
  expect_equal(cm$estimate, ec$estimate, tolerance = 1e-8)
  expect_equal(cm$std.error, ec$SE, tolerance = 1e-8)
  expect_equal(cm$p.value, ec$p.value, tolerance = 1e-8)
  data(ohio, package = "geepack")
  ohio$smoke <- factor(ohio$smoke)
  utils::capture.output(gb <- suppressMessages(gee::gee(resp ~ age + smoke, id = id, data = ohio, family = binomial,
                                                         corstr = "exchangeable", silent = TRUE)))
  pb <- predictmeans(gb, "smoke")
  gs_cmp(pb, summary(emmeans::emmeans(gb, "smoke")), "smoke")
  eb <- as.data.frame(summary(emmeans::emmeans(gb, "smoke", type = "response")))
  expect_equal(pb$means$response, eb$prob, tolerance = 1e-8)
})

test_that("svyglm: the design-based covariance and residual df, as emmeans", {
  skip_on_cran()
  skip_if_not_installed("survey")
  skip_if_not_installed("emmeans")
  data(api, package = "survey")
  ds <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc)
  s <- survey::svyglm(api00 ~ stype + enroll, design = ds)
  ps <- suppressWarnings(predictmeans(s, "stype"))
  gs_cmp(ps, summary(emmeans::emmeans(s, "stype")), "stype")
  expect_equal(unique(ps$means$df), 194)
})

test_that("GEE with fewer than 40 clusters: advice gee_few_clusters", {
  skip_on_cran()
  skip_if_not_installed("geepack")
  data(ohio, package = "geepack")
  ids <- c(unique(ohio$id[ohio$smoke == 0])[1:10], unique(ohio$id[ohio$smoke == 1])[1:10])
  s <- ohio[ohio$id %in% ids, ]
  s$smoke <- factor(s$smoke)
  g <- geepack::geeglm(resp ~ age + smoke, id = id, data = s, family = binomial, corstr = "exchangeable")
  a <- advice(predictmeans(g, "smoke"))
  expect_true("gee_few_clusters" %in% a$id)
  expect_match(a$text[a$id == "gee_few_clusters"], "20 clusters")
  data(dietox, package = "geepack")
  dietox$Cu <- factor(dietox$Cu)
  g2 <- geepack::geeglm(Weight ~ Time + Cu, id = Pig, data = dietox, corstr = "exchangeable")
  expect_false("gee_few_clusters" %in% advice(suppressWarnings(predictmeans(g2, "Cu")))$id)
})

test_that("svyglm: the design df without a summary.lm() warning, for every weighting and a quasibinomial fit", {
  skip_on_cran()
  skip_if_not_installed("survey")
  suppressPackageStartupMessages(library(survey))
  data(api, package = "survey")
  ds <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc)
  fit <- survey::svyglm(api00 ~ stype + sch.wide, design = ds)
  for (w in c("equal", "proportional", "cells", "rows")) {
    expect_no_warning(p <- predictmeans(fit, "sch.wide", weights = w))
    expect_equal(unique(p$means$df), fit$df.residual)
  }
  ap <- apistrat
  ap$hi <- as.numeric(ap$api00 > 650)
  ds2 <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = ap, fpc = ~fpc)
  f2 <- survey::svyglm(hi ~ stype + sch.wide, design = ds2, family = quasibinomial)
  expect_no_warning(predictmeans(f2, "sch.wide", average = "response"))
})

test_that("svyglm with more coefficients than design df stops (no silent z tests)", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data(api, package = "survey")
  d <- apiclus1
  d$cn <- factor(d$cname)
  dc <- survey::svydesign(id = ~dnum, weights = ~pw, data = d, fpc = ~fpc)
  f <- survey::svyglm(api00 ~ stype + cn + ell + meals + mobility + emer, design = dc)
  expect_error(predictmeans(f, "stype"), "14 df .* 17 coefficients")
})

test_that("weights = 'rows' of svyglm fits: the predictive margins of survey::svypredmeans() (Korn-Graubard)", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data(api, package = "survey")
  apistrat$hi <- as.numeric(apistrat$api00 > 700)
  apiclus1$hi <- as.numeric(apiclus1$api00 > 700)
  for (des in c("strat", "clus")) for (fam in c("gaussian", "logit")) {
    ds <- if (des == "strat") survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc) else
      survey::svydesign(id = ~dnum, weights = ~pw, data = apiclus1, fpc = ~fpc)
    fm <- if (fam == "gaussian") gaussian() else quasibinomial()
    yv <- if (fam == "gaussian") "api00" else "hi"
    # (svypredmeans() re-evaluates the call: formula and family written into it)
    f0 <- eval(bquote(survey::svyglm(.(reformulate(c("ell", "meals"), yv)), design = ds, family = .(fm))))
    f <- eval(bquote(survey::svyglm(.(reformulate(c("awards", "ell", "meals"), yv)), design = ds, family = .(fm))))
    ref <- survey::svypredmeans(f0, ~awards)
    m <- suppressMessages(predictmeans(f, "awards", weights = "rows",
                                       average = if (fam == "logit") "response" else "link"))$means
    est <- if (fam == "logit") m$response else m$estimate
    expect_equal(est, unname(coef(ref)[as.character(m$awards)]), tolerance = 1e-10)
  }
})
