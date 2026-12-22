## Survey fits: weights = "proportional", "outer", "cells" count the survey weights (population shares),
## not rows (dev/review-competitive-2026-12-22.md, A0). References: survey's own domain means (svyby) and
## the cell means averaged by hand with the population shares; emmeans gives the same (dev/check-gee-survey.R).
test_that("svyglm means count the survey weights", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data(api, package = "survey", envir = environment())
  ds <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc)
  s <- survey::svyglm(api00 ~ stype + sch.wide, design = ds)
  cells <- suppressWarnings(predictmeans(s, "stype:sch.wide"))$means
  share <- prop.table(tapply(apistrat$pw, apistrat$stype, sum))
  hand <- sapply(c("No", "Yes"), function(l) {
    m <- cells[cells$sch.wide == l, ]
    sum(m$estimate * share[as.character(m$stype)])
  })
  pp <- suppressWarnings(predictmeans(s, "sch.wide", weights = "proportional"))
  expect_equal(pp$means$estimate, unname(hand), tolerance = 1e-10)
  expect_equal(pp$settings$weights_by, "survey weights")
  expect_equal(pp$means$estimate, c(600.743100666, 675.076587364), tolerance = 1e-8)   # emmeans 2.0.4
  # "cells": each mean weights its own cells by their survey weights = the design-based domain means
  pc <- suppressWarnings(predictmeans(s, "sch.wide", weights = "cells"))
  dom <- survey::svyby(~api00, ~sch.wide, ds, survey::svymean)
  expect_equal(pc$means$estimate, unname(coef(dom)), tolerance = 1e-10)
  # precision weights of lm stay rows
  fw <- lm(api00 ~ stype + sch.wide, data = apistrat, weights = pw)
  expect_equal(suppressWarnings(predictmeans(fw, "sch.wide", weights = "proportional"))$settings$weights_by, "rows")
})
