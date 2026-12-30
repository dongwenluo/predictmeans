## The same-model test: units and origin, every class (helper-same-model.R)

test_that("a covariate as raw years: the same tests from every function, or a word", {
  skip_on_cran()
  pm_same_expect(pm_unit_classes("origin"), function(cl) pm_unit_run(cl, "origin"))
})
