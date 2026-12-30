## The same-model test: units and origin, every class (helper-same-model.R)

test_that("a covariate in other units: the same tests from every function, or a word", {
  skip_on_cran()
  pm_same_expect(pm_unit_classes("x"), function(cl) pm_unit_run(cl, "x"))
})
