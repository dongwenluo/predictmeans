## The same-model test: one model written in two ways, every main function (helper-same-model.R)

test_that("trials, binary responses, offsets and weights written in another way: the same answers (1)", {
  skip_on_cran()
  pm_same_expect(pm_same_names(1, 3), pm_same_run)
})
