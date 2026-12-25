## The same model written in another way (character variables, the interaction before its main effects) gives the same
## results, with an empty cell (helper-messy.R).

test_that("every class and function: B:A + x + B + A with character variables is A * B + x", {
  skip_on_cran()
  bad <- unlist(lapply(setdiff(pm_messy_installed(), c(pm_coding_no_class, pm_no_text_class)), pm_form_run))
  expect_identical(as.character(bad), character(0))
})

test_that("Cox models with strata() or frailty(): poly(), offsets, interactions in any order; predict()'s values", {
  skip_on_cran()
  skip_if_not_installed("survival")
  set.seed(1)
  d <- expand.grid(A = factor(paste0("a", 1:3)), B = factor(paste0("b", 1:2)), r = 1:12)
  d$g <- factor(d$r)
  d$s <- factor(d$r %% 2)
  d$x <- rnorm(72)
  d$z <- rnorm(72, 5, 3)
  d$o <- runif(72)
  d$time <- rexp(72, exp(d$x/2))
  d$status <- rbinom(72, 1, 0.8)
  # until 2026-12-24 these stopped ("object 's' not found", "factor B has new level a1", ...): drop.terms() mixes the
  # saved bases up when the formula names the variables in another order
  rhs <- c("strata(s) + A + poly(x, 2) + z + x:z", "A + x:z + z + poly(x, 2) + strata(s)",
           "x:z + strata(s) + z + x + A", "A*x + z + offset(o) + strata(s)", "z + x:A + offset(o) + x + A + strata(s)")
  nd <- data.frame(A = levels(d$A), x = 1, z = 2, o = 0, s = "0")
  for (r in rhs) {
    m <- quiet(eval(bquote(survival::coxph(.(as.formula(paste("survival::Surv(time, status) ~", r))), d))))
    est <- quiet(predictmeans(m, "A", covariate = list(x = 1, z = 2)))$means$estimate
    ref <- predict(m, nd, type = "lp", reference = "strata")
    expect_equal(est - est[1], unname(ref - ref[1]), tolerance = 1e-6, info = r)
  }
  mean_of <- function(f) quiet(predictmeans(quiet(survival::coxph(f, d)), "A"))$means[c("estimate", "std.error")]
  expect_equal(mean_of(survival::Surv(time, status) ~ B:A + x + B + A + frailty(g)),
               mean_of(survival::Surv(time, status) ~ A*B + x + frailty(g)), tolerance = 1e-5)
})
