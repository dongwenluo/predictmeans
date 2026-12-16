## pm_equation() (R/equation.R, R/equation-views.R; design dev/review-equations.md, part C)

eq_latex <- function(eq) format(eq, "latex")
oats_eq <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  d$Block <- factor(d$Block, ordered = FALSE)
  d
}

test_that("effects notation: one symbol per term, an index per factor, errors and contrasts", {
  d <- oats_eq()
  e <- pm_equation(lm(yield ~ nitro * Variety + Block, data = d))
  tx <- eq_latex(e)
  expect_identical(tx[2:4], c("\\text{yield}_{ijk} &= \\mu + \\alpha_{i} + \\gamma_{j} + \\tau_{k} \\\\",
                              "&\\quad + (\\alpha\\gamma)_{ij} + \\epsilon_{ijk} \\\\",
                              "\\epsilon_{ijk} &\\sim \\mathrm{N}(0, \\sigma^{2})"))
  expect_match(tx, "\\$k\\$ = 1, ..., 6: the levels of Block", all = FALSE)
  expect_match(e$notes, "contr.treatment \\(the first level's effects are 0\\)", all = FALSE)
  # own symbols; reserved ones refused
  expect_match(eq_latex(pm_equation(lm(yield ~ nitro, data = d), symbols = c(nitro = "N")))[2], "N_\\{i\\}")
  expect_error(pm_equation(lm(yield ~ nitro, data = d), symbols = c(nitro = "beta")), "reserved")
  expect_error(pm_equation(lm(yield ~ nitro, data = d), symbols = c(Block = "b")), "named by factors")
})

test_that("effects notation: covariates, slopes by level, nesting, replicates, weights", {
  set.seed(1)
  d <- data.frame(x = rep(1:10, 3), f = factor(rep(c("a", "b", "c"), each = 10)))
  d$y <- 1 + d$x * as.numeric(d$f) + rnorm(30)
  e <- eq_latex(pm_equation(lm(y ~ f * x, d)))
  expect_identical(e[2], "y_{ij} &= \\mu + \\alpha_{i} + \\beta\\,x_{ij} + (\\alpha\\beta)_{i}\\,x_{ij} \\\\")
  expect_match(e, "\\$j\\$: the replicates of each level", all = FALSE)
  expect_match(eq_latex(pm_equation(lm(y ~ x, d)))[2], "^y_\\{i\\} &= \\\\mu \\+ \\\\beta\\\\,x_\\{i\\}")
  g <- data.frame(G = factor(rep(1:3, each = 8)), T = factor(rep(1:8, 3)), y = rnorm(24))
  n <- pm_equation(lm(y ~ G / T, g))
  expect_match(eq_latex(n)[2], "\\\\gamma_\\{j\\(i\\)\\}")
  expect_match(format(n), "the effect of T within G", all = FALSE)
  w <- eq_latex(pm_equation(lm(y ~ G, g, weights = rep(1:2, 12))))
  expect_match(w, "\\\\sigma\\^\\{2\\}\\\\,\\\\text\\{/\\}", all = FALSE)
})

test_that("generalised linear models: link of the mean and the distribution of the response", {
  p <- eq_latex(pm_equation(glm(count ~ spray, family = poisson, data = InsectSprays)))
  expect_identical(p[2:3], c("\\log(\\lambda_{ij}) &= \\mu + \\alpha_{i} \\\\",
                             "\\text{count}_{ij} &\\sim \\mathrm{Poisson}(\\lambda_{ij})"))
  b <- eq_latex(pm_equation(glm(cbind(ncases, ncontrols) ~ agegp, data = esoph, family = binomial)))
  expect_match(b[3], "Binomial\\}\\(\\\\text\\{ncases\\}_\\{ij\\}\\\\,\\\\text\\{\\+\\}")
  expect_match(b[2], "^\\\\operatorname\\{logit\\}\\(\\\\pi_\\{ij\\}\\)")
  q <- pm_equation(glm(count ~ spray, family = quasipoisson, data = InsectSprays), type = "fitted")
  expect_match(format(q), "^.*= ", all = FALSE)
  expect_identical(q$lines[[2]]$rhs[[1]]$nodes[[1]]$v, summary(glm(count ~ spray, family = quasipoisson,
                                                                       data = InsectSprays))$dispersion)
})

test_that("fitted equations equal predict() on the link scale (evaluated from their nodes)", {
  d <- oats_eq()
  set.seed(2)
  d$x <- runif(72)
  d$hours <- runif(72, 1, 3)
  d$count <- rpois(72, d$hours * 3)
  fits <- list(lm(yield ~ nitro * Variety + Block, data = d),
               lm(log(yield) ~ nitro + x + I(x^2), data = d),
               lm(yield ~ Variety * x, data = d),
               lm(yield ~ 0 + Variety + x, data = d),
               lm(yield ~ nitro, data = d, contrasts = list(nitro = "contr.sum")),
               glm(count ~ Variety + offset(log(hours)), family = poisson, data = d),
               glm(count ~ Variety, offset = log(hours), family = poisson, data = d),
               glm(cbind(ncases, ncontrols) ~ agegp + alcgp, data = esoph, family = binomial))
  for (m in fits) {
    e <- pm_equation(m, type = "fitted")
    expect_equal(unname(pm_eq_eval(e)), unname(stats::predict(m, type = if (inherits(m, "glm")) "link" else
      "response")), tolerance = 1e-10)
  }
  # contr.sum columns are named, with a note; indicators otherwise
  s <- pm_equation(fits[[5]], type = "fitted")
  expect_match(s$notes, "Columns named for nitro", all = FALSE)
  expect_match(eq_latex(pm_equation(fits[[1]], type = "fitted"))[2], "\\[\\\\text\\{nitro\\} = \\\\text\\{0.2\\}\\]")
})

test_that("regression notation and fitted equations: coefficients, aliasing, digits", {
  d <- oats_eq()
  r <- pm_equation(lm(yield ~ nitro, data = d), notation = "regression")
  expect_match(eq_latex(r)[2], "^\\\\text\\{yield\\}_\\{i\\} &= \\\\beta_\\{0\\} \\+ \\\\beta_\\{1\\}")
  d$v2 <- d$x2 <- as.numeric(d$nitro)
  a <- pm_equation(lm(yield ~ x2 + v2, data = d), type = "fitted")
  expect_match(a$notes, "Aliased coefficients \\(NA in the fit\\) left out: v2", all = FALSE)
  f <- pm_equation(lm(yield ~ nitro, data = d), type = "fitted", digits = 3)
  expect_match(eq_latex(f)[2], "= 79.4 ")
  expect_match(f$notes, "3 significant digits", all = FALSE)
  expect_match(format(pm_equation(lm(yield ~ nitro, data = d), type = "fitted"), "markdown")[1], "^\\$\\$$")
  expect_error(pm_equation(lm(cbind(yield, yield) ~ nitro, data = d)), "one response")
  expect_error(pm_equation(nlme::gls(yield ~ nitro, data = d)), "class 'gls'")
  expect_error(pm_equation(lm(yield ~ nitro, data = d), digits = 0), "significant digits")
})
