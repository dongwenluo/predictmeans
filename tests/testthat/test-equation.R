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
  # (each row as full as it can be: here one row)
  expect_identical(tx[2:3], c(paste("\\text{yield}_{ijk} &= \\mu + \\alpha_{i} + \\gamma_{j} + \\tau_{k} +",
                                    "(\\alpha\\gamma)_{ij} + \\epsilon_{ijk} \\\\"),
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
  expect_identical(e[2], "y_{ij} &= \\mu + \\alpha_{i} + \\beta\\,x_{ij} + (\\alpha\\beta)_{i}\\,x_{ij} + \\epsilon_{ij} \\\\")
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
  expect_match(b[3], "Binomial\\}\\(\\\\text\\{ncases\\}_\\{ij\\} \\+ \\\\text\\{ncontrols\\}_\\{ij\\}")
  expect_match(b[2], "^\\\\operatorname\\{logit\\}\\(\\\\pi_\\{ij\\}\\)", all = FALSE)
  # pi says which outcome it is the probability of
  expect_match(format(pm_equation(glm(cbind(ncases, ncontrols) ~ agegp, data = esoph, family = binomial))),
               "the probability of a success (counted in ncases)", fixed = TRUE, all = FALSE)
  dm <- data.frame(x = 1:8, y = factor(c("no", "yes", "no", "yes", "yes", "no", "yes", "yes")))
  expect_match(format(pm_equation(glm(y ~ x, binomial, dm))), "the probability that y = yes.", fixed = TRUE,
               all = FALSE)
  dm$b <- as.integer(dm$y == "yes")
  expect_match(format(pm_equation(glm(b ~ x, binomial, dm))), "the probability that b = 1.", fixed = TRUE,
               all = FALSE)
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
  expect_error(pm_equation(lm(cbind(yield, yield) ~ nitro, data = d)), "several responses")
  expect_error(pm_equation(MASS::rlm(yield ~ nitro, data = d)), "class 'rlm'")
  expect_equal(format(pm_equation(mgcv::gam(yield ~ nitro, data = d), type = "fitted"))[1],
               format(pm_equation(lm(yield ~ nitro, data = d), type = "fitted"))[1])
  expect_error(pm_equation(lm(yield ~ nitro, data = d), digits = 0), "significant digits")
})

test_that("mixed models: random terms in the equation, their distributions, the fixed part = predict(re.form = NA)", {
  skip_on_cran()
  d <- oats_eq()
  l <- lme4::lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = d)
  e <- eq_latex(pm_equation(l))
  expect_match(e, "u_\\{k\\} \\+ v_\\{jk\\} \\+ \\\\epsilon_\\{ijk\\}", all = FALSE)
  expect_true("u_{k} &\\sim \\mathrm{N}(0, \\sigma_{\\text{Block}}^{2}) \\\\" %in% e)
  f <- pm_equation(l, type = "fitted")
  expect_equal(unname(pm_eq_eval(f)), unname(stats::predict(l, re.form = NA)), tolerance = 1e-10)
  vc <- as.data.frame(lme4::VarCorr(l))
  v <- vapply(f$lines[2:4], function(z) z$rhs[[1]]$nodes[[1]]$v, 1)
  expect_equal(unname(v), c(vc$vcov[vc$grp == "Block"], vc$vcov[vc$grp == "Variety:Block"], stats::sigma(l)^2),
               tolerance = 1e-10)
  expect_match(f$notes, "typical unit \\(random effects 0\\)\\.$", all = FALSE)
  s <- lme4::lmer(Reaction ~ Days + (Days | Subject), lme4::sleepstudy)
  es <- pm_equation(s)
  expect_match(eq_latex(es), "^\\(u_\\{0i\\}, u_\\{1i\\}\\)\\^\\{\\\\top\\} &\\\\sim .*\\\\Sigma_\\{\\\\text\\{Subject\\}\\}", all = FALSE)
  fs <- pm_equation(s, type = "fitted")
  rho <- fs$lines[[4]]$rhs[[1]]$nodes[[1]]$v
  expect_equal(rho, attr(lme4::VarCorr(s)$Subject, "correlation")[1, 2], tolerance = 1e-10)
  r <- eq_latex(pm_equation(s, notation = "regression"))
  expect_match(r[2], "u_\\{0j\\[i\\]\\}")                                 # (the group of observation i)
  ind <- eq_latex(pm_equation(lme4::lmer(Reaction ~ Days + (Days || Subject), lme4::sleepstudy)))
  expect_match(ind, "u_\\{1i\\} &\\\\sim \\\\mathrm\\{N\\}\\(0, \\\\sigma_\\{\\\\text\\{Subject: Days\\}\\}", all = FALSE)
  g <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial, data = lme4::cbpp)
  eg <- pm_equation(g)
  expect_match(eq_latex(eg), "Binomial\\}\\(\\\\text\\{size\\}_\\{ij\\}, \\\\pi_\\{ij\\}\\)", all = FALSE)
  expect_match(format(eg), "Given the random effects", all = FALSE)
  fg <- pm_equation(g, type = "fitted")
  expect_equal(unname(pm_eq_eval(fg)), unname(stats::predict(g, re.form = NA)), tolerance = 1e-10)
  expect_match(fg$notes, "not the population average", all = FALSE)
  d$f2 <- factor(rep(c("a", "b"), 36))
  expect_error(suppressMessages(pm_equation(lme4::lmer(yield ~ nitro + (f2 | Block), data = d))),
               "random slopes of covariates")
})

test_that("lme and gls: random terms, variance functions and correlations from the fit", {
  skip_on_cran()
  d <- oats_eq()
  m <- nlme::lme(yield ~ nitro * Variety, random = ~ 1 | Block / Variety, data = d)
  e <- pm_equation(m)
  expect_match(eq_latex(e), "u_\\{k\\} \\+ v_\\{jk\\}", all = FALSE)
  expect_match(e$notes, "nitro, Variety: contr.treatment", all = FALSE)  # (lme keeps contrast matrices)
  f <- pm_equation(m, type = "fitted")
  expect_equal(unname(pm_eq_eval(f)), as.numeric(stats::predict(m, level = 0)), tolerance = 1e-10)
  v <- vapply(f$lines[2:4], function(z) z$rhs[[1]]$nodes[[1]]$v, 1)
  vc <- as.numeric(nlme::VarCorr(m)[c(2, 4, 5), "Variance"])
  expect_equal(unname(v), vc, tolerance = 1e-6)
  sl <- lme4::sleepstudy
  g <- nlme::gls(Reaction ~ Days, sl, correlation = nlme::corAR1(form = ~ Days | Subject),
                 weights = nlme::varIdent(form = ~ 1 | I(Days > 4)))
  eg <- eq_latex(pm_equation(g))
  expect_match(eg[3], "\\\\sigma\\^\\{2\\}\\\\,\\\\delta_\\{s\\}\\^\\{2\\}")
  expect_match(eg, "AR\\(1\\): \\$\\\\rho\\^\\{\\|t - s\\|\\}\\$", all = FALSE)
  fg <- pm_equation(g, type = "fitted")
  expect_equal(unname(pm_eq_eval(fg)), as.numeric(stats::fitted(g)), tolerance = 1e-10)
  vals <- vapply(fg$lines[-1], function(z) z$rhs[[1]]$nodes[[1]]$v, 1)
  expect_equal(unname(vals), unname(c(g$sigma, coef(g$modelStruct$varStruct, unconstrained = FALSE),
                                      coef(g$modelStruct$corStruct, unconstrained = FALSE))), tolerance = 1e-10)
  p <- eq_latex(pm_equation(nlme::gls(Reaction ~ Days, sl, weights = nlme::varPower(form = ~ Days + 1))))
  expect_match(p[3], "\\|\\\\text\\{Days\\}_\\{i\\} \\+ 1\\|\\^\\{2\\\\,\\\\delta\\}")
  expect_error(pm_equation(nlme::gls(Reaction ~ Days, sl, correlation = nlme::corARMA(form = ~ 1 | Subject, p = 2))),
               "corARMA")
})

test_that("aov with Error(): the strata as random terms; no fitted equation", {
  d <- oats_eq()
  a <- aov(yield ~ nitro * Variety + Error(Block / Variety), data = d)
  e <- pm_equation(a)
  expect_match(eq_latex(e), "u_\\{k\\} \\+ v_\\{jk\\} \\+ \\\\epsilon_\\{ijk\\}", all = FALSE)
  expect_match(format(e), "analysed by strata, as in Genstat", all = FALSE)
  expect_error(pm_equation(a, type = "fitted"), "Error\\(\\) strata")
})
