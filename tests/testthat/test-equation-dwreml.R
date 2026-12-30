# pm_equation() of dwreml fits (R/equation-dwreml.R): the fitted equation is the fit's fixed part, its variances and
# correlations are those of varcomp(), and equivalent models are written as for lmer.

# the estimates below the fitted equation: name in ASCII -> value
eq_est <- function(e) {
  l <- Filter(function(z) z$lhs$k == "sym" && isTRUE(z$lhs$hat) &&
                z$lhs$parts[[1]]$name %in% c("sigma", "rho"), e$lines)
  stats::setNames(vapply(l, function(z) z$rhs[[1]]$nodes[[1]]$v, 1), vapply(l, function(z) paste0(
    z$lhs$parts[[1]]$name, if (nzchar(z$lhs$sub)) paste0("[", z$lhs$sub, "]")), ""))
}
eq_fixed <- function(m, e) {                                   # the equation's value is X b
  p <- predictmeans:::pm_dw_parts(m)
  expect_equal(unname(pm_eq_eval(e)), unname(drop(p$X %*% p$coef[colnames(p$X)])), tolerance = 1e-10)
}
# the estimates are the values of varcomp(), all of them; tex: pieces of the LaTeX of the model
eq_check <- function(m, tex, drop = "^$") {
  e <- quiet(pm_equation(m, "fitted"))
  eq_fixed(m, e)
  v <- suppressMessages(suppressWarnings(varcomp(m)))
  v <- stats::setNames(v$vcov, rownames(v))
  v <- v[!grepl(drop, names(v))]
  est <- eq_est(e)                         # (a covariance of varcomp() is a correlation here: their number is compared)
  expect_length(est, length(v))
  s2 <- grepl("^sigma", names(est))
  expect_true(all(vapply(est[s2], function(x) any(abs(x - v) <= 1e-8 * max(abs(x), 1)), NA)))
  x <- paste(format(quiet(pm_equation(m)), "latex"), collapse = "\n")
  for (t in tex) expect_true(grepl(t, x, fixed = TRUE), label = t)
  invisible(est)
}
eq_trial <- function() {                                             # three sites of 6 rows x 8 columns, 16 genotypes
  set.seed(5)
  d <- expand.grid(Row = factor(1:6), Col = factor(1:8), Site = factor(c("A", "B", "C")))
  d <- d[order(d$Site, d$Row, d$Col), ]
  d$Geno <- factor(unlist(lapply(1:3, function(i) sample(rep(1:16, 3)))))
  d$Rep <- factor(rep(rep(1:3, each = 16), 3))
  d$x <- round(runif(nrow(d), 0, 10), 1)
  g <- matrix(rnorm(48), 16) + rnorm(16)
  d$y <- 20 + as.integer(d$Site) + 1.5 * g[cbind(d$Geno, d$Site)] + rnorm(nrow(d)) +
    rnorm(9)[interaction(d$Rep, d$Site)]
  d
}

test_that("bold matrices and direct products are written in LaTeX, Markdown and text", {
  S <- pm_eq_mat("Sigma", "Row")
  K <- pm_eq_prod(pm_eq_sym("sigma", sup = "2"), pm_eq_kron(list(S, pm_eq_mat("I", "Col"))))
  tex <- pm_eq_render(K, pm_eq_style("latex"))
  expect_identical(tex, "\\sigma^{2}\\,\\boldsymbol{\\Sigma}_{\\text{Row}} \\otimes \\mathbf{I}_{\\text{Col}}")
  st <- replace(pm_eq_style("text"), "utf8", FALSE)
  expect_identical(pm_eq_render(K, st), "sigma^2 Sigma_{Row} (x) I_{Col}")
  expect_identical(pm_eq_render(pm_eq_mat("Lambda", "Site", hat = "t"), st), "Lambda_{Site}'")
  expect_identical(pm_eq_render(pm_eq_sym("rho", "Row", sup = "|r - s|", subtext = TRUE, idx = "s"),
                                pm_eq_style("latex")), "\\rho_{\\text{Row}, s}^{|r - s|}")
})

test_that("models that lmer() can fit too are written with the same equations and numbers", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- dw_oats()
  m <- dw_fit(y ~ Variety * nitro, random = ~ Block + Block:Variety, data = d)
  r <- dw_lmer(y ~ Variety * nitro + (1 | Block) + (1 | Block:Variety), d)
  same <- function(m, r, ...) {
    a <- quiet(pm_equation(m, ...))
    b <- quiet(pm_equation(r, ...))
    if (is.null(a$coefficients)) return(expect_identical(format(a), format(b)))
    k <- c("estimate", "std.error", "df", "p.value")
    expect_equal(a$coefficients[k], b$coefficients[k], tolerance = 1e-4)
    expect_equal(unname(eq_est(a)[names(eq_est(b))]), unname(eq_est(b)), tolerance = 1e-3)
  }
  same(m, r)
  same(m, r, notation = "regression")
  same(m, r, type = "by", by = "Variety", covariate = "nitro")
  same(m, r, type = "fitted")
  eq_fixed(m, quiet(pm_equation(m, "fitted")))
  # str() with us(2): random intercepts and slopes, one covariance matrix
  h <- as.data.frame(nlme::Orthodont)
  h$Subject <- factor(as.character(h$Subject))
  h <- h[order(h$Subject, h$age), ]
  s <- dw_fit(distance ~ age, data = h,
              random = ~ str(~ Subject + Subject:age, ~ us(2, init = c(3, -0.1, 0.1)):id(27)))
  q <- dw_lmer(distance ~ age + (age | Subject), h)
  same(s, q)
  same(s, q, type = "fitted")
  # a slope of its own, independent of the intercepts
  x <- dw_fit(y ~ Variety, random = ~ Block + nitro:Block:Variety, data = d)
  t <- format(quiet(pm_equation(x)))
  expect_true(any(grepl("the random slopes of nitro for Block:Variety", t, fixed = TRUE)))
})

test_that("spatial models: AR(1) x AR(1) errors, a nugget, one section per site", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- eq_trial()
  a <- droplevels(d[d$Site == "A", ])
  m <- dw_fit(y ~ Geno, random = ~ Rep + units, residual = ~ ar1(Row):ar1(Col), data = a)
  est <- eq_check(m, c("v_{ijk} &\\sim \\mathrm{N}(0, \\sigma_{\\text{units}}^{2})", paste0(
    "\\boldsymbol{\\epsilon} &\\sim \\mathrm{N}(0, \\sigma^{2}\\,",
    "\\boldsymbol{\\Sigma}_{\\text{Row}}(\\rho_{\\text{Row}}) \\otimes ",
    "\\boldsymbol{\\Sigma}_{\\text{Col}}(\\rho_{\\text{Col}}))")))
  expect_equal(unname(est[c("rho[Row]", "rho[Col]")]), unname(m$vparameters[grepl("cor$", names(m$vparameters))]))
  expect_named(est, c("sigma[Rep]", "sigma[units]", "sigma", "rho[Row]", "rho[Col]"))
  t <- format(quiet(pm_equation(m)))
  expect_true(any(grepl("(Col within Row)", t, fixed = TRUE)) && any(grepl("separable", t)))
  # a section per site: own variance and correlations; at(Site):Rep is one term with a variance per site
  m <- dw_fit(y ~ Geno, random = ~ at(Site):Rep, residual = ~ dsum(~ ar1(Row):ar1(Col) | Site), data = d)
  est <- eq_check(m, c("\\sigma_{\\text{Site:Rep}, j}^{2}", "\\boldsymbol{\\epsilon}_{s}", "\\rho_{\\text{Row}, s}"))
  expect_true(all(c("sigma[Site:Rep: B]", "sigma[B]", "rho[Row, B]", "rho[Col, C]") %in% names(est)))
  # different models at the sites: a line for each
  m <- dw_fit(y ~ Site, random = ~ corh(Site):Geno, data = d,
              residual = ~ dsum(~ ar1(Row):id(Col) + id(Row):ar1(Col) | Site, levels = list(c("A", "B"), "C")))
  eq_check(m, c("\\text{ for s = A, B}", "\\text{ for s = C}"))
  # the same factors in a random term and in the errors: matrices of their own
  shf <- NULL
  pkg <- "dwreml"                                # (not on CRAN: R CMD check --as-cran warns about its name in data())
  utils::data("shf", package = pkg, envir = environment())
  m <- dw_fit(yield ~ Variety, random = ~ ar1v(Row):ar1(Column), residual = ~ idv(units), data = shf)
  est <- eq_check(m, "\\mathbf{u} &\\sim \\mathrm{N}(0, \\sigma_{\\text{Row:Column}}^{2}")
  expect_named(est, c("sigma[Row:Column]", "rho[Row]", "rho[Column]", "sigma"))
})

test_that("covariance matrices of random effects and of repeated measures", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- eq_trial()
  K <- diag(16) * 0.5 + 0.5
  dimnames(K) <- list(1:16, 1:16)
  assign("dw_eq_K", K, envir = globalenv())                                  # (vm() looks it up there)
  on.exit(rm("dw_eq_K", envir = globalenv()))
  S <- "\\boldsymbol{\\Sigma}_{\\text{Site}}"
  m <- dw_fit(y ~ Site, random = ~ us(Site):Geno + Site:Rep, residual = ~ dsum(~ units | Site), data = d)
  est <- eq_check(m, c(paste0("\\mathrm{N}(0, ", S, " \\otimes \\mathbf{I}_{\\text{Geno}})"), "\\sigma_{s}^{2}"))
  V <- predictmeans:::pm_dw_vc_matrix("us", unname(m$vparameters[1:6]), 3)
  expect_equal(unname(est[4:6]), stats::cov2cor(V)[lower.tri(V)], tolerance = 1e-10)
  eq_check(dw_fit(y ~ Site, random = ~ corgh(Site):vm(Geno, dw_eq_K), data = d),
           paste0(S, " \\otimes \\mathbf{K}_{\\text{Geno}}"))
  # reduced rank: the loadings are left to pm_fa(), with a note
  m <- dw_fit(y ~ Site, random = ~ rr(Site, 1):Geno + diag(Site):Geno, residual = ~ idv(units), data = d)
  eq_check(m, "\\boldsymbol{\\Lambda}_{\\text{Site}}\\,\\boldsymbol{\\Lambda}_{\\text{Site}}^{\\top}", drop = "^rr")
  expect_true(any(grepl("given by pm_fa()", quiet(pm_equation(m, "fitted"))$notes, fixed = TRUE)))
  # repeated measures
  h <- as.data.frame(nlme::Orthodont)
  h$Subject <- factor(as.character(h$Subject))
  h <- h[order(h$Subject, h$age), ]
  h$Age <- factor(h$age)
  est <- eq_check(dw_fit(distance ~ Sex * age, residual = ~ id(Subject):ar1h(Age), data = h),
                  "\\mathbf{I}_{\\text{Subject}} \\otimes \\boldsymbol{\\Sigma}_{\\text{Age}}(\\rho_{\\text{Age}})")
  expect_named(est, c(paste0("sigma[Age ", c(8, 10, 12, 14), "]"), "rho[Age]"))
  eq_check(dw_fit(distance ~ Sex * age, residual = ~ id(Subject):us(Age), data = h),
           "\\mathbf{I}_{\\text{Subject}} \\otimes \\boldsymbol{\\Sigma}_{\\text{Age}})")
  # a matrix for each sex says so
  h <- h[order(h$Sex, h$Subject, h$age), ]
  eq_check(dw_fit(distance ~ Sex * age, residual = ~ dsum(~ id(Subject):us(Age) | Sex), data = h),
           "\\mathbf{I}_{\\text{Subject}} \\otimes \\boldsymbol{\\Sigma}_{\\text{Age}, s})")
  # a structure without words yet stops, naming it
  m <- dw_fit(y ~ Site, random = ~ lin(x):Geno + Geno, data = d)
  expect_error(quiet(pm_equation(m)), "variance model lin() of dwreml", fixed = TRUE)
})
