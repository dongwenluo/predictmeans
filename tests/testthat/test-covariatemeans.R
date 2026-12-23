
test_that("curves along a covariate aliased with a factor stop clearly; differences between curves still work", {
  skip_on_cran()
  data(DataExam5.2, package = "predictmeans")
  m <- lm(ht ~ site + sitemean*seedlot, DataExam5.2)          # sitemean is constant within site
  expect_error(covariatemeans(m, "seedlot", "sitemean", plot = FALSE), "cannot be estimated.*contr")
  lv <- levels(DataExam5.2$seedlot)
  d <- suppressMessages(covariatemeans(m, "seedlot", "sitemean", contr = lv[1:2], plot = FALSE))
  dd <- as.data.frame(d)
  expect_false(anyNA(dd$estimate))
  b <- coef(m)                                                     # level 1 minus level 2 at each sitemean
  expect_equal(dd$estimate, unname(-b[paste0("seedlot", lv[2])] - b[paste0("sitemean:seedlot", lv[2])] * dd$sitemean),
               tolerance = 1e-8)
})

test_that("missing responses: the same curves with and without 'data', none for a cell without a response", {
  skip_on_cran()
  # (before: "arguments imply differing number of rows" with 'data', and for lme without it, whose model frame keeps
  # the rows with missing values; an lmer fit stopped on the NA df of the empty cell)
  set.seed(1)
  d <- expand.grid(r = 1:6, g = factor(letters[1:3]), h = factor(1:2))
  d$b <- factor(d$r)
  d$x <- runif(36, 1, 9)
  d$y <- as.integer(d$g)*d$x/3 + rnorm(36)
  d$y[c(3, 20)] <- NA
  d$y[d$g == "b" & d$h == "2"] <- NA
  tab <- function(...) quiet(suppressWarnings(covariatemeans(...)))$means
  same <- function(fit, term, rev = TRUE) {
    m <- tab(fit, term, "x")
    expect_equal(tab(fit, term, "x", data = d), m, tolerance = 1e-10)
    if (rev) expect_equal(tab(fit, term, "x", data = d[36:1, ]), m, tolerance = 1e-10)
    m
  }
  fm <- lm(y ~ g*h + x, d)
  m <- same(fm, "g:h")
  expect_setequal(unique(paste(m$g, m$h)), c("a 1", "a 2", "b 1", "c 1", "c 2"))
  i <- m$h == "1"
  expect_equal(m$estimate[i], unname(suppressWarnings(predict(fm, m[i, c("g", "h", "x")]))), tolerance = 1e-10)
  ml <- same(quiet(lme4::lmer(y ~ g*h + x + (1 | b), d)), "g:h")
  expect_identical(unique(paste(ml$g, ml$h)), unique(paste(m$g, m$h)))
  expect_false(anyNA(ml$conf.low))
  fe <- nlme::lme(y ~ g*x + h, random = ~ 1 | b, d, na.action = na.omit)
  me <- same(fe, "g", rev = FALSE)
  k <- me$g == "b"                                                  # (h averaged over)
  p <- vapply(1:2, function(h) as.numeric(predict(fe, data.frame(g = "b", h = factor(h, levels = 1:2), x = me$x[k]),
                                                  level = 0)), numeric(sum(k)))
  expect_equal(me$estimate[k], rowMeans(p), tolerance = 1e-10)
  same(nlme::gls(y ~ g*x + h, d, na.action = na.omit), "g", rev = FALSE)
  same(lm(y ~ g*x + h, d, na.action = na.exclude), "g")
  # which combinations the data hold: a value that is not a level (a variable at its mean) says nothing
  X <- data.frame(g = c(1, 1, 2.5), h = c("u", "v", "u"))
  expect_identical(pm_cells_seen(data.frame(g = c(2.5, 2.5, 1.5), h = c("u", "v", "v")), X), c(TRUE, FALSE, TRUE))
})
