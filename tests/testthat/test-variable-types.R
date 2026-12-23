## Variables that change type inside the formula: as.numeric() of a character column, a logical in I(), factor() of a
## number. Reference: predict() of the fit over the grid of levels, averaged with equal weights (emmeans takes the
## codes 1, 2, ... of a character column, as predictmeans did before 2026-12-23).

type_data <- function() {
  d <- oats_fac()
  d$nitro <- as.numeric(as.character(d$nitro))
  d$nf <- factor(d$nitro)
  d$chr <- as.character(d$nitro)
  d$low <- d$nitro < 0.3
  d$Variety <- factor(as.character(d$Variety))
  d[-c(3, 20), ]
}

test_that("characters and logicals inside a call keep their values: means equal predict() over the grid", {
  skip_on_cran()
  d <- type_data()
  ref <- function(m, v) {
    nd <- expand.grid(x = sort(unique(d[[v]])), Variety = levels(d$Variety), stringsAsFactors = FALSE)
    names(nd)[1] <- v
    y <- if (inherits(m, "merMod")) predict(m, nd, re.form = NA) else if (inherits(m, "lme"))
      predict(m, nd, level = 0) else predict(m, nd)
    as.vector(tapply(y, nd$Variety, mean))
  }
  fits <- list(
    chr = list(lm(yield ~ as.numeric(chr) + Variety, d), lm(yield ~ log(as.numeric(chr) + 1) * Variety, d),
               lm(yield ~ poly(as.numeric(chr), 2) + Variety, d), lm(yield ~ chr * Variety, d),
               glm(yield ~ as.numeric(chr) + Variety, data = d, family = Gamma(log)),
               lme4::lmer(yield ~ as.numeric(chr) * Variety + (1 | Block), d),
               nlme::lme(yield ~ as.numeric(chr) * Variety, random = ~ 1 | Block, data = d),
               mgcv::gam(yield ~ as.numeric(chr) * Variety, data = d)),
    low = list(lm(yield ~ I(1 * low) + Variety, d), lm(yield ~ as.numeric(low) * Variety, d),
               lm(yield ~ low * Variety, d)))
  for (v in names(fits)) for (i in seq_along(fits[[v]])) {
    m <- fits[[v]][[i]]
    # (mgcv does not keep the environment of the formula, so the data are given)
    expect_no_warning(p <- suppressMessages(predictmeans(m, "Variety", data = d)))
    expect_equal(p$means$estimate, ref(m, v), tolerance = 1e-10, label = paste(v, i))
  }
})

test_that("factor(x) in the formula gives the results of a factor column, for lme fits too", {
  skip_on_cran()
  d <- type_data()
  same <- function(a, b, term = "factor(nitro):Variety") {
    x <- suppressMessages(predictmeans(a, term, adj = "tukey"))
    y <- suppressMessages(predictmeans(b, "nf:Variety", adj = "tukey"))
    k <- c("estimate", "std.error", "df", "n")
    expect_equal(x$means[k], y$means[k], tolerance = 1e-6)
    expect_equal(x$pairs$p.adj, y$pairs$p.adj, tolerance = 1e-6)
  }
  same(lm(yield ~ factor(nitro) * Variety, d), lm(yield ~ nf * Variety, d))
  same(nlme::lme(yield ~ factor(nitro) * Variety, random = ~ 1 | Block, data = d),
       nlme::lme(yield ~ nf * Variety, random = ~ 1 | Block, data = d))
  same(nlme::gls(yield ~ factor(nitro) * Variety, d), nlme::gls(yield ~ nf * Variety, d), "nitro:Variety")
})

test_that("level names with a colon give the same tables as names without", {
  d <- type_data()
  d$v1 <- factor(paste0("v:", as.integer(d$Variety)))
  d$v2 <- factor(paste0("v", as.integer(d$Variety)))
  a <- predictmeans(lm(yield ~ v1 * nf, d), "v1:nf", atvar = "v1", adj = "tukey")
  b <- predictmeans(lm(yield ~ v2 * nf, d), "v2:nf", atvar = "v2", adj = "tukey")
  num <- function(x) x[vapply(x, is.numeric, logical(1))]
  expect_equal(num(a$means), num(b$means))
  expect_equal(num(a$pairs), num(b$pairs))
  expect_identical(a$means$group, b$means$group)
  expect_equal(lapply(a[["Pairwise p-value"]], as.vector), lapply(b[["Pairwise p-value"]], as.vector),
               ignore_attr = TRUE)
  expect_equal(as.vector(a[["Predicted Means"]]), as.vector(b[["Predicted Means"]]))
})
