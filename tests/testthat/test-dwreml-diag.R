# residplot(), pm_check() and residvariogram() of dwreml fits (R/diag-dwreml.R). References: the residuals and random
# effects of the same lmer, gls and lme fits, and for spatial models with a nugget dense matrices by hand.

dg_field <- function(seed, nr = 10, nc = 12) {
  set.seed(seed)
  f <- expand.grid(Col = factor(seq_len(nc)), Row = factor(seq_len(nr)))
  k <- nr * nc
  f$V <- factor(sample(rep(seq_len(k/4), 4)))
  f$B <- factor((as.integer(f$Col) + 3) %/% 4)
  f$y <- rnorm(k/4)[f$V] + 2 * as.vector(t(chol(dw_ar(0.8, nr) %x% dw_ar(0.7, nc))) %*% rnorm(k)) + rnorm(k, 0, 1.5)
  f$y[c(5, 40, 41, 100)] <- NA
  f
}
# errors e of the plots with covariance Ve, the other random effects adding ZGZ: L^-1 e (V = L L') and y - e
dg_hand <- function(y, X, Ve, ZGZ) {
  V <- Ve + ZGZ
  q <- solve(V, y - X %*% solve(t(X) %*% solve(V, X), t(X) %*% solve(V, y)))
  e <- Ve %*% q
  list(resid = drop(solve(t(chol(Ve)), e)), fitted = drop(y - e), q = q)
}
dg_same <- function(m, h, tolerance = 1e-7) {
  d <- pm_resid_data(m)
  expect_equal(d$resid, h$resid, tolerance = tolerance, ignore_attr = TRUE)
  expect_equal(d$fitted, h$fitted, tolerance = tolerance, ignore_attr = TRUE)
  invisible(d)
}

test_that("residuals, fitted values, random effects and checks of a dwreml fit are those of the lmer fit", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  O <- dw_oats()
  O$x <- seq_len(72) %% 7
  O$y[c(3, 17, 40)] <- NA
  O$ly <- log(O$y)
  S <- droplevels(O[!is.na(O$y), ])
  m <- dw_fit(ly ~ Variety * N + x, random = ~ Block + Block:Variety, data = O, na.action = dw_na())
  l <- dw_lmer(ly ~ Variety * N + x + (1 | Block) + (1 | Block:Variety), S)
  a <- dg_same(m, pm_resid_data(l), 1e-4)
  expect_identical(a$label, rownames(S))
  expect_equal(a$observed, log(S$y))
  expect_identical(attributes(a)[c("rlab", "olab")], list(rlab = "Normalized residuals", olab = "ly"))
  u <- pm_ranef_list(m)
  v <- pm_ranef_list(l)
  for (g in names(v)) expect_equal(u[[g]][rownames(v[[g]]), 1], v[[g]][, 1], tolerance = 1e-4)
  a <- as.data.frame(pm_check(m))
  b <- as.data.frame(pm_check(l))
  b <- b[match(a$check, b$check), ]
  expect_equal(a[c("check", "result", "p.value", "look")], b[c("check", "result", "p.value", "look")], tolerance = 1e-3,
               ignore_attr = TRUE)
  p <- residplot(m, group = "Variety", re_level = 2, plot = FALSE)
  expect_equal(attr(p, "data")$group, S$Variety)
  expect_match(ggplot2::get_labs(p[[3]])$title, "Block:Variety")
  expect_error(residplot(m, re_level = 3, plot = FALSE), "larger than the number")
})

test_that("a spatial model: the nugget belongs to the error, normalized residuals in field order, missing plots", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  f <- dg_field(6)
  m <- dw_fit(y ~ B, random = ~ V + units, residual = ~ ar1(Row):ar1(Col), data = f, na.action = dw_na())
  v <- m$vparameters
  expect_gt(v[["units"]], 0.1)
  ob <- which(!is.na(f$y))
  X <- model.matrix(~ B, f)[ob, ]
  Z <- model.matrix(~ 0 + V, f)[ob, ]
  R <- dw_ar(v[["Row:Col!Row!cor"]], 10) %x% dw_ar(v[["Row:Col!Col!cor"]], 12)
  h <- dg_hand(f$y[ob], X, m$sigma2 * (R + v[["units"]] * diag(120))[ob, ob], m$sigma2 * v[["V"]] * tcrossprod(Z))
  d <- dg_same(m, h)
  expect_identical(d$label, as.character(ob))
  expect_equal(h$fitted, f$y[ob] - residuals(m, spatial = "plot")[ob], tolerance = 1e-6, ignore_attr = TRUE)
  expect_identical(names(pm_ranef_list(m)), "V")
  expect_equal(pm_ranef_list(m)$V[, 1], drop(m$sigma2 * v[["V"]] * t(Z) %*% h$q), tolerance = 1e-7,
               ignore_attr = TRUE)
  expect_message(w <- residvariogram(m, row = "Row", col = "Col", plot = FALSE), "no simulation from dwreml fits")
  expect_identical(w$gamma, residvariogram(d$resid, row = f$Row[ob], col = f$Col[ob], nsim = 0, plot = FALSE)$gamma *
                     1/var(d$resid) + 0 * w$gamma, tolerance = 1e-10)
  ck <- quiet(pm_check(m, row = "Row", col = "Col"))
  expect_match(ck$result[grepl("Spatial", ck$check)], "no envelope")
  # two sites with their own AR(1) x AR(1), a nugget at one of them
  g <- rbind(cbind(Site = "a", dg_field(1, 12, 20)), cbind(Site = "b", dg_field(5, 12, 20)))
  g$Site <- factor(g$Site)
  m <- dw_fit(y ~ Site, random = ~ V + at(Site, "a"):units, residual = ~ dsum(~ ar1(Row):ar1(Col) | Site), data = g,
              na.action = dw_na())
  v <- m$vparameters
  p <- function(s) v[[which(endsWith(names(v), s))]]
  R <- function(s) p(paste0(s, "!R")) * dw_ar(p(paste0(s, "!Row!cor")), 12) %x% dw_ar(p(paste0(s, "!Col!cor")), 20)
  ob <- which(!is.na(g$y))
  Ve <- m$sigma2 * as.matrix(Matrix::bdiag(R("a") + p(":units") * diag(240), R("b")))[ob, ob]
  Z <- model.matrix(~ 0 + V, g)[ob, ]
  dg_same(m, dg_hand(g$y[ob], model.matrix(~ Site, g)[ob, ], Ve, m$sigma2 * v[["V"]] * tcrossprod(Z)))
  expect_identical(names(pm_ranef_list(m)), "V")
})

test_that("random effects of structured terms: scaled by their SD, tests only among independent effects", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- re_sites()
  m <- dw_fit(y ~ Site, random = ~ us(Site):Geno, data = d)
  a <- se_ranef(m)
  u <- pm_ranef_list(m)[[1]]
  s2 <- m$sigma2 * m$vparameters[grepl("_(S[1-4]):\\1$", names(m$vparameters))]
  expect_length(s2, 4)
  expect_equal(u[, 1], a$estimate/sqrt(rep(s2, each = 30)), tolerance = 1e-6, ignore_attr = TRUE)
  expect_identical(names(u), "(Intercept) / SD")
  ck <- pm_check(m)
  k <- grepl("random effects", ck$check)
  expect_identical(ck$result[k], "Shapiro-Wilk, 4 tests (Holm) of 30 levels")
  p <- vapply(split(a$estimate, rep(1:4, each = 30)), function(v) shapiro.test(v)$p.value, 0)
  expect_equal(ck$p.value[k], min(p.adjust(p, "holm")), tolerance = 1e-6)
  # related genotypes: correlated by the model, a Q-Q plot but no test
  K <- re_K(d$Geno)
  assign("K", K, globalenv())
  on.exit(rm("K", envir = globalenv()))
  m <- dw_fit(y ~ Site, random = ~ vm(Geno, K), data = d)
  expect_identical(nrow(pm_ranef_list(m)[[1]]), 35L)
  expect_true(all(is.na(attr(pm_ranef_list(m)[[1]], "set"))))
  expect_false(any(grepl("random effects", pm_check(m)$check)))
  # no random term: scale-location; unequal variances: dwreml's way to model them
  d$y <- d$y * c(1, 1, 1, 6)[d$Site]
  m <- dw_fit(y ~ Site, data = d)
  p <- residplot(m, plot = FALSE)
  expect_match(ggplot2::get_labs(p[[3]])$title, "Scale-location")
  expect_identical(nrow(ggplot2::layer_data(p[[1]], 3)), 4L)       # (4 sites: 4 means joined, no loess)
  ck <- pm_check(m)
  expect_match(ck$note[ck$check == "Equal variances: Site"], "residual = ~ dsum(~ units | Site)", fixed = TRUE)
  m <- dw_fit(y ~ Site, residual = ~ dsum(~ units | Site), data = d)
  expect_false(pm_check(m)$look[pm_check(m)$check == "Equal variances: Site"])
})

test_that("pm_check() of a dwreml fit reports variances at zero, correlations at their bound, unfinished fits", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  set.seed(3)
  z <- expand.grid(Time = factor(1:4), Subj = factor(1:10))
  z$y <- rep(rnorm(10), each = 4) + rnorm(40, 0, 0.05)
  m <- dw_fit(y ~ Time, residual = ~ Subj:ar1(Time), data = z)
  expect_match(pm_check(m)$result[1], "a correlation at its bound")
  z$y <- rnorm(40)
  z$y <- z$y - ave(z$y, z$Subj)
  m <- dw_fit(y ~ Time, random = ~ Subj, data = z)
  ck <- pm_check(m)
  expect_match(ck$result[1], "singular")
  expect_true(ck$look[1])
  expect_false(any(grepl("random effects", ck$check)))
})

# (the arithmetic on a stored run: dw_replay(), helper-dwreml.R)
test_that("a stored dwreml run (random subjects, AR(1), missing plots): the residuals and random effects of lme", {
  r <- readRDS(test_path("_data", "dwreml-ranef.rds"))
  dw_replay(r)
  d <- r$data
  d$t <- as.integer(d$Time)
  l <- nlme::lme(y ~ Group, d, random = ~ 1 | Subj, correlation = nlme::corAR1(form = ~ t | Subj), na.action = na.omit,
                 control = nlme::lmeControl(tolerance = 1e-10, msTol = 1e-12))
  e <- pm_resid_data(l)
  a <- dg_same(r$fit, e, 1e-3)
  expect_equal(pm_ranef_list(r$fit)$Subj[rownames(nlme::ranef(l)), 1], nlme::ranef(l)[, 1], tolerance = 1e-3)
  expect_s3_class(residplot(r$fit, plot = FALSE), "pm_residplot")
})

test_that("pm_check() tests the normality of more than 5000 random effects (shapiro.test() takes 5000)", {
  v <- qnorm(ppoints(6000))
  expect_gt(pm_check_shapiro(v), 0.9)
  expect_identical(pm_check_shapiro(v[1:100]), shapiro.test(v[1:100])$p.value)
})
