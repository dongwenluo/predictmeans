# R2_model() of dwreml fits (pm_r2_parts.dwreml(), R/r2-classes.R). References: lmer, lme and gls fits, and for the
# structures those cannot fit Piepho's and Nakagawa's formulas with every n x n matrix written out.

r2_num <- function(x) unclass(x)[seq_along(x)]
r2_same <- function(m, l, tolerance = 1e-6, by_name = TRUE) {
  for (k in c("piepho", "nakagawa")) {
    a <- r2_num(R2_model(m, k))
    b <- r2_num(R2_model(l, k))
    if (by_name) b <- b[names(a)] else names(b) <- names(a)
    expect_equal(a, b, tolerance = tolerance)
  }
}
r2_hand <- function(X, y, parts, R) {                                                     # parts: Z G Z' of each term
  n <- nrow(X)
  P <- diag(n) - 1/n
  Vi <- solve(Reduce(`+`, parts, R))
  C <- solve(t(X) %*% Vi %*% X)
  xb <- X %*% C %*% t(X) %*% Vi %*% y
  tr <- function(M) sum(diag(P %*% M))/(n - 1)
  fixed <- drop(t(xb) %*% P %*% xb)/(n - 1) - tr(X %*% C %*% t(X))
  full <- fixed + tr(R) + sum(vapply(parts, tr, 0))
  r <- vapply(parts, tr, 0)/full
  v <- c(var(drop(xb)), mean(diag(Reduce(`+`, parts, 0 * R))), mean(diag(R)))
  list(piepho = c(Total = fixed/full + sum(r), Fixed = fixed/full, Random = sum(r), r),
       nakagawa = c(Marginal = v[1], Conditional = v[1] + v[2])/sum(v))
}
r2_check <- function(m, h, tolerance = 1e-6) {
  expect_equal(r2_num(R2_model(m)), h$piepho, tolerance = tolerance)
  expect_equal(r2_num(R2_model(m, "nakagawa")), h$nakagawa, tolerance = tolerance)
}

test_that("R2_model() of dwreml fits equals lmer, lme and gls: missing plots, empty cell, slopes, AR(1), variances", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  o <- dw_oats()
  o$y[c(3, 17, 40)] <- NA
  seen <- droplevels(o[!is.na(o$y), ])
  m <- dw_fit(y ~ Variety * N, random = ~ Block + Block:Variety, data = o, na.action = dw_na())
  r2_same(m, dw_lmer(y ~ Variety * N + (1 | Block) + (1 | Block:Variety), seen))
  expect_error(R2_model(m, over_disp = TRUE), "'over_disp = TRUE' is for lmer")
  e <- droplevels(seen[!(seen$Variety == "Victory" & seen$N == "0.2"), ])
  r2_same(dw_fit(y ~ Variety * N, random = ~ Block + Block:Variety, data = e),
          suppressMessages(dw_lmer(y ~ Variety * N + (1 | Block) + (1 | Block:Variety), e)))
  h <- as.data.frame(nlme::Orthodont)
  h$Subject <- factor(as.character(h$Subject))
  h <- h[order(h$Subject, h$age), ]
  h$a <- factor(h$age)
  r2_same(dw_fit(distance ~ age, data = h,
                 random = ~ str(~ Subject + Subject:age, ~ us(2, init = c(3, -0.1, 0.1)):id(27))),
          dw_lmer(distance ~ age + (age | Subject), h))
  tight <- nlme::lmeControl(tolerance = 1e-10, msTol = 1e-12)
  r2_same(dw_fit(distance ~ age * Sex, random = ~ Subject, residual = ~ Subject:ar1(a), data = h),
          nlme::lme(distance ~ age * Sex, h, random = ~ 1 | Subject, control = tight,
                    correlation = nlme::corAR1(form = ~ 1 | Subject)), 1e-5)
  g <- nlme::gls(distance ~ age * Sex, h, correlation = nlme::corAR1(form = ~ 1 | Subject),
                 control = nlme::glsControl(tolerance = 1e-10, msTol = 1e-12))
  m <- dw_fit(distance ~ age * Sex, residual = ~ Subject:ar1(a), data = h)                        # (no random term)
  expect_equal(r2_num(R2_model(m)), r2_num(R2_model(g)), tolerance = 1e-5)
  expect_output(print(R2_model(m)), "^# Adjusted R2 \\(Piepho\\)")
  l <- nlme::lme(distance ~ age * Sex, h, random = ~ 1 | Subject, control = tight,
                 weights = nlme::varIdent(form = ~ 1 | a))
  h <- h[order(h$a), ]
  r2_same(dw_fit(distance ~ age * Sex, random = ~ Subject, residual = ~ dsum(~ id(units) | a), data = h), l, 1e-4)
})

test_that("R2_model() of complex dwreml structures equals the formulas written out", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- re_sites()
  X <- model.matrix(~ Site, d)
  SG <- re_cross(re_dummy(d$Site), re_dummy(d$Geno))
  by_site <- function(M) SG %*% kronecker(M, diag(30)) %*% t(SG)
  I <- diag(nrow(d))
  m <- dw_fit(y ~ Site, random = ~ us(Site):Geno, data = d)
  U <- diag(4)
  U[upper.tri(U, TRUE)] <- m$vparameters
  U <- (U + t(U) - diag(diag(U))) * m$sigma2
  h <- r2_hand(X, d$y, list("Site:Geno" = by_site(U)), I * m$sigma2)
  r2_check(m, h)
  r2_check(dw_fit(y ~ Site, random = ~ chol(Site):Geno, data = d), h)
  # factor analytic with missing plots; a variance at 0
  e <- transform(d, y = replace(y, c(5, 90, 200, 201), NA))
  i <- !is.na(e$y)
  m <- dw_fit(y ~ Site, random = ~ rr(Site, 1):Geno + diag(Site):Geno, data = e, na.action = dw_na())
  psi <- ifelse(m$vparameters.con[5:8] == "B", 0, m$vparameters[5:8])
  parts <- lapply(list("rr(Site, 1):Geno" = tcrossprod(m$vparameters[1:4]), "Site:Geno" = diag(psi)),
                  function(M) by_site(M * m$sigma2)[i, i])
  r2_check(m, r2_hand(X[i, ], e$y[i], parts, I[i, i] * m$sigma2))
  expect_true(any(psi == 0))
  expect_identical(advice(R2_model(m))$id, "singular_fit")
  # a relationship matrix with lines that have no data
  K <- re_K(d$Geno)
  assign("K", K, globalenv())
  on.exit(rm("K", envir = globalenv()))
  m <- dw_fit(y ~ Site, random = ~ vm(Geno, K) + Site:Rep, data = d)
  v <- ifelse(m$vparameters.con == "B", 0, m$vparameters) * m$sigma2
  Zk <- re_dummy(d$Geno, rownames(K))
  parts <- list("vm(Geno, K)" = v[[1]] * Zk %*% K %*% t(Zk),
                "Site:Rep" = v[[2]] * tcrossprod(re_cross(re_dummy(d$Site), re_dummy(d$Rep))))
  r2_check(m, r2_hand(X, d$y, parts, I * m$sigma2))
  # independent intercepts and slopes, as lmer (x || Geno)
  d$z <- d$y + rnorm(30)[d$Geno] * d$x * 1.5
  m <- dw_fit(z ~ Site, random = ~ Geno + x:Geno, data = d)
  r2_same(m, dw_lmer(z ~ Site + (1 | Geno) + (0 + x | Geno), d), by_name = FALSE)
  expect_true(all(R2_model(m)[4:5] > 0) && identical(names(R2_model(m))[4], "Geno"))
})

test_that("R2_model() of an AR(1) x AR(1) field: the nugget 'units' is plot error, not explained variation", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  set.seed(4)
  d <- expand.grid(Col = factor(1:8), Row = factor(1:12))
  d$trt <- factor(sample(rep(1:24, 4)))
  d$y <- 10 + rnorm(24)[d$trt] * 1.5 + rnorm(96) * 0.8 +
    2 * as.vector(t(chol(kronecker(dw_ar(0.7, 12), dw_ar(0.4, 8)))) %*% rnorm(96))
  d$y[c(5, 30, 31, 77)] <- NA
  i <- !is.na(d$y)
  m <- dw_fit(y ~ 1, random = ~ trt + units, residual = ~ ar1(Row):ar1(Col), data = d, na.action = dw_na())
  v <- unname(m$vparameters)
  R <- (kronecker(dw_ar(v[3], 12), dw_ar(v[4], 8)) + v[2] * diag(96))[i, i] * m$sigma2
  r2_check(m, r2_hand(matrix(1, sum(i), 1), d$y[i], list(trt = v[1] * m$sigma2 * tcrossprod(re_dummy(d$trt)[i, ])), R))
  a <- advice(R2_model(m))
  expect_setequal(a$id, c("r2_plot_error", "r2_correlated_residuals"))
  expect_match(a$text[a$id == "r2_plot_error"], "'units' has one effect per plot")
  expect_length(setdiff(names(attributes(R2_model(m))), c("names", "class", "method", "advice")), 0)
  # one model written in two ways, the trend as residual or as a random term: the same fixed share only
  set.seed(1)
  d <- expand.grid(Col = factor(1:10), Row = factor(1:14))
  d$t <- factor(sample(rep(1:4, 35)))
  d$y <- as.integer(d$t) + 2 * as.vector(t(chol(kronecker(dw_ar(0.8, 14), dw_ar(0.7, 10)))) %*% rnorm(140)) + rnorm(140)
  a <- dw_fit(y ~ t, random = ~ units, residual = ~ ar1(Row):ar1(Col), data = d)
  b <- dw_fit(y ~ t, random = ~ ar1v(Row):ar1(Col), data = d)
  expect_equal(a$loglik, b$loglik, tolerance = 1e-6)
  expect_equal(R2_model(a)[["Fixed"]], R2_model(b)[["Fixed"]], tolerance = 1e-4)
  expect_true(R2_model(a)[["Random"]] == 0 && R2_model(b)[["Random"]] > 0.5)
  expect_identical(nrow(advice(R2_model(b))), 0L)
})

test_that("R2_model() of a stored dwreml run (random subjects, AR(1), missing plots) equals lme", {
  r <- readRDS(test_path("_data", "dwreml-ranef.rds"))
  dw_replay(r)
  d <- r$data
  d$t <- as.integer(d$Time)
  l <- nlme::lme(y ~ Group, d, random = ~ 1 | Subj, correlation = nlme::corAR1(form = ~ t | Subj), na.action = na.omit,
                 control = nlme::lmeControl(tolerance = 1e-10, msTol = 1e-12))
  r2_same(r$fit, l, 1e-3)
})
