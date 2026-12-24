# semipred() across the forms of a semi-parametric model (both engines): factor terms of
# smooths, empty cells (rank-deficient fits), contrasts on common cells, clear stops.
# Outside references: mgcv::gam() REML; the same model with the empty cell's columns removed
# (one factor of the observed cells); predictmeans() pairs on common cells.

sc_data <- function() {
  set.seed(5127)
  d <- data.frame(x = runif(400, -2, 2), A = gl(2, 200, labels = c("a", "b")),
                  B = factor(sample(c("u", "v"), 400, TRUE)), id = gl(20, 20))
  d$y <- rpois(400, exp(0.5 + 0.3 * sin(d$x) * (d$A == "b") + 0.2 * (d$B == "v")))
  d
}

test_that("s(x, by = A), gaussian: curves and SEs equal mgcv::gam() (REML), both engines", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(812)
  dg <- data.frame(x = runif(300, -2, 2), A = gl(2, 150, labels = c("a", "b")))
  dg$y <- sin(dg$x) * (dg$A == "b") + 0.3 * dg$x + rnorm(300, sd = 0.3)
  gm <- mgcv::gam(y ~ A + s(x, by = A, bs = "cr", k = 8), data = dg, method = "REML")
  for (f in list(quiet(semireg(y ~ s(x, by = A, bs = "cr", k = 8), data = dg)),
                 quiet(semireg_tmb(y ~ s(x, by = A, bs = "cr", k = 8), data = dg)))) {
    p <- semipred(f, "A", "x", at = seq(-1.5, 1.5, 0.5), unconditional = FALSE)$pred_df
    g <- predict(gm, p[c("A", "x")], se.fit = TRUE)
    expect_equal(p$y, as.vector(g$fit), tolerance = 1e-4)
    expect_equal(p$SE, as.vector(g$se.fit), tolerance = 1e-3)
  }
})

test_that("an empty cell: curves of the observed cells equal the fit without the cell; its curve is NA", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- sc_data()
  d2 <- d[!(d$A == "a" & d$B == "v"), ]
  d2$C <- droplevels(interaction(d2$A, d2$B, sep = ":"))
  for (eng in list(semireg, semireg_tmb)) {
    fr <- quiet(eng(y ~ s(x, A:B, bs = "os", k = 5) + (1 | id), family = poisson, data = d2))
    fc <- quiet(eng(y ~ s(x, C, bs = "os", k = 5) + (1 | id), family = poisson, data = d2))
    for (u in c(TRUE, FALSE)) {
      a <- quiet(semipred(fr, "A:B", "x", unconditional = u))$pred_df
      b <- semipred(fc, "C", "x", unconditional = u)$pred_df
      expect_true(all(is.na(a$y[a$A == "a" & a$B == "v"])))
      a <- a[!is.na(a$y), ]
      a$C <- paste(a$A, a$B, sep = ":")
      m <- merge(a, b, by = c("C", "x"))
      expect_equal(nrow(m), nrow(b))
      expect_equal(m$y.x, m$y.y, tolerance = 1e-4)
      expect_equal(m$SE.x, m$SE.y, tolerance = 1e-3)
    }
    # the marginal curves average the observed cells, with the missing-cell warning
    expect_warning(pa <- semipred(fr, "A", "x"), "No data for A:B a:v")
    expect_true(all(is.finite(pa$pred_df$y)))
  }
})

test_that("contr with a curve over an empty cell: the cells compared follow the predictmeans() rule", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- sc_data()
  d2 <- d[!(d$A == "a" & d$B == "v"), ]
  logcell <- function(p, a, b) log(p$y[p$A == a & p$B == b])
  for (eng in list(semireg, semireg_tmb)) {
    # s(x, A*B): B has effects of its own, so A is compared on the cells both levels have (B = u)
    f4 <- quiet(eng(y ~ s(x, A * B, bs = "os", k = 5) + (1 | id), family = poisson, data = d2))
    expect_warning(r <- semipred(f4, "A", "x", contr = c(1, 2)), "No data for A:B a:v")
    p <- r$pred_df
    expect_true(all(p$over == "B u"))
    pc <- quiet(semipred(f4, "A:B", "x"))$pred_df
    expect_equal(p$diff, logcell(pc, "a", "u") - logcell(pc, "b", "u"), tolerance = 1e-8)
    expect_equal(p$ses, p$SE_contr)
    expect_true(all(p$ses > 0 & p$LL < p$diff & p$diff < p$UL))
    # s(x, A:B): B enters only with A, so matching on B removes nothing: each level's observed cells
    f3 <- quiet(eng(y ~ s(x, A:B, bs = "os", k = 5) + (1 | id), family = poisson, data = d2))
    p3 <- quiet(semipred(f3, "A", "x", contr = c(1, 2)))$pred_df
    pc3 <- quiet(semipred(f3, "A:B", "x"))$pred_df
    expect_equal(p3$diff, logcell(pc3, "a", "u") - (logcell(pc3, "b", "u") + logcell(pc3, "b", "v"))/2,
                 tolerance = 1e-8)
    expect_true(all(is.finite(p3$ses) & p3$ses > 0))
  }
  # the same rule as predictmeans() pairs of a glm (no smooths)
  g <- stats::glm(y ~ A * B, family = poisson, data = d2)
  expect_equal(quiet(predictmeans(g, "A"))$pairs$over, "B u")
})

test_that("an empty cell with deriv or overall means: a clear stop for contr, NA-safe ranges", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- sc_data()
  d2 <- d[!(d$A == "a" & d$B == "v"), ]
  f4 <- quiet(semireg(y ~ s(x, A * B, bs = "os", k = 5) + (1 | id), family = poisson, data = d2))
  # (the common-cell rows are basis rows: rebuilt for derivatives they would give the curve difference)
  expect_error(quiet(semipred(f4, "A", "x", contr = c(1, 2), deriv = 1)), "not available with 'deriv'")
  r <- quiet(semipred(f4, "A:B", "x", deriv = 1, at = c(-1, 0, 1)))
  expect_true(all(is.na(r$pred_df$y[r$pred_df$A == "a" & r$pred_df$B == "v"])))
  fz <- quiet(semireg_tmb(y ~ s(x, A * B, bs = "os", k = 5) + (1 | id), ziformula = ~1, family = poisson, data = d2))
  expect_error(quiet(semipred(fz, "A", "x", contr = c(1, 2), mean_type = "overall")), "mean_type = \"overall\"")
})

test_that("'by' takes one variable; a random curve needs '|'", {
  skip_if_not_installed("glmmTMB")
  d <- sc_data()
  expect_error(semireg(y ~ s(x, by = A:B) + (1 | id), data = d), "'by' must be one variable")
  expect_error(semireg_tmb(y ~ s(x, by = A * B) + (1 | id), data = d), "'by' must be one variable")
  expect_error(semireg(y ~ s(x) + (s(x, k = 5) || id), data = d), "with '\\|'")
  # one variable in a call is still one variable (as mgcv)
  expect_equal(pm_sm_parse(y ~ s(x, by = factor(B)), d)$vars, c("x", "B"))
})

test_that("s(x, A*B) and a combined factor as 'by': curves per cell, contr between cells", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- sc_data()
  d$C <- interaction(d$A, d$B, sep = ":")
  f4 <- quiet(semireg_tmb(y ~ s(x, A * B, bs = "os", k = 5) + (1 | id), family = poisson, data = d))
  p4 <- semipred(f4, "A:B", "x")$pred_df
  expect_setequal(paste(p4$A, p4$B), c("a u", "a v", "b u", "b v"))
  expect_true(all(is.finite(p4$y) & p4$SE > 0))
  f5 <- quiet(semireg_tmb(y ~ C + s(x, by = C, bs = "os", k = 5) + (1 | id), family = poisson, data = d))
  r5 <- semipred(f5, "C", "x", contr = c("b:v", "a:v"))
  # log link: the ratio is exp of the model-scale difference
  expect_equal(r5$pred_df$ratio, exp(r5$pred_df$diff), tolerance = 1e-10)
  expect_match(r5$plt$labels$y %||% "Ratio, log axis", "log axis")
})

test_that("contr between two cells of a multi-factor modelterm: by position or label; the same fit's difference", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- sc_data()
  at <- c(-1, 0, 1)
  for (eng in list(semireg, semireg_tmb)) {
    f <- quiet(eng(y ~ s(x, A * B, bs = "os", k = 5) + (1 | id), family = poisson, data = d))
    # positions in the table of curves (a:u, a:v, b:u, b:v) or labels: the same result
    r1 <- semipred(f, "A:B", "x", at = at, contr = c(3, 4), unconditional = FALSE)
    r2 <- semipred(f, "A:B", "x", at = at, contr = c("b:u", "b:v"), unconditional = FALSE)
    expect_equal(r1$pred_df, r2$pred_df)
    expect_equal(r1$settings$contrast, c("b:u", "b:v"))
    expect_equal(r1$pairs$level1, rep("b:u", 3))
    # the same fit computed another way: predict(type = "lpmatrix") rows of the two cells (fixed part and smooth
    # blocks), L b and sqrt(L V L') with V the covariance of those coefficients
    nd <- data.frame(x = rep(at, 2), A = factor("b", levels(d$A)), B = factor(rep(c("u", "v"), each = 3), levels(d$B)))
    Lm <- predict(f, nd, type = "lpmatrix")
    L <- as.matrix(Lm)[1:3, ] - as.matrix(Lm)[4:6, ]
    blk <- intersect(names(f$u_lst), names(f$smooths$maps))
    V <- as.matrix(pm_sr_coef_cov(f, blk, unconditional = FALSE)$V) * stats::sigma(f$semer)^2
    expect_equal(r1$pairs$estimate, unname(drop(L %*% attr(Lm, "coef"))), tolerance = 1e-8)
    expect_equal(r1$pairs$std.error, unname(sqrt(diag(L %*% V %*% t(L)))), tolerance = 1e-6)
    expect_equal(r1$pred_df$ses, r1$pred_df$SE_contr)
    # cells differing in both factors are fine; clear stops otherwise
    expect_equal(semipred(f, "A:B", "x", at = at, contr = c("a:u", "b:v"))$settings$contrast, c("a:u", "b:v"))
    expect_error(semipred(f, "A:B", "x", contr = c("b:u", "zz")), "1 = a:u, 2 = a:v, 3 = b:u, 4 = b:v")
    expect_error(semipred(f, "A:B", "x", contr = c(3, 3)), "two different positions")
    expect_error(semipred(f, "A:B", "x", contr = c(1, 7)), "two different positions")
  }
  # one factor: positions and labels name the same levels of the table of curves
  f1 <- quiet(semireg(y ~ s(x, by = A, bs = "os", k = 5) + (1 | id), family = poisson, data = d))
  expect_equal(semipred(f1, "A", "x", at = at, contr = c(2, 1))$pred_df,
               semipred(f1, "A", "x", at = at, contr = c("b", "a"))$pred_df)
  # an empty cell has no curve to compare
  d2 <- d[!(d$A == "a" & d$B == "v"), ]
  f2 <- quiet(semireg(y ~ s(x, A * B, bs = "os", k = 5) + (1 | id), family = poisson, data = d2))
  expect_error(quiet(semipred(f2, "A:B", "x", contr = c("a:u", "a:v"))), "cannot be estimated")
  expect_equal(quiet(semipred(f2, "A:B", "x", at = at, contr = c("a:u", "b:v")))$settings$contrast, c("a:u", "b:v"))
  # levels containing ':' would give two cells one label: a clear stop
  d3 <- d
  d3$A <- factor(ifelse(d3$A == "a", "a", "a:1"))
  d3$B <- factor(ifelse(d3$B == "u", "1", "1:1"))
  f3 <- quiet(semireg(y ~ s(x, A * B, bs = "os", k = 5) + (1 | id), family = poisson, data = d3))
  expect_error(semipred(f3, "A:B", "x", contr = c(1, 2)), "contain ':'")
})

test_that("contr between cells, gaussian: estimates, SEs and slopes equal mgcv::gam() (REML) with the same smooths", {
  skip_on_cran()
  set.seed(812)
  dg <- data.frame(x = runif(400, -2, 2), A = gl(2, 200, labels = c("a", "b")), B = factor(sample(c("u", "v"), 400, TRUE)))
  dg$y <- sin(dg$x) * (dg$A == "b") + 0.4 * dg$x * (dg$B == "v") + rnorm(400, sd = 0.3)
  dg$C <- interaction(dg$A, dg$B, sep = ":", lex.order = TRUE)
  at <- c(-1, 0, 1)
  gs <- quiet(semireg(y ~ s(x, by = C, bs = "cr", k = 8), data = dg))
  gm <- mgcv::gam(y ~ C + s(x, by = C, bs = "cr", k = 8), data = dg, method = "REML")
  nd <- data.frame(x = rep(at, 2), C = factor(rep(c("b:u", "a:v"), each = 3), levels(dg$C)))
  Xp <- predict(gm, nd, type = "lpmatrix")
  L <- Xp[1:3, ] - Xp[4:6, ]
  sp <- semipred(gs, "C", "x", at = at, contr = c("b:u", "a:v"), unconditional = FALSE)$pairs
  expect_equal(sp$estimate, unname(drop(L %*% stats::coef(gm))), tolerance = 1e-4)
  expect_equal(sp$std.error, unname(sqrt(diag(L %*% stats::vcov(gm, unconditional = FALSE) %*% t(L)))), tolerance = 1e-4)
  # slopes of the difference against a central difference of mgcv's predictions
  dfun <- function(xx) {
    p <- predict(gm, data.frame(x = rep(xx, 2), C = factor(rep(c("b:u", "a:v"), each = length(xx)), levels(dg$C))))
    p[seq_along(xx)] - p[-seq_along(xx)]
  }
  h <- 1e-4
  s1 <- semipred(gs, "C", "x", at = at, contr = c("b:u", "a:v"), deriv = 1, unconditional = FALSE)$pairs
  expect_equal(s1$estimate, as.vector((dfun(at + h) - dfun(at - h)) / (2 * h)), tolerance = 1e-4)
})
