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
q <- function(e) suppressWarnings(suppressMessages(e))

test_that("s(x, by = A), gaussian: curves and SEs equal mgcv::gam() (REML), both engines", {
  skip_on_cran()
  set.seed(812)
  dg <- data.frame(x = runif(300, -2, 2), A = gl(2, 150, labels = c("a", "b")))
  dg$y <- sin(dg$x) * (dg$A == "b") + 0.3 * dg$x + rnorm(300, sd = 0.3)
  gm <- mgcv::gam(y ~ A + s(x, by = A, bs = "cr", k = 8), data = dg, method = "REML")
  for (f in list(q(semireg(y ~ s(x, by = A, bs = "cr", k = 8), data = dg)),
                 q(semireg_tmb(y ~ s(x, by = A, bs = "cr", k = 8), data = dg)))) {
    p <- semipred(f, "A", "x", at = seq(-1.5, 1.5, 0.5), unconditional = FALSE)$pred_df
    g <- predict(gm, p[c("A", "x")], se.fit = TRUE)
    expect_equal(p$y, as.vector(g$fit), tolerance = 1e-4)
    expect_equal(p$SE, as.vector(g$se.fit), tolerance = 1e-3)
  }
})

test_that("an empty cell: curves of the observed cells equal the fit without the cell; its curve is NA", {
  skip_on_cran()
  d <- sc_data()
  d2 <- d[!(d$A == "a" & d$B == "v"), ]
  d2$C <- droplevels(interaction(d2$A, d2$B, sep = ":"))
  for (eng in list(semireg, semireg_tmb)) {
    fr <- q(eng(y ~ s(x, A:B, bs = "os", k = 5) + (1 | id), family = poisson, data = d2))
    fc <- q(eng(y ~ s(x, C, bs = "os", k = 5) + (1 | id), family = poisson, data = d2))
    for (u in c(TRUE, FALSE)) {
      a <- q(semipred(fr, "A:B", "x", unconditional = u))$pred_df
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
  skip_on_cran()
  d <- sc_data()
  d2 <- d[!(d$A == "a" & d$B == "v"), ]
  logcell <- function(p, a, b) log(p$y[p$A == a & p$B == b])
  for (eng in list(semireg, semireg_tmb)) {
    # s(x, A*B): B has effects of its own, so A is compared on the cells both levels have (B = u)
    f4 <- q(eng(y ~ s(x, A * B, bs = "os", k = 5) + (1 | id), family = poisson, data = d2))
    expect_warning(r <- semipred(f4, "A", "x", contr = c(1, 2)), "No data for A:B a:v")
    p <- r$pred_df
    expect_true(all(p$over == "B u"))
    pc <- q(semipred(f4, "A:B", "x"))$pred_df
    expect_equal(p$diff, logcell(pc, "a", "u") - logcell(pc, "b", "u"), tolerance = 1e-8)
    expect_equal(p$ses, p$SE_contr)
    expect_true(all(p$ses > 0 & p$LL < p$diff & p$diff < p$UL))
    # s(x, A:B): B enters only with A, so matching on B removes nothing: each level's observed cells
    f3 <- q(eng(y ~ s(x, A:B, bs = "os", k = 5) + (1 | id), family = poisson, data = d2))
    p3 <- q(semipred(f3, "A", "x", contr = c(1, 2)))$pred_df
    pc3 <- q(semipred(f3, "A:B", "x"))$pred_df
    expect_equal(p3$diff, logcell(pc3, "a", "u") - (logcell(pc3, "b", "u") + logcell(pc3, "b", "v"))/2,
                 tolerance = 1e-8)
    expect_true(all(is.finite(p3$ses) & p3$ses > 0))
  }
  # the same rule as predictmeans() pairs of a glm (no smooths)
  g <- stats::glm(y ~ A * B, family = poisson, data = d2)
  expect_equal(q(predictmeans(g, "A"))$pairs$over, "B u")
})

test_that("an empty cell with deriv or overall means: a clear stop for contr, NA-safe ranges", {
  skip_on_cran()
  d <- sc_data()
  d2 <- d[!(d$A == "a" & d$B == "v"), ]
  f4 <- q(semireg(y ~ s(x, A * B, bs = "os", k = 5) + (1 | id), family = poisson, data = d2))
  # (the common-cell rows are basis rows: rebuilt for derivatives they would give the curve difference)
  expect_error(q(semipred(f4, "A", "x", contr = c(1, 2), deriv = 1)), "not available with 'deriv'")
  r <- q(semipred(f4, "A:B", "x", deriv = 1, at = c(-1, 0, 1)))
  expect_true(all(is.na(r$pred_df$y[r$pred_df$A == "a" & r$pred_df$B == "v"])))
  fz <- q(semireg_tmb(y ~ s(x, A * B, bs = "os", k = 5) + (1 | id), ziformula = ~1, family = poisson, data = d2))
  expect_error(q(semipred(fz, "A", "x", contr = c(1, 2), mean_type = "overall")), "mean_type = \"overall\"")
})

test_that("'by' takes one variable; a random curve needs '|'", {
  d <- sc_data()
  expect_error(semireg(y ~ s(x, by = A:B) + (1 | id), data = d), "'by' must be one variable")
  expect_error(semireg_tmb(y ~ s(x, by = A * B) + (1 | id), data = d), "'by' must be one variable")
  expect_error(semireg(y ~ s(x) + (s(x, k = 5) || id), data = d), "with '\\|'")
  # one variable in a call is still one variable (as mgcv)
  expect_equal(pm_sm_parse(y ~ s(x, by = factor(B)), d)$vars, c("x", "B"))
})

test_that("s(x, A*B) and a combined factor as 'by': curves per cell, contr between cells", {
  skip_on_cran()
  d <- sc_data()
  d$C <- interaction(d$A, d$B, sep = ":")
  f4 <- q(semireg_tmb(y ~ s(x, A * B, bs = "os", k = 5) + (1 | id), family = poisson, data = d))
  p4 <- semipred(f4, "A:B", "x")$pred_df
  expect_setequal(paste(p4$A, p4$B), c("a u", "a v", "b u", "b v"))
  expect_true(all(is.finite(p4$y) & p4$SE > 0))
  f5 <- q(semireg_tmb(y ~ C + s(x, by = C, bs = "os", k = 5) + (1 | id), family = poisson, data = d))
  r5 <- semipred(f5, "C", "x", contr = c("b:v", "a:v"))
  # log link: the ratio is exp of the model-scale difference
  expect_equal(r5$pred_df$ratio, exp(r5$pred_df$diff), tolerance = 1e-10)
  expect_match(r5$plt$labels$y %||% "Ratio, log axis", "log axis")
})
