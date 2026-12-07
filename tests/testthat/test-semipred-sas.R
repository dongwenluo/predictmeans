test_that("semipred() curves and differences of a semireg fit equal SAS PROC MIXED refitted from the design columns", {
  skip_on_cran()
  # dev/sas/semireg-reference.sas, model 1 (run by the maintainer in SAS OnDemand, 2026-12-07; values printed at
  # full precision, tests/testthat/_data/sas/semireg-gauss-proc-mixed.csv): the same mixed model (fixed columns,
  # one iid random-coefficient block per smooth, random intercept of id) fitted by REML. The curves and their
  # SEs are conditional on the variance estimates (unconditional = FALSE), as SAS's ESTIMATE statements.
  sas <- read.csv(test_path("_data", "sas", "semireg-gauss-proc-mixed.csv"))
  set.seed(812)
  dg <- data.frame(x = runif(240, -2, 2), A = gl(2, 120, labels = c("a", "b")), id = gl(12, 20))
  dg$y <- sin(dg$x) * (dg$A == "b") + 0.3 * dg$x + rnorm(12, 0, 0.3)[dg$id] + rnorm(240, sd = 0.3)
  fg <- suppressMessages(semireg(y ~ s(x, by = A, bs = "os", k = 6) + (1 | id), data = dg))
  vc <- as.data.frame(lme4::VarCorr(fg$semer))
  v <- setNames(vc$vcov, vc$grp)
  expect_equal(unname(v[c("s_x_Aa", "s_x_Ab", "id", "Residual")]), sas$estimate[1:4], tolerance = 1e-4)
  pr <- suppressWarnings(semipred(fg, "A", "x", at = c(-1, 0, 1), unconditional = FALSE))$pred_df
  pr <- pr[order(pr$A, pr$x), ]
  expect_equal(pr$y, sas$estimate[5:10], tolerance = 1e-4)
  expect_equal(pr$SE, sas$std.error[5:10], tolerance = 1e-4)
  d <- suppressWarnings(semipred(fg, "A", "x", at = c(-1, 0, 1), contr = c("b", "a"), unconditional = FALSE))$pred_df
  d <- d[order(d$x), ]
  expect_equal(d[[grep("^y$|diff", names(d))[1]]], sas$estimate[11:13], tolerance = 1e-4)
  expect_equal(d$SE_contr, sas$std.error[11:13], tolerance = 1e-4)
  # Satterthwaite df: SAS frees the smoothing variances, semipred holds them: the df are of the same order
  expect_true(all(abs(log(pr$df / sas$df[5:10])) < 0.5))
})

test_that("semipred() with an empty cell: Poisson curves and the difference on the common cell equal SAS PROC GLIMMIX (Laplace)", {
  skip_on_cran()
  # dev/sas/semireg-reference.sas, model 2 (SAS OnDemand, 2026-12-07; _data/sas/semireg-pois-proc-glimmix.csv):
  # Poisson s(x, A:B) + (1 | id) with no data for the cell a:v, refitted by GLIMMIX METHOD=LAPLACE from the design
  # columns. All three variances are well above 0 (a flat likelihood, as in a first example, gives different
  # stopping points in SAS and lme4). Curves of the observed cells at x = -1, 0, 1 (model scale; the SEs include the
  # smoothing-parameter uncertainty, as GLIMMIX: semipred()'s default for a generalized fit) and a:u - b:u.
  sas <- read.csv(test_path("_data", "sas", "semireg-pois-proc-glimmix.csv"))
  set.seed(1000)
  d2 <- data.frame(x = runif(600, -2, 2), A = gl(2, 300, labels = c("a", "b")),
                   B = factor(sample(c("u", "v"), 600, TRUE)), id = gl(30, 20))
  eta <- 1 + 0.8*sin(1.5*d2$x)*(d2$A == "b") + 0.8*cos(2*d2$x)*(d2$B == "v") + 0.6*sin(d2$x)*(d2$A == "a")*(d2$B == "u")
  d2$y <- rpois(600, exp(eta + rnorm(30, 0, 0.3)[d2$id]))
  d2 <- subset(d2, !(A == "a" & B == "v"))
  f <- suppressWarnings(suppressMessages(semireg(y ~ s(x, A:B, bs = "os", k = 6) + (1 | id), family = poisson,
                                                 data = d2)))
  vc <- as.data.frame(lme4::VarCorr(f$semer))
  v <- setNames(vc$vcov, vc$grp)
  # (agreement here is within 1e-3 (estimates) and 2e-3 (SEs); compared to 2%, the rule for mixed-model references
  # in CLAUDE.md, as lme4 versions move the Laplace fit)
  expect_equal(unname(v[c("s_x_A_B", "s_x", "id")]), sas$estimate[1:3], tolerance = 0.02)
  cur <- suppressWarnings(semipred(f, "A:B", "x", at = c(-1, 0, 1)))$means
  cell <- paste(cur$A, cur$B)
  ok <- cell != "a v"
  cur <- cur[ok, ]
  cur <- cur[order(paste(cur$A, cur$B), cur$x), ]
  expect_equal(cur$estimate, sas$estimate[4:12], tolerance = 0.02)
  expect_equal(cur$std.error, sas$std.error[4:12], tolerance = 0.02)
  # a - b on the common cell B = u: the two cells a:u and b:u (the marginal curves of A would average other cells)
  r <- suppressWarnings(semipred(f, "A:B", "x", at = c(-1, 0, 1), contr = c("a:u", "b:u")))
  expect_equal(r$pairs$estimate, sas$estimate[13:15], tolerance = 0.02)
  expect_equal(r$pairs$std.error, sas$std.error[13:15], tolerance = 0.02)
  # the marginal curves of A with s(x, A:B) (no separate B effect): each level averages its own observed cells, so
  # a - b is a:u - mean(b:u, b:v) on the model scale (the rule of ?semipred, vignette("smooth"))
  rA <- suppressWarnings(semipred(f, "A", "x", at = c(-1, 0, 1), contr = c("a", "b")))
  cur0 <- suppressWarnings(semipred(f, "A:B", "x", at = c(-1, 0, 1)))$means
  cu <- function(l) cur0$estimate[paste(cur0$A, cur0$B) == l]
  expect_equal(rA$pairs$estimate, cu("a u") - (cu("b u") + cu("b v"))/2, tolerance = 1e-8)
})
