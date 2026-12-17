test_that("factors not in modelterm (incl. 'by' factors) are averaged in both parts", {
  skip_on_cran()
  skip_if_not_installed("HRW")
  data("WarsawApts", package = "HRW", envir = environment())
  W <- WarsawApts
  W$district <- factor(W$district)
  sm <- suppressWarnings(semireg(areaPerMzloty ~ s(construction.date, by = district, bs = "os", k = 15),
                                 data = W))
  overall <- semipred(sm, covariate = "construction.date")$pred_df
  by_district <- semipred(sm, "district", "construction.date")$pred_df
  avg <- aggregate(by_district$areaPerMzloty, list(cd = by_district$construction.date), mean)
  expect_equal(overall$construction.date, avg$cd)
  expect_equal(overall$areaPerMzloty, avg$x, tolerance = 1e-10)
})

test_that("a matrix covariateV gives one prediction per point for a 2-D smooth", {
  set.seed(3)
  s2 <- data.frame(u = runif(200), v = runif(200))
  s2$w <- sin(3*s2$u) + cos(3*s2$v) + rnorm(200, sd = 0.2)
  sm <- semireg(w ~ s(u, v, bs = "ztps", k = 6), data = s2)
  pts <- cbind(u = c(0.2, 0.5, 0.8), v = c(0.3, 0.5, 0.7))
  p <- semipred(sm, covariate = c("u", "v"), at = pts)$pred_df
  expect_equal(nrow(p), 3)
  expect_equal(as.matrix(p[c("u", "v")]), pts, ignore_attr = TRUE, tolerance = 1e-12)
  expect_true(all(p$LL < p$w & p$w < p$UL))
})

test_that("a numeric variable that is not in the prediction (here the grouping id) doesn't stop semipred()", {
  set.seed(7)
  d <- data.frame(u = runif(150, 2, 8), id = rep(1:15, each = 10))
  d$y <- sin(d$u) + rnorm(15, sd = 0.5)[d$id] + rnorm(150, sd = 0.3)
  fit <- suppressMessages(semireg(y ~ s(u, bs = "os") + (1 | id), data = d))
  p <- semipred(fit, covariate = "u")$pred_df
  expect_true(all(is.finite(p$y)) && all(p$LL < p$y & p$y < p$UL))
})

test_that("anova() of a semireg fit tests each smooth by refitting without it (copper)", {
  skip_on_cran()
  data(copper)
  full <- suppressWarnings(semireg(log(grade) ~ s(zcoord, bs = "os") + s(xcoord, ycoord, bs = "ztps", k = 6),
    data = copper))
  expect_s4_class(full$semer, "semerMod")
  a <- anova(full)
  expect_equal(a$smooth$term, c("s_zcoord", "s_xcoord_ycoord"))
  # dropping grp_geo must equal fitting with the grp_z smooth only (REML, same fixed effects)
  only_z <- suppressWarnings(semireg(log(grade) ~ s(zcoord, bs = "os") + xcoord + ycoord, data = copper))
  expect_equal(a$smooth$logLik.without[a$smooth$term == "s_xcoord_ycoord"], as.numeric(logLik(only_z$semer)),
               tolerance = 1e-6)
  r <- a$smooth[a$smooth$term == "s_xcoord_ycoord", ]
  expect_equal(r$LRT, 2*(as.numeric(logLik(full$semer)) - as.numeric(logLik(only_z$semer))), tolerance = 1e-6)
  expect_equal(r$p.value, 0.5*pchisq(r$LRT, 1, lower.tail = FALSE))
  expect_true(all(c("xcoord", "ycoord", "zcoord") %in% rownames(a$fixed)))
})

test_that("predictmeans() on a semireg fit: means with the smooth, as semipred(); pairs as semipred(contr =)", {
  skip_on_cran()
  skip_if_not_installed("HRW")
  data("WarsawApts", package = "HRW", envir = environment())
  W <- WarsawApts
  W$district <- factor(W$district)
  sm <- suppressWarnings(semireg(areaPerMzloty ~ s(construction.date, by = district, bs = "os", k = 15),
                                 data = W))
  r <- predictmeans(sm, "district", covariate = c(construction.date = 1980), adj = "tukey")
  expect_s3_class(r, "pm_semimeans")
  sp <- semipred(sm, "district", "construction.date", at = 1980)$pred_df
  expect_equal(r$means$estimate, sp$areaPerMzloty, tolerance = 1e-10)
  expect_equal(r$means$std.error, sp$SE, tolerance = 1e-10)
  sc <- semipred(sm, "district", "construction.date", contr = c(2, 1), at = 1980)$pred_df
  expect_equal(r$pairs$estimate[1], -sc$areaPerMzloty, tolerance = 1e-10)
  expect_equal(r$pairs$std.error[1], sc$SE_contr, tolerance = 1e-10)
  expect_equal(unname(sqrt(diag(vcov(r)))), r$means$std.error)
  # default: covariates at their means
  r0 <- predictmeans(sm, "district")
  sp0 <- semipred(sm, "district", "construction.date", at = mean(W$construction.date))$pred_df
  expect_equal(r0$means$estimate, sp0$areaPerMzloty, tolerance = 1e-8)
})

test_that("semipred(): two-sided t limits with Satterthwaite df; simultaneous bands are wider, repeat, and keep the user's RNG", {
  skip_on_cran()
  skip_if_not_installed("HRW")
  data("WarsawApts", package = "HRW", envir = environment())
  sm <- suppressWarnings(semireg(areaPerMzloty ~ s(construction.date, bs = "os", k = 25), data = WarsawApts))
  p <- semipred(sm, covariate = "construction.date")$pred_df
  expect_true(all(is.finite(p$df) & p$df > 1))
  expect_equal((p$UL - p$areaPerMzloty)/p$SE, qt(0.975, p$df), tolerance = 1e-10)
  set.seed(9); u1 <- runif(1); set.seed(9)
  s <- semipred(sm, covariate = "construction.date", band = "simultaneous")$pred_df
  expect_identical(runif(1), u1)
  expect_equal(s$df, p$df)
  crit <- (s$UL - s$areaPerMzloty)/s$SE
  # one probability for all points, each point at the t quantile of its df
  expect_lt(diff(range(pt(crit, s$df))), 1e-10)
  expect_true(all(crit > qt(0.975, s$df)))
  expect_true(all(crit < qt(1 - 0.05/(2*nrow(s)), s$df)))      # below the Bonferroni bound
  s2 <- semipred(sm, covariate = "construction.date", band = "simultaneous")$pred_df
  expect_identical(s$UL, s2$UL)
})

test_that("semipred(contr = ): the difference of two curves as covariatemeans(contr = ); GLMMs on both scales", {
  skip_on_cran()
  skip_if_not_installed("HRW")
  data("WarsawApts", package = "HRW", envir = environment())
  W <- WarsawApts
  W$district <- factor(W$district)
  sm <- suppressWarnings(semireg(areaPerMzloty ~ s(construction.date, by = district, bs = "os", k = 15),
                                 data = W))
  # a linear model: the 1.x columns and the indicators; level names in contr
  r <- semipred(sm, "district", "construction.date", contr = c("Srodmiescie", "Mokotow"))$pred_df
  lv <- levels(W$district)
  r2 <- semipred(sm, "district", "construction.date", contr = match(c("Srodmiescie", "Mokotow"), lv))$pred_df
  expect_equal(r, r2)
  expect_equal(r$UL - r$areaPerMzloty, qt(0.975, r$df)*r$SE_contr, tolerance = 1e-10)
  expect_equal(r$includes0, r$LL <= 0 & r$UL >= 0)
  expect_equal(r$significant, !r$includes0)
  m <- semipred(sm, "district", "construction.date")$pred_df
  expect_equal(r$areaPerMzloty, m$areaPerMzloty[m$district == "Srodmiescie"] - m$areaPerMzloty[m$district == "Mokotow"],
               tolerance = 1e-8)
  rs <- semipred(sm, "district", "construction.date", contr = c("Srodmiescie", "Mokotow"),
                 band = "simultaneous")$pred_df
  expect_true(all(rs$UL - rs$LL > r$UL - r$LL))
  expect_lte(sum(rs$significant), sum(r$significant))
  sg <- attr(rs, "significant")
  expect_equal(nrow(sg), sum(rle(rs$significant)$values))
  expect_output(print(semipred(sm, "district", "construction.date", contr = c(2, 1))), "pointwise limits")
  # a Poisson model: link-scale difference, ratio, and the response-scale difference by the delta method
  set.seed(3)
  n <- 300
  d <- data.frame(x = runif(n, 0, 3), g = gl(2, n/2, labels = c("a", "b")))
  d$y <- rpois(n, exp(0.5 + sin(d$x) + 0.5*(d$g == "b")*d$x/3))
  sp <- suppressWarnings(semireg(y ~ s(x, by = g, bs = "os", k = 8), data = d,
                                 family = poisson))
  rg <- semipred(sp, "g", "x", contr = c("b", "a"))
  p <- rg$pred_df
  m <- semipred(sp, "g", "x")$pred_df
  ma <- m$y[m$g == "a"]; mb <- m$y[m$g == "b"]
  expect_equal(p$response.diff, mb - ma, tolerance = 1e-8)
  expect_equal(p$ratio, mb/ma, tolerance = 1e-8)
  expect_equal(p$diff, log(mb/ma), tolerance = 1e-8)
  expect_equal(p$ratio.UL, exp(p$diff + qnorm(0.975)*p$ses), tolerance = 1e-8)
  expect_equal(p$ratio.includes1, p$includes0)
  expect_equal(p$SE_contr, p$ses)
  # the delta-method SE of a difference of two means: between |SE_b - SE_a| and SE_b + SE_a
  sa <- m$SE_mu[m$g == "a"]; sb <- m$SE_mu[m$g == "b"]
  expect_true(all(p$response.ses <= sa + sb + 1e-8 & p$response.ses >= abs(sb - sa) - 1e-8))
  expect_match(rg$plt$labels$y, "Ratio")
  rr <- semipred(sp, "g", "x", contr = c("b", "a"), contr_scale = "response")
  expect_match(rr$plt$labels$y, "response scale")
  expect_equal(rr$pred_df, p, ignore_attr = TRUE)
})

test_that("the covariance behind semipred()'s bands is that of the fitted model, for every family", {
  skip_on_cran()
  # sigma^2 CovMat is the covariance of (fixed, random - their true values)
  # given the variance parameters: its fixed-effect block must equal the
  # model's own vcov() (lme4's, from the penalised least squares fit)
  set.seed(3)
  n <- 400
  d <- data.frame(x = runif(n, 0, 3), g = gl(2, n/2, labels = c("a", "b")), id = gl(20, 1, n))
  eta <- 0.3*sin(2*d$x) + 0.5*(d$g == "b")*d$x/3 + rnorm(20, 0, 0.3)[d$id]
  d$yn <- eta + rnorm(n, 0, 0.5)
  d$yp <- rpois(n, exp(0.5 + eta))
  d$yb <- rbinom(n, 1, plogis(-1.5 + 2*eta))
  q <- function(e) suppressWarnings(suppressMessages(e))
  fits <- list(
    gaussian = q(semireg(yn ~ s(x, by = g, bs = "os", k = 8) + (1 | id), data = d)),
    poisson = q(semireg(yp ~ s(x, by = g, bs = "os", k = 8) + (1 | id), data = d,
                        family = poisson)),
    # a 0/1 response: before 2.0 the weights were the constant 3/pi^2 and the SEs 15-25% too small
    binary = q(semireg(yb ~ s(x, by = g, bs = "os", k = 8) + (1 | id), data = d,
                       family = binomial)))
  for (nm in names(fits)) {
    sm <- fits[[nm]]
    p <- length(lme4::fixef(sm$semer))
    V <- as.matrix(sigma(sm$semer)^2 * sm$CovMat[1:p, 1:p])
    Vm <- if (lme4::isGLMM(sm$semer)) q(as.matrix(vcov(sm$semer, use.hessian = FALSE))) else as.matrix(vcov(sm$semer))
    expect_equal(unname(V), unname(Vm), tolerance = 1e-4, label = nm)
    # the SE of the difference of two curves: (D_a - D_b) V (D_a - D_b)' with that covariance,
    # not a combination of the two curves' own SEs
    xv <- c(0.5, 1.5, 2.5)
    des <- predictmeans:::pm_semi_design(sm, "g", "x", xv, NULL, sm$data)
    D <- as.matrix(des$D_mx)
    lev <- des$pred_df$g
    L <- D[lev == "b", , drop = FALSE] - D[lev == "a", , drop = FALSE]
    r <- q(semipred(sm, "g", "x", contr = c("b", "a"), at = c(0.5, 1.5, 2.5)))$pred_df
    se <- sqrt(diag(L %*% as.matrix(sigma(sm$semer)^2 * des$sm_Cov) %*% t(L)))
    expect_equal(r$SE_contr, unname(se), tolerance = 1e-8, label = nm)
    m <- q(semipred(sm, "g", "x", at = c(0.5, 1.5, 2.5)))$pred_df
    sa <- sqrt(diag(D[lev == "a", ] %*% as.matrix(sigma(sm$semer)^2 * des$sm_Cov) %*% t(D[lev == "a", ])))
    sb <- sqrt(diag(D[lev == "b", ] %*% as.matrix(sigma(sm$semer)^2 * des$sm_Cov) %*% t(D[lev == "b", ])))
    expect_true(all(se <= sa + sb & se >= abs(sa - sb)), label = nm)
  }
})

test_that("semipred(): generalized models back-transform the limits, as predictmeans(); band = as covariatemeans()", {
  set.seed(3)
  n <- 300
  d <- data.frame(x = runif(n, 0, 3), g = gl(2, n/2, labels = c("a", "b")))
  d$y <- rpois(n, exp(0.5 + sin(d$x) + 0.5*(d$g == "b")*d$x/3))
  sp <- suppressWarnings(semireg(y ~ s(x, by = g, bs = "os", k = 8), data = d,
                                 family = poisson))
  m <- semipred(sp, "g", "x", at = 1.5)$pred_df
  pm <- suppressMessages(predictmeans(sp, "g", covariate = c(x = 1.5)))$means
  expect_equal(m$y, pm$response, tolerance = 1e-8)
  expect_equal(m$SE_mu, pm$response.std.error, tolerance = 1e-8)
  expect_equal(m$LL, pm$response.conf.low, tolerance = 1e-6)
  expect_equal(m$UL, pm$response.conf.high, tolerance = 1e-6)
  # limits are exp of the link-scale limits: positive, and not symmetric about the mean
  expect_true(all(m$LL > 0) && all(m$UL - m$y > m$y - m$LL))
  # the 1.x names stop with their 2.0 spelling
  expect_error(semipred(sp, "g", "x", simultaneous = TRUE), "use band = \"simultaneous\"", fixed = TRUE)
  expect_error(semipred(sp, "g", "x", covariateV = 1), "use at = 1", fixed = TRUE)
  expect_error(semipred(sp, "g", "x", prt = TRUE), "'prt' was removed", fixed = TRUE)
  expect_error(semipred(sp, "g", "x", trellis = FALSE), "use plot_args = list(trellis", fixed = TRUE)
  expect_error(semipred(semireg = sp, "g", "x"), "use model = sp", fixed = TRUE)
  expect_error(semipred(sp, "g", "x", level = 0.1), "use conf_level = 0.9", fixed = TRUE)
})

test_that("semipred(contr = ) with two covariates: the difference of two surfaces from the contrast", {
  set.seed(3)
  s2 <- data.frame(u = runif(200), v = runif(200), g = gl(2, 100, labels = c("a", "b")))
  s2$w <- sin(3*s2$u) + cos(3*s2$v) + 0.4*(s2$g == "b") + rnorm(200, sd = 0.2)
  sm <- semireg(w ~ s(u, v, bs = "ztps", k = 6) + g, data = s2)
  pts <- cbind(u = c(0.2, 0.5, 0.8), v = c(0.3, 0.5, 0.7))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  r <- semipred(sm, "g", c("u", "v"), contr = c("b", "a"), at = pts)$pred_df
  # the surfaces differ by the g effect only: the same difference and SE at every point
  b <- lme4::fixef(sm$semer)[["gb"]]
  se <- sqrt(vcov(sm$semer)["gb", "gb"])
  expect_equal(r$w, rep(b, 3), tolerance = 1e-6)
  expect_equal(r$SE_contr, rep(se, 3), tolerance = 1e-4)
  expect_equal(r$UL - r$w, qt(0.975, r$df)*r$SE_contr, tolerance = 1e-8)
  # a difference of fixed effects only, the smoothing variance held at its
  # estimate (the default): the residual is the only variance left, df n - p;
  # with nothing held, lmer's Satterthwaite df of that coefficient
  expect_equal(r$df, rep(200 - 4, 3), tolerance = 1e-3)
  L <- matrix(as.numeric(names(lme4::fixef(sm$semer)) == "gb"), 1)
  expect_equal(pm_sr_satt_ddf(sm, L, 1:4, hold = character(0)), unname(pm_satt_ddf(L, pm_satt_parts(sm$semer))),
               tolerance = 1e-4)
  expect_equal(r$includes0, r$LL <= 0 & r$UL >= 0)
  expect_equal(r$significant, !r$includes0)
})

test_that("semipred(deriv = ): slopes and curvatures equal the exact derivatives of the O'Sullivan basis", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(x = runif(150, 0, 10))
  d$y <- sin(d$x/1.5) + rnorm(150, 0, 0.3)
  kn <- stats::quantile(unique(d$x), seq(0, 1, length = 12)[-c(1, 12)])
  rg <- c(1.01*min(d$x) - 0.01*max(d$x), 1.01*max(d$x) - 0.01*min(d$x))
  g <- suppressWarnings(semireg(y ~ s(x, bs = "os", xt = list(knots = kn, range = rg)), data = d))
  xs <- seq(0.5, 9.5, by = 0.5)
  # (the design of a formula smooth is the basis times a fixed matrix Tm: the
  # reparameterisation of the formula interface)
  Z0 <- ZOSull(d$x, intKnots = kn, range.x = rg)
  Tm <- solve(crossprod(Z0), crossprod(Z0, as.matrix(lme4::getME(g$semer, "Z"))))
  expect_equal(Z0 %*% Tm, as.matrix(lme4::getME(g$semer, "Z")), ignore_attr = TRUE, tolerance = 1e-8)
  for (dv in 1:2) {
    p <- semipred(g, covariate = "x", at = xs, deriv = dv)$pred_df
    Zd <- ZOSull(xs, intKnots = kn, range.x = rg, drv = dv) %*% Tm
    L <- cbind(0, if (dv == 1) 1 else 0, Zd)
    expect_equal(p$y, as.numeric(L %*% c(lme4::fixef(g$semer), g$u_lst[[1]])), tolerance = 1e-6)
    idx <- seq_len(ncol(L))
    expect_equal(p$SE, sigma(g$semer)*sqrt(rowSums((L %*% as.matrix(g$CovMat[idx, idx])) * L)), tolerance = 1e-6)
    expect_equal(p$UL - p$y, qt(0.975, p$df)*p$SE, tolerance = 1e-8)
    expect_equal(p$significant, !(p$LL <= 0 & p$UL >= 0))
  }
  # the default knots of bs = "os" (k = 10) are those given above: the same slopes
  f <- suppressWarnings(semireg(y ~ s(x, bs = "os", k = 10), data = d))
  pf <- semipred(f, covariate = "x", at = xs, deriv = 1)$pred_df
  pg <- semipred(g, covariate = "x", at = xs, deriv = 1)$pred_df
  expect_equal(pf$y, pg$y, tolerance = 1e-5)
  expect_equal(pf$SE, pg$SE, tolerance = 1e-5)
  # the ranges where the slope differs from 0 (true slope cos(x/1.5)/1.5: > 0 below 2.36, < 0 to 7.07)
  sig <- attr(semipred(f, covariate = "x", deriv = 1)$pred_df, "significant")
  expect_equal(sig$direction, c("> 0", "< 0", "> 0"))
  expect_true(sig$to[1] < 2.36 && sig$from[2] > 2.36 && sig$to[2] < 7.07 && sig$from[3] > 7.07)
  expect_output(print(semipred(f, covariate = "x", deriv = 1)), "Slope differs from 0 \\(pointwise limits\\) for x")
  expect_error(semipred(f, covariate = "x", deriv = 3), "0, 1 or 2")
  expect_error(semipred(f, covariate = "x", deriv = 1, trans = exp), "model scale")
})

test_that("semipred(deriv = , contr = ): the difference of two slopes; generalized fits on the link scale", {
  skip_on_cran()
  set.seed(11)
  sp <- expand.grid(t = 0:10, A = factor(c("a1", "a2", "a3")), Block = factor(1:6))
  sp$y <- 2 + sin(sp$t/2) + 0.08*(sp$A == "a2")*sp$t + rnorm(6, 0, 0.5)[sp$Block] + rnorm(nrow(sp), 0, 0.3)
  f <- suppressWarnings(semireg(y ~ s(t, by = A, bs = "os", k = 6) + (1 | Block), data = sp))
  a <- semipred(f, "A", "t", deriv = 1)$pred_df
  r <- semipred(f, "A", "t", deriv = 1, contr = c("a2", "a1"))$pred_df
  expect_equal(r$y, a$y[a$A == "a2"] - a$y[a$A == "a1"], tolerance = 1e-10)
  expect_equal(r$UL - r$y, qt(0.975, r$df)*r$SE_contr, tolerance = 1e-8)
  expect_output(print(semipred(f, "A", "t", deriv = 1, contr = c("a2", "a1"))), "Difference a2 - a1 of the slopes")
  # a GLMM: slopes of the linear predictor, no back-transformation
  sp$cnt <- rpois(nrow(sp), exp(1 + sin(sp$t/2)/2))
  g <- suppressWarnings(semireg(cnt ~ s(t, by = A, bs = "os", k = 6) + (1 | Block), family = poisson, data = sp))
  gp <- semipred(g, "A", "t", deriv = 1)$pred_df
  expect_null(gp$SE_mu)
  eta <- function(v) {
    des <- pm_semi_design(g, "A", "t", v, NULL, g$data)
    as.numeric(as.matrix(des$D_mx) %*% des$beta_u)
  }
  tt <- unique(gp$t)
  expect_equal(gp$cnt, (eta(tt + 1e-4) - eta(tt - 1e-4))/2e-4, tolerance = 1e-5)
})

test_that("plot_args sets the colours: band under its line, reference line, bars where a difference is clear", {
  skip_on_cran()
  data(Dialyzer, package = "nlme", envir = environment())
  fm <- suppressMessages(semireg(rate ~ s(pressure, by = QB, bs = "os", k = 4) + (pressure | Subject),
                                 data = Dialyzer))
  geoms <- function(p) vapply(p$layers, function(l) class(l$geom)[1], "")
  p1 <- semipred(fm, "QB", "pressure", plot_args = list(palette = c("black", "grey50")))$plt
  g <- geoms(p1)
  expect_lt(match("GeomRibbon", g), match("GeomLine", g))         # the band first, the line on top
  b <- ggplot2::ggplot_build(p1)
  expect_setequal(unique(b$data[[match("GeomLine", g)]]$colour), c("black", "grey50"))
  pc <- semipred(fm, "QB", "pressure", contr = c("300", "200"),
                 plot_args = list(diff_line = "navy", ref = "orange"))$plt
  gc <- geoms(pc)
  expect_identical(pc$layers[[match("GeomLine", gc)]]$aes_params$colour, "navy")
  expect_identical(pc$layers[[match("GeomHline", gc)]]$aes_params$colour, "orange")
  expect_true("GeomRug" %in% gc)                               # 300 and 200 differ at high pressure
  expect_error(semipred(fm, "QB", "pressure", plot_args = list(colour = "red")), "can hold")
})

test_that("generalized fits: SE on the link scale next to SE_mu, the limits h(eta -+ crit SE)", {
  set.seed(5)
  d <- data.frame(x = runif(200, 0, 10))
  d$y <- rbinom(200, 1, plogis(-1 + sin(d$x / 2)))
  f <- suppressMessages(semireg(y ~ s(x, bs = "os", k = 8), family = binomial, data = d))
  p <- semipred(f, "x", "x")$pred_df
  expect_true(all(c("SE", "SE_mu") %in% names(p)))
  expect_equal(p$LL, plogis(qlogis(p$y) - qnorm(0.975) * p$SE), tolerance = 1e-10)
  expect_equal(p$SE_mu, p$y * (1 - p$y) * p$SE, tolerance = 1e-10)
})

test_that("CovMat of a Gamma semireg() fit is relative to sigma^2 (no double scaling)", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(2291)
  d <- data.frame(x = runif(200), g = gl(20, 10))
  d$y <- rgamma(200, shape = 2, rate = 2/exp(1 + sin(2 * pi * d$x) + rnorm(20, sd = 0.3)[d$g]))
  fit <- semireg(y ~ s(x, bs = "os") + (1 | g), data = d, family = Gamma(link = "log"))
  s2 <- sigma(fit$semer)^2
  # the fixed-effect block of CovMat times sigma^2 is lme4's covariance
  # conditional on the variance parameters, (RX'RX)^-1: lme4's working weights
  # already hold 1/sigma^2 (vcov(use.hessian = FALSE) multiplies by sigma^2
  # again, and lme4 warns that it disagrees with the Hessian)
  expect_equal(as.matrix(fit$CovMat)[1:2, 1:2] * s2, chol2inv(lme4::getME(fit$semer, "RX")),
               ignore_attr = TRUE, tolerance = 1e-6)
  # and close to vcov() from the Hessian (which also allows for the
  # uncertainty of the variance parameters)
  expect_equal(diag(as.matrix(fit$CovMat))[1:2] * s2, diag(as.matrix(vcov(fit$semer))),
               ignore_attr = TRUE, tolerance = 0.1)
  # the same model with the glmmTMB engine: covariances agree to the
  # difference of the two fits (they disagreed by a factor sigma^2 = 0.48)
  ft <- semireg_tmb(y ~ s(x, bs = "os") + (1 | g), data = d, family = Gamma(link = "log"))
  expect_equal(diag(as.matrix(fit$CovMat))[1:2] * s2, diag(as.matrix(ft$CovMat))[1:2] * sigma(ft$semer)^2,
               tolerance = 0.15)
})

test_that("ZOSull() gives a matrix for one value, and O'Sullivan predictions outside the basis range stop", {
  Z1 <- ZOSull(0.5, intKnots = c(0.25, 0.5, 0.75), range.x = c(0, 1))
  expect_equal(dim(Z1), c(1L, 5L))
  Z <- ZOSull(c(0.2, 0.5), intKnots = c(0.25, 0.5, 0.75), range.x = c(0, 1))
  expect_equal(Z1[1, ], Z[2, ])
  set.seed(5530)
  d <- data.frame(x = runif(80))
  d$y <- sin(2 * pi * d$x) + rnorm(80, sd = 0.3)
  f <- semireg(y ~ s(x, bs = "os"), data = d)
  expect_equal(nrow(semipred(f, covariate = "x", at = list(x = 0.5))$pred_df), 1)
  # outside the basis the B-splines are 0: before 2.0.0 the curve silently fell back to its linear part
  expect_snapshot(semipred(f, covariate = "x", at = list(x = 1.2)), error = TRUE)
})

test_that("the unconditional correction is computed once per fit (fit$cache) and gives the same curves", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(2291)
  d <- data.frame(x = runif(200), g = gl(20, 10))
  d$y <- rpois(200, exp(1 + sin(2 * pi * d$x) + rnorm(20, sd = 0.3)[d$g]))
  for (eng in c("lme4", "glmmTMB")) {
    fit <- if (eng == "lme4") semireg(y ~ s(x, bs = "os") + (1 | g), data = d, family = poisson) else
      semireg_tmb(y ~ s(x, bs = "os") + (1 | g), data = d, family = poisson)
    expect_true(is.environment(fit$cache))
    n <- 0
    real <- predictmeans:::pm_sr_uncond
    a <- with_mocked_bindings(semipred(fit, covariate = "x", unconditional = TRUE),
                              pm_sr_uncond = function(s) { n <<- n + 1; real(s) },
                              .package = "predictmeans")
    b <- with_mocked_bindings(semipred(fit, covariate = "x", unconditional = TRUE),
                              pm_sr_uncond = function(s) { n <<- n + 1; real(s) },
                              .package = "predictmeans")
    expect_identical(n, 1, label = eng)
    expect_identical(a$pred_df, b$pred_df)
    # a fit without a cache (made before 2.0.0) gives the same result
    old <- fit
    old$cache <- NULL
    expect_equal(semipred(old, covariate = "x", unconditional = TRUE)$pred_df, a$pred_df)
  }
})

test_that("semipred(contr = ): the max-|t| test of equal curves; one back-transformation with covariatemeans()", {
  skip_on_cran()
  set.seed(4421)
  d <- data.frame(x = rep(seq(0, 1, length = 30), 2), g = factor(rep(c("a", "b"), each = 30)))
  d$y <- sin(3 * d$x) + 0.6 * (d$g == "b") * d$x + rnorm(60, sd = 0.15)
  fl <- semireg(y ~ s(x, by = g, bs = "os", k = 6), data = d)
  r <- semipred(fl, "g", "x", contr = c("b", "a"), band = "simultaneous")
  tst <- r$settings$test
  expect_named(tst, c("statistic", "method", "points", "p.value"))
  expect_equal(tst$statistic, max(abs(r$pairs$statistic)))
  # the p-value is the smallest level at which the simultaneous band leaves out 0
  expect_equal(tst$p.value, min(r$pairs$p.adj))
  expect_lt(tst$p.value, 0.01)
  d$y0 <- sin(3 * d$x) + rnorm(60, sd = 0.15)
  f0 <- semireg(y0 ~ s(x, by = g, bs = "os", k = 6), data = d)
  expect_gt(semipred(f0, "g", "x", contr = c("b", "a"))$settings$test$p.value, 0.05)
  expect_match(paste(capture.output(print(r)), collapse = " "), "Curves equal: max |t|", fixed = TRUE)

  # a response transformed in the formula is back-transformed as covariatemeans() does
  d$z <- exp(1 + sin(3 * d$x) + rnorm(60, sd = 0.15))
  flog <- semireg(log(z) ~ s(x, by = g, bs = "os", k = 6), data = d)
  s1 <- semipred(flog, "g", "x")
  expect_equal(s1$means$response, exp(s1$means$estimate))
  expect_equal(s1$means$response, semipred(flog, "g", "x", trans = exp)$means$response)
  expect_null(semipred(flog, "g", "x", trans = I)$means$response)
  # bias_adjust: the residual variance only (the smooths are the curve, not variation)
  s3 <- semipred(flog, "g", "x", bias_adjust = TRUE)
  expect_equal(s3$means$response, s1$means$response * exp(sigma(flog$semer)^2 / 2))
  expect_match(s3$settings$back_transform$estimate, "bias adjusted")
})

test_that("semipred(at = ): named columns are matched by name; a data frame works (review-semireg-2 D)", {
  set.seed(5)
  d <- data.frame(u = runif(100), v = runif(100))
  d$y <- sin(3*d$u) + d$v^2 + rnorm(100, sd = 0.2)
  f <- suppressMessages(semireg(y ~ s(u, v, bs = "ztps", k = 5), data = d))
  ref <- semipred(f, covariate = c("u", "v"), at = cbind(u = 0.8, v = 0.2))$means
  # (before: cbind(v = .2, u = .8) predicted at u = .2, v = .8)
  expect_equal(semipred(f, covariate = c("u", "v"), at = cbind(v = 0.2, u = 0.8))$means, ref)
  expect_equal(semipred(f, covariate = c("u", "v"), at = data.frame(v = 0.2, u = 0.8))$means, ref)
  expect_equal(semipred(f, covariate = c("u", "v"), at = matrix(c(0.8, 0.2), 1))$means, ref)   # unnamed: in order
  expect_error(semipred(f, covariate = c("u", "v"), at = cbind(u = 0.8, w = 0.2)), "not matched: v, w")
  expect_error(semipred(f, covariate = c("u", "v"), at = cbind(u = 0.8, u = 0.2)), "repeated: u")
  expect_error(semipred(f, covariate = "u", at = matrix(1:4/5, 2)), "one column")
  f1 <- suppressMessages(semireg(y ~ s(u) + v, data = d))
  expect_equal(semipred(f1, covariate = "u", at = data.frame(u = c(0.2, 0.5)))$means,
               semipred(f1, covariate = "u", at = c(0.2, 0.5))$means)
})

test_that("boundary: the test of equal surfaces, the band and every table use the points inside (review-semireg-2 E)", {
  skip_on_cran()
  set.seed(7)
  d <- expand.grid(u = seq(0, 1, length = 12), v = seq(0, 1, length = 12), g = factor(c("a", "b")))
  # the surfaces differ only where u > 0.7
  d$y <- sin(2*d$u) + d$v + (d$g == "b") * 3 * pmax(d$u - 0.7, 0) + rnorm(nrow(d), sd = 0.1)
  f <- suppressMessages(semireg(y ~ g + s(u, v, by = g, bs = "ztps", k = 6), data = d))
  pts <- cbind(u = c(0.2, 0.4, 0.9, 0.95), v = c(0.3, 0.6, 0.4, 0.7))
  poly <- cbind(u = c(0, 0.5, 0.5, 0), v = c(0, 0, 1, 1))              # keeps the first two points
  set.seed(1); wb <- semipred(f, "g", c("u", "v"), at = pts, contr = c("b", "a"), boundary = poly)
  set.seed(1); wi <- semipred(f, "g", c("u", "v"), at = pts[1:2, ], contr = c("b", "a"))
  expect_equal(nrow(wb$pairs), 2)
  expect_equal(nrow(as.data.frame(wb)), 2)                                 # pred_df: the same points (before: 4)
  expect_equal(wb$settings$test$points, 2)
  expect_equal(wb$settings$test$p.value, wi$settings$test$p.value)        # (before: the test used all 4)
  expect_equal(wb$pairs[, c("estimate", "std.error")], wi$pairs[, c("estimate", "std.error")])
  set.seed(1); mb <- semipred(f, "g", c("u", "v"), at = pts, boundary = poly, band = "simultaneous")
  set.seed(1); mi <- semipred(f, "g", c("u", "v"), at = pts[1:2, ], band = "simultaneous")
  expect_equal(mb$means, mi$means)
  expect_error(semipred(f, "g", c("u", "v"), at = pts[3:4, ], boundary = poly), "No prediction point is inside")
})

test_that("settings and advice say what fell back: correction, Satterthwaite df (review-semireg-2 G)", {
  skip_on_cran()
  set.seed(1)
  n <- 120
  d <- data.frame(x = runif(n, 0, 3), g = factor(rep(1:12, length.out = n)))
  d$cnt <- rpois(n, exp(0.3 + sin(d$x)/2)); d$y <- sin(d$x) + rnorm(12)[d$g]*0.3 + rnorm(n, sd = 0.3)
  fp <- semireg(cnt ~ s(x) + (1 | g), data = d, family = poisson())
  r0 <- semipred(fp, covariate = "x", at = c(0.5, 1.5))
  expect_true(r0$settings$unconditional)
  expect_null(r0$settings$fallback)
  # a fit whose correction cannot be computed (no deviance builder): before, the settings said "unconditional"
  fp2 <- fp; fp2$devfun0 <- NULL; fp2$cache <- new.env()
  expect_silent(r <- semipred(fp2, covariate = "x", at = c(0.5, 1.5), unconditional = TRUE))   # said once, below
  expect_false(r$settings$unconditional)
  expect_match(r$settings$vcov, "not available")
  expect_true("inference_fallback" %in% advice(r)$id)
  expect_match(r$settings$fallback, "(unconditional = TRUE)", fixed = TRUE)
  # the default for a GLMM, not asked for: said so, not "unconditional = TRUE"
  rd <- semipred(fp2, covariate = "x", at = c(0.5, 1.5))
  expect_match(rd$settings$fallback, "the default for generalized fits", fixed = TRUE)
  expect_match(rd$settings$vcov, "the default for generalized fits", fixed = TRUE)
  expect_equal(r$means$std.error, semipred(fp, covariate = "x", at = c(0.5, 1.5), unconditional = FALSE)$means$std.error)
  # Satterthwaite not available at one point: normal there, said in the label and the advice
  fg <- semireg(y ~ s(x) + (1 | g), data = d)
  testthat::local_mocked_bindings(pm_sr_satt_ddf = function(semireg, L, idx, ...) c(NA, rep(20, nrow(L) - 1)),
                                  .package = "predictmeans")
  rg <- semipred(fg, covariate = "x", at = c(0.5, 1, 1.5))
  expect_identical(rg$means$df, c(Inf, 20, 20))
  expect_match(rg$settings$df_method, "normal at 1 of 3 rows")
  expect_match(advice(rg)$text[advice(rg)$id == "inference_fallback"], "1 of 3 points")
})

test_that("predict.semireg(): semipred()'s estimates and SEs, gam() for a gaussian fit, lpmatrix, offsets", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(2)
  d <- data.frame(x = runif(150), f = gl(3, 50, labels = c("a", "b", "c")), g = gl(15, 10), o = rnorm(150, sd = 0.2))
  d$y <- sin(3 * d$x) + as.numeric(d$f) / 3 + rnorm(15, sd = 0.4)[d$g] + rnorm(150, sd = 0.3)
  d$k <- rpois(150, exp(0.3 + sin(3 * d$x) + as.numeric(d$f) / 5 + rnorm(15, sd = 0.3)[d$g]))
  fit <- semireg(y ~ f + s(x, by = f) + (1 | g), data = d)
  sp <- semipred(fit, "f", "x")
  nd <- sp$pred_df[, c("f", "x")]
  p <- predict(fit, nd, se.fit = TRUE)
  expect_equal(unname(p$fit), sp$pred_df$y, tolerance = 1e-10)
  expect_equal(unname(p$se.fit), sp$pred_df$SE, tolerance = 1e-10)
  expect_false(attr(p, "unconditional"))
  # the same model by mgcv (REML; the random effect left out of the prediction)
  g <- mgcv::gam(y ~ f + s(x, by = f) + s(g, bs = "re"), data = d, method = "REML")
  pg <- predict(g, cbind(nd, g = d$g[1]), se.fit = TRUE, exclude = "s(g)")
  expect_equal(unname(p$fit), as.vector(pg$fit), tolerance = 1e-4)
  expect_equal(unname(p$se.fit), as.vector(pg$se.fit), tolerance = 1e-4)
  expect_length(predict(fit), nrow(d))
  # poisson with an offset in the formula: link and response, the correction by default
  fp <- semireg(k ~ f + s(x) + offset(o) + (1 | g), data = d, family = poisson)
  spp <- semipred(fp, "f", "x")
  ndp <- cbind(spp$pred_df[, c("f", "x")], o = 0)
  pp <- predict(fp, ndp, se.fit = TRUE)
  expect_equal(unname(pp$fit), spp$means$estimate, tolerance = 1e-10)
  expect_equal(unname(pp$se.fit), spp$means$std.error, tolerance = 1e-10)
  expect_true(attr(pp, "unconditional"))
  pr <- predict(fp, ndp, type = "response", se.fit = TRUE)
  expect_equal(pr$fit, exp(pp$fit))
  expect_equal(pr$se.fit, exp(pp$fit) * pp$se.fit)
  expect_equal(predict(fp, transform(ndp, o = 0.5))[1:3], pp$fit[1:3] + 0.5)
  lp <- predict(fp, ndp[1:3, ], type = "lpmatrix")
  expect_equal(as.numeric(lp %*% attr(lp, "coef")) + attr(lp, "offset"), unname(pp$fit[1:3]))
  # one smooth block only, and the stops
  expect_error(predict(fit, nd, sm_term = "s_z"), "must be among the smooth blocks")
  expect_error(predict(fit, data.frame(x = 0.5)), "f")
  # semireg_tmb()
  ft <- semireg_tmb(y ~ f + s(x, by = f) + (1 | g), data = d)
  st <- semipred(ft, "f", "x")
  pt <- predict(ft, st$pred_df[, c("f", "x")], se.fit = TRUE)
  expect_equal(unname(pt$fit), st$pred_df$y, tolerance = 1e-10)
  expect_equal(unname(pt$se.fit), st$pred_df$SE, tolerance = 1e-10)
})

test_that("predict() per row, averaged over semipred()'s grid, gives semipred()'s means; band points recorded", {
  skip_on_cran()
  set.seed(2)
  d <- data.frame(x = runif(150), z = rnorm(150), f = gl(3, 50, labels = c("a", "b", "c")), h = gl(2, 1, 150),
                  g = gl(15, 10))
  d$y <- sin(3 * d$x) + as.numeric(d$f) / 3 + 0.4 * d$z + 0.3 * (d$h == "2") + rnorm(15, sd = 0.4)[d$g] +
    rnorm(150, sd = 0.3)
  fit <- semireg(y ~ f + h + z + s(x) + (1 | g), data = d)
  sp <- semipred(fit, "f", "x", at = c(0.2, 0.7))
  # semipred: h averaged with equal weights, z at its mean
  nd <- expand.grid(f = levels(d$f), x = c(0.2, 0.7), h = levels(d$h))
  nd$z <- mean(d$z)
  est <- tapply(predict(fit, nd), paste(nd$f, nd$x), mean)
  expect_equal(as.vector(est[paste(sp$means$f, sp$means$x)]), sp$means$estimate, tolerance = 1e-10)
  # a simultaneous band is over the predicted points: their number is in the settings
  expect_null(sp$settings$band_points)
  ss <- semipred(fit, "f", "x", at = seq(0, 1, length.out = 5), band = "simultaneous")
  expect_identical(ss$settings$band_points, 15L)
  sc <- semipred(fit, "f", "x", at = seq(0, 1, length.out = 5), band = "simultaneous", contr = c("a", "b"))
  expect_identical(sc$settings$band_points, 5L)
})

test_that("predict.semireg(): the link decides the response scale; NA rows; sparse lpmatrix (block 3 review)", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(3)
  d <- data.frame(x = runif(200), z = rnorm(200), g = gl(20, 10))
  d$y <- exp(1 + sin(3 * d$x) + rnorm(20, sd = 0.2)[d$g]) + rnorm(200, sd = 0.3)
  ft <- semireg_tmb(y ~ s(x) + (1 | g), data = d, family = gaussian(link = "log"))
  sp <- semipred(ft, covariate = "x", at = c(0.2, 0.6))
  pr <- predict(ft, data.frame(x = c(0.2, 0.6)), type = "response", se.fit = TRUE)
  expect_equal(unname(pr$fit), sp$means$response, tolerance = 1e-10)
  expect_equal(unname(pr$se.fit), sp$means$response.std.error, tolerance = 1e-10)
  f <- semireg(y ~ z + s(x) + (1 | g), data = d)
  p <- predict(f, data.frame(x = c(0.2, NA, 0.6), z = c(0, 0, NA)), se.fit = TRUE)
  expect_true(is.finite(p$fit[1]) && all(is.na(p$fit[2:3])) && all(is.na(p$se.fit[2:3])))
  expect_equal(p$fit[[1]], predict(f, data.frame(x = 0.2, z = 0))[[1]])
  lp <- predict(f, data.frame(x = 0.2, z = 0), type = "lpmatrix")
  expect_s4_class(lp, "sparseMatrix")
  expect_equal(as.numeric(lp %*% attr(lp, "coef")), p$fit[[1]])
})

test_that("covariatemeans() on a semireg() fit gives semipred()'s curves (smooths included); pm_slopes() stops", {
  skip_on_cran()
  # (before: the fixed part only, without a word; found by the AI evaluation, dev/ai-eval, 2026-12-08)
  set.seed(25)
  d <- data.frame(g = factor(rep(c("G1", "G2"), each = 80)), age = round(runif(160, 0, 10), 2))
  d$ht <- 10 + 3 * d$age + ifelse(d$g == "G2", 6 * pmax(d$age - 5, 0), 0) + rnorm(160, sd = 2)
  f <- suppressMessages(semireg(ht ~ s(age, by = g), data = d))       # (no g main effect: added by semireg)
  cm <- suppressMessages(covariatemeans(f, "g", covariate = "age", contr = c("G2", "G1")))
  sp <- suppressMessages(semipred(f, "g", "age", contr = c("G2", "G1")))
  expect_s3_class(cm, "semipred")
  expect_equal(cm$pairs, sp$pairs)
  expect_lt(abs(cm$pairs$estimate[1]), 3)                              # (the curves start together; was -12.5)
  cu <- suppressMessages(covariatemeans(f, "g", covariate = "age"))
  near0 <- cu$means[cu$means$g == "G2", ][1, ]
  expect_lt(abs(near0$estimate - (10 + 3 * near0$age)), 3)             # (the data's curve; was -2.4)
  expect_error(covariatemeans(f, "g", covariate = "age", vcov_adjust = FALSE), "semipred\\(\\), which has no 'vcov_adjust'")
  # (defaults given explicitly pass; semipred()'s own arguments are not taken through '...'; the model is
  # evaluated once: review of 2026-12-08)
  cd <- suppressMessages(covariatemeans(f, "g", covariate = "age", vcov_adjust = TRUE, weights = "equal"))
  expect_equal(cd$means, cu$means)
  expect_error(covariatemeans(f, "g", covariate = "age", deriv = 1), "call semipred\\(\\) itself for 'deriv'")
  n <- 0; getf <- function() { n <<- n + 1; f }
  invisible(suppressMessages(covariatemeans(getf(), "g", covariate = "age")))
  expect_identical(n, 1)
  expect_error(pm_slopes(f, "age", "g"), "deriv = 1")
  expect_error(pm_joint(f, "g"), "anova\\(fit\\)")             # (was an F test of the fixed part only)
})

test_that("semipred() records the covariates held fixed (settings$covariates) and pm_publish() names them", {
  skip_on_cran()
  set.seed(2)
  d <- data.frame(f = gl(2, 100), x = runif(200), z = rnorm(200, 5))
  d$y <- sin(4 * d$x) + 0.3 * d$z + rnorm(200, 0, .3)
  fit <- semireg(y ~ f + z + s(x, bs = "os", k = 10), data = d)
  sp <- semipred(fit, "f", "x", at = c(0.2, 0.5))
  expect_equal(sp$settings$covariates$z, mean(d$z))
  expect_true(any(grepl("at z = ", pm_publish(sp)$notes$text)))
  expect_equal(semipred(fit, "f", "x", contr = c("2", "1"))$settings$covariates$z, mean(d$z))
  expect_null(semipred(semireg(y ~ f + s(x, bs = "os", k = 10), data = d), "f", "x")$settings$covariates)
  # smooths left out by 'sm_term' are recorded and named by pm_publish()
  f2 <- semireg(y ~ f + s(z, bs = "os", k = 6) + s(x, bs = "os", k = 10), data = d)
  s2 <- semipred(f2, "f", "x", sm_term = "s(x, bs = \"os\", k = 10)", at = c(0.2, 0.5))
  expect_identical(s2$settings$sm_left_out, "s_z")
  expect_true(any(grepl("Smooths left out of the curves ('sm_term'): s_z.", pm_publish(s2)$notes$text, fixed = TRUE)))
  expect_null(semipred(f2, "f", "x", at = 0.2)$settings$sm_left_out)
})
