## The answers must not depend on how the same data and model are written: contrast coding, order of the rows,
## character or factor, order of the levels, units of a covariate (each a new fit of the same model).

inv_data <- function() {
  set.seed(21)
  d <- expand.grid(A = factor(c("a1", "a2", "a3")), B = factor(c("b1", "b2")), Blk = factor(1:6))
  d <- d[-c(4, 17), ]                                                   # (unbalanced)
  d$x <- round(runif(nrow(d), 1, 5), 2)
  d$y <- 10 + as.numeric(d$A) + (d$B == "b2") * as.numeric(d$A) + 0.5 * d$x + rnorm(6)[d$Blk] + rnorm(nrow(d))
  d$n <- 20
  d$k <- rbinom(nrow(d), 20, plogis(-0.5 + 0.4 * as.numeric(d$A) - 0.3 * (d$B == "b2") + 0.1 * d$x))
  d
}

inv_fits <- list(
  lm = function(d) lm(y ~ A * B + x + Blk, data = d),
  glm = function(d) glm(cbind(k, n - k) ~ A * B + x, family = binomial, data = d),
  lmer = function(d) lme4::lmer(y ~ A * B + x + (1 | Blk), data = d),
  lme = function(d) nlme::lme(y ~ A * B + x, random = ~ 1 | Blk, data = d),
  gls = function(d) nlme::gls(y ~ A * B + x, correlation = nlme::corCompSymm(form = ~ 1 | Blk), data = d))

inv_changes <- list(
  coding = function(d) {
    contrasts(d$A) <- contr.sum(3)
    contrasts(d$B) <- contr.helmert(2)
    d
  },
  rows = function(d) d[sample(nrow(d)), ],
  character = function(d) transform(d, A = as.character(A), B = as.character(B)),
  levels = function(d) transform(d, A = factor(A, levels = c("a3", "a1", "a2"))),
  units = function(d) transform(d, x = 10 * x + 300))

# every number of a result in an order that does not depend on the order of the levels
inv_numbers <- function(m) {
  num <- function(z, keys) {
    z <- z[do.call(order, lapply(z[keys], as.character)), ]
    as.matrix(z[intersect(c("estimate", "std.error", "df", "conf.low", "conf.high", "response", "statistic", "p.value",
                            "p.adj"), names(z))])
  }
  p <- quiet(predictmeans(m, "A", adj = "tukey"))$pairs
  swap <- as.character(p$level1) > as.character(p$level2)               # (a pair the other way round)
  lo <- pmin(as.character(p$level1), as.character(p$level2))
  hi <- pmax(as.character(p$level1), as.character(p$level2))
  pairs <- cbind(ifelse(swap, -1, 1) * p$estimate, p$std.error, p$df, p$p.adj)[order(lo, hi), ]
  j <- quiet(pm_joint(m, "A:B"))
  list(means = num(quiet(predictmeans(m, "A:B", adj = "none"))$means, c("A", "B")),
       proportional = num(quiet(predictmeans(m, "B", weights = "proportional", adj = "none"))$means, "B"),
       pairs = pairs, joint = as.matrix(tidy(j)[c("statistic", "p.value")]))
}

test_that("means, pairs and joint tests do not depend on coding, row order, types, level order or units", {
  skip_on_cran()
  d0 <- inv_data()
  for (cl in names(inv_fits)) {
    r0 <- inv_numbers(quiet(inv_fits[[cl]](d0)))
    # (the variance components of the mixed models are optimised again in each fit)
    tol <- if (cl %in% c("lm", "glm")) 1e-6 else 2e-3
    for (ch in names(inv_changes)) {
      set.seed(1)
      r1 <- inv_numbers(quiet(inv_fits[[cl]](inv_changes[[ch]](d0))))
      for (k in names(r0)) {
        expect_equal(unname(r1[[k]]), unname(r0[[k]]), tolerance = tol, label = paste(cl, ch, k))
      }
    }
  }
})

test_that("a response in other units scales the means, SEs and limits, and leaves the tests alone", {
  skip_on_cran()
  d0 <- inv_data()
  d1 <- transform(d0, y = 100 * y - 7)
  for (cl in setdiff(names(inv_fits), "glm")) {
    a <- quiet(predictmeans(inv_fits[[cl]](d0), "A", adj = "holm"))
    b <- quiet(predictmeans(inv_fits[[cl]](d1), "A", adj = "holm"))
    expect_equal(b$means$estimate, 100 * a$means$estimate - 7, tolerance = 1e-4, label = cl)
    expect_equal(b$means$std.error, 100 * a$means$std.error, tolerance = 2e-3, label = cl)
    expect_equal(b$pairs$p.adj, a$pairs$p.adj, tolerance = 2e-3, label = cl)
  }
})

## The same data in very different units: a residual SD of 1e7 or 1e-5, a covariate in minutes or in thousands. Each
## fit starts at the optimum of the first one, so that only the rules of predictmeans differ (before 2026-12-24
## several tolerances were absolute: Satterthwaite df of 4e6 for 46, an SE of 1e-12, a slope variance of 0).
unit_data <- function() {
  O <- transform(as.data.frame(nlme::Oats), nitro = factor(nitro), Block = factor(as.character(Block)))
  O <- O[-c(3, 17, 40, 41, 42), ]
  set.seed(2)
  O$x <- round(runif(nrow(O), 1, 10), 1)
  O$y <- O$yield + rnorm(6, 0, 3)[O$Block] * O$x
  O
}

test_that("df, SEs and variance components of lmer fits are the same in any units of the response or covariate", {
  skip_on_cran()
  O <- unit_data()
  ctl <- lme4::lmerControl(check.scaleX = "ignore")
  fit <- function(d, st = NULL) lme4::lmer(y ~ nitro + x + (1 + x | Block), d, control = ctl, start = st)
  th <- lme4::getME(quiet(fit(O)), "theta")
  num <- function(d, st) {
    m <- quiet(fit(d, st))
    msg <- capture_messages(p <- predictmeans(m, "nitro", adj = "none"))
    s <- quiet(predictmeans(m, "nitro", adj = "none", df_method = "Satterthwaite"))
    v <- quiet(varcomp(m))
    list(kr = p$pairs[c("estimate", "std.error")], df = c(p$pairs$df, s$pairs$df),
         slope = tidy(quiet(pm_slopes(m, "x"))),
         vc = v, msg = grep("not positive definite", msg, value = TRUE), singular = predictmeans:::pm_singular(m),
         advice = c(advice(v)$id, advice(quiet(se_ranef(m)))$id))
  }
  a <- num(O, th)
  expect_length(a$msg, 0)
  for (k in c(1e6, 1e-6)) {
    b <- num(transform(O, y = y * k), th)
    expect_equal(as.matrix(b$kr) / k, as.matrix(a$kr), tolerance = 1e-3, ignore_attr = TRUE)
    expect_equal(b$df, a$df, tolerance = 1e-3)
    expect_equal(b$vc$vcov / k^2, a$vc$vcov, tolerance = 1e-3)
    expect_equal(b$vc$SE / k^2, a$vc$SE, tolerance = 1e-3)
    expect_identical(b[c("msg", "singular", "advice")], a[c("msg", "singular", "advice")])
  }
  for (k in c(1440, 86400, 1e-3)) {
    b <- num(transform(O, x = x * k), c(th[1], th[-1] / k))
    expect_equal(as.matrix(b$kr), as.matrix(a$kr), tolerance = 1e-3, ignore_attr = TRUE)
    expect_equal(b$df, a$df, tolerance = 1e-3)
    expect_equal(c(b$slope$std.error * k, b$slope$df), c(a$slope$std.error, a$slope$df), tolerance = 1e-3)
    expect_equal(b$vc$vcov * c(1, k, k^2, 1), a$vc$vcov, tolerance = 1e-3)
    expect_equal(b$vc$SE * c(1, k, k^2, 1), a$vc$SE, tolerance = 1e-3)
    expect_identical(b[c("msg", "singular", "advice")], a[c("msg", "singular", "advice")])
  }
})

test_that("the variance of a gam smooth is not called 0 because its covariate is in small units", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(x = runif(150))
  d$y <- sin(6 * d$x) + rnorm(150, 0, 0.3)
  a <- quiet(varcomp(mgcv::gam(y ~ s(x), data = d, method = "REML")))
  b <- quiet(varcomp(mgcv::gam(y ~ s(x), data = transform(d, x = 1440 * x), method = "REML")))
  expect_gt(b$vcov[1], 0)
  expect_equal(b$vcov[1] * 1440^3, a$vcov[1], tolerance = 1e-3)                  # (integrated squared 2nd derivative)
  expect_equal(b$SE[1] / b$vcov[1], a$SE[1] / a$vcov[1], tolerance = 1e-3)
  expect_true(any(grepl("e-0", capture.output(print(b)), fixed = TRUE)))         # (printed, not as 0.0000)
})

test_that("SEs of back-transformed means are right for a reciprocal or power of a large response", {
  O <- unit_data()
  O$y <- O$yield * 1e5
  m <- lm(1/y ~ nitro, O)
  p <- quiet(predictmeans(m, "nitro", adj = "none"))$means
  expect_equal(p$response.std.error, p$std.error / p$estimate^2, tolerance = 1e-8)
  m2 <- lm(I(y^-0.5) ~ nitro, O)
  p2 <- quiet(predictmeans(m2, "nitro", adj = "none"))$means
  expect_equal(p2$response.std.error, 2 * p2$std.error / p2$estimate^3, tolerance = 1e-8)
  # a 'trans' whose pole predictmeans cannot know
  O$z <- 1/O$y
  p3 <- quiet(predictmeans(lm(z ~ nitro, O), "nitro", adj = "none", trans = function(x) 1/x))$means
  expect_equal(p3$response.std.error, p$response.std.error, tolerance = 1e-6)
})

test_that("the 1.x tables keep the digits of a response in small units", {
  skip_on_cran()
  O <- unit_data()
  a <- quiet(predictmeans(lm(yield ~ nitro, O), "nitro", adj = "none"))
  b <- quiet(predictmeans(lm(I(yield * 1e-6) ~ nitro, O), "nitro", adj = "none", trans = I))
  expect_equal(b$LSD[["Aveg.LSD"]] * 1e6, a$LSD[["Aveg.LSD"]], tolerance = 1e-2)
  expect_equal(as.numeric(b[["Predicted Means"]]) * 1e6, as.numeric(a[["Predicted Means"]]), tolerance = 1e-3)
  expect_identical(advice(b)$id, advice(a)$id)
})

test_that("a variance is zero against the residual variance, not against the largest one", {
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(rep = 1:4, trt = factor(1:3), animal = factor(1:12))
  d$pen <- interaction(d$animal, d$trt)
  a <- rnorm(12)[d$animal]
  e <- rnorm(36)[d$pen] + rnorm(nrow(d))
  # animals of SD 1500, residual SD 1: the variances within animals are those of SD 10 (before: both 0, SE NA)
  vc <- lapply(c(10, 1500), function(sd) {
    d$y <- sd * a + e
    m <- quiet(lme4::lmer(y ~ trt + (1 | animal) + (1 | pen), d))
    as.data.frame(quiet(varcomp(m)))[c("pen.(Intercept)", "residual"), c("vcov", "SE")]
  })
  expect_true(all(vc[[2]]$SE > 0))
  expect_equal(vc[[2]], vc[[1]], tolerance = 0.02)
  d$y <- 1500 * a + e
  g <- quiet(varcomp(nlme::lme(y ~ trt, random = ~ 1 | animal/trt, data = d)))
  expect_equal(g["residual", "vcov"], vc[[1]]["residual", "vcov"], tolerance = 0.02)
  o <- quiet(varcomp(aov(y ~ trt + Error(animal/pen), data = d)))
  expect_equal(o["residual", "vcov"], vc[[1]]["residual", "vcov"], tolerance = 0.02)
  # lme and gls: df and SEs do not depend on the size of the animal differences (from SD 100 on: df 130, SEs of 0)
  ref <- NULL
  for (sd in c(3, 100, 1500)) {
    d$y <- sd * a + e
    fits <- list(nlme::lme(y ~ trt, random = ~ 1 | animal/trt, data = d),
                 nlme::lme(y ~ trt, random = ~ 1 | animal/trt, data = d, weights = nlme::varIdent(form = ~ 1 | trt)))
    out <- lapply(fits, function(g) {
      v <- as.data.frame(quiet(varcomp(g)))
      p <- lapply(c("Kenward-Roger", "Satterthwaite"), function(t) {
        quiet(predictmeans(g, "trt", adj = "none", df_method = t))$pairs
      })
      c(v[rownames(v) != "animal.(Intercept)", "SE"], p[[1]]$df, p[[2]]$df, p[[1]]$std.error)
    })
    if (is.null(ref)) ref <- out
    expect_equal(out, ref, tolerance = 0.02)
    expect_equal(out[[1]][3:8], rep(22, 6), tolerance = 1e-3)      # (a balanced split plot: exactly 11 x 2)
  }
  # an optimiser that stops just above 0 is at 0; a small variance is not
  expect_identical(pm_var_zero(c(0, 2.7e-8, 1e-3, 5, NA), 1), c(TRUE, TRUE, FALSE, FALSE, FALSE))
})

test_that("checks of the data and the design work in small units", {
  skip_on_cran()
  # data changed after the fit, a response of size 1e-9 (before: an absolute tolerance of 1e-8 let it through)
  O <- transform(as.data.frame(nlme::Oats), nitro = factor(nitro), y = yield * 1e-11)
  m <- nlme::gls(y ~ nitro, data = O)
  k <- lm(y ~ nitro, data = O, model = FALSE)
  O$y <- rev(O$y)
  expect_error(quiet(predictmeans(m, "nitro")), "not those it was fitted to")
  expect_error(quiet(bootmodels(k, nsim = 20)), "data of the fit have changed")
  # slopes and the inner-outer df of a covariate with small or large numbers
  s <- transform(lme4::sleepstudy, g = factor(as.integer(Subject) %% 2))
  res <- lapply(c(1, 1e-10, 1e12), function(u) {
    s$x <- s$Days * u
    p <- pm_slopes(lm(Reaction ~ g * x, data = s), "x", "g")
    c(p$pairs$estimate * u, p$pairs$std.error * u, p$pairs$df)
  })
  expect_length(res[[1]], 3L)
  expect_equal(res[[2]], res[[1]], tolerance = 1e-6)
  expect_equal(res[[3]], res[[1]], tolerance = 1e-6)
  io <- vapply(c(1, 1e-10), function(u) {
    s$x <- s$Days * u
    b <- quiet(lme4::lmer(Reaction ~ x + (1 | Subject), data = s, control = lme4::lmerControl(check.scaleX = "ignore")))
    quiet(pm_slopes(b, "x", df_method = "inner-outer"))$slopes$df
  }, numeric(1))
  expect_equal(io[2], io[1])
})

test_that("sequential tests from the fitted covariance do not lose digits with a covariate far from 0", {
  skip_on_cran()
  # chol(solve(V)) was 0.1 to 1.2% off with raw years, and stopped with values near 20000
  d <- pm_conf_data()
  far <- function(o) transform(d, x = o + x)
  f <- function(o) {
    m <- quiet(lme4::lmer(y ~ A * x + B + (1 | Blk), far(o)))
    quiet(anova(m, type = "I", type1_basis = "fitted", ddf = "Satterthwaite"))[["F value"]]
  }
  f0 <- f(0)
  expect_equal(f(2000), f0, tolerance = 1e-4)
  expect_equal(f(20000), f0, tolerance = 1e-3)
  skip_if_not_installed("mmrm")
  g <- function(o) {
    m <- quiet(mmrm::mmrm(y ~ A * x + B + ar1(visit | subj), data = far(o)))
    D <- pm_fl_design.mmrm(m)                                         # (the reference: a QR of the whitened design)
    u <- qr.qty(qr(D$X, tol = 1e-12), D$z)[seq_len(ncol(D$X))]^2
    k <- D$asgn > 0
    expect_equal(pm_mm_anova_seq(m)[["F value"]], as.vector(tapply(u[k], D$asgn[k], mean)), tolerance = 1e-5)
  }
  for (o in c(0, 2000, 20000)) g(o)
})
