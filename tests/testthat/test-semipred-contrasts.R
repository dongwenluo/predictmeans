# semipred(contr = ) with several contrasts of the curves: families, weights, one band and one test table

sc_data <- function(seed = 1) {
  set.seed(seed)
  d <- expand.grid(x = seq(0, 10, length.out = 9), g = factor(c("a", "b", "c", "d")), bl = factor(1:4))
  d$y <- sin(d$x/2)*as.integer(d$g)/3 + rnorm(4, 0, 0.5)[d$bl] + rnorm(16, 0, 0.3)[interaction(d$g, d$bl)] +
    rnorm(nrow(d), 0, 0.3)
  d
}
sc_num <- c("estimate", "std.error", "df", "conf.low", "conf.high", "statistic", "p.value")

test_that("semipred(contr = \"pairwise\"): each pair is that of the two-curve call; one band and test over all", {
  skip_on_cran()
  f <- semireg(y ~ s(x, by = g, bs = "os", k = 5) + (1 | bl/g), data = sc_data())
  p <- semipred(f, "g", "x", contr = "pairwise", at = 0:10, band = "simultaneous")
  expect_equal(unique(p$pairs$contrast), c("a - b", "a - c", "a - d", "b - c", "b - d", "c - d"))
  expect_equal(p$settings$contrast, unique(p$pairs$contrast))
  two <- semipred(f, "g", "x", contr = c("a", "d"), at = 0:10, band = "simultaneous")
  ad <- p$pairs[p$pairs$contrast == "a - d", ]
  expect_equal(ad[sc_num], two$pairs[sc_num], tolerance = 1e-10, ignore_attr = TRUE)
  tst <- p$settings$test
  expect_equal(tst$p.value[3], two$settings$test$p.value)
  expect_equal(tst$statistic[3], two$settings$test$statistic, tolerance = 1e-10)
  # the joint band is wider; p.adj below the level exactly where it leaves out 0, for points and contrasts
  expect_true(all(ad$adj.conf.high - ad$adj.conf.low > two$pairs$adj.conf.high - two$pairs$adj.conf.low))
  out0 <- p$pairs$adj.conf.low > 0 | p$pairs$adj.conf.high < 0
  expect_equal(p$pairs$p.adj < 0.05, out0)
  expect_equal(tst$p.adj < 0.05, as.vector(tapply(out0, factor(p$pairs$contrast, tst$contrast), any)))
  expect_equal(tst$p.adj, as.vector(tapply(p$pairs$p.adj, factor(p$pairs$contrast, tst$contrast), min)))
  expect_true(all(tst$p.adj >= tst$p.value))
  expect_equal(p$settings$band_points, nrow(p$pairs))
  # the ranges of each contrast, as those of its own call with the pointwise limits
  q <- semipred(f, "g", "x", contr = "pairwise", at = 0:10)
  q2 <- semipred(f, "g", "x", contr = c("a", "d"), at = 0:10)
  expect_equal(q$significant[q$significant$contrast == "a - d", -1], q2$significant, ignore_attr = TRUE)
  expect_output(print(p), "6 contrast\\(s\\) of the curves of 'g' along x")
  expect_true("pointwise_regions" %in% advice(q)$id)
  expect_false("pointwise_regions" %in% advice(p)$id)
  # plot: a panel per contrast with the table's numbers; publish: the contrasts as blocks
  pl <- autoplot(p)
  expect_equal(pl$data$y, p$pairs$estimate)
  expect_equal(nlevels(pl$data$contrast), 6)
  expect_equal(nrow(ggplot2::ggplot_build(pl)$layout$layout), 6)
  expect_equal(unique(pm_publish(p, "pairs")$rows$Comparison), tst$contrast)
})

test_that("semipred(contr = weights): contrasts of three or more curves against the algebra of the design", {
  skip_on_cran()
  f <- semireg(y ~ s(x, by = g, bs = "os", k = 5) + (1 | bl/g), data = sc_data())
  W <- list(`a vs rest` = c(a = 1, b = -1/3, c = -1/3, d = -1/3), lin = c(-3, -1, 1, 3))
  r <- semipred(f, "g", "x", contr = W, at = c(2, 5, 8), band = "simultaneous")
  m <- semipred(f, "g", "x", at = c(2, 5, 8))$means
  M <- matrix(m$estimate, 3)
  expect_equal(r$pairs$estimate, c(M %*% W[[1]], M %*% W[[2]]), tolerance = 1e-10)
  expect_null(r$pairs$level1)
  # means at the covariate's mean (5): the contrasts of contrastmeans()
  cm <- contrastmeans(f, "g", ctrmatrix = W)$contrasts
  at5 <- r$pairs[r$pairs$x == 5, ]
  expect_equal(at5[sc_num], cm[sc_num], tolerance = 1e-6, ignore_attr = TRUE)
  # a matrix, a data frame, a named vector (weights that sum to 0, also of two curves)
  expect_equal(semipred(f, "g", "x", contr = do.call(rbind, lapply(W, unname)), at = c(2, 5, 8),
                        band = "simultaneous")$pairs, r$pairs, tolerance = 1e-10)
  v <- semipred(f, "g", "x", contr = c(b = 1, a = -1), at = c(2, 5, 8))$pairs
  expect_equal(v$estimate, M[, 2] - M[, 1], tolerance = 1e-10)
  expect_equal(unique(v$contrast), "b - a")
  # slopes
  s <- semipred(f, "g", "x", contr = "trt.vs.ctrl", deriv = 1, at = 0:10)
  s2 <- semipred(f, "g", "x", contr = c("c", "a"), deriv = 1, at = 0:10)
  expect_equal(s$pairs[s$pairs$contrast == "c - a", sc_num], s2$pairs[sc_num], tolerance = 1e-10, ignore_attr = TRUE)
  expect_output(print(s), "3 contrast\\(s\\) of the slopes")
  # stops that say what to give
  expect_error(semipred(f, "g", "x", contr = "pairs"), "two curves of 'g' \\(positions or labels: 1 = a")
  expect_error(semipred(f, "g", "x", contr = c(1, 2, 3, 4)), "must sum to 0")
  expect_error(semipred(f, "g", "x", contr = list(c(a = 1, z = -1))), "'contr': 'z' is not a level of the curves")
  expect_error(semipred(f, "g", "x", contr = c(1, -1, 0)), "one column for each of the 4 curves")
  expect_error(semipred(f, "g", "x", contr = c("a", "z")), "not z")
  expect_error(semipred(f, "g", "x", contr = c(1, 1)), "two different positions")
})

test_that("semipred(contr = ) contrasts of a GLMM: odds ratios, the response scale, cells within levels", {
  skip_on_cran()
  set.seed(4)
  d <- expand.grid(x = seq(0, 1, length.out = 15), g = factor(c("a", "b", "c")), cl = factor(1:12))
  d$y <- rbinom(nrow(d), 1, plogis(-1 + 2*sin(pi*d$x) + 1.8*(d$g == "b")*d$x + rnorm(12, 0, 0.5)[d$cl]))
  f <- semireg(y ~ s(x, by = g, bs = "os", k = 5) + (1 | cl), family = binomial, data = d)
  p <- semipred(f, "g", "x", contr = "pairwise", at = c(0.2, 0.5, 0.8), band = "simultaneous")
  two <- semipred(f, "g", "x", contr = c("b", "c"), at = c(0.2, 0.5, 0.8))
  nm <- c(sc_num, grep("^(response|odds.ratio)", names(two$pairs), value = TRUE))
  expect_equal(p$pairs[p$pairs$contrast == "b - c", nm], two$pairs[nm], tolerance = 1e-8, ignore_attr = TRUE)
  # weights: the contrast of the probabilities, its delta-method SE by differences of h, limits that hold it
  W <- rbind(`c vs ab` = c(-0.5, -0.5, 1), `b - c` = c(0, 1, -1))
  r <- semipred(f, "g", "x", contr = W, at = c(0.2, 0.5, 0.8), contr_scale = "response", band = "simultaneous")
  m <- semipred(f, "g", "x", at = c(0.2, 0.5, 0.8))$means
  M <- matrix(m$response, 3)
  expect_equal(r$pairs$response, c(M %*% W[1, ], M %*% W[2, ]), tolerance = 1e-10)
  expect_equal(r$pairs$response[4:6], two$pairs$response, tolerance = 1e-10)
  expect_equal(r$pairs$response.std.error[4:6], two$pairs$response.std.error, tolerance = 1e-10)
  expect_equal(r$pairs$response.conf.low[4:6], two$pairs$response.conf.low, tolerance = 1e-4)
  expect_equal(r$pairs$odds.ratio, exp(r$pairs$estimate))
  expect_true(all(r$pairs$response.adj.conf.low <= r$pairs$response.conf.low + 1e-8 &
                    r$pairs$response.conf.low < r$pairs$response & r$pairs$response < r$pairs$response.conf.high))
  expect_equal(autoplot(r)$data$y, r$pairs$response)
  # its pointwise limits by brute force: the extremes of w'h(eta) on the edge of the region of the three curves, whose
  # covariance comes from the SEs of the curves and of the pairs
  s2 <- matrix(m$std.error^2, 3)
  for (k in 1:3) {
    V <- diag(s2[k, ])
    for (q in list(c("a", "b"), c("a", "c"), c("b", "c"))) {
      i <- match(q, c("a", "b", "c"))
      v <- p$pairs$std.error[p$pairs$contrast == paste(q, collapse = " - ")][k]^2
      V[i[1], i[2]] <- V[i[2], i[1]] <- (s2[k, i[1]] + s2[k, i[2]] - v)/2
    }
    A <- t(chol(V))*qt(0.975, r$pairs$df[k])
    eta <- qlogis(M[k, ])
    f <- function(a) sum(W[1, ]*plogis(eta + A %*% c(sin(a[1])*cos(a[2]), sin(a[1])*sin(a[2]), cos(a[1]))))
    g <- as.matrix(expand.grid(seq(0, pi, length.out = 5), seq(0, 2*pi, length.out = 7)))
    lim <- c(min(apply(g, 1, function(a) optim(a, f)$value)),
             -min(apply(g, 1, function(a) optim(a, function(b) -f(b))$value)))
    expect_equal(c(r$pairs$response.conf.low[k], r$pairs$response.conf.high[k]), lim, tolerance = 1e-4)
  }
})

test_that("semipred(contr = ) contrasts over empty cells: the common cells, as the two-curve call", {
  skip_on_cran()
  set.seed(2061)
  d <- data.frame(x = runif(400, -2, 2), A = gl(4, 100, labels = c("a", "b", "c", "e")),
                  B = factor(sample(c("u", "v"), 400, TRUE)), id = gl(20, 20))
  d$y <- 1 + 0.6*sin(1.5*d$x)*(d$A == "b") + 0.4*d$x*(d$B == "v") + rnorm(20, 0, 0.2)[d$id] + rnorm(400, 0, 0.3)
  d <- subset(d, !(A == "a" & B == "v") & !(A == "b" & B == "u"))
  f <- quiet(semireg(y ~ s(x, A*B, bs = "os", k = 5) + (1 | id), data = d))
  at <- c(-1, 0, 1)
  expect_message(p <- suppressWarnings(semipred(f, "A", "x", contr = "pairwise", at = at)),
                 "no cell in common\\): a - b")
  expect_false("a - b" %in% p$pairs$contrast)
  two <- quiet(semipred(f, "A", "x", contr = c("a", "c"), at = at))$pairs
  ac <- p$pairs[p$pairs$contrast == "a - c", ]
  expect_equal(ac[c(sc_num, "over")], two[c(sc_num, "over")], tolerance = 1e-8, ignore_attr = TRUE)
  expect_true(all(is.na(p$pairs$over[p$pairs$contrast == "c - e"])))
  # a against the average of c and e: on B = u only, so the average of the two pairs
  w <- quiet(semipred(f, "A", "x", contr = c(a = 1, c = -0.5, e = -0.5), at = at))$pairs
  ae <- p$pairs[p$pairs$contrast == "a - e", ]
  expect_equal(w$estimate, (ac$estimate + ae$estimate)/2, tolerance = 1e-8)
  # cells: that without data is left out of a family, a stop when it is asked for
  expect_message(pc <- suppressWarnings(semipred(f, "A:B", "x", contr = "pairwise", at = at)),
                 "no data in the cell\\): a:v, b:u")
  expect_equal(length(pc$settings$contrast), choose(6, 2))
  expect_error(quiet(semipred(f, "A:B", "x", contr = list(c(`a:v` = 1, `a:u` = -1)))), "cannot be estimated")
  # pairs of A within each level of B (contrast_family(by = ))
  K <- quiet(contrast_family(predictmeans(f, "A:B"), "pairwise", by = "B"))
  wb <- quiet(semipred(f, "A:B", "x", contr = K, at = at))
  expect_true(all(sub(":.*$", "", wb$settings$contrast) %in% c("u", "v")))
  expect_equal(sub("^.*:", "", wb$pairs$level1), sub("^.*:", "", wb$pairs$level2))
})

test_that("semipred(contr = ) several surfaces: a panel per contrast, no ranges", {
  skip_on_cran()
  set.seed(2)
  d <- expand.grid(u = seq(0, 1, length.out = 7), v = seq(0, 1, length.out = 7), g = factor(c("a", "b", "c")))
  d$y <- sin(3*d$u)*d$v + (d$g == "b")*d$u + rnorm(nrow(d), 0, 0.2)
  f <- semireg(y ~ g + s(u, v, by = g, bs = "ztps", k = 8), data = d)
  at <- as.matrix(expand.grid(u = c(0.2, 0.5, 0.8), v = c(0.3, 0.6)))
  p <- semipred(f, "g", c("u", "v"), contr = "pairwise", at = at)
  two <- semipred(f, "g", c("u", "v"), contr = c("b", "c"), at = at)
  expect_equal(p$pairs[p$pairs$contrast == "b - c", sc_num], two$pairs[sc_num], tolerance = 1e-10, ignore_attr = TRUE)
  expect_null(p$significant)
  expect_equal(levels(autoplot(p)$data$.contrast), c("a - b", "a - c", "b - c"))
  expect_error(pm_sp_size(1225, 60, 600), "too many")
})

test_that("a curve result whose plot cannot be drawn keeps its class and advice", {
  r <- covariatemeans(lm(yield ~ nitro*Variety, nlme::Oats), "Variety", "nitro")
  attr(r, "advice") <- "kept"
  expect_warning(q <- pm_curve_add_plot(r, list(type = "zz")), "the tables are complete")
  expect_s3_class(q, "pm_curves")
  expect_equal(attr(q, "advice"), "kept")
  expect_false("plt" %in% names(q))
})

test_that("pm_sim_crit(): groups, the pruned maximum and the interpolated chi-square quantiles are exact", {
  set.seed(3)
  C <- crossprod(matrix(rnorm(60), 12))/12
  D <- matrix(rnorm(40), 8)
  df <- c(4, 9, 30, Inf, 6, 6, 50, 3)
  by <- rep(1:2, each = 4)
  a <- pm_sim_crit(D, C, 0.05, nsim = 500, df = df, draws = TRUE, by = by)
  b <- pm_sim_crit(D, C, 0.05, nsim = 500, df = df, draws = TRUE)
  expect_identical(a$M, b$M)
  expect_identical(a$M_by[, 2], pm_sim_crit(D[5:8, ], C, 0.05, nsim = 500, df = df[5:8], draws = TRUE)$M)
  expect_equal(pmax(a$M_by[, 1], a$M_by[, 2]), a$M)
  # the largest of the t probabilities, computed only where it can be
  T <- abs(matrix(rt(300, 5), 6))
  d <- c(1.5, 200, 7, Inf, 30, 12)
  expect_equal(pm_max_pt(T, d), apply(matrix(pt(T, d), 6), 2, max), tolerance = 1e-15)
  # qchisq(u, d)/d for many df
  err <- function(u, from, to) {
    d <- exp(seq(log(from), log(to), length.out = 90))
    max(abs(pm_chisq_ratio(u, d)/(outer(d, u, function(d, u) qchisq(u, d))/d) - 1))
  }
  expect_lt(err(c(1e-5, 0.3, 0.9, 1 - 1e-5), 1, 1e8), 1e-9)
  expect_lt(err(c(1e-12, 1e-4, 1 - 1e-6), 0.5, 1e8), 1e-6)
})

test_that("p.adj of a simulated band is below the level exactly where the band leaves out 0, also between two draws", {
  set.seed(1)
  M <- abs(rnorm(1000)) + 1
  o <- sort(M)
  # statistics at the draws, between them and outside their range
  m <- sort(c(o, o[-1] - diff(o)*rep(c(0.02, 0.5, 0.97), length.out = 999), 0.5, 9))
  for (df in c(Inf, 9)) {
    sim <- list(M = if (is.finite(df)) pt(M, df) else M, tdist = is.finite(df))
    p <- pm_sim_padj(sim, m, df)
    expect_false(is.unsorted(-p))
    expect_equal(range(p), c(1/1000, 1))
    expect_lt(max(abs(p - pmax(colMeans(outer(M, m, ">=")), 1/1000))), 1/1000)
    for (level in c(0.01, 0.05, 0.0733, 0.1, 0.5)) {
      crit <- quantile(sim$M, 1 - level, names = FALSE)
      t_crit <- if (is.finite(df)) qt(crit, df) else crit
      far <- abs(m - t_crit) > 1e-9
      expect_equal((p < level)[far], (m > t_crit)[far])
    }
  }
  expect_true(is.na(pm_sim_padj(sim, NA, 9)))
})
