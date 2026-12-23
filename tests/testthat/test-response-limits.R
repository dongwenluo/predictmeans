## Profile limits of contrasts of back-transformed means (R/response-limits.R), 2026-12-23. References: a brute-force
## search over the means' confidence ellipse (ellipse_limits(), helper-common.R),
## exact binomial miss rates, properties that must hold.

test_that("a difference of probabilities: the search over the ellipse; one mean alone gets its own limits", {
  fm <- glm(cbind(ncases, ncontrols) ~ agegp + alcgp, binomial, data = esoph)
  pm <- quiet(predictmeans(fm, "alcgp", adj = "none"))
  K <- Kmatrix(fm, "alcgp")$K
  expect_equal(unname(unlist(pm$pairs[1, c("response.conf.low", "response.conf.high")])),
               unname(ellipse_limits(K[1:2, ], coef(fm), vcov(fm), plogis)), tolerance = 1e-10)
  one <- contrastmeans(pm, diag(4))$contrasts
  expect_equal(one$response.conf.low, pm$means$response.conf.low, tolerance = 1e-10)
  expect_equal(one$response.conf.high, pm$means$response.conf.high, tolerance = 1e-10)
})

test_that("miss rates of the 95% limits and of the non-inferiority test are near nominal (exact binomial)", {
  skip_on_cran()
  # every table of two groups of 30, by the package's own functions on the saturated logit fit
  n <- 30
  g <- expand.grid(x = 1:(n - 1), y = 1:(n - 1))
  p <- cbind(g$x, g$y)/n
  se <- 1/sqrt(n*p*(1 - p))
  means <- data.frame(response = c(p), response.std.error = c(se*p*(1 - p)))
  k <- seq_len(nrow(g))
  sed <- sqrt(rowSums((se*p*(1 - p))^2))
  d <- predictmeans:::pm_dist_pairs(list(m = qlogis(c(p)), s = c(se), h = plogis), means, k, k + nrow(g))(sed)
  est <- p[, 1] - p[, 2]
  q <- rep(qnorm(0.975), nrow(g))
  lo <- est - d(q, "lower")
  hi <- est + d(q, "upper")
  # the non-inferiority p-value is below 2.5% exactly where the lower limit is above the margin
  pv <- predictmeans:::pm_response_tost(est, sed, Inf, c(-0.1, Inf), d)
  expect_identical(pv < 0.025, lo > -0.1)
  miss <- function(p1, p2) {
    w <- dbinom(g$x, n, p1)*dbinom(g$y, n, p2)
    w <- w/sum(w)
    100*c(new = max(sum(w[lo > p1 - p2]), sum(w[hi < p1 - p2])),
          delta = max(sum(w[est - 1.96*sed > p1 - p2]), sum(w[est + 1.96*sed < p1 - p2])))
  }
  m <- mapply(miss, c(0.05, 0.1, 0.1, 0.2, 0.3), c(0.3, 0.1, 0.3, 0.3, 0.3))
  expect_lt(max(m["new", ]), 3.1)
  expect_gt(max(m["delta", ]), 3.6)
  # the 5% test at the margin with few events (0.02 against 0.12): about 10% by the delta method
  w <- dbinom(g$x, n, 0.02)*dbinom(g$y, n, 0.12)
  expect_lt(sum(w[pv < 0.05])/sum(w), 0.05)
})

test_that("the limits leave out 0 exactly when the model-scale test with the same df is significant", {
  skip_on_cran()
  set.seed(11)
  d <- data.frame(g = factor(rep(1:6, each = 12)), x = rnorm(72), b = factor(rep(1:12, 6)))
  eta <- c(-1.5, -0.6, 0.1, 0.4, 0.7, 1.3)[d$g] + 0.3*d$x
  d$b1 <- rbinom(72, 5, plogis(eta))
  d$p <- rpois(72, exp(eta))
  d$w <- exp(eta + rnorm(72))
  fits <- list(glm(cbind(b1, 5 - b1) ~ g + x, binomial, d), glm(p ~ g + x, poisson, d), lm(log(w) ~ g + x, d),
               glm(w ~ g, Gamma, d), glm(cbind(b1, 5 - b1) ~ g, binomial("cloglog"), d),
               glmer(cbind(b1, 5 - b1) ~ g + (1 | b), d, binomial))
  for (f in fits) for (cl in c(0.8, 0.95)) {
    p <- quiet(predictmeans(f, "g", adj = "bonferroni", conf_level = cl))$pairs
    expect_null(p$response.df)
    expect_identical(p$response.conf.low > 0 | p$response.conf.high < 0, p$p.value < 1 - cl)
    expect_identical(p$response.adj.conf.low > 0 | p$response.adj.conf.high < 0, p$p.adj < 1 - cl)
  }
})

test_that("the extremes for strongly correlated means and for contrasts of several means (brute force)", {
  skip_on_cran()
  set.seed(5)
  R <- cov2cor(crossprod(matrix(rnorm(16), 4)))
  L <- t(chol(R))
  U <- matrix(rnorm(4e4), 4)
  U <- L %*% (U/rep(sqrt(colSums(U^2)), each = 4))             # points on the boundary
  for (cc in list(c(1, -1, -1, 1), c(1, -1/3, -1/3, -1/3), c(1, -1, 0, 0), c(0.25, 0.25, 0.25, 0.25))) {
    m <- rnorm(4, 0, 1.5)
    s <- runif(4, 0.1, 0.8)
    y <- colSums(cc*(plogis(m + 2*s*U) - plogis(m)))
    d <- predictmeans:::pm_dist_contrasts(list(m = m, s = s, h = plogis), plogis(m), R*tcrossprod(s), rbind(cc))(0)
    got <- c(d(2, "lower"), d(2, "upper"))
    expect_true(all(got >= c(-min(y), max(y))*(1 - 1e-9)))       # never less than any point found
    expect_equal(got, c(-min(y), max(y)), tolerance = 0.02)      # (10,000 random points come this near)
  }
  # correlation 0.99 and a saturated logit: against the angle search
  for (m2 in c(-1, 0.4, 3)) {
    K <- diag(2)
    V <- matrix(c(0.64, 0.99*0.8*0.6, 0.99*0.8*0.6, 0.36), 2)
    w <- list(m = c(0.2, m2), s = c(0.8, 0.6), h = plogis)
    mm <- data.frame(response = plogis(w$m), response.std.error = w$s*dlogis(w$m))
    g <- c(1, -1)*dlogis(w$m)
    d <- predictmeans:::pm_dist_pairs(w, mm, 1, 2)(sqrt(drop(g %*% V %*% g)))
    est <- plogis(0.2) - plogis(m2)
    expect_equal(c(est - d(2.5, "lower"), est + d(2.5, "upper")), ellipse_limits(K, w$m, V, plogis, 2.5),
                 tolerance = 1e-7)
  }
})

test_that("p.equiv is the level at which the limits reach the margin, on both sides and with own df", {
  skip_on_cran()
  O <- oats_fac()[-c(3, 17, 40), ]
  fm <- lmer(log(yield) ~ nitro * Variety + (1 | Block/Variety), O)
  p <- quiet(predictmeans(fm, "Variety", adj = "none"))$pairs
  expect_false(is.null(p$response.df))
  at <- function(m) quiet(predictmeans(fm, "Variety", adj = "none", equivalence = m,
                                       equivalence_scale = "response"))$pairs$p.equiv
  expect_equal(at(c(p$response.conf.low[1], Inf))[1], 0.025, tolerance = 1e-8)
  expect_equal(at(c(-Inf, p$response.conf.high[2]))[2], 0.025, tolerance = 1e-8)
  # a margin on the wrong side of the estimate: above one half; a margin no probability can reach: 0
  expect_gt(at(c(p$response[1] + 1, Inf))[1], 0.5)
  f <- glm(cbind(incidence, size - incidence) ~ period, binomial, lme4::cbpp)
  expect_equal(predictmeans(f, "period", adj = "none", equivalence = c(-1.1, Inf),
                            equivalence_scale = "response")$pairs$p.equiv, rep(0, 6))
  # linear on the working scale: the t test and limits exactly
  e <- c(1.2, -0.4); s <- c(0.5, 0.8)
  id <- predictmeans:::pm_dist_pairs(list(m = c(e, 0, 0), s = c(s, 0.3, 0.3), h = function(x) x),
                                     data.frame(response = c(e, 0, 0), response.std.error = c(s, 0.3, 0.3)), 1:2, 3:4)
  sd <- sqrt(s^2 + 0.09)
  expect_equal(id(sd)(c(2, 2), "lower"), 2*sd, tolerance = 1e-12)
  expect_equal(predictmeans:::pm_response_tost(e, sd, 9, c(-1, 1), id(sd)), predictmeans:::pm_tost(e, sd, 9, c(-1, 1)),
               tolerance = 1e-9)
})

test_that("averages on the response scale: limits inside the range; decreasing and bias-adjusted inverses", {
  skip_on_cran()
  d <- expand.grid(i = 1:12, g = factor(1:2), h = factor(1:2))
  d$y <- as.numeric(d$i <= c(1, 3, 1, 6)[as.integer(d$g) + 2*(as.integer(d$h) - 1)])
  f <- glm(y ~ g * h, binomial, d)
  pa <- predictmeans(f, "g", average = "response", adj = "none")
  m <- pa$means
  expect_lt(m$response[1] - 1.96*m$response.std.error[1], 0)          # (the symmetric limit is not a probability)
  expect_true(all(m$response.conf.low > 0))
  s <- m$response.std.error/(m$response*(1 - m$response))
  expect_equal(m$response.conf.low, plogis(qlogis(m$response) - qnorm(0.975)*s), tolerance = 1e-8)
  # one factor only: averaging changes nothing, the limits are the back-transformed ones
  f1 <- glm(y ~ g, binomial, d)
  expect_equal(predictmeans(f1, "g", average = "response")$means$response.conf.low,
               predictmeans(f1, "g")$means$response.conf.low, tolerance = 1e-8)
  # inverse link (decreasing): ordered limits that hold the estimate
  w <- predictmeans(glm(breaks ~ tension, Gamma, warpbreaks), "tension", adj = "none")
  expect_true(all(w$pairs$response.conf.low < w$pairs$response & w$pairs$response < w$pairs$response.conf.high))
  expect_equal(contrastmeans(w, diag(3))$contrasts$response.conf.low, w$means$response.conf.low, tolerance = 1e-10)
  # a log link with bias_adjust: exp(sigma^2/2) times the limits without it
  g <- glmer(incidence ~ period + offset(log(size)) + (1 | herd), family = poisson, data = lme4::cbpp)
  a <- quiet(predictmeans(g, "period", adj = "none"))$pairs
  b <- quiet(predictmeans(g, "period", adj = "none", bias_adjust = TRUE))$pairs
  expect_equal(b$response.conf.low/a$response.conf.low, rep(exp(as.numeric(VarCorr(g)$herd)/2), 6), tolerance = 1e-6)
})

test_that("the pole of 1/y inside a mean's interval: no limits of its differences, with their estimate", {
  skip_on_cran()
  set.seed(2)
  d <- data.frame(g = factor(rep(1:2, each = 5)), y = c(rnorm(5, 0.2, 0.5), rnorm(5, 3, 0.3)))
  p <- quiet(predictmeans(lm(y ~ g, d), "g", trans = predictmeans:::pm_trans_attr(function(x) 1/x, NULL, 0),
                          adj = "none"))$pairs
  expect_true(is.finite(p$response))
  expect_true(is.na(p$response.conf.low))
})

test_that("covariatemeans(contr = ) on the response scale: the band by the search", {
  skip_on_cran()
  d <- data.frame(g = factor(rep(1:2, each = 30)), x = rep(seq(-1, 1, length.out = 30), 2))
  set.seed(3)
  d$y <- rpois(60, exp(0.5 + 0.6*(d$g == 2) + d$x))
  f <- glm(y ~ g * x, poisson, d)
  cv <- quiet(covariatemeans(f, "g", "x", contr = c("1", "2"), contr_scale = "response", plot = FALSE))
  t1 <- cv$pairs
  x <- t1$x[7]
  K <- cbind(1, c(0, 1), x, c(0, x))
  expect_equal(unname(unlist(t1[7, c("response.conf.low", "response.conf.high")])),
               unname(ellipse_limits(K, coef(f), vcov(f), exp)), tolerance = 1e-8)
  # simultaneous: the critical value of the largest |t| of the response-scale differences, at least that of the
  # model scale
  cs <- quiet(covariatemeans(f, "g", "x", contr = c("1", "2"), band = "simultaneous", plot = FALSE))$pairs
  cr <- function(p, i) uniroot(function(q) K_lim(i, q)[2] - p$response.adj.conf.high[i], c(1, 6), tol = 1e-10)$root
  K_lim <- function(i, q) ellipse_limits(cbind(1, c(0, 1), cs$x[i], c(0, cs$x[i])), coef(f), vcov(f), exp, q)
  q_model <- (cs$adj.conf.high[7] - cs$estimate[7])/cs$std.error[7]
  q <- c(cr(cs, 7), cr(cs, 40))
  expect_equal(q[1], q[2], tolerance = 1e-6)
  expect_gte(q[1], q_model - 1e-6)
  expect_equal(cs$response.adj.conf.low[7], K_lim(7, q[1])[1], tolerance = 1e-6)

  # parallel lines: one difference on the model scale (z), but one per x on the response scale. Reference for the
  # critical value: mvtnorm on the correlation of the response-scale differences
  skip_if_not_installed("mvtnorm")
  fp <- glm(y ~ g + x, poisson, d)
  cp <- quiet(covariatemeans(fp, "g", "x", contr = c("1", "2"), band = "simultaneous", plot = FALSE,
                             at = seq(-1, 1, length.out = 9)))$pairs
  expect_equal((cp$adj.conf.high - cp$estimate)/cp$std.error, rep(qnorm(0.975), 9), tolerance = 1e-8)
  Ka <- cbind(1, 0, cp$x)
  Kb <- cbind(1, 1, cp$x)
  G <- exp(drop(Ka %*% coef(fp)))*Ka - exp(drop(Kb %*% coef(fp)))*Kb
  set.seed(1)
  qm <- mvtnorm::qmvnorm(0.95, tail = "both.tails", corr = cov2cor(G %*% vcov(fp) %*% t(G)))$quantile
  got <- vapply(c(1, 9), function(i) uniroot(function(q) ellipse_limits(rbind(Ka[i, ], Kb[i, ]), coef(fp), vcov(fp),
                                                                        exp, q)[2] - cp$response.adj.conf.high[i],
                                             c(1, 6), tol = 1e-10)$root, 0)
  expect_gt(min(got), 2.1)
  expect_equal(got, c(qm, qm), tolerance = 0.02)                    # (10,000 draws)
})

test_that("curve differences on the response scale have their own df", {
  skip_on_cran()
  set.seed(2)
  d <- expand.grid(x = 1:4, A = factor(1:2), blk = factor(1:6))
  d$wp <- interaction(d$A, d$blk)
  d$y <- exp(1 + 0.3*(d$A == 2)*d$x/4 + 0.1*d$x + rnorm(6, 0, 0.6)[d$blk] + rnorm(12, 0, 0.1)[d$wp] + rnorm(48, 0, 0.2))
  m <- lmer(log(y) ~ A*x + (1 | blk/A), d)
  p <- quiet(covariatemeans(m, "A", "x", contr = 1:2, plot = FALSE, at = 1:4))$pairs
  # = the pairs of predictmeans() at the same x
  for (i in c(1, 4)) {
    r <- quiet(predictmeans(m, "A", covariate = c(x = i), adj = "none"))$pairs
    v <- c("response", "response.std.error", "response.df", "response.conf.low", "response.conf.high")
    expect_equal(unlist(p[i, v]), unlist(r[1, v]), tolerance = 1e-8)
  }
  expect_false(isTRUE(all.equal(p$response.df, p$df)))
})

test_that("pm_publish(): with margins on the response scale the table shows that difference and its limits", {
  f <- glm(cbind(y, 40 - y) ~ g, binomial, data.frame(y = c(8, 11, 15), g = factor(1:3)))
  b <- contrastmeans(f, "g", "pairwise", equivalence = c(-0.1, Inf), equivalence_scale = "response")
  p <- paste(utils::capture.output(print(pm_publish(b))), collapse = "\n")
  expect_match(p, "Response scale: contrasts of the back-transformed means, with profile limits.", fixed = TRUE)
  expect_match(p, format(round(b$contrasts$response.conf.low[1], 2), nsmall = 2), fixed = TRUE)
  expect_no_match(p, "Odds ratio")
  # without them the odds ratio, as before
  expect_match(paste(utils::capture.output(print(pm_publish(contrastmeans(f, "g", "pairwise")))), collapse = "\n"),
               "Odds ratio")
})
