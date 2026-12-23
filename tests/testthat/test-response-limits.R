## Profile limits of contrasts of back-transformed means (R/response-limits.R), 2026-12-23. References: brute-force
## searches over the means' confidence region (ellipse_limits(), region_limits(), helper-common.R), exact binomial miss
## rates, properties that must hold.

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
  k <- seq_len(nrow(g))
  sed <- sqrt(rowSums((se*p*(1 - p))^2))
  d <- predictmeans:::pm_dist_pairs(list(m = qlogis(c(p)), s = c(se), h = plogis), k, k + nrow(g), 0*k)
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
    d <- predictmeans:::pm_dist_contrasts(list(m = m, s = s, h = plogis), R*tcrossprod(s), rbind(cc))
    got <- c(d(2, "lower"), d(2, "upper"))
    expect_true(all(got >= c(-min(y), max(y))*(1 - 1e-9)))       # never less than any point found
    expect_equal(got, c(-min(y), max(y)), tolerance = 0.02)      # (10,000 random points come this near)
  }
  # correlation 0.99 and a saturated logit: against the angle search
  for (m2 in c(-1, 0.4, 3)) {
    K <- diag(2)
    V <- matrix(c(0.64, 0.99*0.8*0.6, 0.99*0.8*0.6, 0.36), 2)
    w <- list(m = c(0.2, m2), s = c(0.8, 0.6), h = plogis)
    d <- predictmeans:::pm_dist_pairs(w, 1, 2, V[1, 2])
    est <- plogis(0.2) - plogis(m2)
    expect_equal(c(est - d(2.5, "lower"), est + d(2.5, "upper")), ellipse_limits(K, w$m, V, plogis, 2.5),
                 tolerance = 1e-7)
  }
})

test_that("means on a flat part of the inverse link: the search does not stop there (review of 6580071..ffc92ea)", {
  # probit and cloglog probabilities of 1 to double precision: the slope of h is exactly 0 at both means
  set.seed(7)
  d <- data.frame(g = factor(rep(1:2, 15)), x = runif(30, 0, 10))
  d$y <- rbinom(30, 1, pnorm(-2.5 + 0.5*d$x + 0.6*(d$g == 2)))
  for (l in c("probit", "cloglog", "logit", "cauchit")) {
    m <- quiet(glm(y ~ g + x, binomial(l), d))
    p <- quiet(predictmeans(m, "g", covariate = c(x = 9.5), equivalence = c(-0.1, 0.1),
                            equivalence_scale = "response"))$pairs
    ref <- ellipse_limits(cbind(1, 0:1, 9.5), coef(m), vcov(m), m$family$linkinv)
    expect_equal(c(p$response.conf.low, p$response.conf.high), ref, tolerance = 1e-6)
    expect_true(ref[1] < -0.1 && p$p.equiv > 0.025)              # (was limits 0 to 0 and p.equiv = 0)
  }
})

test_that("contrasts of means with a singular covariance, and where the gradient is 0: brute force", {
  skip_on_cran()
  # the interaction contrast of an additive model: 0 on the link scale, not on the response scale
  dd <- data.frame(A = factor(c(1, 1, 2, 2)), B = factor(c(1, 2, 1, 2)), y = 4)
  K <- model.matrix(~ A + B, dd)
  cc <- c(1, -1, -1, 1)
  set.seed(1)
  for (f in list(glm(y ~ A + B, poisson, dd), glm(cbind(y, 20 - y) ~ A + B, binomial, dd))) {
    r <- quiet(contrastmeans(f, "A:B", rbind(cc), equivalence = 0.01, equivalence_scale = "response"))$contrasts
    expect_equal(c(r$response.conf.low, r$response.conf.high), region_limits(K, coef(f), vcov(f), cc, f$family$linkinv),
                 tolerance = 1e-5)
    expect_gt(r$p.equiv, 0.1)                                    # (was 0)
    expect_true(is.na(r$response.std.error))                     # (the delta method has none: the slope is 0)
  }
  # random fits: several links, correlations and large SEs; several local maxima
  set.seed(9)
  hs <- list(plogis, pnorm, binomial("cloglog")$linkinv, exp, function(x) -atan(x))
  Ks <- list(K, cbind(1, 0:2), diag(3), diag(4), diag(4))
  cs <- list(cc, c(1, -2, 1), c(1, -0.5, -0.5), cc, rep(0.25, 4))
  for (i in 1:25) {
    h <- hs[[(i - 1) %/% 5 + 1]]
    j <- (i - 1) %% 5 + 1
    p <- ncol(Ks[[j]])
    b <- rnorm(p)
    V <- tcrossprod(matrix(rnorm(p^2), p)*runif(1, 0.2, 0.8))
    Vm <- Ks[[j]] %*% V %*% t(Ks[[j]])
    m <- drop(Ks[[j]] %*% b)
    d <- predictmeans:::pm_dist_contrasts(list(m = m, s = sqrt(diag(Vm)), h = h), Vm, rbind(cs[[j]]))
    est <- sum(cs[[j]]*h(m))
    ref <- region_limits(Ks[[j]], b, V, cs[[j]], h, 2)
    expect_lt(max(c(1, -1)*(c(est - d(2, "lower"), est + d(2, "upper")) - ref))/diff(ref), 1e-5)     # never short
    expect_equal(c(est - d(2, "lower"), est + d(2, "upper")), ref, tolerance = 1e-3)
  }
})

test_that("a transformation that turns, and bias_adjust: the limits of the means table and of brute force", {
  skip_on_cran()
  set.seed(2)
  e <- data.frame(b = factor(rep(1:6, each = 3)), g = factor(rep(1:3, 6)))
  e$y <- rnorm(6)[e$b] + c(0, 0.5, 1)[e$g] + rnorm(18, 0, 0.5)
  l <- lmer(y ~ g + (1 | b), e)
  K <- cbind(1, c(0, 1, 0), c(0, 0, 1))
  p <- quiet(predictmeans(l, "g", adj = "none", trans = function(x) x^2, vcov_adjust = FALSE))$pairs
  df <- if (is.null(p$response.df)) p$df else p$response.df
  for (i in 1:3) {
    ij <- list(1:2, c(1, 3), 2:3)[[i]]
    expect_equal(c(p$response.conf.low[i], p$response.conf.high[i]),
                 ellipse_limits(K[ij, ], fixef(l), vcov(l), function(x) x^2, qt(0.975, df[i])), tolerance = 1e-6)
  }
  # sqrt response with bias_adjust: E (eta + u)^2 = eta^2 + sigma^2, eta not below 0
  set.seed(3)
  s <- data.frame(g = factor(rep(1:3, each = 4)))
  s$y <- pmax(rnorm(12, c(0.3, 0.6, 1.2)[s$g], 0.25), 0.01)^2
  f <- lm(sqrt(y) ~ g, s)
  r <- quiet(predictmeans(f, "g", adj = "none", bias_adjust = TRUE))
  sg <- summary(f)$sigma
  hb <- function(m) pmax(m, 0)^2 + sg^2
  expect_equal(r$means$response, hb(r$means$estimate), tolerance = 1e-6)
  expect_equal(c(r$pairs$response.conf.low[1], r$pairs$response.conf.high[1]),
               ellipse_limits(K[1:2, ], coef(f), vcov(f), hb, qt(0.975, 9)), tolerance = 1e-5)
  one <- quiet(contrastmeans(r, "g", diag(3)))$contrasts
  expect_equal(one$response.conf.low, r$means$response.conf.low, tolerance = 1e-6)
  expect_equal(one$response.conf.high, r$means$response.conf.high, tolerance = 1e-6)
})

test_that("class probabilities: the pairs' differences with profile limits, estimate and SE those of prob_diff", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  skip_if_not_installed("MASS")
  m <- nnet::multinom(Sat ~ Infl + Type, weights = Freq, data = MASS::housing, trace = FALSE, reltol = 1e-12)
  a <- quiet(predictmeans(m, "Infl", adj = "none"))
  b <- quiet(predictmeans(m, "Infl", adj = "none", mean_type = "prob_diff"))$pairs
  expect_equal(a$pairs$response, b$estimate, tolerance = 1e-8)
  expect_equal(a$pairs$response.std.error, b$std.error, tolerance = 1e-8)
  expect_identical(a$pairs$response.conf.low > 0 | a$pairs$response.conf.high < 0, a$pairs$p.value < 0.05)
  # the same from the saved result, margins on the probability scale too
  k <- quiet(contrastmeans(a, "pairwise", equivalence = 0.05, equivalence_scale = "response"))$contrasts
  v <- c("response", "response.std.error", "response.conf.low", "response.conf.high")
  expect_equal(k[v], a$pairs[v], tolerance = 1e-7, ignore_attr = TRUE)
  expect_equal(k$p.equiv, quiet(predictmeans(m, "Infl", adj = "none", equivalence = 0.05,
                                             equivalence_scale = "response"))$pairs$p.equiv, tolerance = 1e-7)
  # few observations: the limits are those of the logits' own confidence region (one binomial per group)
  y <- data.frame(k = factor(rep(c("a", "b"), c(3, 17)), levels = c("a", "b", "c")), g = "1")
  y <- rbind(y, data.frame(k = factor(rep(c("a", "b", "c"), c(9, 7, 4))), g = "2"))
  y$k[4] <- "c"
  y$g <- factor(y$g)
  p <- quiet(predictmeans(nnet::multinom(k ~ g, y, trace = FALSE, reltol = 1e-14), "g", adj = "none"))$pairs
  s <- glm((k == "a") ~ g, binomial, y, epsilon = 1e-12)                     # (saturated: the same probabilities)
  expect_equal(unname(unlist(p[1, c("response.conf.low", "response.conf.high")])),
               ellipse_limits(cbind(1, 0:1), coef(s), vcov(s), plogis), tolerance = 1e-4)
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
  id <- predictmeans:::pm_dist_pairs(list(m = c(e, 0, 0), s = c(s, 0.3, 0.3), h = function(x) x), 1:2, 3:4, c(0, 0))
  sd <- sqrt(s^2 + 0.09)
  expect_equal(id(c(2, 2), "lower"), 2*sd, tolerance = 1e-12)
  expect_equal(predictmeans:::pm_response_tost(e, sd, 9, c(-1, 1), id), predictmeans:::pm_tost(e, sd, 9, c(-1, 1)),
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
  # average = "response" with the inverse link: the limits on 1/mu, SE of 1/mu = SE/mu^2; none, with the message,
  # where they reach across 0 (before: estimate +- t SE, without a word)
  set.seed(8)
  g <- data.frame(a = factor(rep(1:2, each = 12)), b = factor(rep(1:3, 8)))
  g$y <- rgamma(24, 1.2, 1.2/c(1, 3)[g$a])
  m <- glm(y ~ a * b, Gamma, g)
  r <- predictmeans(m, "a", average = "response")$means
  s <- r$response.std.error/r$response^2
  expect_equal(r$response.conf.high, 1/(1/r$response - qt(0.975, 18)*s), tolerance = 1e-8)
  expect_message(r <- predictmeans(m, "a", average = "response", conf_level = 0.99999), "pole of 1/y", fixed = TRUE)
  expect_true(all(is.na(r$means$response.conf.low)))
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
