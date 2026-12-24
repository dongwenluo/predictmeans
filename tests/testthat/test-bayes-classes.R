## Class probabilities of Bayesian ordinal and categorical fits (R/bayes-families.R) against brms' posterior_epred().

test_that("cumulative (ordinal): latent means, class probabilities and the mean class = posterior_epred()", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("ordinal")
  co <- read_fit("brms-cumulative.rds")
  r <- quiet(predictmeans(co, "temp:contact", adj = "none", mean_type = "prob"))
  data("wine", package = "ordinal", envir = environment())
  nd <- data.frame(temp = factor(c("cold", "warm", "cold", "warm"), levels = levels(wine$temp)),
                   contact = factor(c("no", "no", "yes", "yes"), levels = levels(wine$contact)))
  E <- brms::posterior_epred(co, newdata = nd, re_formula = NA)
  ref <- apply(E, c(2, 3), stats::median)
  key <- match(paste(r$probs$temp, r$probs$contact), paste(nd$temp, nd$contact))
  expect_equal(r$probs$estimate, ref[cbind(key, as.integer(r$probs$class))], tolerance = 1e-10)
  expect_true("odds.ratio" %in% names(r$pairs))
  rm <- quiet(predictmeans(co, "temp:contact", mean_type = "mean_class"))
  mc <- apply(E, 2, function(P) stats::median(P %*% seq_len(ncol(P))))
  expect_equal(rm$probs$estimate, unname(mc[match(paste(rm$probs$temp, rm$probs$contact), paste(nd$temp, nd$contact))]),
               tolerance = 1e-10)
})

test_that("class probabilities: a note when the posterior medians of a mean do not sum to 1", {
  skip_on_cran()
  skip_if_not_installed("brms")
  co <- read_fit("brms-cumulative.rds")
  r <- quiet(predictmeans(co, "temp:contact", mean_type = "prob"))
  s <- tapply(r$probs$estimate, paste(r$probs$temp, r$probs$contact), sum)
  a <- advice(r)
  expect_true("bayes_prob_medians" %in% a$id)
  expect_match(a$text[a$id == "bayes_prob_medians"], format(signif(min(s), 4)), fixed = TRUE)
  expect_false("bayes_prob_medians" %in% advice(quiet(predictmeans(co, "temp:contact", mean_type = "mean_class")))$id)
  # medians that sum to 1 within the printed digits: no note
  p <- structure(data.frame(A = rep(c("a", "b"), each = 3), class = rep(1:3, 2), estimate = c(.2, .3, .5, .1, .4, .5005)),
                 what = "prob")
  expect_null(pm_advice_bayes_prob_sum(p))
  p$estimate[6] <- .48
  expect_match(pm_advice_bayes_prob_sum(p)$text, "sum to 0.98 to 1")
})

test_that("cumulative with an empty cell: probabilities average the observed cells = posterior_epred()", {
  skip_on_cran()
  skip_if_not_installed("brms")
  # wine without warm:yes; the interaction coefficient is not identified (large Rhat) and unused by the means
  co <- read_fit("brms-cumulative-empty.rds")
  expect_warning(r <- predictmeans(co, "temp", mean_type = "prob"), "No data for temp:contact warm:yes")
  lv <- function(v, x) factor(x, levels = levels(co$data[[v]]))
  nd <- data.frame(temp = lv("temp", c("cold", "cold", "warm")), contact = lv("contact", c("no", "yes", "no")))
  E <- brms::posterior_epred(co, newdata = nd, re_formula = NA)
  P <- list(cold = (E[, 1, ] + E[, 2, ]) / 2, warm = E[, 3, ])                  # (warm: its one observed cell)
  ref <- t(sapply(P, function(p) apply(p, 2, stats::median)))
  expect_equal(r$probs$estimate, ref[cbind(as.character(r$probs$temp), as.integer(r$probs$class))], tolerance = 1e-10)
  m <- quiet(predictmeans(co, "temp", mean_type = "mean_class"))$probs
  expect_equal(m$estimate, unname(sapply(P, function(p) stats::median(p %*% 1:5)))[match(m$temp, names(P))],
               tolerance = 1e-10)
})

## E6: the other brms ordinal families (sratio, cratio, acat): class probabilities = posterior_epred()
test_that("sratio, cratio and acat: class probabilities per draw equal posterior_epred()", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("ordinal")
  data("wine", package = "ordinal", envir = environment())
  nd <- data.frame(temp = factor(c("cold", "warm", "cold", "warm"), levels = levels(wine$temp)),
                   contact = factor(c("no", "no", "yes", "yes"), levels = levels(wine$contact)))
  for (f in c("sratio", "cratio", "acat")) {
    co <- read_fit(paste0("brms-", f, ".rds"))
    r <- quiet(predictmeans(co, "temp:contact", mean_type = "prob"))
    E <- brms::posterior_epred(co, newdata = nd, re_formula = NA)
    ref <- apply(E, c(2, 3), stats::median)
    key <- match(paste(r$probs$temp, r$probs$contact), paste(nd$temp, nd$contact))
    expect_equal(r$probs$estimate, ref[cbind(key, as.integer(r$probs$class))], tolerance = 1e-10, label = f)
    expect_match(r$settings$scale, f)
    expect_false("odds.ratio" %in% names(quiet(predictmeans(co, "temp", adj = "none"))$pairs))
    # over contact: each cell's probabilities averaged (the maintainer's decision of 2026-12-01)
    rt <- quiet(predictmeans(co, "temp", mean_type = "prob"))
    Et <- (E[, nd$temp == "cold" & nd$contact == "no", ] + E[, nd$temp == "cold" & nd$contact == "yes", ]) / 2
    expect_equal(rt$probs$estimate[rt$probs$temp == "cold"], unname(apply(Et, 2, stats::median)), tolerance = 1e-10,
                 label = f)
  }
})

test_that("ordinal: latent means x'b - mean(thresholds); population-average class probabilities", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("ordinal")
  co <- read_fit("brms-cumulative.rds")
  r <- quiet(predictmeans(co, "temp:contact", mean_type = "prob", bias_adjust = TRUE))
  A <- as.matrix(co)
  thr <- rowMeans(A[, grep("^b_Intercept\\[", colnames(A))])
  # warm, yes: x'b = b_tempwarm + b_contactyes
  eta <- A[, "b_tempwarm"] + A[, "b_contactyes"]
  i <- which(r$means$temp == "warm" & r$means$contact == "yes")
  expect_equal(r$means$estimate[i], stats::median(eta - thr), tolerance = 1e-10)
  # the native clm latent mean (same centring), close for this data
  data("wine", package = "ordinal", envir = environment())
  cl <- quiet(predictmeans(ordinal::clmm(rating ~ temp + contact + (1 | judge), data = wine), "temp:contact"))
  expect_equal(r$means$estimate, cl$means$estimate, tolerance = 0.1)
  # population-average P(Y = 1) at warm, yes: E_u F(tau_1 - eta - u), u ~ N(0, sd^2), by a fine grid per draw
  sd <- A[, "sd_judge__Intercept"]
  z <- seq(-8, 8, by = 0.01)
  w <- stats::dnorm(z) * 0.01
  p1 <- vapply(seq_len(nrow(A)), function(k) sum(w * stats::plogis(A[k, "b_Intercept[1]"] - eta[k] - sd[k] * z)), 0)
  expect_equal(r$probs$estimate[r$probs$temp == "warm" & r$probs$contact == "yes" & r$probs$class == "1"],
               stats::median(p1), tolerance = 1e-7)
  expect_true(r$settings$bias_adjust)
  expect_null(r$means$response)                                  # (no inverse link of a latent mean)
})

test_that("brms ordinal models with a modelled disc stop", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_installed("ordinal")
  data("wine", package = "ordinal", envir = environment())
  f <- quiet(brms::brm(brms::bf(rating ~ temp + contact, disc ~ temp), data = wine, family = brms::cumulative(),
                   empty = TRUE))                                # (no sampling: the check comes first)
  expect_error(pm_bayes_wrap(f), "disc = 1")
})

test_that("brms categorical(): class probabilities = posterior_epred() averaged over the cells; pairs within class", {
  skip_on_cran()
  skip_if_not_installed("brms")
  # MASS::housing, Sat unordered (dev/bayes/make-test-fits.R, block F1)
  ca <- read_fit("brms-categorical.rds")
  r <- predictmeans(ca, "Infl", adj = "none")
  nd <- expand.grid(Infl = levels(ca$data$Infl), Cont = levels(ca$data$Cont))
  E <- brms::posterior_epred(ca, newdata = nd)                         # S x rows x classes
  P <- sapply(levels(ca$data$Infl), function(l) apply(E[, nd$Infl == l, , drop = FALSE], c(1, 3), mean),
              simplify = "array")                                       # S x classes x Infl
  expect_equal(r$means$response, as.vector(apply(P, c(3, 2), stats::median)), tolerance = 1e-10)
  expect_equal(levels(r$means$Sat), c("Low", "Medium", "High"))
  # pairs within a class: log odds ratios of the class
  lo <- stats::qlogis(P[, "Low", "Low"]) - stats::qlogis(P[, "Low", "Medium"])
  expect_equal(r$pairs$estimate[1], stats::median(lo), tolerance = 1e-10)
  expect_true(all(c("by", "odds.ratio") %in% names(r$pairs)))
  # prob_diff and link
  d <- predictmeans(ca, "Infl", mean_type = "prob_diff", adj = "none")
  expect_equal(d$means$estimate, r$means$response, tolerance = 1e-12)
  expect_equal(d$pairs$estimate[1], stats::median(P[, "Low", "Low"] - P[, "Low", "Medium"]), tolerance = 1e-10)
  l <- predictmeans(ca, "Infl", mean_type = "link")
  A <- as.matrix(ca, variable = c("b_muMedium_Intercept", "b_muMedium_ContHigh"))
  expect_equal(l$means$estimate[1], stats::median(A[, 1] + A[, 2] / 2), tolerance = 1e-10)
  # flat priors: close to nnet::multinom of the same model (Monte Carlo error)
  skip_if_not_installed("nnet")
  data(housing, package = "MASS", envir = environment())
  hs <- transform(housing, Sat = factor(Sat, ordered = FALSE))
  m <- nnet::multinom(Sat ~ Infl + Cont, weights = Freq, data = hs, trace = FALSE)
  expect_equal(r$means$response, predictmeans(m, "Infl")$means$response, tolerance = 0.01)
  expect_error(predictmeans(ca, "Infl", mean_type = "mean_class"), "does not apply to a brms categorical")
})

test_that("brms categorical(): front ends other than predictmeans() stop (one probability per class)", {
  skip_on_cran()
  skip_if_not_installed("brms")
  ca <- read_fit("brms-categorical.rds")
  expect_error(contrastmeans(ca, "Infl", ctrmatrix = rbind(c(1, -1, 0))), "not available for brms categorical")
  expect_error(pm_joint(ca, "Infl"), "not available for brms categorical")
})

test_that("brms categorical() with random effects: typical cluster = posterior_epred(re_formula = NA); bias_adjust", {
  skip_on_cran()
  skip_if_not_installed("brms")
  # simulated, 3 classes, (1 | g) on each class predictor (dev/bayes/make-test-fits.R, block F1 follow-up)
  cr <- read_fit("brms-categorical-re.rds")
  nd <- expand.grid(A = levels(cr$data$A), B = levels(cr$data$B))
  avg <- function(E, A) sapply(levels(nd$A), function(l) apply(E[, A == l, , drop = FALSE], c(1, 3), mean),
                               simplify = "array")
  r0 <- predictmeans(cr, "A")
  E0 <- brms::posterior_epred(cr, newdata = nd, re_formula = NA)
  expect_equal(r0$means$response, as.vector(apply(avg(E0, nd$A), c(3, 2), stats::median)), tolerance = 1e-10)
  expect_match(r0$settings$scale, "random effects at zero")
  # population of clusters: per draw, the quadrature against the mean over a fixed draw of 0 random effects done by
  # hand for one draw and cell (integrate() over the two independent random intercepts)
  r1 <- predictmeans(cr, "A", bias_adjust = TRUE)
  expect_match(r1$settings$scale, "random effects of each draw")
  w <- pm_bayes_wrap(cr)
  sdv <- as.matrix(cr, variable = c("sd_g__muc2_Intercept", "sd_g__muc3_Intercept"))
  X <- cbind(1, 0, 0, 0)                                             # (a1, b1)
  e2 <- drop(w$cat$draws[[1]][1, ] %*% X[1, ])
  e3 <- drop(w$cat$draws[[2]][1, ] %*% X[1, ])
  f1 <- function(u2) vapply(u2, function(a) stats::integrate(function(u3) {
    1 / (1 + exp(e2 + a) + exp(e3 + u3)) * stats::dnorm(u3, 0, sdv[1, 2])
  }, -Inf, Inf, rel.tol = 1e-10)$value, 0) * stats::dnorm(u2, 0, sdv[1, 1])
  p1 <- stats::integrate(f1, -Inf, Inf, rel.tol = 1e-10)$value
  Xg <- matrix(c(1, 0, 0, 0), 1, dimnames = list(NULL, colnames(w$cat$draws[[1]])))
  pp <- pm_bayes_cat_popprob(w, lapply(w$cat$draws, function(d) d[1, , drop = FALSE] %*% t(Xg)), Xg, rows = 1)
  expect_equal(pp[[1]][1, 1], p1, tolerance = 1e-8)
  # two classes: one integral; four classes, the fourth with probability 0: the three-class answer
  eta <- lapply(w$cat$draws, function(d) d[1:3, , drop = FALSE] %*% t(Xg))
  w2 <- w
  w2$cat$dpars <- w$cat$dpars[1]
  p2 <- pm_bayes_cat_popprob(w2, eta[1], Xg, rows = 1:3)
  expect_equal(p2[[2]][, 1], vapply(1:3, function(s) stats::integrate(function(u) {
    stats::plogis(eta[[1]][s, 1] + u) * stats::dnorm(u, 0, sdv[s, 1])
  }, -Inf, Inf, rel.tol = 1e-10)$value, 0), tolerance = 1e-8)
  w4 <- w
  w4$cat$dpars <- c(w$cat$dpars, "muc4")
  p3 <- pm_bayes_cat_popprob(w, eta, Xg, rows = 1:3)
  p4 <- pm_bayes_cat_popprob(w4, c(eta, list(eta[[1]] * 0 - 40)), Xg, rows = 1:3)
  expect_equal(p4[1:3], p3, tolerance = 1e-6)
  expect_lt(max(p4[[4]]), 1e-10)
  expect_error(pm_bayes_cat_popprob(w4, rep(eta[1], 4), Xg), "up to 4 classes")
  # flat-ish priors: close to brms' simulation of new groups (Monte Carlo error of 400 groups)
  set.seed(1)
  G <- 400
  ndg <- nd[rep(seq_len(nrow(nd)), G), ]
  ndg$g <- factor(rep(paste0("new", 1:G), each = nrow(nd)))
  E1 <- brms::posterior_epred(cr, newdata = ndg, allow_new_levels = TRUE, sample_new_levels = "gaussian")
  expect_equal(r1$means$response, as.vector(apply(avg(E1, ndg$A), c(3, 2), stats::median)), tolerance = 0.01)
  expect_error(predictmeans(cr, "A", mean_type = "link", bias_adjust = TRUE), "applies to the class probabilities")
})
