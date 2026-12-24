## MCMCglmm fits through their draws (R/bayes-fits.R): gaussian, categorical, ordinal; us() and idh() structures.

## E9: MCMCglmm through its draws (Sol); data stored in the fit or given
test_that("MCMCglmm: means = emmeans' draws; bias_adjust includes the units variance; data needed", {
  skip_on_cran()
  skip_if_not_installed("MCMCglmm")
  skip_if_not_installed("emmeans")
  skip_if_not_installed("coda")
  d <- lme4::cbpp
  set.seed(1)
  m <- MCMCglmm::MCMCglmm(incidence ~ period, random = ~ herd, family = "poisson", data = d, verbose = FALSE,
                          nitt = 13000, burnin = 3000, thin = 10)
  expect_error(predictmeans(m, "period"), "keeps no data")
  r <- quiet(predictmeans(m, "period", data = d, adj = "none"))
  E <- as.matrix(coda::as.mcmc(emmeans::emmeans(m, ~ period, data = d)))
  expect_equal(r$means$estimate, unname(apply(E, 2, stats::median)), tolerance = 1e-12)
  m$data <- d
  rb <- quiet(predictmeans(m, "period", bias_adjust = TRUE))
  V <- as.matrix(m$VCV)
  B <- as.matrix(m$Sol)
  expect_equal(rb$means$response[1], stats::median(exp(B[, 1] + (V[, "herd"] + V[, "units"]) / 2)), tolerance = 1e-8)
  expect_identical(rownames(predictmeans::varcomp(m)), "herd.(Intercept)")
  expect_match(pm_check(m)$result[1], "1 chains")
  expect_error(R2_model(m), "gaussian models")
})

test_that("MCMCglmm: two-class categorical fits (stored as multinomial); means at units = 0 say so", {
  skip_on_cran()
  skip_if_not_installed("MCMCglmm")
  skip_if_not_installed("emmeans")
  d <- lme4::cbpp
  d$y <- factor(ifelse(d$incidence > 1, "yes", "no"))
  set.seed(1)
  m <- quiet(MCMCglmm::MCMCglmm(y ~ period, family = "categorical", data = d, verbose = FALSE, nitt = 6000,
                            prior = list(R = list(V = 1, fix = 1))))
  r <- quiet(predictmeans(m, "period", data = d))
  E <- as.matrix(emmeans::as.mcmc.emmGrid(emmeans::emmeans(m, ~ period, data = d)))
  expect_equal(r$means$estimate, unname(apply(E, 2, stats::median)), tolerance = 1e-10)
  expect_match(r$settings$back_transform$estimate, "'units' at zero: not the mean")
  expect_equal(pm_draws(m), as.matrix(m$Sol)[, 1:4])
})

test_that("MCMCglmm us() and idh() random structures: varcomp() and the variance at a row z' Sigma z", {
  skip_on_cran()
  skip_if_not_installed("MCMCglmm")
  d <- lme4::sleepstudy
  pr <- list(G = list(G1 = list(V = diag(2), nu = 2)), R = list(V = 1, nu = 0.002))
  set.seed(4411)
  fit <- function(r) {
    m <- quiet(MCMCglmm::MCMCglmm(Reaction ~ Days, random = r, data = d, prior = pr, verbose = FALSE, nitt = 6000,
                              burnin = 1000, thin = 5))
    m$data <- d
    m
  }
  mu <- fit(~ us(1 + Days):Subject)
  mi <- fit(~ idh(1 + Days):Subject)
  V <- mu$VCV
  vu <- predictmeans::varcomp(mu)
  expect_equal(rownames(vu), c("Subject.(Intercept)", "Subject.Days.(Intercept)", "Subject.Days", "residual"))
  expect_equal(vu[1:3, "vcov"], c(stats::median(V[, "(Intercept):(Intercept).Subject"]),
                                  stats::median(V[, "(Intercept):Days.Subject"]),
                                  stats::median(V[, "Days:Days.Subject"])), tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(rownames(predictmeans::varcomp(mi)), c("Subject.(Intercept)", "Subject.Days", "residual"))
  K <- cbind("(Intercept)" = 1, Days = c(0, 4.5, 9))
  zv <- pm_bayes_zvar(pm_bayes_wrap(mu), K)
  hand <- sapply(K[, 2], function(x) V[, "(Intercept):(Intercept).Subject"] + 2 * x * V[, "(Intercept):Days.Subject"] +
                   x^2 * V[, "Days:Days.Subject"])
  expect_equal(zv, unname(hand), tolerance = 1e-12, ignore_attr = TRUE)
  expect_s3_class(R2_model(mu), "pm_bayes_r2")
  # outside reference: lme4 of the same model (weak priors; a posterior median of a variance is skewed: 35%)
  lv <- as.data.frame(lme4::VarCorr(lme4::lmer(Reaction ~ Days + (Days | Subject), d)))
  expect_equal(vu["Subject.Days", "vcov"], lv$vcov[2], tolerance = 0.35)
  expect_error(predictmeans::varcomp(fit(~ corg(1 + Days):Subject)), "this fit uses corg()", fixed = TRUE)
})

test_that("MCMCglmm ordinal: class probabilities on the latent sd sqrt(1 + units) (= predict.MCMCglmm's formula)", {
  skip_on_cran()
  skip_if_not_installed("MCMCglmm")
  data(wine, package = "ordinal", envir = environment())
  pr <- list(R = list(V = 1, fix = 1), G = list(G1 = list(V = 1, nu = 0.002)))
  set.seed(4411)
  m <- quiet(MCMCglmm::MCMCglmm(rating ~ temp * contact, random = ~ judge, family = "ordinal", data = wine, prior = pr,
                            verbose = FALSE, nitt = 8000, burnin = 2000, thin = 6))
  m$data <- wine
  r <- quiet(predictmeans(m, "temp:contact", mean_type = "prob"))
  rp <- quiet(predictmeans(m, "temp:contact", mean_type = "mean_class", bias_adjust = TRUE))
  i <- match(paste(r$means$temp, r$means$contact), paste(wine$temp, wine$contact))
  X <- stats::model.matrix(~ temp * contact, wine)[i, ]
  eta <- m$Sol[, 1:4] %*% t(X)
  cp <- cbind(-Inf, 0, m$CP, Inf)
  pcl <- function(s) lapply(1:5, function(k) stats::pnorm(cp[, k + 1] - eta, sd = s) - stats::pnorm(cp[, k] - eta, sd = s))
  Pt <- pcl(sqrt(1 + m$VCV[, "units"]))                                 # (a typical judge)
  ref <- unlist(lapply(seq_len(4), function(j) vapply(Pt, function(p) stats::median(p[, j]), 0)))
  expect_equal(r$probs$estimate, ref, tolerance = 1e-10)
  Pp <- pcl(sqrt(1 + rowSums(m$VCV)))                                   # (averaged over judges: predict(marginal = ))
  E <- Reduce(`+`, Map(`*`, Pp, 1:5))
  expect_equal(rp$probs$estimate, apply(E, 2, stats::median), tolerance = 1e-6, ignore_attr = TRUE)
  expect_match(r$settings$scale, "sqrt(1 + units)", fixed = TRUE)
  # outside references: predict.MCMCglmm(type = "response", marginal = ~ judge) (the mean class scored 0, ..., K - 1,
  # averaged over judges) and the latent difference on the probit scale against ordinal::clm(link = "probit")
  mp <- quiet(MCMCglmm::MCMCglmm(rating ~ temp * contact, random = ~ judge, family = "ordinal", data = wine, prior = pr,
                             verbose = FALSE, nitt = 8000, burnin = 2000, thin = 6, pr = TRUE))
  pe <- stats::predict(mp, type = "response", marginal = ~ judge)
  cp <- cbind(-Inf, 0, mp$CP, Inf)
  eta <- mp$Sol[, 1:4] %*% t(X)
  s <- sqrt(1 + rowSums(mp$VCV))
  Em <- Reduce(`+`, lapply(1:5, function(k) {
    (k - 1) * (stats::pnorm(cp[, k + 1] - eta, sd = s) - stats::pnorm(cp[, k] - eta, sd = s))
  }))
  expect_equal(unname(colMeans(Em)), unname(pe[i, 1]), tolerance = 1e-10)
  set.seed(4411)
  m0 <- quiet(MCMCglmm::MCMCglmm(rating ~ temp + contact, family = "ordinal", data = wine,
                             prior = list(R = list(V = 1, fix = 1)), verbose = FALSE, nitt = 13000, burnin = 3000,
                             thin = 10))
  m0$data <- wine
  d0 <- quiet(predictmeans(m0, "temp", adj = "none"))$pairs$estimate
  dc <- stats::coef(ordinal::clm(rating ~ temp + contact, data = wine, link = "probit"))[["tempwarm"]]
  expect_equal(abs(d0), dc, tolerance = 0.1)
  # 'units' not fixed: the latent scale is not identified
  mu0 <- quiet(MCMCglmm::MCMCglmm(rating ~ temp, family = "ordinal", data = wine, verbose = FALSE, nitt = 1500,
                              burnin = 500))
  mu0$data <- wine
  expect_error(quiet(predictmeans(mu0, "temp")), "not fixed")
})
