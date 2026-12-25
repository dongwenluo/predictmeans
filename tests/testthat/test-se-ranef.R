oats_se <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  d
}

test_that("conditional SEs are lme4's condVar (1.x numbers)", {
  d <- oats_se()
  fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = d)
  pv <- lme4::ranef(fm, condVar = TRUE)
  l <- as.list(se_ranef(fm, type = "conditional"))
  for (g in names(pv)) expect_equal(unname(l[[g]][, 1]), sqrt(attr(pv[[g]], "postVar")[1, 1, ]), tolerance = 1e-8)
  # correlated slopes
  f2 <- lme4::lmer(Reaction ~ Days + (Days | Subject), lme4::sleepstudy)
  c2 <- as.list(se_ranef(f2, "Subject", type = "conditional"))
  pv2 <- attr(lme4::ranef(f2, condVar = TRUE)$Subject, "postVar")
  expect_equal(unname(c2), t(sapply(1:18, function(j) sqrt(diag(pv2[, , j])))), tolerance = 1e-8)
  expect_equal(colnames(c2), c("(Intercept)", "Days"))
})

test_that("prediction SEs are the inverse of the mixed model equations", {
  d <- oats_se()
  fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = d)
  X <- as.matrix(lme4::getME(fm, "X"))
  Z <- as.matrix(lme4::getME(fm, "Z"))
  vc <- as.data.frame(lme4::VarCorr(fm))
  G <- diag(rep(vc$vcov[1:2], c(18, 6)))
  s2 <- vc$vcov[3]
  W <- cbind(X, Z)
  M <- crossprod(W) / s2 + rbind(matrix(0, ncol(X), ncol(W)), cbind(matrix(0, ncol(Z), ncol(X)), solve(G)))
  C <- solve(M)
  se_dense <- sqrt(diag(C)[-seq_len(ncol(X))])
  r <- se_ranef(fm, vcov_adjust = FALSE)
  expect_equal(r$std.error, unname(se_dense), tolerance = 1e-8)
  rc <- se_ranef(fm, type = "conditional")
  expect_true(all(r$std.error >= rc$std.error - 1e-10))
  expect_s3_class(r, "pm_ranef")
  expect_named(as.data.frame(r), c("group", "level", "term", "estimate", "std.error", "conf.low", "conf.high"))
  expect_equal(generics::tidy(r), as.data.frame(r))
  expect_equal(attr(r, "settings")$type, "prediction")
  expect_output(print(r), "prediction error SE, variance parameters taken as known; 95% normal")
})

test_that("the default allows for the estimated variances: closed form, by hand, two terms, predicted values", {
  set.seed(2)
  d <- data.frame(g = gl(8, 4))
  d$y <- 10 + rnorm(8, 0, 1.2)[d$g] + rnorm(32)
  ctl <- lme4::lmerControl(optCtrl = list(xtol_abs = 1e-10, ftol_abs = 1e-12))
  k <- re_one_way(d)
  r <- se_ranef(lme4::lmer(y ~ 1 + (1 | g), d, control = ctl))
  expect_equal(r$estimate, k$estimate, tolerance = 1e-5)
  expect_equal(r$std.error, k$se, tolerance = 1e-5)
  expect_equal(r$df, k$df, tolerance = 1e-4)
  expect_equal(r$conf.high, r$estimate + qt(0.975, r$df) * r$std.error)
  expect_named(tidy(r), c("group", "level", "term", "estimate", "std.error", "df", "conf.low", "conf.high"))
  expect_true(attr(r, "settings")$vcov_adjust)
  expect_output(print(r), "allows for the estimated variance parameters; 95% t prediction intervals")
  # y in other units
  s <- se_ranef(lme4::lmer(I(1000 * y) ~ 1 + (1 | g), d, control = ctl))
  expect_equal(s$std.error, 1000 * r$std.error, tolerance = 1e-4)
  expect_equal(s$df, r$df, tolerance = 1e-4)
  skip_on_cran()
  # lme gives the same, for every term, alone or together
  o <- oats_se()[-c(3, 17, 40), ]
  l <- lme4::lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = o, control = ctl)
  m <- nlme::lme(yield ~ nitro * Variety, random = ~ 1 | Block / Variety, data = o,
                 control = nlme::lmeControl(msTol = 1e-12, tolerance = 1e-12))
  a <- as.data.frame(se_ranef(l, predict = TRUE))
  b <- as.data.frame(se_ranef(m, predict = TRUE))
  num <- names(a)[4:12]
  expect_true(all(c("df", "prediction.df") %in% num))
  expect_equal(a[order(a$estimate), num], b[order(b$estimate), num], tolerance = 1e-4, ignore_attr = TRUE)
  for (g in unique(a$group)) {
    expect_equal(as.data.frame(se_ranef(l, g, predict = TRUE)), a[a$group == g, ], ignore_attr = TRUE)
  }
  # weights, an offset, random slopes and a crossed term
  s <- lme4::sleepstudy[-c(2, 13, 44:46), ]
  s$w <- rep_len(c(0.5, 1, 2), nrow(s))
  l <- lme4::lmer(Reaction ~ Days + offset(3 * Days) + (Days | Subject) + (1 | Days), s, weights = w, control = ctl)
  v <- lapply(lme4::VarCorr(l), function(z) z[lower.tri(z, TRUE)])
  Z <- as.matrix(lme4::getME(l, "Z"))
  L <- rbind(cbind(matrix(0, 46, 2), diag(46)), cbind(1, mean(s$Days), diag(46)[seq(1, 35, 2), ]))
  G <- function(t) as.matrix(Matrix::bdiag(diag(18) %x% matrix(t[c(1, 2, 2, 3)], 2), t[4] * diag(10)))
  k <- re_hand_mse(c(v$Subject, v$Days, sigma(l)^2), G, function(t) t[5] * diag(1/s$w), lme4::getME(l, "X"), Z,
                   s$Reaction - 3 * s$Days, L)
  a <- as.data.frame(se_ranef(l, predict = TRUE))
  p <- which(a$group == "Subject" & a$term == "(Intercept)")
  expect_equal(c(a$estimate, a$prediction[p]), k$estimate, tolerance = 1e-5)
  expect_equal(c(a$std.error, a$prediction.std.error[p]), k$se, tolerance = 1e-4)
  expect_equal(c(a$df, a$prediction.df[p]), k$df, tolerance = 1e-3)
})

test_that("the default for lme with random slopes, AR(1) errors and a variance per group equals the hand calculation", {
  skip_on_cran()
  d <- as.data.frame(nlme::Orthodont)[-c(5, 22, 40, 41), ]
  m <- nlme::lme(distance ~ age * Sex, random = ~ I(age - 11) | Subject, correlation = nlme::corAR1(0.2, ~ 1 | Subject),
                 weights = nlme::varIdent(form = ~ 1 | Sex), data = d,
                 control = nlme::lmeControl(opt = "optim", tolerance = 1e-9, reltol = 1e-14))
  f <- pm_nlme_reml(m)
  Z <- as.matrix(attr(f$Srel, "Zs")$Subject$Z)
  th <- f$th0
  # (theta by its deviations from the estimates, so that a parameter near 0 has a step of its own)
  at <- function(t) th + t - 1
  G <- function(t) exp(2 * at(t)[f$k]) * diag(27) %x% as.matrix(attr(f$Srel, "pieces")(at(t)[-f$k], "D")$D$Subject)
  R <- function(t) as.matrix(f$Sig(at(t))) - Z %*% G(t) %*% t(Z)
  k <- re_hand_mse(rep(1, length(th)), G, R, f$X, Z, d$distance, cbind(matrix(0, 54, 4), diag(54)))
  a <- se_ranef(m)
  expect_equal(a$estimate, k$estimate, tolerance = 1e-6)
  expect_equal(a$std.error, k$se, tolerance = 1e-4)
  expect_equal(a$df, k$df, tolerance = 1e-3)
  # X with nearly collinear columns: the same effects (years near 2000: nlme's own optimiser gave up on 3 of 40 like
  # data sets)
  d$year <- 200 + d$age
  expect_false(is.null(pm_x_basis(model.matrix(~ year + I(year^2), d))))
  ctrl <- nlme::lmeControl(opt = "optim")
  e <- lapply(list(distance ~ year + I(year^2), distance ~ age + I(age^2)), function(z) {
    fit <- eval(bquote(nlme::lme(.(z), random = ~ 1 | Subject, data = d, control = ctrl)))
    as.data.frame(se_ranef(fit, predict = TRUE))[4:12]
  })
  expect_equal(e[[1]], e[[2]], tolerance = 1e-4)
})

test_that("where the variance parameters stay known: ML fits (advice), GLMMs, conditional SEs; a variance at zero", {
  skip_on_cran()
  o <- oats_se()
  l <- lme4::lmer(yield ~ nitro + (1 | Block), data = o)
  ml <- list(lme4::refitML(l), nlme::lme(yield ~ nitro, random = ~ 1 | Block, data = o, method = "ML"))
  for (m in ml) {
    r <- se_ranef(m)
    expect_false("df" %in% names(r))
    expect_match(advice(r)$text[advice(r)$id == "blup_se_unadjusted"], "too small.*fit it by REML")
    expect_error(se_ranef(m, vcov_adjust = TRUE), "needs a fit by REML; this one is by ML")
    expect_false("blup_se_unadjusted" %in% advice(se_ranef(m, vcov_adjust = FALSE))$id)
  }
  g <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial, data = lme4::cbpp)
  expect_false("df" %in% names(se_ranef(g)))
  expect_false("blup_se_unadjusted" %in% advice(se_ranef(g))$id)
  expect_error(se_ranef(g, vcov_adjust = TRUE), "needs a fit by lmer, lme, dwreml")
  expect_error(se_ranef(l, type = "conditional", vcov_adjust = TRUE), "type = \"prediction\"", fixed = TRUE)
  expect_false("df" %in% names(se_ranef(l, type = "conditional")))
  # gaussian semireg fits have the default too
  o$n0 <- as.numeric(as.character(o$nitro))
  s <- semireg(yield ~ Variety + s(n0, k = 4) + (1 | Block), data = o)
  expect_equal(se_ranef(s, "Block"), se_ranef(s$semer, "Block"), ignore_attr = TRUE)
  expect_true(all(is.finite(se_ranef(s, "Block")$df)))
  # one variance at zero: its effects are 0; the other term keeps its SEs
  set.seed(3)
  d <- expand.grid(t = gl(3, 1), b = gl(6, 1), r = 1:2)
  d$y <- rnorm(36) + rnorm(18)[interaction(d$t, d$b)]
  r <- quiet(se_ranef(lme4::lmer(y ~ t + (1 | b) + (1 | b:t), d)))
  a <- quiet(se_ranef(lme4::lmer(y ~ t + (1 | b:t), d)))
  expect_true(all(is.infinite(r$df[r$group == "b"])))
  expect_equal(r$conf.low[r$group == "b"], rep(0, 6), tolerance = 1e-3)
  expect_equal(r$std.error[r$group == "b:t"], a$std.error, tolerance = 1e-3)
  expect_equal(r$df[r$group == "b:t"], a$df, tolerance = 1e-2)
  # the correction could not be computed
  local_mocked_bindings(pm_vcov_kr = function(...) stop("no covariance", call. = FALSE), .package = "predictmeans")
  r <- se_ranef(l)
  expect_equal(as.data.frame(r), as.data.frame(se_ranef(l, vcov_adjust = FALSE)))
  expect_match(advice(r)$text[advice(r)$id == "blup_se_unadjusted"], "no covariance")
})

test_that("lme and lmer agree; lme with corAR1 runs", {
  d <- oats_se()
  fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = d)
  m <- nlme::lme(yield ~ nitro * Variety, random = ~ 1 | Block / Variety, data = d)
  a <- se_ranef(fm, predict = TRUE)
  b <- se_ranef(m, predict = TRUE)
  key <- function(x, g) x[x$group == g, ]
  expect_equal(key(b, "Block")$std.error, key(a, "Block")$std.error, tolerance = 1e-4)
  expect_equal(sort(key(b, "Variety")$prediction), sort(key(a, "Variety:Block")$prediction), tolerance = 1e-4)
  expect_equal(key(b, "Block")$estimate, unname(nlme::ranef(m)$Block[, 1]), tolerance = 1e-6)
  expect_equal(se_ranef(m, "Block", type = "conditional")$std.error,
               se_ranef(fm, "Block", type = "conditional")$std.error, tolerance = 1e-4)
  d2 <- lme4::sleepstudy
  m2 <- nlme::lme(Reaction ~ Days, random = ~ 1 | Subject, correlation = nlme::corAR1(), data = d2)
  r2 <- se_ranef(m2, type = "prediction")
  expect_equal(r2$estimate, unname(nlme::ranef(m2)[, 1]), tolerance = 1e-6)
  expect_true(all(r2$std.error >= se_ranef(m2, type = "conditional")$std.error - 1e-10))
})

test_that("predict adds the fixed part: overall mean for Block, the Variety mean for Block:Variety", {
  d <- oats_se()
  fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = d)
  pm <- predictmeans(fm, "Variety", vcov_adjust = FALSE)$means
  r <- se_ranef(fm, predict = TRUE)
  bl <- r[r$group == "Block", ]
  expect_equal(bl$prediction - bl$estimate, rep(mean(pm$estimate), 6), tolerance = 1e-8)
  bv <- r[r$group == "Variety:Block", ]
  v <- sub(":.*", "", bv$level)
  expect_equal(bv$prediction - bv$estimate, pm$estimate[match(v, pm$Variety)], tolerance = 1e-8)
  expect_true(all(bv$prediction.std.error > 0))
  expect_error(se_ranef(fm, "Plot"), "\"Variety:Block\", \"Block\"")
  expect_output(str(se_ranef(fm)), "'data.frame'")                  # (str() reads as.list(x), here the 1.x list)
  expect_equal(dim(as.list(se_ranef(fm, "Block"))), c(6L, 1L))
})

test_that("crossed terms, zero variance, glmer, glmmTMB, semireg, and models without random effects", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- oats_se()
  fc <- lme4::lmer(yield ~ nitro + (1 | Block) + (1 | Variety), data = d)
  rc <- se_ranef(fc)
  expect_setequal(unique(rc$group), c("Block", "Variety"))
  expect_true("few_re_levels" %in% advice(rc)$id)
  set.seed(1)
  d$y0 <- d$yield + rnorm(72, 0, 0.01) - ave(d$yield, d$Block)
  f0 <- suppressMessages(lme4::lmer(y0 ~ Variety + (1 | Block), data = d))
  r0 <- se_ranef(f0)
  expect_true("variance_at_zero" %in% advice(r0)$id)
  expect_equal(r0$std.error, rep(0, 6), tolerance = 1e-6)
  # glmer: link and response
  gm <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial, data = lme4::cbpp)
  g <- se_ranef(gm, predict = TRUE)
  pv <- attr(lme4::ranef(gm, condVar = TRUE)$herd, "postVar")[1, 1, ]
  # lme4's condVar for glmer moves with its version (1e-6 with lme4 2.x, 3e-5 with 1.1-35)
  expect_equal(se_ranef(gm, type = "conditional")$std.error, sqrt(pv), tolerance = 1e-4)
  expect_true(all(g$std.error >= sqrt(pv) - 1e-10))
  expect_equal(g$response, plogis(g$prediction))
  expect_true(all(c("response.std.error", "response.conf.low", "response.conf.high") %in% names(g)))
  expect_match(attr(g, "settings")$scale, "logit")
  # glmmTMB: us and ar1
  t1 <- glmmTMB::glmmTMB(yield ~ nitro * Variety + (1 | Block / Variety), data = d, REML = TRUE)
  a1 <- se_ranef(t1)
  a0 <- se_ranef(lme4::lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = d), vcov_adjust = FALSE)
  expect_equal(sort(a1$std.error), sort(a0$std.error), tolerance = 1e-3)
  s <- lme4::sleepstudy
  s$t <- factor(s$Days)
  t2 <- glmmTMB::glmmTMB(Reaction ~ Days + (Days | Subject), data = s)
  t3 <- glmmTMB::glmmTMB(Reaction ~ Days + ar1(t + 0 | Subject), data = s)
  r2 <- se_ranef(t2)
  r3 <- se_ranef(t3)
  expect_equal(nrow(r2), 36)
  expect_equal(nrow(r3), 180)
  expect_true(all(is.finite(r3$std.error) & r3$std.error > 0))
  cv <- attr(glmmTMB::ranef(t2)$cond$Subject, "condVar")
  expect_equal(as.list(se_ranef(t2, type = "conditional"))$Subject[, 2], sqrt(cv[2, 2, ]), ignore_attr = TRUE, tolerance = 1e-6)
  # semireg
  d$n0 <- d$nitro0 <- as.numeric(as.character(d$nitro))
  sm <- semireg(yield ~ Variety + s(n0, k = 4) + (1 | Block), data = d)
  rs <- se_ranef(sm, "Block", predict = TRUE)
  expect_equal(rs$estimate, unname(lme4::ranef(sm$semer)$Block[, 1]), tolerance = 1e-6)
  expect_true(all(is.finite(rs$prediction.std.error)))
  # no random effects
  expect_error(se_ranef(nlme::gls(yield ~ Variety, data = d)), "random effects")
  expect_error(se_ranef(lm(yield ~ Variety, data = d)), "random effects")
  expect_error(se_ranef(aov(yield ~ Variety + Error(Block), data = d)), "strata")
})

test_that("prediction SEs equal SAS PROC MIXED Std Err Pred (unbalanced oats, dev/sas/se-ranef.sas)", {
  sas <- readRDS(test_path("_data", "se-ranef-sas.rds"))
  O <- data.frame(nlme::Oats)
  O$Block <- as.character(O$Block)
  O$Variety <- sub("Golden Rain", "GoldenRain", as.character(O$Variety))
  O$nitro <- format(O$nitro, nsmall = 1)
  drop <- with(O, (Block == "I" & Variety == "Marvellous") | (Block == "III" & Variety == "Victory" & nitro == "0.4") |
                  (Block == "V" & Variety == "GoldenRain" & nitro == "0.0") | (Block == "VI" & Variety == "Victory" & nitro == "0.6"))
  D <- O[!drop, c("Block", "Variety", "nitro", "yield")]
  D[] <- lapply(D, function(v) if (is.character(v)) factor(v) else v)
  # at SAS's REML variance estimates (Block 284.80, Block:Variety 110.97,
  # residual 171.54), so only the SE formula is compared, not the optimizers
  fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = D,
                   start = list(theta = sqrt(c(110.97, 284.80) / 171.54)), control = lme4::lmerControl(optimizer = NULL))
  r <- as.data.frame(se_ranef(fm, vcov_adjust = FALSE))
  m <- merge(sas, data.frame(group = r$group, level = r$level, R_se = r$std.error, R_est = r$estimate),
             by = c("group", "level"))
  expect_equal(nrow(m), 23)
  expect_lt(max(abs(m$R_se - m$se)), 2e-4)     # SAS prints 4 decimals
  expect_lt(max(abs(m$R_est - m$est)), 5e-4)
  # at lme4's own REML optimum the variances differ in the 4th digit from SAS's; SEs agree to 2e-4 relative
  fr <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = D)
  rr <- as.data.frame(se_ranef(fr, vcov_adjust = FALSE))
  m2 <- merge(sas, data.frame(group = rr$group, level = rr$level, R_se = rr$std.error), by = c("group", "level"))
  expect_lt(max(abs(m2$R_se / m2$se - 1)), 2e-4)
})

test_that("the variance the estimated parameters add equals SAS DDFM=KR (dev/sas/se-ranef-kr.sas)", {
  sas <- readRDS(test_path("_data", "se-ranef-kr-sas.rds"))
  O <- data.frame(nlme::Oats)
  O$V <- sub("Golden Rain", "GoldenRain", as.character(O$Variety))
  id <- paste(O$Block, O$V, format(O$nitro, nsmall = 1))
  D <- O[!(startsWith(id, "I Marvellous") | id %in% c("III Victory 0.4", "V GoldenRain 0.0", "VI Victory 0.6")), ]
  D <- data.frame(Block = factor(as.character(D$Block)), Variety = factor(D$V), nitro = factor(D$nitro),
                  yield = D$yield)
  v <- c(110.974914171556, 284.803880655899, 171.541088470726)                     # SAS's REML estimates
  fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = D,
                   start = list(theta = sqrt(v[1:2]/v[3])), control = lme4::lmerControl(optimizer = NULL))
  r <- se_ranef(fm)
  i <- match(paste(r$group, r$level), paste(sas$group, sas$level))
  expect_false(anyNA(i))
  expect_equal(r$estimate, sas$est[i], tolerance = 1e-6)
  # SAS adds the expected value of the variance, with df = 2 var^2/Var(var): from the derivatives and W of se_ranef()
  rc <- pm_ranef_cov(fm)
  mv <- pm_ranef_moves_mer(fm, rc$beta, rc$u)
  X <- lme4::getME(fm, "X")
  A <- cbind(X, as.matrix(lme4::getME(fm, "Z")))
  z <- ncol(X) + seq_along(rc$u)
  s2 <- stats::sigma(fm)^2
  H <- crossprod(A)/s2
  M <- H - H %*% rc$V %*% H                                                        # Var(T'P y)
  LC <- rc$V[z, ]
  B <- diag(ncol(A))[z, z] - LC %*% H[, z]
  d <- lapply(mv$par, function(a) if (a$on == "G") B %*% as.matrix(a$S) %*% diag(ncol(A))[z, ] else -LC/s2)
  dv <- vapply(mv$par, function(a) {
    f <- if (a$on == "G") B else LC
    rowSums((f %*% as.matrix(a$S)) * f)
  }, numeric(length(z)))
  g <- 0
  for (j in seq_along(d)) for (k in seq_along(d)) g <- g + mv$W[j, k] * rowSums((d[[j]] %*% M) * d[[k]])
  var <- diag(rc$V)[z]
  expect_equal(unname(sqrt(var + 2 * g)), sas$se[i], tolerance = 1e-5)
  expect_equal(unname(2 * var^2/rowSums((dv %*% mv$W) * dv)), sas$df[i], tolerance = 1e-5)
})

test_that("se_ranef() says what its SEs leave out: a correlation at +-1, glmmTMB, weights of 0; no value of smooths", {
  skip_on_cran()
  set.seed(2)
  e <- data.frame(S = gl(8, 5), x = rep(1:5, 8))
  u <- as.vector(scale(rnorm(8)))
  e$y <- 2 * u[e$S] * (1 + 0.5 * e$x) + rnorm(40, 0, 0.5)
  m <- quiet(lme4::lmer(y ~ x + (x | S), e))
  expect_gt(abs(attr(lme4::VarCorr(m)$S, "correlation")[1, 2]), 0.9999)
  a <- advice(se_ranef(m))
  expect_match(a$text[a$id == "correlation_at_bound"], "'S' is estimated at its bound")
  expect_false("correlation_at_bound" %in% advice(se_ranef(m, vcov_adjust = FALSE))$id)
  e$w <- rep(1:0, c(38, 2))
  a <- advice(se_ranef(lme4::lmer(y ~ x + (1 | S), e, weights = w)))
  expect_match(a$text[a$id == "blup_se_unadjusted"], "weights of 0")
  f <- semireg(y ~ s(x, k = 4) + (1 | S), data = e)
  r <- se_ranef(f, predict = TRUE)
  expect_identical(is.na(r$prediction), r$group != "S")
  expect_match(paste(pm_publish(r)$notes$text, collapse = " "), "intercept rows only; t limits, df")
  skip_if_not_installed("glmmTMB")
  a <- advice(se_ranef(glmmTMB::glmmTMB(y ~ x + (1 | S), e, REML = TRUE)))
  expect_match(a$text[a$id == "blup_se_unadjusted"], "a glmmTMB fit")
})
