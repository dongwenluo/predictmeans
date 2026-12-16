## pm_equation() for the classes of stage E2 (dev/review-equations.md, part C): every fitted linear predictor is
## checked against the fit's own predict() at the data; parameters against the fit's extractors.

test_that("glmmTMB: zero-inflated NB2 with a random intercept; fitted parts = predict()", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  data("Salamanders", package = "glmmTMB")
  m <- glmmTMB::glmmTMB(count ~ spp + mined + (1 | site), ziformula = ~ mined, family = glmmTMB::nbinom2,
                        data = Salamanders)
  txt <- format(pm_equation(m))
  expect_true(any(grepl("~ NB(", txt, fixed = TRUE)))
  expect_true(any(grepl("logit(p_ijkl) = ", txt, fixed = TRUE)))
  expect_true(any(grepl("structural zero", txt)))
  e <- pm_equation(m, type = "fitted")
  expect_equal(pm_eq_eval(e), unname(predict(m, type = "link", re.form = NA)), tolerance = 1e-10)
  expect_equal(pm_eq_eval(e, 2, Salamanders), unname(qlogis(predict(m, type = "zprob"))), tolerance = 1e-10)
  th <- Filter(function(l) identical(l$lhs$parts[[1]]$name, "theta"), e$lines)
  expect_equal(th[[1]]$rhs[[1]]$nodes[[1]]$v, sigma(m))
  vs <- Filter(function(l) identical(l$lhs$parts[[1]]$name, "sigma"), e$lines)
  expect_equal(vs[[1]]$rhs[[1]]$nodes[[1]]$v, unname(glmmTMB::VarCorr(m)$cond$site[1, 1]))
})

test_that("glmmTMB: dispersion model (NB1), Tweedie power, unstructured random slopes, stops", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  data("Salamanders", package = "glmmTMB")
  m4 <- glmmTMB::glmmTMB(count ~ spp + mined, dispformula = ~ mined, family = glmmTMB::nbinom1, data = Salamanders)
  e4 <- suppressMessages(pm_equation(m4, type = "fitted"))
  expect_equal(pm_eq_eval(e4, 2, Salamanders), unname(log(predict(m4, type = "disp"))), tolerance = 1e-10)
  expect_true(any(grepl("NB1(", format(pm_equation(m4)), fixed = TRUE)))
  m5 <- glmmTMB::glmmTMB(count ~ mined, family = glmmTMB::tweedie, data = Salamanders)
  e5 <- suppressMessages(pm_equation(m5, type = "fitted"))
  xi <- Filter(function(l) identical(l$lhs$parts[[1]]$name, "xi"), e5$lines)
  expect_equal(xi[[1]]$rhs[[1]]$nodes[[1]]$v, unname(glmmTMB::family_params(m5)))
  m2 <- glmmTMB::glmmTMB(Reaction ~ Days + (Days | Subject), data = lme4::sleepstudy)
  e2 <- pm_equation(m2, type = "fitted")
  expect_equal(pm_eq_eval(e2), unname(predict(m2, re.form = NA)), tolerance = 1e-10)
  rho <- Filter(function(l) identical(l$lhs$parts[[1]]$name, "rho"), e2$lines)
  expect_equal(rho[[1]]$rhs[[1]]$nodes[[1]]$v,
               unname(attr(glmmTMB::VarCorr(m2)$cond$Subject, "correlation")[2, 1]), tolerance = 1e-8)
  expect_true(any(grepl("unstructured", format(pm_equation(m2)))))
  ma <- glmmTMB::glmmTMB(Reaction ~ Days + ar1(factor(Days) + 0 | Subject), data = lme4::sleepstudy)
  expect_error(pm_equation(ma), "covariance structure ar1")
  mg <- glmmTMB::glmmTMB(count ~ mined, family = glmmTMB::genpois, data = Salamanders)
  expect_error(pm_equation(mg), "glmmTMB family 'genpois'")
})

test_that("ordinal: polr and clm, P(y <= c) = F(theta_c - eta) gives predict()'s probabilities", {
  skip_on_cran()
  d <- MASS::housing
  p <- MASS::polr(Sat ~ Infl + Type + Cont, weights = Freq, data = d, Hess = TRUE)
  txt <- format(pm_equation(p))
  expect_true(any(grepl("logit(P(Sat_ijkl <= c)) = theta_c - alpha_i", gsub("\u2264", "<=", gsub("\u03b8", "theta",
    gsub("\u03b1", "alpha", txt))), fixed = TRUE)))
  e <- pm_equation(p, type = "fitted")
  eta <- pm_eq_eval(e, 2)
  expect_equal(eta, unname(p$lp), tolerance = 1e-10)
  cum <- t(apply(predict(p, type = "probs"), 1, cumsum))[, 1:2]
  expect_equal(plogis(outer(-eta, p$zeta, "+")), unname(cum), tolerance = 1e-8, ignore_attr = TRUE)
  V <- vcov(p)
  expect_equal(e$coefficients$std.error, unname(sqrt(diag(V))[e$coefficients$term]), tolerance = 1e-10)
  expect_error(pm_equation(p, type = "by"), "ordinal or multinomial")
  p0 <- MASS::polr(Sat ~ Infl, weights = Freq, data = d)
  expect_null(pm_equation(p0, type = "fitted")$coefficients)
  skip_if_not_installed("ordinal")
  w <- ordinal::wine
  c1 <- ordinal::clm(rating ~ temp + contact, data = w, link = "probit")
  e1 <- pm_equation(c1, type = "fitted")
  th <- c1$Theta[1, ]
  nd <- w[, c("temp", "contact")]
  cum1 <- t(apply(predict(c1, newdata = nd, type = "prob")$fit, 1, cumsum))[, 1:4]
  expect_equal(pnorm(outer(-pm_eq_eval(e1, 2), unname(c(th)), "+")), unname(cum1), tolerance = 1e-8,
               ignore_attr = TRUE)
  expect_true(any(grepl("latent normal", format(pm_equation(c1)))))
  expect_error(pm_equation(ordinal::clm(rating ~ temp, nominal = ~ contact, data = w)), "nominal or scale")
})

test_that("ordinal: clmm random intercepts; multinom log odds against the reference = predict()", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  w <- ordinal::wine
  cm <- ordinal::clmm(rating ~ temp + contact + (1 | judge), data = w)
  e <- pm_equation(cm, type = "fitted")
  X <- model.matrix(~ temp + contact, w)[, -1]
  expect_equal(pm_eq_eval(e, 2), unname(drop(X %*% cm$beta)), tolerance = 1e-10)
  v <- Filter(function(l) identical(l$lhs$parts[[1]]$name, "sigma"), e$lines)
  expect_equal(v[[1]]$rhs[[1]]$nodes[[1]]$v, unname(ordinal::VarCorr(cm)$judge[1, 1]), tolerance = 1e-10)
  expect_true(any(grepl("u_k ~ N(0", format(pm_equation(cm)), fixed = TRUE)))
  skip_if_not_installed("nnet")
  mn <- nnet::multinom(Type ~ Infl + Cont, weights = Freq, data = MASS::housing, trace = FALSE)
  em <- pm_equation(mn, type = "fitted")
  pr <- predict(mn, type = "probs")
  for (k in 2:4) expect_equal(pm_eq_eval(em, k - 1), unname(log(pr[, k]/pr[, 1])), tolerance = 1e-8)
  expect_equal(em$coefficients$std.error, unname(sqrt(diag(vcov(mn)))[em$coefficients$term]), tolerance = 1e-10)
  expect_true(any(grepl("Categorical(", format(pm_equation(mn)), fixed = TRUE)))
})
