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
  # (terms over the levels of a factor: test-equation-structures.R)
  expect_match(eq_ascii(pm_equation(ma)), "Sigma_{factor(Days)}: the AR(1) correlation matrix", fixed = TRUE,
               all = FALSE)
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

test_that("betareg: mean and precision predictors = predict(); coefficient SEs = summary()", {
  skip_on_cran()
  skip_if_not_installed("betareg")
  data("GasolineYield", package = "betareg")
  b <- betareg::betareg(yield ~ batch + temp | temp, data = GasolineYield)
  expect_true(any(grepl("~ Beta(", format(pm_equation(b)), fixed = TRUE)))
  e <- pm_equation(b, type = "fitted")
  expect_equal(pm_eq_eval(e), unname(predict(b, type = "link")), tolerance = 1e-10)
  expect_equal(pm_eq_eval(e, 2, GasolineYield), unname(log(predict(b, type = "precision"))), tolerance = 1e-10)
  sm <- summary(b)$coefficients$mean
  expect_equal(e$coefficients$std.error[seq_len(nrow(sm))], unname(sm[, 2]), tolerance = 1e-8)
  b1 <- betareg::betareg(yield ~ batch + temp, data = GasolineYield)
  e1 <- pm_equation(b1, type = "fitted")
  ph <- Filter(function(l) identical(l$lhs$parts[[1]]$name, "phi"), e1$lines)
  expect_equal(ph[[1]]$rhs[[1]]$nodes[[1]]$v, unname(coef(b1)["(phi)"]), tolerance = 1e-8)
})

test_that("survreg and coxph: linear predictors = predict(); scale; Cox SEs; strata stop", {
  skip_on_cran()
  lung2 <- transform(na.omit(survival::lung[, c("time", "status", "ph.ecog", "sex", "age")]), sex = factor(sex))
  s <- survival::survreg(survival::Surv(time, status) ~ ph.ecog + sex, data = lung2, dist = "weibull")
  expect_true(any(grepl("EV(0, 1)", format(pm_equation(s)), fixed = TRUE)))
  e <- pm_equation(s, type = "fitted")
  expect_equal(pm_eq_eval(e), unname(predict(s, type = "lp")), tolerance = 1e-10)
  sg <- Filter(function(l) identical(l$lhs$parts[[1]]$name, "sigma"), e$lines)
  expect_equal(sg[[1]]$rhs[[1]]$nodes[[1]]$v, s$scale)
  s0 <- survival::survreg(survival::Surv(time, status) ~ sex, data = lung2, dist = "exponential")
  expect_equal(pm_eq_eval(pm_equation(s0, type = "fitted")), unname(predict(s0, type = "lp")), tolerance = 1e-10)
  cx <- survival::coxph(survival::Surv(time, status) ~ age + sex, data = lung2)
  txt <- format(pm_equation(cx))
  expect_true(any(grepl("log(h_0(t))", txt, fixed = TRUE)))
  ec <- pm_equation(cx, type = "fitted")
  expect_equal(pm_eq_eval(ec), unname(predict(cx, type = "lp", reference = "zero")), tolerance = 1e-10)
  expect_equal(ec$coefficients$std.error, unname(summary(cx)$coefficients[, 3]), tolerance = 1e-8)
  eb <- pm_equation(survival::coxph(survival::Surv(time, status) ~ age * sex, data = lung2), type = "by")
  expect_true(any(grepl("average linear predictor", format(eb))))
  expect_error(pm_equation(survival::coxph(survival::Surv(time, status) ~ age + strata(sex), data = lung2)),
               "strata")
})

test_that("mmrm: fitted mean = X b; variances and correlations = VarCorr(); table = summary(); spatial stops", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  fev <- mmrm::fev_data
  fit <- mmrm::mmrm(FEV1 ~ RACE + ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev)
  txt <- format(pm_equation(fit))
  expect_true(any(grepl("unstructured covariance", txt)))
  expect_true(any(grepl("the observations (a subject of USUBJID at a visit of AVISIT) of each combination", txt,
                        fixed = TRUE)))
  e <- pm_equation(fit, type = "fitted")
  expect_equal(pm_eq_eval(e), unname(drop(mmrm::component(fit, "x_matrix") %*% coef(fit))), tolerance = 1e-10)
  val <- function(eq, nm) vapply(Filter(function(l) identical(l$lhs$parts[[1]]$name, nm), eq$lines),
                                 function(l) l$rhs[[1]]$nodes[[1]]$v, 1)
  V <- mmrm::VarCorr(fit)
  expect_equal(val(e, "sigma"), unname(diag(V)))
  R <- stats::cov2cor(V)
  expect_equal(val(e, "rho"), R[lower.tri(R)])
  sm <- summary(fit)$coefficients
  expect_equal(e$coefficients$std.error, unname(sm[, "Std. Error"]), tolerance = 1e-8)
  expect_equal(e$coefficients$df, unname(sm[, "df"]), tolerance = 1e-6)
  f2 <- mmrm::mmrm(FEV1 ~ ARMCD + ar1h(AVISIT | ARMCD / USUBJID), data = fev)
  e2 <- pm_equation(f2, type = "fitted")
  V2 <- mmrm::VarCorr(f2)
  expect_equal(val(e2, "rho"), unname(vapply(V2, function(v) stats::cov2cor(v)[1, 2], 1)))
  expect_true(any(grepl("own variances and correlations", format(pm_equation(f2)))))
  fs <- mmrm::mmrm(FEV1 ~ ARMCD + sp_exp(VISITN, VISITN2 | USUBJID), data = fev)
  expect_error(pm_equation(fs), "spatial covariance")
})

test_that("gam: smooth terms; fitted parametric part + smooths = predict(); table = summary(); re variance", {
  skip_on_cran()
  set.seed(1)
  d <- mgcv::gamSim(1, n = 200, verbose = FALSE)
  d$f <- factor(sample(c("a", "b", "c"), 200, TRUE))
  d$g <- factor(sample(1:8, 200, TRUE))
  d$z <- runif(200)
  g <- mgcv::gam(y ~ f + x3 + s(x0) + s(x1, by = f) + te(x1, x2) + s(x2, by = z) + s(g, bs = "re"), data = d,
                 method = "REML")
  txt <- format(pm_equation(g))
  expect_true(any(grepl("f_2i(x1_ijk)", txt, fixed = TRUE)))
  expect_true(any(grepl("a smooth coefficient of z that varies with x2", txt)))
  b <- mgcv::bam(y ~ s(x0) + s(x1, g, bs = "fs", k = 5), data = d)
  expect_true(any(grepl("a random smooth function of x1 for each level of g", format(pm_equation(b)))))
  eb0 <- pm_equation(b, type = "fitted")
  expect_equal(pm_eq_eval(eb0, smooth_terms = predict(b, type = "terms")), as.vector(predict(b)), tolerance = 1e-10)
  e <- pm_equation(g, type = "fitted")
  tm <- predict(g, type = "terms")
  expect_equal(pm_eq_eval(e, smooth_terms = tm) + unname(tm[, "s(g)"]), as.vector(predict(g)), tolerance = 1e-10)
  pt <- summary(g)$p.table
  expect_equal(e$coefficients$estimate, unname(pt[, 1]), tolerance = 1e-10)
  expect_equal(e$coefficients$std.error, unname(pt[, 2]), tolerance = 1e-8)
  vc <- utils::capture.output(v <- mgcv::gam.vcomp(g))
  sg <- Filter(function(l) identical(l$lhs$parts[[1]]$name, "sigma"), e$lines)
  vm <- pm_gam_vcomp_matrix(v)                   # (gam.vcomp() returns a list or a matrix by mgcv version)
  expect_equal(sg[[1]]$rhs[[1]]$nodes[[1]]$v, unname(vm["s(g)", "std.dev"]^2), tolerance = 1e-6)
  expect_equal(sg[[2]]$rhs[[1]]$nodes[[1]]$v, unname(vm["scale", "std.dev"]^2), tolerance = 1e-6)
  gp <- mgcv::gam(y > 8 ~ s(x0) + x3, family = binomial, data = d)
  ep <- pm_equation(gp, type = "fitted")
  expect_equal(pm_eq_eval(ep, smooth_terms = predict(gp, type = "terms")), as.vector(predict(gp)), tolerance = 1e-10)
  g2 <- mgcv::gam(y ~ f * x3 + s(x0), data = d)
  eb <- pm_equation(g2, type = "by")
  nd <- data.frame(f = "a", x3 = 0, x0 = mean(d$x0))
  expect_equal(eb$coefficients$estimate[1], as.vector(predict(g2, nd)), tolerance = 1e-8)
  expect_true(any(grepl("At x0 = ", format(eb), fixed = TRUE)))
  expect_error(pm_equation(mgcv::gam(y ~ f + s(x3, by = f), data = d), type = "by"), "not a closed-form")
  expect_error(pm_equation(mgcv::gam(list(y ~ s(x0), ~ s(x1)), family = mgcv::gaulss(), data = d)),
               "several linear predictors")
})

test_that("semireg: smooth blocks as f_j with their variance; fitted = X b + Z u; table = semireg's df", {
  skip_on_cran()
  gi <- get(utils::data("growthIndiana", package = "predictmeans", envir = environment()))
  fit <- semireg(height ~ male + s(age, bs = "os", k = 15) + (1 | idnum), data = gi)
  txt <- format(pm_equation(fit))
  expect_true(any(grepl("penalised part of the O'Sullivan spline of age: 17 basis functions", txt, fixed = TRUE)))
  expect_false(any(grepl("s_age", txt)))
  e <- pm_equation(fit, type = "fitted")
  semer <- fit$semer
  zt <- lme4::getME(semer, "Ztlist")
  re <- lme4::ranef(semer)
  sm <- drop(as.matrix(Matrix::crossprod(zt[["s_age.(Intercept)"]], re$s_age[, 1])))
  zi <- drop(as.matrix(Matrix::crossprod(zt[["idnum.(Intercept)"]], re$idnum[, 1])))
  expect_equal(unname(pm_eq_eval(e, smooth_terms = cbind("s(age)" = sm)) + zi), unname(fitted(semer)), tolerance = 1e-10)
  vc <- as.data.frame(lme4::VarCorr(semer))
  sg <- Filter(function(l) identical(l$lhs$parts[[1]]$name, "sigma"), e$lines)
  expect_equal(sg[[1]]$rhs[[1]]$nodes[[1]]$v, vc$vcov[vc$grp == "s_age"])
  expect_equal(e$coefficients$std.error, unname(sqrt(diag(as.matrix(vcov(semer))))), tolerance = 1e-8)
  L <- diag(3)
  expect_equal(e$coefficients$df, as.numeric(pm_sr_ddf(fit, L, 1:3)), tolerance = 1e-8)
})

test_that("Bayesian fits: posterior medians; random variances; draws-based table and equations by level", {
  skip_on_cran()
  skip_if_not_installed("rstanarm")
  f <- suppressWarnings(rstanarm::stan_glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                                             data = lme4::cbpp, family = stats::binomial, chains = 2, iter = 1000,
                                             refresh = 0, seed = 1))
  e <- pm_equation(f, type = "fitted")
  D <- as.matrix(f, pars = names(lme4::fixef(f)))
  expect_equal(unname(e$parts$coef), unname(apply(D, 2, stats::median)))
  expect_equal(pm_eq_eval(e), unname(drop(e$parts$X %*% apply(D, 2, stats::median))), tolerance = 1e-10)
  sg <- Filter(function(l) identical(l$lhs$parts[[1]]$name, "sigma"), e$lines)
  expect_equal(sg[[1]]$rhs[[1]]$nodes[[1]]$v,
               stats::median(as.matrix(f, pars = "Sigma[herd:(Intercept),(Intercept)]")))
  expect_equal(e$coefficients$conf.low, unname(apply(D, 2, stats::quantile, 0.025)), tolerance = 1e-10)
  expect_true(any(grepl("posterior medians of 1000 draws; the priors are not written", e$notes)))
  pt <- pm_publish(e)
  expect_true("pd" %in% pt$cols$label)
  expect_equal(sum(grepl("posterior medians", pt$notes$text, ignore.case = TRUE)), 1)
  expect_true(any(pt$notes$text == "Bayesian fit: the priors are not written."))
  d <- transform(nlme::Oats, Variety = factor(Variety, ordered = FALSE))
  f1 <- suppressWarnings(rstanarm::stan_glm(yield ~ nitro * Variety, data = d, chains = 2, iter = 800, refresh = 0,
                                            seed = 1))
  eb <- pm_equation(f1, type = "by")
  D1 <- as.matrix(f1, pars = names(coef(f1)))
  expect_equal(eb$coefficients$estimate[3], stats::median(D1[, "(Intercept)"] + D1[, "VarietyMarvellous"]))
  skip_if_not_installed("brms")
  path <- test_path("_data", "brms-cbpp.rds")
  skip_if_not(file.exists(path))
  fb <- readRDS(path)
  expect_true(any(grepl("~ Binomial(size_ij, ", format(pm_equation(fb)), fixed = TRUE)))
  eb2 <- pm_equation(fb, type = "fitted")
  expect_equal(unname(eb2$parts$coef),
               unname(apply(as.matrix(fb, variable = "^b_", regex = TRUE), 2, stats::median)))
  expect_error(pm_equation(readRDS(test_path("_data", "brms-weibull.rds"))), "survival")
})

test_that("MCMCglmm: gaussian with a random intercept; poisson and categorical on the latent scale", {
  skip_on_cran()
  skip_if_not_installed("MCMCglmm")
  set.seed(1)
  d <- as.data.frame(nlme::Oats)
  d$Block <- factor(d$Block, ordered = FALSE)
  m <- MCMCglmm::MCMCglmm(yield ~ nitro + Variety, random = ~ Block, data = d, verbose = FALSE, nitt = 3000,
                          burnin = 1000)
  m$data <- d
  e <- pm_equation(m, type = "fitted")
  expect_equal(unname(e$parts$coef), unname(apply(as.matrix(m$Sol), 2, stats::median)))
  sg <- Filter(function(l) identical(l$lhs$parts[[1]]$name, "sigma"), e$lines)
  expect_equal(sg[[2]]$rhs[[1]]$nodes[[1]]$v, stats::median(as.numeric(m$VCV[, "units"])), tolerance = 1e-10)
  d$y <- rpois(nrow(d), 5)
  mp <- MCMCglmm::MCMCglmm(y ~ nitro, data = d, family = "poisson", verbose = FALSE, nitt = 2000, burnin = 500)
  mp$data <- d
  # the residual 'units' is on the latent scale, inside the log link
  e1 <- pm_equation(mp)
  txt <- paste(format(e1), collapse = " ")
  expect_match(txt, "the latent residuals (MCMCglmm's units)", fixed = TRUE)
  expect_true(any(grepl("\u03b5|epsilon", vapply(e1$lines[[1]]$rhs, function(t) t$nodes[[1]]$parts[[1]]$name %||% "",
                                                 ""))))
  ep <- pm_equation(mp, type = "fitted")
  expect_equal(unname(ep$parts$coef), unname(apply(as.matrix(mp$Sol), 2, stats::median)))
  expect_equal(ep$parts$latent$var, stats::median(as.numeric(mp$VCV[, "units"])), tolerance = 1e-12)
  expect_false(ep$parts$latent$fixed)
  expect_match(paste(ep$notes, collapse = " "), "a typical observation, not the mean over the residual")
  expect_equal(pm_eq_eval(ep), unname(drop(ep$parts$X %*% ep$parts$coef)), tolerance = 1e-12)
  # categorical (two classes) with the units variance fixed by the prior: logit, Bernoulli
  d$b <- as.integer(d$yield > stats::median(d$yield))
  pr <- list(R = list(V = 1, fix = 1))
  mb <- MCMCglmm::MCMCglmm(b ~ nitro, data = d, family = "categorical", prior = pr, verbose = FALSE, nitt = 2000,
                           burnin = 500)
  mb$data <- d
  eb <- pm_equation(mb, type = "fitted")
  expect_identical(eb$parts$family$link, "logit")
  expect_true(eb$parts$latent$fixed)
  expect_identical(eb$parts$latent$var, 1)
  tb <- paste(format(pm_equation(mb)), collapse = " ")
  expect_match(tb, "Bernoulli")
  expect_match(tb, "the probability that b = 1.", fixed = TRUE)
  # no random effects: the responses are independent given the latent residuals (not "the random effects")
  expect_match(tb, "Given the latent residuals, the responses are independent", fixed = TRUE)
  # several count columns (multinomial2) stop with the reason
  d$s <- rpois(nrow(d), 3)
  d$t <- rpois(nrow(d), 3)
  mm <- MCMCglmm::MCMCglmm(cbind(s, t) ~ nitro, data = d, family = "multinomial2", verbose = FALSE, nitt = 1500,
                           burnin = 500)
  mm$data <- d
  expect_error(pm_equation(mm), "several count columns")
  expect_s3_class(pm_publish(pm_equation(mb, type = "by")), "pm_publish")
})

test_that("coxme: the Cox model with random effects; coefficients, SEs and VarCorr as coxme gives them", {
  skip_on_cran()
  skip_if_not_installed("coxme")
  lung2 <- survival::lung
  m <- coxme::coxme(survival::Surv(time, status) ~ factor(ph.ecog) + age + (1 | inst), data = lung2)
  e <- pm_equation(m)
  txt <- paste(format(e), collapse = " ")
  expect_match(txt, "log(h_0(t))", fixed = TRUE)
  expect_match(txt, "Given the random effects, the survival times are independent", fixed = TRUE)
  ef <- pm_equation(m, type = "fitted")
  expect_equal(ef$parts$random[[1]]$V[1, 1], unname(coxme::VarCorr(m)$inst), tolerance = 1e-12)
  expect_equal(pm_eq_eval(ef), unname(drop(ef$parts$X %*% coxme::fixef(m))), tolerance = 1e-12)
  co <- ef$coefficients
  expect_equal(co$estimate, unname(coxme::fixef(m)), tolerance = 1e-12)
  expect_equal(co$std.error, unname(sqrt(diag(as.matrix(stats::vcov(m))))), tolerance = 1e-10)
  # a random intercept and slope: coxme gives the correlation off the diagonal; the equation the covariance
  m2 <- coxme::coxme(survival::Surv(y, uncens) ~ trt + (1 + trt | center), data = coxme::eortc)
  V <- coxme::VarCorr(m2)$center
  e2 <- pm_equation(m2, type = "fitted")
  W <- e2$parts$random[[1]]$V
  expect_equal(unname(diag(W)), unname(diag(V)), tolerance = 1e-12)
  # coxme's own print labels the off-diagonal value a correlation ("Corr"): read it from there, not from VarCorr
  pr <- utils::capture.output(print(m2))
  r_print <- as.numeric(utils::tail(strsplit(trimws(grep("^ center", pr, value = TRUE)), " +")[[1]], 1))
  expect_equal(stats::cov2cor(W)[1, 2], r_print, tolerance = 1e-6)
  expect_true(all(eigen(W, only.values = TRUE)$values > 0))
  expect_output(print(e2), format(signif(V[1, 2], 4)))
})

test_that("coxme: contrasts other than the fit's stop; strata, no fixed effects, varlist, nested groups stop", {
  skip_on_cran()
  skip_if_not_installed("coxme")
  lung2 <- survival::lung
  lung2$ecog <- factor(lung2$ph.ecog)
  m <- coxme::coxme(survival::Surv(time, status) ~ ecog + age + (1 | inst), data = lung2)
  pm0 <- predictmeans(m, "ecog")
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  expect_error(pm_equation(m), "does not match its data rebuilt here")
  expect_error(predictmeans(m, "ecog"), "does not match its data rebuilt here")
  options(old)
  expect_equal(predictmeans(m, "ecog")$means$estimate, pm0$means$estimate, tolerance = 1e-12)
  strata <- survival::strata                     # (coxme's model frame finds it in the formula's environment)
  ms <- coxme::coxme(survival::Surv(time, status) ~ ecog + age + strata(sex) + (1 | inst), data = lung2)
  expect_error(pm_equation(ms), "strata")
  # predictmeans() leaves strata() out of the grid (as for coxph): differences are the fit's log hazard ratios
  ps <- predictmeans(ms, "ecog")$means$estimate
  expect_equal(ps[-1] - ps[1], unname(coxme::fixef(ms)[paste0("ecog", 1:3)]), tolerance = 1e-10)
  m0 <- coxme::coxme(survival::Surv(time, status) ~ (1 | inst), data = lung2)
  expect_error(pm_equation(m0), "this one has none")
  lung2$g2 <- factor(lung2$sex)
  mn <- coxme::coxme(survival::Surv(time, status) ~ age + (1 | inst/g2), data = lung2)
  expect_error(pm_equation(mn), "one grouping factor")
  # a variance fixed by 'vfixed' is said so
  mv <- coxme::coxme(survival::Surv(time, status) ~ age + (1 | inst), data = lung2, vfixed = list(inst = 0.1))
  ev <- pm_equation(mv, type = "fitted")
  expect_match(paste(ev$notes, collapse = " "), "inst is fixed by 'vfixed'", fixed = TRUE)
})

test_that("pm_equation() of glmmTMB: transformed covariates, and an offset written once", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  d <- data.frame(x = seq(0.1, 1, length.out = 40), o = rep(c(0.2, 0.9, 0.5, 0.7), 10), g = gl(8, 5))
  set.seed(1)
  d$y <- rnorm(40)
  d$y[3] <- NA
  O <- log(d$o)
  txt <- function(m, type = "fitted") format(pm_equation(m, type = type))
  a <- txt(glmmTMB::glmmTMB(y ~ log(x) + (1 | g), d))
  expect_match(a[1], " = .* log\\(x\\)$")
  b <- txt(glmmTMB::glmmTMB(y ~ x + offset(log(o)) + (1 | g), d))
  expect_match(b[1], " x \\+ log\\(o\\)$")
  e <- glmmTMB::glmmTMB(y ~ x + (1 | g), d, offset = O)
  expect_match(txt(e)[1], " x \\+ O$")                                 # ("+ O + O" before)
  expect_match(txt(e, "model")[1], "x_ij \\+ O_ij \\+ u_i")
})
