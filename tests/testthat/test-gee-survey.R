## GEE and survey fits (E1, dev/review-competitive-2026-12-22.md): geeglm and svyglm take the glm route (their vcov()
## is the sandwich and the design-based covariance), gee its robust.variance with z tests; references: emmeans.
gs_cmp <- function(pm, em, term, df = TRUE) {
  em <- as.data.frame(em)
  expect_equal(pm$means$estimate, em$emmean, tolerance = 1e-8)
  expect_equal(pm$means$std.error, em$SE, tolerance = 1e-8)
  if (df) expect_equal(pm$means$df, em$df)
}

test_that("geeglm: the sandwich covariance and emmeans' numbers (gaussian: residual df; binomial: z)", {
  skip_on_cran()
  skip_if_not_installed("geepack")
  skip_if_not_installed("emmeans")
  data(dietox, package = "geepack")
  dietox$Cu <- factor(dietox$Cu)
  g <- geepack::geeglm(Weight ~ Time + Cu, id = Pig, data = dietox, corstr = "exchangeable")
  pm <- suppressWarnings(predictmeans(g, "Cu"))
  gs_cmp(pm, summary(emmeans::emmeans(g, "Cu")), "Cu")
  expect_equal(unique(pm$means$df), 857)
  # the robust (sandwich) SE, not the model-based one
  K <- Kmatrix(g, "Cu")$K
  expect_equal(pm$means$std.error, unname(sqrt(rowSums((K %*% vcov(g)) * K))), tolerance = 1e-10)
  data(ohio, package = "geepack")
  ohio$smoke <- factor(ohio$smoke)
  gb <- geepack::geeglm(resp ~ age + smoke, id = id, data = ohio, family = binomial, corstr = "exchangeable")
  pb <- suppressWarnings(predictmeans(gb, "smoke"))
  gs_cmp(pb, summary(emmeans::emmeans(gb, "smoke")), "smoke", df = FALSE)
  expect_true(all(is.infinite(pb$means$df)))
})

test_that("gee: robust.variance and z tests, as emmeans", {
  skip_on_cran()
  skip_if_not_installed("gee")
  skip_if_not_installed("geepack")
  skip_if_not_installed("emmeans")
  data(dietox, package = "geepack")
  dietox$Cu <- factor(dietox$Cu)
  utils::capture.output(g <- suppressMessages(gee::gee(Weight ~ Time + Cu, id = Pig, data = dietox,
                                                        corstr = "exchangeable", silent = TRUE)))
  pm <- predictmeans(g, "Cu")
  gs_cmp(pm, summary(emmeans::emmeans(g, "Cu")), "Cu")
  expect_equal(pm$settings$df_method, "asymptotic (z)")
  cm <- contrastmeans(g, "Cu", ctrmatrix = rbind("Cu175 - Cu000" = c(-1, 0, 1)))$contrasts
  ec <- as.data.frame(emmeans::contrast(emmeans::emmeans(g, "Cu"), list("Cu175 - Cu000" = c(-1, 0, 1))))
  expect_equal(cm$estimate, ec$estimate, tolerance = 1e-8)
  expect_equal(cm$std.error, ec$SE, tolerance = 1e-8)
  expect_equal(cm$p.value, ec$p.value, tolerance = 1e-8)
  data(ohio, package = "geepack")
  ohio$smoke <- factor(ohio$smoke)
  utils::capture.output(gb <- suppressMessages(gee::gee(resp ~ age + smoke, id = id, data = ohio, family = binomial,
                                                         corstr = "exchangeable", silent = TRUE)))
  pb <- predictmeans(gb, "smoke")
  gs_cmp(pb, summary(emmeans::emmeans(gb, "smoke")), "smoke")
  eb <- as.data.frame(summary(emmeans::emmeans(gb, "smoke", type = "response")))
  expect_equal(pb$means$response, eb$prob, tolerance = 1e-8)
})

test_that("svyglm: the design-based covariance and residual df, as emmeans", {
  skip_on_cran()
  skip_if_not_installed("survey")
  skip_if_not_installed("emmeans")
  data(api, package = "survey")
  ds <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc)
  s <- survey::svyglm(api00 ~ stype + enroll, design = ds)
  ps <- suppressWarnings(predictmeans(s, "stype"))
  gs_cmp(ps, summary(emmeans::emmeans(s, "stype")), "stype")
  expect_equal(unique(ps$means$df), 194)
})

test_that("GEE with fewer than 40 clusters: advice gee_few_clusters", {
  skip_on_cran()
  skip_if_not_installed("geepack")
  data(ohio, package = "geepack")
  ids <- c(unique(ohio$id[ohio$smoke == 0])[1:10], unique(ohio$id[ohio$smoke == 1])[1:10])
  s <- ohio[ohio$id %in% ids, ]
  s$smoke <- factor(s$smoke)
  g <- geepack::geeglm(resp ~ age + smoke, id = id, data = s, family = binomial, corstr = "exchangeable")
  a <- advice(predictmeans(g, "smoke"))
  expect_true("gee_few_clusters" %in% a$id)
  expect_match(a$text[a$id == "gee_few_clusters"], "20 clusters")
  data(dietox, package = "geepack")
  dietox$Cu <- factor(dietox$Cu)
  g2 <- geepack::geeglm(Weight ~ Time + Cu, id = Pig, data = dietox, corstr = "exchangeable")
  expect_false("gee_few_clusters" %in% advice(suppressWarnings(predictmeans(g2, "Cu")))$id)
})

test_that("svyglm: the design df without a summary.lm() warning, for every weighting and a quasibinomial fit", {
  skip_on_cran()
  skip_if_not_installed("survey")
  suppressPackageStartupMessages(library(survey))
  data(api, package = "survey")
  ds <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc)
  fit <- survey::svyglm(api00 ~ stype + sch.wide, design = ds)
  for (w in c("equal", "proportional", "cells", "rows")) {
    expect_no_warning(p <- predictmeans(fit, "sch.wide", weights = w))
    expect_equal(unique(p$means$df), fit$df.residual)
  }
  ap <- apistrat
  ap$hi <- as.numeric(ap$api00 > 650)
  ds2 <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = ap, fpc = ~fpc)
  f2 <- survey::svyglm(hi ~ stype + sch.wide, design = ds2, family = quasibinomial)
  expect_no_warning(predictmeans(f2, "sch.wide", average = "response"))
})

test_that("svyglm with more coefficients than design df stops (no silent z tests)", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data(api, package = "survey")
  d <- apiclus1
  d$cn <- factor(d$cname)
  dc <- survey::svydesign(id = ~dnum, weights = ~pw, data = d, fpc = ~fpc)
  f <- survey::svyglm(api00 ~ stype + cn + ell + meals + mobility + emer, design = dc)
  expect_error(predictmeans(f, "stype"), "14 df .* 17 coefficients")
})

test_that("weights = 'rows' of svyglm fits: the predictive margins of survey::svypredmeans() (Korn-Graubard)", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data(api, package = "survey")
  apistrat$hi <- as.numeric(apistrat$api00 > 700)
  apiclus1$hi <- as.numeric(apiclus1$api00 > 700)
  for (des in c("strat", "clus")) for (fam in c("gaussian", "logit")) {
    ds <- if (des == "strat") survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc) else
      survey::svydesign(id = ~dnum, weights = ~pw, data = apiclus1, fpc = ~fpc)
    fm <- if (fam == "gaussian") gaussian() else quasibinomial()
    yv <- if (fam == "gaussian") "api00" else "hi"
    # (svypredmeans() re-evaluates the call: formula and family written into it)
    f0 <- eval(bquote(survey::svyglm(.(reformulate(c("ell", "meals"), yv)), design = ds, family = .(fm))))
    f <- eval(bquote(survey::svyglm(.(reformulate(c("awards", "ell", "meals"), yv)), design = ds, family = .(fm))))
    ref <- survey::svypredmeans(f0, ~awards)
    m <- suppressMessages(predictmeans(f, "awards", weights = "rows",
                                       average = if (fam == "logit") "response" else "link"))$means
    est <- if (fam == "logit") m$response else m$estimate
    expect_equal(est, unname(coef(ref)[as.character(m$awards)]), tolerance = 1e-10)
  }
})

test_that("survey margins: SEs include the covariate mix (linearization and replicate weights)", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data(api, package = "survey")
  apiclus1$hi <- as.numeric(apiclus1$api00 > 700)
  ds <- survey::svydesign(id = ~dnum, weights = ~pw, data = apiclus1, fpc = ~fpc)
  full <- function(f, des, fam, wts = NULL) {         # the margins and their covariance, written out here
    X <- model.matrix(f); w <- weights(f, "prior"); b <- coef(f)
    X0 <- X; X0[, "awardsYes"] <- 0; X1 <- X; X1[, "awardsYes"] <- 1
    li <- fam$linkinv; me <- fam$mu.eta
    mu <- c(sum(w * li(X0 %*% b)), sum(w * li(X1 %*% b))) / sum(w)
    IFb <- (X * resid(f, "working") * f$weights) %*% stats::summary.glm(f)$cov.unscaled
    D <- cbind(colSums(w * me(drop(X0 %*% b)) * X0), colSums(w * me(drop(X1 %*% b)) * X1)) / sum(w)
    H <- cbind(w * (li(X0 %*% b) - mu[1]), w * (li(X1 %*% b) - mu[2])) / sum(w)
    survey::svyrecvar(H + IFb %*% D, des$cluster, des$strata, des$fpc)
  }
  for (fam in list(gaussian(), quasibinomial())) {
    gau <- fam$family == "gaussian"
    f <- survey::svyglm(if (gau) api00 ~ awards + ell + meals else hi ~ awards + ell + meals, design = ds, family = fam)
    V <- full(f, ds, fam)
    p <- suppressMessages(predictmeans(f, "awards", weights = "rows", average = if (gau) "link" else "response",
                                       adj = "none"))
    se <- if (gau) p$means$std.error else p$means$response.std.error
    dse <- if (gau) p$pairs$std.error else p$pairs$response.std.error
    expect_equal(se, sqrt(diag(V)), tolerance = 1e-10)
    expect_equal(dse, sqrt(V[1, 1] + V[2, 2] - 2 * V[1, 2]), tolerance = 1e-10)
    expect_identical(p$settings$survey_margins, "linearization")
    expect_match(p$settings$estimand, "SEs include the sampling error of the covariate mix")
  }
  # the model path of contrastmeans() and pm_joint() give the result's
  f <- survey::svyglm(api00 ~ awards + ell + meals, design = ds)
  p <- predictmeans(f, "awards", weights = "rows", adj = "none")
  C <- rbind(c(-1, 1)); colnames(C) <- c("No", "Yes")
  expect_equal(contrastmeans(f, "awards", ctrmatrix = C, weights = "rows")$contrasts$std.error, p$pairs$std.error,
               tolerance = 1e-12)
  expect_equal(pm_joint(f, "awards", weights = "rows")$statistic, (p$pairs$estimate / p$pairs$std.error)^2,
               tolerance = 1e-10)
  # the option: the covariate mix fixed (2.0.2)
  op <- options(predictmeans.survey_margins = FALSE)
  on.exit(options(op))
  p0 <- predictmeans(f, "awards", weights = "rows")
  K <- Kmatrix(f, "awards", weights = "rows")$K
  expect_equal(p0$means$std.error, unname(sqrt(rowSums((K %*% vcov(f)) * K))), tolerance = 1e-12)
  expect_null(p0$settings$survey_margins)
  options(op)
  # replicate weights: the jackknife of the margins, refitted
  rd <- survey::as.svrepdesign(ds, type = "JK1")
  fr <- survey::svyglm(hi ~ awards + ell + meals, design = rd, family = quasibinomial)
  X <- model.matrix(fr); X0 <- X; X0[, "awardsYes"] <- 0; X1 <- X; X1[, "awardsYes"] <- 1
  th <- survey::withReplicates(rd, function(wr, data) {
    b <- coef(suppressWarnings(glm.fit(X, fr$y, weights = wr, family = quasibinomial())))
    c(sum(wr * plogis(X0 %*% b)), sum(wr * plogis(X1 %*% b))) / sum(wr)
  })
  pr <- suppressMessages(predictmeans(fr, "awards", weights = "rows", average = "response"))
  expect_equal(pr$means$response.std.error, sqrt(diag(attr(th, "var"))), tolerance = 1e-8)
  expect_identical(pr$settings$survey_margins, "replicate weights")
})

test_that("survey margins: replicate designs with missing values, stored replicates, labels and advice", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data("api", package = "survey", envir = environment())
  # rows with NA: the same SEs as the complete-case design (the replicate weights are dropped once)
  d <- apiclus1
  d$ell[c(3, 50, 100)] <- NA
  rd <- survey::as.svrepdesign(survey::svydesign(id = ~dnum, weights = ~pw, data = d, fpc = ~fpc), type = "JK1")
  f <- survey::svyglm(api00 ~ awards + ell + meals, design = rd)
  cc <- survey::as.svrepdesign(survey::svydesign(id = ~dnum, weights = ~pw, data = d[!is.na(d$ell), ], fpc = ~fpc),
                               type = "JK1")
  fc <- survey::svyglm(api00 ~ awards + ell + meals, design = cc)
  p <- predictmeans(f, "awards", weights = "rows")
  expect_equal(p$settings$survey_margins, "replicate weights")
  expect_equal(p$means$std.error, predictmeans(fc, "awards", weights = "rows")$means$std.error, tolerance = 1e-10)
  # the fit's own replicates (return.replicates = TRUE) give the refits' SEs
  fr <- survey::svyglm(api00 ~ awards + ell + meals, design = rd, return.replicates = TRUE)
  expect_equal(predictmeans(fr, "awards", weights = "rows")$means$std.error, p$means$std.error, tolerance = 1e-6)
  # contrasts and joint tests say what their SEs include, and keep the means' covariance
  ds <- survey::svydesign(id = ~dnum, weights = ~pw, data = apiclus1, fpc = ~fpc)
  g <- survey::svyglm(api00 ~ stype + ell + meals, design = ds)
  pm <- predictmeans(g, "stype", weights = "rows")
  C <- rbind(c(1, -1, 0)); colnames(C) <- levels(apiclus1$stype)
  cm <- contrastmeans(g, "stype", ctrmatrix = C, weights = "rows")
  expect_equal(cm$settings$survey_margins, "linearization")
  expect_true(any(grepl("covariate mix (linearization)", capture.output(print(cm)), fixed = TRUE)))
  expect_equal(cm$contrasts$std.error, sqrt(drop(C %*% vcov(pm) %*% t(C))), tolerance = 1e-10)
  jt <- pm_joint(g, "stype", weights = "rows")
  expect_equal(attr(jt, "survey_margins"), "linearization")
  expect_true(any(grepl("covariate mix", capture.output(print(jt)), fixed = TRUE)))
  # "outer" with no factor averaged over: the covariates' rows, as "proportional"
  po <- predictmeans(g, "stype", weights = "outer")
  expect_equal(po$settings$survey_margins, "linearization")
  expect_equal(po$means$std.error, predictmeans(g, "stype", weights = "proportional")$means$std.error,
               tolerance = 1e-12)
  # a mix held fixed because the rows could not be checked: a caution that says why
  a <- pm_advice_survey(g, list(survey_margins = "covariate mix fixed", df_method = "residual"),
                        list(why = "the data rows do not rebuild the fit's model matrix"))
  expect_equal(a$id, "survey_margins_fixed")
  expect_match(a$text, "do not rebuild")
})

test_that("survey shares (proportional, cells), covariatemeans() and pm_slopes(): SEs = influence formula and refits", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data("api", package = "survey", envir = environment())
  d <- apiclus1
  ds <- survey::svydesign(id = ~dnum, weights = ~pw, data = d, fpc = ~fpc)
  f <- survey::svyglm(api00 ~ stype + sch.wide + ell, design = ds)
  b <- coef(f)
  w <- weights(f, "prior")
  IFb <- (model.matrix(f) * resid(f, "working") * f$weights) %*% f$naive.cov
  for (wt in c("proportional", "cells")) {
    op <- options(predictmeans.survey_margins = FALSE)
    p0 <- predictmeans(f, "stype", weights = wt)
    options(op)
    p <- predictmeans(f, "stype", weights = wt)
    # written out: mean a = sum_i w_i M_ia g_a(x_i) / sum w M (M: the rows of level a for "cells"), influence
    # w_i M_ia (g_a(x_i) - mean_a) / sum w M + D_a' IF_i(b), variance by survey::svyrecvar()
    H <- vapply(levels(d$stype), function(a) {
      nd <- d
      nd$stype <- factor(a, levels(d$stype))
      nd$ell <- mean(d$ell)
      g <- drop(model.matrix(~ stype + sch.wide + ell, nd) %*% b)
      wm <- w * (if (wt == "cells") d$stype == a else 1)
      wm * (g - sum(wm * g) / sum(wm)) / sum(wm)
    }, numeric(nrow(d)))
    Z <- IFb %*% t(Kmatrix(f, "stype", weights = wt)$K[, names(b)]) + H
    V <- survey::svyrecvar(Z, ds$cluster, ds$strata, ds$fpc)
    expect_equal(p$means$estimate, p0$means$estimate, tolerance = 1e-12)
    expect_equal(p$means$std.error, unname(sqrt(diag(V))), tolerance = 1e-8)
    expect_equal(p$settings$survey_margins, "linearization")
    expect_match(p$settings$estimand, "shares of the cells (linearization)", fixed = TRUE)
  }
  # replicate weights: each replicate's own fit and shares, on the response scale, for the means, the points of
  # covariatemeans() and the slopes of pm_slopes()
  rd <- update(survey::as.svrepdesign(ds, type = "JK1"), hi = as.numeric(api00 > 650))
  W <- weights(rd, "analysis")
  rvar <- function(th, thr) sqrt(diag(survey::svrVar(thr, rd$scale, rd$rscales, mse = rd$mse, coef = th)))
  ref <- function(fit, wt, fun, x = NULL) {
    dv <- rd$variables
    est <- function(wr, bb) vapply(levels(dv$stype), function(a) {
      nd <- dv
      nd$stype <- factor(a, levels(dv$stype))
      nd$ell <- if (is.null(x)) mean(dv$ell) else x
      m <- if (wt == "cells") wr * (dv$stype == a) else wr
      sum(m * fun(drop(model.matrix(delete.response(terms(fit)), nd) %*% bb))) / sum(m)
    }, numeric(1))
    list(est = est(weights(rd, "sampling"), coef(fit)),
         rep = t(vapply(seq_len(ncol(W)), function(r) est(W[, r], fit$replicates[r, ]), numeric(3))))
  }
  fq <- survey::svyglm(hi ~ stype + sch.wide + ell, design = rd, family = quasibinomial, return.replicates = TRUE)
  fl <- survey::svyglm(api00 ~ stype * ell + sch.wide, design = rd, return.replicates = TRUE)
  for (wt in c("proportional", "cells")) {
    pr <- predictmeans(fq, "stype", weights = wt, average = "response")
    r <- ref(fq, wt, plogis)
    expect_equal(pr$means$response, unname(r$est), tolerance = 1e-8)
    expect_equal(pr$means$response.std.error, unname(rvar(r$est, r$rep)), tolerance = 1e-8)
  }
  for (wt in c("rows", "cells")) {
    cm <- covariatemeans(fl, "stype", covariate = "ell", at = list(ell = 20), weights = wt)
    r <- ref(fl, wt, identity, 20)
    expect_equal(cm$means$estimate, unname(r$est), tolerance = 1e-8)
    expect_equal(cm$means$std.error, unname(rvar(r$est, r$rep)), tolerance = 1e-8)
    expect_equal(cm$settings$survey_margins, "replicate weights")
    sl <- pm_slopes(fl, "ell", "stype", at = 20, weights = wt)
    r1 <- ref(fl, wt, identity, 21)
    r0 <- ref(fl, wt, identity, 19)
    expect_equal(sl$slopes$estimate, unname((r1$est - r0$est) / 2), tolerance = 1e-6)
    expect_equal(sl$slopes$std.error, unname(rvar((r1$est - r0$est) / 2, (r1$rep - r0$rep) / 2)), tolerance = 1e-6)
  }
  expect_true(any(grepl("shares of the cells (replicate weights)", capture.output(print(cm)), fixed = TRUE)))
  expect_true(any(grepl("shares of the cells (replicate weights)", capture.output(print(sl)), fixed = TRUE)))
  expect_true("survey" %in% pm_publish(cm)$notes$kind)
  expect_true("survey" %in% pm_publish(sl)$notes$kind)
  # held fixed on request: the 2.0.2 SEs and the plain label
  op <- options(predictmeans.survey_margins = FALSE)
  c0 <- covariatemeans(fl, "stype", covariate = "ell", at = list(ell = 20), weights = "cells")
  options(op)
  expect_null(c0$settings$survey_margins)
  expect_false(isTRUE(all.equal(c0$means$std.error, cm$means$std.error)))
})

test_that("survey domains, factor() terms, difference curves and the survey advice (Rule 1 review 2026-12-22)", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data("api", package = "survey", envir = environment())
  dc <- survey::svydesign(id = ~dnum, weights = ~pw, data = apiclus1, fpc = ~fpc)
  dc <- survey::calibrate(dc, ~stype, c(6194 * c(0.7, 0.13, 0.17)))
  # a domain (weight 0 outside it): covariates at their mean in the domain, pm_slopes() at it too
  f <- suppressWarnings(survey::svyglm(api00 ~ stype + ell, design = subset(dc, ell < 15)))
  inside <- weights(f, "prior") > 0
  ell_dom <- mean(apiclus1$ell[inside])
  expect_equal(Kmatrix(f, "stype", weights = "proportional")$fctnames$ell, rep(ell_dom, 3), tolerance = 1e-12)
  expect_equal(pm_slopes(f, "ell", "stype")$settings$at, ell_dom, tolerance = 1e-12)
  # a domain without one level of a factor averaged over: its share is 0, the means are estimable
  f2 <- suppressWarnings(survey::svyglm(api00 ~ stype + comp.imp + ell, design = subset(dc, stype != "H")))
  p2 <- suppressMessages(predictmeans(f2, "comp.imp", weights = "proportional"))
  w2 <- weights(f2, "prior")
  sh <- tapply(w2, apiclus1$stype, sum)[c("E", "M")] / sum(w2)
  b2 <- coef(f2)
  e2 <- mean(apiclus1$ell[w2 > 0])
  base <- b2[["(Intercept)"]] + sum(sh * c(0, b2[["stypeM"]])) + b2[["ell"]] * e2
  expect_equal(p2$means$estimate, base + c(0, b2[["comp.impYes"]]), tolerance = 1e-10)
  expect_equal(p2$settings$survey_margins, "linearization")
  # factor() in the formula: the same means and SEs as the factor variable
  d <- apistrat
  d$s <- as.integer(d$stype)
  ds <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = d, fpc = ~fpc)
  ff <- survey::svyglm(api00 ~ factor(s) + ell, design = ds)
  d$sf <- factor(d$s)
  fv <- survey::svyglm(api00 ~ sf + ell, design = update(ds, sf = factor(s)))
  for (wt in c("rows", "proportional")) {
    pf <- predictmeans(ff, "factor(s)", weights = wt)
    pv <- predictmeans(fv, "sf", weights = wt)
    expect_equal(pf$means$estimate, pv$means$estimate, tolerance = 1e-10)
    expect_equal(pf$means$std.error, pv$means$std.error, tolerance = 1e-10)
  }
  expect_false(grepl("averaged over s ", predictmeans(ff, "factor(s)")$settings$estimand, fixed = TRUE))
  # difference curves say what their SEs include; "outer" has the shares' error in every front end
  g <- survey::svyglm(api00 ~ stype * ell + sch.wide, design = dc)
  cd <- covariatemeans(g, "stype", covariate = "ell", at = list(ell = c(10, 30)), weights = "cells", contr = c("E", "H"))
  expect_equal(cd$settings$survey_margins, "linearization")
  expect_true(any(grepl("shares of the cells (linearization)", capture.output(print(cd)), fixed = TRUE)))
  expect_true("survey" %in% pm_publish(cd, table = "pairs")$notes$kind)
  C <- rbind(c(1, -1))
  colnames(C) <- levels(apiclus1$sch.wide)
  expect_equal(covariatemeans(g, "stype", covariate = "ell", weights = "outer", contr = c("E", "H"))$settings$survey_margins,
               "linearization")
  expect_equal(contrastmeans(g, "sch.wide", ctrmatrix = C, weights = "outer")$settings$survey_margins, "linearization")
  expect_equal(attr(pm_joint(g, "sch.wide", weights = "outer"), "survey_margins"), "linearization")
  # covariates held at one value under the share weightings: a note that names them and points to "rows"
  a <- advice(predictmeans(g, "sch.wide", weights = "proportional"))
  expect_match(a$text[a$id == "survey_covariates_fixed"], "hold ell at one value")
  expect_false("survey_covariates_fixed" %in% advice(predictmeans(g, "sch.wide", weights = "rows"))$id)
  # a fallback says why and what to do
  a2 <- advice(predictmeans(g, "sch.wide", weights = "proportional", cov_reduce = "average"))
  expect_match(a2$text[a2$id == "survey_margins_fixed"], "To include it: use cov_reduce = mean")
})

test_that("weights = \"outer\": SEs with the error of each factor's shares (influence and jackknife by hand)", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data("api", package = "survey", envir = environment())
  d <- apiclus1
  dc <- survey::svydesign(id = ~dnum, weights = ~pw, data = d, fpc = ~fpc)
  fo <- api00 ~ sch.wide + stype * comp.imp + ell
  f <- survey::svyglm(fo, design = dc)
  ellv <- Kmatrix(f, "sch.wide", weights = "outer")$fctnames$ell[1]
  g <- expand.grid(stype = levels(d$stype), comp.imp = levels(d$comp.imp))
  # the means: products of each factor's survey-weighted shares over all its cells, fitted from weights wv
  mu_of <- function(wv, b = NULL) {
    if (is.null(b)) b <- coef(suppressWarnings(glm.fit(model.matrix(f), f$y, weights = wv / mean(wv))))
    sh <- lapply(c("stype", "comp.imp"), function(v) tapply(wv, d[[v]], sum) / sum(wv))
    W <- as.numeric(sh[[1]][as.integer(g$stype)] * sh[[2]][as.integer(g$comp.imp)])
    vapply(levels(d$sch.wide), function(l) {
      nd <- data.frame(g, sch.wide = factor(l, levels(d$sch.wide)), ell = ellv, api00 = 0)
      sum(W * drop(model.matrix(fo, nd) %*% b))
    }, numeric(1))
  }
  w0 <- weights(dc, "sampling")
  th0 <- mu_of(w0)
  po <- predictmeans(f, "sch.wide", weights = "outer")
  expect_equal(po$means$estimate, unname(th0), tolerance = 1e-10)
  expect_equal(po$settings$survey_margins, "linearization")
  # linearization: the influence of row i is w_i d mu / d w_i (refits), through svyrecvar()
  H <- t(vapply(seq_along(w0), function(i) {
    wv <- w0
    wv[i] <- wv[i] * (1 + 1e-6)
    (mu_of(wv) - th0) / 1e-6
  }, numeric(2)))
  v <- survey::svyrecvar(H, dc$cluster, dc$strata, dc$fpc, postStrata = dc$postStrata)
  expect_equal(unname(vcov(po)), unname(as.matrix(v)), tolerance = 1e-5)
  expect_false(isTRUE(all.equal(po$means$std.error,
                                predictmeans(f, "sch.wide", weights = "proportional")$means$std.error)))
  # replicate weights: the shares and coefficients of each replicate (jackknife by hand)
  dj <- survey::as.svrepdesign(dc, type = "JK1")
  fj <- survey::svyglm(fo, design = dj, return.replicates = TRUE)
  wr <- weights(dj, "analysis")
  thr <- t(vapply(seq_len(ncol(wr)), function(r) mu_of(wr[, r], fj$replicates[r, ]), numeric(2)))
  vj <- survey::svrVar(thr, dj$scale, dj$rscales, mse = dj$mse, coef = mu_of(w0, coef(fj)))
  pj <- predictmeans(fj, "sch.wide", weights = "outer")
  expect_equal(pj$settings$survey_margins, "replicate weights")
  expect_equal(unname(vcov(pj)), matrix(as.numeric(vj), 2), tolerance = 1e-10)
  # an additive model: "outer" gives the means and SEs of "proportional"
  fa <- survey::svyglm(api00 ~ sch.wide + stype + comp.imp + ell, design = dc)
  expect_equal(predictmeans(fa, "sch.wide", weights = "outer")$means[c("estimate", "std.error")],
               predictmeans(fa, "sch.wide", weights = "proportional")$means[c("estimate", "std.error")],
               tolerance = 1e-10)
  expect_false("survey_shares_fixed" %in% advice(po)$id)
  # too many cells of the factors averaged over: checked before they are built, with the reason and what to do
  orig <- predictmeans:::pm_svy_margins
  testthat::local_mocked_bindings(pm_svy_margins = function(...) orig(..., max_size = 20))
  ab <- advice(predictmeans(f, "sch.wide", weights = "outer"))
  expect_match(ab$text[ab$id == "survey_margins_fixed"], "too many cells of the factors averaged over \\(6\\)")
  expect_match(ab$text[ab$id == "survey_margins_fixed"], "use weights = \"proportional\"")
})

test_that("a level whose rows all have weight 0 (a survey domain, zero glm weights) is not estimable", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data("api", package = "survey", envir = environment())
  ps <- survey::postStratify(survey::svydesign(id = ~dnum, weights = ~pw, data = apiclus1, fpc = ~fpc), ~stype,
                             data.frame(stype = c("E", "H", "M"), Freq = c(4421, 755, 1018)))
  f <- suppressWarnings(survey::svyglm(api00 ~ stype + meals, design = subset(ps, stype != "H")))
  p <- suppressMessages(predictmeans(f, "stype", adj = "none"))
  expect_equal(is.na(p$means$estimate), c(FALSE, TRUE, FALSE))
  expect_equal(is.na(p$pairs$estimate), c(TRUE, FALSE, TRUE))
  d <- apiclus1
  d$w <- ifelse(d$stype == "H", 0, 1)
  g <- suppressWarnings(glm(api00 ~ stype + meals, data = d, weights = w))
  pg <- suppressWarnings(suppressMessages(predictmeans(g, "stype")))
  expect_true(is.na(pg$means$estimate[2]))
  # (the covariate at its mean over the rows in the fit: weight 0 rows are not)
  expect_equal(pg$means$estimate[-2], unname(predict(g, data.frame(stype = c("E", "M"), meals = mean(d$meals[d$w > 0])))),
               tolerance = 1e-10)
})

test_that("GEE and survey fits: dispersion, bias adjustment and tests are the fit's own; no permutations or R2", {
  skip_on_cran()
  skip_if_not_installed("survey")
  d <- pm_conf_data()
  d <- d[order(d$Blk), ]
  d$w <- as.numeric(d$Blk)
  ds <- survey::svydesign(~ Blk, weights = ~ w, data = d)
  s <- survey::svyglm(y ~ A*x, ds)
  v <- as.data.frame(varcomp(s))
  expect_equal(v$vcov, as.numeric(summary(s)$dispersion), tolerance = 1e-3)       # (was 22.25 instead of 0.53)
  # F tests with the design df: survey's own Wald test (a likelihood ratio ignored the design)
  a <- pm_anova(s, type = "III")
  r <- survey::regTermTest(s, ~ A:x, method = "Wald")
  expect_equal(a["A:x", "F"], drop(r$Ftest))
  expect_equal(a["A:x", ncol(a)], drop(r$p))
  ck <- as.data.frame(quiet(pm_check(s)))
  expect_equal(ck$p.value[ck$check == "Interaction: A:x"], drop(r$p), tolerance = 1e-6)
  # mean of a log response: exp(mean + variance/2)
  l <- survey::svyglm(log(y + 9) ~ A*x, ds)
  m <- quiet(predictmeans(l, "A", bias_adjust = TRUE))$means
  expect_equal(m$response, exp(m$estimate + as.numeric(summary(l)$dispersion)/2) - 9, tolerance = 1e-6)
  expect_error(R2_model(s), "does not handle svyglm")
  skip_if_not_installed("geepack")
  g <- geepack::geeglm(cnt ~ A*x, id = Blk, data = d, family = poisson, corstr = "exchangeable")
  v <- as.data.frame(varcomp(g))
  expect_equal(c(v$vcov, v$SE), as.numeric(unlist(summary(g)$dispersion[1, 1:2])), tolerance = 1e-3)
  b <- coef(g)[5:6]
  a <- pm_anova(g, type = "III")
  stat <- if ("F" %in% names(a)) a["A:x", "F"]*2 else a["A:x", "Chisq"]
  expect_equal(stat, drop(b %*% solve(vcov(g)[5:6, 5:6], b)), tolerance = 1e-6)
  expect_error(R2_model(g), "does not handle GEE")
  expect_error(permmodels(g, nperm = 9), "ignore the clusters")
  expect_error(bootmodels(g, nsim = 9), "does not handle GEE")
  expect_s3_class(quiet(pm_check(g)), "pm_check")
})

test_that("CookD() of geeglm fits with waves equals fits without each group", {
  skip_on_cran()
  skip_if_not_installed("geepack")
  set.seed(8)
  d <- data.frame(id = rep(1:10, each = 5), t = 1:5, A = gl(2, 5, 50), x = rnorm(50))
  d$y <- rnorm(10)[d$id] + d$x + rnorm(50)
  d <- d[-c(3, 11, 27, 40), ]
  fit <- function(d) geepack::geeglm(y ~ A + x, id = id, waves = t, data = d, corstr = "ar1")
  g <- fit(d)
  ref <- vapply(1:10, function(i) {
    b <- coef(g) - coef(fit(d[d$id != i, ]))
    drop(b %*% solve(g$geese$vbeta.naiv, b))/length(b)               # (the model-based covariance)
  }, 0)
  expect_equal(unname(as.vector(quiet(CookD(g, "id", plot = FALSE)))), ref, tolerance = 1e-6)
  # waves that are not those of the fit any more
  w <- d$t
  h <- geepack::geeglm(y ~ A + x, id = id, waves = w, data = d, corstr = "ar1")
  w <- rev(w)
  expect_error(quiet(CookD(h, "id", plot = FALSE)), "waves.*have changed since the fit")
})
