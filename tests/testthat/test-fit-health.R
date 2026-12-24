## Fit health (R/fit-health.R, dev/review-advice-health.md): the same findings for every class, reported by every
## front end. Simulated data of the maintainer's Nematodirus design (dev/sim-advice-health.R); the references are
## the engines' own estimates and SEs.
health_ids <- c("param_at_boundary", "component_at_boundary", "loglik_na", "vcov_not_usable", "vcov_engine_nan",
                "aliased_fixed", "collinear_covariate", "gam_reml_aliased")
text_of <- function(x, id) advice(x)$text[advice(x)$id == id]

nem_data <- function(seed = 1, nanimal = 40, mu0 = -1.2) {
  set.seed(seed)
  an <- data.frame(VID = factor(seq_len(nanimal)),
                   Group = factor(rep(c("Ewe_R", "Ewe_S", "Lamb_R", "Lamb_S"), each = nanimal / 4)))
  an$x <- stats::rnorm(nanimal)
  an$u <- stats::rnorm(nanimal, 0, 0.3)
  ewe <- grepl("^Ewe", an$Group)
  d <- rbind(transform(an, Collection = ifelse(ewe, "1", "3")), transform(an, Collection = ifelse(ewe, "2", "4")))
  d$Collection <- factor(d$Collection)
  d$y <- stats::rnbinom(nrow(d), size = 0.5, mu = exp(mu0 + 0.8 * grepl("Lamb", d$Group) + 0.3 * d$x + d$u))
  d
}

test_that("quasi-separation in a log-link count GLMM: param_at_boundary names the sparse levels, not large_se", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  db <- nem_data(2, 24, -2)
  g <- quiet(glmmTMB::glmmTMB(y ~ Group * x + (1 | VID), data = db, family = glmmTMB::nbinom2))
  b <- glmmTMB::fixef(g)$cond
  expect_gt(abs(b[["(Intercept)"]]), 10)                              # (the engine's own estimate diverges)
  r <- quiet(predictmeans(g, "Group", adj = "none"))
  expect_true("param_at_boundary" %in% ids_of(r))
  expect_false("large_se" %in% ids_of(r))
  expect_match(text_of(r, "param_at_boundary"), "Group Ewe_R 1 non-zero of 12")
  expect_match(text_of(r, "component_at_boundary"), "reduces to a Poisson")
  # (Ewe_R's only non-zero count is at its largest x: with a slope per group the fit runs to the boundary along x
  # there (glm's coefficients keep moving), on its rows other than the two at that x: complete separation)
  expect_match(text_of(r, "param_at_boundary"), "No finite estimate exists for 10 of 48 rows, along a covariate within Group Ewe_R", fixed = TRUE)
  expect_true(is.na(r$means$std.error[r$means$Group == "Ewe_R"]))
  expect_true(is.finite(r$means$std.error[r$means$Group == "Lamb_S"]))
})

test_that("semireg_tmb on sparse data: param_at_boundary and vcov_engine_nan on the fit, carried into semipred", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  db <- nem_data(2, 24, -2)
  f <- quiet(semireg_tmb(y ~ Group + s(x, by = Group, bs = "os") + (1 | VID), data = db, family = glmmTMB::nbinom2))
  expect_true(all(is.finite(as.matrix(f$CovMat))))
  # quasi-separation (Ewe_R: 1 non-zero count of 12): its MLE is finite, so whether a cell's SE passes the limit
  # depends on where the optimizer stops; checked against the engine's own SEs (CI lesson of 2026-12-07)
  se_eng <- sqrt(diag(stats::vcov(f$semer)$cond))
  expect_identical("param_at_boundary" %in% ids_of(f), !is.null(pm_fit_health(f)$boundary))
  expect_false("not_converged" %in% ids_of(f))                         # (explained by the boundary)
  expect_false(any(grepl("still valid", advice(f)$text)))
  s <- quiet(semipred(f, "Group", "x", contr = c("Lamb_R", "Lamb_S")))
  expect_identical("param_at_boundary" %in% ids_of(s), "param_at_boundary" %in% ids_of(f))
  expect_identical("param_at_boundary" %in% ids_of(quiet(predictmeans(f, "Group"))), "param_at_boundary" %in% ids_of(f))
  # vcov_engine_nan follows glmmTMB's own SEs, whichever point the optimizer stops at (NaN here with R 4.6.2,
  # finite on R-devel's CI run of 2026-12-07)
  engine_nan <- !all(is.finite(sqrt(diag(stats::vcov(f$semer)$cond))))
  expect_identical("vcov_engine_nan" %in% ids_of(f), engine_nan)
  expect_identical("vcov_engine_nan" %in% ids_of(s), engine_nan)
})

test_that("separation in a logistic glm and a zero-inflation intercept at its bound", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(2)
  ds <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), x = stats::rnorm(90))
  ds$ev <- stats::rbinom(90, 1, c(0.3, 0.5, 0)[ds$A])
  m <- stats::glm(ev ~ A + x, binomial, ds)
  cf <- summary(m)$coefficients
  expect_gt(cf["Ac", "Std. Error"], 100)                               # (glm's own SE)
  r <- quiet(predictmeans(m, "A", adj = "none"))
  expect_true("param_at_boundary" %in% ids_of(r))
  expect_match(text_of(r, "param_at_boundary"), "Ac -18.8 \\(SE 1960\\)")
  expect_match(text_of(r, "param_at_boundary"), "No finite estimate exists for A c \\(the fit runs to infinity\\)")
  expect_match(text_of(r, "param_at_boundary"), "no events or only events")
  set.seed(4)
  dz <- data.frame(A = factor(rep(c("a", "b", "c"), 60)), g = factor(rep(1:12, each = 15)))
  dz$y <- stats::rpois(180, exp(1 + 0.3 * as.numeric(dz$A)))
  z <- quiet(glmmTMB::glmmTMB(y ~ A + (1 | g), data = dz, family = poisson, ziformula = ~1))
  expect_lt(glmmTMB::fixef(z)$zi[[1]], -10)
  rz <- quiet(predictmeans(z, "A"))
  expect_false("param_at_boundary" %in% ids_of(rz))                    # (the conditional model is sound)
  expect_match(text_of(rz, "component_at_boundary"), "ziformula = ~0")
  expect_identical(advice(rz)$level[advice(rz)$id == "component_at_boundary"], "note")
})

test_that("aliased fixed effects: aliased_fixed names the dropped column and the confounded pair, in every class", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- nem_data()
  d$ly <- log1p(d$y)
  fits <- list(lm = lm(ly ~ Group + Collection + x, data = d),
               lmer = quiet(lme4::lmer(ly ~ Group + Collection + x + (1 | VID), data = d)),
               glmmTMB = quiet(glmmTMB::glmmTMB(y ~ Group + Collection + x + (1 | VID), data = d,
                                            family = glmmTMB::nbinom2)))
  for (k in names(fits)) {
    r <- quiet(predictmeans(fits[[k]], "Group", adj = "none"))
    expect_true("aliased_fixed" %in% ids_of(r), label = k)
    expect_match(text_of(r, "aliased_fixed"), "Collection4", label = k)
    # (the empty-cell warning names the pair; aliased_fixed points to it rather than repeating it)
    expect_warning(predictmeans(fits[[k]], "Group"), "'Group' and 'Collection' are confounded")
    expect_match(text_of(r, "aliased_fixed"), "named in the warning on empty cells", label = k)
    expect_true(any(vapply(pm_fit_health(fits[[k]])$aliased$pairs, function(p) setequal(p, c("Group", "Collection")),
                           logical(1))), label = k)
    expect_true(all(is.na(r$pairs$estimate[r$pairs$over %in% "none"])), label = k)   # (numbers as before)
  }
})

test_that("clean fits of several classes give no fit-health advice (also a covariate in tiny units)", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  dc <- nem_data(seed = 5, nanimal = 120, mu0 = 1)
  dc$x_small <- dc$x / 1000                                            # (coefficient x 1000: not a boundary)
  fits <- list(glmmTMB = quiet(glmmTMB::glmmTMB(y ~ Group + x + (1 | VID), data = dc, family = glmmTMB::nbinom2)),
               lm = lm(log1p(y) ~ Group + x, data = dc),
               glm = stats::glm(y ~ Group + x_small, poisson, dc),
               lmer = quiet(lme4::lmer(log1p(y) ~ Group + x + (1 | VID), data = dc)))
  for (k in names(fits)) {
    expect_false(any(health_ids %in% ids_of(quiet(predictmeans(fits[[k]], "Group")))), label = k)
  }
  expect_null(pm_fit_health(fits$glm)$boundary)
})

test_that("conformance classes (helper-conformance.R): no false fit-health alarm on their ordinary fits", {
  skip_on_cran()
  fits <- pm_conf_fits(environment())
  for (k in names(fits)) {
    h <- pm_fit_health(fits[[k]])
    expect_length(h$vcov_bad, 0)
    expect_null(h$aliased, label = k)
    # (tmb_nb: the counts are Poisson, so the negative binomial size is at its bound: a true finding, a note)
    expect_true(is.null(h$boundary) || all(h$boundary$part == "disp"), label = k)
    # (loglik_na follows the fit's own logLik(): glmmTMB gives NA when its Hessian is not positive definite, which
    # for tmb_nb, with the size at its bound, depends on the platform's rounding (R-devel, 2026-12-08))
    expect_identical(isTRUE(h$loglik_na), k == "tmb_nb" && !isTRUE(fits[[k]]$sdr$pdHess), label = k)
  }
  skip_if_not_installed("glmmTMB")
  r <- quiet(predictmeans(fits$tmb_nb, "A"))
  expect_false("param_at_boundary" %in% ids_of(r))
  expect_identical(advice(r)$level[advice(r)$id == "component_at_boundary"],
                   if (isTRUE(pm_fit_health(fits$tmb_nb)$loglik_na)) "caution" else "note")
})

test_that("a covariance without finite SEs: NaN SEs with vcov_not_usable; plots of a boundary fit carry a caption", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  m <- lm(breaks ~ wool + tension, warpbreaks)
  # a saturated model: no residual df, valid means, SEs not computable
  sat <- lm(breaks ~ wool * tension, warpbreaks[!duplicated(warpbreaks[c("wool", "tension")]), ])
  rs <- quiet(predictmeans(sat, "wool:tension"))
  expect_equal(sort(rs$means$estimate), sort(unname(stats::fitted(sat))), tolerance = 1e-10)
  expect_true(all(is.nan(rs$means$std.error)))
  expect_match(text_of(rs, "vcov_not_usable"), "no residual df")
  db <- nem_data(2, 24, -2)
  g <- quiet(glmmTMB::glmmTMB(y ~ Group * x + (1 | VID), data = db, family = glmmTMB::nbinom2))
  r <- quiet(predictmeans(g, "Group", adj = "none"))
  expect_match(ggplot2::autoplot(r)$labels$caption, "Caution: (fitted values at the boundary in this fit|complete separation)")
  f <- quiet(semireg_tmb(y ~ Group + s(x, by = Group, bs = "os") + (1 | VID), data = db, family = glmmTMB::nbinom2))
  s <- quiet(semipred(f, "Group", "x", contr = c("Lamb_R", "Ewe_R")))
  expect_match(ggplot2::autoplot(s)$labels$caption, "Caution: (fitted values at the boundary in this fit|complete separation)")
  # a clean fit: no caption from the advice
  expect_null(pm_advice_plot_caption(quiet(predictmeans(m, "tension"))))
})

test_that("ordinal separation (polr: a level with all its responses in the top class; degenerate SE)", {
  skip_on_cran()
  set.seed(3)
  do <- data.frame(A = factor(rep(c("a", "b", "c"), each = 40)))
  do$r <- factor(c(sample(1:3, 40, TRUE), sample(1:3, 40, TRUE), rep(3, 40)), levels = 1:3, ordered = TRUE)
  p <- quiet(MASS::polr(r ~ A, do, Hess = TRUE))
  cf <- summary(p)$coefficients
  expect_gt(abs(cf["Ac", "Value"] / cf["Ac", "Std. Error"]), 1000)    # (MASS's own degenerate SE)
  r <- quiet(predictmeans(p, "A"))
  expect_match(text_of(r, "param_at_boundary"), "Ac 18.9")
  expect_match(text_of(r, "param_at_boundary"), "lowest or highest classes")
  skip_if_not_installed("ordinal")
  expect_error(quiet(predictmeans(quiet(ordinal::clm(r ~ A, data = do)), "A")), "no usable covariance")   # (clm: no SEs)
})

test_that("few_re_levels on front-end results: a random factor with 4 levels; not a semireg fit's smooth blocks", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(6)
  d <- data.frame(T = factor(rep(c("a", "b", "c"), 8)), Blk = factor(rep(1:4, each = 6)))
  d$y <- as.numeric(d$T) + stats::rnorm(4, 0, 1)[d$Blk] + stats::rnorm(24)
  r <- quiet(predictmeans(lme4::lmer(y ~ T + (1 | Blk), d), "T"))
  expect_match(text_of(r, "few_re_levels"), "Few levels for Blk \\(4\\)")
  dn <- nem_data()
  f <- quiet(semireg_tmb(y ~ Group + s(x, by = Group, bs = "os") + (1 | VID), data = dn, family = glmmTMB::nbinom2))
  expect_false("few_re_levels" %in% ids_of(f))                        # (smooth blocks of 8 are not random factors)
  data("wine", package = "ordinal", envir = environment())
  expect_false("few_re_levels" %in% ids_of(quiet(predictmeans(quiet(ordinal::clmm(rating ~ temp + (1 | judge), data = wine)),
                                                          "temp"))))   # (9 judges)
})

test_that("advice of anova tables is printed at print time; pm_joint() and survmeans() carry advice", {
  skip_on_cran()
  dat <- Oats
  dat$nitro <- factor(dat$nitro)
  ub <- lme4::lmer(yield ~ nitro * Variety + (1 | Block), data = dat[-c(1, 5), ])
  tab <- anova(ub, type = 1)
  expect_false(any(grepl("Advice:", attr(tab, "heading"))))
  expect_output(print(tab), "Advice:")
  op <- options(predictmeans.advice = FALSE)                # (read when printed, not when made)
  out <- tryCatch(utils::capture.output(print(tab)), finally = options(op))
  expect_false(any(grepl("Advice:", out)))
  # pm_joint(): the fit's advice, printed below its table
  set.seed(6)
  d <- data.frame(T = factor(rep(c("a", "b", "c"), 8)), Blk = factor(rep(1:4, each = 6)))
  d$y <- as.numeric(d$T) + stats::rnorm(4, 0, 1)[d$Blk] + stats::rnorm(24)
  j <- quiet(pm_joint(lme4::lmer(y ~ T + (1 | Blk), d), "T"))
  expect_s3_class(j, "data.frame")
  expect_true("few_re_levels" %in% ids_of(j))
  expect_output(print(j), "Few levels for Blk")
  # survmeans() of a Cox fit with monotone likelihood (no events in one level)
  set.seed(7)
  ds <- data.frame(A = factor(rep(c("a", "b"), each = 30)), time = stats::rexp(60))
  ds$status <- ifelse(ds$A == "b", 0, 1)
  cx <- quiet(survival::coxph(survival::Surv(time, status) ~ A, data = ds))
  expect_gt(abs(stats::coef(cx)[["Ab"]]), 10)                    # (coxph's own estimate diverges)
  sm <- quiet(survmeans(cx, "A"))
  expect_true("param_at_boundary" %in% ids_of(sm))
})

## Rule no. 1 review of the block (2026-12-07): clean fits that the coefficient rule flagged, and the missed cases
test_that("the boundary rule judges fitted cells: large log-scale intercepts and uncentred covariates are clean", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(1)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), 400)))
  d$y <- stats::rpois(1200, 1e5 * c(1, 1.1, 1.2)[d$A])
  d$t <- stats::rexp(1200, 1 / 1e6)
  d$s <- 1
  d$yy <- stats::rnorm(1200, 3e5, 1e3)
  set.seed(2)
  dy <- data.frame(A = factor(rep(c("a", "b"), 60)), year = rep(2010:2020, length.out = 120))
  dy$ev <- stats::rbinom(120, 1, stats::plogis(-0.5 + 0.1 * (dy$year - 2015) * (dy$A == "b")))
  dg <- data.frame(A = factor(rep(c("a", "b"), 50)), g = factor(rep(1:10, 10)))
  dg$y <- stats::rnorm(100, 1e6, 1e5)
  clean <- list(poisson_1e5 = stats::glm(y ~ A, poisson, d),
                survreg_seconds = survival::survreg(survival::Surv(t, s) ~ A, d),
                gaussian_log = stats::glm(yy ~ A, stats::gaussian("log"), d, start = c(log(3e5), 0, 0)),
                logistic_year = stats::glm(ev ~ A * year, binomial, dy),
                glmmTMB_gaussian_1e6 = quiet(glmmTMB::glmmTMB(y ~ A + (1 | g), dg)))
  for (k in names(clean)) expect_null(pm_fit_health(clean[[k]])$boundary, label = k)
})

test_that("review cases: aliased zero inflation, all-events separation, multinom, semireg anova, p-value plot captions", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(3)
  dz <- data.frame(A = factor(rep(c("a", "b", "c"), 60)), g = factor(rep(1:12, each = 15)))
  dz$B <- dz$A
  dz$y <- stats::rpois(180, 3)
  z <- quiet(glmmTMB::glmmTMB(y ~ A + (1 | g), dz, family = poisson, ziformula = ~ A + B))
  expect_true(all(c("zi: Bb", "zi: Bc") %in% pm_fit_health(z)$aliased$terms))   # (was lost: NA in the zi block)
  set.seed(2)
  ds <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), x = stats::rnorm(90))
  ds$ev <- stats::rbinom(90, 1, c(0.3, 0.5, 1)[ds$A])
  r <- quiet(predictmeans(stats::glm(ev ~ A + x, binomial, ds), "A", adj = "none"))
  expect_match(text_of(r, "param_at_boundary"), "No finite estimate exists for A c")
  expect_match(ggplot2::autoplot(r, type = "pvalue")$labels$caption, "Caution")
  expect_match(ggplot2::autoplot(r, type = "pairs")$labels$caption, "Caution")
  set.seed(4)
  dm <- data.frame(A = factor(rep(c("a", "b", "c"), each = 40)))
  dm$k <- factor(ifelse(dm$A == "c", sample(c("u", "v"), 120, TRUE), sample(c("u", "v", "w"), 120, TRUE)))
  expect_true(any(grepl("^w: Ac", pm_fit_health(quiet(nnet::multinom(k ~ A, dm, trace = FALSE)))$boundary$term)))
  data("Dialyzer", package = "nlme", envir = environment())
  fm <- quiet(semireg(rate ~ s(pressure, by = QB, k = 6) + (1 | Subject), data = Dialyzer))
  expect_false("few_re_levels" %in% ids_of(quiet(anova(fm))))             # (smooth blocks are not random factors)
})


## Constructed findings: the wording and order of the rows do not depend on where an optimizer stops (which differs
## between R versions and BLAS, the lesson of the CI run of 2026-12-07)
health_h <- function(...) {
  h <- list(aliased = NULL, vcov_bad = character(0), engine_nan = FALSE, few_levels = NULL, kind = "count",
            sparse = NULL, separated = NULL, separated_smooths = character(0), loglik_na = FALSE,
            boundary = data.frame(part = c("cond", "cond", "zi"), term = c("(Intercept)", "GroupEwe_S", "(Intercept)"),
                                  estimate = c(-30, 28, -17.7), se = c(2e31, 2e31, NaN), link = "log",
                                  stringsAsFactors = FALSE))
  utils::modifyList(h, list(...), keep.null = TRUE)
}
sparse_rows <- function(k_r = 0) {
  data.frame(factor = "Group", level = c("Ewe_R", "Ewe_S"), what = "non-zero", k = c(k_r, 3), n = c(72, 68),
             ref = c(FALSE, TRUE), stringsAsFactors = FALSE)
}
advice_rows <- function(h) do.call(rbind, unname(pm_health_advice(NULL, h)))

test_that("fit-health rows: separation, component, logLik, covariance, in that order, with the right levels", {
  sp <- sparse_rows(0)
  a <- advice_rows(health_h(sparse = sp, separated = sp[1, ], separated_smooths = "s_FEC1BV_GroupEwe_R",
                            loglik_na = TRUE, engine_nan = TRUE, sep_label = "Group Ewe_R",
                            sep_dir = matrix(1, 1, 1, dimnames = list("GroupEwe_R", "separation"))))
  expect_identical(a$id, c("param_at_boundary", "component_at_boundary", "loglik_na", "vcov_engine_nan"))
  expect_identical(a$level, c("caution", "caution", "caution", "note"))
  t1 <- a$text[1]
  expect_match(t1, "complete separation")
  expect_match(t1, "No finite estimate exists for Group Ewe_R")
  expect_match(t1, "s_FEC1BV_GroupEwe_R of the separated level", fixed = TRUE)
  expect_match(t1, "Group's reference level Ewe_S is itself sparse (3 non-zero of 68)", fixed = TRUE)
  expect_false(grepl("zero-inflation", t1))                            # (its own row)
  expect_match(a$text[2], "once the separation above is resolved, and compare the AIC of the refits (this fit has none)",
               fixed = TRUE)
  expect_match(a$text[3], "logLik, AIC and BIC of this fit are NA")
  expect_match(a$text[4], "variances at 0 and the parameters at the boundary named above")
  expect_match(a$text[4], "reliable only for coefficients not named above")
})

test_that("fit-health rows: quasi-separation, and a zero-inflation bound alone is a note", {
  a <- advice_rows(health_h(sparse = sparse_rows(1)))
  expect_match(a$text[1], "quasi-separation")
  expect_false(grepl("complete separation|fitted to no information", a$text[1]))
  expect_false(any(c("loglik_na", "vcov_engine_nan") %in% a$id))
  expect_match(a$text[2], "ziformula = ~0) once the separation above is resolved, and compare AIC.", fixed = TRUE)
  expect_identical(a$level[2], "note")                                 # (not part of a failed fit)
  h <- health_h()
  h$boundary <- h$boundary[3, ]
  z <- advice_rows(h)
  expect_identical(z$id, "component_at_boundary")
  expect_identical(z$level, "note")
  expect_match(z$text, "Refit without it (ziformula = ~0) and compare AIC.", fixed = TRUE)
  ze <- advice_rows(utils::modifyList(h, list(engine_nan = TRUE)))
  expect_identical(ze$level[ze$id == "component_at_boundary"], "caution")
  expect_false(grepl("reliable only", ze$text[ze$id == "vcov_engine_nan"]))   # (no coefficient named above)
})

test_that("a covariance with negative variances is not usable (NaN SEs)", {
  bl <- list(part = "cond", link = "log", known = TRUE, est = c("(Intercept)" = -34, GroupB = 33),
             V = matrix(c(-1, 0, 0, 2), 2, dimnames = rep(list(c("(Intercept)", "GroupB")), 2)), X = NULL)
  b <- pm_health_boundary_block(bl)
  expect_true(is.nan(b$se[b$term == "(Intercept)"]))
})

test_that("complete separation in a semireg_tmb fit with a zero-inflation part: semipred refuses the contrast", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- nem_data(3, 72, -1.5)
  d$y[d$Group == "Ewe_R"] <- 0                                         # (no non-zero count: complete separation)
  f <- quiet(semireg_tmb(y ~ Group + s(x, by = Group, bs = "os") + (1 | VID), data = d, family = glmmTMB::nbinom2,
                     ziformula = ~1))
  a <- advice(f)
  expect_identical(a$id[1], "param_at_boundary")
  expect_match(a$text[1], "complete separation")
  expect_match(a$text[1], "No finite estimate exists for Group Ewe_R")
  expect_match(a$text[1], "s_x_GroupEwe_R")
  # (the other rows follow the engine's own values, which depend on where the optimizer stops)
  ll_na <- is.na(as.numeric(stats::logLik(f$semer)))
  expect_identical("loglik_na" %in% a$id, ll_na)
  # (a difference with the separated level: estimates, no limits and no test; others as usual)
  se <- quiet(semipred(f, "Group", "x", contr = c("Lamb_R", "Ewe_R")))
  expect_true(all(is.na(se$pairs$std.error)) && !all(is.na(se$pairs$estimate)))
  expect_true(all(se$pairs$estimate[!is.na(se$pairs$estimate)] == Inf))     # (Lamb_R - Ewe_R, Ewe_R at -Inf)
  expect_null(se$settings$test)
  s <- quiet(semipred(f, "Group", "x", contr = c("Lamb_R", "Lamb_S")))
  # (this fit's covariance has a condition number near 1e20 (the separated level), so which SEs round to NaN
  # depends on the runner's floating point (ubuntu CI, 2026-12-08). What holds on every platform: the covariance is
  # flagged, and an SE is finite and positive or NaN, never a finite wrong sign)
  expect_true(any(c("vcov_engine_nan", "vcov_not_usable") %in% advice(s)$id))
  sse <- s$pairs$std.error
  expect_true(all(is.nan(sse) | (is.finite(sse) & sse > 0)))
  expect_true(all(is.finite(s$pairs$estimate)))                         # (no separated level in this contrast)
  expect_identical(advice(s)$id[1], "param_at_boundary")
})

## Means, pairs, contrasts and curve points that use a completely separated level (no maximum likelihood estimate):
## estimate kept, SE, limits and tests NA (pm_separated_rows(), R/fit-health.R); every other row as before (the
## engine's own Wald values); quasi-separation keeps its Wald numbers
sep_glm <- function() {
  set.seed(2)
  ds <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), x = stats::rnorm(90))
  ds$ev <- stats::rbinom(90, 1, c(0.3, 0.5, 0)[ds$A])
  ds
}

test_that("pm_separated_rows(): the separated level's means, slopes and pairs; not effects within it, nor scaling", {
  ds <- sep_glm()
  ds$B <- factor(rep(c("u", "v"), 45))
  m <- stats::glm(ev ~ A + B + x, binomial, ds)
  h <- pm_fit_health(m)
  expect_identical(h$sep_label, "A c")
  cn <- names(stats::coef(m))
  L <- rbind(mean_c = c(1, 0, 1, 0.5, 0), mean_b = c(1, 1, 0, 0.5, 0), c_minus_a = c(0, 0, 1, 0, 0),
             a_minus_b = 25 * c(0, -1, 0, 0, 0), B_within_c = c(0, 0, 0, 1, 0), over_A = c(1, 1/3, 1/3, 0.5, 0))
  colnames(L) <- cn
  expect_identical(unname(pm_separated_rows(L, h)), c(TRUE, FALSE, TRUE, FALSE, FALSE, TRUE))
  expect_identical(pm_separated_rows(L, NULL), rep(FALSE, nrow(L)))
  # with the interaction the B effect within c has no estimate either
  mi <- stats::glm(ev ~ A * B, binomial, ds)
  hi <- pm_fit_health(mi)
  Li <- matrix(0, 1, length(stats::coef(mi)), dimnames = list(NULL, names(stats::coef(mi))))
  Li[, c("Bv", "Ac:Bv")] <- 1
  expect_true(pm_separated_rows(Li, hi))
})

test_that("predictmeans and contrastmeans: NA SEs and tests for a separated level, the rest unchanged", {
  ds <- sep_glm()
  m <- stats::glm(ev ~ A + x, binomial, ds)
  r <- quiet(predictmeans(m, "A", adj = "none"))
  mc <- r$means[r$means$A == "c", ]
  expect_identical(mc$estimate, -Inf)                    # (its limit: no events)
  expect_identical(mc$response, 0)
  expect_true(is.na(mc$std.error) && is.na(mc$conf.low) && is.na(mc$response.conf.high))
  expect_true(is.na(r$mean_table$Table$LetterGrp[3]))
  expect_true(is.na(r[["Standard Error of Means"]][["c"]]))
  pc <- r$pairs[r$pairs$level2 == "c" | r$pairs$level1 == "c", ]
  expect_true(all(pc$estimate == Inf) && all(is.na(pc$std.error)) && all(is.na(pc$p.value)))
  # (a - b: glm's own Wald test, A = a the reference level)
  ab <- r$pairs[r$pairs$level1 == "a" & r$pairs$level2 == "b", ]
  cf <- summary(m)$coefficients
  expect_equal(abs(ab$statistic), abs(cf["Ab", "z value"]), tolerance = 1e-6)
  expect_equal(ab$p.value, cf["Ab", "Pr(>|z|)"], tolerance = 1e-6)
  expect_match(text_of(r, "param_at_boundary"), "No finite estimate exists for A c")
  expect_match(text_of(r, "param_at_boundary"), "have no SE, limits or p-value")
  ct <- quiet(contrastmeans(m, "A", ctrmatrix = rbind(c(1, -1, 0), c(1, 0, -1))))
  expect_equal(ct$contrasts$p.value[1], cf["Ab", "Pr(>|z|)"], tolerance = 1e-6)
  expect_true(is.na(ct$contrasts$std.error[2]) && is.na(ct$contrasts$p.value[2]))
  expect_identical(advice(ct)$id[1], "param_at_boundary")
})

test_that("covariatemeans: curve points and differences at the boundary have NA SEs, and no test of the lines", {
  skip_on_cran()
  ds <- sep_glm()
  m <- stats::glm(ev ~ A * x, binomial, ds)
  cm <- quiet(covariatemeans(m, "A", "x"))
  expect_true(all(is.na(cm$means$std.error[cm$means$A == "c"])))
  expect_true(all(is.finite(cm$means$std.error[cm$means$A != "c"])))
  d1 <- quiet(covariatemeans(m, "A", "x", contr = c(1, 3)))
  # (a - c: +Inf over the range of c's data; beyond it the sign is not determined (the slope of c has none): NA)
  xc <- range(ds$x[ds$A == "c"])
  inr <- d1$pairs$x >= xc[1] & d1$pairs$x <= xc[2]
  expect_true(all(is.na(d1$pairs$std.error)) && all(d1$pairs$estimate[inr] == Inf) && all(is.na(d1$pairs$estimate[!inr])))
  expect_null(d1$settings$test)
  d2 <- quiet(covariatemeans(m, "A", "x", contr = c(1, 2)))
  expect_true(all(is.finite(d2$pairs$std.error)))
  expect_false(is.null(d2$settings$test))
})

test_that("semireg means and gam: the boundary rule and the separated smooths, for each engine", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  d <- nem_data(3, 72, -1.5)
  d$y[d$Group == "Ewe_R"] <- 0
  f <- quiet(semireg_tmb(y ~ Group + s(x, by = Group, bs = "os") + (1 | VID), data = d, family = glmmTMB::nbinom2))
  r <- quiet(predictmeans(f, "Group", adj = "none"))
  expect_true(is.na(r$means$std.error[r$means$Group == "Ewe_R"]))
  expect_true(all(is.finite(r$means$std.error[r$means$Group != "Ewe_R"])))
  expect_true(all(is.na(r$pairs$p.value[r$pairs$level1 == "Ewe_R" | r$pairs$level2 == "Ewe_R"])))
  sp <- quiet(semipred(f, "Group", "x"))
  expect_true(all(is.na(sp$means$std.error[sp$means$Group == "Ewe_R"])))
  g <- quiet(mgcv::gam(y ~ Group + s(x, by = Group), data = d, family = mgcv::nb()))
  h <- pm_fit_health(g)
  expect_identical(h$separated_smooths, "s(x):GroupEwe_R")
  rg <- quiet(predictmeans(g, "Group"))
  expect_match(text_of(rg, "param_at_boundary"), "s(x):GroupEwe_R", fixed = TRUE)
  expect_true(all(is.na(rg$means$std.error[rg$means$Group == "Ewe_R"])))
})

test_that("quasi-separation and large SEs keep their Wald numbers and their bands", {
  skip_on_cran()
  set.seed(2)
  ds <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), x = stats::rnorm(90))
  ds$ev <- stats::rbinom(90, 1, c(0.3, 0.5, 0)[ds$A])
  ds$ev[which(ds$A == "c")[1]] <- 1                                    # (1 event of 30: a finite MLE)
  m <- stats::glm(ev ~ A + x, binomial, ds)
  r <- quiet(predictmeans(m, "A", adj = "none"))
  expect_null(pm_fit_health(m)$sep_dir)
  expect_true(all(is.finite(r$means$std.error)) && all(is.finite(r$pairs$p.value)))
  cf <- summary(m)$coefficients
  ac <- r$pairs[r$pairs$level1 == "a" & r$pairs$level2 == "c", ]
  expect_equal(ac$std.error, cf["Ac", "Std. Error"], tolerance = 1e-6)
  # a logistic curve far outside the data: a wide band, kept
  mx <- stats::glm(ev ~ x, binomial, ds)
  cm <- quiet(covariatemeans(mx, covariate = "x", at = list(x = c(-10, 0, 10))))
  expect_true(all(is.finite(cm$means$std.error)))
})

test_that("plots: a separated curve has no band and no warning; a wide band is clipped with a caption", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  ds <- sep_glm()
  cm <- quiet(covariatemeans(stats::glm(ev ~ A * x, binomial, ds), "A", "x"))
  p0 <- ggplot2::autoplot(cm)
  expect_no_warning(ggplot2::ggplot_build(p0))
  expect_match(p0$labels$caption, "complete separation: no limits", fixed = TRUE)
  ds$ev[which(ds$A == "c")[1]] <- 1                                    # (quasi-separation: a wide band, clipped)
  cq <- quiet(covariatemeans(stats::glm(ev ~ A * x, binomial, ds), "A", "x"))
  expect_true(all(is.finite(cq$means$std.error)))
  p <- ggplot2::autoplot(cq, scale = "model")
  expect_match(p$labels$caption, "Bands clipped at the edge of the view", fixed = TRUE)
  rib <- ggplot2::ggplot_build(p)$data[[which(vapply(p$layers, function(l) inherits(l$geom, "GeomRibbon"), TRUE))[1]]]
  expect_gt(min(rib$ymin), min(cq$means$conf.low))                     # (clipped, not dropped)
  expect_true(all(is.finite(rib$ymin)))
  # free y scales: each panel its own view, the margin of the whole plot (a usual band is not clipped)
  pf <- ggplot2::autoplot(cq, scale = "model", scales = "free_y")
  rf <- ggplot2::ggplot_build(pf)$data[[which(vapply(pf$layers, function(l) inherits(l$geom, "GeomRibbon"), TRUE))[1]]]
  expect_equal(range(rf$ymin[rf$PANEL == "1"]), range(cq$means$conf.low[cq$means$A == "a"]), tolerance = 1e-8)
})

## Review of 2026-12-07 (rule 1): the boundary rule on clean fits of unit-dependent links, a user's vcov, a scaled
## contrast, degenerate SEs, the summaries and the wording
test_that("no boundary on links whose scale depends on the units (Gamma inverse, survreg gaussian)", {
  set.seed(3)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), each = 10)))
  d$y <- stats::rgamma(30, shape = 2, rate = 2 / c(0.002, 0.003, 0.004)[d$A])     # (kg instead of g)
  m <- stats::glm(y ~ A, family = stats::Gamma, data = d)
  expect_gt(max(summary(m)$coefficients[, 2]), 10)                     # (glm's SEs over 10: units, not a boundary)
  expect_null(pm_fit_health(m)$boundary)
  r <- quiet(predictmeans(m, "A", adj = "none"))
  expect_true(all(is.finite(r$means$std.error)) && all(is.finite(r$pairs$p.value)))
  skip_if_not_installed("survival")
  d$time <- stats::rnorm(30, c(300, 350, 400)[d$A], 80)
  d$status <- 1
  for (dist in c("gaussian", "logistic")) {
    sv <- survival::survreg(survival::Surv(time, status) ~ A, data = d, dist = dist)
    expect_null(pm_fit_health(sv)$boundary, label = dist)
  }
  expect_identical(pm_health_link(survival::survreg(survival::Surv(time, status) ~ A, data = d)), "log")
})

test_that("the rows set to NA do not depend on the covariance used, nor on the size of a contrast's weights", {
  ds <- sep_glm()
  m <- stats::glm(ev ~ A + x, binomial, ds)
  V0 <- stats::vcov(m)
  Vu <- V0 / 1e6                                       # (a user's covariance with small SEs everywhere)
  r <- quiet(predictmeans(m, "A", adj = "none", vcov = Vu))
  expect_true(is.na(r$means$std.error[r$means$A == "c"]))
  expect_true(all(is.na(r$pairs$p.value[r$pairs$level2 == "c" | r$pairs$level1 == "c"])))
  expect_true(all(is.finite(r$means$std.error[r$means$A != "c"])))
  ct <- quiet(contrastmeans(m, "A", ctrmatrix = rbind(c(1, -1, 0), 25 * c(1, -1, 0), c(1, 0, -1))))
  expect_equal(ct$contrasts$statistic[2], ct$contrasts$statistic[1], tolerance = 1e-8)
  expect_true(is.na(ct$contrasts$std.error[3]))
})

test_that("Scheffe over the contrasts that are tested; atvar LSDs and the SED summary without boundary pairs", {
  ds <- sep_glm()
  ds$B <- factor(rep(c("u", "v"), 45))
  m <- stats::glm(ev ~ A + B + x, binomial, ds)
  K <- rbind(c(1, -1, 0), c(1, 0, -1), c(0.5, 0.5, -1))
  ct <- quiet(contrastmeans(m, "A", ctrmatrix = K, adj = "scheffe"))
  ok <- !is.na(ct$contrasts$std.error)
  expect_identical(ok, c(TRUE, FALSE, FALSE))
  # (one contrast tested, rank 1: Scheffe's p is the raw p)
  expect_equal(ct$contrasts$p.adj[1], ct$contrasts$p.value[1], tolerance = 1e-8)
  r <- quiet(predictmeans(m, "A:B", atvar = "B", adj = "none"))
  expect_true(all(is.finite(r$LSD[c("Max.LSD", "Min.LSD", "Aveg.LSD")])))
  r1 <- quiet(predictmeans(m, "A", adj = "none"))
  op <- options(predictmeans.max_means = 2)
  r2 <- tryCatch(quiet(predictmeans(m, "A")), finally = options(op))
  expect_equal(unname(r2[["Standard Error of Differences"]][1:3]), unname(r1[["Standard Error of Differences"]][1:3]),
               tolerance = 1e-10)
  out <- capture.output(summary(r1))
  expect_true(any(grepl("2 without SE: at the boundary", out, fixed = TRUE)))
  expect_false(any(grepl("not estimable", out, fixed = TRUE)))
})

test_that("covariatemeans print: no 'limits include 0' claim for a difference without limits", {
  skip_on_cran()
  m <- stats::glm(ev ~ A * x, binomial, sep_glm())
  out <- capture.output(print(quiet(covariatemeans(m, "A", "x", contr = c(1, 3)))))
  expect_true(any(grepl("No limits at", out)))
  expect_false(any(grepl("include 0", out)))
})

test_that("wording: polr keeps its SEs (no NA claim), the reference sentence only with treatment coding, glmmPQL", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), each = 40)))
  y <- sample(1:3, 120, TRUE)
  y[d$A == "c"] <- 3
  d$y <- factor(y, ordered = TRUE)
  p <- MASS::polr(y ~ A, data = d, Hess = TRUE)
  tx <- pm_health_advice(p)$boundary$text
  expect_match(tx, "not set to NA")
  expect_false(grepl("get NA SEs", tx))
  set.seed(2)
  ds <- data.frame(A = factor(rep(c("a", "b", "c", "d"), each = 30)))
  ds$ev <- stats::rbinom(120, 1, c(0.08, 0.5, 0, 0.4)[ds$A])
  ds$Ao <- factor(ds$A, ordered = TRUE)
  mo <- stats::glm(ev ~ Ao, binomial, ds)
  expect_false(any(pm_fit_health(mo)$sparse$ref))                    # (contr.poly: no reference level)
  mt <- stats::glm(ev ~ A, binomial, ds)
  expect_true(any(pm_fit_health(mt)$sparse$ref))                     # (contr.treatment: a is the reference)
  set.seed(3)
  dq <- data.frame(A = factor(rep(c("a", "b", "c"), each = 40)), g = factor(rep(1:10, 12)))
  dq$y <- stats::rpois(120, 3)
  pq <- quiet(MASS::glmmPQL(y ~ A, random = ~ 1 | g, family = stats::poisson, data = dq, verbose = FALSE))
  expect_false(isTRUE(pm_fit_health(pq)$loglik_na))
})

test_that("semipred(contr = ): a cell of the separated level has no limits; another cell with the same label does", {
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(r = 1:30, A = factor(1:2), B = factor(1:2))
  d$x <- stats::runif(nrow(d))
  d$g <- factor(rep(1:10, length.out = nrow(d)))
  d$y <- stats::rpois(nrow(d), exp(1 + d$x))
  d$y[d$B == "1"] <- 0
  f <- quiet(semireg(y ~ A + B + s(x, by = A, bs = "os") + (1 | g), data = d, family = stats::poisson))
  expect_identical(pm_fit_health(f)$sep_label, "B 1")
  ok <- quiet(semipred(f, "A:B", "x", contr = c("1:2", "2:2")))
  expect_true(all(is.finite(ok$pairs$std.error)))
  no <- quiet(semipred(f, "A:B", "x", contr = c("1:1", "2:2")))
  expect_true(all(is.na(no$pairs$std.error)))
})

test_that("the coefficients without a finite MLE, and their signs, are those of detectseparation or analytic", {
  skip_on_cran()
  ref <- utils::read.csv(test_path("ref-separation.csv"), stringsAsFactors = FALSE)   # (dev/separation-reference.R)
  dat <- utils::read.csv(test_path("ref-separation-data.csv"), stringsAsFactors = TRUE)
  ndet <- 0
  for (i in seq_len(nrow(ref))) {
    d <- dat[dat$case == ref$case[i], ]
    m <- suppressWarnings(stats::glm(stats::as.formula(ref$formula[i]), family = ref$family[i], data = d))
    h <- pm_fit_health(m)
    D <- h$sep_dir
    ours <- if (is.null(D)) character(0) else rownames(D)[rowSums(abs(D)) > 1e-8]
    inf <- strsplit(ref$infinite[i], " ")[[1]]
    expect_setequal(ours, inf)
    # the limit where it is determined has detectseparation's sign (NA: it depends on the direction the fit takes)
    I <- diag(length(stats::coef(m)))
    colnames(I) <- names(stats::coef(m))
    lim <- stats::setNames(pm_separated_limit(I, h), names(stats::coef(m)))[inf]
    sg <- stats::setNames(strsplit(ref$sign[i], " ")[[1]], inf)
    det <- !is.na(lim)
    ndet <- ndet + sum(det)
    expect_identical(as.character(ifelse(lim[det] > 0, "+", "-")), unname(sg[det]))
  }
  expect_identical(ndet, 9)                       # (of the 12 infinite coefficients, 9 have a limit of one sign)
})

test_that("review 2 of 2026-12-07: weights, zero-inflated overall means, pm_slopes", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  # rows with prior weight 0 carry no data: c's events there do not count
  ds <- sep_glm()
  ds$w <- 1
  i <- which(ds$A == "c")[1:3]
  ds$ev[i] <- 1
  ds$w[i] <- 0
  h <- pm_fit_health(stats::glm(ev ~ A + x, binomial, ds, weights = w))
  expect_identical(h$sep_label, "A c")
  # overall means of a zero-inflated fit: a separated cell adds its boundary value 0; a mean over other cells too
  # keeps its SE (the refit of the same model without the level: 2/3 of its mean, the same SE)
  set.seed(5)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), each = 40)), B = factor(rep(c("u", "v"), 60)),
                  g = factor(rep(1:10, 12)))
  d$y <- stats::rpois(120, c(2, 3, 0)[d$A])
  m <- quiet(glmmTMB::glmmTMB(y ~ A + B + (1 | g), ziformula = ~1, family = poisson, data = d))
  rb <- quiet(predictmeans(m, "B", mean_type = "overall"))
  ra <- quiet(predictmeans(m, "A", mean_type = "overall", adj = "none"))
  m2 <- quiet(glmmTMB::glmmTMB(y ~ A + B + (1 | g), ziformula = ~1, family = poisson, data = droplevels(d[d$A != "c", ])))
  r2 <- quiet(predictmeans(m2, "B", mean_type = "overall"))
  expect_equal(rb$means$response, r2$means$response * 2/3, tolerance = 1e-5)
  expect_equal(rb$means$std.error, r2$means$std.error, tolerance = 1e-5)
  expect_true(is.na(ra$means$std.error[ra$means$A == "c"]))
  expect_true(all(is.finite(ra$means$std.error[ra$means$A != "c"])))
  # pm_slopes(): the slope of the separated level and its pairs have no SE
  s <- quiet(pm_slopes(stats::glm(ev ~ A * x, binomial, sep_glm()), "x", "A"))
  expect_true(is.na(s$slopes$std.error[s$slopes$A == "c"]))
  expect_true(all(is.finite(s$slopes$std.error[s$slopes$A != "c"])))
  expect_identical(is.na(s$pairs$std.error), s$pairs$level1 == "c" | s$pairs$level2 == "c")
})

test_that("review 3 of 2026-12-07: separation found from the fixed-effect fit for mixed, offset, factor, gam id, Cox", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  lab <- function(m) quiet(pm_fit_health(m))$sep_label
  set.seed(1)
  d <- expand.grid(rep = 1:5, id = factor(1:20), A = factor(c("a", "b", "c")))
  u <- stats::rnorm(20, 0, 2)
  d$y <- stats::rpois(nrow(d), exp(0.5 + u[d$id]))
  d$y[d$A == "c"] <- 0
  d$yb <- stats::rbinom(nrow(d), 1, stats::plogis(1 + 1.5 * u[d$id]))
  d$yb[d$A == "c"] <- 0
  # GLMMs with large random effects: the fixed-only fit converges first, so only level c separates
  m1 <- quiet(lme4::glmer(y ~ A + (1 | id), family = poisson, data = d))
  expect_identical(lab(m1), "A c")
  r1 <- quiet(predictmeans(m1, "A", adj = "none"))
  expect_true(is.finite(r1$pairs$std.error[r1$pairs$level1 == "a" & r1$pairs$level2 == "b"]))
  expect_identical(lab(quiet(lme4::glmer(yb ~ A + (1 | id), family = binomial, data = d))), "A c")
  expect_identical(lab(quiet(glmmTMB::glmmTMB(y ~ A + (1 | id), family = poisson, data = d))), "A c")
  # zero inflation: a level with a few non-zero counts among many zeros is not separated
  set.seed(5)
  dz <- data.frame(A = factor(rep(c("a", "b", "c"), each = 200)))
  dz$y <- stats::rpois(600, 4) * stats::rbinom(600, 1, 0.05)
  dz$y[dz$A == "c"] <- 0
  expect_identical(lab(quiet(glmmTMB::glmmTMB(y ~ A, ziformula = ~1, family = poisson, data = dz))), "A c")
  # the model's offset (a term or the argument), with large exposures
  set.seed(3)
  do <- data.frame(A = factor(rep(c("a", "b", "c"), each = 20)), t = stats::runif(60, 1, 100))
  do$y <- stats::rpois(60, do$t / 5)
  do$y[do$A == "c"] <- 0
  expect_identical(lab(quiet(stats::glm(y ~ A + offset(log(t)), poisson, do))), "A c")
  expect_identical(lab(quiet(stats::glm(y ~ A, poisson, do, offset = log(t)))), "A c")
  # a factor response: its first level is the failure, as in glm()
  ds <- sep_glm()
  ds$evf <- factor(ifelse(ds$ev == 1, "yes", "no"))
  hf <- pm_fit_health(quiet(stats::glm(evf ~ A + x, binomial, ds)))
  expect_identical(hf$sep_label, "A c")
  expect_identical(hf$separated$level, "c")
  # gam with smoothing parameters linked by 'id'
  set.seed(3)
  dg <- data.frame(A = factor(rep(c("a", "b", "c"), each = 100)), x = stats::runif(300, -2, 2))
  dg$yb <- stats::rbinom(300, 1, stats::plogis(sin(2 * dg$x) * 2))
  dg$yb[dg$A == "c"] <- 0
  expect_identical(lab(mgcv::gam(yb ~ A + s(x, by = A, id = 1), family = binomial, data = dg)), "A c")
  # Cox: a reference level with no events (no intercept: its rows of X are 0)
  set.seed(4)
  dc <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), time = stats::rexp(90))
  dc$status <- stats::rbinom(90, 1, 0.7)
  dc$status[dc$A == "a"] <- 0
  mc <- quiet(survival::coxph(survival::Surv(time, status) ~ A, data = dc))
  expect_false(is.null(pm_fit_health(mc)$sep_dir))
  rc <- quiet(predictmeans(mc, "A", adj = "none"))
  expect_identical(is.na(rc$pairs$std.error), rc$pairs$level1 == "a" | rc$pairs$level2 == "a")
  # no random draws: the user's random-number state is unchanged
  set.seed(9)
  s1 <- .Random.seed
  invisible(quiet(pm_fit_health(m1)))
  expect_identical(s1, .Random.seed)
})

test_that("complete separation: estimates are their limits (-Inf, +Inf, 0 or 1), NA where the sign is not determined", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(2)
  d <- data.frame(A = factor(rep(c("a", "b", "c", "d"), each = 30)), B = factor(rep(c("u", "v"), 60)),
                  x = stats::rnorm(120))
  d$ev <- stats::rbinom(120, 1, c(0.3, 0.5, 0, 1)[d$A])
  m <- quiet(stats::glm(ev ~ A + B + x, binomial, d))
  r <- quiet(predictmeans(m, "A", adj = "none"))
  expect_identical(r$means$estimate[3:4], c(-Inf, Inf))
  expect_identical(r$means$response[3:4], c(0, 1))                          # (exact, not glm's eps)
  pr <- function(res, l1, l2) res$pairs$estimate[res$pairs$level1 == l1 & res$pairs$level2 == l2]
  expect_identical(c(pr(r, "a", "c"), pr(r, "a", "d"), pr(r, "c", "d")), c(Inf, -Inf, -Inf))
  ab <- pr(r, "a", "b")
  expect_equal(abs(ab), abs(stats::coef(m)[["Ab"]]), tolerance = 1e-6)
  # B within A (A + B): finite and tested; B averaged over A on the link scale runs with c and d: no sign
  rb <- quiet(predictmeans(m, "A:B", adj = "none"))
  expect_true(all(is.finite(rb$pairs$std.error[rb$pairs$level1 == "c:u" & rb$pairs$level2 == "c:v"])))
  expect_true(all(is.na(quiet(predictmeans(m, "B"))$means$estimate)))
  # two levels with no events: each -Inf, their difference has no limit of one sign
  d$ev[d$A == "d"] <- 0
  r2 <- quiet(predictmeans(quiet(stats::glm(ev ~ A + x, binomial, d)), "A", adj = "none"))
  expect_identical(r2$means$estimate[3:4], c(-Inf, -Inf))
  expect_true(is.na(pr(r2, "c", "d")))
  # B averaged over A when only c is separated: -Inf on the link scale, 0 on the response scale
  d$ev[d$A == "d"] <- stats::rbinom(30, 1, 0.5)
  rb2 <- quiet(predictmeans(quiet(stats::glm(ev ~ A + B, binomial, d[d$A != "d", ])), "B"))
  expect_identical(rb2$means$estimate, c(-Inf, -Inf))
  # the slope of a level with no events: no limit of one sign (NA)
  s <- quiet(pm_slopes(quiet(stats::glm(ev ~ A * x, binomial, d)), "x", "A"))
  expect_true(is.na(s$slopes$estimate[s$slopes$A == "c"]))
  # Poisson: a level of zeros has mean 0 and ratios 0 or Inf
  set.seed(3)
  dp <- data.frame(A = factor(rep(c("a", "b", "c"), each = 20)))
  dp$y <- stats::rpois(60, 3)
  dp$y[dp$A == "c"] <- 0
  rp <- quiet(predictmeans(quiet(stats::glm(y ~ A, poisson, dp)), "A", adj = "none"))
  expect_identical(rp$means$response[3], 0)
  expect_identical(rp$pairs$ratio[rp$pairs$level2 == "c"], c(Inf, Inf))
  # Cox: the reference level with no events runs to -Inf, the pairs with it too
  set.seed(4)
  dc <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), time = stats::rexp(90))
  dc$status <- stats::rbinom(90, 1, 0.7)
  dc$status[dc$A == "a"] <- 0
  rc <- quiet(predictmeans(quiet(survival::coxph(survival::Surv(time, status) ~ A, data = dc)), "A", adj = "none"))
  expect_identical(rc$pairs$estimate[rc$pairs$level1 == "a"], c(-Inf, -Inf))
  expect_true(is.finite(rc$pairs$std.error[rc$pairs$level1 == "b"]))
  # zero-inflated overall mean of a level of zeros: 0
  set.seed(5)
  dz <- data.frame(A = factor(rep(c("a", "b", "c"), each = 40)), g = factor(rep(1:10, 12)))
  dz$y <- stats::rpois(120, c(2, 3, 0)[dz$A])
  rz <- quiet(predictmeans(quiet(glmmTMB::glmmTMB(y ~ A + (1 | g), ziformula = ~1, family = poisson, data = dz)), "A",
                       mean_type = "overall"))
  expect_identical(rz$means$response[3], 0)
  # plots: the limits as open triangles at the edge, no warnings; the caption says so
  for (p in list(ggplot2::autoplot(r), ggplot2::autoplot(r, type = "pairs"), ggplot2::autoplot(rp, type = "pairs"))) {
    expect_no_warning(b <- ggplot2::ggplot_build(p))
    expect_match(p$labels$caption, "triangles at the edge")
  }
  sh <- ggplot2::ggplot_build(ggplot2::autoplot(r))$data
  expect_true(any(vapply(sh, function(l) any(l$shape %in% c(2, 6)), logical(1))))
})

test_that("review 4 of 2026-12-08: limits do not depend on units; the fallback test agrees with the faces; Cox", {
  skip_on_cran()
  # the sign of a limit does not depend on the units of the covariate (whitened cone, pm_cone_make())
  set.seed(2)
  d <- data.frame(A = factor(rep(c("a", "b", "c"), each = 40)), x = stats::rnorm(120) + 10)
  d$ev <- stats::rbinom(120, 1, stats::plogis(c(-0.5, 0.5, 0)[d$A] + 0.8 * (d$x - 10)))
  d$ev[d$A == "c"] <- 0
  rc <- range(d$x[d$A == "c"])
  at <- c(rc[1] - 0.05 * diff(rc), mean(rc), rc[2] + 0.05 * diff(rc))
  est <- lapply(c(1, 1e6, 1e9), function(sc) {
    d$xs <- d$x * sc
    cm <- quiet(covariatemeans(quiet(stats::glm(ev ~ A * xs, binomial, d)), "A", "xs", at = list(xs = at * sc)))
    cm$means[order(cm$means$A), c("estimate", "std.error")]
  })
  expect_identical(est[[1]]$estimate[7:9], c(NA, -Inf, NA))
  expect_true(all(is.finite(est[[1]]$std.error[1:6])))     # (levels a and b are not separated)
  expect_equal(est[[2]], est[[1]], tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(est[[3]], est[[1]], tolerance = 1e-6, ignore_attr = TRUE)
  # the non-negative least-squares fallback (generators) gives the answers of the exact faces
  cone <- pm_fit_health(quiet(stats::glm(ev ~ A * x, binomial, d)))$sep_cone
  expect_false(is.null(cone$H))
  set.seed(1)
  F <- matrix(stats::rnorm(400), 200)
  F <- rbind(F, -F[1:5, ])
  F <- F / sqrt(rowSums(F^2))
  E <- t(apply(cone$H, 1, function(h) c(-h[2], h[1])))           # (the edge rays: one at right angles to each face)
  E <- E * sign(rowSums(E %*% t(cone$H)))
  G <- E / sqrt(rowSums(E^2))
  expect_identical(pm_cone_member(list(G = G), F), pm_cone_member(list(H = cone$H), F))
  expect_equal(sqrt(sum(pm_nnls(cbind(c(1, 0), c(1, 1)), c(2, 1))$r^2)), 0)
  expect_gt(sqrt(sum(pm_nnls(cbind(c(1, 0), c(1, 1)), c(-1, 1))$r^2)), 0.5)
  # Cox: a level nested in a stratum, or one whose subjects all leave before the first event, is not estimable
  set.seed(4)
  dc <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), S = factor(rep(c("s1", "s2", "s3"), each = 30)),
                   time = stats::rexp(90), S2 = factor(rep(1:2, 45)))
  dc$status <- stats::rbinom(90, 1, 0.7)
  dc$status[dc$A == "a"] <- 0
  r1 <- quiet(predictmeans(quiet(survival::coxph(survival::Surv(time, status) ~ A + strata(S2), data = dc)), "A", adj = "none"))
  expect_identical(r1$pairs$estimate[r1$pairs$level1 == "a"], c(-Inf, -Inf))
  r2 <- quiet(predictmeans(quiet(survival::coxph(survival::Surv(time, status) ~ A + strata(S), data = dc)), "A", adj = "none"))
  expect_true(all(is.na(r2$pairs$estimate)))
  dc$time[dc$A == "a"] <- min(dc$time[dc$status == 1]) / 10
  r3 <- quiet(predictmeans(quiet(survival::coxph(survival::Surv(time, status) ~ A, data = dc)), "A", adj = "none"))
  expect_identical(is.na(r3$pairs$estimate), c(TRUE, TRUE, FALSE))
  expect_true(is.finite(r3$pairs$std.error[3]) && r3$pairs$std.error[3] > 0)
})

test_that("review 4 of 2026-12-08: response-scale averages, differences and semireg means at the limits", {
  skip_on_cran()
  # average = "response": the separated cells add their limit 0, and their means have no SE
  set.seed(2)
  d <- data.frame(A = factor(rep(c("a", "b", "c", "d"), each = 30)), B = factor(rep(c("u", "v"), 60)),
                  x = stats::rnorm(120))
  d$ev <- stats::rbinom(120, 1, c(0.3, 0.5, 0.2, 0.6)[d$A])
  d$ev[d$A == "c"] <- 0
  r <- quiet(predictmeans(quiet(stats::glm(ev ~ A + B + x, binomial, d)), "A:B", average = "response"))
  cc <- r$means$A == "c"
  expect_identical(r$means$response[cc], c(0, 0))
  expect_true(all(is.na(r$means$response.std.error[cc]) & is.na(r$means$response.conf.low[cc])))
  expect_true(all(r$means$response.std.error[!cc] > 0))
  # differences of curves: the response difference is that of the two curves' limits, no SE; NA without a sign
  d$ev[d$A == "d"] <- 0
  m <- quiet(stats::glm(ev ~ A * x, binomial, d))
  rc <- range(d$x[d$A %in% c("c", "d")])
  at <- list(x = c(rc[1] - 0.1, 0, rc[2] + 0.1))
  t13 <- as.data.frame(quiet(covariatemeans(m, "A", "x", contr = c(1, 3), at = at)))
  pa <- as.data.frame(quiet(covariatemeans(m, "A", "x", at = at)))
  expect_identical(t13$estimate, c(NA, Inf, NA))
  expect_equal(t13$response[2], pa$response[pa$A == "a" & pa$x == 0])
  expect_true(all(is.na(t13$response[c(1, 3)])) && all(is.na(t13$response.std.error)))
  t34 <- as.data.frame(quiet(covariatemeans(m, "A", "x", contr = c(3, 4), at = at)))
  expect_identical(t34$estimate, rep(NA_real_, 3))
  expect_identical(t34$response, c(NA, 0, NA))
  # semireg means: a level of zero counts has response 0, as glm and semipred()
  set.seed(1)
  ds <- expand.grid(r = 1:30, A = factor(1:3))
  ds$x <- stats::runif(nrow(ds))
  ds$g <- factor(rep(1:10, length.out = nrow(ds)))
  ds$y <- stats::rpois(nrow(ds), exp(1 + ds$x))
  ds$y[ds$A == "3"] <- 0
  f <- quiet(semireg(y ~ A + s(x, by = A, bs = "os") + (1 | g), data = ds, family = poisson))
  rs <- quiet(predictmeans(f, "A", adj = "none"))
  expect_identical(rs$means$estimate[3], -Inf)
  expect_identical(rs$means$response[3], 0)
  expect_true(is.na(rs$means$response.std.error[3]))
  skip_if_not_installed("mvtnorm")
  rm <- quiet(predictmeans(f, "A", adj = "mvt"))                # (the multivariate t leaves the separated pairs out)
  expect_identical(is.na(rm$pairs$p.adj), rm$pairs$level2 == "3")
  expect_equal(rm$pairs$p.adj[1], rm$pairs$p.value[1])     # (one pair left: no adjustment)
})

test_that("review 4 of 2026-12-08: curve advice and plots under separation; zero inflation of the separated level", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  set.seed(2)
  ds <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), x = stats::rnorm(90))
  ds$ev <- stats::rbinom(90, 1, c(0.3, 0.5, 0)[ds$A])
  m <- stats::glm(ev ~ A * x, binomial, ds)
  cm <- quiet(covariatemeans(m, "A", "x"))
  expect_true(anyNA(cm$means$estimate))
  expect_false("nonestimable_means" %in% advice(cm)$id)      # (NA without a sign: explained by param_at_boundary)
  a <- advice(cm)$text[advice(cm)$id == "param_at_boundary"]
  expect_lt(nchar(a), 600)
  expect_no_match(a, "Few responses of one kind")
  d1 <- quiet(covariatemeans(m, "A", "x", contr = c(1, 3)))
  for (p in list(ggplot2::autoplot(cm, scale = "model"), ggplot2::autoplot(d1, scale = "model"))) {
    expect_no_warning(b <- ggplot2::ggplot_build(p))
    expect_match(p$labels$caption, "not drawn")
    expect_true(all(is.finite(unlist(lapply(b$data, function(l) l$y[!is.na(l$y)])))))
  }
  # ziformula = ~A: the zeros of c are explained by p0 -> 1 as well: no limit of one sign for its conditional mean
  set.seed(5)
  dz <- data.frame(A = factor(rep(c("a", "b", "c"), each = 40)))
  dz$y <- stats::rpois(120, c(2, 3, 0)[dz$A])
  f1 <- quiet(glmmTMB::glmmTMB(y ~ A, ziformula = ~A, family = poisson, data = dz))
  expect_true(pm_health_zi_free(pm_fit(f1), structure(dz$A == "c", keep = rep(TRUE, 120))))
  expect_false(isTRUE(quiet(predictmeans(f1, "A"))$means$estimate[3] == -Inf))
  f0 <- quiet(glmmTMB::glmmTMB(y ~ A, ziformula = ~1, family = poisson, data = dz))
  expect_identical(quiet(predictmeans(f0, "A"))$means$estimate[3], -Inf)
})

test_that("review 5 of 2026-12-08: free directions, the fallback against the moment curve, Cox non-estimable, zi ~x", {
  skip_if_not_installed("glmmTMB")
  skip_on_cran()
  # fewer constraint rows than directions: the third direction is free, so no sign (pm_cone_make(), Vp)
  N <- diag(3)
  dimnames(N) <- list(c("u", "v", "w"), rep("separation", 3))
  h <- list(sep_dir = N, sep_cone = pm_cone_make(N, rbind(c(1, 0, 0), c(0, 1, 0))))
  expect_identical(ncol(h$sep_cone$Vp), 1L)
  L <- rbind(c(1, 0, 0), c(0, 0, 1), c(1, 1, 0), c(1, 0, 1), c(-1, 0, 0))
  colnames(L) <- c("u", "v", "w")
  expect_identical(pm_separated_limit(L, h), c(Inf, NA, Inf, NA, -Inf))
  # 4 dimensions (the generator test): points of the moment curve (1, t, t^2, t^3) are each an extreme ray, so the
  # data values are in the cone and the points between them are not
  t0 <- sort(stats::runif(300, -1, 1))
  mc <- function(t) {
    M <- cbind(1, t, t^2, t^3)
    M / sqrt(rowSums(M^2))
  }
  cone <- list(G = mc(t0))
  mid <- (t0[-1] + t0[-300]) / 2
  expect_true(all(pm_cone_member(cone, mc(t0[c(1, 50, 300)]))))
  expect_false(any(pm_cone_member(cone, mc(mid[c(1, 100, 299)]))))
  expect_identical(pm_cone_member(cone, rbind(mc(0.2) + 0, colMeans(cone$G) / sqrt(sum(colMeans(cone$G)^2)))),
                   c(FALSE, TRUE))
  # Cox: a level not estimable (all leave before the first event) with another level without events: NA, not -Inf
  set.seed(4)
  dc <- data.frame(A = factor(rep(c("a", "b", "c", "d"), each = 30)), time = stats::rexp(120))
  dc$status <- stats::rbinom(120, 1, 0.7)
  dc$status[dc$A %in% c("a", "d")] <- 0
  dc$time[dc$A == "a"] <- min(dc$time[dc$status == 1]) / 10
  rc <- quiet(predictmeans(quiet(survival::coxph(survival::Surv(time, status) ~ A, data = dc)), "A", adj = "none"))
  pa <- rc$pairs$level1 == "a"
  expect_true(all(is.na(rc$pairs$estimate[pa])))
  expect_identical(rc$pairs$estimate[rc$pairs$level2 == "d" & !pa], c(Inf, Inf))
  # zero inflation through a covariate (p0 = 1 on the zeros of c): the conditional mean of c has no sign
  set.seed(5)
  dz <- data.frame(A = factor(rep(c("a", "b", "c"), each = 40)))
  dz$x <- c(stats::runif(80), stats::runif(40) + 2)
  dz$y <- stats::rpois(120, c(2, 3, 0)[dz$A])
  r <- quiet(predictmeans(quiet(glmmTMB::glmmTMB(y ~ A, ziformula = ~x, family = poisson, data = dz)), "A"))
  expect_true(is.na(r$means$estimate[3]))
  expect_match(advice(r)$text[advice(r)$id == "component_at_boundary"], "explains their zeros")
})

test_that("gam by REML with an empty cell: mgcv's smoothing parameter is not lmer's, and the advice says so", {
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(A = letters[1:3], B = c("u", "v"), r = 1:5, k = 1:2, stringsAsFactors = TRUE)
  d <- d[!(d$A == "b" & d$B == "u"), ]
  d$g <- factor(d$r)
  d$y <- rnorm(nrow(d)) + rnorm(5)[d$g]
  d$n <- rpois(nrow(d), 5)
  d$AB <- droplevels(interaction(d$A, d$B))
  g <- function(f, ...) mgcv::gam(update(f, . ~ . + s(g, bs = "re")), data = d, ...)
  has <- function(m) {
    "gam_reml_aliased" %in% ids_of(quiet(predictmeans(m, intersect(c("A", "AB"), all.vars(formula(m))))))
  }
  lm4 <- lme4::lmer(y ~ AB + (1 | g), d)
  ratio <- stats::sigma(lm4)^2 / lme4::VarCorr(lm4)$g[1]
  expect_equal(unname(g(y ~ AB, method = "REML")$sp), ratio, tolerance = 1e-3)
  expect_gt(abs(g(y ~ A * B, method = "REML")$sp - ratio), 0.01 * ratio)      # (if mgcv changes this: drop the advice)
  expect_true(has(g(y ~ A * B, method = "REML")))
  expect_false(has(g(y ~ AB, method = "REML")))
  expect_false(has(g(y ~ A * B, method = "ML")))
  expect_equal(unname(g(y ~ A * B, method = "ML")$sp), unname(g(y ~ AB, method = "ML")$sp), tolerance = 1e-4)
  expect_false(has(g(n ~ A * B, method = "REML", family = poisson)))          # (known scale)
  expect_false(has(mgcv::bam(y ~ A * B + s(g, bs = "re"), data = d)))         # (fREML)
})
