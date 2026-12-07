## Fit health (R/fit-health.R, dev/review-advice-health.md): the same findings for every class, reported by every
## front end. Simulated data of the maintainer's Nematodirus design (dev/sim-advice-health.R); the references are
## the engines' own estimates and SEs.
q <- function(e) suppressWarnings(suppressMessages(e))
health_ids <- c("param_at_boundary", "vcov_not_usable", "vcov_engine_nan", "aliased_fixed")
ids_of <- function(x) advice(x)$id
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
  skip_on_cran()
  db <- nem_data(2, 24, -2)
  g <- q(glmmTMB::glmmTMB(y ~ Group * x + (1 | VID), data = db, family = glmmTMB::nbinom2))
  b <- glmmTMB::fixef(g)$cond
  expect_gt(abs(b[["(Intercept)"]]), 10)                              # (the engine's own estimate diverges)
  r <- q(predictmeans(g, "Group", pairwise = TRUE))
  expect_true("param_at_boundary" %in% ids_of(r))
  expect_false("large_se" %in% ids_of(r))
  expect_match(text_of(r, "param_at_boundary"), "Group Ewe_R 1 non-zero of 12")
  expect_match(text_of(r, "param_at_boundary"), "reduces to a Poisson")
  expect_match(text_of(r, "param_at_boundary"), "almost no non-zero responses")
})

test_that("semireg_tmb on sparse data: param_at_boundary and vcov_engine_nan on the fit, carried into semipred", {
  skip_on_cran()
  db <- nem_data(2, 24, -2)
  f <- q(semireg_tmb(y ~ Group + s(x, by = Group, bs = "os") + (1 | VID), data = db, family = glmmTMB::nbinom2))
  expect_true(all(is.finite(as.matrix(f$CovMat))))
  # quasi-separation (Ewe_R: 1 non-zero count of 12) on every platform
  expect_true("param_at_boundary" %in% ids_of(f))
  expect_false("not_converged" %in% ids_of(f))                         # (explained by the boundary)
  expect_false(any(grepl("still valid", advice(f)$text)))
  s <- q(semipred(f, "Group", "x", contr = c("Lamb_R", "Ewe_R")))
  expect_true("param_at_boundary" %in% ids_of(s))
  expect_true("param_at_boundary" %in% ids_of(q(predictmeans(f, "Group"))))
  # vcov_engine_nan follows glmmTMB's own SEs, whichever point the optimizer stops at (NaN here with R 4.6.2,
  # finite on R-devel's CI run of 2026-12-07)
  engine_nan <- !all(is.finite(sqrt(diag(stats::vcov(f$semer)$cond))))
  expect_identical("vcov_engine_nan" %in% ids_of(f), engine_nan)
  expect_identical("vcov_engine_nan" %in% ids_of(s), engine_nan)
})

test_that("separation in a logistic glm and a zero-inflation intercept at its bound", {
  skip_on_cran()
  set.seed(2)
  ds <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), x = stats::rnorm(90))
  ds$ev <- stats::rbinom(90, 1, c(0.3, 0.5, 0)[ds$A])
  m <- stats::glm(ev ~ A + x, binomial, ds)
  cf <- summary(m)$coefficients
  expect_gt(cf["Ac", "Std. Error"], 100)                               # (glm's own SE)
  r <- q(predictmeans(m, "A", pairwise = TRUE))
  expect_true("param_at_boundary" %in% ids_of(r))
  expect_match(text_of(r, "param_at_boundary"), "Ac -18.8 \\(SE 1960\\)")
  expect_match(text_of(r, "param_at_boundary"), "A c 0 events of 30")
  expect_match(text_of(r, "param_at_boundary"), "no events or only events")
  set.seed(4)
  dz <- data.frame(A = factor(rep(c("a", "b", "c"), 60)), g = factor(rep(1:12, each = 15)))
  dz$y <- stats::rpois(180, exp(1 + 0.3 * as.numeric(dz$A)))
  z <- q(glmmTMB::glmmTMB(y ~ A + (1 | g), data = dz, family = poisson, ziformula = ~1))
  expect_lt(glmmTMB::fixef(z)$zi[[1]], -10)
  rz <- q(predictmeans(z, "A"))
  expect_match(text_of(rz, "param_at_boundary"), "ziformula = ~0")
})

test_that("aliased fixed effects: aliased_fixed names the dropped column and the confounded pair, in every class", {
  skip_on_cran()
  d <- nem_data()
  d$ly <- log1p(d$y)
  fits <- list(lm = lm(ly ~ Group + Collection + x, data = d),
               lmer = q(lme4::lmer(ly ~ Group + Collection + x + (1 | VID), data = d)),
               glmmTMB = q(glmmTMB::glmmTMB(y ~ Group + Collection + x + (1 | VID), data = d,
                                            family = glmmTMB::nbinom2)))
  for (k in names(fits)) {
    r <- q(predictmeans(fits[[k]], "Group", pairwise = TRUE))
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
  skip_on_cran()
  dc <- nem_data(seed = 5, nanimal = 120, mu0 = 1)
  dc$x_small <- dc$x / 1000                                            # (coefficient x 1000: not a boundary)
  fits <- list(glmmTMB = q(glmmTMB::glmmTMB(y ~ Group + x + (1 | VID), data = dc, family = glmmTMB::nbinom2)),
               lm = lm(log1p(y) ~ Group + x, data = dc),
               glm = stats::glm(y ~ Group + x_small, poisson, dc),
               lmer = q(lme4::lmer(log1p(y) ~ Group + x + (1 | VID), data = dc)))
  for (k in names(fits)) {
    expect_false(any(health_ids %in% ids_of(q(predictmeans(fits[[k]], "Group")))), label = k)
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
  }
  r <- q(predictmeans(fits$tmb_nb, "A"))
  expect_identical(advice(r)$level[advice(r)$id == "param_at_boundary"], "note")
})

test_that("a covariance without finite SEs: NaN SEs with vcov_not_usable; plots of a boundary fit carry a caption", {
  skip_on_cran()
  m <- lm(breaks ~ wool + tension, warpbreaks)
  # a saturated model: no residual df, valid means, SEs not computable
  sat <- lm(breaks ~ wool * tension, warpbreaks[!duplicated(warpbreaks[c("wool", "tension")]), ])
  rs <- q(predictmeans(sat, "wool:tension"))
  expect_equal(sort(rs$means$estimate), sort(unname(stats::fitted(sat))), tolerance = 1e-10)
  expect_true(all(is.nan(rs$means$std.error)))
  expect_match(text_of(rs, "vcov_not_usable"), "no residual df")
  db <- nem_data(2, 24, -2)
  g <- q(glmmTMB::glmmTMB(y ~ Group * x + (1 | VID), data = db, family = glmmTMB::nbinom2))
  r <- q(predictmeans(g, "Group", pairwise = TRUE))
  expect_match(ggplot2::autoplot(r)$labels$caption, "Caution: coefficients at the boundary")
  f <- q(semireg_tmb(y ~ Group + s(x, by = Group, bs = "os") + (1 | VID), data = db, family = glmmTMB::nbinom2))
  s <- q(semipred(f, "Group", "x", contr = c("Lamb_R", "Ewe_R")))
  expect_match(ggplot2::autoplot(s)$labels$caption, "Caution: coefficients at the boundary")
  # a clean fit: no caption from the advice
  expect_null(pm_advice_plot_caption(q(predictmeans(m, "tension"))))
})

test_that("ordinal separation (polr: a level with all its responses in the top class; degenerate SE)", {
  skip_on_cran()
  set.seed(3)
  do <- data.frame(A = factor(rep(c("a", "b", "c"), each = 40)))
  do$r <- factor(c(sample(1:3, 40, TRUE), sample(1:3, 40, TRUE), rep(3, 40)), levels = 1:3, ordered = TRUE)
  p <- q(MASS::polr(r ~ A, do, Hess = TRUE))
  cf <- summary(p)$coefficients
  expect_gt(abs(cf["Ac", "Value"] / cf["Ac", "Std. Error"]), 1000)    # (MASS's own degenerate SE)
  r <- q(predictmeans(p, "A"))
  expect_match(text_of(r, "param_at_boundary"), "Ac 18.9")
  expect_match(text_of(r, "param_at_boundary"), "lowest or highest classes")
  expect_error(q(predictmeans(q(ordinal::clm(r ~ A, data = do)), "A")), "no usable covariance")   # (clm: no SEs)
})

test_that("few_re_levels on front-end results: a random factor with 4 levels; not a semireg fit's smooth blocks", {
  skip_on_cran()
  set.seed(6)
  d <- data.frame(T = factor(rep(c("a", "b", "c"), 8)), Blk = factor(rep(1:4, each = 6)))
  d$y <- as.numeric(d$T) + stats::rnorm(4, 0, 1)[d$Blk] + stats::rnorm(24)
  r <- q(predictmeans(lme4::lmer(y ~ T + (1 | Blk), d), "T"))
  expect_match(text_of(r, "few_re_levels"), "Few levels for Blk \\(4\\)")
  dn <- nem_data()
  f <- q(semireg_tmb(y ~ Group + s(x, by = Group, bs = "os") + (1 | VID), data = dn, family = glmmTMB::nbinom2))
  expect_false("few_re_levels" %in% ids_of(f))                        # (smooth blocks of 8 are not random factors)
  data("wine", package = "ordinal", envir = environment())
  expect_false("few_re_levels" %in% ids_of(q(predictmeans(q(ordinal::clmm(rating ~ temp + (1 | judge), data = wine)),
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
  j <- q(pm_joint(lme4::lmer(y ~ T + (1 | Blk), d), "T"))
  expect_s3_class(j, "data.frame")
  expect_true("few_re_levels" %in% ids_of(j))
  expect_output(print(j), "Few levels for Blk")
  # survmeans() of a Cox fit with monotone likelihood (no events in one level)
  set.seed(7)
  ds <- data.frame(A = factor(rep(c("a", "b"), each = 30)), time = stats::rexp(60))
  ds$status <- ifelse(ds$A == "b", 0, 1)
  cx <- q(survival::coxph(survival::Surv(time, status) ~ A, data = ds))
  expect_gt(abs(stats::coef(cx)[["Ab"]]), 10)                    # (coxph's own estimate diverges)
  sm <- q(survmeans(cx, "A"))
  expect_true("param_at_boundary" %in% ids_of(sm))
})

## Rule no. 1 review of the block (2026-12-07): clean fits that the coefficient rule flagged, and the missed cases
test_that("the boundary rule judges fitted cells: large log-scale intercepts and uncentred covariates are clean", {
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
                glmmTMB_gaussian_1e6 = q(glmmTMB::glmmTMB(y ~ A + (1 | g), dg)))
  for (k in names(clean)) expect_null(pm_fit_health(clean[[k]])$boundary, label = k)
})

test_that("review cases: aliased zero inflation, all-events separation, multinom, semireg anova, p-value plot captions", {
  skip_on_cran()
  set.seed(3)
  dz <- data.frame(A = factor(rep(c("a", "b", "c"), 60)), g = factor(rep(1:12, each = 15)))
  dz$B <- dz$A
  dz$y <- stats::rpois(180, 3)
  z <- q(glmmTMB::glmmTMB(y ~ A + (1 | g), dz, family = poisson, ziformula = ~ A + B))
  expect_true(all(c("zi: Bb", "zi: Bc") %in% pm_fit_health(z)$aliased$terms))   # (was lost: NA in the zi block)
  set.seed(2)
  ds <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), x = stats::rnorm(90))
  ds$ev <- stats::rbinom(90, 1, c(0.3, 0.5, 1)[ds$A])
  r <- q(predictmeans(stats::glm(ev ~ A + x, binomial, ds), "A", pairwise = TRUE))
  expect_match(text_of(r, "param_at_boundary"), "A c 0 non-events of 30")
  expect_match(ggplot2::autoplot(r, type = "pvalue")$labels$caption, "Caution")
  expect_match(ggplot2::autoplot(r, type = "pairs")$labels$caption, "Caution")
  set.seed(4)
  dm <- data.frame(A = factor(rep(c("a", "b", "c"), each = 40)))
  dm$k <- factor(ifelse(dm$A == "c", sample(c("u", "v"), 120, TRUE), sample(c("u", "v", "w"), 120, TRUE)))
  expect_true(any(grepl("^w: Ac", pm_fit_health(q(nnet::multinom(k ~ A, dm, trace = FALSE)))$boundary$term)))
  data("Dialyzer", package = "nlme", envir = environment())
  fm <- q(semireg(rate ~ s(pressure, by = QB, k = 6) + (1 | Subject), data = Dialyzer))
  expect_false("few_re_levels" %in% ids_of(q(anova(fm))))             # (smooth blocks are not random factors)
})

