## Contrasts of the back-transformed means: 'response' columns of contrastmeans(), from the model and from a result
## (2026-12-23). Reference: emmeans' regrid() then contrast(); the pairs of predictmeans().
rsp_cols <- c("response", "response.std.error", "response.conf.low", "response.conf.high")

# the columns of 'a' in the rows of the pairs 'p' (same contrasts, perhaps with the other sign)
same_pairs <- function(a, p, info = NULL, tolerance = 1e-9) {
  k <- vapply(seq_len(nrow(p)), function(i) which.min(abs(abs(a$estimate) - abs(p$estimate[i]))), 1L)
  a <- a[k, ]
  s <- sign(a$estimate * p$estimate)
  expect_equal(s * a$response, p$response, tolerance = tolerance, info = info)
  expect_equal(a$response.std.error, p$response.std.error, tolerance = tolerance, info = info)
  expect_equal(a$response.conf.high - a$response.conf.low, p$response.conf.high - p$response.conf.low,
               tolerance = tolerance, info = info)
}

test_that("contrasts of probabilities: the pairs' numbers from the model and from the result", {
  fm <- glm(cbind(ncases, ncontrols) ~ agegp + alcgp, binomial, data = esoph)
  pm <- predictmeans(fm, "alcgp", adj = "none")
  a <- contrastmeans(fm, "alcgp", "pairwise")$contrasts
  b <- contrastmeans(pm, "pairwise")$contrasts               # (a result: the contrasts as second argument)
  expect_true(all(rsp_cols %in% names(a)))
  same_pairs(a, pm$pairs)
  expect_equal(b, a, tolerance = 1e-9)
  # identity link: no second scale
  expect_null(contrastmeans(lm(breaks ~ tension, warpbreaks), "tension", "pairwise")$contrasts$response)
})

test_that("general and interaction contrasts equal emmeans' contrast(regrid())", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  set.seed(1)
  d <- data.frame(g = factor(rep(c("a", "b", "c"), each = 40)), h = factor(rep(1:2, 60)))
  d$y <- rbinom(120, 1, plogis(-0.5 + 0.8*(d$g == "b") + 1.2*(d$g == "c") + 0.3*(d$h == 2)))
  f <- glm(y ~ g * h, binomial, d)
  C <- rbind("a - (b+c)/2" = c(1, -0.5, -0.5), "c - a" = c(-1, 0, 1), "a" = c(1, 0, 0))
  cl <- apply(C, 1, identity, simplify = FALSE)
  ref <- function(x) as.data.frame(quiet(emmeans::contrast(x, cl)))
  r1 <- ref(quiet(emmeans::regrid(emmeans::emmeans(f, "g"))))
  r2 <- ref(quiet(emmeans::emmeans(emmeans::regrid(emmeans::ref_grid(f)), "g")))
  got <- list(contrastmeans(f, "g", C), contrastmeans(predictmeans(f, "g"), C),
              contrastmeans(predictmeans(f, "g", average = "response"), C))
  for (k in 1:3) {
    r <- if (k < 3) r1 else r2
    expect_equal(got[[k]]$contrasts$response, r$estimate, tolerance = 1e-8, info = k)
    expect_equal(got[[k]]$contrasts$response.std.error, r$SE, tolerance = 1e-8, info = k)
  }
  # a difference of differences of probabilities
  I <- contrast_family(Kmatrix(f, "g:h"), interaction = c("trt.vs.ctrl", "pairwise"))
  a <- contrastmeans(f, "g:h", I)$contrasts
  e <- as.data.frame(emmeans::contrast(emmeans::regrid(emmeans::emmeans(f, ~ g * h)),
                                       interaction = c("trt.vs.ctrl", "pairwise")))
  expect_equal(a$response, e$estimate, tolerance = 1e-8)
  expect_equal(a$response.std.error, e$SE, tolerance = 1e-8)
})

test_that("every kind of fit: the contrasts' response columns equal the pairs', own df included", {
  skip_on_cran()
  O <- oats_fac()
  O <- O[-c(3, 17, 40), ]                                     # (unbalanced: df that differ between rows)
  lme_log <- nlme::lme(log(yield) ~ nitro * Variety, random = ~ 1 | Block/Variety, data = O)
  fits <- list(
    sqrt = list(lm(sqrt(breaks) ~ wool * tension, warpbreaks), "tension"),
    reciprocal = list(lm(I(1/breaks) ~ wool + tension, warpbreaks), "tension"),
    inverse = list(glm(breaks ~ wool * tension, Gamma, warpbreaks), "tension"),
    lmer = list(lmer(log(yield) ~ nitro * Variety + (1 | Block/Variety), O), "nitro:Variety"),
    lme = list(lme_log, "Variety"),
    glmer = list(glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial,
                       data = lme4::cbpp), "period"),
    cox = list(survival::coxph(survival::Surv(time, status) ~ factor(sex), survival::lung), "factor(sex)"))
  for (n in names(fits)) {
    f <- fits[[n]][[1]]
    pm <- quiet(predictmeans(f, fits[[n]][[2]], adj = "none"))
    a <- quiet(contrastmeans(f, fits[[n]][[2]], "pairwise"))$contrasts
    same_pairs(a, pm$pairs, info = n)
    expect_equal(contrastmeans(pm, "pairwise")$contrasts[rsp_cols], a[rsp_cols], tolerance = 1e-9, info = n)
  }
  # the result's own options: averages of back-transformed cells (their df from a basis of their own), the bias
  # adjustment; trans = I leaves one scale
  for (r in list(quiet(predictmeans(fits$lmer[[1]], "Variety", adj = "none", average = "response")),
                 quiet(predictmeans(fits$glmer[[1]], "period", adj = "none", bias_adjust = TRUE)))) {
    same_pairs(contrastmeans(r, "pairwise")$contrasts, r$pairs)
  }
  expect_null(contrastmeans(predictmeans(fits$lmer[[1]], "nitro", trans = I), "pairwise")$contrasts$response)
})

test_that("survey fits: contrasts on the response scale carry the survey margins", {
  skip_on_cran()
  skip_if_not_installed("survey")
  data(api, package = "survey", envir = environment())
  ds <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc)
  f <- survey::svyglm(sch.wide ~ stype + meals, ds, family = quasibinomial)
  for (avg in c("link", "response")) {
    pm <- quiet(predictmeans(f, "stype", adj = "none", weights = "rows", average = avg))
    same_pairs(contrastmeans(pm, "pairwise")$contrasts, pm$pairs, info = avg)
  }
})

test_that("margins on the response scale for contrasts: the pairs' p-values, the advice, the stops", {
  skip_on_cran()
  g <- glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial, data = lme4::cbpp)
  m <- c(-0.1, Inf)
  pm <- predictmeans(g, "period", adj = "none", equivalence = m, equivalence_scale = "response")
  a <- contrastmeans(g, "period", "pairwise", equivalence = m, equivalence_scale = "response")
  b <- contrastmeans(pm, "pairwise", equivalence = m, equivalence_scale = "response")
  k <- match(pm$pairs$contrast, a$contrasts$contrast)
  expect_equal(a$contrasts$p.equiv[k], pm$pairs$p.equiv, tolerance = 1e-10)
  expect_equal(b$contrasts$p.equiv, a$contrasts$p.equiv, tolerance = 1e-9)
  expect_true("rd_wald_few_events" %in% advice(a)$id)
  expect_true("rd_wald_few_events" %in% advice(b)$id)
  expect_output(print(a), "response difference <= -0.1): 6 of 6 contrasts non-inferior", fixed = TRUE)
  expect_error(contrastmeans(lm(breaks ~ tension, warpbreaks), "tension", "pairwise", equivalence = 1,
                             equivalence_scale = "response"), "needs back-transformed means")
  # the published contrasts keep the test
  tx <- pm_publish(a)
  expect_true("Non-inferiority p" %in% tx$cols$label)
  expect_match(tx$notes$text[tx$notes$kind == "equivalence"], "response difference <= -0.1", fixed = TRUE)
})

test_that("completely separated means in a result: their contrasts at the limit, the others as from the model", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(g = factor(rep(c("a", "b", "c", "e"), each = 40)), h = factor(rep(1:2, 80)))
  d$y <- rbinom(160, 1, plogis(-0.5 + 0.8*(d$g == "b") + 1.2*(d$g == "c")))
  d$y[d$g %in% c("a", "e")] <- 0
  f <- quiet(glm(y ~ g + h, binomial, d))
  C <- rbind("a - b" = c(1, -1, 0, 0), "b - c" = c(0, 1, -1, 0), "a - e" = c(1, 0, 0, -1),
             "(a+e)/2 - b" = c(0.5, -1, 0, 0.5))
  a <- quiet(contrastmeans(f, "g", C))$contrasts
  b <- quiet(contrastmeans(quiet(predictmeans(f, "g")), C))$contrasts
  expect_equal(a$estimate, c(-Inf, a$estimate[2], NA, -Inf))
  expect_equal(is.na(a$p.value), c(TRUE, FALSE, TRUE, TRUE))
  expect_equal(b, a, tolerance = 1e-8)
})

test_that("class probabilities of a multinomial result: families within each class", {
  skip_on_cran()
  mm <- nnet::multinom(Sat ~ Infl + Type, weights = Freq, data = MASS::housing, trace = FALSE)
  pm <- predictmeans(mm, "Infl", adj = "holm")
  a <- contrastmeans(pm, "pairwise", adj = "holm")
  expect_identical(a$settings$families, list(by = "Sat", n = 3L))
  expect_equal(a$contrasts[c("estimate", "std.error", "p.adj")], pm$pairs[c("estimate", "std.error", "p.adj")],
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("Bayesian fits: differences of probabilities of each draw, in the pairs and the contrasts", {
  skip_on_cran()
  b <- brms_fit()
  pm <- quiet(predictmeans(b, "period", adj = "none"))
  a <- quiet(contrastmeans(b, "period", "pairwise"))
  D <- as.matrix(b)[, 1:2]
  r <- plogis(D[, 1]) - plogis(D[, 1] + D[, 2])               # period 1 - period 2 by hand
  want <- unname(c(median(r), sd(r), quantile(r, c(0.025, 0.975))))
  rb <- c("response", "response.posterior.sd", "response.conf.low", "response.conf.high")
  i <- which(pm$pairs$contrast == "1 - 2")
  expect_equal(unname(unlist(pm$pairs[i, rb])), want, tolerance = 1e-10)
  expect_equal(unname(unlist(a$contrasts[a$contrasts$contrast == "1 - 2", rb])), want, tolerance = 1e-10)
  expect_equal(a$contrasts$odds.ratio, exp(a$contrasts$estimate), tolerance = 1e-12)
  # their tables for a paper
  tm <- pm_publish(pm)
  expect_equal(tm$cells$value[tm$cells$col == "rest"], pm$means$response)
  expect_true("Posterior SD" %in% tm$cols$label)
  expect_match(tm$notes$text[1], "credible intervals of 2000 draws")
  tr <- pm_publish(quiet(contrastmeans(b, "period", "trt.vs.ctrl", equivalence = 0.5)))
  expect_true("P(within margins)" %in% tr$cols$label)
  expect_length(predictmeans:::pm_knit_tables(pm), 2)         # (means and pairs, as print())
})
