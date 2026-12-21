resp_data <- function() {
  d <- data.frame(A = gl(4, 10, labels = c("a1", "a2", "a3", "a4")), B = gl(2, 5, 40))
  set.seed(3)
  d$y <- rpois(40, c(3, 5, 8, 4)[d$A])
  d$s <- rbinom(40, 10, c(.2, .4, .5, .3)[d$A])
  d$z <- exp(rnorm(40, 1 + 0.2*as.numeric(d$A)))
  d
}

test_that("response-scale SEs (delta method) and ratios match emmeans", {
  skip_if_not_installed("emmeans")
  d <- resp_data()
  cases <- list(
    list(fit = glm(y ~ A + B, family = poisson, data = d), trans = NULL, col = "ratio"),
    list(fit = glm(cbind(s, 10 - s) ~ A + B, family = binomial, data = d), trans = NULL, col = "odds.ratio"),
    list(fit = lm(log(z) ~ A + B, data = d), trans = exp, col = "ratio"))
  for (cs in cases) {
    pm <- if (is.null(cs$trans)) predictmeans(cs$fit, "A", adj = "none", plot = FALSE) else
      predictmeans(cs$fit, "A", adj = "none", trans = cs$trans, plot = FALSE)
    em <- emmeans::emmeans(cs$fit, ~A)
    e <- summary(em, type = "response")
    i <- match(as.character(pm$means$A), as.character(e$A))
    expect_equal(pm$means$response, e[[2]][i], tolerance = 1e-10)
    expect_equal(pm$means$response.std.error, e$SE[i], tolerance = 1e-10)
    ep <- summary(pairs(em), type = "response", infer = TRUE, adjust = "none")
    j <- match(paste(pm$pairs$level1, "/", pm$pairs$level2), as.character(ep$contrast))
    expect_equal(pm$pairs[[cs$col]], ep[[2]][j], tolerance = 1e-10)
    expect_equal(pm$pairs[[paste0(cs$col, ".std.error")]], ep$SE[j], tolerance = 1e-10)   # delta method
    # limits from the difference's CI, with the pairs' df
    crit <- qt(0.975, pm$pairs$df)
    expect_equal(pm$pairs[[paste0(cs$col, ".conf.low")]], exp(pm$pairs$estimate - crit*pm$pairs$std.error))
  }
  # lm on the log scale: same df as emmeans, so the limits agree too
  pm <- predictmeans(cases[[3]]$fit, "A", adj = "none", trans = exp, plot = FALSE)
  ep <- summary(pairs(emmeans::emmeans(cases[[3]]$fit, ~A)), type = "response", infer = TRUE, adjust = "none")
  j <- match(paste(pm$pairs$level1, "/", pm$pairs$level2), as.character(ep$contrast))
  expect_equal(pm$pairs$ratio.conf.low, ep$lower.CL[j], tolerance = 1e-10)
  expect_equal(pm$pairs$ratio.conf.high, ep$upper.CL[j], tolerance = 1e-10)
  # Tukey: the ratio's simultaneous limits are emmeans' Tukey limits of the ratio
  pt <- predictmeans(cases[[3]]$fit, "A", adj = "tukey", trans = exp, plot = FALSE)
  et <- summary(pairs(emmeans::emmeans(cases[[3]]$fit, ~A)), type = "response", infer = TRUE, adjust = "tukey")
  j <- match(paste(pt$pairs$level1, "/", pt$pairs$level2), as.character(et$contrast))
  expect_equal(pt$pairs$ratio.adj.conf.low, et$lower.CL[j], tolerance = 1e-8)
  expect_equal(pt$pairs$ratio.adj.conf.high, et$upper.CL[j], tolerance = 1e-8)
  expect_equal(pt$pairs$ratio.conf.low, exp(pt$pairs$conf.low))           # pointwise stay pointwise
  expect_true(all((pt$pairs$ratio.adj.conf.low > 1 | pt$pairs$ratio.adj.conf.high < 1) == (pt$pairs$p.adj < 0.05)))
})

test_that("ratio SE and simultaneous limits in contrastmeans(), covariatemeans() and semireg pairs", {
  skip_on_cran()
  d <- resp_data()
  g <- glm(cbind(s, 10 - s) ~ A + B, family = binomial, data = d)
  cm <- contrastmeans(g, "A", ctrmatrix = rbind(c(1, -1, 0, 0), c(1, 0, -1, 0)), adj = "bonferroni")
  ct <- cm$contrasts
  expect_equal(ct$odds.ratio.std.error, exp(ct$estimate)*ct$std.error)
  expect_equal(ct$odds.ratio.adj.conf.low, exp(ct$adj.conf.low))
  set.seed(1)
  dd <- data.frame(A = gl(3, 40, labels = c("a1", "a2", "a3")), x = runif(120, 0, 2))
  dd$cnt <- rpois(120, exp(1 + 0.6*dd$x*(dd$A == "a3") + 0.2*dd$x))
  rs <- covariatemeans(glm(cnt ~ A*x, poisson, dd), "A", covariate = "x", contr = c(3, 1), at = c(0.5, 1),
                       band = "simultaneous")
  expect_equal(rs$pairs$ratio.adj.conf.high, exp(rs$pairs$adj.conf.high))
  expect_equal(rs$pairs$ratio.std.error, rs$pairs$ratio*rs$pairs$std.error)
  # a Cox model: hazard ratios (were labelled odds.ratio before 2.0.3)
  lu <- subset(na.omit(survival::lung[c("time", "status", "ph.ecog", "sex")]), ph.ecog < 3)
  lu$e <- factor(lu$ph.ecog)
  cx <- contrastmeans(survival::coxph(survival::Surv(time, status) ~ e + sex, data = lu), "e",
                      ctrmatrix = rbind(c(1, -1, 0)))$contrasts
  expect_false(any(grepl("odds", names(cx))))
  expect_equal(cx$hazard.ratio.conf.low, exp(cx$conf.low))
})

test_that("no response columns or ratios on the identity scale", {
  d <- resp_data()
  pm <- predictmeans(lm(z ~ A + B, data = d), "A", adj = "none", plot = FALSE)
  expect_null(pm$means$response.std.error)
  expect_false(any(grepl("ratio", names(pm$pairs))))
})

## Outside review of 2026-12-10, F01: a mean that is not estimable has no response-scale mean, and a mean averaged
## on the response scale is NA when a cell it uses is not estimable.
test_that("average = \"response\" does not revive a mean that is not estimable", {
  d <- data.frame(group = factor(rep(c("a", "b"), each = 4)), y = c(1:4, 2:5))
  d$alias <- as.numeric(d$group == "b")
  m <- glm(y ~ group + alias, family = poisson, data = d)
  for (avg in c("link", "response")) {
    pm <- suppressWarnings(suppressMessages(predictmeans(m, "group", covariate = list(alias = 0), average = avg)))
    b <- pm$means$group == "b"
    expect_false(pm$means$estimable[b])
    expect_true(all(is.na(unlist(pm$means[b, c("response", "response.std.error", "response.conf.low",
                                                "response.conf.high")]))), label = avg)
    expect_equal(pm$means$response[!b], 2.5, tolerance = 1e-8)          # (a: alias = 0 is its own data)
  }
})

test_that("pm_grid_estimable(): cells with a component in the null space of the design", {
  d <- data.frame(g = factor(rep(c("a", "b"), each = 4)), y = 1:8)
  d$z <- as.numeric(d$g == "b")
  X <- model.matrix(~ g + z, d)
  rg <- list(null_space = pm_null_space(X))
  cells <- rbind(c(1, 0, 0), c(1, 1, 1), c(1, 1, 0), c(1, 0, 1))      # a at 0, b at 1, b at 0, a at 1
  colnames(cells) <- colnames(X)
  expect_equal(pm_grid_estimable(rg, cells), c(TRUE, TRUE, FALSE, FALSE))
  expect_true(all(pm_grid_estimable(list(null_space = NULL), cells)))
})

test_that("average = \"response\" with factors confounded in the data averages the combinations that exist", {
  # (Rule 1 review 2026-12-10: was NA with estimable TRUE and no word; the decision of 2026-11-16)
  set.seed(3)
  d <- expand.grid(rep = 1:3, T = factor(1:4), H = factor(c("h1", "h2")))
  d$G <- factor(ifelse(d$T %in% c("1", "2"), "g1", "g2"))
  d$y <- rpois(nrow(d), 5)
  m <- glm(y ~ G + T + H, poisson, d)
  expect_warning(p <- suppressMessages(predictmeans(m, "H", average = "response")), "factors confounded in the data")
  # the average of the fitted means of the cells that occur
  nd <- unique(d[c("G", "T", "H")])
  ref <- tapply(predict(m, nd, type = "response"), nd$H, mean)
  expect_equal(p$means$response, unname(as.numeric(ref)), tolerance = 1e-10)
  expect_true(all(is.finite(p$means$response.std.error)))
})

## Outside review 2026-12-21, item 5 (answers to Q3): with average = "response" a ratio is exp of the model-scale
## difference, not the ratio of the response means shown; equal when the effect is the same in every cell.
test_that("average = \"response\": ratios labelled as of the model-scale means; a note only where they differ", {
  set.seed(1)
  d <- expand.grid(A = factor(c("a1", "a2")), G = factor(c("g1", "g2", "g3")), r = 1:6)
  d$x <- rnorm(nrow(d))
  d$y <- rpois(nrow(d), exp(1 + 0.5 * (d$A == "a2") * (d$G == "g2") + 0.3 * (d$G == "g3")))
  q <- function(e) suppressWarnings(suppressMessages(e))
  # an interaction: the ratio a1/a2 is exp of the model-scale difference, not 3.28/3.56
  p <- q(predictmeans(glm(y ~ A * G, poisson, d), "A", average = "response"))
  r_shown <- p$means$response[1] / p$means$response[2]
  expect_equal(p$pairs$ratio, exp(p$means$estimate[1] - p$means$estimate[2]))
  expect_gt(abs(p$pairs$ratio / r_shown - 1), 1e-3)
  a <- advice(p)
  expect_true("ratio_model_scale" %in% a$id)
  expect_match(a$text[a$id == "ratio_model_scale"], paste0("a1 vs a2: ", signif(p$pairs$ratio, 4),
                                                          "; of the means shown: ", signif(r_shown, 4)), fixed = TRUE)
  expect_lt(nchar(a$text[a$id == "ratio_model_scale"]), 200)
  expect_match(paste(capture.output(print(pm_publish(p, table = "pairs"))), collapse = "\n"),
               "Ratio of the model-scale means")
  # the same effect in every cell (no interaction): the two ratios are equal, no note
  p2 <- q(predictmeans(glm(y ~ A + G, poisson, d), "A", average = "response"))
  expect_equal(p2$pairs$ratio, p2$means$response[1] / p2$means$response[2])
  expect_false("ratio_model_scale" %in% advice(p2)$id)
  # average = "link" (default): the ratio is that of the means shown, labelled so
  p3 <- q(predictmeans(glm(y ~ A * G, poisson, d), "A"))
  expect_equal(p3$pairs$ratio, p3$means$response[1] / p3$means$response[2])
  expect_identical(predictmeans:::pm_ratio_label("ratio", p3$settings$average), "ratio of the means")
  expect_false("ratio_model_scale" %in% advice(p3)$id)
  # odds ratios of a logit fit
  pb <- q(predictmeans(glm(cbind(y, 10) ~ A * G, binomial, d), "A", average = "response"))
  o <- function(v) v / (1 - v)
  expect_match(advice(pb)$text[advice(pb)$id == "ratio_model_scale"], "odds ratios of the pairs")
  expect_gt(abs(pb$pairs$odds.ratio / (o(pb$means$response[1]) / o(pb$means$response[2])) - 1), 1e-4)
  # a cov_reduce function is recorded by its code
  pc <- q(predictmeans(glm(y ~ A * G + x, poisson, d), "A", cov_reduce = function(x) quantile(x, 0.75)))
  expect_identical(pc$settings$cov_reduce, "function (x) quantile(x, 0.75)")
})
