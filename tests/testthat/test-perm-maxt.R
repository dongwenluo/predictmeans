## Westfall-Young max-|t| adjustment of permutation p-values (adj = "tukey",
## "mvt": single step; "westfall": step down)

test_that("pm_perm_maxT() follows Westfall and Young", {
  set.seed(1)
  T <- abs(matrix(rnorm(3 * 99), 3))
  obs <- c(2.5, 0.4, 1.8)
  mx <- apply(T, 2, max)
  ss <- (vapply(obs, function(v) sum(mx >= v), 0) + 1) / 100
  expect_equal(pm_perm_maxT(obs, T), ss)
  # step down: in decreasing order of |t|, the maximum over the remaining rows
  o <- order(obs, decreasing = TRUE)
  q <- c((sum(apply(T[o, , drop = FALSE], 2, max) >= obs[o[1]]) + 1) / 100,
         (sum(apply(T[o[2:3], , drop = FALSE], 2, max) >= obs[o[2]]) + 1) / 100,
         (sum(T[o[3], ] >= obs[o[3]]) + 1) / 100)
  sd <- numeric(3); sd[o] <- cummax(q)
  expect_equal(pm_perm_maxT(obs, T, stepdown = TRUE), sd)
  expect_true(all(pm_perm_maxT(obs, T, stepdown = TRUE) <= pm_perm_maxT(obs, T) + 1e-12))
  expect_identical(pm_perm_maxT(c(NA, 1), T[1:2, ])[1], NA_real_)
  # complete enumeration (exact = TRUE): the same counts without the +1 terms
  expect_equal(pm_perm_maxT(obs, T, exact = TRUE), (ss * 100 - 1) / 99)
  sde <- numeric(3); sde[o] <- cummax((q * 100 - 1) / 99)
  expect_equal(pm_perm_maxT(obs, T, stepdown = TRUE, exact = TRUE), sde)
  # a permutation with an NA statistic is left out and the +1 terms come back
  T2 <- T; T2[1, 5] <- NA
  expect_equal(pm_perm_maxT(obs, T2, exact = TRUE), pm_perm_maxT(obs, T2))
})

## Outside review 2026-12-21, item 6: the complete enumeration of 6 observations
## (720 permutations, identity included), checked against a count made here.
test_that("exact = TRUE: max-|t| p-values and limits of predictmeans() and contrastmeans()", {
  skip_on_cran()
  perm_all <- function(v) if (length(v) == 1) list(v) else
    do.call(c, lapply(seq_along(v), function(i) lapply(perm_all(v[-i]), function(r) c(v[i], r))))
  P <- do.call(cbind, perm_all(1:6))
  d <- data.frame(y = c(1.1, 2.3, 4.0, 4.9, 3.2, 7.4), g = factor(rep(c("a", "b", "c"), each = 2)))
  fm <- lm(y ~ g, d)
  r <- permmodels(fm, perms = P, exact = TRUE, method = "raw")
  # |t| of the pairs b - a, c - a, c - b for every permutation, by hand
  tp <- function(y) {
    m <- tapply(y, d$g, mean)
    abs(c(m[2] - m[1], m[3] - m[1], m[3] - m[2])) / sqrt(sum((y - ave(y, d$g))^2) / 3)
  }
  T <- round(apply(P, 2, function(i) tp(d$y[i])), 6)
  t0 <- round(tp(d$y), 6)
  mx <- apply(T, 2, max)
  p_raw <- rowSums(T >= t0) / 720
  p_ss <- vapply(t0, function(v) sum(mx >= v), 0) / 720
  o <- order(t0, decreasing = TRUE)
  q <- c(sum(mx >= t0[o[1]]), sum(pmax(T[o[2], ], T[o[3], ]) >= t0[o[2]]), sum(T[o[3], ] >= t0[o[3]])) / 720
  p_sd <- numeric(3); p_sd[o] <- cummax(q)
  pr <- predictmeans(fm, "g", permlist = r, adj = "tukey", conf_level = 0.9)$pairs
  expect_equal(pr$p.value, unname(p_raw))
  expect_equal(pr$p.adj, unname(p_ss))
  expect_equal(predictmeans(fm, "g", permlist = r, adj = "westfall")$pairs$p.adj, unname(p_sd))
  # the limits exclude 0 exactly when p <= alpha (the identity permutation ties with the observed |t|)
  expect_identical(pr$conf.low > 0 | pr$conf.high < 0, pr$p.value <= 0.1)
  expect_identical(pr$adj.conf.low > 0 | pr$adj.conf.high < 0, pr$p.adj <= 0.1)
  crit <- (pr$adj.conf.high - pr$estimate) / pr$std.error
  expect_equal(crit, rep(sort(mx, decreasing = TRUE)[floor(0.1 * 720) + 1] + 5e-7, 3))
  # contrastmeans(): b - a and c - a, a family of two
  ct <- contrastmeans(fm, "g", ctrmatrix = rbind(c(-1, 1, 0), c(-1, 0, 1)), permlist = r, adj = "mvt")[[1]]
  expect_equal(unname(ct[, "Permuted Pr(>|t|)"]),
               round(vapply(unname(t0[1:2]), function(v) sum(pmax(T[1, ], T[2, ]) >= v), 0) / 720, 4))
})

## Rule 1 review of 2026-12-21: Freedman-Lane with V fixed tests each pair with its own reduced model; its limits
## (and the bonferroni/sidak ones) must come from those statistics, not from the joint reduced model.
test_that("Freedman-Lane (V fixed): limits exclude 0 exactly when p <= alpha, enumerated and sampled", {
  skip_on_cran()
  perm_all <- function(v) if (length(v) == 1) list(v) else
    do.call(c, lapply(seq_along(v), function(i) lapply(perm_all(v[-i]), function(r) c(v[i], r))))
  P <- do.call(cbind, perm_all(1:6))
  d <- data.frame(y = c(1.1, 2.3, 4.0, 4.9, 3.2, 7.4), g = factor(rep(c("a", "b", "c"), each = 2)))
  fm <- lm(y ~ g, d)
  r <- permmodels(fm, perms = P, exact = TRUE, method = "freedman-lane")
  pr <- predictmeans(fm, "g", permlist = r, adj = "bonferroni", conf_level = 0.9)$pairs
  expect_identical(pr$conf.low > 0 | pr$conf.high < 0, pr$p.value <= 0.1)
  expect_identical(pr$adj.conf.low > 0 | pr$adj.conf.high < 0, pr$p.adj <= 0.1)
  ct <- contrastmeans(fm, "g", ctrmatrix = rbind(c(-1, 1, 0), c(-1, 0, 1)), permlist = r, conf_level = 0.9)[[1]]
  expect_identical(unname(ct[, "lower.CL"] > 0 | ct[, "upper.CL"] < 0), unname(ct[, "Permuted Pr(>|t|)"] <= 0.1))
  Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
  fo <- lm(yield ~ Block + nitro * Variety, data = Oats)
  ro <- permmodels(fo, nperm = 199, seed = 3, method = "freedman-lane")
  for (a in c("none", "sidak")) {
    po <- predictmeans(fo, "nitro:Variety", permlist = ro, adj = a, conf_level = 0.8, ncore = 1)$pairs
    expect_identical(po$conf.low > 0 | po$conf.high < 0, po$p.value <= 0.2)
    if (a == "sidak") expect_identical(po$adj.conf.low > 0 | po$adj.conf.high < 0, po$p.adj <= 0.2)
  }
})

test_that("predictmeans(): permutation Tukey and Westfall with a permlist", {
  skip_on_cran()
  Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
  fm <- lm(yield ~ Block + nitro * Variety, data = Oats)
  r <- permmodels(fm, nperm = 999, seed = 1)
  tk <- predictmeans(fm, "nitro", permlist = r, adj = "tukey", plot = FALSE, ncore = 1)
  wy <- predictmeans(fm, "nitro", permlist = r, adj = "westfall", plot = FALSE, ncore = 1)
  pt <- predictmeans(fm, "nitro", adj = "tukey", plot = FALSE)
  # the single-step max-|t| is the permutation version of Tukey's test
  expect_lt(max(abs(tk$pairs$p.adj - pt$pairs$p.adj)), 0.02)
  expect_true(all(wy$pairs$p.adj <= tk$pairs$p.adj + 1e-12))
  expect_true(all(wy$pairs$p.adj >= wy$pairs$p.value - 1e-12))
  # within each atvar group
  pa <- predictmeans(fm, "nitro:Variety", atvar = "Variety", permlist = r, adj = "westfall", plot = FALSE, ncore = 1)
  w <- !is.na(pa$pairs$by)
  expect_true(all(!is.na(pa$pairs$p.adj[w])))
  expect_true(all(pa$pairs$p.adj[w] >= pa$pairs$p.value[w] - 1e-12))
  expect_error(predictmeans(fm, "nitro", adj = "westfall", plot = FALSE), "needs permutation")
  expect_error(predictmeans(fm, "nitro", permlist = r, adj = "scheffe", plot = FALSE), "scheffe")
})

test_that("contrastmeans(): max-|t| from the refits of a permlist, and other adjustments", {
  skip_on_cran()
  Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
  fm <- lme4::lmer(yield ~ nitro + Variety + (1 | Block), data = Oats)
  r <- permmodels(fm, nperm = 49, seed = 1, ncore = 1, method = "raw")
  cm <- rbind(c(-1, 1, 0, 0), c(-1, 0, 1, 0), c(-1, 0, 0, 1))
  out <- contrastmeans(fm, "nitro", ctrmatrix = cm, permlist = r, adj = "westfall")[[1]]
  # by hand: |t| of each refit for the three contrasts
  rK <- cm %*% Kmatrix(fm, "nitro")$K
  T <- pm_perm_tstats(r$permlist, rK)
  expect_equal(unname(out[, "Permuted Pr(>|t|)"]),
               round(pm_perm_maxT(abs(out[, "t value"]), T, stepdown = TRUE), 4), tolerance = 1e-3)
  none <- contrastmeans(fm, "nitro", ctrmatrix = cm, permlist = r)[[1]]
  holm <- contrastmeans(fm, "nitro", ctrmatrix = cm, permlist = r, adj = "holm")[[1]]
  expect_equal(unname(holm[, 4]), round(p.adjust(none[, 4], "holm"), 4), tolerance = 1e-4)
})
