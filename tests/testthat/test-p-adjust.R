# "sidak", "scheffe" and "mvt" adjustments, and the adjusted confidence limits of
# the pairs, checked against emmeans.

oats_unbal <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro, labels = c("n0", "n2", "n4", "n6"))
  set.seed(7)
  d[-sample(nrow(d), 9), ]
}
pair_key <- function(a, b) paste(pmin(a, b), pmax(a, b))

test_that("sidak, scheffe and mvt pairs match emmeans (overall and within atvar)", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  skip_if_not_installed("mvtnorm")
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = oats_unbal())
  for (a in c("sidak", "scheffe", "mvt")) {
    tol <- if (a == "mvt") 1e-3 else 1e-8
    pm <- predictmeans(fm, "nitro", adj = a, df_method = "KR-expected", plot = FALSE)
    em <- summary(pairs(emmeans::emmeans(fm, ~nitro, lmer.df = "kenward-roger"), adjust = a))
    lv <- do.call(rbind, strsplit(as.character(em$contrast), " - "))
    i <- match(pair_key(pm$pairs$level1, pm$pairs$level2), pair_key(lv[, 1], lv[, 2]))
    expect_equal(pm$pairs$p.adj, em$p.value[i], tolerance = tol)
    # the legacy p-value matrix holds the same adjusted p-values
    P <- pm$`Pairwise p-value`
    expect_equal(sort(P[lower.tri(P)]), sort(round(pm$pairs$p.adj, 4)))

    pa <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = a, df_method = "KR-expected", plot = FALSE)
    ea <- summary(pairs(emmeans::emmeans(fm, ~nitro | Variety, lmer.df = "kenward-roger"), adjust = a))
    lv <- do.call(rbind, strsplit(as.character(ea$contrast), " - "))
    s <- pa$pairs[!is.na(pa$pairs$by), ]
    j <- match(paste(s$by, pair_key(sub(":.*", "", s$level1), sub(":.*", "", s$level2))),
               paste(ea$Variety, pair_key(lv[, 1], lv[, 2])))
    expect_equal(s$p.adj, ea$p.value[j], tolerance = tol)
  }
})

test_that("contrastmeans(): sidak and scheffe (rank of ctrmatrix) match emmeans", {
  skip_if_not_installed("emmeans")
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = oats_unbal())
  cm <- rbind(c(-1, 1, 0, 0), c(0, -1, 1, 0), c(0, 0, -1, 1))
  for (a in c("sidak", "scheffe")) {
    r <- contrastmeans(fm, "nitro", ctrmatrix = cm, adj = a, df_method = "KR-expected")[[1]]
    e <- summary(emmeans::contrast(emmeans::emmeans(fm, ~nitro, lmer.df = "kenward-roger"),
                                   method = list(a = cm[1, ], b = cm[2, ], c = cm[3, ]), adjust = a))
    expect_equal(unname(r[, "Pr(>|t|)"]), round(e$p.value, 4))
  }
})

test_that("contrastmeans(): adjusted limits match emmeans' confint() and agree with the p-values", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  skip_if_not_installed("mvtnorm")
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = oats_unbal())
  cm <- rbind(c(-1, 1, 0, 0), c(0, -1, 1, 0), c(0, 0, -1, 1), c(-1, 0, 0, 1))   # rank 3
  for (a in c("bonferroni", "sidak", "scheffe", "mvt")) {
    r <- suppressWarnings(contrastmeans(fm, "nitro", ctrmatrix = cm, adj = a, df_method = "KR-expected"))[[1]]
    e <- as.data.frame(confint(emmeans::contrast(emmeans::emmeans(fm, ~nitro, lmer.df = "kenward-roger"),
                                                 method = list(a = cm[1, ], b = cm[2, ], c = cm[3, ], d = cm[4, ]),
                                                 adjust = a)))
    tol <- if (a == "mvt") 2e-3 else 1e-3      # the table is rounded to 4 decimals
    expect_equal(unname(r[, "adj.lower.CL"]), e$lower.CL, tolerance = tol, label = a)
    expect_equal(unname(r[, "adj.upper.CL"]), e$upper.CL, tolerance = tol, label = a)
    if (a != "mvt") expect_identical(unname(r[, "adj.lower.CL"] > 0 | r[, "adj.upper.CL"] < 0),
                                     unname(r[, "Pr(>|t|)"] < 0.05))
  }
  r <- contrastmeans(fm, "nitro", ctrmatrix = cm, adj = "holm")[[1]]
  expect_false("adj.lower.CL" %in% colnames(r))
})

test_that("mvt repeats exactly and leaves the user's random numbers alone", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  d <- oats_unbal()   # (not in the call: predictmeans() re-evaluates the data argument)
  fm <- lm(yield ~ Block + nitro*Variety, data = d)
  set.seed(5); u1 <- runif(1)
  set.seed(5)
  p1 <- predictmeans(fm, "nitro", adj = "mvt", plot = FALSE)$pairs$p.adj
  u2 <- runif(1)
  p2 <- predictmeans(fm, "nitro", adj = "mvt", plot = FALSE)$pairs$p.adj
  expect_identical(u1, u2)
  expect_identical(p1, p2)
})

test_that("with permutation p-values sidak works; scheffe and mvt stop", {
  skip_on_cran()
  d <- oats_unbal()
  fm <- nlme::lme(yield ~ nitro*Variety, random = ~1|Block/Variety, data = d)
  pl <- permmodels(fm, method = "raw", nperm = 30, ncore = 1, seed = 1)
  r <- predictmeans(fm, "nitro", permlist = pl, adj = "sidak", plot = FALSE, ncore = 1)
  m <- sum(!is.na(r$pairs$p.value))
  expect_equal(r$pairs$p.adj, 1 - (1 - r$pairs$p.value)^m)
  expect_error(predictmeans(fm, "nitro", permlist = pl, adj = "scheffe", plot = FALSE, ncore = 1), "not available")
})

test_that("adjusted limits of the pairs match emmeans' confint() and agree with p.adj", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  skip_if_not_installed("mvtnorm")
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = oats_unbal())
  for (a in c("tukey", "bonferroni", "sidak", "scheffe", "mvt")) {
    tol <- if (a == "mvt") 1e-3 else 1e-8
    pm <- predictmeans(fm, "nitro", adj = a, df_method = "KR-expected", plot = FALSE)$pairs
    em <- as.data.frame(confint(pairs(emmeans::emmeans(fm, ~nitro, lmer.df = "kenward-roger"), adjust = a)))
    lv <- do.call(rbind, strsplit(as.character(em$contrast), " - "))
    i <- match(paste(pm$level1, pm$level2), paste(lv[, 1], lv[, 2]))
    expect_false(anyNA(i))
    expect_equal(pm$adj.conf.low, em$lower.CL[i], tolerance = tol, label = a)
    expect_equal(pm$adj.conf.high, em$upper.CL[i], tolerance = tol, label = a)
    # the per-comparison limits do not depend on adj
    expect_equal(pm$conf.high - pm$estimate, qt(0.975, pm$df) * pm$std.error)
    if (a != "mvt") expect_identical(pm$adj.conf.low > 0 | pm$adj.conf.high < 0, pm$p.adj < 0.05)

    # within the levels of atvar; pairs across levels have no adjusted limits
    pa <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = a, df_method = "KR-expected", plot = FALSE)$pairs
    ea <- as.data.frame(confint(pairs(emmeans::emmeans(fm, ~nitro | Variety, lmer.df = "kenward-roger"),
                                      adjust = a)))
    lv <- do.call(rbind, strsplit(as.character(ea$contrast), " - "))
    s <- pa[!is.na(pa$by), ]
    j <- match(paste(s$by, sub(":.*", "", s$level1), sub(":.*", "", s$level2)), paste(ea$Variety, lv[, 1], lv[, 2]))
    expect_false(anyNA(j))
    expect_equal(s$adj.conf.low, ea$lower.CL[j], tolerance = tol, label = paste(a, "within Variety"))
    expect_true(all(is.na(pa$adj.conf.low[is.na(pa$by)])))
  }
  # step-down and false discovery rate methods have no simultaneous limits
  expect_null(predictmeans(fm, "nitro", adj = "holm", plot = FALSE)$pairs$adj.conf.low)
  expect_null(predictmeans(fm, "nitro", adj = "BH", plot = FALSE)$pairs$adj.conf.low)
})

test_that("conf.low uses the user's level with adj = \"bonferroni\"; level can be given", {
  fm <- lm(yield ~ Block + nitro*Variety, data = oats_unbal())
  pm <- predictmeans(fm, "nitro", adj = "bonferroni", conf_level = 0.9, plot = FALSE)$pairs
  m <- nrow(pm)
  expect_equal(pm$conf.high - pm$estimate, qt(0.95, pm$df) * pm$std.error)
  expect_equal(pm$adj.conf.high - pm$estimate, qt(1 - 0.1/(2*m), pm$df) * pm$std.error)
})

test_that("mvt: the correlation is made one family at a time, after the family size is checked", {
  set.seed(1)
  L <- matrix(rnorm(40), 8)
  V <- crossprod(matrix(rnorm(25), 5))
  R <- predictmeans:::pm_cor_rows(L, V)
  ok <- c(2, 5, 7)
  full <- stats::cov2cor(L %*% V %*% t(L))
  expect_equal(R(ok), full[ok, ok], tolerance = 1e-14)
  expect_identical(predictmeans:::pm_R_block(R, ok), R(ok))           # (made once)
  expect_identical(predictmeans:::pm_R_block(full, ok), full[ok, ok, drop = FALSE])
  # 50 means: 1225 pairs in one family, more than mvtnorm handles; the stop comes before any correlation is made
  skip_if_not_installed("mvtnorm")                                     # (adj = "mvt" asks for it first)
  d <- data.frame(g = factor(rep(1:50, each = 2)), y = rep(c(0, 1), 50) + rep(1:50, each = 2)/10)
  fm <- lm(y ~ g, data = d)
  local_mocked_bindings(pm_cor_rows = function(L, V) function(ok) stop("correlation made"))
  expect_error(suppressMessages(predictmeans(fm, "g", adj = "mvt")), "at most 1000 contrasts in a family \\(here 1225\\)")
})

test_that("pm_sim_crit(): one chi-square quantile per distinct df gives the per-row draws exactly", {
  set.seed(1)
  D <- matrix(rnorm(40), 8)
  C <- crossprod(matrix(rnorm(25), 5))
  # the per-row computation the shortcut replaced (one qchisq() per row and draw)
  ref <- function(df, nsim = 10000) {
    se <- sqrt(rowSums((D %*% C) * D))
    df[is.na(df)] <- Inf
    e <- eigen(C, symmetric = TRUE)
    DA <- D %*% (e$vectors * rep(sqrt(pmax(e$values, 0)), each = 5))
    pm_with_seed(20240403, {
      Z <- matrix(rnorm(5 * nsim), 5)
      zu <- rnorm(nsim)
      big <- !is.finite(df) | df > 1e8
      unlist(unname(lapply(split(seq_len(nsim), ceiling(seq_len(nsim)/1000)), function(j) {
        T <- abs(DA %*% Z[, j, drop = FALSE])/se
        u <- rep(pnorm(zu[j]), each = length(df))
        r <- matrix(qchisq(u, rep(pmin(df, 1e8), length(j))) / rep(pmin(df, 1e8), length(j)), length(df))
        r[big, ] <- 1
        apply(matrix(pt(T/sqrt(r), rep(df, length(j))), nrow(T)), 2, max)
      })))
    })
  }
  for (df in list(rep(12, 8), seq(3.5, 40, length = 8), c(5, 5, Inf, 2e8, 7.25, 7.25, NA, 30))) {
    expect_identical(pm_sim_crit(D, C, 0.05, df = df, draws = TRUE)$M, ref(df))
  }
})
