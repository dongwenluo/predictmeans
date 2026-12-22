## Your own weights of the factors averaged over (B1, dev/review-competitive-2026-12-22.md).
uw_fit <- function() {
  wb <- warpbreaks
  lm(breaks ~ wool * tension, data = wb)
}

test_that("a named vector weights the levels of one factor: K by hand, settings, print", {
  fm <- uw_fit()
  w <- c(L = 2, M = 1, H = 1)
  km <- Kmatrix(fm, "wool", weights = w)
  ke <- Kmatrix(fm, "wool:tension")$K               # cell rows A:L, B:L, A:M, ...
  rn <- rownames(ke)
  for (a in c("A", "B")) {
    rows <- paste0(a, ":", names(w))
    expect_equal(km$K[a, ], colSums(ke[match(rows, rn), ] * w/sum(w)), tolerance = 1e-12, ignore_attr = TRUE)
  }
  expect_equal(km$weights_by, "your weights")
  expect_equal(km$user_weights$weight, c(0.5, 0.25, 0.25))
  p <- predictmeans(fm, "wool", weights = w)
  expect_equal(p$settings$weights, "user")
  expect_equal(p$settings$user_weights$tension, c("L", "M", "H"))
  mu <- tapply(fitted(fm), warpbreaks[c("wool", "tension")], mean)
  expect_equal(p$means$estimate, as.vector(mu[, c("L", "M", "H")] %*% (w/sum(w))), tolerance = 1e-10)
  txt <- "Averaged over tension with your weights (scaled to sum 1): L 0.5, M 0.25, H 0.25."
  expect_true(any(grepl(txt, capture.output(print(p)), fixed = TRUE)))
  expect_true(any(grepl(txt, capture.output(print(pm_publish(p))), fixed = TRUE)))
  # data frame form gives the same; equal user weights = weights = "equal"
  pd <- predictmeans(fm, "wool", weights = data.frame(tension = names(w), weight = w))
  expect_equal(pd$means$estimate, p$means$estimate, tolerance = 1e-12)
  expect_equal(predictmeans(fm, "wool", weights = c(L = 1, M = 1, H = 1))$means$estimate,
               predictmeans(fm, "wool")$means$estimate, tolerance = 1e-12)
  # zero leaves a level out
  p0 <- predictmeans(fm, "wool", weights = c(L = 1, M = 0, H = 1))
  expect_equal(p0$means$estimate, as.vector(mu[, c("L", "H")] %*% c(0.5, 0.5)), tolerance = 1e-10)
})

test_that("clear stops for weights that do not fit", {
  fm <- uw_fit()
  expect_error(predictmeans(fm, "wool", weights = c(L = 1, M = 1)), "no weight for H")
  expect_error(predictmeans(fm, "wool", weights = c(L = 1, M = 1, X = 1)), "levels of one factor")
  expect_error(predictmeans(fm, "wool", weights = c(L = -1, M = 1, H = 1)), ">= 0")
  expect_error(predictmeans(fm, "wool", weights = data.frame(wool = "A", weight = 1)), "must name factors averaged")
  expect_error(predictmeans(fm, "wool", weights = data.frame(tension = "L", w = 1)), "numeric column 'weight'")
  expect_error(predictmeans(fm, "wool:tension", weights = c(L = 1, M = 1, H = 1)), "average over no factor")
  expect_error(predictmeans(fm, "wool", weights = 1:3), "must be one of")
})

test_that("two factors averaged over: data frame weights jointly, unnamed factors equal", {
  fm <- lm(yield ~ Block + nitro * Variety, data = within(as.data.frame(nlme::Oats), nitro <- factor(nitro)))
  w <- data.frame(Variety = c("Golden Rain", "Marvellous", "Victory"), weight = c(3, 1, 1))
  km <- Kmatrix(fm, "nitro", weights = w)
  kc <- Kmatrix(fm, "nitro:Variety")$K
  rn <- rownames(kc)
  r <- paste0("0:", w$Variety)
  expect_equal(km$K["0", ], colSums(kc[match(r, rn), ] * w$weight/5), tolerance = 1e-12, ignore_attr = TRUE)
  # joint weights over Block x Variety
  wj <- expand.grid(Block = levels(nlme::Oats$Block), Variety = w$Variety, stringsAsFactors = FALSE)
  wj$weight <- seq_len(nrow(wj))
  expect_silent(kj <- Kmatrix(fm, "nitro", weights = wj))
  expect_equal(sum(kj$user_weights$weight), 1)
})

test_that("user weights equal emmeans' numeric weights", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  fm <- uw_fit()
  w <- c(L = 2, M = 1, H = 1)
  p <- predictmeans(fm, "wool", weights = w, adj = "none")
  rg <- emmeans::ref_grid(fm)
  e <- as.data.frame(emmeans::emmeans(rg, "wool", weights = rep(w[levels(warpbreaks$tension)], each = 1)))
  # emmeans' numeric weights follow the order of the grid's tension levels (L, M, H)
  expect_equal(p$means$estimate, e$emmean, tolerance = 1e-10)
  expect_equal(p$means$std.error, e$SE, tolerance = 1e-10)
  cm <- contrastmeans(fm, "wool", ctrmatrix = rbind("A - B" = c(1, -1)), weights = w)
  ec <- as.data.frame(pairs(emmeans::emmeans(rg, "wool", weights = unname(w))))
  expect_equal(cm$contrasts$estimate, ec$estimate, tolerance = 1e-10)
  expect_equal(cm$contrasts$std.error, ec$SE, tolerance = 1e-10)
  expect_true(any(grepl("with your weights", capture.output(print(cm)), fixed = TRUE)))
  expect_true(any(grepl("with your weights", capture.output(print(pm_publish(cm))), fixed = TRUE)))
})
