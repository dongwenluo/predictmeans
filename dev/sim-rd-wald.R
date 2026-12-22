## Type I error of the delta-method (Wald) non-inferiority test of a risk difference, as predictmeans gives it for a
## logistic model with one factor (equivalence = c(-d, Inf), equivalence_scale = "response"): at the boundary
## p1 - p2 = -d, one-sided 5% level. The SE is the unpooled sqrt(p1 q1 / n + p2 q2 / n), equal to the delta method of
## the saturated logit fit. Basis of the advice rd_wald_few_events (R/advice.R). Results: dev/sim-rd-wald/results.md
set.seed(20261222)
B <- 200000
d <- 0.1
cells <- expand.grid(n = c(30, 50, 100, 200, 500), p2 = c(0.12, 0.2, 0.5))
res <- t(apply(cells, 1, function(cl) {
  n <- cl[["n"]]; p2 <- cl[["p2"]]; p1 <- p2 - d
  x1 <- rbinom(B, n, p1); x2 <- rbinom(B, n, p2)
  ok <- x1 > 0 & x2 > 0 & x1 < n & x2 < n          # (no separation: a logit fit gives no SE otherwise)
  h1 <- x1 / n; h2 <- x2 / n
  z <- (h1 - h2 + d) / sqrt(h1 * (1 - h1) / n + h2 * (1 - h2) / n)
  c(n = n, p1 = p1, p2 = p2, min_events = min(n * p1, n * (1 - p1), n * p2, n * (1 - p2)), size = mean(z[ok] > qnorm(0.95)),
    separated = mean(!ok))
}))
print(round(res, 4))
