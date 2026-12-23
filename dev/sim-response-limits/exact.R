## Exact type I error (5% one-sided) of the non-inferiority test of p1 - p2 at its margin d, logistic fit of two
## groups of n: every (x1, x2) with its binomial probability, tables with 0 or n events left out. Delta method
## against the package's test (pm_response_tost(), profile limits). In the package root: Rscript <this file>
suppressMessages(pkgload::load_all(".", quiet = TRUE)); R <- NULL
for (n in c(20, 30, 50, 100)) {
  g <- expand.grid(x = 1:(n - 1), y = 1:(n - 1)); p <- cbind(g$x, g$y)/n; s <- 1/sqrt(n*p*(1 - p))
  mm <- data.frame(response = c(p), response.std.error = c(s*p*(1 - p))); k <- seq_len(nrow(g))
  se <- sqrt(rowSums((s*p*(1 - p))^2)); est <- p[, 1] - p[, 2]
  lo <- est - pm_dist_pairs(list(m = qlogis(c(p)), s = c(s), h = plogis), mm, k, k + nrow(g))(se)(qnorm(.95), "lower")
  G <- expand.grid(p1 = seq(.02, .98, .02), d = c(-.3, -.2, -.1, -.05, 0, .05, .1, .2, .3)); G$p2 <- G$p1 - G$d
  G <- G[G$p2 > .015 & G$p2 < .985, ]
  R <- rbind(R, cbind(n = n, G, t(mapply(function(p1, p2) {
    w <- dbinom(g$x, n, p1)*dbinom(g$y, n, p2); keep <- sum(w); w <- w/keep
    c(kept = keep, delta = 100*sum(w[est - qnorm(.95)*se > p1 - p2 + 1e-12]), profile = 100*sum(w[lo > p1 - p2 + 1e-12]))
  }, G$p1, G$p2))))
}
R <- R[R$kept > .5, ]; ev <- R$n*pmin(R$p1, 1 - R$p1, R$p2, 1 - R$p2)
R$events <- cut(ev, c(0, 2, 5, 10, 20, Inf))
f <- function(v) round(c(max = max(v), mean = mean(v), above6 = 100*mean(v > 6)), 1)
print(aggregate(cbind(delta, profile) ~ events, R, f)); print(aggregate(cbind(delta, profile) ~ d, R[ev >= 2, ], f))
