## gam() with random effects as s(., bs = "re"): size at 5% of the difference of two treatments on the residual df and on
## the Satterthwaite df of the advice gam_residual_df (R/gam-random-df.R); no treatment effect.
##   split   split plot: 3 treatments on whole plots in nb blocks, 10 times, one curve; blocks and whole plots random
##   unbal   the same, 30% of the rows lost at random
##   counts  the same with Poisson counts (z tests in place of the residual df)
##   block   randomized blocks (nb blocks, 3 treatments, 4 plots each): the difference, and the 95% limits of a mean
## Rscript dev/sim-gam-random-df/sim.R <seed> <seconds> <nb> <out.rds>       (results: README.md)
suppressMessages({library(predictmeans); library(mgcv)})
a <- commandArgs(TRUE)
seed <- as.integer(a[1]); nb <- as.integer(a[3])
parts <- predictmeans:::pm_gam_re_parts; re_df <- predictmeans:::pm_gam_re_df
p2 <- function(t, df) 2*pt(-abs(t), df)
one <- function(m, truth = NULL) {
  K <- suppressMessages(Kmatrix(m, "A")$K)
  V <- vcov(m); b <- coef(m); used <- if (m$scale.estimated) m$df.residual else Inf
  z <- function(L, mu) {
    pr <- parts(m)
    d <- if (is.null(pr) || !any(pr$re)) used else re_df(pr, L)$df      # (no variance left: the residual df)
    t <- (drop(L %*% b) - mu)/sqrt(rowSums((L %*% V)*L))
    c(p2(t, used), p2(t, d), p2(qt(.025, used), d))                     # residual df, Satterthwaite, size the advice says
  }
  c(z(K[1, , drop = FALSE] - K[2, , drop = FALSE], 0), if (!is.null(truth)) z(K[1, , drop = FALSE], truth))
}
t0 <- Sys.time(); out <- NULL; i <- 0
while (difftime(Sys.time(), t0, units = "secs") < as.numeric(a[2])) {
  i <- i + 1
  set.seed(seed*10000 + i)
  d <- expand.grid(time = 1:10, A = factor(c("a1", "a2", "a3")), Block = factor(1:nb))
  d$wp <- interaction(d$Block, d$A)
  eta <- sin(d$time/2) + rnorm(nb, 0, .5)[d$Block] + rnorm(3*nb, 0, .4)[d$wp]
  d$y <- eta + rnorm(nrow(d), 0, .4)
  d$n <- rpois(nrow(d), exp(1 + eta))
  du <- d[runif(nrow(d)) < .7, ]
  f <- y ~ A + s(time, k = 6) + s(Block, bs = "re") + s(wp, bs = "re")
  r <- expand.grid(plot = 1:4, A = factor(1:3), Block = factor(1:nb))
  r$y <- rnorm(nb, 0, .5)[r$Block] + rnorm(nrow(r), 0, .5)
  out <- rbind(out, c(reml = one(gam(f, data = d, method = "REML")), gcv = one(gam(f, data = d)),
                      unbal = one(gam(f, data = du, method = "REML")),
                      counts = one(gam(update(f, n ~ .), data = d, family = poisson, method = "REML")),
                      block = one(gam(y ~ A + s(Block, bs = "re"), data = r, method = "REML"), 0)))
}
saveRDS(out, a[4])
