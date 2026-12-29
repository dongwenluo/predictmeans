## Size at 5% of predictmeans' own tests of gam() fits with random effects as s(., bs = "re") on the default
## Satterthwaite df and on the residual df (df_method = "residual"); no effect is in the data (sim.R: the simplest
## split plots). 4 or 6 blocks (nb), 3 treatments on whole plots, 10 times; one curve per treatment is fitted.
##   pair, joint   predictmeans() a1 - a2 and pm_joint() at time 5       curve  a1 - a2 along time (average rejection)
##   within        a factor N that varies within the whole plots (contrastmeans())
##   slope, sjoint random slopes of whole plots: pm_slopes() a1 - a2, and pm_joint() of the means at time 5.5
##   pois, pjoint  Poisson counts, one curve per treatment: the pair and the joint test
##   binom         binary data, 10 per time, a common curve: the pair
## Rscript dev/sim-gam-random-df/sim-default.R <seed> <seconds> <nb> <out.rds>       (results: README.md)
suppressMessages({library(predictmeans); library(mgcv)})
options(predictmeans.advice = FALSE)
a <- commandArgs(TRUE)
seed <- as.integer(a[1]); nb <- as.integer(a[3])
q <- function(e) suppressWarnings(suppressMessages(e))
both <- function(f) c(satt = f("auto"), resid = f("residual"))
t0 <- Sys.time(); out <- NULL; i <- 0
while (difftime(Sys.time(), t0, units = "secs") < as.numeric(a[2])) {
  i <- i + 1
  set.seed(seed*10000 + i)
  d <- expand.grid(time = 1:10, A = factor(c("a1", "a2", "a3")), Block = factor(1:nb))
  d$wp <- interaction(d$Block, d$A)
  d$N <- factor(d$time %% 2)
  re <- rnorm(nb, 0, .5)[d$Block] + rnorm(3*nb, 0, .4)[d$wp]
  d$y <- sin(d$time/2) + re + rnorm(nrow(d), 0, .4)
  d$ys <- d$time/5 + re + rnorm(3*nb, 0, .1)[d$wp]*d$time + rnorm(nrow(d), 0, .4)
  d$n <- rpois(nrow(d), exp(1 + sin(d$time/2)/2 + re))
  d$b <- rbinom(nrow(d), 10, plogis(sin(d$time/2)/2 + re))
  g <- gam(y ~ A + N + s(time, by = A, k = 6) + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  s <- gam(ys ~ A*time + s(Block, bs = "re") + s(wp, bs = "re") + s(wp, time, bs = "re"), data = d, method = "REML")
  p <- gam(n ~ A + s(time, by = A, k = 6) + s(Block, bs = "re") + s(wp, bs = "re"), data = d, family = poisson,
           method = "REML")
  b <- gam(cbind(b, 10 - b) ~ A + s(time, k = 6) + s(Block, bs = "re") + s(wp, bs = "re"), data = d, family = binomial,
           method = "REML")
  pj <- function(m, x, df) {
    r <- q(predictmeans(m, "A", covariate = x, df_method = df))
    c(pair = r$pairs$p.value[1], joint = q(pm_joint(r))$p.value)
  }
  out <- rbind(out, c(
    both(function(k) pj(g, 5, k)),
    curve = both(function(k) mean(q(covariatemeans(g, "A", "time", contr = 1:2, df_method = k))$pairs$p.value < .05)),
    within = both(function(k) q(contrastmeans(g, "N", "pairwise", df_method = k))$contrasts$p.value),
    slope = both(function(k) q(pm_slopes(s, "time", "A", df_method = k))$pairs$p.value[1]),
    sl = both(function(k) pj(s, 5.5, k)), pois = both(function(k) pj(p, 5, k)),
    binom = both(function(k) q(predictmeans(b, "A", df_method = k))$pairs$p.value[1])))
}
saveRDS(out, a[4])
