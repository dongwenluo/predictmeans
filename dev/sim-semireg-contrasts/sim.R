## Size at 5% of contrasts and joint tests of semireg() means (contrastmeans(), pm_joint(); 2026-12-29). Split plot:
## 3 treatments on whole plots in nb blocks, 10 times, a curve per treatment, all curves equal; means at time 5.
##   contrast  a1 against the average of a2 and a3 (Satterthwaite)      joint   equal means (joint Satterthwaite F)
##   gam       the same joint Wald F of gam() with random effects as s(., bs = "re"), on its residual df
##   add_*     the additive smooth s(time): the smooths cancel, Kenward-Roger
## Rscript dev/sim-semireg-contrasts/sim.R <seed> <seconds> <nb> <out.rds>       (results: README.md)
suppressMessages({library(predictmeans); library(mgcv)})
a <- commandArgs(TRUE)
seed <- as.integer(a[1]); nb <- as.integer(a[3])
q <- function(e) suppressWarnings(suppressMessages(e))
C <- list(c = c(1, -.5, -.5))
t0 <- Sys.time(); out <- NULL; i <- 0
while (difftime(Sys.time(), t0, units = "secs") < as.numeric(a[2])) {
  i <- i + 1
  set.seed(seed*10000 + i)
  d <- expand.grid(time = 1:10, A = factor(c("a1", "a2", "a3")), Block = factor(1:nb))
  d$wp <- interaction(d$Block, d$A)
  d$y <- sin(d$time/2) + rnorm(nb, 0, .5)[d$Block] + rnorm(3*nb, 0, .4)[d$wp] + rnorm(nrow(d), 0, .4)
  m <- q(semireg(y ~ A + s(time, by = A, k = 6) + (1 | Block) + (1 | wp), data = d))
  p <- q(predictmeans(m, "A", covariate = c(time = 5)))
  j <- q(pm_joint(p))
  m2 <- q(semireg(y ~ A + s(time, k = 6) + (1 | Block) + (1 | wp), data = d))
  g <- gam(y ~ A + s(time, by = A, k = 6) + s(Block, bs = "re") + s(wp, bs = "re"), data = d, method = "REML")
  gj <- q(pm_joint(predictmeans(g, "A", covariate = 5)))
  out <- rbind(out, c(contrast = q(contrastmeans(p, C))$contrasts$p.value, joint = j$p.value, gam = gj$p.value,
                      add_contrast = q(contrastmeans(m2, "A", C))$contrasts$p.value,
                      add_joint = q(pm_joint(m2, "A"))$p.value,
                      df2 = j$df2, dF = j$statistic - gj$statistic))
}
saveRDS(out, a[4])
