## Size at 5% of permmodels() (Freedman-Lane with refits) and bootmodels() of semireg() fits, beside the Kenward-Roger F
## tests of anova(): split plots, 3 treatments on whole plots, 8 times, block SD 0.5, whole-plot SD 0.3, residual SD
## 0.4, the curve sin(time/2) in every treatment.
##   A     the treatments in y ~ A + s(time)              (whole plots: few df)
##   AT    the straight-line parts in y ~ A + s(time, by = A)
## Rscript dev/sim-semireg-resample/sim.R <seed> <seconds> <nb> <out.rds>       (results: README.md)
suppressMessages(library(predictmeans))
options(predictmeans.advice = FALSE)
a <- commandArgs(TRUE)
seed <- as.integer(a[1]); nb <- as.integer(a[3])
q <- function(e) suppressWarnings(suppressMessages(e))
t0 <- Sys.time(); out <- NULL; i <- 0
while (difftime(Sys.time(), t0, units = "secs") < as.numeric(a[2])) {
  i <- i + 1
  set.seed(seed*10000 + i)
  d <- expand.grid(time = 1:8, A = factor(c("a1", "a2", "a3")), Block = factor(1:nb))
  d$wp <- interaction(d$Block, d$A)
  d$y <- sin(d$time/2) + rnorm(nb, 0, .5)[d$Block] + rnorm(3*nb, 0, .3)[d$wp] + rnorm(nrow(d), 0, .4)
  f <- q(semireg(y ~ A + s(time, k = 5) + (1 | Block) + (1 | wp), data = d))
  p <- q(permmodels(f, nperm = 99, seed = i))$ANOVA["A", "Perm_p_value"]
  b <- q(bootmodels(f, nsim = 99, seed = i))$ANOVA["A", "Boot_p_value"]
  out <- rbind(out, c(perm = p, boot = b, KR = anova(f)$fixed["A", "Pr(>F)"]))
}
saveRDS(out, a[4])
