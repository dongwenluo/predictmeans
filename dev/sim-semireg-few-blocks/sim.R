## Size at 5% of pairs of semireg() means at one time in split plots with few blocks: 3 treatments on whole plots, 10
## times, equal curves. Block SD 0.5, residual SD 0.4, whole-plot SD 'wp' (0.4 usual, 0.15: often estimated as zero).
##   by5, by10  a curve per treatment, the pair at time 5 and at the last time (Satterthwaite df)
##   kr         a common smooth: the pair is that of the lmer model (Kenward-Roger)
##   exact      two-way analysis of variance of the whole-plot means (exact; needs balanced data)
## Rscript dev/sim-semireg-few-blocks/sim.R <seed> <seconds> <nb> <wp> <out.rds>       (results: README.md)
suppressMessages(library(predictmeans))
options(predictmeans.advice = FALSE)
a <- commandArgs(TRUE)
seed <- as.integer(a[1]); nb <- as.integer(a[3]); wp <- as.numeric(a[4])
q <- function(e) suppressWarnings(suppressMessages(e))
t0 <- Sys.time(); out <- NULL; i <- 0
while (difftime(Sys.time(), t0, units = "secs") < as.numeric(a[2])) {
  i <- i + 1
  set.seed(seed*10000 + i)
  d <- expand.grid(time = 1:10, A = factor(c("a1", "a2", "a3")), Block = factor(1:nb))
  d$wp <- interaction(d$Block, d$A)
  d$y <- sin(d$time/2) + rnorm(nb, 0, .5)[d$Block] + rnorm(3*nb, 0, wp)[d$wp] + rnorm(nrow(d), 0, .4)
  f <- q(semireg(y ~ A + s(time, by = A, k = 6) + (1 | Block) + (1 | wp), data = d))
  g <- q(semireg(y ~ A + s(time, k = 6) + (1 | Block) + (1 | wp), data = d))
  p <- lapply(c(5, 10), function(x) q(predictmeans(f, "A", covariate = c(time = x)))$pairs[1, ])
  k <- q(predictmeans(g, "A"))$pairs[1, ]
  v <- c(attr(lme4::VarCorr(f$semer)$wp, "stddev"))
  m <- lm(y ~ Block + A, data = aggregate(y ~ Block + A, data = d, FUN = mean))
  out <- rbind(out, c(by5 = p[[1]]$p.value, by10 = p[[2]]$p.value, kr = k$p.value,
                      exact = summary(m)$coefficients["Aa2", 4], df5 = p[[1]]$df, df10 = p[[2]]$df, dfkr = k$df,
                      wp = unname(v)))
}
saveRDS(out, a[5])
