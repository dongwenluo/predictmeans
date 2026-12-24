## semireg() against other fitters of the same smooth model (2026-12-23).
## Split plot: 3 treatments (A) on whole plots in 6 blocks, 11 times; a curve over time per treatment.
## Targets at t = 5: the treatment differences (0.25, 0.5, 0.25) and the mean of a1 (2 + sin(2.5)).
## Fitters, all with s(t, by = A, bs = "os", k = 6) and random Block and Block:A, REML:
##   semireg (KR, the default), semireg_tmb, mgcv::gam (random effects as s(., bs = "re")), gamm4.
## Run: Rscript dev/sim-semireg-vs-others/sim.R <nsim> (writes results.rds next to this file).
suppressMessages({library(predictmeans); library(mgcv); library(gamm4)})
nsim <- as.integer(commandArgs(TRUE)[1]); if (is.na(nsim)) nsim <- 200
truth_d <- c(0.25, 0.5, 0.25); truth_m <- 2 + sin(2.5)
one <- function(i) {
  set.seed(1000 + i)
  sp <- expand.grid(t = 0:10, A = factor(c("a1", "a2", "a3")), Block = factor(1:6))
  sp$BA <- interaction(sp$Block, sp$A)
  sp$y <- 2 + sin(sp$t/2) + c(0, 0.5, 1)[sp$A]*sp$t/10 + rnorm(6, 0, 0.5)[sp$Block] +
    rnorm(18, 0, 0.4)[sp$BA] + rnorm(nrow(sp), 0, 0.3)
  q <- function(e) suppressWarnings(suppressMessages(e))
  res <- function(name, fit, time) {
    if (inherits(fit, "error")) return(data.frame(fitter = name, what = NA, est = NA, lo = NA, hi = NA, df = NA,
                                                   cover = NA, time = time))
    p <- q(predictmeans(fit, "A", covariate = c(t = 5), adj = "none"))
    pr <- p$pairs; m <- p$means[1, ]
    data.frame(fitter = name, what = c(paste(pr$level2, pr$level1, sep = "-"), "mean a1"),
               est = c(-pr$estimate, m$estimate), lo = c(-pr$conf.high, m$conf.low),
               hi = c(-pr$conf.low, m$conf.high), df = c(pr$df, m$df),
               cover = c(-pr$conf.high <= truth_d & truth_d <= -pr$conf.low,
                         m$conf.low <= truth_m & truth_m <= m$conf.high), time = time)
  }
  run <- function(name, expr) {
    t0 <- proc.time()[3]; fit <- tryCatch(q(expr), error = function(e) e)
    res(name, fit, proc.time()[3] - t0)
  }
  rbind(
    run("semireg", semireg(y ~ s(t, by = A, bs = "os", k = 6) + (1 | Block) + (1 | BA), data = sp)),
    run("semireg_tmb", semireg_tmb(y ~ s(t, by = A, bs = "os", k = 6) + (1 | Block) + (1 | BA), data = sp)),
    run("gam", gam(y ~ A + s(t, by = A, bs = "os", k = 6) + s(Block, bs = "re") + s(BA, bs = "re"),
                   data = sp, method = "REML")),
    run("gamm4", gamm4(y ~ A + s(t, by = A, bs = "os", k = 6), random = ~ (1 | Block) + (1 | BA),
                       data = sp)$gam))
}
out <- do.call(rbind, parallel::mclapply(seq_len(nsim), function(i) cbind(sim = i, one(i)), mc.cores = 4))
saveRDS(out, file.path("dev/sim-semireg-vs-others", "results.rds"))
s <- aggregate(cbind(cover, df, time) ~ fitter + what, out, mean)
s$fails <- tapply(is.na(out$cover), list(out$fitter), sum)[s$fitter] / 4
print(s, digits = 3)
