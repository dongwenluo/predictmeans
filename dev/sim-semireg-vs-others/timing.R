## Time of one fit, y ~ s(x, bs = "os", k = 20) + random intercept of 50 groups, by n (2026-12-23).
suppressMessages({library(predictmeans); library(mgcv); library(gamm4)})
tm <- function(e) { t0 <- proc.time()[3]; r <- tryCatch(suppressWarnings(suppressMessages(e)), error = function(e) NULL)
  if (is.null(r)) NA else round(proc.time()[3] - t0, 2) }
out <- NULL
for (n in c(2000, 10000, 50000)) {
  set.seed(n); d <- data.frame(x = runif(n), g = factor(sample(50, n, TRUE)))
  d$y <- sin(2 * pi * d$x) + rnorm(50, 0, .5)[d$g] + rnorm(n, 0, .3)
  out <- rbind(out, data.frame(n = n,
    semireg = tm(semireg(y ~ s(x, bs = "os", k = 20) + (1 | g), data = d)),
    semireg_tmb = tm(semireg_tmb(y ~ s(x, bs = "os", k = 20) + (1 | g), data = d)),
    gam = tm(gam(y ~ s(x, bs = "os", k = 20) + s(g, bs = "re"), data = d, method = "REML")),
    bam = tm(bam(y ~ s(x, bs = "os", k = 20) + s(g, bs = "re"), data = d, method = "fREML")),
    gamm4 = tm(gamm4(y ~ s(x, bs = "os", k = 20), random = ~ (1 | g), data = d))))
  print(out[nrow(out), ])
}
saveRDS(out, "dev/sim-semireg-vs-others/timing.rds")
