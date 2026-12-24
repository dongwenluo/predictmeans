## Time of one fit by number of random-intercept groups G (outside check 3, 2026-12-23). bam() turns s(g, bs = "re")
## into G dense columns, lme4 keeps them sparse. Results (one core): dev/sim-semireg-vs-others/timing-groups.txt.
suppressMessages({library(predictmeans); library(mgcv)})
tm <- function(e) { t0 <- proc.time()[3]; r <- tryCatch(suppressWarnings(suppressMessages(e)), error = function(e) NULL)
  if (is.null(r)) NA else round(proc.time()[3] - t0, 2) }
for (cs in list(c(10000, 50), c(10000, 500), c(10000, 2000), c(50000, 50), c(50000, 2000))) {
  n <- cs[1]; G <- cs[2]; set.seed(n + G)
  d <- data.frame(x = runif(n), g = factor(sample(G, n, TRUE)))
  d$y <- sin(2 * pi * d$x) + rnorm(G, 0, .5)[d$g] + rnorm(n, 0, .3)
  print(data.frame(n = n, G = G,
    semireg = tm(semireg(y ~ s(x, bs = "os", k = 20) + (1 | g), data = d)),
    bam = tm(bam(y ~ s(x, bs = "os", k = 20) + s(g, bs = "re"), data = d, method = "fREML")),
    bam_discrete = tm(bam(y ~ s(x, bs = "os", k = 20) + s(g, bs = "re"), data = d, method = "fREML", discrete = TRUE))))
}
