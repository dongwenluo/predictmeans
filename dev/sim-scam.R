## Coverage of predictmeans' limits for scam fits (monotone increasing smooth, bs = "mpi") where the true curve is
## flat (the constraint binds: constrained coefficients near 0) and where it rises; means and slopes, pointwise 95%.
## For comparison the same with the unconstrained smooth in mgcv::gam(). Usage: Rscript dev/sim-scam.R [nsim] [lib]
a <- commandArgs(TRUE)
nsim <- if (length(a)) as.integer(a[1]) else 500
if (length(a) > 1) library(predictmeans, lib.loc = a[2]) else library(predictmeans)
suppressMessages({library(scam); library(mgcv)})
set.seed(20261223)
f0 <- function(x) ifelse(x < 0.5, 0, 8 * (x - 0.5)^2)            # flat, then rising
d0 <- function(x) ifelse(x < 0.5, 0, 16 * (x - 0.5))
xs <- c(0.2, 0.4, 0.75, 0.9)
one <- function(n, sd) {
  d <- data.frame(x = runif(n), g = gl(2, 1, n))     # (g: no effect; pm_slopes() takes the slope by a factor)
  d$y <- f0(d$x) + rnorm(n, sd = sd)
  fits <- list(scam = scam(y ~ g + s(x, bs = "mpi"), data = d),
               gam = gam(y ~ g + s(x, k = 10), data = d, method = "REML"))
  out <- NULL
  for (nm in names(fits)) {
    m <- fits[[nm]]
    cm <- suppressMessages(covariatemeans(m, "g", covariate = "x", at = list(x = xs), weights = "proportional"))$means
    cm <- cm[cm$g == "1", ]
    sl <- do.call(rbind, lapply(xs, function(x) suppressMessages(pm_slopes(m, "x", "g", at = x))$slopes[1, ]))
    out <- rbind(out, data.frame(fit = nm, x = xs,
                                 mean = cm$conf.low <= f0(xs) & f0(xs) <= cm$conf.high,
                                 slope = sl$conf.low <= d0(xs) & d0(xs) <= sl$conf.high))
  }
  out
}
res <- NULL
for (n in c(100, 400)) for (sd in c(0.3)) {
  r <- do.call(rbind, lapply(seq_len(nsim), function(i) one(n, sd)))
  ag <- aggregate(cbind(mean, slope) ~ fit + x, r, mean)
  res <- rbind(res, data.frame(n = n, sd = sd, ag))
}
print(res)
writeLines(c("# Coverage of pointwise 95% limits, scam (mpi) and mgcv gam (dev/sim-scam.R)", "",
             paste0("True curve 0 for x < 0.5, then 8 (x - 0.5)^2 (flat, then rising); x uniform on (0, 1); ",
                    "normal errors; ", nsim, " data sets per row."), "",
             "| n | sd | fit | x | mean | slope |", "|---|---|---|---|---|---|",
             sprintf("| %d | %.1f | %s | %.2f | %.1f%% | %.1f%% |", res$n, res$sd, res$fit, res$x, 100 * res$mean,
                     100 * res$slope)), "dev/sim-scam/results.md")
