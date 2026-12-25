## Coverage of the 95% limits of pm_fa(), effects by site and OP: SEs that allow for the estimated variance parameters
## with t limits (the default) and with the parameters taken as known (vcov_adjust = FALSE). Loadings 0.8 to 2.2 on the
## first factor, +-0.7 to 1.2 on the second (design 5; OP then depends on the rotation, that of the true loadings),
## specific variances 0.4 to 1, residual SD 1.4. With one replicate (design 4) there are no specific variances: they are
## the residual variances of the sites.
## Run: Rscript --vanilla dev/dwreml-probe/sim-fa.R <1 to 5: the design> [seconds] [seed]
## Result (2026-12-25, 241 fits, seeds 1 to 4, 55 to 57 s each; MC SE 0.3 to 1.3, 2 for the last number), designs 1 to
## 5: effects 95.0, 95.3, 95.4, 95.7, 95.0% (parameters known: 90.6, 92.2, 88.4, 86.3, 91.5%); OP 94.6, 94.7, 95.3,
## 93.9, 94.6% (known: 91.2, 93.2, 92.5, 90.9, 84.9%).
suppressMessages(library(predictmeans))
invisible(capture.output(dwreml::dwreml.options(trace = FALSE, icntl4 = 0, maxit = 40)))
a <- replace(c(1, 55, 1), seq_along(commandArgs(TRUE)), as.numeric(commandArgs(TRUE)))
set.seed(1000 * a[3] + a[1])
size <- list(c(6, 30, 2, 1), c(12, 60, 2, 1), c(5, 15, 2, 1), c(8, 40, 1, 1), c(6, 30, 2, 2))[[a[1]]]
p <- size[1]                                                                   # sites, genotypes, replicates, factors
n <- size[2]
r <- size[3]
k <- size[4]
d <- expand.grid(Rep = factor(seq_len(r)), Geno = factor(seq_len(n)), Site = factor(seq_len(p)))
random <- as.formula(paste0("~ rr(Site, ", k, "):Geno", if (r > 1) " + diag(Site):Geno"))
residual <- if (r > 1) ~ idv(units) else ~ dsum(~ units | Site)
fit <- bquote(dwreml::dwreml(y ~ Site, random = .(random), residual = .(residual), data = d))
t0 <- proc.time()[[3]]
out <- NULL
bad <- 0
while (proc.time()[[3]] - t0 < a[2]) {
  l <- cbind(runif(p, 0.8, 2.2), if (k > 1) rep_len(c(1, -1), p) * runif(p, 0.7, 1.2))
  f <- matrix(rnorm(n * k), n)
  common <- f %*% t(l)
  g <- common + matrix(rnorm(n * p), n) * rep(sqrt(runif(p, 0.4, 1)), each = n)
  d$y <- 10 + g[cbind(as.integer(d$Geno), as.integer(d$Site))] + rnorm(nrow(d), 0, 1.4)
  m <- NULL
  try(capture.output(m <- suppressWarnings(eval(fit))), silent = TRUE)
  x <- if (!is.null(m)) tryCatch(list(pm_fa(m), pm_fa(m, vcov_adjust = FALSE)), error = function(e) NULL)
  if (is.null(x) || !x[[1]]$settings$vcov_adjust) {
    bad <- bad + 1
    next
  }
  rot <- predictmeans:::pm_fa_rotate(l)
  truth <- list(effects = as.vector(if (r > 1) g else common),
                genotypes = mean(rot$load[, 1]) * (f %*% rot$rotation)[, 1])
  out <- rbind(out, unlist(lapply(x, function(z) vapply(names(truth), function(w) {
    100 * mean(z[[w]]$conf.low < truth[[w]] & truth[[w]] < z[[w]]$conf.high)
  }, 0))))
}
z <- paste0(round(colMeans(out), 1), " (", round(apply(out, 2, sd)/sqrt(nrow(out)), 1), ")")
cat(p, "sites,", n, "genotypes,", r, "replicate(s),", k, "factor(s):", nrow(out), "fits,", bad,
    "failed. Coverage (MC SE), effects:", z[1], "known:", z[3], "OP:", z[2], "known:", z[4], "\n")
saveRDS(out, file.path(Sys.getenv("SIM_OUT", tempdir()), paste0("sim-fa-", a[1], "-", a[3], ".rds")))
