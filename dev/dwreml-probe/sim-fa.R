## Coverage of the 95% limits of pm_fa() (prediction-error SEs, the variance parameters taken as known): total effects
## by site and OP. One factor, so OP does not depend on a rotation; loadings 0.8 to 2.2, specific variances 0.4 to 1,
## residual SD 1.4. With one replicate there are no specific variances: they are the residual variances of the sites.
## Run: Rscript --vanilla dev/dwreml-probe/sim-fa.R <1 to 4: the design> [seconds]
## Result (2026-12-25, 55 s each; Monte Carlo SE 0.2 to 0.6), designs 1 to 4: effects 90.5, 92.1, 88.8, 86.9%;
## OP 92.1, 94.5, 90.8, 91.9%.
suppressMessages(library(predictmeans))
invisible(capture.output(dwreml::dwreml.options(trace = FALSE, icntl4 = 0, maxit = 40)))
a <- as.numeric(c(commandArgs(TRUE), 55)[1:2])
set.seed(1000 + a[1])
size <- list(c(6, 30, 2), c(12, 60, 2), c(5, 15, 2), c(8, 40, 1))[[a[1]]]          # (sites, genotypes, replicates)
p <- size[1]
n <- size[2]
r <- size[3]
d <- expand.grid(Rep = factor(seq_len(r)), Geno = factor(seq_len(n)), Site = factor(seq_len(p)))
fit <- if (r > 1) {
  quote(dwreml::dwreml(y ~ Site, random = ~ rr(Site, 1):Geno + diag(Site):Geno, residual = ~ idv(units), data = d))
} else quote(dwreml::dwreml(y ~ Site, random = ~ rr(Site, 1):Geno, residual = ~ dsum(~ units | Site), data = d))
t0 <- proc.time()[[3]]
out <- NULL
bad <- 0
while (proc.time()[[3]] - t0 < a[2]) {
  l <- runif(p, 0.8, 2.2)
  psi <- runif(p, 0.4, 1)
  f <- rnorm(n)
  g <- f %*% t(l) + matrix(rnorm(n * p), n) * rep(sqrt(psi), each = n)
  d$y <- 10 + g[cbind(as.integer(d$Geno), as.integer(d$Site))] + rnorm(nrow(d), 0, 1.4)
  m <- NULL
  try(capture.output(m <- suppressWarnings(eval(fit))), silent = TRUE)
  x <- if (!is.null(m)) tryCatch(pm_fa(m), error = function(e) NULL)
  if (is.null(x)) {
    bad <- bad + 1
    next
  }
  truth <- if (r > 1) as.vector(g) else as.vector(f %*% t(l))
  op <- mean(l) * f
  e <- x$effects
  o <- x$genotypes
  out <- rbind(out, 100 * c(effects = mean(e$conf.low < truth & truth < e$conf.high),
                            OP = mean(o$conf.low < op & op < o$conf.high)))
}
cat(p, "sites,", n, "genotypes,", r, "replicate(s):", nrow(out), "fits,", bad, "failed. Coverage of effects and OP:",
    round(colMeans(out), 1), "% (MC SE", round(apply(out, 2, sd)/sqrt(nrow(out)), 1), ")\n")
