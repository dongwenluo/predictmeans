## Size and power of the joint tests of all blocks of a smooth (anova.semireg(joint = )):
## the binomial(k, 1/2) mixture of chi2(0..k) on every data set, and the
## parametric bootstrap on the first 'nbs' data sets of each case (it refits
## both models per draw: a spot check of its size, as it is exact up to Monte
## Carlo error) (dev/review-semireg-joint.md, step 2). Under the null the truth is the
## smooth's straight-line (unpenalised) part, so every tested variance is 0.
## Cases:
##   t2    y ~ t2(x, z, k = 4), n = 200 (3 blocks)
##   by    y ~ f + s(x, by = f, k = 6), 3 levels, n = 180 (3 blocks)
##   psp   y ~ trt + s(col, row, bs = "pspline2d"), 10 x 12 grid (several blocks)
## each gaussian and poisson; 'alt' adds a moderate smooth signal (power).
##   Rscript dev/sim-semireg-joint.R [nsim] [nboot] [cores] [out.rds] [nbs] [cases]
## Results (2026-11-29; 500 data sets, MC SE 0.010; bootstrap nboot 99 on 100 sets, MC SE 0.022):
##   null, reject at 0.05   t2     by     psp      LRT = 0
##   mixture, gaussian      0.026  0.022  0.016    16-31%
##   mixture, poisson       0.014  0.004  0.006    48-92%
##   bootstrap, gaussian    0.07   0.05   -
##   bootstrap, poisson     0.05   0.04   -
##   power: mixture gaussian 1.00 0.85 0.64, poisson 1.00 0.93 0.24; bootstrap gaussian 1.00 0.92, poisson
##   1.00 0.95 (mixture 0.87 and 0.90 on the same sets).
##   The mixture's 5% point (null rejection rate of "mixture p < c", 300 data sets; columns p_lt_* below):
##   c = 0.1 / 0.2 / 0.3: gaussian t2 0.060 / 0.147 / 0.19, by 0.053 / 0.107 / 0.173, psp 0.040 / 0.080 / 0.147;
##   poisson t2 0.030 / 0.060 / 0.117, by 0.007 / 0.017 / 0.023 (0.040 at 0.5, 0.057 at 0.6).
##   Decision: mixture by default, bootstrap on request; advice joint_mixture for a mixture p between 0.05 and
##   0.2 (gaussian) or 0.6 (other families) (dev/review-semireg-joint.md).
suppressMessages(pkgload::load_all(".", quiet = TRUE))
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 500L
nboot <- if (length(args) > 1) as.integer(args[2]) else 199L
cores <- if (length(args) > 2) as.integer(args[3]) else 1L
out <- if (length(args) > 3) args[4] else file.path(tempdir(), "sim-semireg-joint.rds")
nbs <- if (length(args) > 4) as.integer(args[5]) else 0L
cases <- if (length(args) > 5) strsplit(args[6], ",")[[1]] else c("t2", "by", "psp")
q <- function(e) suppressWarnings(suppressMessages(e))

make <- function(case, fam, alt, seed) {
  set.seed(seed)
  # (poisson: twice the signal; GLMMs are fitted by Laplace ML, which, as mgcv's
  # method = "ML", put the weaker poisson curves at their straight lines)
  sig <- if (!alt) 0 else if (fam == "poisson") 2 else 1
  if (case == "t2") {
    d <- data.frame(x = runif(200), z = runif(200))
    eta <- 0.3 + 0.5 * d$x - 0.4 * d$z + 0.3 * d$x * d$z + sig * 0.5 * sin(2 * pi * d$x) * cos(2 * pi * d$z)
    f <- ~ t2(x, z, k = 4)
  } else if (case == "by") {
    d <- data.frame(x = runif(180), f = gl(3, 60))
    eta <- 0.3 + c(0, 0.3, -0.2)[d$f] + c(0.4, 0.8, 0)[d$f] * d$x + sig * 0.4 * sin(2 * pi * d$x) * (d$f == "2")
    f <- ~ f + s(x, by = f, k = 6)
  } else {
    d <- expand.grid(col = 1:10, row = 1:12)
    d$trt <- factor(sample(rep(1:6, length.out = nrow(d))))
    eta <- 0.3 + 0.03 * d$col - 0.02 * d$row + c(0, 0.2, -0.1, 0.1, 0, 0.15)[d$trt] +
      sig * 0.4 * sin(d$col / 2) * cos(d$row / 3)
    f <- ~ trt + s(col, row, bs = "pspline2d", xt = list(nseg = c(4, 4)))
  }
  d$y <- if (fam == "gaussian") eta + rnorm(nrow(d), sd = 0.3) else rpois(nrow(d), exp(eta + 0.5))
  list(d = d, f = stats::update(f, y ~ .))
}

one <- function(case, fam, alt, seed, boot = FALSE) {
  s <- make(case, fam, alt, seed)
  fit <- q(if (fam == "gaussian") semireg(s$f, data = s$d) else semireg(s$f, data = s$d, family = poisson))
  sets <- pm_sr_joint_sets(fit, TRUE)
  nm <- names(sets)[1]
  m <- q(pm_sr_joint_tests(fit, sets[1], "mixture"))
  b <- if (boot) q(pm_sr_joint_tests(fit, sets[1], "bootstrap", nboot = nboot, seed = seed))$p.value else NA_real_
  c(k = length(sets[[1]]), mixture = m$p.value, bootstrap = b, LRT = m$LRT)
}

grid <- expand.grid(case = cases, fam = c("gaussian", "poisson"), alt = c(FALSE, TRUE),
                    stringsAsFactors = FALSE)
res <- list()
ps <- list()                                     # each data set's p-values and LRT
t0 <- Sys.time()
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  # (the case's seeds do not depend on the row of the grid: null and alt use the same designs)
  sd0 <- 1000L * match(g$case, c("t2", "by", "psp")) + 100000L * (g$fam == "poisson")
  r <- parallel::mclapply(seq_len(nsim), function(j) tryCatch(one(g$case, g$fam, g$alt, sd0 + j, boot = j <= nbs),
                                                              error = function(e) c(k = NA, mixture = NA, bootstrap = NA,
                                                                                    LRT = NA)),
                          mc.cores = cores)
  r <- do.call(rbind, r)
  ok <- !is.na(r[, "mixture"])
  okb <- !is.na(r[, "bootstrap"])
  res[[i]] <- data.frame(g, k = r[ok, "k"][1], n = sum(ok), mixture = mean(r[ok, "mixture"] < 0.05),
                         n_boot = sum(okb), mixture_on_boot = if (any(okb)) mean(r[okb, "mixture"] < 0.05) else NA,
                         bootstrap = if (any(okb)) mean(r[okb, "bootstrap"] < 0.05) else NA,
                         lrt0 = mean(r[ok, "LRT"] < 1e-6),
                         p_lt_0.1 = mean(r[ok, "mixture"] < 0.1), p_lt_0.2 = mean(r[ok, "mixture"] < 0.2),
                         p_lt_0.3 = mean(r[ok, "mixture"] < 0.3), p_lt_0.6 = mean(r[ok, "mixture"] < 0.6))
  ps[[i]] <- r
  cat(sprintf("%-4s %-8s %-5s k=%s n=%d  reject at 0.05: mixture %.3f | on %d boot sets: mixture %s bootstrap %s | LRT = 0: %.2f  (%.0f s)\n",
              g$case, g$fam, if (g$alt) "alt" else "null", res[[i]]$k, sum(ok), res[[i]]$mixture, sum(okb),
              format(round(res[[i]]$mixture_on_boot, 3)), format(round(res[[i]]$bootstrap, 3)), res[[i]]$lrt0,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  saveRDS(list(summary = do.call(rbind, res), pvalues = ps), out)
}
tab <- do.call(rbind, res)
cat("\nMC SE at 0.05:", round(sqrt(0.05 * 0.95 / nsim), 3), "(mixture),", if (nbs) round(sqrt(0.05 * 0.95 / nbs), 3),
    "(bootstrap)\n")
print(tab, row.names = FALSE)
