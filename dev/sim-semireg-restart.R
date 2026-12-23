## semireg's REML restart (pm_sr_restart(), R/semireg-engine.R; dev/review-splines-other-classes.md, P5).
## 40 simulated 12 x 10 fields, 6 treatments, a 2-D P-spline trend (pspline2d, nseg = c(6, 4), five variances).
## Per field: the REML of lme4 alone from its default start (the fit before the restart), of semireg() (with the
## restart) and the best of 20 random starts of the same deviance function; a gap > 1e-3 in log-likelihood counts
## as stopped short.
## Result (2026-12-23): lme4 alone short in 1 field of 40 (seed 2, by 0.107); semireg short in 0.
## Run from the package root: Rscript dev/sim-semireg-restart.R
suppressMessages(pkgload::load_all(".", quiet = TRUE))
one <- function(seed) {
  set.seed(seed)
  d <- cbind(expand.grid(col = 1:12, row = 1:10), trt = factor(sample(rep(1:6, 20))))
  d$y <- as.numeric(d$trt) / 2 + sin(d$col / 3) + cos(d$row / 4) + rnorm(120, sd = 0.3)
  fo <- y ~ trt + s(col, row, bs = "pspline2d", xt = list(grid = list(col = 1:12, row = 1:10), nseg = c(6, 4)))
  m <- suppressMessages(semireg(fo, data = d))$semer
  rt <- lme4::getME(m, c("Zt", "Lambdat", "Lind", "theta", "lower", "flist", "cnms", "Gp"))
  f <- lme4::mkLmerDevfun(model.frame(m), lme4::getME(m, "X"), rt, REML = TRUE)
  opt <- function(st) lme4::nloptwrap(st, f, lower = rt$lower, upper = rep(Inf, length(st)))$fval
  first <- opt(ifelse(rt$lower == 0, 1, 0))                   # lme4's default start
  set.seed(1)
  best <- min(first, f(lme4::getME(m, "theta")), sapply(1:20, function(i) opt(runif(length(rt$theta), 0, 2))))
  c(seed = seed, lme4_gap = (first - best)/2, semireg_gap = as.numeric(logLik(m)) + best/2)
}
res <- t(sapply(1:40, one))
print(round(res, 4))
cat("short by > 1e-3: lme4 alone", sum(res[, "lme4_gap"] > 1e-3), "of", nrow(res), "; semireg",
    sum(res[, "semireg_gap"] > 1e-3), "\n")
