## How far the engines' own covariances are off when a covariate is far from 0 or in odd units: the evidence for the
## limits of pm_x_hard() (R/glmm-vcov.R), one set per engine. One model, y ~ A * w + (1 | g), with w = mean + sd z: its
## SEs of the slopes times sd do not depend on mean and sd, so the fit with w = z is the reference.
## Rscript dev/sim-raw-years/thresholds.R <glmer|glmmTMB|clmm> [number of data sets]   (about a minute each)
## Results of 2026-12-30 (largest relative error of a slope's SE):
##   glmer    0.1% to a pivot of 0.014 (0.5% at 0.005, 19-80% at 0.0015); 3% at a size of 0.01
##   glmmTMB  0.1% to a pivot of 0.005 (wrong by a factor at 0.0015); 0.07% at a size of 200, 1.4% at 800
##   clmm     0.7% at a pivot of 0.02, 2% at 0.015, 4% at 0.008; about 1% while the part of w that A and A:w leave is over
##            0.006 (the 'spread'), 2.5% at 0.004; at a size of 200 and more 30-70% in 2 of 15 data sets
args <- commandArgs(TRUE)
engine <- args[1]
reps <- if (length(args) > 1) as.integer(args[2]) else 5
pivot <- function(X) {
  q <- qr(sweep(X, 2, sqrt(colMeans(X^2)), "/"), tol = 1e-11)
  r <- abs(diag(qr.R(q)))
  min(r)/max(r)
}
fit <- function(d) suppressWarnings(suppressMessages(switch(engine,
  glmer = lme4::glmer(y ~ A * w + (1 | g), d, family = poisson),
  glmmTMB = glmmTMB::glmmTMB(y ~ A * w + (1 | g), d, family = glmmTMB::nbinom2),
  clmm = ordinal::clmm(cls ~ A * w + (1 | g), data = d))))
se <- function(m) {
  V <- tryCatch(suppressWarnings(stats::vcov(m)), error = function(e) NULL)
  if (is.null(V)) return(NaN)
  V <- as.matrix(if (engine == "glmmTMB") V$cond else V)
  sqrt(diag(V))[c("w", "A2:w", "A3:w")]
}
size <- list(c(20, 2), c(50, 12), c(50, 1), c(100, 20), c(100, 2), c(200, 60), c(300, 5), c(300, 2), c(800, 300),
             c(1000, 2), c(2000, 2), c(0.1, 0.03), c(0.1, 0.01), c(0.03, 0.01), c(0.01, 0.003))
out <- NULL
for (s in seq_len(reps)) {
  set.seed(s)
  n <- 300
  d <- data.frame(g = gl(12, 1, n), A = gl(3, 1, n), w = z <- rnorm(n))
  u <- rnorm(12, 0, 0.5)[d$g]
  d$y <- rnbinom(n, mu = exp(1 + 0.3 * (d$A == 2) + 0.2 * z + u), size = 3)
  d$cls <- cut(0.4 * (d$A == 2) + 0.5 * z + u + rlogis(n), c(-Inf, -1, 1, Inf), ordered_result = TRUE)
  right <- se(fit(d))
  for (m in size) {
    d$w <- m[1] + m[2] * z
    f <- tryCatch(fit(d), error = function(e) NULL)
    out <- rbind(out, data.frame(mean = m[1], sd = m[2], pivot = pivot(model.matrix(~ A * w, d)),
                                 error = if (is.null(f)) NA else max(abs(se(f) * m[2]/right - 1))))
  }
}
print(do.call(rbind, by(out, paste(out$mean, out$sd), function(z) {
  data.frame(z[1, 1:2], pivot = round(min(z$pivot), 4), median = signif(median(z$error, na.rm = TRUE), 2),
             max = signif(max(z$error), 2), failed = sum(!is.finite(z$error)))
})), row.names = FALSE)
