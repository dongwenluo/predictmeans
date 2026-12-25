## How often lmer() and semireg() stop short of their REML (ML) optimum, and whether pm_lmm_short() (R/re-terms.R,
## advice 'optimum_not_reached') finds it and the start it gives reaches it.
## Random fits: 8, 12 or 20 subjects with 4 to 8 rows, random effects of rank 0 to 3 (so many correlations of +-1 and
## variances at 0), six random structures, the covariate x in units of 1, 1000 or 0.001; REML and ML in turn. Reference:
## the best of 8 random starts in unit-free parameters. Short: more than 0.01 in the deviance.
## Result (2026-12-24, seeds 1-141 and 901-1041): 122 of 276 lmer fits short, by up to 29 (none of the crossed random
## intercepts, 8 of 93 with x in units of 1, most of the others); pm_lmm_short() found all 122 and once a better point
## than the random starts; update(fit, start = ) with its start reached the optimum each time. (With two more runs of
## a like design 254 of 255 short fits in 574; the one missed is a separate local optimum, 0.011 higher, which a
## first-order test cannot see.) semireg() with a random
## slope beside s(t): 0 of 229 short (max 0.005); 26 of 119, by up to 29, before it searched on (pm_sr_search_again()).
## Again after the review of 40c2069..418e693 (2026-12-25; every term tested, also near a saddle point; seeds from 1,
## 301, 901 and 1301): all 211 short fits of 478 found, 7 times a better point than the random starts; semireg() 2 of
## 396 short, by 0.013 and 0.017, both at a local optimum of their own (starts 0.001 away come back to it). The call as
## the advice prints it, with cs() and diag() terms, other optimisers and autoscale (2,081 fits): 780 short, each call
## ran, gave finite coefficients and SEs, reached the stated log-likelihood to 0.0013 and was not reported again.
## Covariate far from 0 (2026-12-25, not in this script: test-optimum.R has one case): 12 fits of (year | id) and 12 of
## (date | id), slope SDs 0.3, 1 and 3: lmer() over 100 log-likelihood units short of the centred model; pm_lmm_short()
## names the centred model's log-likelihood and semireg() reaches it, with its SEs, each time.
## Run from the package root (seconds, first seed): Rscript dev/sim-lmer-optimum.R 60 0
suppressMessages({
  library(lme4)
  pkgload::load_all(".", quiet = TRUE)
})
a <- as.numeric(commandArgs(TRUE))
secs <- if (length(a)) a[1] else 60
seed <- if (length(a) > 1) a[2] else 0
quiet <- function(e) suppressWarnings(suppressMessages(e))
forms <- list(two = y ~ x + (x | id), three = y ~ x + z + (x + z | id), four = y ~ x + z + w + (x + z + w | id),
              plus = y ~ x + (x | id) + (1 | b), cross = y ~ x + (1 | id) + (1 | b) + (1 | id:b),
              both = y ~ x + z + (x | id) + (z | b))
make <- function(s) {
  set.seed(s)
  d <- expand.grid(t = 1:sample(4:8, 1), id = factor(1:sample(c(8, 12, 20), 1)))
  n <- nrow(d)
  d <- cbind(d, b = factor(sample(1:6, n, TRUE)), x = rnorm(n), z = rnorm(n), w = rnorm(n))
  rank <- sample(0:3, 1)
  A <- matrix(rnorm(4 * max(rank, 1)), 4) * (rank > 0) * sample(c(0.3, 1), 1)
  u <- A %*% matrix(rnorm(nlevels(d$id) * max(rank, 1)), max(rank, 1))
  d$y <- colSums(u[, d$id] * t(cbind(1, d$x, d$z, d$w))) + rnorm(6)[d$b] * sample(0:1, 1) + rnorm(n)
  d$x <- d$x * c(1, 1000, 1e-3)[1 + (s %/% 6) %% 3]
  d
}
## the deviance at the fit less the best of 'k' random starts
short_by <- function(m, k = 8) {
  th <- unname(getME(m, "theta"))
  lo <- getME(m, "lower")
  f <- pm_lmm_devfun(m)
  size <- pm_theta_size(m)
  st <- replicate(k, ifelse(lo == 0, abs(rnorm(length(th))), rnorm(length(th))), simplify = FALSE)
  dev <- vapply(st, function(p) nlminb(p, function(u) f(u * size), lower = lo)$objective, 1)
  f(th) - min(dev, f(th))
}
t0 <- proc.time()[[3]]
out <- list()
while (proc.time()[[3]] - t0 < secs) {
  seed <- seed + 1
  d <- make(seed)
  nm <- names(forms)[1 + seed %% 6]
  m <- tryCatch(quiet(lmer(forms[[nm]], d, REML = seed %% 2 == 0)), error = function(e) NULL)
  sr <- if (nm != "cross") {
    f <- update(forms[[nm]], . ~ . + s(t, k = 4))
    tryCatch(quiet(semireg(f, data = d)), error = function(e) NULL)
  }
  if (is.null(m)) next
  sh <- pm_lmm_short(m)
  r <- if (!is.null(sh)) quiet(update(m, start = sh$start))
  out[[length(out) + 1]] <- data.frame(
    form = nm, unit = c(1, 1000, 1e-3)[1 + (seed %/% 6) %% 3], short = short_by(m),
    found = if (is.null(sh)) 0 else 2 * (sh$best - sh$fit),
    refit = if (is.null(r)) NA else 2 * as.numeric(logLik(r) - logLik(m)),
    semireg = if (is.null(sr)) NA else short_by(sr$semer))
}
o <- do.call(rbind, out)
s <- o$short > 0.01
cat(nrow(o), "lmer fits:", sum(s), "short (max", round(max(o$short), 2), "); found", sum(s & o$found > 0),
    "; better than the random starts", sum(!s & o$found > 0.02), "; reached by the refit",
    sum(o$refit > o$found - 0.01, na.rm = TRUE), "\nsemireg:", sum(o$semireg > 0.01, na.rm = TRUE), "of",
    sum(!is.na(o$semireg)), "short (max", round(max(o$semireg, na.rm = TRUE), 3), ")\n")
print(with(o, table(form, unit, short = s)))
