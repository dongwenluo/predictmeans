## Coverage of the band of the difference between two smooth curves,
## semipred(contr = ): pointwise (each covariate value), simultaneous (the
## whole curve) and, for generalized models, the response-scale difference.
## Run: Rscript dev/sim-curve-difference.R [nsim] [pkg source]   (nsim 150: about 4 minutes)
## (2.0 API since 2026-11-29: s(x, by = g, bs = "os", k = 8) for 1.x's smZ(x, k = 8, by = g, group = TRUE), at =,
## band = "simultaneous", the pairs table; review-semireg-2 H)
##
## Result of 2026-11-17 (n = 400, 150 data sets each, nominal 0.95), without
## and with the correction for the uncertainty of the smoothing parameters
## (semipred(unconditional = TRUE), R/semireg-engine.R):
##   family    pointwise     (range over x)   whole curve   response-scale
##   gaussian  0.968 / 0.976  0.92-0.99        0.973 / 0.980  -
##   poisson   0.933 / 0.957  0.88-0.99 / 0.91-1   0.907 / 0.940  0.938
##   binomial  0.936 / 0.955  0.89-0.97 / 0.92-0.98   0.893 / 0.947  0.926
## Generalized models were below the nominal level because the covariance was
## conditional on the estimated smoothing parameters; with the correction they
## are at it. Gaussian bands were already at or above it. Hence the default
## of semipred() and predictmeans() on semireg fits: the correction for
## generalized models, not for gaussian ones. (Result of 2026-11-16, before
## the semireg engine fixes: gaussian 0.958/0.959, poisson 0.922/0.865,
## binomial 0.936/0.876, conditional only.)
args <- commandArgs(TRUE)       # optional: nsim, then the package source for pkgload::load_all()
if (length(args) > 1) suppressMessages(pkgload::load_all(args[2], quiet = TRUE)) else suppressMessages(library(predictmeans))
grDevices::pdf(NULL)
n <- 400; xs <- seq(0.2, 2.8, 0.2); nsim <- if (length(args)) as.integer(args[1]) else 150
fa <- function(x) 0.4*sin(2*x); fb <- function(x) 0.4*sin(2*x) + 0.5*x/3
q <- function(e) suppressWarnings(suppressMessages(e))
run <- function(fam) {
  hit <- hits <- matrix(NA, nsim, length(xs)); hr <- hitu <- hitsu <- hit
  nfail <- c(fit = 0, semipred = 0)
  for (i in seq_len(nsim)) {
    d <- data.frame(x = runif(n, 0, 3), g = gl(2, n/2, labels = c("a", "b")))
    eta <- ifelse(d$g == "a", fa(d$x), fb(d$x))
    d$y <- switch(fam, gaussian = eta + rnorm(n, 0, .5), poisson = rpois(n, exp(0.5 + eta)), binomial = rbinom(n, 1, plogis(-0.5 + 2*eta)))
    tr <- switch(fam, gaussian = fb(xs) - fa(xs), poisson = fb(xs) - fa(xs), binomial = 2*(fb(xs) - fa(xs)))
    trr <- switch(fam, gaussian = tr, poisson = exp(.5 + fb(xs)) - exp(.5 + fa(xs)), binomial = plogis(-.5 + 2*fb(xs)) - plogis(-.5 + 2*fa(xs)))
    fam_obj <- switch(fam, gaussian = NULL, poisson = poisson(), binomial = binomial())
    sm <- tryCatch(q(semireg(y ~ s(x, by = g, bs = "os", k = 8), data = d, family = fam_obj)), error = function(e) NULL)
    if (is.null(sm)) { nfail["fit"] <- nfail["fit"] + 1; next }
    sp <- function(...) tryCatch(q(semipred(sm, "g", "x", contr = c("b", "a"), at = xs, ...))$pairs,
                                 error = function(e) NULL)
    # (conditional: given explicitly, as 2.0's default for generalized fits is the correction)
    p <- sp(unconditional = FALSE)
    ps <- sp(band = "simultaneous", unconditional = FALSE)
    # with the uncertainty of the smoothing parameters (unconditional = TRUE)
    pu <- sp(unconditional = TRUE)
    psu <- sp(band = "simultaneous", unconditional = TRUE)
    if (is.null(p) || is.null(ps) || is.null(pu) || is.null(psu)) { nfail["semipred"] <- nfail["semipred"] + 1; next }
    cover <- function(t, lo, hi) lo <= t & t <= hi
    hitu[i, ] <- cover(tr, pu$conf.low, pu$conf.high); hitsu[i, ] <- cover(tr, psu$conf.low, psu$conf.high)
    hit[i, ] <- cover(tr, p$conf.low, p$conf.high); hits[i, ] <- cover(tr, ps$conf.low, ps$conf.high)
    if (fam != "gaussian") hr[i, ] <- cover(trr, p$response.conf.low, p$response.conf.high)
  }
  ok <- !is.na(hit[, 1])
  cat(fam, ": fits", sum(ok), "(failed: fit", nfail[["fit"]], ", semipred", nfail[["semipred"]], ")", "| pointwise coverage (mean over x)", round(mean(hit[ok, ]), 3), "| range over x", round(range(colMeans(hit[ok, ])), 3),
      "| simultaneous: whole curve covered", round(mean(apply(hits[ok, , drop = FALSE], 1, all)), 3),
      if (fam != "gaussian") paste("| response-scale pointwise", round(mean(hr[ok, ]), 3)),
      "\n   unconditional: pointwise", round(mean(hitu[ok, ]), 3), "| range over x", round(range(colMeans(hitu[ok, ])), 3),
      "| simultaneous", round(mean(apply(hitsu[ok, , drop = FALSE], 1, all)), 3), "\n")
}
set.seed(11); for (f in c("gaussian", "poisson", "binomial")) run(f)
cat("predictmeans", format(utils::packageVersion("predictmeans")), "| lme4", format(utils::packageVersion("lme4")),
    "| R", paste(R.version$major, R.version$minor, sep = "."), "| seed 11, nsim", nsim, "\n")
