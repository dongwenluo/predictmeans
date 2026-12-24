## One-sided miss rates (nominal 2.5%) of 95% limits for a contrast of back-transformed means sum_i c_i h(m_i):
##   D  estimate +- q SE, the delta method (emmeans' regrid())
##   M  limits recovered from the limits of the means (MOVER; Zou and Donner 2008, Statistics in Medicine 27:1693)
##   P  profile limits, the extremes over the means' confidence region: the package's own code (R/response-limits.R)
## len_M, len_P: median length over that of D. Run in the package root: Rscript dev/sim-response-limits/sim.R <part>
## parts: binom, inter, lognormal, poisson, corr, onesided, band (each about a minute; inter, 4 means, longer)
part <- commandArgs(TRUE)[1]; set.seed(20261223); N <- if (part == "inter") 5e3 else 2e4; z <- qnorm(.975)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
## the package's distances of the limits, one data set per row of m and s: pairs (correlation r), other contrasts cc
dist_two <- function(m, s, r, h) { k <- seq_len(nrow(m)); pm_dist_pairs(list(m = c(m), s = c(s), h = h), k, k + nrow(m),
                                                                        r*s[, 1]*s[, 2]) }
dist_many <- function(m, s, R, cc, h) function(q, side) pm_dist_many(pm_work_h(list(h = h)), m, s, R,
  matrix(cc, nrow(m), ncol(m), byrow = TRUE), matrix(1L, nrow(m), ncol(m)), rep_len(q, nrow(m)), if (side == "upper") 1 else -1)
lims <- function(m, se, cc, h, dh, true, R = diag(ncol(m)), q = z) {
  C <- matrix(cc, nrow(m), ncol(m), byrow = TRUE); e <- h(m); est <- rowSums(C*e)
  lo <- h(m - q*se); up <- h(m + q*se); sg <- sign(C)
  qf <- function(d) sqrt(pmax(rowSums((d %*% R)*d), 0)); g <- C*dh(m)*se
  a <- abs(C*(e - ifelse(C > 0, lo, up)))*sg; b <- abs(C*(ifelse(C > 0, up, lo) - e))*sg
  d <- if (ncol(m) == 2) dist_two(m, se, R[1, 2], h) else dist_many(m, se, R, cc, h)
  L <- cbind(est - q*qf(g), est + q*qf(g), est - qf(a), est + qf(b), est - d(q, "lower"), est + d(q, "upper"))
  len <- apply(L[, c(2, 4, 6)] - L[, c(1, 3, 5)], 2, median)
  round(c(D_lo = 100*mean(true < L[, 1]), D_hi = 100*mean(true > L[, 2]), M_lo = 100*mean(true < L[, 3]),
          M_hi = 100*mean(true > L[, 4]), P_lo = 100*mean(true < L[, 5]), P_hi = 100*mean(true > L[, 6]),
          len_M = len[2]/len[1], len_P = len[3]/len[1]), 2)
}
bin <- function(n, p, cc, q = z) {                        # (0 or n events: separated, no limits; left out)
  x <- sapply(p, function(u) rbinom(N, n, u)); x <- x[rowSums(x > 0 & x < n) == length(p), , drop = FALSE]/n
  lims(qlogis(x), 1/sqrt(n*x*(1 - x)), cc, plogis, dlogis, sum(cc*p), diag(length(p)), q)
}
show <- function(G, f) print(cbind(G, t(do.call(mapply, c(list(f), unname(G))))), row.names = FALSE)
if (part == "binom") {
  G <- expand.grid(n = c(20, 50, 200), p1 = c(.05, .1, .3, .5), p2 = c(.1, .3, .5, .8))
  show(G[G$p1 <= G$p2, ], function(n, p1, p2) bin(n, c(p1, p2), c(1, -1)))
}
if (part == "inter") {                                    # difference of differences
  P <- rbind(c(.1, .2, .1, .4), c(.05, .1, .3, .5), c(.5, .5, .5, .5))
  show(expand.grid(n = c(20, 50, 200), k = 1:3), function(n, k) bin(n, P[k, ], c(1, -1, -1, 1)))
}
if (part == "lognormal") {                                # lm(log(y) ~ g): difference of medians
  show(expand.grid(n = c(4, 8, 20), sigma = c(.2, .5, 1), ratio = c(1, 2, 4)), function(n, sigma, ratio) {
    m <- cbind(rnorm(N, 0, sigma/sqrt(n)), rnorm(N, log(ratio), sigma/sqrt(n))); df <- 2*n - 2
    s <- sigma*sqrt(rchisq(N, df)/df)/sqrt(n); lims(m, cbind(s, s), c(1, -1), exp, exp, 1 - ratio, q = qt(.975, df)) })
}
if (part == "poisson") {                                  # total counts of two groups
  show(expand.grid(mu = c(3, 10, 30), ratio = c(1, 2, 5)), function(mu, ratio) {
    x <- cbind(rpois(N, mu), rpois(N, mu*ratio)); x <- x[x[, 1] > 0 & x[, 2] > 0, ]
    lims(log(x), 1/sqrt(x), c(1, -1), exp, exp, mu*(1 - ratio)) })
}
if (part == "corr") {                                     # two correlated logits (a shared intercept, covariates)
  show(expand.grid(rho = c(0, .5, .9), se = c(.2, .5, .8), b = c(0, 1, 2)), function(rho, se, b) {
    z0 <- rnorm(N); m <- sapply(c(-1.5, -1.5 + b), function(mu) mu + se*(sqrt(rho)*z0 + sqrt(1 - rho)*rnorm(N)))
    lims(m, matrix(se, N, 2), c(1, -1), plogis, dlogis, plogis(-1.5) - plogis(-1.5 + b),
         matrix(c(1, rho, rho, 1), 2)) })
}
if (part == "onesided") {                                 # the 5% non-inferiority test (margin 0.1) at its margin
  G <- data.frame(n = c(30, 100, 200, 30, 50, 100, 50), p1 = c(.02, .02, .02, .1, .1, .1, .4)); G$p2 <- G$p1 + .1
  show(G, function(n, p1, p2) bin(n, c(p1, p2), c(1, -1), qnorm(.95)))
}
if (part == "band") {                                     # simultaneous 95% bands of the difference of two lines
  ## coverage over 21 values of x in [-1, 1], normal estimates, known covariance: q_model the critical value of the
  ## model-scale difference (Scheffe, rank 2; one z for parallel lines), q_resp that of the largest |t| of the
  ## response-scale differences (used by covariatemeans() and semipred(), pm_diff_resp()), and the bands with each
  x <- seq(-1, 1, length.out = 21); N <- 2000; k <- length(x)
  run <- function(b, n, par, h, dh, v) {
    x0 <- seq(-1, 1, length.out = n)
    X <- if (par) rbind(cbind(1, 0, x0), cbind(1, 1, x0)) else rbind(cbind(1, x0, 0, 0), cbind(0, 0, 1, x0))
    Ka <- if (par) cbind(1, 0, x) else cbind(1, x, 0, 0); Kb <- if (par) cbind(1, 1, x) else cbind(0, 0, 1, x)
    V <- solve(crossprod(X*sqrt(v(h(drop(X %*% b)))))); ea <- drop(Ka %*% b); eb <- drop(Kb %*% b)
    sa <- sqrt(rowSums((Ka %*% V)*Ka)); sb <- sqrt(rowSums((Kb %*% V)*Kb)); r <- rep(rowSums((Ka %*% V)*Kb)/(sa*sb), N)
    q1 <- sqrt(qchisq(.95, qr(Ka - Kb)$rank)); q2 <- pm_sim_crit(dh(ea)*Ka - dh(eb)*Kb, V, .05)
    B <- matrix(rnorm(N*length(b)), N) %*% chol(V); m <- cbind(c(ea + tcrossprod(Ka, B)), c(eb + tcrossprod(Kb, B)))
    d <- dist_two(m, cbind(rep(sa, N), rep(sb, N)), r, h)
    est <- h(m[, 1]) - h(m[, 2]); tr <- rep(h(ea) - h(eb), N)
    cov <- function(q) 100*mean(colSums(!matrix(tr >= est - d(q, "lower") & tr <= est + d(q, "upper"), k)) == 0)
    c(q_model = q1, q_resp = max(q1, q2), band_model = cov(q1), band_resp = cov(max(q1, q2)))
  }
  bin <- function(...) run(..., h = plogis, dh = dlogis, v = function(p) p*(1 - p))
  poi <- function(...) run(..., h = exp, dh = exp, v = identity)
  print(round(rbind("logit, two slopes, n 30" = bin(c(-1, 2, 0, -2), 30, FALSE), "logit, two slopes, n 60" =
    bin(c(-2, 1, -.5, 3), 60, FALSE), "logit, parallel, n 40" = bin(c(-1, .8, 2), 40, TRUE), "logit, parallel, n 40 (b)" =
    bin(c(0, .5, 3), 40, TRUE), "log, two slopes, n 20" = poi(c(1, 1, 1.5, -1), 20, FALSE), "log, parallel, n 20" =
    poi(c(1, .5, .6), 20, TRUE)), 2))
}
