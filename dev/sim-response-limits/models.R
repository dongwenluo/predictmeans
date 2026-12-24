## Coverage of the response-scale limits of pairs and of an interaction contrast by predictmeans() itself, against
## estimate +- t SE (delta method). Rscript models.R <part> [nsim] [lib]
##   lmer_log: log(y), split plot, 4 blocks, whole-plot factor A (few df) and B; differences of medians for A, B and
##             the contrast (a1b1 - a1b2) - (a2b1 - a2b2)
##   glmer:    binomial, 12 clusters, a factor within clusters; differences for a typical cluster
##   avg:      logistic y ~ g * h, means of g averaged over h on the response scale (single means and their difference)
##   poisson:  Poisson glm with a covariate, 6 per group
a <- commandArgs(TRUE); part <- a[1]; nsim <- if (length(a) > 1) as.integer(a[2]) else 500L
if (length(a) > 2) .libPaths(c(a[3], .libPaths()))
suppressMessages({library(predictmeans); library(lme4)}); set.seed(match(part, c("lmer_log", "glmer", "avg", "poisson")))
q <- function(x) suppressWarnings(suppressMessages(x))
one <- function(t, true, sgn = 1) {                       # misses: profile low, high; delta low, high
  df <- if (is.null(t$response.df)) t$df else t$response.df; df[is.na(df)] <- Inf
  h <- qt(.975, df)*t$response.std.error
  cbind(lo = true < t$response.conf.low, hi = true > t$response.conf.high, d_lo = true < t$response - h,
        d_hi = true > t$response + h)
}
run <- function(f, names) {
  r <- lapply(seq_len(nsim), function(i) tryCatch(q(f()), error = function(e) NULL))
  r <- r[!vapply(r, is.null, NA)]; A <- simplify2array(r)
  out <- 100*apply(A, 1:2, mean, na.rm = TRUE); rownames(out) <- names
  cat(part, ":", length(r), "fits, % missed on each side (nominal 2.5)\n"); print(round(out, 1))
}
if (part == "lmer_log") {
  d <- expand.grid(rep = 1:2, B = factor(1:2), A = factor(1:2), blk = factor(1:4)); d$wp <- interaction(d$blk, d$A)
  eta <- c(1, 1.5, 1.8, 3)[2*(as.integer(d$A) - 1) + as.integer(d$B)]; M <- matrix(c(1, 1.5, 1.8, 3), 2)  # B x A
  C <- rbind(ic = c(1, -1, -1, 1))
  run(function() {
    d$y <- exp(eta + rnorm(4, 0, .3)[d$blk] + rnorm(8, 0, .4)[d$wp] + rnorm(nrow(d), 0, .5))
    m <- lmer(log(y) ~ A*B + (1 | blk/A), d)
    rbind(one(predictmeans(m, "A", adj = "none")$pairs, exp(mean(M[, 1])) - exp(mean(M[, 2]))),
          one(predictmeans(m, "B", adj = "none")$pairs, exp(mean(M[1, ])) - exp(mean(M[2, ]))),
          one(contrastmeans(m, "A:B", C)$contrasts, sum(c(1, -1, -1, 1)*exp(c(M)))))
  }, c("A1 - A2", "B1 - B2", "interaction"))
}
if (part == "glmer") {
  d <- expand.grid(t = factor(1:3), cl = factor(1:12)); b <- c(-2.2, -1.2, -.2)
  run(function() {
    d$y <- rbinom(36, 12, plogis(b[d$t] + rnorm(12, 0, .8)[d$cl]))
    p <- predictmeans(glmer(cbind(y, 12 - y) ~ t + (1 | cl), d, binomial), "t", adj = "none")$pairs
    one(p, plogis(b)[c(1, 1, 2)] - plogis(b)[c(2, 3, 3)])
  }, c("1 - 2", "1 - 3", "2 - 3"))
}
if (part == "avg") {
  d <- expand.grid(i = 1:20, g = factor(1:2), h = factor(1:2)); P <- matrix(c(.15, .3, .3, .7), 2)   # g x h
  run(function() {
    d$y <- rbinom(80, 1, P[cbind(d$g, d$h)]); f <- glm(y ~ g*h, binomial, d)
    if (any(abs(coef(f)) > 10)) stop("separated")
    r <- predictmeans(f, "g", average = "response", adj = "none"); r$means$df <- Inf
    rbind(one(r$means, rowMeans(P)), one(r$pairs, rowMeans(P)[1] - rowMeans(P)[2]))
  }, c("mean g1", "mean g2", "g1 - g2"))
}
if (part == "poisson") {
  d <- data.frame(g = factor(rep(1:3, each = 6)), x = rep(seq(-1, 1, length.out = 6), 3)); b <- log(c(1, 2, 4))
  run(function() {
    d$y <- rpois(18, exp(b[d$g] + .5*d$x)); if (any(tapply(d$y, d$g, sum) == 0)) stop("zero")
    one(predictmeans(glm(y ~ g + x, poisson, d), "g", adj = "none")$pairs, exp(b)[c(1, 1, 2)] - exp(b)[c(2, 3, 3)])
  }, c("1 - 2", "1 - 3", "2 - 3"))
}
