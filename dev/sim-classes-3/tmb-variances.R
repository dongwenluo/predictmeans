## The variance of the response of each glmmTMB family, by the formulas of pm_tmb_moments() (R/working.R) and from 4000
## simulated responses at the fitted random effects (dev/review-classes-3.md, A1 and A10). About half a minute.
##   Rscript dev/sim-classes-3/tmb-variances.R
suppressMessages({library(glmmTMB); library(predictmeans)})
set.seed(1)
d <- expand.grid(A = factor(1:3), g = factor(1:10), r = 1:4)
eta <- 0.7 + 0.4 * as.numeric(d$A) + rnorm(10, sd = 0.3)[d$g]
mu <- exp(eta); p <- plogis(eta - 1.5); n <- 12
phi <- rbeta(nrow(d), 4 * p, 4 * (1 - p))
d$n <- n
d <- transform(d, cnt = rnbinom(nrow(d), mu = mu, size = 2), pos = rgamma(nrow(d), 4, 4 / mu), k = rbinom(nrow(d), n, phi),
               y = eta + rt(nrow(d), 5), pr = rbeta(nrow(d), 6 * p, 6 * (1 - p)),
               sk = eta + rgamma(nrow(d), 2), ln = exp(log(mu) + rnorm(nrow(d), sd = 0.5)))
d$tw <- ifelse(runif(nrow(d)) < 0.15, 0, d$pos)
f <- list(nbinom1 = quote(cnt), nbinom2 = quote(cnt), nbinom12 = quote(cnt), genpois = quote(cnt), compois = quote(cnt),
          Gamma = quote(pos), lognormal = quote(ln), tweedie = quote(tw), betabinomial = quote(cbind(k, n - k)),
          beta_family = quote(pr), t_family = quote(y), skewnormal = quote(sk))
for (k in names(f)) {
  fam <- if (k == "Gamma") Gamma("log") else get(k)()
  m <- suppressWarnings(eval(bquote(glmmTMB(.(f[[k]]) ~ A + (1 | g), d, family = fam))))
  mo <- predictmeans:::pm_tmb_moments(m)
  set_simcodes(m$obj, val = "fix", terms = "ALL")
  s <- as.matrix(as.data.frame(lapply(stats::simulate(m, 4000, seed = 2), function(z) if (is.matrix(z)) z[, 1] / rowSums(z) else z)))
  v <- mo$resvar * mo$mu_eta^2
  cat(sprintf("%-13s mean %.3f  variance: simulated / formula %.3f (rows: %.2f to %.2f)\n", k, mean(rowMeans(s) / mo$mu),
              mean(apply(s, 1, var)) / mean(v), min(apply(s, 1, var) / v), max(apply(s, 1, var) / v)))
}
