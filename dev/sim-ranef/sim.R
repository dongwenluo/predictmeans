# Coverage of the 95% limits of se_ranef(): the variance parameters taken as known (vcov_adjust = FALSE) and allowed for
# (the default for REML fits of lmer, lme and gaussian semireg()). Results: results.md.
#   Rscript dev/sim-ranef/sim.R <case> <seconds> <library>
# Fits with a variance estimated as zero (all effects and SEs 0) are counted and left out.
arg <- commandArgs(TRUE)
if (length(arg) > 2) .libPaths(c(arg[3], .libPaths()))
suppressMessages(library(predictmeans))
ctl <- lme4::lmerControl(check.conv.singular = "ignore")
fit <- function(f) function(d) lme4::lmer(f, d, control = ctl)
u <- function(n, sd = 1) rnorm(n, 0, sd)
# each case: the data with its true effects (a list by group:term as in the result) and the fit; residual SD 1
block <- function(b) list(function() {
  d <- expand.grid(trt = gl(4, 1), B = gl(b, 1))
  z <- u(b)
  d$y <- z[d$B] + u(nrow(d))
  list(d, list("B (Intercept)" = z))
}, fit(y ~ trt + (1 | B)))
geno <- function(n) list(function() {
  d <- expand.grid(G = gl(n, 1), B = gl(3, 1))
  z <- u(n, 0.7)
  d$y <- z[d$G] + u(nrow(d))
  list(d, list("G (Intercept)" = z))
}, fit(y ~ B + (1 | G)))
cases <- list(
  block4 = block(4), block6 = block(6), geno30 = geno(30), geno100 = geno(100),
  split = list(function() {
    d <- expand.grid(sub = gl(4, 1), V = gl(3, 1), B = gl(6, 1))
    d$W <- interaction(d$B, d$V)
    b <- u(6)
    w <- u(18, 0.8)
    d$y <- b[d$B] + w[d$W] + u(72)
    list(d, list("W (Intercept)" = w, "B (Intercept)" = b))
  }, fit(y ~ V * sub + (1 | W) + (1 | B))),
  slope = list(function() {
    d <- expand.grid(x = 0:4, S = gl(10, 1))
    a <- u(10)
    b <- u(10, 0.5)
    d$y <- a[d$S] + b[d$S] * d$x + u(50)
    list(d, list("S (Intercept)" = a, "S x" = b))
  }, fit(y ~ x + (x | S))),
  lme_ar1 = list(function() {                          # AR(1) errors, rho = 0.5, 12 subjects at 8 times
    d <- expand.grid(x = 1:8, S = gl(12, 1))
    a <- u(12)
    d$y <- a[d$S] + as.vector(t(chol(0.5^abs(outer(1:8, 1:8, "-")))) %*% matrix(u(96), 8))
    list(d, list("S (Intercept)" = a))
  }, function(d) nlme::lme(y ~ x, random = ~ 1 | S, correlation = nlme::corAR1(0.3, form = ~ 1 | S), data = d,
                           control = nlme::lmeControl(opt = "optim"))),
  semireg = list(function() {                          # a smooth trend and 8 subjects
    d <- expand.grid(x = seq(0, 1, length.out = 10), S = gl(8, 1))
    a <- u(8)
    d$y <- a[d$S] + 2 * sin(5 * d$x) + u(80)
    list(d, list("S (Intercept)" = a))
  }, function(d) semireg(y ~ s(x) + (1 | S), data = d)))
case <- cases[[arg[1]]]
set.seed(match(arg[1], names(cases)) * 1000)
end <- Sys.time() + as.numeric(arg[2])
rows <- list()
zero <- failed <- fits <- 0
while (Sys.time() < end) {
  z <- case[[1]]()
  fits <- fits + 1
  r <- tryCatch(suppressWarnings(suppressMessages({
    m <- case[[2]](z[[1]])
    list(known = se_ranef(m, vcov_adjust = FALSE), adjusted = se_ranef(m))
  })), error = function(e) NULL)
  if (is.null(r) || !isTRUE(attr(r$adjusted, "settings")$vcov_adjust)) {
    failed <- failed + 1
    next
  }
  k <- paste(r$known$group, r$known$term)
  if (any(r$known$std.error[k %in% names(z[[2]])] < 0.02)) {
    zero <- zero + 1
    next
  }
  for (g in names(z[[2]])) rows[[length(rows) + 1]] <- data.frame(effects = g, do.call(cbind, lapply(r, function(d) {
    d <- d[k == g, ]
    hit <- d$conf.low <= z[[2]][[g]] & z[[2]][[g]] <= d$conf.high
    top <- which.max(abs(d$estimate))
    data.frame(all = 100 * mean(hit), largest = 100 * hit[top], width = mean(d$conf.high - d$conf.low))
  })))
}
r <- do.call(rbind, rows)
o <- aggregate(. ~ effects, r, mean)
cat(sprintf("\n%s: %d fits, a variance at zero in %.0f%%, failed %d; Monte Carlo SE of 'all' at most %.1f\n", arg[1],
            fits, 100 * zero/fits, failed, max(tapply(r$known.all, r$effects, sd)/sqrt(nrow(r)/nrow(o)))))
print(o, digits = 3, row.names = FALSE)
