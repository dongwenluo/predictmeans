# semipred(contr = ) with several contrasts of curves: the rate of wrong differences anywhere along the curves when all
# the curves are equal. Split plots: 4 treatments on whole plots in 'b' blocks, 11 times per plot,
# a curve per treatment.
#   Rscript dev/sim-semipred-contrasts/sim.R <seconds> <seed> <blocks> <gaussian|poisson>
library(predictmeans)
a <- commandArgs(TRUE)
secs <- as.numeric(a[1]); set.seed(as.integer(a[2])); b <- as.integer(a[3]); fam <- a[4]
d <- expand.grid(x = 0:10, g = factor(letters[1:4]), bl = factor(seq_len(b)))
d$wp <- interaction(d$bl, d$g)
W <- rbind(contrast_family(levels(d$g), "pairwise"), `a vs rest` = c(1, -1/3, -1/3, -1/3))
out <- NULL
end <- Sys.time() + secs
while (Sys.time() < end) {
  eta <- sin(d$x/2) + rnorm(b, 0, 0.5)[d$bl] + rnorm(4*b, 0, 0.3)[d$wp]
  d$y <- if (fam == "gaussian") eta + rnorm(nrow(d), 0, 0.4) else rpois(nrow(d), exp(1 + eta))
  r <- tryCatch(suppressMessages(suppressWarnings({
    f <- if (fam == "gaussian") semireg(y ~ s(x, by = g, bs = "os", k = 6) + (1 | bl/g), data = d) else
      semireg(y ~ s(x, by = g, bs = "os", k = 6) + (1 | bl/g), family = poisson, data = d)
    p <- semipred(f, "g", "x", contr = W[1:6, ], at = 0:10, band = "simultaneous")
    q <- semipred(f, "g", "x", contr = W[7, , drop = FALSE], at = 0:10)
    pw <- tapply(p$pairs$p.value < 0.05, p$pairs$contrast, any)
    c(joint = min(p$settings$test$p.adj) < 0.05, unadjusted = any(p$settings$test$p.value < 0.05),
      one_pair = mean(p$settings$test$p.value < 0.05), rest = q$settings$test$p.value < 0.05, pointwise = any(pw))
  })), error = function(e) rep(NA_real_, 5))
  out <- rbind(out, r)
}
saveRDS(out, sprintf("sim-%s-%d-%s.rds", fam, b, a[2]))
cat(fam, b, "blocks, trials", nrow(out), "failed", sum(is.na(out[, 1])), "\n")
print(round(100*colMeans(out, na.rm = TRUE), 1))
