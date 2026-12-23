## Which df for the limits of means with average = "response" in a mixed model: those of the average's own gradient
## (response.df), of the link-scale mean, or the smaller of the two? Percent of the limits missed on each side
## (nominal 2.5). Split plot, h on whole plots, log response; the true mean of g over h on the response scale.
## Rscript average-df.R <seed> <block SD> <effect of the third h> <seconds> <lib> <out.rds>
a <- commandArgs(TRUE)
.libPaths(c(a[5], .libPaths()))
quiet <- function(e) suppressWarnings(suppressMessages(e))
quiet({library(lme4); library(predictmeans)})
set.seed(as.integer(a[1]))
sb <- as.numeric(a[2])
d <- expand.grid(g = factor(1:2), h = factor(1:3), b = factor(1:5))
mu <- outer(c(0, 0.3), c(0, 0, as.numeric(a[3])), "+")
true <- rowMeans(exp(mu))
R <- list()
t0 <- proc.time()[[3]]
while (proc.time()[[3]] - t0 < as.numeric(a[4])) {
  d$w <- exp(mu[cbind(d$g, d$h)] + rnorm(5, 0, sb)[d$b] + rnorm(15, 0, 0.5)[interaction(d$h, d$b)] + rnorm(30, 0, 0.3))
  p <- quiet(predictmeans(lmer(log(w) ~ g*h + (1 | b/h), d), "g", average = "response"))$means
  own <- if (is.null(p$response.df)) p$df else p$response.df
  R[[length(R) + 1]] <- data.frame(z = log(p$response/true)*p$response/p$response.std.error, link = p$df, own = own)
}
R <- do.call(rbind, R)
saveRDS(cbind(R, sb = sb, h3 = as.numeric(a[3])), a[6])
