## E2 of dev/review-competitive-2026-12-22.md: cluster-robust (sandwich) SEs with few clusters. Which df keep a 5%
## test at 5%: the residual df n - p (predictmeans and emmeans now), G - 1 (clusters minus one), or none (z)?
##
## Data: G clusters of m = 5 units; a between-cluster treatment T (half the clusters each) and a within-cluster
## factor W (2 levels, balanced in each cluster); cluster variance 1, residual 1 (ICC 0.5); all effects 0.
## Fits: lm(y ~ T + W) with vcov = ~ cluster (CR1, predictmeans' pm_vcov_sandwich(), = sandwich::vcovCL()), and
## geepack::geeglm(y ~ T + W, id = cluster, corstr = "exchangeable") (geepack's sandwich, no small-sample factor).
## Tests: t of T1 - T2 (between) and W1 - W2 (within), two-sided at 5%, with each df.
##
## Run: Rscript dev/sim-cluster-df.R [R] [cores]   Results: dev/sim-cluster-df/results.md

args <- commandArgs(TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 2000
cores <- if (length(args) >= 2) as.integer(args[2]) else 1
suppressPackageStartupMessages({library(predictmeans); library(geepack)})
sandwich_pm <- utils::getFromNamespace("pm_vcov_sandwich", "predictmeans")
m <- 5
Gs <- c(6, 10, 20, 40)

one_set <- function(G) {
  d <- expand.grid(unit = seq_len(m), cluster = seq_len(G))
  d$T <- factor(ifelse(d$cluster <= G / 2, "a", "b"))
  d$W <- factor(ifelse(d$unit %% 2 == 0, "u", "v"))
  d$y <- rnorm(G)[d$cluster] + rnorm(nrow(d))
  fm <- lm(y ~ T + W, data = d)
  Vl <- sandwich_pm(fm, cluster = d$cluster)
  ge <- geeglm(y ~ T + W, id = cluster, data = d, corstr = "exchangeable")
  Vg <- vcov(ge)
  tl <- unname(coef(fm)[2:3] / sqrt(diag(Vl)[2:3]))
  tg <- unname(coef(ge)[2:3] / sqrt(diag(Vg)[2:3]))
  n <- nrow(d)
  p <- length(coef(fm))
  pt2 <- function(t, df) 2 * stats::pt(-abs(t), df)
  c(CR1_T_resid = pt2(tl[1], n - p), CR1_T_G1 = pt2(tl[1], G - 1), CR1_T_z = pt2(tl[1], Inf),
    CR1_W_resid = pt2(tl[2], n - p), CR1_W_G1 = pt2(tl[2], G - 1), CR1_W_z = pt2(tl[2], Inf),
    GEE_T_resid = pt2(tg[1], n - p), GEE_T_G1 = pt2(tg[1], G - 1), GEE_T_z = pt2(tg[1], Inf),
    GEE_W_resid = pt2(tg[2], n - p), GEE_W_G1 = pt2(tg[2], G - 1), GEE_W_z = pt2(tg[2], Inf))
}

## check once: the CR1 SE equals predictmeans' contrastmeans(vcov = ~ cluster)
set.seed(1)
d <- expand.grid(unit = seq_len(m), cluster = seq_len(6))
d$T <- factor(ifelse(d$cluster <= 3, "a", "b")); d$W <- factor(ifelse(d$unit %% 2 == 0, "u", "v"))
d$y <- rnorm(6)[d$cluster] + rnorm(nrow(d))
fm <- lm(y ~ T + W, data = d)
cm <- contrastmeans(fm, "T", ctrmatrix = rbind(c(1, -1)), vcov = ~ cluster)$contrasts
stopifnot(isTRUE(all.equal(cm$std.error, unname(sqrt(diag(sandwich_pm(fm, cluster = d$cluster)))[2]))))

set.seed(20261222)
res <- lapply(Gs, function(G) {
  seeds <- sample.int(.Machine$integer.max, R)
  p <- parallel::mclapply(seeds, function(s) { set.seed(s); one_set(G) }, mc.cores = cores)
  colMeans(do.call(rbind, p) < 0.05) * 100
})
tab <- do.call(rbind, res)
dir.create("dev/sim-cluster-df", showWarnings = FALSE)
lim <- 5 + c(-1, 1) * 2.58 * sqrt(0.05 * 0.95 / R) * 100
fmt <- function(x) ifelse(x < lim[1] | x > lim[2], sprintf("**%.1f**", x), sprintf("%.1f", x))
out <- c("# Results: sim-cluster-df (cluster-robust SEs with few clusters)", "",
         sprintf("Percent of true null hypotheses rejected at 5%%; %d data sets per row; a true 5%% lies in %.1f-%.1f%%.",
                 R, lim[1], lim[2]), "Clusters of 5 units, ICC 0.5. T: between-cluster treatment; W: within-cluster factor.", "")
for (fit in c("CR1", "GEE")) {
  out <- c(out, paste0("## ", if (fit == "CR1") "lm, vcov = ~ cluster (CR1)" else "geeglm, exchangeable (sandwich)"), "",
           "| clusters | T: n - p | T: G - 1 | T: z | W: n - p | W: G - 1 | W: z |", "|---|---|---|---|---|---|---|")
  cols <- paste(fit, rep(c("T", "W"), each = 3), c("resid", "G1", "z"), sep = "_")
  for (i in seq_along(Gs)) out <- c(out, paste0("| ", Gs[i], " | ", paste(fmt(tab[i, cols]), collapse = " | "), " |"))
  out <- c(out, "")
}
writeLines(out, "dev/sim-cluster-df/results.md")
cat(out, sep = "\n")

## glm cells (Rule 1 review 2026-12-22, finding 6): Poisson (log mean 0.5 + u) and binomial (logit 0 + u), cluster
## SD 0.7, glm(y ~ T + W) with vcov = ~ cluster (CR1); z (the glm default with a known dispersion), n - p, G - 1.
one_glm <- function(G, fam) {
  d <- expand.grid(unit = seq_len(m), cluster = seq_len(G))
  d$T <- factor(ifelse(d$cluster <= G / 2, "a", "b"))
  d$W <- factor(ifelse(d$unit %% 2 == 0, "u", "v"))
  eta <- rnorm(G, 0, 0.7)[d$cluster] + if (fam == "poisson") 0.5 else 0
  d$y <- if (fam == "poisson") rpois(nrow(d), exp(eta)) else rbinom(nrow(d), 1, plogis(eta))
  fm <- suppressWarnings(glm(y ~ T + W, family = fam, data = d))
  V <- sandwich_pm(fm, cluster = d$cluster)
  t <- unname(coef(fm)[2:3] / sqrt(diag(V)[2:3]))
  pt2 <- function(t, df) 2 * stats::pt(-abs(t), df)
  n <- nrow(d); p <- 3
  c(T_z = pt2(t[1], Inf), T_resid = pt2(t[1], n - p), T_G1 = pt2(t[1], G - 1),
    W_z = pt2(t[2], Inf), W_resid = pt2(t[2], n - p), W_G1 = pt2(t[2], G - 1))
}
for (fam in c("poisson", "binomial")) {
  set.seed(20261223)
  tg <- do.call(rbind, lapply(Gs, function(G) {
    seeds <- sample.int(.Machine$integer.max, R)
    p <- parallel::mclapply(seeds, function(s) { set.seed(s); one_glm(G, fam) }, mc.cores = cores)
    colMeans(do.call(rbind, p) < 0.05, na.rm = TRUE) * 100
  }))
  out <- c(out, paste0("## glm ", fam, ", vcov = ~ cluster (CR1), cluster SD 0.7"), "",
           "| clusters | T: z | T: n - p | T: G - 1 | W: z | W: n - p | W: G - 1 |", "|---|---|---|---|---|---|---|")
  for (i in seq_along(Gs)) out <- c(out, paste0("| ", Gs[i], " | ", paste(fmt(tg[i, ]), collapse = " | "), " |"))
  out <- c(out, "")
}
writeLines(out, "dev/sim-cluster-df/results.md")
cat(out, sep = "\n")
