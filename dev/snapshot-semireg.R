# Snapshot of the semireg family (2.0 API): fits, methods, anova, varcomp,
# predictmeans, semipred, semiboundary. For refactors that must not change
# output (the semireg clean-up of 2026-11-29).
# Usage: Rscript --no-init-file dev/snapshot-semireg.R <library> <out.rds>
# then all.equal(readRDS(a), readRDS(b), tolerance = 0).
lib <- commandArgs(TRUE)[1]; out <- commandArgs(TRUE)[2]
suppressPackageStartupMessages(library(predictmeans, lib.loc = lib))
set.seed(1)
n <- 240
d <- data.frame(x = runif(n, 0, 3), z = runif(n, 0, 2), f = factor(rep(c("a", "b"), each = n / 2)),
                g = factor(rep(1:12, length.out = n)))
d$y <- sin(2 * d$x) + (d$f == "b") * d$x / 2 + d$z + rnorm(12)[d$g] * 0.3 + rnorm(n, sd = 0.3)
d$cnt <- rpois(n, exp(0.3 + sin(d$x) / 2))
d$r <- rbinom(n, 5, plogis(sin(d$x)))
d$h <- factor(rep(c("u", "v", "w"), length.out = n))
q <- function(e) tryCatch(suppressMessages(suppressWarnings(e)), error = function(e) paste("ERROR:", conditionMessage(e)))
fits <- list(
  gau = q(semireg(y ~ f + s(x, by = f) + s(z) + (1 | g), data = d)),
  os = q(semireg(y ~ s(x, bs = "os", k = 8) + z, data = d)),
  tps = q(semireg(y ~ s(x, z, bs = "ztps", k = 6), data = d)),
  t2 = q(semireg(y ~ t2(x, z, k = 4), data = d)),
  pois = q(semireg(cnt ~ f + s(x), data = d, family = poisson())),
  fh = q(semireg(y ~ f * h + s(x), data = d)),
  bin = q(semireg(cbind(r, 5 - r) ~ s(x) + (1 | g), data = d, family = binomial())),
  tmb = q(semireg_tmb(cnt ~ s(x, by = f, bs = "os", k = 6) + f, family = glmmTMB::nbinom2, ziformula = ~1, data = d)),
  tmbg = q(semireg_tmb(y ~ s(x) + z + (1 | g), data = d)))
summ <- function(m) if (is.character(m)) m else list(
  print = capture.output(print(m)), summary = capture.output(summary(m)),
  logLik = as.numeric(logLik(m)), fixef = q(coef(m)), vcov = q(as.matrix(vcov(m))),
  fitted = q(head(fitted(m), 20)), resid = q(head(residuals(m), 20)), tidy = q(as.data.frame(generics::tidy(m))),
  CovMat = q(as.matrix(m$CovMat)), u = q(unlist(m$u_lst)),
  anova = q({a <- anova(m); list(unclass(a), capture.output(print(a)))}), varcomp = q(as.data.frame(varcomp(m))))
R <- list(fits = lapply(fits, summ))
xs <- seq(0.2, 2.8, length.out = 7)
calls <- list(
  pm_gau = quote(predictmeans(fits$gau, "f")),
  pm_tukey = quote(predictmeans(fits$gau, "f", adj = "tukey")),
  pm_atvar = quote(predictmeans(fits$fh, "f:h", atvar = "f", adj = "bonferroni")),
  pm_mvt = quote(predictmeans(fits$fh, "f:h", adj = "mvt")),
  pm_pois = quote(predictmeans(fits$pois, "f")),
  pm_tmb = quote(predictmeans(fits$tmb, "f")),
  sp_one = quote(semipred(fits$os, covariate = "x", at = xs)),
  sp_grp = quote(semipred(fits$gau, "f", "x", at = xs)),
  sp_band = quote(semipred(fits$gau, "f", "x", at = xs, band = "simultaneous")),
  sp_contr = quote(semipred(fits$gau, "f", "x", at = xs, contr = c("b", "a"))),
  sp_deriv = quote(semipred(fits$gau, "f", "x", at = xs, deriv = 1)),
  sp_pois = quote(semipred(fits$pois, "f", "x", at = xs)),
  sp_pois_c = quote(semipred(fits$pois, "f", "x", at = xs, contr = c(2, 1), contr_scale = "response")),
  sp_bin = quote(semipred(fits$bin, covariate = "x", at = xs)),
  sp_surf = quote(semipred(fits$tps, covariate = c("x", "z"))),
  sp_t2 = quote(semipred(fits$t2, covariate = c("x", "z"))),
  sp_tmb = quote(semipred(fits$tmb, "f", "x", at = xs, contr = c("b", "a"))),
  sp_tmbg = quote(semipred(fits$tmbg, covariate = "x", at = xs)),
  bdry = quote(semiboundary(d$x, d$z)))
tab <- function(r) {
  if (is.character(r)) return(r)
  keep <- r[intersect(names(r), c("means", "pairs", "settings", "pred_df", "contrast", "test"))]
  list(tables = keep, attrs = attributes(r)[setdiff(names(attributes(r)), c("plot_data", "model", "class", "names"))],
       print = capture.output(print(r)))
}
R$calls <- lapply(calls, function(cl) { set.seed(2); tab(q(eval(cl))) })
saveRDS(R, out)
cat("snapshot:", length(R$fits), "fits,", length(R$calls), "calls;",
    sum(vapply(c(R$fits, R$calls), is.character, TRUE)), "errors\n")
