## Spatial models of vignettes/articles/spatial.Rmd on simulated data with a known truth: the Slate Hall layout (25
## varieties, 6 replicates, 10 x 15 plots), a smooth trend 0.8 sin(col/3) + 0.6 cos(row/2), an AR1 x AR1 plot
## effect (phi_row 0.84, phi_col 0.9, SD 0.7) and a nugget (SD 0.25); variety effects N(0, 0.6^2) drawn per data
## set. For each model: the RMSE of the 300 estimated variety differences against the truth, the root mean
## squared SED (the precision the model claims) and the coverage of the 95% limits of the differences.
##   Rscript dev/sim-spatial-models.R [nsim] [out.rds]
## Results (2026-11-30, 100 data sets, all fitted; error / root mean SED^2 / coverage, Monte Carlo SE of each
## coverage 0.003-0.004):
##   blocks 0.364 / 0.378 / 0.959; AR1 x AR1 + nugget (gls) 0.186 / 0.184 / 0.946;
##   pspline2d + (1|row) + (1|col) 0.198 / 0.196 / 0.946; pspline2d + AR1 x AR1 by propto() with the gls phi
##   0.188 / 0.182 / 0.941 (96 of 100 with a positive-definite Hessian; the other 4 give z tests).
##   (phi 0.6/0.4 before 2026-11-30: errors 0.46 / 0.32 / 0.36 / 0.32, coverages 0.936-0.955.)
suppressMessages(pkgload::load_all(".", quiet = TRUE)); library(nlme)
d0 <- read.csv(system.file("extdata", "slatehall.csv", package = "predictmeans"))
d0$variety <- factor(d0$variety); d0$rep <- factor(d0$replicates); d0$rowf <- factor(d0$fieldrow); d0$colf <- factor(d0$fieldcolumn)
d0$plot <- factor(seq_len(150)); d0$field <- factor(1)
ar1ar1 <- function(d, a, b) a^abs(outer(d$fieldrow, d$fieldrow, "-")) * b^abs(outer(d$fieldcolumn, d$fieldcolumn, "-"))
phi_true <- c(row = 0.84, col = 0.9)            # the AR1 x AR1 correlations of the simulated plot effect
C0 <- ar1ar1(d0, phi_true[["row"]], phi_true[["col"]]); R0 <- t(chol(C0))
one <- function(seed) {
  set.seed(seed); d <- d0
  eff <- setNames(rnorm(25, sd = 0.6), levels(d$variety))
  d$ysim <- 12 + eff[as.character(d$variety)] + 0.8 * sin(d$fieldcolumn / 3) + 0.6 * cos(d$fieldrow / 2) + 0.7 * drop(R0 %*% rnorm(150)) + rnorm(150, sd = 0.25)
  sc <- function(p) { pr <- p$pairs; tr <- eff[as.character(pr$level1)] - eff[as.character(pr$level2)]
    c(sq = mean((pr$estimate - tr)^2), sed2 = mean(pr$std.error^2), cover = mean(pr$conf.low <= tr & tr <= pr$conf.high)) }
  out <- list()
  out$blocks <- sc(predictmeans(lm(ysim ~ rep + variety, d), "variety"))
  fB <- tryCatch(gls(ysim ~ variety, d, correlation = corAR1xAR1(form = ~ fieldrow + fieldcolumn, nugget = TRUE)), error = function(e) NULL)
  if (!is.null(fB)) out$ar1ar1 <- sc(predictmeans(fB, "variety"))
  fP <- tryCatch(suppressMessages(semireg(ysim ~ variety + s(fieldcolumn, fieldrow, bs = "pspline2d", xt = list(nseg = c(6, 4))) + (1 | rowf) + (1 | colf), data = d)), error = function(e) NULL)
  if (!is.null(fP)) out$pspline2d <- sc(predictmeans(fP, "variety"))
  if (!is.null(fB)) { ph <- coef(fB$modelStruct$corStruct, unconstrained = FALSE); C <- ar1ar1(d, ph[["phi_row"]], ph[["phi_col"]]); dimnames(C) <- list(levels(d$plot), levels(d$plot))
    fS <- tryCatch(suppressWarnings(suppressMessages(semireg_tmb(ysim ~ variety + s(fieldcolumn, fieldrow, bs = "pspline2d", xt = list(nseg = c(6, 4))) + propto(0 + plot | field, C), data = d))), error = function(e) NULL)
    pS <- if (!is.null(fS)) tryCatch(predictmeans(fS, "variety"), error = function(e) NULL)
    if (!is.null(pS)) out$spline_ar1ar1 <- c(sc(pS), pdhess = isTRUE(fS$semer$sdr$pdHess)) }
  out
}
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 100L
out <- if (length(args) > 1) args[2] else file.path(tempdir(), "sim-spatial-models.rds")
r <- parallel::mclapply(seq_len(nsim), function(j) tryCatch(one(100 + j), error = function(e) NULL), mc.cores = max(1L, parallel::detectCores() - 1L))
saveRDS(r, out)
cat(sum(vapply(r, is.null, NA)), "data sets failed
")
for (mname in c("blocks", "ar1ar1", "pspline2d", "spline_ar1ar1")) {
  x <- do.call(rbind, lapply(r, function(z) z[[mname]]))
  if (is.null(x)) next
  ok <- is.finite(x[, "cover"])                     # (no df, so no limits, when the Hessian is not positive definite)
  cat(sprintf("%-14s n=%3d  RMSE of pair estimates %.3f  root mean SED^2 %.3f  coverage %.3f (MC SE %.3f; %d with limits)%s\n", mname,
              nrow(x), sqrt(mean(x[, "sq"])), sqrt(mean(x[, "sed2"])), mean(x[ok, "cover"]), stats::sd(x[ok, "cover"])/sqrt(sum(ok)), sum(ok),
              if ("pdhess" %in% colnames(x)) sprintf("; positive-definite Hessian in %d of %d fits", sum(x[, "pdhess"]), nrow(x)) else ""))
}
