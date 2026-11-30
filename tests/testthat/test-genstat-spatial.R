## Genstat 24 run of dev/genstat/spatial-slatehall.gen (2026-11-30, output
## dev/genstat/genstat-results-2026-11-30-spatial-slatehall.txt): the spatial models of the article
## "Spatial analysis of a field trial", section 3, on a common fixed part. Genstat's deviance is -2 log L
## (REML, INCLUDE=pi) and its SEDs are unadjusted (vcov_adjust = FALSE). Thin-plate fits differ by design
## (mgcv's rank-30 basis against Genstat's full THINPLATE); B2 (AR1 x AR1 with the blocks) by 0.22, as Genstat
## lets the variance of columns within replicates go negative (-0.062) where lme keeps it at 0.
test_that("spatial models of Slate Hall = Genstat (deviance, mean SED of the 300 variety differences)", {
  skip_on_cran()
  d <- read.csv(system.file("extdata", "slatehall.csv", package = "predictmeans"))
  d$variety <- factor(d$variety)
  d$rep <- factor(d$replicates)
  d$reprow <- interaction(d$rep, factor(d$fieldrow), drop = TRUE)
  d$repcol <- interaction(d$rep, factor(d$fieldcolumn), drop = TRUE)
  q <- function(e) suppressWarnings(suppressMessages(e))
  fx <- function(b) paste("yield ~ variety +", if (b) "rep +", "fieldrow * fieldcolumn")
  re <- "+ (1 | reprow) + (1 | repcol)"
  fits <- list(
    B1 = q(lme4::lmer(as.formula(paste(fx(TRUE), re)), data = d)),
    B3 = q(semireg(as.formula(paste(fx(TRUE), '+ s(fieldcolumn, fieldrow, bs = "pspline2d", xt = list(center = FALSE))',
                                    re)), data = d)),
    B4 = q(semireg(as.formula(paste(fx(TRUE), '+ s(fieldcolumn, fieldrow, bs = "lvis")', re)), data = d)),
    N2 = q(nlme::gls(as.formula(fx(FALSE)), data = d,
                     correlation = corAR1xAR1(form = ~ fieldrow + fieldcolumn, nugget = TRUE))),
    N4 = q(semireg(as.formula(paste(fx(FALSE), '+ s(fieldcolumn, fieldrow, bs = "lvis")')), data = d)))
  genstat <- list(B1 = c(485.39, 0.6249), B3 = c(460.96, 0.5951), B4 = c(459.13, 0.5898),
                  N2 = c(479.52, 0.6043), N4 = c(477.89, 0.6022))
  for (nm in names(fits)) {
    f <- fits[[nm]]
    dev <- -2 * as.numeric(stats::logLik(if (inherits(f, "semireg")) f$semer else f))
    sed <- mean(q(predictmeans(f, "variety", vcov_adjust = FALSE))$pairs$std.error)
    expect_equal(dev, genstat[[nm]][1], tolerance = 1e-4, label = paste(nm, "deviance"))
    expect_equal(sed, genstat[[nm]][2], tolerance = 0.02, label = paste(nm, "mean SED"))
  }
})
