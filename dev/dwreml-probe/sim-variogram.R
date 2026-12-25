# How far the residual variogram of the right model strays from 1 by chance: Slate Hall (150 plots, 10 rows x 15
# columns) simulated from its fitted AR1 x AR1 + plot error model, refitted, and residvariogram() along rows and
# columns. Run: Rscript dev/dwreml-probe/sim-variogram.R [seed] [seconds]. Four seeds of 60 s (2026-12-25, 585 data
# sets): 95% of the values at lags 1 to 5 (rows) and 1 to 7 (columns) within about 0.76 to 1.23.
a <- commandArgs(TRUE)
seed <- if (length(a)) as.integer(a[1]) else 1L
secs <- if (length(a) > 1) as.numeric(a[2]) else 60
suppressMessages({library(predictmeans); library(dwreml)})
invisible(capture.output(dwreml.options(trace = FALSE, maxit = 200)))
data(shf, package = "dwreml")
shf <- shf[order(shf$Row, shf$Column), ]
fit <- function(d) {
  invisible(capture.output({
    f <- suppressWarnings(dwreml(yield ~ Rep + Variety, random = ~ units, residual = ~ ar1(Row):ar1(Column), data = d))
    for (i in 1:5) if (!all(f$converge)) f <- suppressWarnings(update(f))
  }))
  f
}
r <- as.integer(shf$Row)
k <- as.integer(shf$Column)
n <- nrow(shf)
V <- 57752 * 0.7084^abs(outer(r, r, "-")) * 0.8762^abs(outer(k, k, "-")) + 4836 * diag(n)  # (the article's fit)
L <- t(chol(V))
set.seed(100 + seed)
t0 <- Sys.time()
out <- list()
while (as.numeric(difftime(Sys.time(), t0, units = "secs")) < secs) {
  shf$yield <- as.vector(1000 + L %*% rnorm(n))
  f <- try(fit(shf), silent = TRUE)
  if (inherits(f, "try-error")) next
  v <- as.data.frame(residvariogram(f, row = "Row", col = "Column", data = shf, plot = FALSE))
  out[[length(out) + 1]] <- c(v$gamma[v$lag_col == 0 & v$lag_row %in% 1:5],
                                v$gamma[v$lag_row == 0 & v$lag_col %in% 1:7])
}
g <- do.call(rbind, out)
cat(nrow(g), "data sets\n")
print(round(apply(g, 2, stats::quantile, c(0.025, 0.5, 0.975)), 2))
