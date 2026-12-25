## The factor analytic example of vignettes/articles/other-classes.Rmd: its printed output and its two figures.
## Run from the package root (dwreml, agridat and predictmeans installed): Rscript --vanilla <this file> [figure folder]
library(predictmeans)
library(dwreml)
library(ggplot2)
options(width = 100)
to <- c(commandArgs(TRUE), "vignettes/articles/figures")[1]
invisible(capture.output(dwreml.options(trace = FALSE, icntl4 = 0)))
data(besag.met, package = "agridat")
d <- transform(besag.met, Row = factor(row), Col = factor(col))
d <- d[order(d$county, d$Row, d$Col), ]
fit <- dwreml(yield ~ county * rep, random = ~ rr(county, 2):gen + diag(county):gen,
              residual = ~ dsum(~ ar1v(Row):ar1(Col) | county), na.action = na.method(y = "include"), data = d)
for (i in 1:2) fit <- update(fit)                       # (from where it stopped, until the advice is silent)
fa <- pm_fa(fit)
print(fa, n = 5)
print(head(fa$effects, 3))
for (type in c("biplot", "pve")) {
  ggsave(file.path(to, paste0("dwreml-fa-", type, ".png")), autoplot(fa, type), width = 6.5, height = 4.8, dpi = 130)
}
