## Stored run for tests/testthat/test-dwreml.R: a dwreml fit of simulated AR(1) repeated measures and the evaluations
## predictmeans asks dwreml for, so the adapter's arithmetic is tested where dwreml is not installed (CRAN, CI).
## Run from the package root with predictmeans and dwreml installed:
##   Rscript --vanilla dev/dwreml-probe/make-stored-run.R
library(predictmeans)
set.seed(20261224)
d <- expand.grid(Time = factor(1:4), Subj = factor(1:10))
d$Group <- factor(rep(c("A", "B"), each = 4, length.out = 40))
V <- 0.6^abs(outer(1:4, 1:4, "-"))
d$y <- round(5 + (d$Group == "B") * as.integer(d$Time) / 3 + as.vector(t(chol(V)) %*% matrix(rnorm(40), 4)), 3)
d$y[c(6, 19, 32)] <- NA
invisible(capture.output(dwreml::dwreml.options(trace = FALSE, maxit = 300, ll.tol = 1e-12, vp.tol = 1e-9, icntl4 = 0)))
invisible(capture.output(m <- dwreml::dwreml(y ~ Group * Time, residual = ~ Subj:ar1(Time), data = d)))
keep <- m[c("vparameters", "vparameters.type", "vparameters.con", "sigma2", "ai", "score", "converge",
            "coefficients", "G.param", "R.param", "call", "formulae")]
keep$mf <- structure(as.data.frame(m$mf), Weights.col = attr(m$mf, "Weights.col"),
                     family = attr(m$mf, "family")[c("family", "link", "dispersion")])
for (k in c("fixed", "random", "residual")) {
  if (!is.null(keep$formulae[[k]])) environment(keep$formulae[[k]]) <- globalenv()
}
class(keep) <- "dwreml"
real <- predictmeans:::pm_dw_eval
runs <- list()
rec <- function(m, type = c("C", "score"), row_term = NULL, fixed = m$formulae$fixed, start = FALSE) {
  type <- match.arg(type)
  f <- real(m, type, row_term, fixed, start)
  out <- if (start) list(G.param = f$G.param, G = f$G) else if (type == "score") list(score = f$score) else
    list(vparameters = f$vparameters, sigma2 = f$sigma2, vcoeff = f$vcoeff["fixed"], snp = f$snp[c("C", "rhs")],
         coefficients = list(fixed = f$coefficients$fixed, random = f$coefficients$random * 0))
  runs[[length(runs) + 1]] <<- list(what = paste(type, !is.null(row_term), start), par = m$vparameters, value = out)
  f
}
assignInNamespace("pm_dw_eval", rec, "predictmeans")
p <- predictmeans(keep, "Group:Time", adj = "none")
saveRDS(list(fit = keep, runs = runs, data = d), "tests/testthat/_data/dwreml-ar1.rds", version = 2, compress = "xz")
cat(length(runs), "evaluations;", file.size("tests/testthat/_data/dwreml-ar1.rds"), "bytes\n")
print(p$pairs[1:4, 1:6])
