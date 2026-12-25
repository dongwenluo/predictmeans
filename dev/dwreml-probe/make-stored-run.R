## Stored runs for test-dwreml.R, test-dwreml-ranef.R and test-dwreml-fa.R: dwreml fits of simulated AR(1) repeated
## measures, the second with random subjects, and of a factor analytic model with two factors, with the evaluations
## predictmeans asks dwreml for, so the adapter's arithmetic is tested where dwreml is not installed (CRAN, CI). Run from the package root with predictmeans and dwreml installed:
##   Rscript --vanilla dev/dwreml-probe/make-stored-run.R [directory for the .rds files]
library(predictmeans)
to <- c(commandArgs(TRUE), "tests/testthat/_data")[1]
invisible(capture.output(dwreml::dwreml.options(trace = FALSE, maxit = 300, ll.tol = 1e-12, vp.tol = 1e-9, icntl4 = 0)))
real <- predictmeans:::pm_dw_eval

store <- function(m, d, use, file) {
  keep <- m[c("vparameters", "vparameters.type", "vparameters.con", "sigma2", "ai", "score", "converge",
              "coefficients", "G.param", "R.param", "call", "formulae")]
  keep$mf <- structure(as.data.frame(m$mf), Weights.col = attr(m$mf, "Weights.col"),
                       family = attr(m$mf, "family")[c("family", "link", "dispersion")])
  for (k in c("fixed", "random", "residual")) {
    if (!is.null(keep$formulae[[k]])) environment(keep$formulae[[k]]) <- globalenv()
  }
  class(keep) <- "dwreml"
  runs <- list()
  rec <- function(m, type = c("C", "score"), row_term = NULL, fixed = m$formulae$fixed, start = FALSE) {
    type <- match.arg(type)
    f <- real(m, type, row_term, fixed, start)
    out <- if (start) list(G.param = f$G.param, G = f$G) else if (type == "score") list(score = f$score) else
      list(vparameters = f$vparameters, sigma2 = f$sigma2, vcoeff = f$vcoeff["fixed"], snp = f$snp[c("C", "rhs")],
           coefficients = list(fixed = f$coefficients$fixed, random = f$coefficients$random * 0))
    if (start) out$G.param <- out$G.param["pmrow"]
    runs[[length(runs) + 1]] <<- list(what = paste(type, !is.null(row_term), start), par = m$vparameters, value = out)
    f
  }
  assignInNamespace("pm_dw_eval", rec, "predictmeans")
  use(keep)
  file <- file.path(to, file)
  saveRDS(list(fit = keep, runs = runs, data = d), file, version = 2, compress = "xz")
  cat(file, ":", length(runs), "evaluations;", file.size(file), "bytes\n")
}

set.seed(20261224)
d <- expand.grid(Time = factor(1:4), Subj = factor(1:10))
d$Group <- factor(rep(c("A", "B"), each = 4, length.out = 40))
V <- 0.6^abs(outer(1:4, 1:4, "-"))
d$y <- round(5 + (d$Group == "B") * as.integer(d$Time) / 3 + as.vector(t(chol(V)) %*% matrix(rnorm(40), 4)), 3)
d$y[c(6, 19, 32)] <- NA
invisible(capture.output(m <- dwreml::dwreml(y ~ Group * Time, residual = ~ Subj:ar1(Time), data = d)))
store(m, d, function(m) print(predictmeans(m, "Group:Time", adj = "none")$pairs[1:4, 1:6]), "dwreml-ar1.rds")

set.seed(20261225)
d <- expand.grid(Time = factor(1:6), Subj = factor(1:12))
d$Group <- factor(rep(c("A", "B"), each = 6, length.out = 72))
V <- 0.5^abs(outer(1:6, 1:6, "-"))
d$y <- round(5 + rnorm(12, 0, 1.5)[d$Subj] + as.vector(t(chol(V)) %*% matrix(rnorm(72), 6)), 3)
d$y[c(6, 19, 32)] <- NA
invisible(capture.output(m <- dwreml::dwreml(y ~ Group, random = ~ Subj, residual = ~ Subj:ar1(Time), data = d)))
store(m, d, function(m) {
  print(se_ranef(m, predict = TRUE))
  print(heritability(m, "Subj"))
}, "dwreml-ranef.rds")

set.seed(20261226)
d <- expand.grid(Rep = factor(1:2), Geno = factor(paste0("g", 1:12)), Site = factor(paste0("S", 1:5)))
L <- cbind(c(6, 4, 5, 7, 4), c(3, -3, 2, -2, 4))
g <- matrix(rnorm(24), 12) %*% t(L) + matrix(rnorm(60, 0, 2), 12)
d$y <- round(30 + g[cbind(as.integer(d$Geno), as.integer(d$Site))] + rnorm(120, 0, 3), 2)
d$y[c(7, 33, 34)] <- NA
invisible(capture.output(m <- dwreml::dwreml(y ~ Site, random = ~ rr(Site, 2):Geno + diag(Site):Geno,
                                             residual = ~ idv(units), data = d)))
store(m, d, function(m) print(pm_fa(m)), "dwreml-fa.rds")
