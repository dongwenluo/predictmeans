## How often pm_check() flags an outlier among counts and proportions when there is none (pm_resid_tail(), R/residplot.R),
## and when one is planted. Should be about 1% or less. Rscript dev/sim-classes-3/outlier-flag.R [nsim [case]]
suppressMessages(library(predictmeans))
nsim <- as.integer(c(commandArgs(TRUE), 1000)[1])
flag <- function(m) {
  # (the columns of pm_resid_data() that are used; glmmPQL: its fitted() are on the log scale)
  d <- if (inherits(m, "glmmPQL")) pm_resid_data(m) else
    data.frame(observed = as.vector(m$y), fitted = as.vector(stats::fitted(m)), resid = as.vector(pm_std_resid(m)))
  p <- pm_resid_tail(m, d)
  c(tail = 1 - (1 - min(p))^nrow(d) < 0.01,
    normal = 1 - (1 - 2 * pnorm(-max(abs(d$resid))))^nrow(d) < 0.01)           # (the rule for normal residuals)
}
environment(flag) <- asNamespace("predictmeans")                               # (internal methods)
sim <- function(n, mu, kind, plant) {
  g <- gl(4, 1, n); x <- rnorm(n); k <- gl(n / 10, 10)
  eta <- log(mu) + c(0, 0.5, -0.5, 1)[g] + 0.3 * x
  if (kind == "binomial") {
    p <- plogis(eta - log(mu) + qlogis(mu))
    y <- rbinom(n, 10, rbeta(n, p * 5, (1 - p) * 5))
    if (plant) y[which.min(p)] <- 10
    m <- suppressWarnings(glm(cbind(y, 10 - y) ~ g + x, quasibinomial))
  } else if (kind == "gee") {
    y <- rpois(n, exp(eta + rnorm(n / 10, 0, 0.5)[k]))
    if (plant) y[1] <- ceiling(10 * mu + 20)
    # (a group of zeros: geeglm() runs without end)
    if (any(tapply(y, g, sum) == 0)) return(c(tail = NA, normal = NA))
    m <- geepack::geeglm(y ~ g + x, family = poisson, id = k, data = data.frame(y, g, x, k))
  } else {
    y <- if (kind == "poisson") rpois(n, exp(eta)) else rnbinom(n, mu = exp(eta), size = 2)
    if (plant) y[1] <- ceiling(10 * mu + 20)
    m <- suppressWarnings(glm(y ~ g + x, quasipoisson))
  }
  flag(m)
}
# Rare counts: a few events in all (one event among zeros is nearly the whole Pearson sum)
rare <- function(n, mu, kind, plant) {
  x <- rnorm(n); k <- gl(n / 5, 5)
  y <- rpois(n, mu)
  if (plant) y[1] <- 15
  if (sum(y) == 0) return(c(tail = NA, normal = NA))
  d <- data.frame(y, x, k)
  m <- tryCatch(suppressWarnings(switch(kind, rare_qp = glm(y ~ x, quasipoisson, d),
                                        rare_gee = geepack::geeglm(y ~ x, family = poisson, id = k, data = d),
                                        rare_pql = MASS::glmmPQL(y ~ x, ~ 1 | k, poisson, d, verbose = FALSE))),
                error = function(e) NULL)
  if (is.null(m)) return(c(tail = NA, normal = NA))
  flag(m)
}
cases <- rbind(expand.grid(kind = c("poisson", "negbin", "gee"), mu = c(0.2, 1, 10), n = c(40, 200), stringsAsFactors = FALSE),
               expand.grid(kind = "binomial", mu = c(0.05, 0.5), n = c(40, 200), stringsAsFactors = FALSE),
               data.frame(kind = c("rare_gee", "rare_gee", "rare_qp", "rare_qp", "rare_pql", "rare_pql"),
                          mu = c(0.03, 0.1, 0.005, 0.002, 0.02, 0.05), n = c(100, 80, 400, 1000, 80, 80)))
one <- function(i) {
  set.seed(i)
  sim <- if (grepl("^rare", cases$kind[i])) rare else sim
  a <- rowMeans(replicate(nsim, sim(cases$n[i], cases$mu[i], cases$kind[i], FALSE)), na.rm = TRUE)
  b <- rowMeans(replicate(ceiling(nsim / 5), sim(cases$n[i], cases$mu[i], cases$kind[i], TRUE)), na.rm = TRUE)
  sprintf("%-9s mean %5.3g n %3d | none: tail %5.1f%%, normal rule %5.1f%% | planted: tail %5.1f%%\n", cases$kind[i],
              cases$mu[i], cases$n[i], 100 * a[[1]], 100 * a[[2]], 100 * b[[1]])
}
# geeglm() runs without end on some data sets, so each case is a process of its own with a time limit:
#   seq 28 | xargs -P 4 -I{} timeout 100 Rscript dev/sim-classes-3/outlier-flag.R 300 {}
i <- as.integer(commandArgs(TRUE)[2])
cat(unlist(lapply(if (is.na(i)) seq_len(nrow(cases)) else i, one)), sep = "")
