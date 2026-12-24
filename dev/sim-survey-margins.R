## Coverage of predictive margins (weights = "rows") of svyglm fits: SEs from the coefficients only (the sample's
## covariate mix fixed), coefficients + design variance of the fitted values added without their covariance
## (survey::svypredmeans()), and the full linearization (one influence function, Korn and Graubard 1999).
## Target: the margin of the finite population (census fit, every population unit set to each level).
## Usage: Rscript dev/sim-survey-margins.R [nsim]; results in dev/sim-survey-margins/results.md
suppressMessages(library(survey))
nsim <- if (length(a <- commandArgs(TRUE))) as.integer(a[1]) else 1000
set.seed(20261222)
margins <- function(b, X0, X1, w, li) c(sum(w * li(X0 %*% b)), sum(w * li(X1 %*% b))) / sum(w)
one <- function(pop, ncl, fam, target) {
  cl <- sample(unique(pop$cl), ncl)
  s <- pop[pop$cl %in% cl, ]
  s$pw <- length(unique(pop$cl)) / ncl
  s$fpc <- length(unique(pop$cl))
  ds <- svydesign(id = ~cl, weights = ~pw, fpc = ~fpc, data = s)
  fm <- if (fam == "gaussian") gaussian() else quasibinomial()
  f <- svyglm(y ~ A + x, design = ds, family = fm)
  X <- model.matrix(f); X0 <- X; X0[, "AB"] <- 0; X1 <- X; X1[, "AB"] <- 1
  w <- weights(ds, "sampling"); b <- coef(f); li <- fm$linkinv; me <- fm$mu.eta
  mu <- margins(b, X0, X1, w, li)
  IFb <- (X * resid(f, "working") * f$weights) %*% stats::summary.glm(f)$cov.unscaled
  D <- cbind(colSums(w * me(drop(X0 %*% b)) * X0), colSums(w * me(drop(X1 %*% b)) * X1)) / sum(w)
  H <- cbind(w * (li(X0 %*% b) - mu[1]), w * (li(X1 %*% b) - mu[2])) / sum(w)
  V <- list(coef = t(D) %*% vcov(f) %*% D)
  V$nocross <- V$coef + svyrecvar(H, ds$cluster, ds$strata, ds$fpc)
  V$full <- svyrecvar(H + IFb %*% D, ds$cluster, ds$strata, ds$fpc)
  q <- qt(0.975, degf(ds))
  dd <- c(-1, 1)
  sapply(V, function(v) c(mean = mean(abs(mu - target) <= q * sqrt(diag(v))),
                          diff = abs(sum(dd * (mu - target))) <= q * sqrt(drop(dd %*% v %*% dd))))
}
res <- list()
for (fam in c("gaussian", "logit")) for (ncl in c(10, 30)) {
  # population: 300 clusters of 40; covariate and outcome both vary between clusters; A assigned within clusters
  # with a probability that depends on the cluster's covariate level (the mix differs by level)
  pop <- data.frame(cl = rep(1:300, each = 40))
  u <- rnorm(300); pop$x <- rnorm(nrow(pop), u[pop$cl], 1)
  pop$A <- factor(ifelse(runif(nrow(pop)) < plogis(0.8 * pop$x), "B", "A"))
  eta <- -0.3 + 0.6 * (pop$A == "B") + 0.8 * pop$x + rnorm(300, 0, 0.5)[pop$cl]
  pop$y <- if (fam == "gaussian") eta + rnorm(nrow(pop)) else rbinom(nrow(pop), 1, plogis(eta))
  fm <- if (fam == "gaussian") gaussian() else binomial()
  fp <- glm(y ~ A + x, data = pop, family = fm)
  Xp <- model.matrix(fp); Xp0 <- Xp; Xp0[, "AB"] <- 0; Xp1 <- Xp; Xp1[, "AB"] <- 1
  target <- margins(coef(fp), Xp0, Xp1, rep(1, nrow(pop)), fm$linkinv)
  r <- replicate(nsim, one(pop, ncl, fam, target))
  res[[paste(fam, ncl)]] <- apply(r, 1:2, mean)
  cat(fam, ncl, "clusters\n"); print(round(100 * res[[paste(fam, ncl)]], 1))
}
saveRDS(res, "dev/sim-survey-margins/results.rds")
