# Coverage of 95% limits of BLUPs, the variance parameters taken as known (SAS's Std Err Pred, normal limits) or
# allowed for (se_ranef(vcov_adjust = TRUE), t limits), in a balanced one-way design where all is in closed form:
# a groups, n plots each, y_ij = mu + u_i + e_ij. With l = s2e + n s2u: B = 1 - s2e/l, u_i = B (ybar_i - ybar),
# var = s2u (1 - B (a - 1)/a), g_i = (ybar_i - ybar)^2 (1 - B)^2 (2/(a - 1) + 2/(a (n - 1))), mse = var + 2 g_i;
# df = 2 mse^2/Var(var). Trials with s2u estimated as 0 are left out (their effects are 0 with SE 0).
sim <- function(a, n, s2u, s2e = 1, R = 40000, seed = 1) {
  set.seed(seed)
  u <- matrix(rnorm(a * R, 0, sqrt(s2u)), R)
  yb <- u + matrix(rnorm(a * R, 0, sqrt(s2e/n)), R)
  mse <- s2e * rchisq(R, a * (n - 1))/(a * (n - 1))
  dev <- yb - rowMeans(yb)
  l <- n * rowSums(dev^2)/(a - 1)
  ok <- l > mse
  e <- mse[ok]
  l <- l[ok]
  dev <- dev[ok, ]
  s <- (l - e)/n
  B <- 1 - e/l
  hat <- B * dev
  var <- s * (1 - B * (a - 1)/a)
  vl <- 2 * l^2/(a - 1)
  ve <- 2 * e^2/(a * (n - 1))
  # var = f(l, e) = (l - e)/n * (1 - (1 - e/l)(a - 1)/a)
  k <- (a - 1)/a
  dl <- (1 - B * k)/n - s * k * e/l^2
  de <- -(1 - B * k)/n + s * k/l
  g <- dev^2 * (1 - B)^2 * (2/(a - 1) + 2/(a * (n - 1)))
  m <- var + 2 * g
  df <- pmax(2 * m^2/(dl^2 * vl + de^2 * ve), 1)
  err <- abs(hat - u[ok, ])
  c(a = a, n = n, s2u = s2u, zero = mean(!ok), known = mean(err <= qnorm(0.975) * sqrt(var)),
    adjusted = mean(err <= qt(0.975, df) * sqrt(m)), normal.adj = mean(err <= qnorm(0.975) * sqrt(m)),
    width = mean(qt(0.975, df) * sqrt(m))/mean(qnorm(0.975) * sqrt(var)))
}
if (!interactive()) {
  r <- do.call(rbind, lapply(list(c(4, 4, 1), c(6, 4, 0.5), c(6, 4, 2), c(10, 3, 0.5), c(10, 3, 2), c(20, 3, 0.5),
                                  c(20, 3, 2), c(40, 2, 0.5), c(40, 2, 2)), function(z) sim(z[1], z[2], z[3])))
  print(round(r, 3))
}

# The same by dwreml and se_ranef() itself in a small spatial trial: 5 rows x 6 columns, 10 genotypes in 3 plots, AR(1) x
# AR(1) errors. spatial(1:400): coverage 91.0% (known), 95.2% (vcov_adjust = TRUE), standard errors 0.6 and 0.5; fits
# that did not converge (1 of 12) and those with a genetic variance of 0 are left out.
spatial <- function(seeds) {
  library(predictmeans)
  utils::capture.output(dwreml::dwreml.options(trace = FALSE, icntl4 = 0, maxit = 60))
  U <- function(r, n) t(chol(r^abs(outer(1:n, 1:n, "-"))))
  one <- function(seed) {
    set.seed(seed)
    d <- expand.grid(Col = factor(1:6), Row = factor(1:5))
    g <- rnorm(10)
    i <- sample(rep(1:10, 3))
    d$Geno <- factor(i)
    d$y <- 10 + g[i] + as.vector(U(0.5, 6) %*% matrix(rnorm(30), 6) %*% t(U(0.6, 5)))
    m <- NULL
    utils::capture.output(m <- tryCatch(suppressWarnings(dwreml::dwreml(
      y ~ 1, random = ~ Geno, residual = ~ ar1(Row):ar1(Col), data = d)), error = function(e) NULL))
    if (is.null(m) || !isTRUE(m$converge[[1]] == 1)) return(c(NA, NA))
    r <- tryCatch(suppressMessages(list(se_ranef(m, vcov_adjust = FALSE), se_ranef(m))), error = function(e) NULL)
    if (is.null(r) || r[[1]]$std.error[1] == 0) return(c(NA, NA))
    vapply(r, function(z) mean(z$conf.low <= g[as.integer(z$level)] & g[as.integer(z$level)] <= z$conf.high), 1)
  }
  o <- t(vapply(seeds, one, c(known = 0, adjusted = 0)))
  c(colMeans(o, na.rm = TRUE), fits = sum(!is.na(o[, 1])))
}
