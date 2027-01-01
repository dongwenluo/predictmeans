## Level (nominal 5%) of the joint F test of arm x visit by mmrm's df method and covariance of the coefficients, next to
## the level the advice mmrm_few_subjects quotes (R/advice.R). Complete data, us, 2 arms, 4 visits, no effect.
##   Rscript --vanilla dev/sim-mmrm/joint-methods.R <replicates> <cores> <out.csv>
suppressMessages({library(mmrm); library(parallel)})
a <- commandArgs(TRUE); R <- as.integer(a[1])
Sg <- outer(1:4, 1:4, function(i, j) .6^abs(i - j)); U <- chol(Sg)
L <- cbind(0, 0, 0, 0, 0, diag(3))
runs <- list(c("Satterthwaite", "Asymptotic"), c("Residual", "Asymptotic"), c("Between-Within", "Asymptotic"),
             c("Satterthwaite", "Empirical"), c("Satterthwaite", "Empirical-Jackknife"),
             c("Satterthwaite", "Empirical-Bias-Reduced"), c("Between-Within", "Empirical"))
out <- NULL
for (N in c(14, 20, 40)) {
  r <- do.call(rbind, mclapply(seq_len(R), function(s) {
    set.seed(1000 * N + s)
    d <- data.frame(id = gl(N, 4), arm = rep(factor(rep(c("a", "b"), length.out = N)), each = 4), vis = gl(4, 1, N * 4))
    d$y <- as.vector(t(matrix(rnorm(N * 4), N) %*% U))
    vapply(runs, function(k) tryCatch({
      m <- suppressMessages(mmrm(y ~ arm * vis + us(vis | id), d, method = k[1], vcov = k[2]))
      z <- df_md(m, L)
      c(z$p_val < 0.05, z$denom_df)
    }, error = function(e) c(NA, NA)), numeric(2))
  }, mc.cores = as.integer(a[2]), mc.preschedule = TRUE) |> lapply(as.vector))
  k <- seq(1, ncol(r), 2)
  out <- rbind(out, data.frame(subjects = N, method = vapply(runs, `[`, "", 1), vcov = vapply(runs, `[`, "", 2),
                               fits = colSums(!is.na(r[, k])), level = round(100 * colMeans(r[, k], na.rm = TRUE), 1),
                               df2 = round(apply(r[, k + 1], 2, median, na.rm = TRUE), 1)))
}
write.csv(out, a[3], row.names = FALSE)
print(out, row.names = FALSE)
