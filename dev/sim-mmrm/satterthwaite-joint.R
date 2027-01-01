## Level (nominal 5%) of mmrm's tests with Satterthwaite df and with Kenward-Roger-Linear by the number of subjects:
## the joint F test of the interaction arm x visit and the t test of one arm difference (last visit). No arm effect,
## 15% missing values at the later visits. For the advice mmrm_few_subjects (R/advice.R).
##   Rscript --vanilla dev/sim-mmrm/satterthwaite-joint.R <cov> <visits> <replicates> <cores> <out.csv>
## satt-other.csv: the other structures (500 replicates, up to 20 or 30 subjects) and "us by arm", us(vis | arm/id).
suppressMessages({library(mmrm); library(parallel)})
a <- commandArgs(TRUE); cv <- a[1]; nv <- as.integer(a[2]); R <- as.integer(a[3])
V <- 25 * 0.6^abs(outer(1:nv, 1:nv, "-")); C <- t(chol(V))
res <- NULL
for (N in c(10, 14, 20, 30, 40, 60, 100)) {
  if (cv == "us" && N < nv + 4) next
  base <- expand.grid(vis = factor(1:nv), id = factor(seq_len(N)))
  base$arm <- factor(ifelse(as.integer(base$id) <= N/2, "A", "B"))
  f <- as.formula(paste0("y ~ arm * vis + ", cv, "(vis | id)"))
  one <- function(s) {
    set.seed(s)
    d <- base
    d$y <- as.vector(C %*% matrix(rnorm(nv * N), nv))
    d <- d[!(as.integer(d$vis) > nv/2 & runif(nrow(d)) < 0.15), ]
    tryCatch(suppressMessages(suppressWarnings({
      m <- mmrm(f, data = d)
      k <- mmrm(f, data = d, method = "Kenward-Roger", vcov = "Kenward-Roger-Linear")
      K <- diag(2 * nv)[(nv + 2):(2 * nv), ]
      l <- replace(numeric(2 * nv), c(2, 2 * nv), 1)
      c(df_md(m, K)$p_val, df_md(k, K)$p_val, df_1d(m, l)$p_val, df_1d(k, l)$p_val)
    })), error = function(e) rep(NA_real_, 4))
  }
  r <- do.call(rbind, mclapply(N * 1e4 + seq_len(R), one, mc.cores = as.integer(a[4])))
  r <- r[!is.na(r[, 1]), , drop = FALSE]
  p <- round(100 * colMeans(r <= 0.05), 1)
  res <- rbind(res, data.frame(cov = cv, visits = nv, n_subjects = N, fits = nrow(r), satt_joint = p[1], kr_joint = p[2],
                               satt_t = p[3], kr_t = p[4], row.names = NULL))
  write.csv(res, a[5], row.names = FALSE)
}
print(res)
