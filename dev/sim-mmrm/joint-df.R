## The level that the advice mmrm_few_subjects quotes (Hotelling's T^2 judged by F(q, nu), q at most the number of
## visits; pm_advice_mmrm_joint(), R/advice.R) against simulation: unstructured covariance, 4 visits, complete data.
##   Rscript --vanilla dev/sim-mmrm/joint-df.R <subjects> <arms>
suppressMessages(library(mmrm))
a <- as.integer(commandArgs(TRUE))
N <- a[1]; g <- a[2]; R <- 300; nv <- 4
C <- t(chol(25 * 0.6^abs(outer(1:nv, 1:nv, "-"))))
b <- expand.grid(vis = factor(1:nv), id = factor(1:N))
b$arm <- factor(letters[(as.integer(b$id) - 1) %% g + 1])
int <- grep(":", colnames(model.matrix(~ arm * vis, b)))
one <- function(s) {
  set.seed(s)
  b$y <- as.vector(C %*% matrix(rnorm(nv * N), nv))
  tryCatch(suppressMessages(suppressWarnings({
    m <- mmrm(y ~ arm * vis + us(vis | id), data = b)
    K <- diag(g * nv)
    c(df_md(m, K[-1, ])$p_val, df_md(m, K[int, ])$p_val)
  })), error = function(e) c(NA, NA))
}
r <- 100 * rowMeans(vapply(1:R, one, numeric(2)) < 0.05, na.rm = TRUE)
quoted <- function(q, nu = N - g) {
  q <- min(q, nv)
  round(100 * pf(qf(0.95, q, nu) * (nu - q + 1)/nu, q, nu - q + 1, lower.tail = FALSE), 1)
}
cat(sprintf("%d subjects, %d arms: all means equal (%d df) %.1f%%, quoted %.1f%%; interaction (%d df) %.1f%%, quoted %.1f%%\n",
            N, g, g * nv - 1, r[1], quoted(g * nv - 1), length(int), r[2], quoted(length(int))))
