## Level of the resampling tests of mmrm fits (R/mmrm-parts.R): the interaction arm x visit (3 df) and one arm
## difference (1 df), no arm effect, a strong visit effect, missing visits. Nominal level 5%.
##   Rscript --vanilla dev/sim-mmrm/resampling-level.R <scenario 1-3> <replicates> <cores> <out.csv>
## Columns: satt, kr = mmrm's joint F with Satterthwaite df and with Kenward-Roger-Linear; wald = chi-square;
## boot = bootmodels() (responses from the intercept-only null fit); boot_v = the same with the covariance of the full
## fit; fl = permmodels() default (Freedman-Lane with refits); fl_fix = refit = FALSE; raw = method "raw".
suppressMessages({library(predictmeans); library(mmrm); library(parallel)})
a <- commandArgs(TRUE); sc <- as.integer(a[1]); R <- as.integer(a[2]); nc <- as.integer(a[3])
S <- list(list(N = 14, cov = "us", miss = 0.15, rho = 0.6, sd = rep(5, 4)),
          list(N = 24, cov = "us", miss = 0.30, rho = 0.7, sd = c(3, 4, 6, 9)),
          list(N = 10, cov = "ar1", miss = 0.15, rho = 0.7, sd = rep(5, 4)))[[sc]]
P <- asNamespace("predictmeans"); B <- 99
V <- outer(S$sd, S$sd) * S$rho^abs(outer(1:4, 1:4, "-")); C <- t(chol(V))
base <- expand.grid(vis = factor(1:4), id = factor(seq_len(S$N)))
base$arm <- factor(ifelse(as.integer(base$id) <= S$N/2, "A", "B"))
f <- as.formula(paste0("y ~ arm * vis + ", S$cov, "(vis | id)"))
one <- function(s) {
  set.seed(s)
  d <- base
  d$y <- 10 * as.integer(d$vis) + as.vector(C %*% matrix(rnorm(4 * S$N), 4))
  d <- d[!(d$vis %in% c("3", "4") & runif(nrow(d)) < S$miss), ]
  tryCatch(suppressMessages(suppressWarnings({
    m <- mmrm(f, data = d)
    k <- mmrm(f, data = d, method = "Kenward-Roger", vcov = "Kenward-Roger-Linear")
    X <- m$tmb_data$x_matrix
    K <- diag(8)[6:8, ]
    wald <- function(r) P$pm_wald_quad(K, r$beta_est, r$beta_vcov)
    w <- wald(m)
    p_of <- function(v) { v <- v[!is.na(v)]; (1 + sum(v >= w - 1e-9))/(1 + length(v)) }
    sim <- function(null_fit) {
      W <- P$pm_mm_whiten(null_fit)
      vapply(seq_len(B), function(i) tryCatch(wald(P$pm_mm_refit(m, y = W$mult(rnorm(nrow(X))))),
                                              error = function(e) NA_real_), 0)
    }
    m0 <- P$pm_mm_refit(m, X = matrix(1, nrow(X), 1))
    fl <- P$pm_perm_fl_refit(m, B, "III", FALSE, s, NULL, 1, only = "arm:vis")
    fx <- permmodels(m, nperm = B, type = "III", seed = s, refit = FALSE)
    rw <- permmodels(m, nperm = B, type = "III", seed = s, method = "raw")
    c(wald = pchisq(w, 3, lower.tail = FALSE), satt = df_md(m, K)$p_val, kr = df_md(k, K)$p_val, boot = p_of(sim(m0)),
      boot_v = p_of(sim(m)), fl = fl$ANOVA["arm:vis", "Perm_p_value"], fl_fix = fx$ANOVA["arm:vis", "Perm_p_value"],
      raw = rw$ANOVA["arm:vis", "Perm_p_value"])
  })), error = function(e) rep(NA_real_, 8))
}
r <- do.call(rbind, mclapply(sc * 1e5 + seq_len(R), one, mc.cores = nc))
r <- r[!is.na(r[, 1]), , drop = FALSE]
out <- data.frame(scenario = sc, n_subjects = S$N, cov = S$cov, missing = S$miss, fits = nrow(r),
                  t(round(100 * colMeans(r <= 0.05 + 1e-9), 1)))
write.csv(out, a[4], row.names = FALSE); print(out)
