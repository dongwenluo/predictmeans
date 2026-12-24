## Coverage of 95% limits in a multi-site trial fitted by dwreml: 4 sites, each with its own AR1 x AR1 field and variance
## (dsum) and random blocks (site:block), 6 treatments. Kenward-Roger (first order, the default of predictmeans),
## Satterthwaite (unadjusted SEs) and residual df (unadjusted SEs, as a plain t table on the number of plots would do).
## One run:    Rscript --vanilla sim-multisite.R <blocks per site> <seed> <seconds> <folder>
## The table:  Rscript --vanilla sim-multisite.R sum <folder>
a <- commandArgs(TRUE)
methods <- c("Kenward-Roger", "Satterthwaite", "residual")
if (a[1] == "sum") {
  f <- list.files(a[2], pattern = "^ms_.*rds$", full.names = TRUE)
  key <- sub("^ms_([0-9]+)_.*", "\\1", basename(f))
  for (k in unique(key)) {
    x <- lapply(f[key == k], readRDS)
    r <- do.call(rbind, lapply(x, `[[`, "r"))
    st <- do.call(rbind, lapply(x, `[[`, "status"))
    cat("\n", k, "blocks per site:", nrow(st), "data sets,", length(unique(r$id)), "used;",
        "block variance at 0 in", round(100 * mean(st$zero[st$ok]), 1), "%\n")
    print(table(st$why))
    for (tm in unique(r$term)) for (m in methods) {
      z <- r[r$term == tm & r$method == m, ]
      ci <- tapply(z$cover, z$id, mean)                    # (by data set: its pairs are correlated)
      cat(sprintf("%-9s %-14s SE ratio %.3f  coverage %.1f (MC SE %.1f)  mean df %.1f\n", tm, m,
                  sqrt(mean(z$se^2)/mean(z$err^2)), 100 * mean(ci), 100 * sd(ci)/sqrt(length(ci)), mean(z$df)))
    }
  }
  quit("no")
}
suppressMessages(library(predictmeans))
nb <- as.integer(a[1])
seed <- as.integer(a[2])
secs <- as.numeric(a[3])
set.seed(1000 * nb + seed)
q <- function(e) {
  utils::capture.output(r <- suppressMessages(suppressWarnings(e)))
  r
}
q(dwreml::dwreml.options(trace = FALSE, icntl4 = 0, maxit = 60))
sd_e <- c(1.5, 2.5, 4, 6)
rho <- c(0.6, 0.3, 0.7, 0.2)
sd_b <- 2
trt <- paste0("T", 1:6)
nr <- 3 * nb
nc <- 8
ar <- function(r, n) r^abs(outer(1:n, 1:n, "-"))
L <- lapply(1:4, function(s) sd_e[s] * t(chol(kronecker(ar(rho[s], nr), ar(rho[s], nc)))))
one <- function() {
  d <- do.call(rbind, lapply(1:4, function(s) {
    g <- expand.grid(Col = factor(1:nc), Row = factor(1:nr))
    g$site <- factor(paste0("S", s), levels = paste0("S", 1:4))
    g$block <- factor((as.integer(g$Row) - 1) %/% 3 + 1)
    g$Trt <- factor(unlist(lapply(1:nb, function(b) sample(rep(trt, 4)))), levels = trt)
    g$y <- 50 + sd_b * rnorm(nb)[g$block] + drop(L[[s]] %*% rnorm(nr * nc))        # (no true differences)
    g
  }))
  assign("d", d, globalenv())
  m <- tryCatch(q(dwreml::dwreml(y ~ site * Trt, random = ~ site:block, data = d,
                                 residual = ~ dsum(~ ar1(Row):ar1(Col) | site))), error = function(e) NULL)
  if (is.null(m) || !isTRUE(m$converge[[1]] == 1)) return(list(why = "not converged"))
  zero <- m$vparameters[["site:block"]] < 1e-4 * max(m$vparameters)
  r <- NULL
  for (me in methods) for (tm in c("site", "Trt", "site:Trt")) {
    p <- tryCatch(q(predictmeans(m, tm, adj = "none", df_method = me)), error = function(e) NULL)
    if (is.null(p)) return(list(why = "predictmeans stopped"))
    if (me == "Kenward-Roger" && !startsWith(p$settings$df_method, "K")) return(list(why = p$settings$df_method))
    z <- p$pairs
    r <- rbind(r, data.frame(term = tm, method = me, err = z$estimate, se = z$std.error, df = z$df,
                             cover = z$conf.low <= 0 & z$conf.high >= 0))
  }
  list(why = "used", r = r, zero = zero)
}
t0 <- proc.time()[[3]]
res <- list()
while (proc.time()[[3]] - t0 < secs) res[[length(res) + 1]] <- one()
ok <- vapply(res, function(x) x$why == "used", NA)
r <- do.call(rbind, lapply(which(ok), function(i) cbind(id = paste(seed, i), res[[i]]$r)))
status <- data.frame(ok = ok, why = vapply(res, `[[`, "", "why"), zero = vapply(res, function(x) isTRUE(x$zero), NA))
saveRDS(list(r = r, status = status), file.path(a[4], sprintf("ms_%d_%d.rds", nb, seed)))
