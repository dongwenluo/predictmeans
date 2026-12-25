## Random data sets, dwreml's default stopping rule or maxit = 60. Used after every change of R/adapter-dwreml.R.
##  lmer:       y ~ trt with random bl + Row + Col, variances often 0: estimates, SEs, df, R2, anova() (F and df) and
##              normalized residuals against lmer()
##  structures: us, corgh, corv, rr + diag, AR1 x AR1 by site: does predictmeans refuse a good fit, and how far do the
##              coefficients' variances the fit stores lag behind an evaluation at its parameters? se_ranef() against
##              the effects (in SEs) and prediction error SEs the fit stores (which lag in the same way); the plot errors
##              of residplot() against the stored residuals (in SDs); anova() and pm_check() run
## Rscript --vanilla random-fits.R <lmer|structures> <first seed> <step> <seconds>   (prints a summary)
a <- commandArgs(TRUE)
s <- as.integer(a[2])
step <- as.integer(a[3])
secs <- as.numeric(a[4])
suppressMessages(library(predictmeans))
q <- function(e) {
  utils::capture.output(r <- suppressWarnings(suppressMessages(try(e, silent = TRUE))))
  r
}
bad <- function(x) inherits(x, "try-error")
dw <- dwreml::dwreml
if (s %% 2) invisible(q(dwreml::dwreml.options(maxit = 60)))
invisible(q(dwreml::dwreml.options(trace = FALSE, icntl4 = 0)))
resid_of <- function(m) pm_resid_data(m)
environment(resid_of) <- asNamespace("predictmeans")
pairs_of <- function(m) q(as.data.frame(predictmeans(m, "trt", adj = "none")$pairs))
one_lmer <- function(s) {
  set.seed(7000 + s)
  g <- expand.grid(Col = factor(1:6), Row = factor(1:8))
  g$trt <- factor(sample(rep(1:8, 6)))
  g$bl <- factor((as.integer(g$Row) - 1) %/% 2)
  k <- sample(c(0, 0, 0.3, 0.6), 3)
  g$y <- rnorm(48) + rnorm(4)[g$bl] * k[1] + rnorm(8)[g$Row] * k[2] + rnorm(6)[g$Col] * k[3]
  if (s %% 3 == 0) g$y[sample(48, 3)] <- NA
  m <- q(dw(y ~ trt, random = ~ bl + Row + Col, data = g))
  l <- q(lme4::lmer(y ~ trt + (1 | bl) + (1 | Row) + (1 | Col), g,
                    control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-9))))
  if (bad(m) || bad(l)) {
    return(data.frame(s, model = "lmer", result = "no fit", con = NA, est = NA, se = NA, df = NA, r2 = NA, F = NA, res = NA))
  }
  p <- pairs_of(m)
  r <- pairs_of(l)
  if (bad(p)) {
    return(data.frame(s, model = "lmer", result = substr(p[1], 1, 100), con = NA, est = NA, se = NA, df = NA, r2 = NA,
                      F = NA, res = NA))
  }
  r2 <- unclass(R2_model(m))
  v <- as.matrix(as.data.frame(anova(m, advice = FALSE))[c("F", "Df.res")])
  w <- as.matrix(as.data.frame(anova(l, advice = FALSE))[c("F", "Df.res")])
  data.frame(s, model = "lmer", result = "ok", con = paste(m$vparameters.con, collapse = ""),
             est = max(abs(p$estimate - r$estimate)/r$std.error), se = max(abs(p$std.error/r$std.error - 1)),
             df = max(abs(p$df/r$df - 1)), r2 = max(abs(r2 - unclass(R2_model(l))[names(r2)])),
             F = max(abs(v/w - 1)), res = max(abs(resid_of(m)$resid - resid_of(l)$resid)))
}
G <- 3 * matrix(c(1, 0.8, 0.5, 0.8, 1.5, 0.7, 0.5, 0.7, 2), 3)
root <- function(n, r) t(chol(r^abs(outer(1:n, 1:n, "-"))))
one_struct <- function(s) {
  set.seed(s)
  g <- expand.grid(Row = factor(1:8), Col = factor(1:6), site = factor(1:3))
  g$bl <- factor((as.integer(g$Row) - 1) %/% 4)
  g$gen <- factor(c(replicate(3, c(sample(24), sample(24))[order(rep(rep(1:2, each = 4), 6), seq_len(48))])))
  u <- matrix(rnorm(72), 24) %*% chol(G)
  g$y <- u[cbind(as.integer(g$gen), as.integer(g$site))] + rnorm(144) * c(1, 1.5, 2)[g$site]
  g$z <- g$y + unlist(lapply(1:3, function(k) as.vector(root(8, 0.6) %*% matrix(rnorm(48), 8) %*% t(root(6, 0.4)))))
  if (s %% 2) g$y[sample(144, 4)] <- NA
  field <- ~ dsum(~ ar1(Col):ar1(Row) | site)
  fits <- list(us = quote(dw(y ~ site, random = ~ us(site):gen + site:bl, data = g)),
               corgh = quote(dw(y ~ site, random = ~ corgh(site):gen, residual = ~ dsum(~ id(units) | site), data = g)),
               "rr + diag" = quote(dw(y ~ site, random = ~ rr(site, 1):gen + diag(site):gen, data = g)),
               corv = quote(dw(y ~ site, random = ~ corv(site):gen, data = g)),
               "us + ar1:ar1" = quote(dw(z ~ site, random = ~ us(site):gen, residual = field, data = g)),
               "blocks + ar1:ar1" = quote(dw(z ~ gen, random = ~ site + site:bl, residual = field, data = g)))
  do.call(rbind, lapply(names(fits), function(k) {
    m <- q(eval(fits[[k]]))
    row <- function(result, lag = NA, u = NA, se = NA, res = NA) data.frame(s, model = k, result, lag, u, se, res)
    if (bad(m)) return(row("no fit"))
    if (m$converge[[1]] != 1) return(row("not converged"))
    f <- q(getFromNamespace("pm_dw_eval", "predictmeans")(m))
    v <- drop(m$vcoeff$fixed)
    ok <- v != 0
    p <- q(pm_coef(m))
    # se_ranef() against dwreml's own effects and prediction error SEs (not those at a bound, shown as 0)
    re <- q(se_ranef(m, vcov_adjust = FALSE))
    e <- c(NA, NA)
    if (!bad(re) && nrow(re) == length(m$coefficients$random)) {
      at <- re$std.error > 0
      own <- sqrt(drop(m$vcoeff$random)[at] * getFromNamespace("pm_dw_s2", "predictmeans")(m))
      e <- c(max(abs(re$estimate - drop(m$coefficients$random))[at]/own), max(abs(re$std.error[at]/own - 1)))
    }
    d <- q(resid_of(m))
    res <- if (bad(d)) NA else max(abs(d$observed - d$fitted - m$residuals[is.finite(m$residuals)]))/sd(m$residuals)
    failed <- Filter(bad, list(coef = p, se_ranef = re, resid = d, anova = q(anova(m)), check = q(pm_check(m))))
    row(if (length(failed)) paste(names(failed)[1], substr(failed[[1]][1], 1, 140)) else "ok",
        max(abs(drop(f$vcoeff$fixed) - v)[ok]/v[ok]), e[1], e[2], res)
  }))
}
one <- if (a[1] == "lmer") one_lmer else one_struct
out <- NULL
t0 <- proc.time()[[3]]
while (proc.time()[[3]] - t0 < secs) {
  out <- rbind(out, one(s))
  s <- s + step
}
print(table(out$model, out$result))
if (a[1] == "lmer") {
  print(summary(out[c("est", "se", "df", "r2", "F", "res")]))
  print(utils::head(out[order(-out$se), ], 5), digits = 3)
} else {
  print(stats::aggregate(cbind(lag, res) ~ model, out, max))
  print(stats::aggregate(cbind(u, se) ~ model, out, max))            # (rr(): no effects of its own to compare with)
}
