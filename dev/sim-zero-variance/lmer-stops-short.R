## How often does the default optimiser of lmer() stop short of a variance whose REML estimate is 0, how far above 0, and
## does the rule of pm_lmm_zero() (R/re-terms.R: the criterion with the variance at 0 is at least as good) tell such a
## variance from a small one that is really there? Reference: bobyqa at rhoend = 1e-9 from two starts, the better one.
## Rscript --vanilla lmer-stops-short.R <split|cross|slope|big> <seconds>
suppressMessages({
  library(predictmeans)
  library(lme4)
})
a <- commandArgs(TRUE)
design <- a[1]
secs <- as.numeric(a[2])
quiet <- function(e) suppressWarnings(suppressMessages(e))
O <- as.data.frame(nlme::Oats)
O$N <- factor(O$nitro)
O$WP <- interaction(O$Block, O$Variety)
drop_some <- function(d, s, n) if (s %% 2) d[-sample(nrow(d), n), ] else d
make <- switch(design,
  split = function(s) {                                  # a split plot, 72 plots
    d <- O
    k <- sample(c(0, 0.2, 0.5), 2, TRUE)
    d$y <- rnorm(72) + rnorm(6)[d$Block] * k[1] + rnorm(18)[d$WP] * k[2]
    list(d = drop_some(d, s, 4), f = y ~ Variety * N + (1 | Block/Variety))
  },
  cross = function(s) {                                  # rows, columns and blocks, 48 plots
    d <- expand.grid(Col = factor(1:6), Row = factor(1:8))
    d$trt <- factor(sample(rep(1:8, 6)))
    d$bl <- factor((as.integer(d$Row) - 1) %/% 2)
    k <- sample(c(0, 0, 0.3, 0.6), 3)
    d$y <- rnorm(48) + rnorm(4)[d$bl] * k[1] + rnorm(8)[d$Row] * k[2] + rnorm(6)[d$Col] * k[3]
    list(d = drop_some(d, s, 3), f = y ~ trt + (1 | bl) + (1 | Row) + (1 | Col))
  },
  slope = function(s) {                                  # 12 subjects, 6 times, slopes (correlated in half of them)
    d <- expand.grid(t = 0:5, id = factor(1:12))
    d$trt <- factor(as.integer(d$id) %% 3)
    k <- sample(c(0, 0, 0.3, 0.6), 2)
    d$y <- rnorm(72) + rnorm(12)[d$id] * k[1] + rnorm(12)[d$id] * k[2] * d$t/3
    list(d = drop_some(d, s, 5), f = if (s %% 4 < 2) y ~ trt * t + (1 | id) + (0 + t | id) else y ~ trt * t + (t | id))
  },
  big = function(s) {                                    # 1,200 rows, 60 x 20 crossed
    d <- data.frame(id = gl(60, 20), v = gl(20, 1, 1200))
    d$trt <- factor(sample(rep(1:4, 300)))
    k <- sample(c(0, 0, 0.05, 0.2), 2)
    d$y <- rnorm(1200) + rnorm(60)[d$id] * k[1] + rnorm(20)[d$v] * k[2]
    list(d = d, f = y ~ trt + (1 | id) + (1 | v))
  })
share <- getFromNamespace("pm_theta_sd", "predictmeans")
rule <- getFromNamespace("pm_theta_zero", "predictmeans")
tight <- lmerControl(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-9))
out <- NULL
s <- 0
t0 <- proc.time()[[3]]
while (proc.time()[[3]] - t0 < secs) {
  s <- s + 1
  set.seed(s)
  x <- make(s)
  m <- quiet(lmer(x$f, x$d))
  sd <- share(m)
  refs <- lapply(list(NULL, ifelse(is.na(sd), 0, 0.3)), function(st) quiet(lmer(x$f, x$d, control = tight, start = st)))
  ref <- refs[[which.min(vapply(refs, REMLcrit, 0))]]
  i <- which(!is.na(sd))
  out <- rbind(out, data.frame(seed = s, theta = i, share = sd[i]^2, reference = share(ref)[i]^2, zero = rule(m)[i],
                               worse_by = REMLcrit(m) - REMLcrit(ref)))
}
is0 <- out$reference < 1e-10
same <- abs(out$worse_by) < 1e-5                         # (the two fits are at the same optimum)
cat(design, ":", length(unique(out$seed)), "fits,", nrow(out), "variances,", sum(is0), "with the estimate 0\n")
cat("stopped above 1e-6 of the residual variance:", sum(is0 & same & out$share > 1e-6), "; largest",
    signif(max(out$share[is0 & same]), 2), "; not found by the rule:", sum(is0 & same & !out$zero), "\n")
cat("estimate above 1e-6 of the residual variance but taken as 0:", sum(same & out$zero & out$reference > 1e-6), "\n")
cat("fits at another optimum than the reference:", length(unique(out$seed[!same])), "\n")
