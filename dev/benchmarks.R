# Timings for Kenward-Roger and Satterthwaite df and predictmeans().
# Usage: Rscript --no-init-file dev/benchmarks.R [library]
# Compares with pbkrtest and lmerTest when they are installed.

lib <- commandArgs(TRUE)[1]
suppressPackageStartupMessages({
  if (is.na(lib)) library(predictmeans) else library(predictmeans, lib.loc = lib)
})
tm <- function(expr, reps = 3) {
  e <- substitute(expr); pf <- parent.frame()
  min(vapply(seq_len(reps), function(i) system.time(eval(e, pf))[["elapsed"]], numeric(1)))
}
sim <- function(n_block, n_rep = 2) {
  set.seed(1)
  d <- expand.grid(A = factor(1:3), B = factor(1:4), Block = factor(seq_len(n_block)), rep = seq_len(n_rep))
  d$WP <- interaction(d$Block, d$A)
  d$y <- as.numeric(d$A) + as.numeric(d$B) + rnorm(n_block)[d$Block] + rnorm(nlevels(d$WP))[d$WP] + rnorm(nrow(d))
  d
}
has <- function(p) requireNamespace(p, quietly = TRUE)
rows <- list()
for (nb in c(10, 50, 250)) {
  d <- sim(nb)
  m <- lme4::lmer(y ~ A*B + (1|Block) + (1|WP), data = d)
  L <- Kmatrix(m, "A:B")$K
  r <- data.frame(n = nrow(d),
    kr_vcov = tm(predictmeans:::pm_vcov_kr(m)),
    kr_df = tm(df_term(m, ctrmatrix = L, df_method = "Kenward-Roger")),
    satt_df = tm(df_term(m, ctrmatrix = L, df_method = "Satterthwaite")),
    predictmeans = tm(predictmeans(m, "A:B", adj = "BH", plot = FALSE)),
    containment = tm(predictmeans(m, "A:B", df_method = "containment", plot = FALSE)),
    pbkrtest_vcov = if (has("pbkrtest") && nrow(d) <= 3000) tm(pbkrtest::vcovAdj(m), 1) else NA,
    lmerTest_satt = if (has("lmerTest")) tm({mt <- lmerTest::as_lmerModLmerTest(m); for (i in seq_len(nrow(L))) lmerTest::contest(mt, L[i, ], ddf = "Satterthwaite")}, 1) else NA)
  rows[[length(rows) + 1]] <- r
  print(r, row.names = FALSE)
}
res <- do.call(rbind, rows)
cat("\nSeconds (minimum of 3 runs; pbkrtest/lmerTest 1 run):\n"); print(res, row.names = FALSE)

## Permutation refits (type III tables, every refit) and means over an empty cell
oats <- as.data.frame(nlme::Oats)
oats$nitro <- factor(oats$nitro)
oats$Variety <- factor(oats$Variety)
oe <- droplevels(oats[!(oats$Variety == "Victory" & oats$nitro == "0.6"), ])   # empty cell
mtc <- mtcars; mtc$cyl <- factor(mtc$cyl); mtc$am <- factor(mtc$am)
ml <- lm(mpg ~ wt + cyl * am, data = mtc)
mm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = oats)
me <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = oe)
mg <- glm(round(mpg) ~ wt + cyl, family = poisson, data = mtc)
q <- function(x) suppressWarnings(suppressMessages(x))
perm <- data.frame(
  lm_raw_III = tm(q(permmodels(ml, nperm = 999, type = "III", seed = 1, method = "raw"))),
  lm_fl_III = tm(q(permmodels(ml, nperm = 999, type = "III", seed = 1, method = "freedman-lane"))),
  glm_III = tm(q(permmodels(mg, nperm = 199, type = "III", seed = 1))),
  lmer_refit_III = tm(q(permmodels(mm, nperm = 49, type = "III", seed = 1)), 1),
  lmer_norefit_III = tm(q(permmodels(mm, nperm = 999, type = "III", seed = 1, refit = FALSE))))
cat("\nPermutation tests, seconds:\n"); print(perm, row.names = FALSE)
pl <- q(permmodels(ml, nperm = 999, type = "II", seed = 1, method = "freedman-lane"))
set.seed(1)
d50 <- data.frame(g = factor(rep(1:50, each = 4)), b = factor(rep(1:4, 50)), y = rnorm(200))
m50 <- lm(y ~ g + b, d50)
pl50 <- q(permmodels(m50, nperm = 199, method = "raw", seed = 1, ncore = 1))
cells <- data.frame(
  lmer_full = tm(q(predictmeans(mm, "nitro:Variety", plot = FALSE))),
  lmer_empty_cell = tm(q(predictmeans(me, "nitro:Variety", plot = FALSE))),
  lmer_empty_main = tm(q(predictmeans(me, "nitro", plot = FALSE))),
  lm_permlist = tm(q(predictmeans(ml, "cyl:am", permlist = pl, plot = FALSE))),
  # 50 means, raw refits: the SEs of 1225 pairs per refit (2026-12-21: diagonal only, 7.2 s -> 0.7 s)
  lm_raw_permlist_50 = tm(q(predictmeans(m50, "g", permlist = pl50, adj = "westfall"))))
cat("\npredictmeans(), seconds:\n"); print(cells, row.names = FALSE)
# semireg fits (review of block 2, 2026-11-29: GLMM default optimizer bobyqa)
set.seed(3)
ds <- data.frame(x = runif(200), f = gl(4, 50), g = gl(20, 10))
ds$r <- rbinom(200, 10, plogis(sin(3 * ds$x) + as.numeric(ds$f)/4 + rnorm(20, sd = 0.4)[ds$g]))
ds$y <- sin(3 * ds$x) + as.numeric(ds$f)/4 + rnorm(20, sd = 0.4)[ds$g] + rnorm(200, sd = 0.3)
sr <- data.frame(
  gaussian = tm(q(semireg(y ~ f + s(x, by = f) + (1 | g), data = ds))),
  binomial_bobyqa = tm(q(semireg(cbind(r, 10 - r) ~ f + s(x, by = f) + (1 | g), data = ds, family = binomial))),
  binomial_nloptwrap = tm(q(semireg(cbind(r, 10 - r) ~ f + s(x, by = f) + (1 | g), data = ds, family = binomial,
                                    control = lme4::glmerControl(optimizer = "nloptwrap")))))
cat("\nsemireg(), seconds:\n"); print(sr, row.names = FALSE)
# Satterthwaite / varcomp() variance-parameter derivatives (review of block 5, 2026-11-30): exact for a dense
# lme4 factor (pspline2d, crossed effects), numDeriv for a sparse one (one grouping factor) (R/varpar-exact.R)
set.seed(4)
dp <- expand.grid(col = 1:20, row = 1:25)
dp$trt <- factor(sample(rep(1:6, length.out = 500)))
dp$y <- sin(dp$col / 3) + cos(dp$row / 4) + as.numeric(dp$trt) / 10 + rnorm(500, sd = 0.3)
fp <- q(semireg(y ~ trt + s(col, row, bs = "pspline2d"), data = dp))
d1 <- data.frame(f = gl(4, 1, 8000), g = gl(2000, 4))
d1$y <- rnorm(2000)[d1$g] + rnorm(8000)
m1 <- lme4::lmer(y ~ f + (1 | g), d1)
d2 <- data.frame(f = gl(4, 1, 4000), g = factor(sample(500, 4000, TRUE)), h = factor(sample(500, 4000, TRUE)))
d2$y <- rnorm(500)[d2$g] + rnorm(500)[d2$h] + rnorm(4000)
m2 <- lme4::lmer(y ~ f + (1 | g) + (1 | h), d2)
vp <- data.frame(
  semipred_pspline2d = tm(q(semipred(fp, covariate = c("col", "row"))), reps = 1),
  varcomp_2000_levels = tm(q(varcomp(m1))),
  varcomp_1000_crossed = tm(q(varcomp(m2))))
cat("\nvariance-parameter derivatives, seconds:\n"); print(vp, row.names = FALSE)
# survey margins (R/survey-margins.R; Rule 1 review 2026-12-22): SEs with the sampling error of the covariate mix or the
# shares, apipop (6157 rows) with simulated weights, 426 points of covariatemeans()
if (has("survey")) {
  data(api, package = "survey")
  pop <- apipop[!is.na(apipop$ell) & !is.na(apipop$meals), ]
  set.seed(2)
  pop$pw <- runif(nrow(pop), 1, 5)
  dl <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = pop)
  fs <- survey::svyglm(api00 ~ stype * ell + comp.imp + sch.wide + meals, design = dl)
  fr <- survey::svyglm(api00 ~ stype * ell + comp.imp + sch.wide + meals,
                       design = survey::as.svrepdesign(dl, type = "bootstrap", replicates = 100), return.replicates = TRUE)
  sv <- data.frame(
    predictmeans_rows = tm(q(predictmeans(fs, "stype", weights = "rows"))),
    predictmeans_proportional = tm(q(predictmeans(fs, "stype", weights = "proportional"))),
    covariatemeans_rows = tm(q(covariatemeans(fs, "stype", covariate = "ell", weights = "rows")), reps = 1),
    covariatemeans_cells = tm(q(covariatemeans(fs, "stype", covariate = "ell", weights = "cells")), reps = 1),
    covariatemeans_cells_100_replicates = tm(q(covariatemeans(fr, "stype", covariate = "ell", weights = "cells")),
                                             reps = 1))
  cat("\nsurvey margins, seconds:\n"); print(sv, row.names = FALSE)
}
