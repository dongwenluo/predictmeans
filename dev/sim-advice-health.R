## Fit health (dev/review-advice-health.md, step H0): fits that should not be trusted, and what predictmeans,
## covariatemeans and semipred report from them. Simulated data only (the maintainer's Nematodirus data are private;
## this design copies its structure: Group nested in Collection, sparse negative binomial counts, one record per
## animal and collection, a breeding value as covariate).
## Run: RENV_CONFIG_AUTOLOADER_ENABLED=FALSE Rscript dev/sim-advice-health.R
suppressMessages(pkgload::load_all(".", quiet = TRUE))
options(width = 140, warnPartialMatchDollar = FALSE)
q <- function(e) suppressWarnings(suppressMessages(e))
try1 <- function(e) tryCatch(q(e), error = function(err) structure(conditionMessage(err), class = "pm_err"))
ids <- function(x) if (inherits(x, "pm_err")) paste("ERROR:", x) else paste(advice(x)$id, collapse = ", ")
se_ok <- function(V) { V <- as.matrix(V); all(is.finite(V)) && all(is.finite(sqrt(diag(V)))) }

## ---- data: the Nematodirus design ----
nem_data <- function(seed = 1, nanimal = 40, mu0 = -1.2) {
  set.seed(seed)
  an <- data.frame(VID = factor(seq_len(nanimal)),
                   Group = factor(rep(c("Ewe_R", "Ewe_S", "Lamb_R", "Lamb_S"), each = nanimal / 4)))
  an$x <- stats::rnorm(nanimal)                                           # breeding value (FEC1BV)
  an$u <- stats::rnorm(nanimal, 0, 0.3)
  ewe <- grepl("^Ewe", an$Group)
  d <- rbind(transform(an, Collection = ifelse(ewe, "1", "3")), transform(an, Collection = ifelse(ewe, "2", "4")))
  d$Collection <- factor(d$Collection)
  eta <- mu0 + 0.8 * grepl("Lamb", d$Group) + 0.3 * d$x + d$u
  d$y <- stats::rnbinom(nrow(d), size = 0.5, mu = exp(eta))
  d
}
d <- nem_data()
cat("non-zero share by Group:\n"); print(round(tapply(d$y > 0, d$Group, mean), 2))
cat("Group x Collection:\n"); print(table(d$Group, d$Collection))

report <- function(label, fit, means = NULL, curves = NULL) {
  cat("\n====", label, "====\n")
  if (inherits(fit, "glmmTMB")) cat("glmmTMB pdHess:", fit$sdr$pdHess, "\n")
  b <- tryCatch(pm_coef(fit), error = function(e) NULL)
  if (!is.null(b)) cat("coefficients NA (aliased):", paste(names(b)[is.na(b)], collapse = ", "), "\n")
  V <- tryCatch(as.matrix(stats::vcov(fit)), error = function(e) NULL)
  if (is.list(V) && !is.matrix(V)) V <- V$cond
  if (inherits(fit, "glmmTMB")) V <- stats::vcov(fit)$cond
  if (!is.null(V)) cat("engine vcov finite:", se_ok(V), "\n")
  if (!is.null(means)) {
    cat("predictmeans advice:", ids(means), "\n")
    if (!inherits(means, "pm_err")) {
      print(utils::head(means$means[, intersect(names(means$means), c("Group", "A", "estimate", "std.error",
                                                                     "response", "estimable"))], 6))
      if (!is.null(means$pairs)) print(utils::head(means$pairs[, intersect(names(means$pairs), c("level1", "level2",
        "over", "estimate", "std.error", "p.value"))], 6))
    }
  }
  if (!is.null(curves)) {
    cat("curves advice:", ids(curves), "\n")
    if (!inherits(curves, "pm_err") && !is.null(curves$test)) print(curves$test)
  }
}

## 1. semireg_tmb: s(x, by = Group) + (1|VID), NB (the maintainer's first fit)
f1 <- q(semireg_tmb(y ~ Group + s(x, by = Group, bs = "os") + (1 | VID), data = d, family = glmmTMB::nbinom2))
cat("\n==== 1. semireg_tmb NB, by = Group ====\nfit advice:", ids(f1), "\n")
cat("glmmTMB pdHess:", f1$semer$sdr$pdHess, " vcov finite:", se_ok(stats::vcov(f1$semer)$cond),
    " CovMat finite:", se_ok(f1$CovMat), "\n")
s1 <- try1(semipred(f1, "Group", "x", contr = c("Lamb_R", "Ewe_R")))
cat("semipred advice:", ids(s1), "\n")
if (!inherits(s1, "pm_err")) print(s1$settings$test)

## 1b. sparser data (Ewe_R: 1 non-zero count of 12): quasi-separation, variances at 0, NB size at its bound
db <- nem_data(2, 24, -2)
cat("\nnon-zero counts by Group (1b):\n"); print(tapply(db$y > 0, db$Group, sum))
f1b <- q(semireg_tmb(y ~ Group + s(x, by = Group, bs = "os") + (1 | VID), data = db, family = glmmTMB::nbinom2))
nb <- length(pm_sr_beta(f1b$semer))
cat("==== 1b. semireg_tmb NB, sparse ====\nfit advice:", ids(f1b), "\n")
cat("glmmTMB pdHess:", f1b$semer$sdr$pdHess, " vcov finite:", se_ok(stats::vcov(f1b$semer)$cond),
    " CovMat finite:", se_ok(f1b$CovMat), " NB size:", signif(stats::sigma(f1b$semer), 3), "\n")
print(rbind(estimate = pm_sr_beta(f1b$semer),
            se_CovMat = sqrt(diag(as.matrix(f1b$CovMat))[seq_len(nb)] * stats::sigma(f1b$semer)^2)))
s1b <- try1(semipred(f1b, "Group", "x", contr = c("Lamb_R", "Ewe_R")))
cat("semipred advice:", ids(s1b), "\n")
if (!inherits(s1b, "pm_err")) print(s1b$settings$test)
g1b <- q(glmmTMB::glmmTMB(y ~ Group * x + (1 | VID), data = db, family = glmmTMB::nbinom2))
report("1c. glmmTMB NB Group * x, sparse (no smooth)", g1b, try1(predictmeans(g1b, "Group", pairwise = TRUE)))

## 2. the same with Collection (aliased with Ewe vs Lamb)
f2 <- q(semireg_tmb(y ~ Group + Collection + s(x, by = Group, bs = "os") + (1 | VID), data = d,
                    family = glmmTMB::nbinom2))
cat("\n==== 2. semireg_tmb NB + Collection (aliased) ====\nfit advice:", ids(f2), "\n")
cat("glmmTMB pdHess:", f2$semer$sdr$pdHess, " vcov finite:", se_ok(stats::vcov(f2$semer)$cond),
    " CovMat finite:", se_ok(f2$CovMat), "\n")
cat("dropped:", paste(names(which(is.na(glmmTMB::fixef(f2$semer)$cond))), collapse = ", "), "\n")
s2 <- try1(semipred(f2, "Group", "x", contr = c("Lamb_R", "Ewe_R")))
cat("semipred advice:", ids(s2), "\n")
if (!inherits(s2, "pm_err")) { print(s2$settings$test); print(utils::head(s2$pred_df, 3)) }

## 3. glmmTMB, glmer.nb, lmer and lm with the same aliasing (no smooth): predictmeans
g3 <- q(glmmTMB::glmmTMB(y ~ Group + Collection + x + (1 | VID), data = d, family = glmmTMB::nbinom2))
report("3a. glmmTMB NB + Collection", g3, try1(predictmeans(g3, "Group", pairwise = TRUE)))
g3b <- q(lme4::glmer.nb(y ~ Group + Collection + x + (1 | VID), data = d))
report("3b. glmer.nb + Collection", g3b, try1(predictmeans(g3b, "Group", pairwise = TRUE)))
d$ly <- log1p(d$y)
g3c <- q(lme4::lmer(ly ~ Group + Collection + x + (1 | VID), data = d))
report("3c. lmer + Collection", g3c, try1(predictmeans(g3c, "Group", pairwise = TRUE)))
g3d <- lm(ly ~ Group + Collection + x, data = d)
report("3d. lm + Collection", g3d, try1(predictmeans(g3d, "Group", pairwise = TRUE)),
       try1(covariatemeans(g3d, "Group", covariate = "x")))

## 4. separation: a logistic fit where one level has no events
set.seed(2)
ds <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), x = stats::rnorm(90))
ds$ev <- stats::rbinom(90, 1, c(0.3, 0.5, 0)[ds$A])
g4 <- stats::glm(ev ~ A + x, binomial, ds)
report("4. glm binomial, level c without events", g4, try1(predictmeans(g4, "A", pairwise = TRUE)))

## 5. clm with an empty response class at one level
if (requireNamespace("ordinal", quietly = TRUE)) {
  set.seed(3)
  do <- data.frame(A = factor(rep(c("a", "b"), each = 40)))
  do$r <- factor(c(sample(1:3, 40, TRUE), rep(3, 40)), levels = 1:3, ordered = TRUE)    # (b: all in class 3)
  g5 <- q(ordinal::clm(r ~ A, data = do))
  report("5. clm, level b only in the top class", g5, try1(predictmeans(g5, "A", pairwise = TRUE)))
}

## 6. a zero-inflation intercept at the boundary (no extra zeros in the data)
set.seed(4)
dz <- data.frame(A = factor(rep(c("a", "b", "c"), 60)), g = factor(rep(1:12, each = 15)))
dz$y <- stats::rpois(180, exp(1 + 0.3 * as.numeric(dz$A)))
g6 <- q(glmmTMB::glmmTMB(y ~ A + (1 | g), data = dz, family = poisson, ziformula = ~1))
cat("\n==== 6. glmmTMB zi ~ 1 on Poisson data ====\nzi:", glmmTMB::fixef(g6)$zi,
    " SE:", sqrt(diag(stats::vcov(g6)$zi)), " pdHess:", g6$sdr$pdHess, "\n")
cat("predictmeans advice:", ids(try1(predictmeans(g6, "A", pairwise = TRUE))), "\n")

## 7. clean fits: nothing should be flagged
dc <- nem_data(seed = 5, nanimal = 120, mu0 = 1)
g7 <- q(glmmTMB::glmmTMB(y ~ Group + x + (1 | VID), data = dc, family = glmmTMB::nbinom2))
report("7a. clean glmmTMB NB", g7, try1(predictmeans(g7, "Group", pairwise = TRUE)))
g7b <- lm(log1p(y) ~ Group + x, data = dc)
report("7b. clean lm", g7b, try1(predictmeans(g7b, "Group", pairwise = TRUE)))

## 8. outside reference for the separation rule (2026-12-07): detectseparation (Kosmidis and Schumacher), which
## finds infinite maximum likelihood estimates by linear programming, against the coefficients param_at_boundary
## names, on binomial glm fits (the only class it covers: for Poisson it warns and calls every coefficient infinite).
## Needs detectseparation (not a dependency of predictmeans). Result (0.4.0): the same coefficients in each case.
if (requireNamespace("detectseparation", quietly = TRUE)) {
  set.seed(2)
  d8 <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), x = stats::rnorm(90))
  d8$ev <- stats::rbinom(90, 1, c(0.3, 0.5, 0)[d8$A])
  d8$ev2 <- stats::rbinom(90, 1, 0.4)
  fits8 <- list("binomial, c without events" = list(ev ~ A + x, stats::binomial()),
                "binomial, A * x" = list(ev ~ A * x, stats::binomial()),
                "binomial, clean" = list(ev2 ~ A + x, stats::binomial()))
  for (k in names(fits8)) {
    f8 <- fits8[[k]]
    m8 <- stats::glm(f8[[1]], f8[[2]], d8)
    ds8 <- stats::glm(f8[[1]], f8[[2]], d8, method = detectseparation::detect_infinite_estimates)
    inf8 <- names(ds8$coefficients)[!is.finite(ds8$coefficients) | abs(ds8$coefficients) == Inf]
    b8 <- pm_fit_health(m8)$boundary
    cat("\n==== 8.", k, "====\ndetectseparation infinite:", if (length(inf8)) inf8 else "none",
        "\nparam_at_boundary names: ", if (is.null(b8)) "none" else b8$term[b8$part == "cond"], "\n")
  }
}
