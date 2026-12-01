## The conformance matrix (dev/review-classes-2.md, Step D): every model class predictmeans handles, natively or
## through the emmeans fallback, against every main function. A function works on a class, or refuses it with a
## message that names what it handles. One definition, used by test-model-classes.R and by
## dev/conformance-matrix.R (the table in the other-classes article).

## Data with every kind of response: normal, count, 0/1, proportion, ordered and unordered classes, survival,
## repeated measures (subj x visit)
pm_conf_data <- function() {
  set.seed(1)
  d <- expand.grid(A = factor(c("a1", "a2", "a3")), B = factor(c("b1", "b2")), Blk = factor(1:8), r = 1:2)
  d$x <- stats::runif(nrow(d), 0, 2)
  u <- stats::rnorm(8, sd = 0.5)
  eta <- as.numeric(d$A) * 0.5 + 0.8 * d$x + u[d$Blk]
  d$y <- 2 + eta + 0.4 * (d$A == "a3") * d$x + stats::rnorm(nrow(d), sd = 0.6)
  d$cnt <- stats::rpois(nrow(d), exp(0.2 + 0.3 * as.numeric(d$A) + 0.4 * d$x + u[d$Blk]))
  d$bin <- stats::rbinom(nrow(d), 1, stats::plogis(-1 + 0.5 * as.numeric(d$A) + 0.6 * d$x + u[d$Blk]))
  d$prop <- stats::plogis(-1 + 0.3 * eta + stats::rnorm(nrow(d), sd = 0.5))
  d$ord <- cut(eta + stats::rlogis(nrow(d)), c(-Inf, 1.5, 2.5, Inf), labels = c("lo", "mid", "hi"),
               ordered_result = TRUE)
  d$cat <- factor(c("u", "v", "w")[pmin(3, 1 + stats::rbinom(nrow(d), 2, stats::plogis(-1 + 0.3 * eta)))])
  d$time <- stats::rexp(nrow(d), exp(-2 + 0.4 * eta))
  d$status <- stats::rbinom(nrow(d), 1, 0.8)
  d$subj <- factor(paste(d$Blk, d$r))
  d$visit <- factor(paste(d$A, d$B))
  d
}

## The classes: name -> list(pkg = packages needed, fit = function(d), emm = emmeans mode (NULL: its default),
## ref = what is compared with emmeans: "means" (means and SEs), "pairs" (differences only: Cox means are centred
## at the data's average, emmeans' at coxph's $means), NA (no comparison)). mixed = TRUE: the 2% mixed-model rule.
pm_conf_classes <- list(
  lm = list(fit = function(d) lm(y ~ A * x + B, d)),
  aov = list(fit = function(d) aov(y ~ A * x + B, d)),
  aovlist = list(fit = function(d) aov(y ~ A * x + B + Error(Blk), d), ref = NA),
  glm_pois = list(fit = function(d) glm(cnt ~ A * x + B, poisson, d)),
  glm_bin = list(fit = function(d) glm(bin ~ A * x + B, binomial, d)),
  glm_nb = list(pkg = "MASS", fit = function(d) MASS::glm.nb(cnt ~ A * x + B, d)),
  gls = list(pkg = "nlme", mixed = TRUE,
             fit = function(d) nlme::gls(y ~ A * x + B, correlation = nlme::corCompSymm(form = ~ 1 | Blk), data = d)),
  lme = list(pkg = "nlme", mixed = TRUE, fit = function(d) nlme::lme(y ~ A * x + B, random = ~ 1 | Blk, data = d)),
  lmer = list(pkg = "lme4", mixed = TRUE, fit = function(d) lme4::lmer(y ~ A * x + B + (1 | Blk), d)),
  glmer_pois = list(pkg = "lme4", mixed = TRUE,
                    fit = function(d) lme4::glmer(cnt ~ A * x + B + (1 | Blk), d, family = poisson)),
  glmer_bin = list(pkg = "lme4", mixed = TRUE,
                   fit = function(d) lme4::glmer(bin ~ A * x + B + (1 | Blk), d, family = binomial)),
  tmb_pois = list(pkg = "glmmTMB", mixed = TRUE,
                  fit = function(d) glmmTMB::glmmTMB(cnt ~ A * x + B + (1 | Blk), d, family = poisson)),
  tmb_nb = list(pkg = "glmmTMB", mixed = TRUE,
                fit = function(d) glmmTMB::glmmTMB(cnt ~ A * x + B + (1 | Blk), d, family = glmmTMB::nbinom2)),
  gam = list(pkg = "mgcv", ref = NA,
             fit = function(d) mgcv::gam(y ~ A * x + B + s(Blk, bs = "re"), data = d, method = "REML")),
  semireg = list(pkg = "lme4", ref = NA, fit = function(d) semireg(y ~ A * x + B + (1 | Blk), data = d)),
  polr = list(pkg = "MASS", emm = "latent", fit = function(d) MASS::polr(ord ~ A * x + B, d, Hess = TRUE)),
  clm = list(pkg = "ordinal", emm = "latent", fit = function(d) ordinal::clm(ord ~ A * x + B, data = d)),
  clmm = list(pkg = "ordinal", emm = "latent", mixed = TRUE,
              fit = function(d) ordinal::clmm(ord ~ A * x + B + (1 | Blk), data = d)),
  multinom = list(pkg = "nnet", ref = NA, fit = function(d) nnet::multinom(cat ~ A * x + B, d, trace = FALSE)),
  vglm = list(pkg = "VGAM", ref = NA,
              fit = function(d) VGAM::vglm(ord ~ A * x + B, VGAM::cumulative(parallel = TRUE), data = d)),
  mmrm = list(pkg = "mmrm", fit = function(d) mmrm::mmrm(y ~ A * x + B + ar1(visit | subj), data = d)),
  betareg = list(pkg = "betareg", emm = "link", fit = function(d) betareg::betareg(prop ~ A * x + B, d)),
  coxph = list(pkg = "survival", ref = "pairs",
               fit = function(d) survival::coxph(survival::Surv(time, status) ~ A * x + B, d)),
  coxph_frailty = list(pkg = "survival", ref = NA,
                       fit = function(d) survival::coxph(survival::Surv(time, status) ~ A * x + B + frailty(Blk), d)),
  coxme = list(pkg = "coxme", mixed = TRUE,
               fit = function(d) coxme::coxme(survival::Surv(time, status) ~ A * x + B + (1 | Blk), d)),
  survreg = list(pkg = "survival", fit = function(d) survival::survreg(survival::Surv(time, status) ~ A * x + B, d)),
  rq = list(pkg = "quantreg", fit = function(d) quantreg::rq(y ~ A * x + B, data = d, tau = 0.5)),
  # (a Bayesian fit: summaries of the posterior draws, R/bayes.R; emmeans' means are the posterior medians)
  stanreg = list(pkg = "rstanarm", ref = NA,
                 fit = function(d) rstanarm::stan_glmer(y ~ A * x + B + (1 | Blk), data = d, chains = 1, iter = 1000,
                                                        refresh = 0, seed = 1))
)

## The functions, each on a fit (the data have factors A, B, Blk and covariate x)
pm_conf_functions <- local({
  cm <- rbind(c(1, -1, 0), c(0, 1, -1))
  list(
    predictmeans = function(m) predictmeans(m, "A", pairwise = TRUE),
    covariatemeans = function(m) covariatemeans(m, "A", covariate = "x"),
    cov_contr = function(m) covariatemeans(m, "A", covariate = "x", contr = c("a1", "a3")),
    contrastmeans = function(m) contrastmeans(m, "A", ctrmatrix = cm),
    pm_joint = function(m) pm_joint(m, "A"),
    pm_slopes = function(m) pm_slopes(m, "x", "A"),
    Kmatrix = function(m) Kmatrix(m, "A", list(x = c(0, 1))),
    autoplot = function(m) ggplot2::autoplot(predictmeans(m, "A", pairwise = TRUE), interval = "comparison"),
    varcomp = function(m) varcomp(m),
    R2_model = function(m) R2_model(m),
    residplot = function(m) residplot(m),
    pm_check = function(m) pm_check(m),
    CookD = function(m) CookD(m, group = "Blk", plot = FALSE),
    permmodels = function(m) permmodels(m, nperm = 5, ncore = 1, seed = 1),
    bootmodels = function(m) bootmodels(m, nsim = 5, ncore = 1, seed = 1))
})

## The refusals: function -> the classes it refuses, and the message (a regular expression) that says so
pm_conf_refused <- local({
  lik <- c("polr", "clm", "multinom", "vglm", "mmrm", "betareg", "coxph", "coxph_frailty", "coxme", "survreg", "rq")
  cls <- c("polr", "clm", "clmm", "multinom", "vglm")
  list(
    covariatemeans = list(c("multinom", "stanreg"), "vector of me|not available for Bayesian"),
    cov_contr = list(c("multinom", "stanreg"), "vector of me|not available for Bayesian"),
    contrastmeans = list("multinom", "vector of me"),
    pm_joint = list(c("multinom", "stanreg"), "vector of me|not available for Bayesian"),
    pm_slopes = list(c("multinom", "stanreg"), "vector of me|not available for Bayesian"),
    Kmatrix = list("multinom", "vector of me"),
    varcomp = list(c(lik, "clmm"), "varcomp\\(\\) handles"),
    R2_model = list(c(lik, "clmm"), "R2_model\\(\\) handles"),
    residplot = list(c(cls, "coxme"), "residplot\\(\\) and pm_check\\(\\) (do not yet handle|need)"),
    pm_check = list(c(cls, "coxme"), "residplot\\(\\) and pm_check\\(\\) (do not yet handle|need)"),
    CookD = list(c("aovlist", lik, "clmm", "stanreg"), "CookD\\(\\) (handles|does not handle)|not available for Bayesian"),
    # (clmm: these data have no cluster-level treatment to re-randomise)
    permmodels = list(c("aovlist", lik, "clmm", "stanreg"), "permmodels\\(\\) (handles|does not handle)|no treatment of whole clusters|not available for Bayesian"),
    bootmodels = list(c("aovlist", "gam", lik, "stanreg"), "bootmodels\\(\\) (handles|does not handle)|not available for Bayesian"))
})

pm_conf_expect <- function(fn, cls) {
  r <- pm_conf_refused[[fn]]
  if (!is.null(r) && cls %in% r[[1]]) r[[2]] else NA_character_
}

## The fits whose packages are installed, each made as a user would make it: the call evaluated in 'env' (the
## test's frame, kept on the call stack while the functions run), where the data are the variable 'd'
pm_conf_fits <- function(env = parent.frame()) {
  if (!exists("d", envir = env, inherits = FALSE)) assign("d", pm_conf_data(), envir = env)
  ok <- vapply(pm_conf_classes, function(k) all(vapply(k$pkg, requireNamespace, NA, quietly = TRUE)), NA)
  lapply(pm_conf_classes[ok], function(k) suppressWarnings(suppressMessages(eval(body(k$fit), env))))
}
