#' Variance Components with Standard Errors and Confidence Intervals
#'
#' @description
#' The variance components of a fitted model, with standard errors and confidence intervals, for every model class
#' that \code{\link{predictmeans}} handles: the random-effect variances and covariances and the residual variance
#' of \code{lmer}, \code{lme} and \code{glmmTMB} models (also with correlation and variance structures, such as
#' \code{ar1()} terms, and random slopes), those of \code{dwreml} models (ASReml-R syntax; see \sQuote{dwreml fits}),
#' the random-effect (co)variances of \code{glmer} models, the
#' correlation and variance-function parameters of \code{gls} and \code{lme} models, the within-subject covariance of
#' \code{mmrm} fits (see \sQuote{mmrm fits}), the stratum variance components of
#' \code{aov} models with \code{Error()},
#' the smoothing variance components of \code{mgcv::gam} models and \code{\link{semireg}} fits, and the error term
#' of \code{lm}, \code{aov} and \code{glm} models (residual variance, dispersion, or the negative binomial
#' \eqn{\theta}).
#' @usage
#' varcomp(model, ci = TRUE, conf_level = 0.95,
#'         ci_method = c("Satterthwaite", "Wald", "profile"),
#'         information = c("observed", "average", "expected"), test = FALSE,
#'         test_method = c("auto", "mixture", "bootstrap"), nsim = 10000, nboot = 999,
#'         ncore = 1, ...)
#' @param model A fitted model (see Description).
#' @param ci \code{TRUE} (the default): add confidence intervals.
#' @param conf_level Confidence level of the intervals; the default is 0.95 (\code{level} before 2.0).
#' @param ... Not used: \code{level} (before 2.0) stops with its 2.0 spelling.
#' @param ci_method How the intervals of variances are made: \code{"Satterthwaite"} (the default) chi-square
#'   intervals with \eqn{\nu = 2 (estimate/SE)^2} df, as SAS PROC MIXED (\code{COVTEST CL}); \code{"Wald"} Wald
#'   intervals on the log scale; \code{"profile"} (\code{lmer}, \code{glmer}) lme4's profile-likelihood intervals,
#'   which for a REML fit are those of the ML fit (lme4 profiles the ML deviance), so they do not go with the REML
#'   estimates. The other components always get the Wald intervals of the Details.
#' @param information For REML fits of \code{lmer}, \code{lme}, \code{gls} and \code{dwreml} models: the information
#'   matrix of the variance parameters behind the SEs: \code{"observed"} (the default, as SAS PROC MIXED),
#'   \code{"average"} (the average information of Genstat's, ASReml's and dwreml's REML: their s.e.) or
#'   \code{"expected"} (not for \code{dwreml}); the same choices as for the Kenward-Roger df (\code{df_method} of
#'   \code{\link{predictmeans}}). Other fits use the observed information.
#' @param test \code{TRUE}: add a likelihood ratio test of each component being zero (\code{lmer}, \code{glmer},
#'   \code{glmmTMB} and \code{semireg} fits; see \sQuote{Tests}). The default is \code{FALSE}: each test refits the
#'   model once.
#' @param test_method \code{"auto"} (the default) or \code{"mixture"}: the reference distribution of a single
#'   variance (see \sQuote{Tests}); \code{"bootstrap"}: a parametric bootstrap of each likelihood ratio, for small
#'   samples, few levels, or where the asymptotic references are conservative.
#' @param nsim Number of draws of the exact null distribution of the restricted likelihood ratio (default 10000,
#'   with a fixed seed, so the p-values repeat).
#' @param nboot Maximum number of bootstrap samples per test (default 999); a test stops early once 20 simulated
#'   statistics reach the observed one.
#' @param ncore Number of cores for the bootstrap (default 1; a socket cluster on Windows). The p-values are the
#'   same for any \code{ncore}.
#' @section Tests:
#' With \code{test = TRUE} each row gets the likelihood ratio test of the model one would fit without it
#' (columns \code{LRT} and \code{p.value}; the hypotheses and reference distributions are printed below the
#' table and kept in \code{attr(, "tests")}):
#' \tabular{lll}{
#'   \strong{Row} \tab \strong{Model refitted} \tab \strong{Reference distribution} \cr
#'   variance of a one-variance term \code{(1 | g)}, smooth block \tab the term dropped \tab \eqn{\frac12\chi^2_0 + \frac12\chi^2_1}; exact restricted LRT when it is the only random effect of a gaussian \code{lmer}/\code{semireg} REML fit \cr
#'   slope variance in \code{(1 + x | g)} (k components) \tab \code{(1 | g)} \tab \eqn{\frac12\chi^2_{k-1} + \frac12\chi^2_k} \cr
#'   intercept variance of \code{(1 + x | g)}, variance of \code{ar1()} etc. \tab the whole term dropped \tab \eqn{\chi^2} with the term's number of parameters (conservative) \cr
#'   covariance in \code{(1 + x | g)} \tab \code{(1 + x || g)} (glmmTMB: \code{diag()}) \tab \eqn{\chi^2} with the number of covariances \cr
#'   correlation of \code{ar1()}, \code{ou()}, \code{cs()} \tab independent components (\code{diag()}; one variance: \code{homdiag()}, lme4: \code{diag(hom = TRUE)}) \tab \eqn{\chi^2_1} \cr
#'   residual variance; a structure that is the residual covariance (\code{dispformula = ~0}) \tab no test \tab \cr
#' }
#' A variance is on the boundary of its range under the hypothesis, so its likelihood ratio has the mixture
#' distributions of Self and Liang (1987) and Stram and Lee (1994), not \eqn{\chi^2_1} (which is conservative, as
#' \code{lmerTest::ranova()}). When the tested variance is the only random effect of a gaussian model fitted by
#' REML, the exact finite-sample null distribution of Crainiceanu and Ruppert (2004) is used (simulated); with
#' other random effects present that distribution is no longer exact (in simulations it was too liberal), and
#' the mixture is used. The mixture p-values equal SAS PROC GLIMMIX \code{COVTEST}, the likelihood ratios SAS
#' PROC MIXED and Genstat REML
#' (\href{https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-vc-test.R}{\code{tests/testthat/test-vc-test.R}}).
#' Where a p-value may be inaccurate in
#' either direction (a term with fewer than 6 levels; binary data with fewer than 5 observations per level, where
#' the Laplace approximation is poor), a warning names the rows and suggests the bootstrap.
#'
#' \code{test_method = "bootstrap"}: for each test, responses are simulated from the model without the
#' component (new random effects and errors), both models are refitted to each, and the p-value is
#' \eqn{(\#\{LRT^* \ge LRT\} + 1)/(b + 1)}. It needs no distributional approximation, so it is the check for
#' the rows the warning names. A test stops once 20 simulated statistics reach the observed one (Besag and
#' Clifford 1991): a clearly non-significant row needs some 40-400 refits, a significant one all \code{nboot}
#' pairs. Each draw has its own seed, so the p-values repeat, with or without \code{ncore}. Run time: a few
#' seconds to a minute for usual \code{lmer} and \code{glmer} models; \code{glmmTMB} fits are slower (each refit
#' rebuilds the model). For \code{lme}, \code{gls}, \code{gam}, \code{dwreml} and models without random effects
#' \code{test = TRUE} is not available.
#'
#' Which method: in a simulation of seven designs
#' (\href{https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-vc-defaults.R}{\code{dev/sim-vc-defaults.R}}) the
#' default rejected at most 4.5\% of the data sets without the component at the 5\% level: it was never
#' liberal. For GLMMs it was conservative (binary data in clusters of four 0.5\%, Poisson 4\%, negative
#' binomial 0\%), and there the bootstrap rejected 1.5-6\% and found 5-7\% more of the real components. Use
#' the default for gaussian models and as a quick first look; use the bootstrap for GLMMs, small data sets, the
#' rows a warning names, and a p-value near the cut-off.
#' @section dwreml fits:
#' The rows are the variances themselves, for every structure: dwreml holds them as ratios to the residual variance
#' when it estimates that one (\code{fit$vparameters}).
#' \itemize{
#'   \item \code{diag()}, \code{idh()}, \code{ar1()}, \code{sar()}, \code{ear()}, \code{cor()}, \code{corg()} (also
#'     \code{ar1v()}, \code{ar1h()}, ...): the variances (\code{Site:Geno.S1}) and the correlations
#'     (\code{cor.Site:Geno.Site}; \code{cor.residual.Row} in the residual).
#'   \item \code{us()}, \code{chol()}, \code{ante()}, \code{rr()}: every variance and covariance the structure implies
#'     (\code{Site:Geno.S2.S1}), so the same model written in different ways has the same table. With \code{rr(Site, 1)}
#'     all correlations are \eqn{\pm 1} by definition: its covariances have an SE but no interval.
#'   \item \code{dsum()}: one residual per section (\code{residual.Site_1}).
#'   \item \code{str(~ id + id:x, ~ us(2):id(40))}, a random intercept and slope: named as \code{(x | id)} of
#'     \code{lmer}.
#'   \item Other parameters (\code{mvar1()}, the weights of \code{hm()}, \code{vw()}, \code{pvm()}): as dwreml holds
#'     them, in rows \code{par.name}, with a message.
#' }
#' The SEs need two evaluations of the fit per variance parameter, done once and shared with the Kenward-Roger df;
#' \code{information = "average"} takes dwreml's own matrix without a new evaluation. A parameter at its bound counts as
#' known, a fixed one (also \code{dispersion =}) has SE 0, and parameters tied by \code{vcm} have no SE.
#' For \code{chol()} the variances differ from the \code{component} column of dwreml's \code{summary()} (1.0.95),
#' which holds elements of the Cholesky factor.
#' @section mmrm fits:
#' The covariance of the visits of one subject, in the terms of its structure:
#' \itemize{
#'   \item \code{us()}: every variance (\code{USUBJID.VIS1}) and covariance (\code{USUBJID.VIS2.VIS1}), as SAS
#'     \code{TYPE=UN}.
#'   \item \code{cs()}, \code{ar1()}, \code{toep()}, \code{ad()}: the variance (\code{USUBJID.var}) and the correlations:
#'     one (\code{cor.USUBJID}), by lag (\code{cor.USUBJID.lag2}), or of adjacent visits
#'     (\code{cor.USUBJID.VIS1.VIS2}). The heterogeneous forms (\code{csh()}, \code{ar1h()}, \code{toeph()},
#'     \code{adh()}) have one variance per visit.
#'   \item \code{sp_exp()}, \code{sp_gau()}: the variance and the correlation at distance 1.
#'   \item A covariance per group (\code{us(visit | arm/id)}): the rows of each group (\code{TRT:USUBJID.VIS1}).
#' }
#' With weights these are the (co)variances at weight 1. A covariance or a correlation can be negative.
#' @details
#' Standard errors are from the observed information of the variance parameters (the inverse Hessian of the
#' REML, or ML, deviance at the estimates, as SAS PROC MIXED and the Kenward-Roger df of predictmeans), carried to
#' the variance components by the delta method: \code{lmer} from the deviance in (theta, sigma), \code{glmer} from
#' the Hessian lme4 stores for (theta, beta) (\code{nAGQ = 0} fits: the deviance in theta), \code{lme} and
#' \code{gls} from the REML (ML) log-likelihood in their unconstrained \code{modelStruct} parameters (any
#' \code{pdMat}, \code{corStruct} and \code{varFunc}), \code{mmrm} from the fit's own covariance of its variance
#' parameters, \code{glmmTMB} from \code{vcov(full = TRUE)}.
#'
#' GEE (\code{geepack::geeglm}, \code{gee::gee}) and survey (\code{survey::svyglm}) fits: the dispersion of the
#' fit's own summary, with its robust or design-based SE.
#'
#' Bayesian fits (\code{brmsfit}, \code{stanreg}; see \code{\link{pm_draws}}): the posterior median, posterior SD
#' (column \code{posterior.sd}, not \code{SE}) and equal-tailed credible interval of each component, named as for
#' \code{lmer}; the draws are in \code{attr(, "draws")}. \code{ci_method}, \code{information} and \code{test} do not
#' apply (\code{test = TRUE} stops).
#'
#' Intervals of variances: Satterthwaite's chi-square interval
#' \eqn{[\nu \hat\sigma^2/\chi^2_{\nu, 1-\alpha/2}, \nu \hat\sigma^2/\chi^2_{\nu, \alpha/2}]} with
#' \eqn{\nu = 2 (\hat\sigma^2/SE)^2} (positive and skewed as the sampling distribution of a variance; for the
#' residual variance of an \code{lm} it is the exact interval, \eqn{\nu} the residual df; for the stratum
#' components of an \code{aov} Satterthwaite's interval from the mean squares). Other components: Wald intervals
#' on the scale where the parameter is unbounded: atanh for correlations (a covariance: the interval of its
#' correlation times the two SDs), log for other positive parameters (\code{varIdent} ratios, ranges,
#' \eqn{\theta}), and the natural scale otherwise (e.g. the power of \code{varPower}). A variance estimated at its
#' bound, zero, has no SE (the interval is (0, NA)), as SAS prints it; an analysis of variance estimate can be
#' negative.
#'
#' \code{lm}, \code{aov}, gaussian \code{glm}: the residual variance \eqn{s^2} with SE \eqn{s^2 \sqrt{2/df}} and
#' the exact chi-square interval. Other \code{glm} families with an estimated dispersion (Gamma, inverse gaussian,
#' quasi): the Pearson dispersion, with the same (approximate) SE and interval. Poisson and binomial: the
#' dispersion is fixed at 1 (no SE). Negative binomial (\code{MASS::glm.nb}): \eqn{\theta} with its SE.
#'
#' \code{aov} with \code{Error()}: the analysis of variance (method of moments) estimates of the variance of each
#' error stratum, from the stratum mean squares and their expectations (as Genstat's stratum variances; they equal
#' the REML estimates in balanced designs when positive, and can be negative), with SEs from
#' \eqn{var(MS) = 2 MS^2/df} and Satterthwaite's chi-square intervals; with missing values, those of the design
#' completed as in \code{\link{predictmeans}}.
#'
#' \code{gam}: \code{mgcv::gam.vcomp()} (variances of the smooths, and the scale), its intervals squared, and the
#' SEs from their width on the log scale; it needs \code{method = "REML"} or \code{"ML"}.
#' @return A data frame with one row per component (random-effect variances and covariances by group, named
#'   \code{group.term} and \code{group.term1.term2}; correlation and variance-function parameters named
#'   \code{cor.name} and \code{var.name}; \code{residual}) and columns \code{vcov} (the estimate), \code{SE} and,
#'   with \code{ci = TRUE}, the limits. Values are not rounded (printed to 4 significant digits); attribute
#'   \code{"ci_method"} says how the intervals were made. With \code{test = TRUE} also \code{LRT} and \code{p.value},
#'   and class \code{"pm_varcomp"} (printed with the hypotheses). Notes on this fit (e.g. a variance estimated at zero,
#'   few levels) are kept in \code{attr(, "advice")}; read them with \code{\link{advice}}.
#' @references
#' Besag, J. and Clifford, P. (1991). Sequential Monte Carlo p-values. \emph{Biometrika}, 78, 301-304.
#'
#' Crainiceanu, C. M. and Ruppert, D. (2004). Likelihood ratio tests in linear mixed models with one variance
#' component. \emph{Journal of the Royal Statistical Society B}, 66, 165-185.
#'
#' Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and likelihood ratio
#' tests under nonstandard conditions. \emph{Journal of the American Statistical Association}, 82, 605-610.
#'
#' Stram, D. O. and Lee, J. W. (1994). Variance components testing in the longitudinal mixed effects model.
#' \emph{Biometrics}, 50, 1171-1177.
#' @seealso \code{\link{anova.semireg}}, \code{\link{R2_model}}, \code{\link{se_ranef}}, \code{\link{advice}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lmer(yield ~ nitro*Variety+(1|Block/Variety), data=Oats)
#' varcomp(fm)
#' # is each variance needed? (one refit per row)
#' varcomp(fm, test = TRUE)
#' \donttest{
#' # the same by parametric bootstrap (a few seconds; more draws and ncore for real use)
#' varcomp(fm, test = TRUE, test_method = "bootstrap", nboot = 99)
#' }
#' # a GLMM: the boundary mixture is conservative here, the bootstrap nearer 5%
#' gm <- glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
#'             family = binomial, data = lme4::cbpp)
#' varcomp(gm, test = TRUE)
#' fm1 <- lme(yield ~ nitro*Variety, random=~1|Block/Variety, data=Oats)
#' varcomp(fm1)
#' # the same components by the analysis of variance
#' varcomp(aov(yield ~ nitro*Variety + Error(Block/Variety), data=Oats))
#'
#' data(Orthodont, package="nlme")
#' mod1 <- lme(distance ~ age, random=~age|Subject, data=Orthodont)
#' varcomp(mod1)
#' # correlation and variance structures
#' mod2 <- gls(distance ~ age*Sex, correlation=corAR1(form=~1|Subject),
#'             weights=varIdent(form=~1|Sex), data=Orthodont)
#' varcomp(mod2)
#' # the error term of a linear model
#' varcomp(lm(yield ~ Block + nitro*Variety, data=Oats))
#' @name varcomp
NULL

#' @export
varcomp <- function(model, ci = TRUE, conf_level = 0.95, ci_method = c("Satterthwaite", "Wald", "profile"),
                    information = c("observed", "average", "expected"), test = FALSE,
                    test_method = c("auto", "mixture", "bootstrap"), nsim = 10000, nboot = 999, ncore = 1, ...) {
  model <- pm_unsupported_stop(model, fun = "varcomp")     # scam, gss, SpATS, fields (R/foreign.R)
  if (inherits(model, pm_bayes_classes)) {                 # (Bayesian fits: the draws, R/bayes-checks.R)
    if (isTRUE(test)) stop("Tests of variance components do not apply to a Bayesian fit; its posterior is summarised.",
                           call. = FALSE)
    pm_bayes_cat_refuse(model, "varcomp()")
    return(pm_bayes_varcomp(pm_bayes_wrap(model), ci, conf_level))
  }
  # arguments removed in 2.0 stop with their 2.0 spelling (R/defunct.R)
  pm_defunct("varcomp", match.call(), strict = TRUE, formals_of = formals(sys.function()))
  pm_conf_alpha(conf_level)                        # (checks it)
  level <- conf_level                              # a confidence level, as before 2.0
  ci_method <- match.arg(ci_method)
  information <- match.arg(information)
  test_method <- match.arg(test_method)
  if (isTRUE(test)) {
    pm_check_count(nsim, "nsim")                           # (R/checks.R)
    if (test_method == "bootstrap") pm_check_count(nboot, "nboot")
    tab <- varcomp(model, ci = ci, conf_level = conf_level, ci_method = ci_method, information = information)
    return(pm_add_advice(pm_vc_add_tests(tab, model, test_method, nsim, nboot, ncore),
                         pm_varcomp_advice(model, tab, test = TRUE)))
  }
  tab <- pm_varcomp_fit(model, ci, level, ci_method, information)
  tab <- pm_add_advice(tab, pm_varcomp_advice(model, tab, test = FALSE))
  # printed with its advice (print.pm_varcomp()); class pm_varcomp also for autoplot() (2026-12-08)
  if (!inherits(tab, "pm_varcomp")) class(tab) <- c("pm_varcomp", class(tab))
  tab
}

## The table of varcomp() (no tests): by model class.
pm_varcomp_fit <- function(model, ci, level, ci_method, information) {
  model <- pm_fit(model)
  if (ci_method == "profile" && !inherits(model, c("lmerMod", "glmerMod"))) {
    message("Profile intervals are for lmer and glmer models; Satterthwaite intervals instead.")
    ci_method <- "Satterthwaite"
  }
  ci <- if (isTRUE(ci)) ci_method else "none"     # passed on: how to make the intervals
  if (inherits(model, "aovlist")) return(pm_vc_aov(model, ci, level))
  if (information != "observed") {
    reml <- if (inherits(model, "lmerMod")) lme4::getME(model, "is_REML") else
      inherits(model, "dwreml") || (inherits(model, c("lme", "gls")) && identical(model$method, "REML"))
    if (!reml) {
      message("information = \"", information, "\" is for REML fits of lmer, lme, gls and dwreml models; observed ",
              "instead.")
      information <- "observed"
    }
    if (inherits(model, "dwreml") && information == "expected") {
      message("The expected information is not available for dwreml fits; observed instead.")
      information <- "observed"
    }
  }
  pm_vc_by_class(model, ci, level, information)
}

## The variance components of one model class (varcomp() without tests). A new
## class adds a method; the default stops with the classes handled.
pm_vc_by_class <- function(model, ci, level, information) UseMethod("pm_vc_by_class")
#' @exportS3Method NULL
pm_vc_by_class.default <- function(model, ci, level, information) {
  stop("varcomp() handles lm, aov (also with Error()), glm, gls, lme, mmrm, lmer, glmer, glmmTMB, gam, semireg and ",
       "dwreml models.", call. = FALSE)
}
#' @exportS3Method NULL
pm_vc_by_class.mlm <- pm_vc_by_class.default
#' @exportS3Method NULL
pm_vc_by_class.lmerMod <- function(model, ci, level, information) pm_vc_lmer(model, ci, level, information)
#' @exportS3Method NULL
pm_vc_by_class.glmerMod <- function(model, ci, level, information) pm_vc_glmer(model, ci, level)
#' @exportS3Method NULL
pm_vc_by_class.lme <- function(model, ci, level, information) pm_vc_nlme(model, ci, level, information)
#' @exportS3Method NULL
pm_vc_by_class.gls <- pm_vc_by_class.lme
#' @exportS3Method NULL
pm_vc_by_class.dwreml <- function(model, ci, level, information) pm_vc_dwreml(model, ci, level, information)
#' @exportS3Method NULL
pm_vc_by_class.glmmTMB <- function(model, ci, level, information) pm_tmb_varcomp(model, ci = ci, level = level)
#' @exportS3Method NULL
pm_vc_by_class.gam <- function(model, ci, level, information) pm_vc_gam(model, ci, level)
#' @exportS3Method NULL
pm_vc_by_class.glm <- function(model, ci, level, information) pm_vc_glm(model, ci, level)
#' @exportS3Method NULL
pm_vc_by_class.lm <- function(model, ci, level, information) pm_vc_lm(model, ci, level)

## ---- tests (varcomp(test = TRUE); the engine in R/vc-test.R) ----

pm_vc_add_tests <- function(tab, model, method, nsim, nboot = 999, ncore = 1) {
  if (is.null(pm_vc_engine(model))) {
    message("Tests of variance components are available for lmer, glmer, glmmTMB and semireg fits; ",
            "the table without tests.")
    return(tab)
  }
  tt <- pm_vc_test(model, method = method, nsim = nsim, nboot = nboot, ncore = ncore)
  i <- match(rownames(tab), tt$row)
  tab$LRT <- round(tt$LRT[i], 4)
  tab$p.value <- signif(tt$p.value[i], 4)
  # the hypotheses and distributions, in the order of the table
  tests <- tt[i[!is.na(i)], c("row", "hypothesis", "test", "note"), drop = FALSE]
  rownames(tests) <- NULL
  flag <- tests[nzchar(tests$note) & !is.na(tests$note), , drop = FALSE]
  if (nrow(flag)) {
    warning("The p-values of ", paste0(flag$row, " (", flag$note, ")", collapse = ", "),
            " rest on a reference distribution that may be inaccurate (too small or too large) here. ",
            "Check them by simulation: varcomp(..., test = TRUE, test_method = \"bootstrap\").",
            call. = FALSE)
  }
  attr(tab, "tests") <- tests
  class(tab) <- c("pm_varcomp", class(tab))
  tab
}

#' @exportS3Method print pm_varcomp
print.pm_varcomp <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  tests <- attr(x, "tests")
  y <- x
  class(y) <- setdiff(class(y), "pm_varcomp")
  attr(y, "tests") <- NULL
  attr(y, "advice") <- NULL
  print(pm_vc_show(y, digits), digits = digits, ...)
  if (!is.null(attr(x, "note"))) cat("\n", paste(strwrap(attr(x, "note"), 78), collapse = "\n"), "\n", sep = "")
  if (!is.null(tests) && nrow(tests)) {
    cat("\nTests (likelihood ratio, each row's model refitted):\n")
    for (k in seq_len(nrow(tests))) {
      if (is.na(tests$test[k])) next
      cat("  ", tests$row[k], ": ", tests$hypothesis[k], "; ", tests$test[k],
          if (nzchar(tests$note[k])) paste0(" [", tests$note[k], "]"), "\n", sep = "")
    }
  }
  pm_print_advice(x)
  invisible(x)
}

## The table as printed: 4 decimals; a column with values below 0.01 (small units) has each value to 'digits'
## significant digits instead, so that a small variance is not shown as 0.0000. (The table itself is not rounded.)
pm_vc_show <- function(y, digits) {
  num <- setdiff(names(y)[vapply(y, is.numeric, NA)], c("LRT", "p.value"))
  y[num] <- lapply(y[num], function(v) {
    if (!any(v != 0 & abs(v) < 0.01, na.rm = TRUE)) return(round(v, 4))
    ifelse(is.na(v), NA, vapply(v, function(u) format(signif(u, digits), digits = digits), ""))
  })
  y
}

## ---- shared pieces ----

## The result table: estimates 'est' with their covariance 'V' (or SEs 'se'),
## and the intervals ('ci': "Satterthwaite", "Wald", "profile" or "none") by
## kind of component ('type'): "var" variances, Satterthwaite's chi-square
## with nu = 2 (est/SE)^2 or Wald on the log scale; "cov" covariances, the
## correlation's atanh interval times the two SDs ('pair': the names of the
## two variances); "cor" correlation parameters, atanh; "pos" other positive
## parameters, log; "par" natural scale. 'lower'/'upper' given: intervals
## made elsewhere (profile).
pm_vc_table <- function(est, V = NULL, se = NULL, type, pair = NULL, ci = "Satterthwaite", level = 0.95,
                        lower = NULL, upper = NULL, ms = NULL, known = FALSE) {
  if (is.null(se)) se <- sqrt(pmax(diag(as.matrix(V)), 0))
  se <- unname(se)
  # a variance estimated at its bound, zero (pm_var_zero(), or 'known': found at it before, pm_mer_known()): no SE, the
  # interval (0, NA), as SAS prints it; a correlation at its bound: no SE and no interval (known NA: no value either)
  vr <- type == "var"
  # (the variance of a slope counted by its share of the variance of an observation, 'ms': pm_re_ms())
  size <- ifelse(vr, as.numeric(est) * pm_re_ms_of(ms, names(est)), NA)
  bound <- pm_var_zero(size, attr(ms, "ref")) | (vr & known)
  est[bound] <- 0
  est[type == "cor" & is.na(known)] <- NA_real_
  se[bound | (type == "cor" & !(known %in% FALSE))] <- NA_real_
  out <- data.frame(vcov = as.numeric(est), SE = se, row.names = names(est))
  if (ci != "none") {
    if (is.null(lower)) {
      z <- stats::qnorm(1 - (1 - level)/2)
      lower <- upper <- rep(NA_real_, length(est))
      for (i in seq_along(est)) {
        e <- est[[i]]; s <- se[i]
        if (bound[i]) {
          lower[i] <- 0
          next
        }
        if (!is.finite(e) || !is.finite(s)) next
        if (type[i] == "var" && ci != "Wald") {
          nu <- if (s > 0) 2 * (e/s)^2 else Inf
          # (df near 0, an SE far above the estimate: the quantile falls below the df, or to 0, and the formula gives
          # a lower limit above the estimate; there is no lower limit but 0)
          q1 <- stats::qchisq(1 - (1 - level)/2, nu)
          lower[i] <- if (e > 0 && q1 >= nu) nu * e / q1 else 0
          upper[i] <- if (e > 0) nu * e / stats::qchisq((1 - level)/2, nu) else NA_real_
          if (!is.finite(nu)) lower[i] <- upper[i] <- e
        } else if (type[i] %in% c("var", "pos")) {
          lower[i] <- if (e > 0) e * exp(-z * s/e) else 0
          upper[i] <- if (e > 0) e * exp(z * s/e) else NA_real_
        } else if (type[i] == "cor" && abs(e) < 1) {
          lower[i] <- tanh(atanh(e) - z * s/(1 - e^2))
          upper[i] <- tanh(atanh(e) + z * s/(1 - e^2))
        } else if (type[i] == "cov" && !is.null(V)) {
          ab <- match(pair[[names(est)[i]]], names(est))
          va <- est[[ab[1]]]; vb <- est[[ab[2]]]
          if (va > 0 && vb > 0) {
            sdp <- sqrt(va * vb)
            r <- e/sdp
            g <- numeric(length(est))                # gradient of r = c / sqrt(va vb)
            g[i] <- 1/sdp
            g[ab[1]] <- -r/(2 * va)
            g[ab[2]] <- -r/(2 * vb)
            sr <- sqrt(max(drop(t(g) %*% as.matrix(V) %*% g), 0))
            if (1 - abs(r) > 1e-6) {               # (a correlation of +-1: no interval)
              lower[i] <- tanh(atanh(r) - z * sr/(1 - r^2)) * sdp
              upper[i] <- tanh(atanh(r) + z * sr/(1 - r^2)) * sdp
            }
          }
        } else {
          lower[i] <- e - z * s
          upper[i] <- e + z * s
        }
      }
    }
    out$lower <- unname(lower)
    out$upper <- unname(upper)
    names(out)[3:4] <- paste(format(100 * c((1 - level)/2, 1 - (1 - level)/2), trim = TRUE, scientific = FALSE,
                                    digits = 3), "%")
  }
  attr(out, "ci_method") <- ci
  attr(out, "labels") <- pm_vc_labels(names(est), attr(est, "label"))   # (for tables: pm_publish())
  out
}

## The delta method: components fun(x) (named, with attributes "type" and
## "pair") of parameters x with covariance Vx; returns the table.
## 'size': of the parameters (pm_num_jacobian()); 'ms': pm_re_ms(). 'out': the parameters left out as at their bound
## (pm_nlme_keep()): a variance made only of them (and of the residual SD, the last parameter) is zero; 'known': the
## components at their bound (pm_mer_known()).
pm_vc_delta <- function(fun, x0, Vx, ci, level, lower = NULL, upper = NULL, size = 1, ms = NULL, out = NULL,
                        known = FALSE) {
  val <- fun(x0)
  J <- pm_num_jacobian(function(x) as.numeric(fun(x)), x0, size)
  Vx <- as.matrix(Vx)
  # (a parameter without a variance, such as one at its limit: no SE for the components that depend on it only)
  no <- is.na(diag(Vx))
  Vx[no, ] <- Vx[, no] <- 0
  V <- J %*% Vx %*% t(J)
  hit <- rowSums(J[, no, drop = FALSE] != 0) > 0
  V[hit, ] <- V[, hit] <- NA
  dimnames(V) <- list(names(val), names(val))
  if (any(out)) {
    rest <- !out & seq_along(x0) < length(x0)
    known <- known | (attr(val, "type") == "var" & rowSums(abs(J[, out, drop = FALSE])) > 0 &
                        rowSums(abs(J[, rest, drop = FALSE])) == 0)
  }
  pm_vc_table(val, V, type = attr(val, "type"), pair = attr(val, "pair"), ci = ci, level = level,
              lower = lower, upper = upper, ms = ms, known = known)
}

## The (co)variances of covariance matrices: list of matrices named by group;
## rows "group.term" (variances) and "group.term_a.term_b" (covariances, a > b),
## by column of the lower triangle; 'diag_only' leaves the covariances out.
pm_vc_entries <- function(mats, diag_only = NULL) {
  est <- numeric(0); type <- character(0); pair <- list(); label <- character(0)
  for (k in seq_along(mats)) {               # (by position: a group can have several terms)
    g <- names(mats)[k]
    M <- as.matrix(mats[[k]])
    cn <- colnames(M)
    if (is.null(cn)) cn <- paste0("V", seq_len(ncol(M)))
    for (b in seq_len(ncol(M))) for (a in b:nrow(M)) {
      if (a != b && isTRUE(diag_only[[k]])) next
      nm <- paste(c(g, cn[unique(c(a, b))]), collapse = ".")
      est[nm] <- M[a, b]
      type[nm] <- if (a == b) "var" else "cov"
      label[nm] <- if (a != b) paste0(pm_vc_group_label(g), ": cov(", cn[b], ", ", cn[a], ")") else
        if (cn[a] == "(Intercept)") pm_vc_group_label(g) else paste0(pm_vc_group_label(g), ": ", cn[a])
      if (a != b) pair[[nm]] <- c(paste(g, cn[a], sep = "."), paste(g, cn[b], sep = "."))
    }
  }
  structure(est, type = unname(type), pair = pair, label = label)
}

## Labels of the components for tables (pm_publish()): made from the group and terms where they are known
## (pm_vc_entries()), else from the name: "residual" -> "Residual", "cor.x" -> "Correlation: x", "var.x" ->
## "Variance function: x", a group's "(Intercept)" dropped; the zero-inflation part named.
pm_vc_group_label <- function(g) if (startsWith(g, "zi.")) paste0(substring(g, 4), " (zero inflation)") else g

pm_vc_labels <- function(nm, label = NULL) {
  out <- sub("\\.\\(Intercept\\)$", "", nm)
  out <- sub("^cor\\.", "Correlation: ", out)
  out <- sub("^var\\.", "Variance function: ", out)
  out[nm %in% c("residual", "dispersion")] <- c(residual = "Residual", dispersion = "Dispersion")[nm[nm %in%
                                                                                  c("residual", "dispersion")]]
  known <- !is.null(label) & nm %in% names(label)
  out[known] <- label[nm[known]]
  stats::setNames(out, nm)
}

## Join component vectors (each with "type" and "pair").
pm_vc_c <- function(...) {
  parts <- list(...)
  structure(unlist(lapply(parts, function(p) stats::setNames(as.numeric(p), names(p)))),
            type = unlist(lapply(parts, function(p) attr(p, "type"))),
            pair = do.call(c, lapply(parts, function(p) attr(p, "pair"))),
            label = unlist(lapply(parts, function(p) attr(p, "label"))))
}

## A symmetric information matrix (Hessian) of variance parameters scaled to a unit diagonal, H = I * outer(d, d):
## the parameters have different units (a residual variance of 1e10 beside a correlation), so eigenvalues are
## compared only after this.
pm_info_unit <- function(I) {
  I <- (I + t(I))/2
  d <- sqrt(abs(diag(I)))
  d[!is.finite(d) | d == 0] <- 1
  list(I = I/outer(d, d), d = d)
}

## Inverse of a symmetric information matrix, by its eigenvalues above 1e-8 of the matrix with a unit diagonal
## (pm_info_unit()): directions with no information are left out. The one inverse of the information of variance
## parameters (Satterthwaite, Kenward-Roger, varcomp()); it does not depend on the units of the data (before
## 2026-12-24 the 1e-8 was absolute: a residual SD above about 1e5 counted as not estimated).
pm_vc_inv <- function(H, tol = 1e-8) {
  if (!length(H)) return(H)                                              # (every parameter known or at its bound)
  u <- pm_info_unit(H)
  eg <- eigen(u$I, symmetric = TRUE)
  pos <- eg$values > tol
  Ev <- eg$vectors[, pos, drop = FALSE]
  (Ev %*% (t(Ev)/eg$values[pos]))/outer(u$d, u$d)
}

## ---- lmer and glmer ----

## The components of a merMod as a function of its parameters (pm_mer_par(), and sigma): the (co)variances of a "us"
## term, the variances and the correlation of the others (R/mer-cov.R).
pm_vc_mer_fun <- function(model, residual) {
  cnms <- lme4::getME(model, "cnms")
  cov <- pm_mer_cov(model)
  grp <- pm_vc_mer_groups(model, cov)
  function(x) {
    s <- if (residual) x[length(x)] else 1
    par <- if (residual) x[-length(x)] else x
    mats <- pm_mer_mats(par, cov)
    re <- do.call(pm_vc_c, lapply(seq_along(cov), function(k) {
      M <- s^2 * mats[[k]]
      dimnames(M) <- list(cnms[[k]], cnms[[k]])
      pm_vc_struct(cov[[k]]$code, M, grp[k], if (!is.null(cov[[k]]$rho)) par[cov[[k]]$rho])
    }))
    names(re) <- make.unique(names(re))                       # (the same component of a group in two terms)
    if (!residual) return(re)
    pm_vc_c(re, structure(c(residual = s^2), type = "var", pair = list()))
  }
}

## The groups of the terms as in the names of the components: a second term of a group (as || makes) has other
## components, but one with a structure can have the same rows ("id.var", "cor.id"): then as VarCorr() names it.
pm_vc_mer_groups <- function(model, cov = pm_mer_cov(model)) {
  g <- names(lme4::getME(model, "cnms"))
  ifelse(vapply(cov, `[[`, "", "code") == "us", g, make.unique(g))
}

## The components of one random term with covariance matrix M, by its structure (glmmTMB's names; lme4 terms by
## pm_mer_cov()): the variance(s), one row "group.var" when all are the same, and the correlation(s) of cs(), ar1() and
## toep() (rows "cor.group", "cor.group.lag"); other structures: every (co)variance. 'rho': the correlation, when known.
pm_vc_struct <- function(code, M, grp, rho = NULL) {
  one <- function(diag_only = FALSE) pm_vc_entries(stats::setNames(list(M), grp), stats::setNames(list(diag_only), grp))
  if (nrow(M) == 1 || code == "diag") return(one(TRUE))
  if (!code %in% c("homdiag", "ar1", "hetar1", "cs", "homcs", "toep")) return(one())
  vars <- diag(M)
  if (code %in% c("homdiag", "ar1", "homcs")) vars <- vars[1]
  names(vars) <- if (length(vars) == 1) paste0(grp, ".var") else paste(grp, rownames(M), sep = ".")
  if (is.null(rho) && code != "homdiag") {
    R <- stats::cov2cor(M)
    rho <- if (code == "toep") R[-1, 1] else R[2, 1]
  }
  if (length(rho)) names(rho) <- paste0("cor.", grp, if (code == "toep") paste0(".lag", seq_along(rho)))
  structure(c(vars, rho), type = c(rep("var", length(vars)), rep("cor", length(rho))), pair = list())
}

## Variance parameters of an lmer fit, (theta, sigma) (pm_mer_par()), with their covariance
## from the observed information of its REML (ML) deviance; also used for the
## Satterthwaite df (R/satterthwaite.R). For numerical derivatives: 'size' (pm_num_jacobian()), 'shift'
## and 'known', parameters at a bound where the deviance is not flat (pm_mer_varpar()).
pm_lmer_varpar <- function(model) {
  # a semireg() fit keeps its own deviance function (with the smooth designs),
  # and a cache: the Hessian is computed once per fit (several df and
  # varcomp() calls), keyed by the fit's variance parameters
  semer <- methods::is(model, "semerMod")
  cache <- if (semer) model@semireg_info$cache
  cov <- pm_mer_cov(model)
  par <- pm_mer_par(model, cov)
  varpar <- c(par, stats::sigma(model))
  if (is.environment(cache) && identical(cache$key, varpar) && !is.null(cache$varpar$known)) {
    out <- cache$varpar
    # (a fit read back from a file: rebuilt)
    if (semer && is.null(out$Jac)) out$devfun <- pm_sr_devfun(model, X = out$basis$Q)
    return(out)
  }
  vp <- pm_mer_varpar(model, cov)
  out <- list(devfun = NULL, varpar = c(vp$varpar, stats::sigma(model)), size = c(vp$size, stats::sigma(model)),
              shift = c(vp$shift, 0), known = c(vp$known, FALSE))
  # exact derivatives where available (REML fits with one variance per random
  # term: smooth blocks, random intercepts; R/varpar-exact.R): no deviance
  # function needed; else numDeriv on the deviance function
  ex <- tryCatch(pm_lmer_varpar_exact(model), error = function(e) NULL)
  if (!is.null(ex)) {
    out$vcov_varpar <- 2 * pm_vc_inv(ex$H)
    out$Jac <- ex$Jac
  } else {
    # (nearly collinear fixed effects: the deviance function of their orthonormal basis, pm_x_basis(), R/kr.R)
    out$basis <- pm_x_basis(lme4::getME(model, "X"))
    out$devfun <- if (semer) pm_sr_devfun(model, X = out$basis$Q) else pm_lmm_devfun(model, X = out$basis$Q)
    reml <- lme4::getME(model, "is_REML")
    out$vcov_varpar <- pm_varpar_vcov(out, function(x) devfun_vp(x, out$devfun, reml))
    out$devfun(par)                             # leave the deviance function at the optimum
  }
  if (is.environment(cache)) { cache$varpar <- out; cache$key <- varpar }
  out
}

## The covariance of variance parameters (2 x the inverse Hessian of their deviance f, 0 for the known ones), and the
## Jacobian of a function of them (0 for the known ones). vp: varpar, size, shift, known of pm_lmer_varpar().
pm_varpar_at <- function(vp) {
  free <- which(!vp$known)
  list(free = free, x = vp$varpar[free] - vp$shift[free], size = vp$size[free],
       full = function(x) replace(vp$varpar, free, x + vp$shift[free]))
}

pm_varpar_vcov <- function(vp, f) {
  at <- pm_varpar_at(vp)
  V <- matrix(0, length(vp$varpar), length(vp$varpar))
  V[at$free, at$free] <- 2 * pm_vc_inv(pm_num_hessian(function(x) f(at$full(x)), at$x, at$size))
  V
}

pm_varpar_jac <- function(vp, f) {
  at <- pm_varpar_at(vp)
  J <- pm_num_jacobian(function(x) f(at$full(x)), at$x, at$size)
  out <- matrix(0, nrow(J), length(vp$varpar))
  out[, at$free] <- J
  out
}

pm_vc_lmer <- function(model, ci, level, information = "observed") {
  fun <- pm_vc_mer_fun(model, residual = TRUE)
  vp <- if (information == "observed") pm_lmer_varpar(model)
  x0 <- if (is.null(vp)) c(pm_mer_par(model), stats::sigma(model)) else vp$varpar
  lims <- if (ci == "profile") pm_vc_mer_profile(model, fun(x0), level)
  if (ci == "profile" && is.null(lims)) ci <- "Satterthwaite"
  known <- c(pm_mer_known(model), FALSE)
  if (information != "observed") {
    # the covariance of the components themselves (their order: by term, the
    # lower triangle by column, then the residual), from R/kr.R
    val <- fun(x0)
    W <- attr(pm_vcov_kr(model, information), "W")
    rows <- pm_mer_deriv(model)$rows                            # (a correlation of +-1: other parameters)
    if (!is.null(rows)) {
      rows <- rbind(cbind(rows, 0), c(numeric(ncol(rows)), 1))
      W <- rows %*% W %*% t(rows)
    }
    return(pm_vc_table(val, W, type = attr(val, "type"), pair = attr(val, "pair"), ci = ci, level = level,
                       lower = lims$lower, upper = lims$upper, ms = pm_re_ms(model), known = known))
  }
  pm_vc_delta(fun, vp$varpar, vp$vcov_varpar, ci, level, lims$lower, lims$upper, size = vp$size, ms = pm_re_ms(model),
              known = known)
}

pm_vc_glmer <- function(model, ci, level) {
  cov <- pm_mer_cov(model)
  vp <- pm_mer_varpar(model, cov)
  th <- vp$varpar
  H <- model@optinfo$derivs$Hessian
  own <- pm_glmer_info(model)                               # (raw years, large units: R/glmm-vcov.R)
  Vth <- if (!is.null(own)) own$theta else if (!is.null(H) && nrow(H) == length(th) + length(lme4::fixef(model)) &&
             max(abs(th - pm_mer_par(model, cov))) <= 1e-3 * max(th)) {
    # Hessian of the deviance in (theta, beta)
    free <- which(!c(vp$known, logical(nrow(H) - length(th))))
    V <- 0 * H
    V[free, free] <- 2 * pm_vc_inv(H[free, free])
    V[seq_along(th), seq_along(th), drop = FALSE]
  } else {
    # no Hessian (nAGQ = 0: the deviance in theta, beta profiled; or a singular fit, lme4 2.1: in theta and beta), or
    # one at other parameters (a variance at 0)
    if (lme4::getME(model, "devcomp")$dims[["nAGQ"]] > 0) {
      se <- sqrt(diag(pm_vcov(model)))
      vp <- list(varpar = c(th, lme4::fixef(model)), size = c(vp$size, se), shift = c(vp$shift, 0 * se),
                 known = c(vp$known, logical(length(se))))
    }
    # (the smooths of a semireg() fit have their own design, which a refit from the formula would lose)
    devfun <- tryCatch(if (length(pm_smooth_blocks(model))) pm_glmm_devfun(model) else
      pm_refit(model, data = pm_refit_data(model), devFunOnly = TRUE), error = function(e) NULL)
    V <- if (is.function(devfun)) tryCatch(pm_varpar_vcov(vp, devfun), error = function(e) NULL)
    if (is.null(V)) matrix(NA_real_, length(th), length(th)) else V[seq_along(th), seq_along(th), drop = FALSE]
  }
  fun <- pm_vc_mer_fun(model, residual = FALSE)
  lims <- if (ci == "profile") pm_vc_mer_profile(model, fun(th), level)
  if (ci == "profile" && is.null(lims)) ci <- "Satterthwaite"
  # (a correlation at its bound; a variance at 0 as before, pm_var_zero())
  known <- replace(pm_mer_known(model, cov), attr(fun(th), "type") != "cor", FALSE)
  pm_vc_delta(fun, th, Vth, ci, level, lims$lower, lims$upper, size = vp$size[seq_along(th)], ms = pm_re_ms(model),
              known = known)
}

## Profile-likelihood intervals of a merMod (confint()): SD intervals squared
## for variances, the correlation's interval times the two SDs for
## covariances. The rows of confint() are matched to the components by name
## (lme4 orders them sd, sd, cor, while the components are var, cov, var).
## NULL (Satterthwaite instead) when profiling fails or a component has no row.
pm_vc_mer_profile <- function(model, val, level) {
  cf <- utils::getS3method("confint", "merMod")
  nm_arg <- if ("signames" %in% names(formals(cf))) list(signames = FALSE) else list(oldNames = FALSE)
  pr <- tryCatch(suppressWarnings(suppressMessages(
    do.call(stats::confint, c(list(model, parm = "theta_", method = "profile", level = level), nm_arg)))),
    error = function(e) NULL)
  # the confint() row of each component
  cn <- lme4::getME(model, "cnms")
  key <- c(residual = "sigma")
  grp <- pm_vc_mer_groups(model)
  for (i in seq_along(cn)) {
    g <- names(cn)[i]
    co <- cn[[i]]
    key[paste0(grp[i], ".var")] <- paste0("sd_*|", g)
    key[paste0("cor.", grp[i])] <- paste0("cor_rho|", g)
    key[paste0(g, ".", co)] <- paste0("sd_", co, "|", g)
    for (j in seq_along(co)) for (k in seq_len(j - 1)) {
      key[paste0(g, ".", co[j], ".", co[k])] <- paste0("cor_", co[j], ".", co[k], "|", g)
    }
  }
  row <- if (is.null(pr) || anyDuplicated(names(cn))) NA else match(key[names(val)], rownames(pr))
  if (anyNA(row)) {
    message("Profile-likelihood intervals failed; Satterthwaite intervals instead.")
    return(NULL)
  }
  type <- attr(val, "type")
  pair <- attr(val, "pair")
  lower <- upper <- numeric(length(val))
  for (i in seq_along(val)) {
    ci <- pr[row[i], ]
    if (type[i] == "var") {
      lower[i] <- max(ci[[1]], 0)^2
      upper[i] <- ci[[2]]^2
    } else if (type[i] == "cor") {
      lower[i] <- ci[[1]]
      upper[i] <- ci[[2]]
    } else {
      ab <- match(pair[[names(val)[i]]], names(val))
      sdp <- sqrt(val[[ab[1]]] * val[[ab[2]]])
      lower[i] <- ci[[1]] * sdp
      upper[i] <- ci[[2]] * sdp
    }
  }
  list(lower = lower, upper = upper)
}

## ---- lme and gls ----

## Components of an nlme fit as functions of its unconstrained modelStruct
## parameters and log(sigma) (R/satt-nlme.R): random-effect (co)variances by
## level, correlation parameters ("cor."), variance-function parameters
## ("var."), the residual variance (of the reference group with a varFunc).
pm_vc_nlme_fun <- function(model) {
  ms <- model$modelStruct
  lme <- inherits(model, "lme")
  function(x) {
    k <- length(x)
    if (k > 1) ms <- nlme::`coef<-`(ms, value = x[-k])
    s2 <- exp(2 * x[k])
    parts <- list()
    if (lme) {
      mats <- lapply(as.matrix(ms$reStruct), function(M) M * s2)
      parts$re <- pm_vc_entries(mats, lapply(ms$reStruct, function(p) inherits(p, c("pdDiag", "pdIdent"))))
    }
    if (!is.null(ms$corStruct) && length(stats::coef(ms$corStruct))) {
      p <- stats::coef(ms$corStruct, unconstrained = FALSE)
      if (is.null(names(p))) {
        names(p) <- if (inherits(ms$corStruct, "corSymm")) {   # by row of the upper triangle
          d <- (1 + sqrt(1 + 8 * length(p)))/2
          ij <- which(upper.tri(diag(d)), arr.ind = TRUE)
          ij <- ij[order(ij[, 1], ij[, 2]), , drop = FALSE]
          paste(ij[, 1], ij[, 2], sep = ".")
        } else seq_along(p)
      }
      parts$cor <- structure(stats::setNames(p, paste0("cor.", names(p))),
                             type = ifelse(grepl("range", names(p), ignore.case = TRUE), "pos", "cor"),
                             pair = list())
    }
    if (!is.null(ms$varStruct) && length(stats::coef(ms$varStruct))) {
      p <- stats::coef(ms$varStruct, unconstrained = FALSE)
      if (is.null(names(p))) names(p) <- seq_along(p)
      parts$var <- structure(stats::setNames(p, paste0("var.", names(p))),
                             type = if (inherits(ms$varStruct, "varIdent")) rep("pos", length(p)) else
                               ifelse(names(p) == "const", "pos", "par"),
                             pair = list())
    }
    parts$res <- structure(c(residual = s2), type = "var", pair = list())
    do.call(pm_vc_c, unname(parts))
  }
}

pm_vc_nlme <- function(model, ci, level, information = "observed") {
  fun <- pm_vc_nlme_fun(model)
  x0 <- c(stats::coef(model$modelStruct), log(model$sigma))
  why <- NULL
  W <- if (information != "observed") {
    tryCatch(attr(pm_vcov_kr_nlme(model, information), "W"), error = function(e) NULL)   # R/satt-nlme.R
  } else {
    R <- tryCatch(pm_nlme_reml(model), error = function(e) {
      why <<- conditionMessage(e)
      NULL
    })
    if (!is.null(R)) tryCatch(pm_nlme_W_observed(R), error = function(e) NULL)
  }
  if (is.null(W)) {
    message("The covariance structure of this ", class(model)[1], " model could not be rebuilt: no SEs.",
            if (length(why)) paste0("\n(", why, ")"))
    W <- matrix(NA_real_, length(x0), length(x0))
  }
  out <- diag(as.matrix(W)) %in% 0
  if (pm_nlme_fixed_sigma(model)) out[length(out)] <- FALSE              # (given in the call: known, SE 0)
  pm_vc_delta(fun, unname(x0), W, ci, level, ms = if (inherits(model, "lme")) pm_re_ms(model), out = out)
}

## ---- glmmTMB ----

## Variance components of a glmmTMB fit (conditional model, then the
## zero-inflation model with prefix "zi."): variances and covariances of each
## term ("us"), variances only ("diag"), and for structured terms the
## variance(s) and the correlation parameter(s) ("homdiag", "ar1", "hetar1", "cs",
## "homcs", "toep": pm_vc_struct()); other structures:
## every (co)variance. Then the residual variance of a gaussian model. SEs
## by the delta method from pm_tmb_psi_vcov() (vcov(full = TRUE)): the components are recomputed
## by VarCorr() from perturbed parameters, so this works for every structure.
pm_tmb_varcomp <- function(model, ci = "Satterthwaite", level = 0.95) {
  pf <- model$fit$parfull
  # (with a dispersion model the residual variance differs by row: no row for it, a note)
  by_row <- !pm_tmb_one_sigma(model)
  gaus <- stats::family(model)$family == "gaussian" && !by_row
  ps <- pm_tmb_psi_vcov(model, extra = if (gaus) c("betad", "betadisp") else character(0))
  if (is.null(ps$V)) stop("cannot match the parameters of this glmmTMB model to their covariance")
  pn <- ps$pn
  use <- ps$use
  pos <- ps$pos
  on.exit(model$obj$env$report(model$fit$parfull))   # leave the TMB object as it was

  fun <- function(x) {
    m <- model
    m$fit$parfull[pos] <- x
    for (nm in unique(pn[use])) m$fit$par[names(m$fit$par) == nm] <- x[pn[use] == nm]
    vc <- glmmTMB::VarCorr(m)
    parts <- list()
    for (part in c("cond", "zi")) {
      # each term's first theta (a propto() term has one, its log multiplier)
      rs <- m$modelInfo$reStruc[[paste0(part, "ReStruc")]]
      th <- m$fit$parfull[names(m$fit$parfull) == if (part == "cond") "theta" else "thetazi"]
      first <- cumsum(c(1, vapply(rs, pm_tmb_ntheta, numeric(1))))
      for (j in seq_along(vc[[part]])) {
        v <- vc[[part]][[j]]
        code <- names(attr(v, "blockCode"))
        grp <- paste0(if (part == "zi") "zi.", names(vc[[part]])[j])
        # a supplied covariance: equalto() has no parameter (no row); propto()
        # one, the multiplier of the supplied matrix (VarCorr = exp(theta) C)
        if (identical(code, "equalto")) next
        if (identical(code, "propto")) {
          parts[[grp]] <- structure(stats::setNames(exp(th[first[j]]), paste0(grp, ".scale")), type = "var",
                                    pair = list())
          next
        }
        M <- matrix(as.numeric(v), nrow(v), dimnames = list(rownames(v), colnames(v)))
        parts[[grp]] <- pm_vc_struct(code, M, grp)
      }
    }
    if (gaus) parts$residual <- structure(c(residual = stats::sigma(m)^2), type = "var", pair = list())
    if (!length(parts)) {
      stop("This glmmTMB fit has no variance component to estimate: the covariance of its random term is given ",
           "(equalto()).", call. = FALSE)
    }
    do.call(pm_vc_c, unname(parts))
  }
  out <- pm_vc_delta(fun, pf[pos], ps$V, ci, level, ms = pm_re_ms(model))
  if (by_row) {
    attr(out, "note") <- paste("The dispersion differs by row (dispformula): it is not shown here;",
                               "predict(fit, type = \"disp\") gives it.")
  }
  out
}

## ---- the error term of lm, aov and glm ----

## A residual variance (dispersion) on df degrees of freedom: SE s2 sqrt(2/df);
## Satterthwaite's interval then has nu = df: the (exact) chi-square interval.
pm_vc_chisq <- function(s2, df, nm, ci, level) {
  se <- if (df > 0) s2 * sqrt(2/df) else NA_real_
  pm_vc_table(stats::setNames(s2, nm), se = se, type = "var", ci = ci, level = level)
}

pm_vc_lm <- function(model, ci, level) {
  df <- stats::df.residual(model)
  pm_vc_chisq(sum(stats::weighted.residuals(model)^2)/df, df, "residual", ci, level)
}

pm_vc_glm <- function(model, ci, level) {
  fam <- stats::family(model)$family
  if (inherits(model, "negbin")) {
    return(pm_vc_table(c(theta = model$theta), se = model$SE.theta, type = "pos", ci = ci, level = level))
  }
  if (pm_fixed_dispersion(model)) {
    out <- pm_vc_table(c(dispersion = 1), se = NA_real_, type = "par", ci = ci, level = level,
                       lower = NA_real_, upper = NA_real_)
    attr(out, "note") <- paste0("The dispersion of a ", fam, " model is fixed at 1.")
    return(out)
  }
  df <- stats::df.residual(model)
  phi <- sum(stats::residuals(model, type = "pearson")^2)/df
  pm_vc_chisq(phi, df, if (fam == "gaussian") "residual" else "dispersion", ci, level)
}

## ---- gam ----

pm_vc_gam <- function(model, ci, level) {
  vc <- NULL
  utils::capture.output(vc <- tryCatch(mgcv::gam.vcomp(model, conf.lev = level), error = function(e) NULL))
  if (is.null(vc)) stop("mgcv::gam.vcomp() failed for this model.", call. = FALSE)
  vc <- pm_gam_vcomp_matrix(vc)
  rn <- rownames(vc)
  rn[rn == "scale"] <- "residual"
  est <- stats::setNames(vc[, "std.dev"]^2, rn)
  # SE of a variance from the width of gam.vcomp()'s Wald interval of log(sd)
  z <- stats::qnorm(1 - (1 - level)/2)
  se_log_sd <- (log(vc[, "upper"]) - log(vc[, "lower"]))/(2 * z)
  pm_vc_table(est, se = est * 2 * se_log_sd, type = rep("var", length(est)), ci = ci, level = level,
              ms = pm_gam_ms(model))
}

## The mean square of each smooth's random-effect form, by gam.vcomp()'s names (the label, or label1, label2, ...
## with several penalties): variance x mean square is the smooth's share of the variance of an observation, whatever
## the units of the covariate (the variance of s(x) with x in minutes is 1e-9 times that with x in days). As
## pm_re_ms(); NULL when it cannot be computed.
pm_gam_ms <- function(model) {
  tryCatch({
    X <- stats::model.matrix(model)
    ms <- unlist(lapply(model$smooth, function(s) {
      k <- length(s$S)
      if (!k) return(NULL)
      Xs <- X[, s$first.para:s$last.para, drop = FALSE]
      ms <- vapply(seq_len(k), function(j) sum((Xs %*% MASS::ginv(s$S[[j]])) * Xs)/(nrow(X) * s$S.scale[j]), 0)
      stats::setNames(ms, if (k == 1) s$label else paste0(s$label, seq_len(k)))
    }))
    linear <- model$family$family == "gaussian" && model$family$link == "identity"
    if (is.null(ms)) NULL else structure(ms, ref = if (linear) model$sig2)
  }, error = function(e) NULL)
}

## gam.vcomp() returns a matrix (std.dev, lower, upper) or, without REML/ML,
## a vector; since mgcv 1.9-3 either one sits in element 'vc' of a list
pm_gam_vcomp_matrix <- function(vc) {
  if (is.list(vc)) vc <- vc$vc
  if (is.matrix(vc)) return(unclass(vc)[, c("std.dev", "lower", "upper"), drop = FALSE])
  out <- cbind(std.dev = as.numeric(vc), lower = NA_real_, upper = NA_real_)
  rownames(out) <- names(vc)
  out
}

## ---- aov with Error() ----

## Analysis of variance estimates of the stratum variance components: the
## stratum mean squares (R/aovlist.R, with missing values estimated) and
## their expectations E(MS_s) = sum_j c_sj sigma2_j, c_sj = tr(R_s Z_j Z_j')/df_s
## (R_s the residual projector of stratum s, Z_j the indicators of error term
## j; Within: Z = I), solved for the components whose own stratum has
## residual df. SEs from var(MS_s) = 2 MS_s^2/df_s (independent strata);
## Satterthwaite's chi-square intervals for positive estimates.
pm_vc_aov <- function(model, ci, level) {
  e <- pm_vc_aov_est(model)
  rows <- e$rows
  est <- e$est
  V <- e$V
  # (Satterthwaite's interval from the mean squares, nu = (sum a_i MS_i)^2 /
  # sum (a_i MS_i)^2/df_i, is the common rule: nu = 2 (est/SE)^2)
  nm <- ifelse(rows == "Within", "residual", rows)
  ord <- c(setdiff(seq_along(rows), which(rows == "Within")), which(rows == "Within"))
  out <- pm_vc_table(stats::setNames(est, nm)[ord], V[ord, ord, drop = FALSE], type = rep("var", length(rows)),
                     ci = ci, level = level, ms = structure(numeric(0), ref = est[rows == "Within"]))
  if (any(est < 0)) attr(out, "note") <- "A negative estimate: that stratum varies less than the one below it."
  out
}

## The estimates of pm_vc_aov(), unrounded: list(rows (stratum names), est,
## V (their covariance)). Also the variance of the bias adjustment of aov()
## with Error() (pm_bias_sigma2(), R/response-scale.R).
pm_vc_aov_est <- function(model) {
  carrier <- pm_aov_carrier(model)
  res <- suppressMessages(pm_aov_strata(carrier))
  strata <- res$strata
  ef <- attr(carrier, "error_formula")
  comp <- if (!is.null(attr(strata, "missing"))) tryCatch(pm_aov_complete(carrier), error = function(e) NULL)
  dat <- if (!is.null(comp)) comp$full else stats::model.frame(model)
  sq <- pm_aov_qr(ef, dat)
  X <- stats::model.matrix(stats::delete.response(stats::terms(carrier)), dat, contrasts.arg = carrier$contrasts)
  b <- stats::coef(carrier)
  X <- X[, intersect(colnames(X), names(b)[!is.na(b)]), drop = FALSE]
  S <- pm_aov_bases(sq$qe, sq$grp, X)
  st_names <- c("(Intercept)", attr(stats::terms(stats::as.formula(paste("~", paste(deparse(ef), collapse = "")))),
                                   "term.labels"), "Within")[sort(unique(sq$grp)) + 1L]
  comps <- setdiff(st_names, "(Intercept)")
  Z <- lapply(comps, function(t) {
    if (t == "Within") return(NULL)
    f <- interaction(dat[all.vars(str2lang(t))], drop = TRUE)
    m <- matrix(0, nrow(dat), nlevels(f))
    m[cbind(seq_len(nrow(dat)), as.integer(f))] <- 1
    qr.qty(sq$qe, m)
  })
  ms <- stats::setNames(strata$ms, strata$stratum)
  dfs <- stats::setNames(strata$df, strata$stratum)
  rows <- comps[comps %in% names(dfs) & dfs[comps] > 0]
  C <- matrix(0, length(rows), length(rows), dimnames = list(rows, rows))
  for (s in rows) {
    i <- match(s, st_names)
    for (j in rows) {
      C[s, j] <- if (j == "Within") 1 else {
        T <- Z[[match(j, comps)]][S[[i]]$sel, , drop = FALSE]
        sum((T - S[[i]]$U %*% crossprod(S[[i]]$U, T))^2) / S[[i]]$df
      }
    }
  }
  A <- solve(C)
  est <- drop(A %*% ms[rows])
  vms <- 2 * ms[rows]^2 / dfs[rows]
  V <- tcrossprod(A * rep(sqrt(vms), each = nrow(A)))     # A diag(vms) A'
  list(rows = rows, est = est, V = V)
}
