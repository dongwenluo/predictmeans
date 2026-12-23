#' Semiparametric Mixed Models Fitted with glmmTMB
#'
#' @description
#' Fit a semiparametric (additive mixed) model with \pkg{glmmTMB}: smooth terms written in the formula, as in
#' \code{mgcv::gam}, are fitted as random effects, next to glmmTMB's families (e.g. negative binomial), zero inflation,
#' dispersion models and covariance structures. \code{smZ()}/\code{smoothZ} of 1.x are superseded (removed in 2.0); see
#' \code{vignette("migrating")}.
#' @details
#' A semiparametric model is fitted as a linear (or generalized linear) mixed model whose random effects are the
#' penalised parts of smooth functions of covariates (Wand and Ormerod, 2008); each smooth's variance is its smoothing
#' parameter, estimated by (RE)ML.
#' @section Correlation structures:
#' glmmTMB's covariance structures can be written next to the smooths and are kept as written: \code{ar1()},
#' \code{ou()} (unequally spaced times, with \code{glmmTMB::numFactor()}), \code{cs()}, \code{toep()},
#' \code{diag()}, and the spatial \code{exp()}, \code{gau()}, \code{mat()}. Residuals correlated in time within
#' subjects are written as \code{ar1(time_factor + 0 | subject)} with \code{dispformula = ~0} (the structure is
#' then the residual covariance; with a residual variance as well it is AR1 plus a nugget, and \code{cs()} plus a
#' residual variance is not identified), e.g.
#' \code{semireg_tmb(y ~ s(time, by = trt) + ar1(tf + 0 | id), dispformula = ~0, data = d)}. \code{semireg()}
#' (lme4) has no such structures and refuses them.
#' @section Smooth terms in the formula:
#' Smooths can be written in the model formula, as for \code{mgcv::gam}, next to fixed and lme4 random terms:
#' \code{y ~ A + s(x, by = A) + (1 | Block)}. Each smooth is set up by mgcv (bases, knots, identifiability
#' constraints) and split, as in \pkg{gamm4}, into an unpenalised part, which is added to the fixed effects as
#' ordinary terms, and penalised parts, each a block of random effects with one variance. The fixed terms are
#' added automatically (terms already written are not doubled), so a smooth by a factor cannot lose its group
#' slopes:
#' \tabular{lll}{
#'   \strong{Written} \tab \strong{Meaning} \tab \strong{Fixed terms added} \cr
#'   \code{s(x)}, \code{s(x, bs = "cr", k = 12)} \tab one curve \tab \code{x} \cr
#'   \code{s(x, by = f)} \tab a curve per level of \code{f}, a variance each (\code{id = 1}: one shared) \tab \code{f + f:x} \cr
#'   \code{s(x, by = z)}, \code{z} numeric \tab varying coefficient \eqn{f(x) z} \tab \code{z + z:x} \cr
#'   \code{s(x, f, bs = "fs")} \tab random curves per level, one variance \tab none \cr
#'   \code{s(x1, x2)} \tab isotropic surface (thin plate) \tab \code{x1 + x2} \cr
#'   \code{s(x, bs = "os", k = 10)} \tab O'Sullivan spline with \code{k} interior knots (1.x \code{smZ(x, k = 10)}) \tab \code{x} \cr
#'   \code{s(x1, x2, bs = "ztps", k = 6)} \tab low-rank thin plate with \code{k} knots (1.x \code{smZ(cbind(x1, x2), type = "Ztps", k = 6)}) \tab \code{x1 + x2} \cr
#'   \code{s(x, bs = "user", xt = list(basis = f))} \tab a basis of your own (see \code{\link{semireg}}) \tab \code{x} \cr
#'   \code{t2(x1, x2)} \tab tensor-product surface, a variance per penalty \tab \code{x1 + x2 + x1:x2} \cr
#'   \code{s(x, bs = "cs")}, \code{"ts"} \tab shrinkage smooths (no unpenalised part) \tab none \cr
#'   \code{s(x, f)} \tab common curve + a deviation curve per level of \code{f}, one variance for the deviations \tab \code{x + f + f:x} \cr
#'   \code{s(x, f1:f2)} \tab the same with the cells of \code{f1:f2} \tab \code{x + f1:f2 + f1:f2:x} \cr
#'   \code{s(x, f1*f2)} \tab common curve + deviation curves for \code{f1}, \code{f2} and \code{f1:f2}, a variance each \tab \code{x + f1*f2 + f1:x + f2:x + f1:f2:x} \cr
#'   \code{s(x1, x2, f)} \tab common surface + a deviation surface per level \tab \code{x1 + x2 + f + f:x1 + f:x2} \cr
#' }
#' A factor term among the arguments of \code{s()} gives this ANOVA-like split (not an mgcv form): the deviation
#' curves of a factor term are random effects with one variance, so \code{varcomp()} shows how much the curves differ
#' by \code{f1}, by \code{f2} and by their interaction, and a variance of zero means the curves of that term have the
#' same shape (their levels still differ by the fixed terms). The pieces are set up without constraints between them:
#' the mixed model separates them by their variances, as nested random effects. Each level's curve is the fixed part
#' plus the common curve plus its deviations.
#' The fits equal \code{gam(..., method = "REML")} for gaussian models (with \code{s(g, bs = "re")} for a random
#' intercept), and \code{semipred()} and \code{predictmeans()} give the curves, means and their standard errors of
#' \code{predict.gam()}. The variables are used as they are (not centred or scaled). Tensor products: \code{t2(x1, x2)},
#' as in \code{\link{semireg}}
#' (\code{te()} is fitted as \code{t2()}; \code{ti()} is not available).
#' @usage
#' semireg_tmb(formula, data, family = gaussian(), ziformula = ~0,
#'         dispformula = ~1, weights = NULL, offset = NULL, contrasts = NULL, na.action,
#'         se = TRUE, verbose = FALSE, doFit = TRUE, control = glmmTMB::glmmTMBControl(),
#'         REML = TRUE, start = NULL, map = NULL, sparseX = NULL, ...)
#' @param formula A two-sided linear formula object describing both the fixed-effects and random-effects part of the
#'   model, with the response on the left of a ~ operator and the terms, separated by + operators, on the right.
#'   Random-effects terms are distinguished by vertical bars ("|") separating expressions for design matrices from
#'   grouping factors.
#' @param data data frame (tibbles are OK) containing model variables. Not required, but strongly recommended; if
#'   \code{data} is not specified, downstream methods such as prediction with new data
#'   (\code{predict(fitted_model, newdata = ...)}) will fail. If it is necessary to call \code{glmmTMB} with model
#'   variables taken from the environment rather than from a data frame, specifying \code{data=NULL} will suppress the
#'   warning message.
#' @param family a family function, a character string naming a family function, or the result of a call to a family
#'   function (variance/link function) information. See \code{\link{family}} for a generic discussion of families or
#'   \code{\link[glmmTMB]{family_glmmTMB}} for details of \code{glmmTMB}-specific families.
#' @param ziformula a \emph{one-sided} (i.e., no response variable) formula for zero-inflation combining fixed and
#'   random effects: the default \code{~0} specifies no zero-inflation. Specifying \code{~.} sets the zero-inflation
#'   formula identical to the right-hand side of \code{formula} (i.e., the conditional effects formula); terms can also
#'   be added or subtracted. \strong{When using \code{~.} as the zero-inflation formula in models where the conditional
#'   effects formula contains an offset term, the offset term will automatically be dropped}. The zero-inflation model
#'   uses a logit link.
#' @param dispformula a \emph{one-sided} formula for dispersion containing only fixed effects: the default \code{~1}
#'   specifies the standard dispersion given any family. The argument is ignored for families that do not have a
#'   dispersion parameter. For an explanation of the dispersion parameter for each family, see \code{\link{sigma}}. The
#'   dispersion model uses a log link. In Gaussian mixed models, \code{dispformula=~0} fixes the residual variance to be
#'   0 (actually a small non-zero value), forcing variance into the random effects. The precise value can be controlled
#'   via \code{control=glmmTMBControl(zero_dispval=...)}; the default value is \code{sqrt(.Machine$double.eps)}.
#' @param weights weights, as in \code{glm}. Not automatically scaled to have sum 1.
#' @param offset offset for conditional model (only).
#' @param contrasts an optional list, e.g., \code{list(fac1="contr.sum")}. See the \code{contrasts.arg} of
#'   \code{\link{model.matrix.default}}.
#' @param na.action a function that specifies how to handle observations
#' containing \code{NA}s.  The default action (\code{na.omit},
#' inherited from the 'factory fresh' value of
#' \code{getOption("na.action")}) strips any observations with any
#' missing values in any variables. Using \code{na.action = na.exclude}
#' will similarly drop observations with missing values while fitting the model,
#' but will fill in \code{NA} values for the predicted and residual
#' values for cases that were excluded during the fitting process
#' because of missingness.
#' @param se whether to return standard errors.
#' @param verbose whether progress indication should be printed to the console.
#' @param doFit whether to fit the full model, or (if FALSE) return the preprocessed data and parameter objects, without
#'   fitting the model.
#' @param control control parameters, see \code{\link[glmmTMB]{glmmTMBControl}}.
#' @param REML whether to use REML estimation rather than maximum likelihood. Gaussian fits use REML by default; for
#'   other families the default is maximum likelihood (Laplace), as \code{glmer}, unless \code{REML = TRUE} is given.
#'   (Before 2.0 the default never reached glmmTMB, so gaussian fits were maximum likelihood.)
#' @param start starting values, expressed as a list with possible components \code{beta}, \code{betazi}, \code{betad}
#'   (fixed-effect parameters for conditional, zero-inflation, dispersion models); \code{b}, \code{bzi} (conditional
#'   modes for conditional and zero-inflation models); \code{theta}, \code{thetazi} (random-effect parameters, on the
#'   standard deviation/Cholesky scale, for conditional and z-i models); \code{psi} (extra family parameters, e.g.,
#'   shape for Tweedie models).
#' @param map a list specifying which parameter values should be fixed to a constant value rather than estimated.
#'   \code{map} should be a named list containing factors corresponding to a subset of the internal parameter names (see
#'   \code{start} parameter). Distinct factor values are fitted as separate parameter values, \code{NA} values are held
#'   fixed: e.g., \code{map=list(beta=factor(c(1,2,3,NA)))} would fit the first three fixed-effect parameters of the
#'   conditional model and fix the fourth parameter to its starting value. In general, users will probably want to use
#'   \code{start} to specify non-default starting values for fixed parameters. See \code{\link[TMB]{MakeADFun}} for more
#'   details.
#' @param sparseX a named logical vector containing (possibly) elements named "cond", "zi", "disp" to indicate whether
#'   fixed-effect model matrices for particular model components should be generated as sparse matrices, e.g.
#'   \code{c(cond=TRUE)}. Default is all \code{FALSE}
#' @param ... Not used: arguments removed in 2.0 (\code{smoothZ}, \code{prt}, \code{predict_info}) stop with their 2.0
#'   spelling;
#'   nothing is printed during the fit (\code{print(fit$semer)}).
#' @section Zero inflation (glmmTMB):
#' For a \code{glmmTMB} fit with zero inflation (\code{ziformula}) the means are those of the conditional (count)
#' part, \eqn{\mu}, as \code{emmeans} and \code{predict(type = "conditional")} give, not the overall mean
#' \eqn{(1 - \pi)\mu} (\eqn{\pi} the probability of an extra zero); ratios are of these means, and equal the
#' ratios of overall means only when \eqn{\pi} is the same. A message says so and \code{settings$component} is
#' \code{"conditional"}. The two can order treatments differently when \eqn{\pi} differs between them.
#' \code{mean_type = "overall"} (\code{predictmeans()}, \code{covariatemeans()}, \code{semipred()}) gives the overall
#' means and their ratios.
#' @return
#' A list of class \code{semireg}, as for \code{\link{semireg}}: \code{print()} shows the formula, the smooth terms
#' (with the \code{smooth}, \code{term} and \code{covariate} values that \code{\link{semipred}} takes for
#' \code{sm_term} and \code{covariate}), the fixed effects, other variance components and any advice;
#' \code{summary()}, \code{tidy()} and the extractors (\code{coef()}, \code{vcov()}, \code{VarCorr()}, ...) are those
#' described there. Notes on the fit are in \code{attr(, "advice")} (\code{\link{advice}}). Its elements:
#' \item{semer}{The fitted \code{glmmTMB} model.}
#' \item{call}{The call of \code{semireg_tmb()}.}
#' \item{data}{A data.frame with generated variables in the fitting.}
#' \item{fomul_vars}{Name of variables in the formula of semireg_tmb model.}
#' \item{sm_vars}{Names of the variables of the smooths.}
#' \item{cov_lst}{Covariance matrix list for each smooth term.}
#' \item{u_lst}{Random effects list for each smooth term.} 
#' \item{CovMat}{Covariance matrix for all smooth terms.}
#' \item{Cov_ind}{Covariance matrix index for each smooth term.}
#' \item{Cov_indN}{Covariance matrix index for each smooth term of several blocks (e.g. \code{s(x, by = f)}).}
#' \item{df}{Degree of freedom of all random terms.}
#' \item{tmbf}{The glmmTMB model result using doFit=FALSE.}
#' @references
#' Wand, M.P. and Ormerod, J.T. (2008). On semiparametric regression with O'Sullivan penalized splines. \emph{Australian
#' and New Zealand Journal of Statistics.} \bold{50}, 179-198.
#' @seealso \code{\link{semireg}}, \code{\link{anova.semireg}}, \code{\link{semipred}}, \code{\link{varcomp}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examplesIf requireNamespace("glmmTMB", quietly = TRUE)
#' library(predictmeans)
#' ## Counts with extra zeros: curves of two treatments, a random site effect, a negative
#' ## binomial with zero inflation; the rate ratio of the curves along x and where it differs
#' ## from 1
#' set.seed(5)
#' cn <- expand.grid(x = seq(0, 3, length = 30), trt = factor(c("ctl", "trt")), site = factor(1:8))
#' cn$y <- rnbinom(nrow(cn), size = 3,
#'                 mu = exp(1 + sin(cn$x) + (cn$trt == "trt")*0.5*cn$x + rnorm(8, 0, 0.3)[cn$site]))
#' cn$y[runif(nrow(cn)) < 0.1] <- 0
#' fc <- semireg_tmb(y ~ s(x, by = trt, bs = "os", k = 6) + (1 | site), ziformula = ~ 1,
#'                   family = glmmTMB::nbinom2, data = cn)
#' rr <- semipred(fc, "trt", "x", contr = c("trt", "ctl"), band = "simultaneous")
#' attr(rr$pred_df, "significant")
#' predictmeans(fc, "trt", covariate = c(x = 1.5))$means
#' \donttest{
#' ## Repeated measures: curves over time, AR(1) correlation within subjects (the residual
#' ## covariance, dispformula = ~0); means at a time with Satterthwaite df
#' set.seed(7)
#' d <- expand.grid(t = 1:8, id = factor(1:12))
#' d$A <- factor(rep(c("a1", "a2", "a3"), each = 32))
#' d$y <- sin(d$t/3) + rnorm(12, 0, 0.4)[d$id] +
#'   unlist(lapply(1:12, function(i) as.numeric(stats::arima.sim(list(ar = 0.6), 8, sd = 0.4))))
#' d$tf <- factor(d$t)
#' fa <- semireg_tmb(y ~ s(t, by = A, bs = "os", k = 4) + (1 | id) + ar1(tf + 0 | id),
#'                   dispformula = ~0, data = d)
#' predictmeans(fa, "A", covariate = c(t = 4), adj = "none")$pairs
#' varcomp(fa)
#'
#' ## Binary responses with a random intercept per child (HRW::indonRespir)
#' if (requireNamespace("HRW", quietly = TRUE)) {
#'   data(indonRespir, package = "HRW")
#'   fb <- semireg_tmb(respirInfec ~ s(age, bs = "os", k = 10) + vitAdefic + female + height +
#'                       stunted + visit2 + visit3 + visit4 + visit5 + visit6 + (1 | idnum),
#'                     family = binomial, data = indonRespir)
#'   semipred(fb, "age", "age")$plt
#' }
#' }
#' @name semireg_tmb
NULL

#' @export
semireg_tmb <- function(formula, data, family = gaussian(), ziformula = ~0, dispformula = ~1, weights = NULL, offset = NULL, contrasts = NULL, na.action, se = TRUE,
                        verbose = FALSE, doFit = TRUE, control = glmmTMB::glmmTMBControl(), REML = TRUE,
                        start = NULL, map = NULL, sparseX = NULL, ...)
{
  # arguments removed in 2.0 stop with their 2.0 spelling (R/defunct.R)
  pm_defunct("semireg_tmb", match.call(), strict = TRUE, formals_of = formals(sys.function()))
  pm_need("glmmTMB", "semireg_tmb()")      # (in Suggests since 2026-12-10)
  mc <- match.call()
  mc[[1]] <- pm_semireg_tmb
  eval(mc, parent.frame())
}

## The fit of semireg_tmb(). The package's own refits call it with the
## smooth blocks of the fit already built ('smoothZ') and predict_info = FALSE.
pm_semireg_tmb <- function(formula, data, family = gaussian(), smoothZ = list(), ziformula = ~0, dispformula = ~1,
                           weights = NULL, offset = NULL, contrasts = NULL, na.action, se = TRUE,
                           verbose = FALSE, doFit = TRUE, control = glmmTMB::glmmTMBControl(), REML = TRUE,
                           start = NULL, map = NULL, sparseX = NULL, predict_info=TRUE)
{
  pm_need("glmmTMB", "semireg_tmb() fits")
  mc <- match.call()
  mc[[1]] <- as.name("semireg_tmb")
  env <- parent.frame()
  formula <- pm_sr_formula(formula, env)
  mc$formula <- formula
  # a family named without glmmTMB attached (family = nbinom1): found in
  # glmmTMB, as 1.x did (the call is evaluated in the caller's environment)
  if (!is.null(mc$family)) {
    mc$family <- tryCatch(eval(mc$family, env), error = function(e) eval(mc$family, asNamespace("glmmTMB")))
  }
  # data, smooth designs and the formula with placeholders (R/semireg-engine.R);
  # no centring for glmmTMB fits
  st <- pm_sr_setup(mc, data, substitute(smoothZ), env)

  glmmTMBcall <- mc 
  glmmTMBcall[[1]] <- quote(glmmTMB::glmmTMB)
  glmmTMBcall <- glmmTMBcall[!names(glmmTMBcall) %in% c("smoothZ", "predict_info")]
  # REML: the call has only the arguments given, so the default REML = TRUE
  # never reached glmmTMB (1.x too): gaussian fits were ML. REML for
  # gaussian families, as documented and as semireg(); other families keep
  # glmmTMB's ML (Laplace), as glmer, unless REML = TRUE is given
  if (is.null(mc$REML)) {
    fam <- if (is.null(mc$family)) stats::gaussian() else mc$family
    if (is.character(fam)) fam <- get(fam, mode = "function", envir = env)
    if (is.function(fam)) fam <- fam()
    if (is.list(fam) && identical(fam$family, "gaussian")) glmmTMBcall$REML <- TRUE
  }
  if (!length(st$Zt)) return(eval.parent(glmmTMBcall))
  glmmTMBcall$subset <- glmmTMBcall$weights <- glmmTMBcall$offset <- NULL   # (rows chosen in pm_sr_setup())
  glmmTMBcall[names(st$rows)] <- st$rows

  # the structure without fitting, the smooth designs in Z, one fit
  fit <- pm_sr_fit_tmb(glmmTMBcall, st, env)
  semer <- fit$semer
  tmbf <- fit$tmbf
  
  info <- NULL
  if (predict_info) {
    re <- pm_re_terms(semer)
    Z <- getME(semer, "Z")
    # random effects in the column order of Z (getME(, "b") also holds the
    # zero-inflation ones, after these)
    uHat <- getME(semer, "b")[seq_len(ncol(Z))]
    if (all(vapply(re, function(tm) length(tm$comps) == 1, logical(1)))) {
      names(uHat) <- names(unlist(ranef(semer)$cond))   # same order then
    }
    X <- getME(semer, "X")
    family_n <- semer$modelInfo$family$family
    w <- if (family_n == "gaussian") tmbf$data.tmb$weights else {
      # the information weights 1/Var(working response | b) (pm_working_tmb(),
      # checked against simulate()), times sigma^2: pm_sr_info() works
      # relative to sigma^2 and semipred() multiplies by it, and for families
      # whose sigma() is not a residual SD (negative binomial: theta; beta:
      # phi) the weights alone gave covariances off by that factor
      wk <- tryCatch(pm_working_tmb(semer), error = function(e) NULL)
      w_info <- if (!is.null(wk)) 1/wk$resvar else {
        fam <- semer$modelInfo$family
        eta <- as.vector(cbind(X, Z) %*% c(pm_sr_beta(semer), uHat))
        w0 <- as.vector(fam$mu.eta(eta)^2/fam$variance(fam$linkinv(eta))) * tmbf$data.tmb$weights
        if (length(tmbf$data.tmb$size) > 0) w0 <- w0 * tmbf$data.tmb$size
        w0
      }
      stats::sigma(semer)^2 * w_info
    }
    u_ind <- vapply(re, function(tm) length(tm$cols), numeric(1))
    names(u_ind) <- vapply(re, `[[`, "", "group")
    # zero inflation: the working weights of the count part alone ignore the
    # extra zeros (covariances 5-20% too small); the covariance of (beta, b)
    # given the other parameters is then taken from TMB's joint precision
    Vzi <- if (is.null(pm_zi_component(semer))) NULL else pm_tmb_cond_cov(semer, ncol(Z)) / stats::sigma(semer)^2
    info <- pm_sr_info(X, Z, pm_tmb_lambda(semer, re), w, uHat, u_ind, names(st$Zt), V = Vzi)
  }
  mi <- semer$modelInfo
  # prior weights and offset of the rows used, for refits (anova(), varcomp()
  # tests): before 2.0.0 they were left out, so the LRT compared a weighted
  # fit with an unweighted one. The offset is the whole offset from TMB's
  # data (the call's plus the formula's offset() terms; pm_sr_refit() drops
  # those terms): model.offset() of glmmTMB's frame counts the call's offset
  # twice (columns "offset(o)" and "(offset)").
  w_fit <- tmbf$data.tmb$weights
  off_fit <- as.numeric(tmbf$data.tmb$offset)
  refit <- list(engine = "glmmTMB", formula = st$formula, data = st$data, smoothZ = st$smoothZN,
                family = mi$family, ziformula = mi$allForm$ziformula, dispformula = mi$allForm$dispformula,
                REML = isTRUE(mi$REML), weights = if (any(w_fit != 1)) w_fit,
                offset = if (length(off_fit) && any(off_fit != 0)) off_fit)
  pm_sr_result(semer, st, mc, info, list(tmbf = tmbf, refit = refit))
}
