#' Predicted Means, Pairwise Comparisons and LSDs
#'
#' @description
#' Predicted means, their standard errors (SE), standard errors of differences (SED) and least significant
#'   differences (LSD) for \code{aov}, \code{lm}, \code{glm}, \code{gls}, \code{lme}, \code{lmer}, \code{glmer},
#'   \code{glmmTMB}, \code{gam} and \code{semireg} fits (also ordinal, categorical, survival, \code{mmrm},
#'   \code{betareg},
#'   \code{scam}, \pkg{sommer}, dwreml and Bayesian fits, and other classes through \pkg{emmeans}), with pairwise
#'   comparisons, letters and permutation tests. Plots are drawn from the result with \code{\link{autoplot.predictmeans}}, report tables with
#'   \code{\link{pm_publish}}; \code{\link{advice}} reads the cautions made for this fit and data.
#' @usage
#' predictmeans(model, modelterm, data=NULL, adj=NULL, atvar=NULL,
#'   conf_level=0.95, covariate=NULL, meandecr=NULL, letter_ci=FALSE, trans = I,
#'   permlist=NULL,
#'   ncore=1, cov_reduce=mean, exclude=NULL, vcov_adjust=TRUE,
#'   weights=c("equal", "proportional", "outer", "cells", "flat", "rows"),
#'   df_method=c("auto", "Kenward-Roger", "Satterthwaite", "containment",
#'     "between-within", "KR-expected", "KR-average", "inner-outer", "residual"),
#'   vcov=NULL,
#'   equivalence=NULL, equivalence_scale=c("comparison", "response", "ratio"),
#'   bias_adjust=FALSE, sigma=NULL, average=c("link", "response"),
#'   mean_type=c("conditional", "overall", "prob", "mean_class", "prob_diff", "link"),
#'   pairwise=NULL, ...)
#' @param model A fitted model: \code{lm}, \code{aov} (also with \code{Error()}), \code{glm}, \code{gls}, \code{lme},
#'   \code{lmer}, \code{glmer}, \code{glmmTMB}, \code{mgcv::gam}, \code{\link{semireg}}; for ordinal and multinomial
#'   responses \code{MASS::polr}, \code{ordinal::clm}, \code{ordinal::clmm}, \code{VGAM::vglm} and
#'   \code{nnet::multinom}. Other classes: see \code{\link{pm_coef}}; Bayesian fits: \code{\link{pm_draws}}.
#'   \code{aov} fits with \code{Error()} and \code{semireg} fits have rules of their own, in the section
#'   \emph{Models with strata or smooths}. Fits of several responses (\code{lm(cbind(y1, y2) ~ ...)}, \code{vglm}):
#'   the section \emph{Several responses}.
#' @param modelterm Name (in "quotes") for indicating which factor term's predicted mean to be calculated:
#'   factors of the model joined by ":", e.g. "A" or "A:B". A combination of factors that is not a term of the
#'   model can be asked for too (e.g. "A:B" for \code{y ~ A + B}): its means are the sums of the factors' effects
#'   that the model implies (a note says so), which gives a table of predictions for every combination, also
#'   those without data. Covariates are set with \code{covariate}.
#' @param data The data used to fit the model; needed in some cases, e.g. when a variable is transformed in the
#'   model formula. Without it the data are read again from the model's call or the formula's environment and
#'   checked against the fit (every term, e.g. \code{log(x)}, \code{factor(b)}, \code{poly(x, 2)}): if they changed
#'   after the fit, the call stops; refit, or give the fit's data here.
#' @param atvar Factor(s) of \code{modelterm} within whose levels the pairs are compared (one or two names, or
#'   \code{"A:B"}); each level is a family for \code{adj}, and the LSDs are those of the pairs within it.
#' @param adj Pairwise comparisons and the method for adjusting their p-values: "none", "tukey", "holm", "hochberg",
#'   "hommel", "bonferroni", "BH", "BY", "fdr", "sidak", "scheffe", "mvt", or with \code{permlist} "westfall" (upper or
#'   lower case). \code{NULL} (the default): no comparisons; \code{print()} and \code{summary()} then give the SED and
#'   LSD, no tests. See the section \emph{Pairwise comparisons}.
#' @param conf_level The confidence level of the confidence limits; the tests, LSDs and letters are at the
#'   significance level \code{1 - conf_level}. The default is 0.95 (\code{level = 0.05} before 2.0).
#' @param covariate The values of covariates at which the means are predicted: a named list or vector, e.g.
#'   \code{list(x = 2, z = 0.3)} (covariates not named are at their means), or an unnamed numerical vector with one
#'   value for each covariate of the model, in their order. The default values are the means of the covariates
#'   (see \code{cov_reduce}). For means along the values of a covariate use \code{\link{covariatemeans}}.
#' @param meandecr Logical: order the letters of \code{mean_table} by decreasing (\code{TRUE}) or increasing
#'   (\code{FALSE}) means. The default \code{NULL} keeps the order of the factor levels.
#' @param letter_ci A logical variable to indicate printed letters for multiple comparisons by whether or not the
#'   comparison intervals of the means overlap (the default is FALSE). The comparison intervals are mean
#'   \eqn{\pm c\,SE} with \eqn{c = t \times SED/(SE_1 + SE_2)}, averaged over the pairs compared, so that two means
#'   differ at \code{1 - conf_level} when their intervals do not overlap: 83.4\% intervals for independent means with
#'   equal
#'   SEs and a 5\% test, wider when the SEs differ, narrower when the means are correlated as in most mixed
#'   models (Goldstein and Healy, 1995; Maghsoodloo and Huang, 2010; Afshartous and Preston, 2010). They are shown
#'   as LL and UL in \code{mean_table}, labelled with their level, and the note under the table says how many
#'   pairs are judged differently by their own tests when the SEDs differ. The comparisons are at the significance
#'   level \code{1 - conf_level} (default 0.05), \code{adj} is "none", and with \code{atvar} the letters compare the
#'   means
#'   within each \code{atvar} group. (Before 2.0 the intervals were 83.4\% confidence intervals whatever the
#'   design, and \code{level} set their level, 0.166 by default.) The comparison intervals are in every result:
#'   columns \code{comparison.low} and \code{comparison.high} of \code{means}, and
#'   \code{autoplot(interval = "comparison")}.
#' @param trans Usually not needed: the back-transformation is found from the model, and a message names it. Give a
#'   function for a transformation predictmeans cannot see (\code{trans = function(x) 10^x} for a response transformed
#'   before fitting), or \code{trans = I} for no back-transformation. See the section \emph{Back-transformed means}.
#' @param \dots Not used: arguments removed in 2.0 (e.g. \code{level}, \code{Df}, \code{plot}, \code{plot_args},
#'   \code{plottitle} as an argument of its own) stop with their 2.0 spelling (see \code{vignette("migrating")});
#'   other names are an error.
#' @param permlist A list from \code{\link{permmodels}}: the pairs are then tested by permutation, with p-value
#'   \eqn{(b + 1)/(B + 1)} (\eqn{b} of the \eqn{B} permuted statistics at least as extreme as the observed one), and
#'   \code{df_method} is not used. With the result of \code{permmodels(method = "freedman-lane")} (\code{lm} and
#'   \code{aov}
#'   models), each pair is tested by Freedman-Lane permutations of the model in which that pair's means are equal.
#'   With a \code{permlist}, \code{vcov_adjust} is not used: the observed t statistics are compared with those of the
#'   permuted refits, which use the unadjusted covariance. The confidence limits of each mean are the model's t
#'   limits at \code{conf_level} (the permutation tests are of the comparisons; before 2.0, mean +/- 2 SE).
#' @param ncore Number of cores for parallel computing when \code{permlist != NULL}, the default value is 1 (before
#'   predictmeans 2.0: 3). Results are the same for any \code{ncore}.
#' @param cov_reduce How covariates that are not varied are handled when building the predicted means: a function such
#'   as
#'   \code{mean} (the default) or \code{median}, or \code{"average"} to average the predictions over the
#'   observed covariate values (e.g. means adjusted for a spatial smooth in a \code{gam}). See \code{\link{Kmatrix}}.
#' @param exclude For \code{gam} models: smooth terms to leave out of the predictions. The default excludes
#'   random-effect
#'   smooths. See \code{\link{Kmatrix}}.
#' @param vcov_adjust For models fitted by REML (\code{lmer}, \code{lme}, \code{gls}) with Kenward-Roger df: if
#'   \code{TRUE} (the default), standard errors use the Kenward-Roger
#'   adjusted covariance matrix of the fixed effects, as SAS \code{DDFM=KR} and \pkg{emmeans} do, to go with the
#'   Kenward-Roger degrees of freedom. \code{FALSE} uses the unadjusted covariance and reproduces results of
#'   predictmeans 1.x. For gaussian \code{semireg} fits it applies to the pairs (fixed-effect contrasts). It has no
#'   effect for other models.
#' @param weights How the cells of the factors that are not in \code{modelterm} are weighted when averaging over them:
#'   \code{"equal"} (the default), \code{"proportional"}, \code{"outer"}, \code{"cells"}, \code{"flat"},
#'   \code{"rows"}, or your own weights. See the section \emph{Averaging over the other factors}.
#' @param df_method Denominator degrees of freedom: a method, or one number (a fixed df, \code{Df} before 2.0), e.g.
#'   \code{df_method = 10}. \code{"auto"} (the default) takes the most reliable method for the model class. See the
#'   section \emph{Degrees of freedom}.
#' @param vcov Optional covariance of the coefficients to use instead of the model's. For \code{lm}, \code{aov}
#'   and \code{glm} models: \code{"HC0"}, \code{"HC1"}, \code{"HC2"} or \code{"HC3"} (heteroscedasticity-consistent,
#'   as \code{sandwich::vcovHC()}), or a one-sided formula naming a cluster variable of the data, e.g. \code{~ Block}
#'   (cluster-robust CR1, as \code{sandwich::vcovCL()}, with t tests on the number of clusters minus one df:
#'   with the residual df a 5\% test rejected 12.9\% of true nulls with 6 clusters and 8.8\% with 10, with
#'   clusters - 1 df 6.9\% and 5.8\%; \code{df_method = "residual"} keeps the residual df). For any model: a covariance
#'   matrix of the coefficients, or
#'   a function that returns one from the model (for mixed models e.g. from the \pkg{clubSandwich} package). Otherwise
#'   the
#'   degrees of freedom stay those of the model (the residual df; for \code{lmer} Kenward-Roger or Satterthwaite df
#'   computed from the model), and \code{vcov_adjust} is not used. With a \code{permlist}, \code{vcov} is not used
#'   (for robust permutation tests see \code{permmodels(robust = TRUE)}). The default \code{NULL} uses the model's
#'   covariance; for \code{gam} fits of non-gaussian families it is \code{vcov(fit, unconditional = TRUE)}, corrected
#'   for the estimated smoothing parameters (the rule of \code{semipred()}; curves under-covered without it in
#'   simulations of binary data). \code{options(predictmeans.semi_unconditional = TRUE)} or \code{FALSE} sets it for
#'   every family; \code{vcov = vcov(fit)} gives mgcv's default covariance.
#' @param equivalence Optional equivalence margins for equivalence tests (two one-sided t tests, TOST) of the
#'   differences: a positive number \eqn{d} (equivalence region \eqn{-d} to \eqn{d}) or \code{c(lower, upper)}, on the
#'   scale of the comparisons (the link scale for GLMs: e.g. log ratios). The TOST p-value is the larger of the two
#'   one-sided p-values; below \code{1 - conf_level}, the difference lies within the margins (as emmeans'
#'   \code{test(..., side = "equivalence")}). Not adjusted for multiplicity; with a \code{permlist} it is t-based
#'   (normal-based in \code{contrastmeans}).
#'   \code{c(-d, Inf)} gives a non-inferiority test (one one-sided t test of H0: difference \eqn{\le -d}; the
#'   \code{p.equiv} column is its p-value) and \code{c(-Inf, d)} a non-superiority test; the printed note says
#'   which.
#' @param equivalence_scale The scale of \code{equivalence}: \code{"comparison"} (the default) the scale of the
#'   comparisons (the link scale of a GLM: log ratios, log odds ratios); \code{"ratio"} ratios for log, logit and
#'   Cox models (\code{c(0.8, 1.25)}, or \code{1.25} for 0.8 to 1.25; \code{c(0.8, Inf)} non-inferiority), tested
#'   as their logs, the note naming the ratio (odds ratio, hazard ratio); \code{"response"} differences of the
#'   back-transformed means (e.g. a risk difference within \code{c(-0.05, 0.05)}), tested by the \code{response} limits
#'   of the pairs: \code{p.equiv} is below \eqn{\alpha} exactly when the \eqn{1 - 2\alpha} limits lie within the
#'   margins. Not with a \code{permlist} or for Bayesian or class-probability fits.
#' @param bias_adjust Adjust the back-transformed means (non-identity link or \code{trans}) to be means on the
#'   response scale: \code{TRUE} gives \eqn{E\,h(\eta + u)}, \eqn{u \sim N(0, \sigma^2)}, the mean over the
#'   random effects (and, for a transformed response of a linear model, the residual error), computed by
#'   Gauss-Hermite quadrature, checked by a second rule and by adaptive integration where they differ (a wide
#'   \eqn{\sigma}): \eqn{\exp(\eta + \sigma^2/2)} for a log, \eqn{\eta^2 + \sigma^2} for a square root, a
#'   probability for a logit or probit. Where the mean does not exist it stops: the back-transformation has a pole
#'   (a reciprocal, however far from \eqn{\eta}) or leaves its domain within 38 SDs. \code{"taylor"} gives the
#'   second-order approximation \eqn{h(\eta) + \sigma^2 h''(\eta)/2} (emmeans'
#'   \code{bias.adjust}), which is too low for a log when \eqn{\sigma} is large and off for a logit. The
#'   response-scale SEs follow by the delta method, with \eqn{\sigma^2} taken as known. \code{FALSE} (the default): the
#'   back-transformed mean is that
#'   of a unit with all random effects zero, or the median for a transformed response. For \code{clmm} fits with
#'   \code{mean_type = "prob"} or \code{"mean_class"}, \code{TRUE} gives the class probabilities averaged over the
#'   random intercepts (population average; SEs include the random-effect variances; random slopes stop); the
#'   latent means and pairs are not changed.
#' @param sigma With \code{bias_adjust = TRUE}: the SD to adjust for. The default is the square root of the summed
#'   random-intercept variances (\code{glmer}, \code{glmmTMB}, \code{lme}), plus the residual variance for a
#'   transformed response of a linear (mixed) model. Random slopes of \code{glmer} and \code{glmmTMB} fits add
#'   \eqn{z'\Sigma z} for the mean's random-effect design \eqn{z} (e.g. \eqn{(1, \bar x)} for \code{(1 + x | g)}),
#'   so the SD can differ between means (the settings then hold one per mean); so do glmmTMB's \code{us()},
#'   \code{diag()}, \code{ar1()}, \code{cs()} and \code{rr()} terms. Give \code{sigma} for random slopes of
#'   \code{lme} fits, glmmTMB's \code{ou()}, \code{exp()}, \code{gau()} and \code{mat()} terms, a slope variable
#'   that is not in the fixed part (not in the reference grid), or to choose the components to average over.
#' @param average How means average over the other factors when they are back-transformed: \code{"link"} (the default;
#'   average on the link scale, then back-transform) or \code{"response"} (back-transform each cell of the reference
#'   grid, then average with the same weights, as emmeans' \code{regrid()}: the mean of the response, e.g. a mean
#'   count). Both change only the \code{response} columns of \code{means}; the printed tables and the \code{pairs}
#'   stay on the link scale. With \code{"response"}, cells that cannot be estimated (combinations that do not occur
#'   when factors are confounded in the data) are left out of the average, with a warning, as on the link scale.
#' @param mean_type Which mean, for models that have more than one:
#'   \code{"conditional"} (the default) or \code{"overall"} for zero-inflated and hurdle models (section
#'   \emph{Zero inflation}); \code{"prob"}, \code{"mean_class"}, \code{"prob_diff"} or \code{"link"} for ordinal and
#'   multinomial models (section \emph{Class probabilities}); \code{"lp2"}, \code{"lp3"}, ... for \code{gam} fits with
#'   several linear predictors: the means of that predictor (e.g. the standard deviation of \code{gaulss} on mgcv's
#'   "logb" scale, the presence predictor of \code{ziplss}) on its own scale, not back-transformed (also in
#'   \code{covariatemeans()}). For other models the argument is ignored.
#' @param pairwise Deprecated: \code{adj} asks for the comparisons. \code{TRUE} is \code{adj = "none"}
#'   when no \code{adj} is given; \code{FALSE} hides the p-value matrices and letters of comparisons asked for by
#'   \code{atvar} or \code{permlist}. Gives a message once per session.
#' @section Pairwise comparisons:
#' A method in \code{adj} compares the pairs and shows the p-value matrices (t values above the diagonal) and the letter
#' groups. \code{atvar}, \code{permlist} and \code{letter_ci} also ask for comparisons, unadjusted unless \code{adj} is
#' given.
#'
#' \emph{Methods.} "sidak", "scheffe" (rank of the family: number of means - 1) and "mvt" (single-step multivariate t,
#' the exact counterpart of SAS \code{ADJUST=SIMULATE}; needs package \pkg{mvtnorm}) are as in \pkg{emmeans}. Adjusted
#' p-values use each pair's own df (as SAS \code{ADJDFE=ROW}; SAS's default \code{ADJDFE=SOURCE} uses the df of the
#' term's F test instead, which differs when the pairs' df differ). Confidence limits that agree with the adjusted
#' p-values are in the columns \code{adj.conf.low} and \code{adj.conf.high} of \code{pairs}.
#'
#' \emph{With \code{permlist}}, "tukey" and "mvt" give the single-step max-|t| adjustment of the permutation p-values
#' (the permutation version of Tukey's test: each pair's |t| is compared with the largest |t| of the family in each
#' permuted data set), and "westfall" the step-down max-|t| of Westfall and Young (1993), which is uniformly more
#' powerful; both use the correlation between the comparisons. "westfall" needs \code{permlist}; "scheffe" is not
#' available with it.
#'
#' \emph{LSDs.} The printed LSDs go with the p-values: the SED times the critical value of the method, for the same
#' family of pairs (all pairs, or the pairs within a level of \code{atvar}): \emph{t} for "none", the studentized range
#' divided by \eqn{\sqrt{2}} for "tukey" (the HSD), \emph{t} at the adjusted level for "bonferroni" and "sidak", and the
#' Scheffe and multivariate \emph{t} values. So a difference is beyond its LSD exactly when its adjusted p-value is
#' below \code{1 - conf_level}. The step-wise methods ("holm", "hochberg", "hommel", "BH", "BY", "fdr") have no critical
#' value for all pairs: their LSDs are not adjusted and a note with the LSDs says so. (Before 2.0 only "bonferroni"
#' adjusted the LSDs, with all the pairs as family also with \code{atvar}.)
#'
#' \emph{Many means.} The \code{pairs} table (every difference, SE, df, p-value, adjusted p-value and limits) is made
#' whenever comparisons are asked for, and otherwise for up to 100 means. With more means (e.g. several hundred lines of
#' a breeding trial) and no comparison asked for, the means, their SEs and the SED and LSD summaries (maximum, minimum,
#' average) are computed from the covariance of the means, without a row per pair (300 means: about a second), and
#' \code{pairs} is \code{NULL}. No letter groups are made for more than 100 means;
#' \code{options(predictmeans.max_means = )} changes the limit of 100.
#' @section Averaging over the other factors:
#' A mean of \code{modelterm} averages the cells of the other factors of the model with these weights (the definitions
#' of \pkg{emmeans}; computed by \code{\link{Kmatrix}}):
#' \tabular{ll}{
#'   \code{"equal"} \tab equal weights (the default) \cr
#'   \code{"proportional"} \tab the frequencies of those cells in the data, the same for every mean, as SAS
#'     \code{LSMEANS / OM} \cr
#'   \code{"outer"} \tab products of each factor's own frequencies \cr
#'   \code{"cells"} \tab each mean weights the cells by their own frequencies \cr
#'   \code{"flat"} \tab equal weights over the non-empty cells \cr
#'   \code{"rows"} \tab the average over the data rows, each with its own other factors and covariates
#'     (G-computation) \cr
#'   your own \tab a named numeric vector over the levels of one factor averaged over, e.g.
#'     \code{c(L = 2, M = 1, H = 1)}, or a data frame of factor columns and a numeric \code{weight} \cr
#' }
#' The frequencies are cases (trials, the case weights of class responses, or the survey weights of a \code{svyglm} fit)
#' where a row holds several, else rows; see \code{\link{Kmatrix}} and \code{settings$weights_by}.
#'
#' \emph{Empty cells} are combinations of interacting factors without data (not those absent by design, as for nested
#' factors). With \code{"equal"}, a mean that averages over them is the average of its observed cells (as predictmeans
#' 1.x, and ASReml and Genstat with \code{PRESENT}), with a warning naming those means. Two such means average over
#' different cells, so their difference would also carry the effects of the other factors; a pair with such a mean is
#' therefore compared on the cells both means have (column \code{over} of \code{pairs}; NA, \code{over = "none"}, when
#' they have none). Only factors whose effects the two means share are matched: with \code{Sample_date/Farm} in the
#' model, two dates are not matched on farms (each date has its own farm effects), but two treatments at one date are.
#' In simulations comparing the averages rejected 8-78\% of true null hypotheses at the 5\% level when the other factor
#' had an effect, the common cells 4-6\%. \code{contrastmeans()} and \code{pm_joint()} do the same. A cell is a
#' combination of the factors of one interaction term: factors that do not interact do not make cells together, and a
#' combination of them without data is estimated by the (additive) model.
#'
#' \emph{Confounded factors} are two factors that share no term and do not occur in all combinations: a factor nested in
#' another only in the data, a spray volume used with one droplet size, each pasture on one farm. They have no mean over
#' all their combinations; the means then average over the combinations that exist, with a warning that names the two
#' factors. Three ways say what is wanted: the nesting in the formula (\code{G/T}) or the model without the factor that
#' adds nothing give the same means (equal weights over the combinations that exist); \code{weights = "cells"} weights
#' the combinations by their numbers of observations. See \code{vignette("missing-cells", package = "predictmeans")}.
#' @section Degrees of freedom:
#' The default and the other choices of \code{df_method} for each model class (another choice is ignored, with a
#' warning):
#' \tabular{lll}{
#'   \strong{Model} \tab \strong{\code{"auto"}} \tab \strong{Also available} \cr
#'   \code{lmer}, \code{lme}, \code{gls}; REML \tab \code{"Kenward-Roger"} \tab \code{"KR-expected"},
#'     \code{"KR-average"}, \code{"Satterthwaite"}, \code{"containment"}, \code{"between-within"} \cr
#'   \code{lmer}, \code{lme}, \code{gls}; ML \tab \code{"Satterthwaite"} \tab \code{"containment"},
#'     \code{"between-within"} \cr
#'   \code{glmer}, \code{glmmTMB}, \code{clmm} \tab \code{"inner-outer"} \tab \code{"residual"} (not \code{clmm});
#'     \code{glmer}: \code{"containment"}, \code{"between-within"} \cr
#'   \code{glm}: Poisson, binomial, negative binomial \tab z tests, \code{"asymptotic (z)"} \tab \code{"residual"} \cr
#'   \code{lm}, \code{aov}, other \code{glm}, \code{gam} \tab \code{"residual"} \tab \cr
#'   \code{gam}, \code{bam}, \code{scam} with random effects (\code{s(g, bs = "re")}, \code{"fs"}) \tab
#'     \code{"Satterthwaite"} \tab \code{"residual"} \cr
#'   dwreml \tab \code{"Kenward-Roger"} \tab \code{"KR-average"}, \code{"Satterthwaite"}, \code{"residual"} \cr
#' }
#' \code{"inner-outer"} is also available for \code{lmer} and \code{lme}, \code{"residual"} for \code{gls}. An
#' \code{aov} with \code{Error()} has the df of its strata, a \code{\link{semireg}} fit chooses its own (no
#' \code{df_method}), and so do other classes (see \code{\link{pm_coef}}).
#' \describe{
#'   \item{Kenward-Roger}{With adjusted standard errors (\code{vcov_adjust}), for any correlation and variance structure
#'     of \code{lme} and \code{gls}. It uses the observed information of the variance parameters, as SAS PROC MIXED
#'     \code{DDFM=KR}, and stays valid with missing values, where the expected information (\code{"KR-expected"}, as
#'     \pkg{pbkrtest} and \pkg{emmeans}) is not: in simulations F tests of repeated measures with missing values
#'     rejected 6\% of true hypotheses at the 5\% level with the observed information and 8.5\% with the expected. The
#'     two agree in balanced designs. For \code{gls} fits with an unstructured covariance the residual df rejected 16\%
#'     (24\% with missing values), Kenward-Roger 4-6\%. \code{"KR-average"} uses the average information of the REML
#'     iterations of Genstat and ASReml (Gilmour, Thompson and Cullis 1995) and gives Genstat's REML df; Genstat's SEDs
#'     are the unadjusted ones (\code{vcov_adjust = FALSE}).}
#'   \item{Satterthwaite}{The covariance of the variance parameters is from the Hessian of the REML (or ML)
#'     log-likelihood, as SAS and \pkg{lmerTest}. Its F tests are liberal when the covariance has several parameters.
#'     For
#'     ML \code{lme} and \code{gls} fits predictmeans before 2.0 used \pkg{nlme}'s or the residual df
#'     (\code{"containment"}): in simulations of ML \code{gls} fits with an unstructured covariance the residual df
#'     rejected 6.9\% (t) and 9.3-11.7\% (F) of true null hypotheses, Satterthwaite 5.5\% and 6.3-8.8\%; fit by REML for
#'     Kenward-Roger, which held 5\%.
#'
#'     \code{gam} fits with random effects: the variances are those of the random effects (with their expected REML
#'     information), as \code{"KR-expected"} of the same \code{lmer} model; the smoothing parameters of the other
#'     smooths are held at their estimates, as in \code{semireg()}, and for counts and binary data the working weights
#'     are taken as known. In simulated split plots with 4 blocks the residual df rejected 9.5-10\%
#'     of true null hypotheses about whole plots, these df 4.4-5.7\%. Not for the \code{gam} part of \code{gamm()} and
#'     \code{gamm4()}, which does not hold the random effects: residual df.}
#'   \item{containment}{The SAS \code{DDFM=CONTAIN} df: the smallest rank contribution to \eqn{[X Z]} of the random
#'     effects that contain \code{modelterm}, or the residual df when none does; all means and comparisons of the term
#'     share that df. For \code{lme} it is \pkg{nlme}'s df and for \code{gls} the residual df, as predictmeans 1.x. The
#'     unadjusted covariance is used unless \code{vcov_adjust = TRUE} is given.}
#'   \item{between-within}{The SAS \code{DDFM=BETWITHIN} df. The subject is the coarsest random-effect grouping
#'     (\code{lmer}, \code{lme}) or the grouping of the correlation structure (\code{gls}); an effect constant within
#'     subjects gets the between-subject df, and the others the df of their subject-by-effect interaction (for example
#'     Block x Variety in a split plot); with an unstructured covariance (\code{gls} with \code{corSymm}) and no random
#'     effects every effect gets the between-subject df, as in SAS. The unadjusted covariance is used unless
#'     \code{vcov_adjust = TRUE} is given.}
#'   \item{inner-outer}{The df of the level of the random effects at which each effect varies, \pkg{nlme}'s rule
#'     (Pinheiro and Bates 2000), computed from the design and extended to crossed random effects; a contrast gets the
#'     smallest df of the coefficients it uses, and the means of a term the df of the term. In simulations of GLMMs it
#'     rejected 6-8\% of true hypotheses for effects that vary between clusters, where the residual df (predictmeans
#'     1.x) rejected 8-15\%; \code{bootmodels()} is the check with few clusters.
#'
#'     Within clusters the cases count: the trials of aggregated binomial data and the case weights of \code{clmm}
#'     (\code{settings$df_cases}), so aggregated data and one row per case get the same df (counting rows rejected
#'     0-2.6\% in simulations, counting trials 3.7-4.3\%). Trials assume binomial variation within clusters: with
#'     overdispersion the model leaves out they were too liberal (9.25\%, rows 3.5\%). Count rows
#'     (\code{options(predictmeans.inner_outer_count = "rows")}, conservative; as SAS GLIMMIX DDFM=CONTAIN) or add an
#'     observation-level random effect (\code{(1 | obs)}, whose df count rows) when the trials of a row are not
#'     independent (plants in a pot, animals in a pen) or the fit's Pearson test suggests overdispersion; the advice
#'     \code{overdispersion_trials} says so for the fit (p < 0.2).}
#'   \item{asymptotic (z)}{\code{glm} models with a known dispersion, as \pkg{emmeans} and SAS GLIMMIX. The t tests with
#'     the residual df of predictmeans 1.x (\code{"residual"}) were conservative in simulations (0.3-4.5\% of true null
#'     hypotheses rejected at the 5\% level, z tests 3.6-5.7\%).}
#' }
#' The Kenward-Roger, Satterthwaite, containment and between-within df are checked against SAS PROC MIXED.
#' @section Models with strata or smooths:
#' \emph{\code{aov} with \code{Error()}} is analysed by strata, as Genstat's ANOVA: each comparison uses the mean
#' squares
#' of the strata it draws on, with Satterthwaite's df across strata (\code{settings$df_method} \code{"multistratum"});
#' standard errors of single means include the block stratum. With missing values in an orthogonal design (rows whose
#' response is \code{NA}, or a few combinations of the design factors absent) they are estimated as Genstat's ANOVA does
#' (the residual sum of squares of the lowest stratum made smallest; the residual df reduced) and the completed design
#' is
#' analysed by strata, with exact standard errors (Genstat's are those of the complete design); a message says that REML
#' (\code{lmer()} with the \code{Error()} terms as random effects) uses the information in all strata and is the better
#' analysis when plots are missing.
#'
#' \emph{\code{semireg} fits}: the means include the smooth terms (as \code{\link{semipred}}), at the covariates' means
#' or
#' at the values of \code{covariate} (a named vector, e.g. \code{c(construction.date = 1980)}); the result holds only
#' the
#' \code{means}, \code{pairs} and \code{settings} tables, with any \code{adj}. \code{weights}, \code{average},
#' \code{equivalence_scale} and, for zero-inflated \code{semireg_tmb()} fits, \code{mean_type = "overall"} work as for
#' other models (overall means: not over empty cells).
#' \itemize{
#'   \item Gaussian fits: t tests with Satterthwaite df for the combination of fixed and smooth coefficients (the means
#'     include the smooths' random effects; SAS gives such df to estimates that involve random effects), from the
#'     design's variance components and the residual with the smoothing parameters held at their estimates (as
#'     \code{semipred()}).
#'   \item Pairs that are contrasts of the fixed effects only (the smooths cancel) get the Kenward-Roger adjusted SEs
#'     and
#'     df of the REML mixed model, as an \code{lmer} fit, each such pair whatever the others
#'     (\code{vcov_adjust = FALSE}:
#'     unadjusted, Satterthwaite; \code{vcov()} of the result is the means' unadjusted covariance; \code{semipred()}
#'     differences of curves, which use the smooths, keep Satterthwaite).
#'   \item Generalized fits: the inner-outer df of the design's strata (the GLMM default; normal-based without random
#'     terms besides the smooths).
#'   \item \code{\link{contrastmeans}()} and \code{\link{pm_joint}()} take the fit or this result: the same rules
#'     for any contrast and for the joint test.
#'   \item A number in \code{df_method} sets the df of all means and pairs, and \code{equivalence} adds TOST p-values;
#'     \code{vcov}, \code{permlist}, \code{exclude}, \code{data}, other \code{mean_type} and \code{df_method} values
#'     stop
#'     with a message (they do not apply).
#' }
#' @section Back-transformed means:
#' \emph{Which function.} For a response transformed in the model formula (\code{log(y)}, \code{log(y + c)},
#' \code{log10(y)}, \code{log2(y)}, \code{log1p(y)}, \code{sqrt(y)}, \code{y^p}, \code{1/y}, \code{qlogis(y)},
#' \code{asin(sqrt(y))}, \code{\link{pm_boxcox}(y, lambda)}, \code{pm_yeojohnson(y, lambda)}) it is the exact inverse,
#' constant included (\code{log(y + 2)}: \code{exp(x) - 2}); for a model with a link (\code{glm}, \code{glmer},
#' \code{glmmTMB}) the inverse link. The means then come on both scales: \code{estimate} (model scale) and
#' \code{response} (original scale). A given \code{trans} replaces the one found: with a message for a link (before 2.0
#' it was silently replaced by the inverse link), with a warning when it is not the inverse of the formula's
#' transformation (\code{trans = exp} for \code{log(y + 2)}).
#'
#' \emph{What \code{response} is.} For a GLM the mean; for a GLMM the response of a typical cluster (random effects at
#' zero); for a transformed response the median of the response for one observation (a monotone transformation keeps the
#' median of the normal model scale; for \code{log(y)} also the geometric mean). \code{bias_adjust = TRUE} gives the
#' mean
#' in the last two cases. For means averaged over other factors this holds for each cell: the cells are averaged on the
#' model scale, then back-transformed (\code{average = "response"} averages the back-transformed cells).
#' \code{settings$back_transform} and \code{summary()} say which it is.
#'
#' \emph{Limits} on the response scale are the back-transformed model-scale limits, clipped to the values the response
#' can take (\code{sqrt(y)}, a sqrt link: not below 0); they are NA when the interval lies wholly outside those values
#' or
#' contains the pole of \code{1/y}, and \code{response.std.error} is NA for a mean outside them. Odd powers (\code{y^3},
#' \code{y^-1} = \code{1/y}) allow negative \code{y}.
#' @section Several responses:
#' \code{lm} and \code{aov} fits of \code{cbind(y1, y2, ...)}, and \code{VGAM::vglm} fits of families whose fitted mean
#' is a parameter with a linear predictor of its own (\code{poissonff}, \code{binomialff}, \code{negbinomial},
#' \code{uninormal}, \code{binormal}, \code{betaff}, \code{gamma2}, ...; one or several responses). The responses
#' become the levels of a factor \code{trait} of the means. The same holds for \pkg{dwreml} fits of responses stacked in
#' one column with a factor \code{trait} in the fixed terms (\code{y ~ trait + trait:A, random = ~ us(trait):Block,
#' residual = ~ id(plot):us(trait)}; \code{cbind()} does not work in dwreml 1.0.95).
#'
#' For a \code{modelterm} without \code{trait} (\code{"A"}) the means are given, and the pairs, letters, contrasts and
#' joint tests made, for each response; nothing is averaged over responses. \code{"trait:A"} compares the responses
#' too, with their estimated covariance: useful when they are in the same unit (years, sites or methods).
#'
#' For \code{lm} the tests are exact t tests with the residual df for one response and for the same contrast between
#' two of them (as \code{lm(y1 - y2 ~ ...)}), with Satterthwaite df otherwise. \code{\link{pm_joint}} of one contrast
#' over several responses is Hotelling's \eqn{T^2} (exact); for several contrasts over several responses use the
#' multivariate tests of \code{anova(fit)}. \code{vglm} fits have z tests, \pkg{dwreml} fits their Kenward-Roger df
#' for every comparison. The other functions (\code{residplot()}, \code{varcomp()}, \code{permmodels()}, ...) take
#' \code{lm} fits of one response and no \code{vglm} fits; those that handle \pkg{dwreml} fits also take stacked
#' responses, except \code{R2_model()}.
#' @section Class probabilities:
#' \emph{One latent scale}: cumulative link models (\code{MASS::polr}, \code{ordinal::clm}, \code{ordinal::clmm} with
#' the random effects at 0, a typical subject), \code{glmmTMB} with its \code{ordinal()} family (as \code{clmm}) and
#' \code{VGAM::vglm} with \code{cumulative}, \code{propodds},
#' \code{acat}, \code{cratio} or \code{sratio} and \code{parallel = TRUE}. The means are on the latent scale,
#' \eqn{x'\beta} minus the mean cut point (emmeans' \code{mode = "latent"}). A difference (logit link) is the log odds
#' ratio of a higher class, \eqn{\log[P(Y > j)/P(Y \le j)]}, the same at every cut point \eqn{j}; for acat the
#' differences are adjacent-category log odds ratios, for cratio and sratio continuation-ratio ones, always oriented so
#' that a positive difference means higher classes. All tests are on this scale (z tests). \code{"prob"} adds
#' \code{probs}, the probability of each class at each mean, and \code{"mean_class"} the expected class
#' \eqn{\sum_j j P(Y = j)} (classes taken as equally spaced), each with delta-method SEs and limits (on the logit scale,
#' so they stay within 0 to 1 and 1 to J). For a mean over other factors, the probabilities of each cell are averaged
#' over the cells with the means' weights (as emmeans' \code{mode = "prob"} and \code{"mean.class"}); the latent means
#' themselves are averaged on the latent scale. \code{trans}, \code{sigma} and \code{vcov} are not available for these
#' models; \code{bias_adjust} only for \code{clmm} class probabilities (population averages) and \code{permlist} only
#' for \code{clmm}, from \code{\link{bootmodels}} (bootstrap p-values of the latent pairs). vglm SEs use VGAM's expected
#' information, clm's the observed one, so they differ slightly for the same model. With one random term
#' \code{ordinal::clmm} can fit \code{link = "cloglog"} as \code{"loglog"} and the other way round (seen in ordinal
#' 2026.7.26): the results are those of the link it fitted, and the advice \code{clmm_link_swapped} says so.
#'
#' \emph{One linear predictor per class}: \code{nnet::multinom}, \code{VGAM::vglm} with \code{multinomial}, ordinal vglm
#' families whose slopes are not parallel (\code{parallel = FALSE}, or partly) and \code{ordinal::clm} with nominal or
#' scale effects (\code{nominal = }, \code{scale = }). Each mean is a vector: the class (or predictor) becomes a factor
#' of the means, named after the response (\code{"predictor"} for \code{"link"}), and the pairs are within each class
#' (an \code{atvar}; pairs of two classes are left out).
#' \describe{
#'   \item{\code{"prob"} (their default)}{The probability of each class on the logit scale, back-transformed in
#'     \code{response} with limits inside 0 to 1; pairs are log odds ratios of that class against all the others (as a
#'     binomial glm: with two classes the results are the same; not the baseline-category odds ratios of the model's
#'     coefficients). For the differences of the probabilities see the pairs' \code{response} columns (profile limits).}
#'   \item{\code{"prob_diff"}}{Probabilities and their differences on the probability scale (as emmeans'
#'     \code{mode = "prob"}; for two means the differences sum to 0 over the classes), with Wald tests and limits.}
#'   \item{\code{"link"}}{The model's linear predictors (for multinomial fits, log odds against the reference class);
#'     not with scale effects, whose predictors are not linear in the coefficients.}
#'   \item{\code{"mean_class"}}{Ordinal families only: \eqn{\sum_j j P(Y = j)}.}
#' }
#' Probabilities are averaged over the other factors of the model on the probability scale (as emmeans), SEs by the
#' delta method, z tests. Other functions (\code{contrastmeans()}, \code{covariatemeans()}, \code{Kmatrix()}, ...) stop
#' for these fits.
#' @section Zero inflation:
#' For a \code{glmmTMB} fit with zero inflation (\code{ziformula}) the means are by default those of the conditional
#' (count) part, \eqn{\mu}, as \code{emmeans} and \code{predict(type = "conditional")} give, not the overall mean
#' \eqn{(1 - \pi)\mu} (\eqn{\pi} the probability of an extra zero); ratios are of these means, and equal the ratios of
#' overall means only when \eqn{\pi} is the same. A message says so and \code{settings$component} is
#' \code{"conditional"}. The two can order treatments differently when \eqn{\pi} differs between them.
#'
#' \code{mean_type = "overall"} gives the overall means, with SEs from the joint covariance of the conditional and
#' zero-inflation coefficients (delta method), averaged over the cells of the grid as \code{average = "response"} does;
#' \code{estimate} is their log and the pairs are their ratios. Equal to glmmTMB's \code{predict(type = "response")} and
#' to emmeans with \code{component = "response"}. For log-link count families (poisson, nbinom1, nbinom2, ...).
#'
#' Also for \code{mgcv::gam(family = ziplss())} (a hurdle Poisson): \code{"overall"} is the mean of the response
#' \eqn{p\lambda/(1 - e^{-\lambda})} from both linear predictors, as \code{predict(type = "response")}, with
#' delta-method SEs; \code{"conditional"} the first predictor (the log Poisson parameter). For \code{twlss} and
#' \code{gammals} fits the means are always of the response (exp of the first predictor).
#' @section Covariates aliased with a factor:
#' A covariate that takes one value within each level of a factor (a site mean, a block-level measurement) is
#' aliased with that factor: in \code{lm(ht ~ site + sitemean * seedlot)} the coefficient of \code{sitemean} is
#' NA. A mean over sites is then estimable only if each site keeps its own value of the covariate; at a single
#' value, such as the overall mean, the "means" depend on the coding of the factors (which level is the
#' reference) and are not estimates. predictmeans finds such covariates and uses each level's own value, with a
#' message. predictmeans 1.x, and Genstat \code{PREDICT} after the covariate is dropped as aliased, used the
#' overall mean; SAS \code{LSMEANS} reports such means as non-estimable. For a seedlot measured at every site the
#' equal-weight mean is then its raw mean; for one with missing sites, \code{weights = "equal"} extrapolates its
#' regression line to the missing sites and \code{weights = "cells"} averages over the sites it was measured at.
#' See \code{\link{DataExam5.2}}.
#' @return
#' An object of class \code{c("predictmeans", "pdmlist")}. \code{print()} shows the \code{means} table with a footer
#' (number of pairs, SED, LSD, adjustment), \code{summary()} adds the \code{pairs} table. Plots come from
#' \code{\link[=autoplot.predictmeans]{autoplot}()}, paper tables from \code{\link{pm_publish}()}, notes for this fit
#' from \code{\link{advice}()}, plain data frames from \code{tidy()} and \code{as.data.frame()}.
#'
#' The tables to work with, not rounded, with fixed column names (the keys first, then the model-scale statistics, then
#' each back-transformed block, then the letters and bookkeeping):
#' \describe{
#'   \item{\code{means}}{One row per predicted mean:
#'     \itemize{
#'       \item the factor (and covariate) columns; \code{over} only when some mean averages over empty cells: the cells
#'         it averages, e.g. \code{"N 0, 0.2, 0.4"} (NA for the means over all their cells);
#'       \item \code{estimate}, \code{std.error}, \code{df}, \code{conf.low}, \code{conf.high}: the mean and its
#'         confidence limits (not for comparing means);
#'       \item \code{comparison.low}, \code{comparison.high}: comparison intervals (when the pairs are tabulated): two
#'         means differ at \code{1 - conf_level}, with the adjustment of \code{adj} when it has a critical value, when
#'         these do not overlap; see \code{letter_ci}. NA for a mean over empty cells whose pairs are not the
#'         differences of the shown means (compared on common cells, or not estimable);
#'       \item \code{response}, \code{response.std.error} (delta method, as \pkg{emmeans} with
#'         \code{type = "response"}), \code{response.conf.low}, \code{response.conf.high}: when the means are
#'         back-transformed; the limits are the back-transformed limits of the model scale (with \code{average =
#'         "response"}: of the average put on that scale, with the average's own df, \code{response.df}, where they
#'         differ from \code{df}), so they stay inside the range of the response;
#'       \item \code{group}: the letters, when comparisons are made (lowercase;
#'         \code{options(predictmeans.letters = "upper")} gives A, B, C as before 2.0.1; named \code{.group} when a
#'         factor of \code{modelterm} is itself named \code{group}). Means that share a letter were not found to differ
#'         at the level used; that is not evidence that they are equal (an equivalence test, \code{equivalence}, asks
#'         that), and the letters say nothing about how large a difference is or how well it is known:
#'         \code{autoplot(x, type = "pairs")} shows each difference with its limits;
#'       \item \code{n}: the number of observations; \code{estimable}.
#'     }}
#'   \item{\code{pairs}}{One row per pairwise comparison (\code{NULL} with one mean, or with more than 100 means when no
#'     comparison was asked for):
#'     \itemize{
#'       \item \code{by}: the level of \code{atvar}, when given (only the pairs within a level, the families, are
#'         listed); \code{contrast} (\code{"A:L - B:L"}; within a level of \code{atvar} without its factors,
#'         \code{"A - B"}), \code{level1}, \code{level2};
#'       \item \code{estimate} (mean of \code{level1} minus mean of \code{level2}), \code{std.error}, \code{df},
#'         \code{conf.low}, \code{conf.high}: limits of each difference at \code{conf_level}, not adjusted;
#'       \item \code{adj.conf.low}, \code{adj.conf.high}: simultaneous limits within each family, which exclude 0
#'         exactly
#'         when \code{p.adj} is below \code{1 - conf_level}, as SAS \code{AdjLower} and \code{AdjUpper} and
#'         \pkg{emmeans}; for \code{adj} "tukey", "bonferroni", "sidak", "scheffe" and "mvt" (the step-down and false
#'         discovery rate methods have none);
#'       \item \code{statistic} (t), \code{p.value}, \code{p.adj} (adjusted by \code{adj} within the family),
#'         \code{p.equiv} (with \code{equivalence}: the TOST p-value), \code{lsd} (the half-width of the unadjusted
#'         limits), \code{p.method};
#'       \item \code{ratio} (a log link or \code{trans = exp}: of the back-transformed means, \code{exp(estimate)}),
#'         \code{odds.ratio} (logit link), \code{hazard.ratio} (Cox models) or \code{time.ratio} (survreg), each with
#'         \code{.std.error} (delta method, as emmeans), \code{.conf.low}, \code{.conf.high} and, with simultaneous
#'         limits, \code{.adj.conf.low}, \code{.adj.conf.high} (\code{exp()} of the model-scale limits);
#'       \item \code{response}: the difference of the back-transformed means shown (\code{level1 - level2}: of
#'         probabilities, counts, ...; with \code{bias_adjust} or \code{average = "response"} of those means),
#'         \code{response.std.error} (delta method), \code{response.conf.low}, \code{response.conf.high} (and
#'         \code{response.adj.conf.*}): profile limits, the smallest and largest difference over the confidence region
#'         of the two means on the model scale. They leave out 0 exactly when the model-scale test is significant,
#'         except with \code{average = "response"} (averages of back-transformed cells are another quantity), where
#'         the difference has df of its own (\code{response.df}; the smallest df of the two means and their difference
#'         where the delta-method SE says little about the limits: under a tenth of their width), or where the back-transformation rises and falls
#'         over the region (some \code{trans}, \code{bias_adjust = "taylor"} with a large variance). Estimate
#'         \eqn{\pm} t SE, as \pkg{emmeans}' \code{regrid()} gives, does not and misses too often on one side (see
#'         \code{vignette("response-scale")}).
#'         NA for pairs compared on their common cells (\code{over}), and for a mean whose interval holds the pole of
#'         1/y.
#'     }
#'     With \code{permlist} the limits are permutation-t limits (estimate +- c SE, c the critical value of the
#'     permutation test), the adjusted limits use the permutation distribution of the family's largest |t| ("tukey",
#'     "mvt", "westfall") or each pair's at level/m ("bonferroni", "sidak"), and \code{response} has no limits (the
#'     quantiles are of the model-scale t).}
#'   \item{\code{settings}}{A list of the options used and how the numbers were made: the model term, level, adjustment
#'     method, \code{compare} (comparisons asked for: \code{adj}, \code{atvar}, \code{permlist}, \code{letter_ci} or
#'     \code{equivalence}), \code{letter_ci}, \code{atvar}, degrees-of-freedom method, \code{vcov_adjust}, \code{vcov}
#'     (\code{"model"}, \code{"HC3"}, ...), \code{source} (where the basis comes from: \code{"model"}, or
#'     \code{"emmeans"} / \code{"marginaleffects"} for a class without an adapter, see \code{\link{pm_coef}}),
#'     \code{singular} (a singular lmer or glmer fit; advice \code{singular_fit} says so too), number of permutations,
#'     covariate values, model class and package version; \code{comparison}, the comparison intervals: the multiplier
#'     \code{mult} of the SE, its confidence level, the number of pairs and how many of them are judged differently by
#'     their own tests, from the means shown (\code{disagree}; 0 and \code{exact = TRUE} when all SEDs are equal), and
#'     \code{left_out}, the means over empty cells that have none.}
#' }
#' The tables of predictmeans 1.x, rounded, for scripts that read them (\code{print(x, legacy = TRUE)} prints them):
#' \describe{
#'   \item{\code{`Predicted Means`}, \code{`Standard Error of Means`}, \code{`Standard Error of Differences`}}{Tables
#'     of the means, their SEs, and the SEDs (maximum, minimum and average, or the one SED).}
#'   \item{\code{LSD}}{Least significant differences (maximum, minimum and average) over the pairs compared: each pair's
#'     SED times its own critical value, which goes with \code{adj} and the pair's df (\code{pairs$lsd}, or the
#'     half-width of the adjusted limits); attribute \code{"Degree of freedom"} the pairs' df (a range when they differ,
#'     Kenward-Roger or Satterthwaite; without a pairs table, more than 100 means and no comparison asked for, t at the
#'     mean df of the pairs); \code{"Note"} says when they are adjusted, or why not; \code{"For the Same Level of
#'     Factor"} the same over the pairs that share a level of each factor, and with \code{atvar}
#'     \code{"Within levels of atvar"} instead, by level (with the SEDs). For several responses, compared within each,
#'     the overall SED and LSD are \code{NA}: they would pool units; read the table by level.}
#'   \item{\code{`Pairwise p-value`}}{Only when comparisons are asked for: a matrix with t values above the diagonal and
#'     p-values (adjusted by \code{adj}) below it; with \code{atvar} one matrix per level of \code{atvar}, named by the
#'     level.}
#'   \item{\code{mean_table}}{The means with SE, df and confidence limits (and letters when pairs are compared); for
#'     back-transformed means also the response-scale means and limits.}
#'   \item{\code{p_valueMatrix}}{Only when comparisons are asked for: the p-value matrix of the letters.}
#' }
#' @seealso \code{\link{autoplot.predictmeans}}, \code{\link{tidy.predictmeans}}, \code{\link{advice}},
#'   \code{\link{pm_check}}, \code{\link{contrastmeans}}, \code{\link{pm_joint}}, \code{\link{covariatemeans}}
#' @note
#' A factor made in the formula, \code{y ~ factor(dose)}, is named as it is written, \code{"factor(dose)"}, or by its
#' variable, \code{"dose"}. A column made before the fit (\code{d$fdose <- factor(d$dose)}) gives shorter labels.
#' @references
#' Hothorn, T., Bretz, F. and Westfall, P. (2008), \emph{Simultaneous inference in general parametric models},
#'   Biometrical Journal, 50(3), 346--363.
#'   
#' 	Venzon, D. J. and Moolgavkar, S. H. (1988), \emph{A method for computing profile-likelihood-based confidence
#' 	intervals}, Applied Statistics, 37(1), 87-94.
#'
#' 	Gilmour, A. R., Thompson, R. and Cullis, B. R. (1995), \emph{Average information REML: an efficient algorithm for
#' 	variance parameter estimation in linear mixed models}, Biometrics, 51(4), 1440-1450.
#'
#' 	Welham, S., Cullis, B., Gogel, B., Gilmour, A., & Thompson, R. (2004),
#' 	\emph{Prediction in linear mixed models}, Australian and New Zealand Journal of Statistics, 46(3), 325-347. 
#' 	
#' 	Cave, V. (2022), \emph{Confidence tricks: the 83.4\% confidence interval for comparing means}, VSNi blog,
#' 	\url{https://vsni.co.uk/confidence-tricks-the-83-4-confidence-interval-for-comparing-means/}.
#' 
#' 	Maghsoodloo, S. and Huang, C.-Y. (2010), \emph{Comparing the overlapping of two independent confidence intervals
#' 	with a single confidence interval for two normal population parameters}, Journal of Statistical Planning and
#' 	Inference, 140(11), 3295-3305.
#'
#' 	Goldstein, H. and Healy, M. J. R. (1995), \emph{The graphical presentation of a collection of means}, Journal
#' 	of the Royal Statistical Society A, 158(1), 175-177.
#'
#' 	Austin, P. C. and Hux, J. E. (2002), \emph{A brief note on overlapping confidence intervals}, Journal of
#' 	Vascular Surgery, 36(1), 194-195.
#'
#' 	Afshartous, D. and Preston, R. A. (2010), \emph{Confidence intervals for dependent data: equating non-overlap
#' 	with statistical significance}, Computational Statistics and Data Analysis, 54(10), 2296-2305.
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#'   library(predictmeans)
#'   Oats$nitro <- factor(Oats$nitro)
#'   fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data=Oats)
#'   ## The results as tables (columns described under Value)
#'   pm <- predictmeans(fm, "nitro")
#'   summary(pm)
#'   pm$means
#'   pm$pairs
#'   pm$settings
#'   ## Means within each variety, Tukey-adjusted pairs; plots from the result
#'   predictout <- predictmeans(fm, "nitro:Variety", atvar="Variety", adj="tukey")
#'   summary(predictout)
#'   names(predictout)
#'   ggplot2::autoplot(predictout)                   # means, one LSD bar per variety
#'   ggplot2::autoplot(predictout, type = "bar")
#'   ## lme fits work the same way
#'   fl <- lme(yield ~ nitro*Variety, random=~1|Block/Variety, data=Oats)
#'   predictmeans(fl, "nitro", adj="BH")$pairs
#' @name predictmeans
NULL

#' @export
predictmeans <- function (model, modelterm, data=NULL, adj=NULL, atvar=NULL, conf_level=0.95,
                          covariate=NULL, meandecr=NULL, letter_ci=FALSE, trans = I,
                          permlist=NULL, ncore=1, cov_reduce=mean, exclude=NULL, vcov_adjust=TRUE,
                          weights=c("equal", "proportional", "outer", "cells", "flat", "rows"),
                          df_method=c("auto", "Kenward-Roger", "Satterthwaite", "containment", "between-within", "KR-expected", "KR-average", "inner-outer", "residual"), vcov=NULL,
                          equivalence=NULL, equivalence_scale=c("comparison", "response", "ratio"),
                          bias_adjust=FALSE, sigma=NULL, average=c("link", "response"),
                          mean_type=c("conditional", "overall", "prob", "mean_class", "prob_diff", "link"),
                          pairwise=NULL, ...) {
  # arguments removed in 2.0 stop with their 2.0 spelling (R/defunct.R)
  pm_defunct("predictmeans", match.call(), strict = TRUE, formals_of = formals(sys.function()))
  # (1.x order: 'adj' was the 6th argument, now the 4th; a method name in 'conf_level' is that call)
  if (is.character(conf_level)) {
    stop("'conf_level' must be one number between 0 and 1, not \"", conf_level[1], "\": 'adj' is now the 4th ",
         "argument (the 6th in 1.x); name it, e.g. adj = \"", conf_level[1], "\".", call. = FALSE)
  }
  level <- pm_conf_alpha(conf_level)
  average <- match.arg(average)
  mean_type_default <- missing(mean_type)
  # "lp2", "lp3", ...: a linear predictor of a gam with several (R/adapter.R); the model is tagged with it
  if (is.character(mean_type) && length(mean_type) == 1 && grepl("^lp[0-9]+$", mean_type)) {
    model <- pm_gam_set_lp(model, mean_type)
    mean_type <- "conditional"
  }
  mean_type <- match.arg(mean_type)
  equivalence_scale <- match.arg(equivalence_scale)
  if (!is.null(equivalence)) pm_equiv_margins(structure(equivalence, scale = equivalence_scale))   # check early

  ## Bias output towards fixed notation. See ?options for more info
  op <- options(scipen = 6)
  on.exit(options(op), add = TRUE)

  if(any(missing(model), missing(modelterm))){
    stop("The arguments 'model', and 'modelterm' must be provided!")
  }

  # semireg() fits: means with the smooth terms included (see semireg-means.R)
  if (inherits(model, "semireg")) {
    modelterm <- pm_modelterm_arg(model$semer, modelterm)
    if (!missing(trans)) pm_trans_arg(trans)
    aa <- pm_adj_args(adj, pairwise)
    # (before: trans, bias_adjust and sigma were ignored for semireg fits without a word; review of block 3)
    # every other option is used or refused, never ignored (2026-12-10, outside review F02)
    dfa <- pm_df_arg(df_method, eval(formals(sys.function())$df_method))
    pm_route_check("semireg() fits", list(
      vcov = if (!is.null(vcov)) "their means use the fit's covariance (with the smoothing-parameter correction)",
      permlist = if (!is.null(permlist)) paste("permmodels(fit) itself tests the terms by permutation; compare curves",
                                               "with semipred(contr = )"),
      exclude = if (!is.null(exclude)) "the smooths are part of the means; give the covariate values in 'covariate'",
      data = if (!is.null(data)) "the fit's own data are used",
      mean_type = if (!mean_type_default && !mean_type %in% c("conditional", "overall"))
        "the means are on the linear predictor, with 'trans' for the response scale",
      df_method = if (is.null(dfa$Df) && dfa$method != "auto") paste0(
        "they have their own rule (Kenward-Roger pairs, Satterthwaite means); give a number for fixed df")),
      warn = list(meandecr = if (!is.null(meandecr)) "the means keep the order of the levels",
                  letter_ci = if (!isFALSE(letter_ci)) "no comparison intervals are drawn for them"))
    atvar <- pm_check_atvar(atvar, trimws(unlist(strsplit(modelterm, ":", fixed = TRUE))))
    return(pm_semireg_means(model, modelterm, covariate = covariate, level = level,
                            adj = if (is.null(aa$adj)) "none" else aa$adj, atvar = atvar,
                            vcov_adjust = vcov_adjust, trans = if (missing(trans)) NULL else trans,
                            bias_adjust = bias_adjust, sigma = sigma, cov_reduce = cov_reduce,
                            df = dfa$Df, equivalence = equivalence, equivalence_scale = equivalence_scale,
                            weights = pm_weights_arg(weights), average = average, mean_type = mean_type,
                            compare = isTRUE(aa$given) || !is.null(atvar)))
  }

  weights <- pm_weights_arg(weights)
  dfa <- pm_df_arg(df_method, eval(formals(sys.function())$df_method))

  # The stages (R/predictmeans-stages.R): each takes the results of those
  # before it and returns a named list.
  model <- pm_attach_fit_rows(model, data)     # (the user's data travel with the fit; R/utils-refit.R)
  opt <- pm_setup(list(model = model, modelterm = modelterm, data = data, pairwise = pairwise, atvar = atvar,
                       adj = adj, Df = dfa$Df, level = level, covariate = covariate, meandecr = meandecr,
                       letter_ci = letter_ci, trans = trans, trans_default = missing(trans),
                       permlist = permlist, ncore = ncore, cov_reduce = cov_reduce,
                       exclude = exclude, vcov_adjust = vcov_adjust, vcov_adjust_default = missing(vcov_adjust),
                       weights = weights, df_method = dfa$method, vcov = vcov, equivalence = equivalence,
                       equivalence_scale = equivalence_scale,
                       bias_adjust = bias_adjust, sigma = sigma, average = average, mean_type = mean_type,
                       mean_type_default = mean_type_default))
  est <- pm_estimate(opt)                        # K matrix, means, SEs
  opt$ndecimal <- pm_table_decimals(est$ses, opt$ndecimal)
  if (pm_is_bayes(opt$model)) return(pm_bayes_means(opt, est))      # posterior draws (R/bayes-means.R)
  if (inherits(opt$model, "pm_catfit")) opt <- pm_cat_opt(opt)    # the classes: a factor of the means (R/categorical.R)
  cmp <- pm_compare(opt, est)                    # SEDs, df, LSDs, pairs, comparison intervals
  tab <- pm_tables(opt, est, cmp)                # mean table, response scale, letters
  v <- pm_flat(opt, est, cmp, tab)
  res <- pm_assemble(v)
  # ordinal models: class probabilities or the mean class at each mean (R/ordinal.R)
  if (inherits(opt$model, "pm_catfit")) return(pm_cat_attach(res, opt, est))     # (R/categorical.R)
  if (opt$mean_type %in% c("prob", "mean_class")) {
    res <- pm_ord_attach(res, opt$model, est$K, opt$mean_type, conf_level, isTRUE(opt$ord_pop),
                         est$ctr.matrix$refgrid, match(rownames(est$K), rownames(est$KK)))
  }
  res
}

## Options a special route (semireg fits, ...) cannot use: 'stop' and 'warn' are named lists, one entry per
## option the user gave (NULL entries: not given or usable), each the reason or what to do instead. Statistical
## options stop, display options warn; none is ignored without a word (2026-12-10, outside review F02).
pm_route_check <- function(route, stop = list(), warn = list()) {
  stop <- Filter(Negate(is.null), stop)
  warn <- Filter(Negate(is.null), warn)
  if (length(stop)) {
    base::stop(paste0("'", names(stop), "' is not available for ", route, ": ", unlist(stop), ".", collapse = " "),
               call. = FALSE)
  }
  if (length(warn)) {
    warning(paste0("'", names(warn), "' is ignored for ", route, ": ", unlist(warn), ".", collapse = " "),
            call. = FALSE)
  }
  invisible(TRUE)
}

