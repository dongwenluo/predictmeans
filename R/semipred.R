#' Predicted Curves and Surfaces of a Semiparametric Model
#'
#' @description
#' Predicted curves (or surfaces) of a semiparametric model along a covariate, with pointwise or simultaneous
#' bands; their slopes (\code{deriv}), or the difference between two or more curves (\code{contr}). The result holds the
#' tables in the layout of \code{\link{predictmeans}} (see \code{\link{tidy.pm_curves}}) and the plot, which
#' \code{autoplot()} returns.
#' @usage
#' semipred(model, modelterm=NULL, covariate, sm_term=NULL, contr=NULL, at=NULL,
#'          boundary=NULL, conf_level=0.95, trans=NULL, contr_scale=c("model", "response"),
#'          band=c("pointwise", "simultaneous"),
#'          unconditional=getOption("predictmeans.semi_unconditional"), deriv=0,
#'          plot_args=list(), mean_type=c("conditional", "overall"),
#'          bias_adjust=FALSE, sigma=NULL, plot=getOption("predictmeans.plot", FALSE), ...)
#' @param model A fit of \code{\link{semireg}} or \code{\link{semireg_tmb}} (\code{semireg} before 2.0).
#' @param modelterm Name (in "quotes") of the factor term whose curves are predicted, as in the model formula, e.g. "A"
#'   or "A:B"
#'   (any number of factors: every combination is computed; \code{autoplot(x, group = , panel = )} chooses the layout).
#'   With \code{NULL} or the name of the covariate, one curve without grouping. Factors that are not in
#'   \code{modelterm}, including \code{by} factors of the smooth terms, are averaged over with equal weights, in both
#'   the parametric and the smooth parts of the model.
#' @param covariate Name (in "quotes") of the covariate, or two names for a surface, e.g. \code{c("x1", "x2")}.
#' @param sm_term The smooths used in the prediction; the default \code{NULL} uses all of them. \code{print(model)}
#'   (or \code{tidy(model)}) lists the smooths of the fit with the values to use here. Each entry may be a
#'   term as written in the formula (\code{"s(pressure, by = QB)"}, all its pieces), a smooth as labelled
#'   (\code{"s(pressure):QB200"}, column \code{smooth}), a covariate (\code{"pressure"}: every smooth of it, column
#'   \code{covariate}) or a random-effect term (\code{"s_pressure_QB200"}, column \code{term}). Smooths of other
#'   covariates enter the curves as
#'   a constant; the advice \code{smooth_other_covariate} says when the prediction includes such smooths.
#'   Smooths written alike (two user bases on the same covariates, or \code{s(x) + s(x, k = 5)}) are labelled
#'   with a tag: the name of the basis function (\code{"s(u,v)[b1]"}, term \code{s_u_v_b1}), else their order
#'   (\code{"s(x)[2]"}); a term as written then picks its own basis, and an ambiguous one stops with the labels.
#'   \code{settings$sm_term} records the blocks used, \code{settings$sm_left_out} the blocks left out (noted by
#'   \code{\link{pm_publish}()}).
#' @param contr The difference of two curves: two levels of \code{modelterm} (numbers or names, e.g. \code{c(4, 1)} or
#'   \code{c("d", "a")}), the first minus the second. Or several contrasts of the curves at once: \code{"pairwise"} (all
#'   pairs) or another family of \code{\link{contrast_family}} (\code{"trt.vs.ctrl"}, \code{"consec"}, \code{"poly"},
#'   ...), or weights that sum to 0 (a named vector, a named list, or a matrix with a row per contrast and a column per
#'   curve, as \code{ctrmatrix} of \code{\link{contrastmeans}}), e.g.
#'   \code{list("c vs a, b" = c(a = -0.5, b = -0.5, c = 1))}. For a term of several factors (\code{"A:B"}) the curves
#'   are its cells, in the order of the table of curves (the first factor slowest: \code{a:u, a:v, b:u, b:v}) or by
#'   name (\code{"Lamb:Resistant"}); any two can be compared, and the stop for a wrong value lists them. A factor of the
#'   cells (\code{interaction(A, B)}) in \code{s(x, C)} is a different model from \code{s(x, A*B)}, whose curves and,
#'   above all, SEs can differ (\code{vignette("smooth")}). See \sQuote{Comparing two curves} and \sQuote{Several
#'   contrasts of curves}.
#' @param at The values of \code{covariate} to predict at (\code{covariateV} before 2.0): a numeric vector (one
#'   covariate), or a matrix or data frame with one column per covariate (two covariates, e.g. a surface), each row
#'   one prediction point. Named columns are matched to \code{covariate} by name; an unnamed matrix is taken in the
#'   order of \code{covariate}.
#' @param boundary For two covariates (a surface): the region to predict in. Points outside are left out before
#'   anything is computed: the tables, the bands, their df, the test of equal surfaces (\code{contr}) and \code{pred_df}
#'   all use the points inside. A matrix or data frame of two
#'   columns (the covariates in the order of \code{covariate}), the vertices of a polygon, or of several rings separated
#'   by a row of \code{NA} (a point is inside when it is inside an odd number of them: separate pieces and holes), such
#'   as \code{\link{semiboundary}()} returns; or \code{TRUE} for \code{semiboundary()} of the model's data (the region
#'   the data cover, following their shape). \code{NULL} (default): the whole grid.
#' @param conf_level Confidence level of the two-sided limits, default 0.95 (\code{level = 0.05} before 2.0;
#'   before 2.0 the limits used \code{qnorm(1 - level)}, i.e. 90\%). For gaussian fits the limits are t limits
#'   with Satterthwaite df at each point (column \code{df}); for generalized fits t limits with the
#'   df of the design's strata (inner-outer, as for GLMMs), normal limits when the model has no random term
#'   besides the smooths.
#' @param trans A function that back-transforms the curves, e.g. \code{trans = exp}. Without it the curves are
#'   back-transformed by the inverse link of a generalized fit, or by the inverse of a response transformed in the
#'   formula (\code{log(y)}, \code{sqrt(y)}, \code{log(y + 1)}, ...), as in \code{\link{covariatemeans}} (one rule
#'   for both; usually not needed); \code{trans = I}: no back-transformation.
#' @param bias_adjust,sigma For back-transformed curves, as in \code{\link{covariatemeans}}: by default a curve is the
#'   back-transformed fitted value (the median for a transformed response, a typical cluster for a GLMM);
#'   \code{bias_adjust = TRUE} gives the mean of the response, over the residual variance (transformed response) and
#'   the random effects other than the smooths (the smooths' random effects are the curves themselves), at each
#'   point: random intercepts, slopes and random curves \code{(s(x) | g)} add \eqn{z'\Sigma z} for the point's
#'   random-effect design \eqn{z}; or \code{sigma^2}.
#' @param mean_type Only for \code{glmmTMB} fits with zero inflation (\code{ziformula}; ignored, with a message,
#'   for other models): \code{"conditional"} (default), curves of the means of the count part, \eqn{\mu};
#'   \code{"overall"}, curves of the overall means \eqn{(1 - \pi)\mu} (\eqn{\pi} the probability of an extra zero),
#'   their bands \eqn{\exp(\log m \mp crit\,SE)} with the SE of \eqn{\log m} from the joint covariance of the
#'   count and zero-inflation coefficients (delta method), and with \code{contr} the ratio and the difference of the
#'   overall means. Log-link count families only.
#' @param plot_args Superseded by the arguments of \code{\link{autoplot.pm_curves}}, kept for 1.x scripts (before
#'   2.0 arguments of their own; given so they stop with this spelling). A named list: \code{trellis} (\code{TRUE},
#'   default: one panel per level), \code{scales} (\code{"fixed"},
#'   default, \code{"free"}, \code{"free_x"}, \code{"free_y"}: the axes of the panels), \code{plotord} (the order
#'   of the two factors of a two-way term, e.g. \code{c(2, 1)}; giving it draws the plot), \code{ci} (draw the
#'   bands, \code{TRUE}), \code{point} (draw the data, \code{TRUE}), \code{jitterv} (jitter of the points, 0),
#'   \code{threeD} (a 3-D surface with \pkg{plotly}, \code{FALSE}); and colours and sizes, any of: \code{line} and
#'   \code{band} (one
#'   curve; dark and light blue), \code{diff_line} and \code{diff_band} (a difference of two curves, \code{contr};
#'   dark and light green), \code{ref} (the dashed reference line at 0, or 1 for ratios, and the marks under a
#'   difference where its band leaves out the reference; red), \code{alpha} (of the bands, 0.35), \code{linewidth}
#'   (1), \code{points}, \code{point_alpha}, \code{point_size} (the data: grey, 0.6, 1.3), \code{palette} (curves
#'   by group: eight colours that colour-blind readers can tell apart; ggplot2's own beyond eight groups),
#'   \code{surface_points} (the data on surfaces: red). Bands are drawn first and their lines on top. For
#'   example \code{plot_args = list(line = "black", band = "grey70")}; the plot is a ggplot, so anything else can
#'   be added to it.
#' @param plot Draw the plot now? The default is \code{FALSE} (since 2.0; 1.x drew it): the plot is in the result
#'   (\code{autoplot()} returns it). \code{plot = TRUE}, or \code{options(predictmeans.plot = TRUE)} for a whole
#'   session, draws it; so does \code{plot_args = list(plotord = )}.
#' @param ... Not used: arguments removed in 2.0 (\code{semireg}, \code{covariateV}, \code{level}, \code{prt},
#'   \code{simultaneous}, the plot settings) stop with their 2.0 spelling (see \code{vignette("migrating")}).
#' @param band \code{"pointwise"} (the default) or \code{"simultaneous"}: simultaneous confidence bands over the
#'   whole curve(s) instead of pointwise limits; the critical value is the \code{1 - level} quantile of the largest
#'   standardised deviation over the predicted points, from 10000 draws of the estimates' distribution (Ruppert,
#'   Wand and Carroll, 2003); for gaussian fits a multivariate t with the df of each point. The band is
#'   simultaneous over the predicted points (the grid or \code{at}, jointly over all curves; with \code{contr} over
#'   the points of the difference, or of all the contrasts), not over the continuum between them: a
#'   finer grid gives a slightly wider band.
#'   \code{settings$band_points} holds the number of points. The same argument as in \code{\link{covariatemeans}},
#'   where lines of a parametric model use Scheffe's critical value instead (over the whole line); for smooths that
#'   would be far too wide.
#' @param unconditional If \code{TRUE}, the covariance of the coefficients includes the uncertainty of the
#'   smoothing parameters (the variances of the smooth terms): the first-order correction \eqn{J V_\theta J'} is
#'   added (mgcv's \code{unconditional = TRUE} also adds a second-order term, so its SEs can be slightly larger),
#'   \eqn{J} the derivative of the estimated coefficients in the variance
#'   parameters and \eqn{V_\theta} the covariance of their estimates (from the Hessian of the deviance; for
#'   \code{semireg_tmb()} fits TMB's joint precision of all parameters). The default (\code{NULL}) is \code{TRUE}
#'   for generalized models and \code{FALSE} for gaussian ones: in a simulation of the difference between two curves
#'   (\href{https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-curve-difference.R}{\code{dev/sim-curve-difference.R}},
#'   150 data sets, nominal 0.95) the bands without it covered 0.93 pointwise and
#'   0.89-0.91 over the whole curve for Poisson and binary data, and 0.955-0.957 and 0.94-0.95 with it; for gaussian
#'   data 0.97 without it (0.98 with it). \code{options(predictmeans.semi_unconditional = TRUE)} (or \code{FALSE}) sets
#'   it for \code{semipred()} and \code{predictmeans()} on \code{semireg} fits.
#' @param deriv \code{0} (the default): the curves; \code{1}: their slopes, \code{2}: their curvatures (first and
#'   second derivatives along \code{covariate}, one covariate), with bands as for the curves, and with \code{contr}
#'   the difference of the slopes (curvatures) of two curves. See \sQuote{Slopes and curvature}.
#' @param contr_scale With \code{contr} and a generalized model: \code{"model"} (the default) plots the difference
#'   on the link scale, shown as its exponential: the ratio (log link) or the odds ratio (logit link) of the two
#'   curves, on a log axis with the reference line at 1 (the log-scale difference, \code{diff}, \code{LL} and
#'   \code{UL}, is in \code{pred_df});
#'   \code{"response"} the difference of the back-transformed curves with its profile band. See
#'   \sQuote{Comparing two lines} in \code{\link{covariatemeans}}: the test is on the model scale.
#' @section Slopes and curvature:
#' With \code{deriv = 1} (\code{2}) each row of the prediction design is replaced by its first (second) derivative
#' along the covariate, by central differences of the whole design (the fixed part and every smooth basis, on the
#' same grid), so the slopes are those of the fitted curves for any basis; for the O'Sullivan basis (\code{bs = "os"},
#' 1.x \code{smZ()}) they equal the exact derivatives of the basis (\code{ZOSull(drv = )}),
#' to 1e-8. Standard errors, df and pointwise or simultaneous bands are computed as for the curves; generalized
#' models give the slopes of the linear predictor (link scale). \code{pred_df} holds the slopes in the column of the
#' response, with \code{includes0} and \code{significant}; the ranges of the covariate where the band lies above or
#' below zero (the curve rises or falls) are printed with the result and kept in \code{attr(pred_df, "significant")}. A
#' covariate
#' scaled by \code{semireg(nscale = TRUE)} is differentiated in its own units. The table \code{slopes} of the
#' result has the slopes with \code{statistic} and \code{p.value} of slope = 0 (and \code{p.adj} with a
#' simultaneous band), and \code{significant} the ranges. In a simulation
#' (\href{https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-semipred-deriv.R}{\code{dev/sim-semipred-deriv.R}};
#' \eqn{y = \sin(x/1.5)} plus noise, 150 points, 500 data sets) the bands covered
#' the true slope 0.97 pointwise and over the whole range with the default 6 knots, 0.99-1.00 with 15; the
#' curvature 0.98-1.00.
#' @section Degrees of freedom and bands:
#' \emph{Gaussian fits} (both engines). A point of a curve, or of a difference of curves, is a combination of fixed and
#' smooth (random) coefficients. Its df are Satterthwaite's for that combination (as \code{\link{predictmeans}} on the
#' fit
#' and SAS for estimates that involve random effects), counting the variance components of the design (blocks, plots,
#' ...)
#' and the residual; the smoothing parameters are held at their estimates (their uncertainty is what
#' \code{unconditional}
#' adds), and components estimated at zero are left out. So the df are the residual df when there is no other random
#' term,
#' and few where a design stratum dominates (curves of treatments applied to whole plots). Pointwise limits use
#' \code{qt(1 - level/2, df)} at each point. Simultaneous bands use a multivariate t: the simulated deviations are
#' divided by
#' variance estimates that move together over the points (each point with its own df), the points are put on one scale
#' by
#' their t probabilities, and each point gets the t quantile of its df at the simulated \code{1 - level} quantile (with
#' one
#' df for all points: the exact multivariate t).
#'
#' In a simulation
#' (\href{https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-semipred-df.R}{\code{dev/sim-semipred-df.R}};
#' split
#' plot, 6 blocks, 3 treatments on whole plots, curves over 11 times; 500 data sets per setting) normal limits of a
#' treatment's curve covered 0.91 pointwise and 0.92 over the whole curve, these t limits (about 8-11 df) 0.94-0.95 and
#' 0.96-0.97; for differences of curves (15-31 df) normal 0.94-0.96, t 0.96-0.97. With curves by group and no design
#' strata
#' both covered 0.95-0.98.
#'
#' \emph{Generalized fits} (both engines) take the df that \code{\link{predictmeans}} gives GLMMs: the inner-outer df of
#' the
#' stratum of the design's random effects in which the fixed coefficients of a point vary (a curve of a treatment
#' applied to
#' whole plots: the whole-plot df), the smooth blocks left out (they are not strata of the design); with no random term
#' besides the smooths, normal limits (as for a \code{glm} with a known dispersion). In a simulation
#' (\href{https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-semireg-glmm-df.R}{\code{dev/sim-semireg-glmm-df.R}};
#' Poisson counts in the split plot above, 1000 data sets per setting) normal limits rejected 5.8-9.2\% of true
#' equalities of
#' two treatments at a time and covered a treatment's curve 0.91-0.93, the t limits (10 df) 3.1-5.9\% and 0.955-0.970;
#' bands
#' of differences covered 0.92-0.96 (normal) and 0.95-0.996 (t).
#' @section Comparing two curves:
#' With \code{contr} the difference between two curves is computed as in \code{\link{covariatemeans}}, from the contrast
#' of
#' the two curves and the covariance of the fixed and smooth coefficients; it is in the table \code{pairs} in the layout
#' of
#' \code{predictmeans()}. The ranges of the covariate where the curves differ are printed with the result and kept in
#' \code{significant} and \code{attr(pred_df, "significant")}; with \code{band = "simultaneous"} they hold for the whole
#' curve, and the curves differ somewhere at level \code{1 - conf_level} when there is such a range. A joint F test, as
#' \code{covariatemeans()} gives, is not given: Wald tests of penalised smooth coefficients are not reliable.
#'
#' When a curve averages over an empty cell (a rank-deficient fit), the two curves are compared on the cells both levels
#' have, as the pairs of \code{predictmeans()}; the column \code{over} names them. The curve of an empty cell itself is
#' \code{NA}.
#'
#' The 1.x table \code{pred_df} has, for a linear model, the difference (in the column of the response), \code{LL},
#' \code{UL}, \code{SE_contr} and the indicators \code{includes0} (the limits include zero) and \code{significant}. For
#' a
#' generalized model it has the columns of \code{covariatemeans(contr = )}: \code{diff}, \code{ses}, \code{LL},
#' \code{UL} and
#' \code{includes0} on the link scale; the \code{ratio} or \code{odds.ratio} with its limits and \code{..includes1};
#' \code{response.diff}, \code{response.ses}, \code{response.LL}, \code{response.UL} and \code{response.includes0} on
#' the
#' response scale; and \code{significant} (the link scale). \code{SE_contr} is also there, always equal to \code{ses}
#' (the
#' standard error of the difference on the model scale; it keeps the name that linear models and 1.x scripts use).
#' Before 2.0
#' the band of a generalized model's difference used the standard error of the link-scale difference multiplied by a
#' weight
#' evaluated at the difference of the means, which is not a standard error of any difference.
#' @section Several contrasts of curves:
#' \code{contr = "pairwise"}, another family or a set of weights gives one table \code{pairs} with the rows of every
#' contrast (column \code{contrast}), each with the numbers of its own two-curve call. What is joint is the
#' multiplicity: with \code{band = "simultaneous"} the band (\code{adj.conf.*}) and \code{p.adj} hold over all points of
#' all contrasts at once. \code{settings$test} has a row per contrast: the largest \eqn{|t|} along the covariate;
#' \code{p.value}, the test of this contrast alone (is it 0 along the whole curve?); and \code{p.adj}, adjusted for the
#' number of contrasts by the same simulation (below \code{1 - conf_level} exactly when the simultaneous band leaves
#' out 0 somewhere along that contrast). With \code{"pairwise"} the smallest \code{p.adj} tests that all the curves are
#' equal. In simulated split plots with four equal curves that test at 5\% was wrong in 4.6\% (4 blocks) and 4.0\% (8
#' blocks) of gaussian data sets and in 1.4\% of Poisson ones, against 17, 16 and 7\% without the adjustment for pairs
#' (\href{https://github.com/dongwenluo/predictmeans/tree/main/dev/sim-semipred-contrasts}{the script}).
#' The pointwise limits and their ranges are not adjusted.
#'
#' Contrasts of three or more curves on the response scale are those of the back-transformed curves, with the profile
#' limits of \code{\link{contrastmeans}}. With empty cells each contrast is taken on the cells its curves all have; a
#' pair without a common cell is left out with a message. Pairs of one factor's curves within the levels of another:
#' \code{contr = contrast_family(predictmeans(model, "A:B"), "pairwise", by = "B")}.
#' @section Zero inflation:
#' For a \code{glmmTMB} fit with zero inflation (\code{ziformula}) the means are by default those of the conditional
#' (count) part, not the overall mean; \code{mean_type = "overall"} gives the overall means and their ratios. A message says so. See the section \emph{Zero inflation} of
#' \code{\link{predictmeans}}.
#' @return
#' An object of class \code{c("semipred", "pm_curves")}, a list. \code{tidy()} and \code{as.data.frame()} return its
#' table, \code{autoplot()} the plot, and \code{print()} shows a summary (see \code{\link{tidy.pm_curves}}); notes in
#' \code{attr(, "advice")} (\code{\link{advice}}).
#' \item{means}{The curves: the factor columns of \code{modelterm}, the covariate(s), \code{estimate},
#'   \code{std.error}, \code{df}, \code{conf.low}, \code{conf.high} on the model scale (pointwise limits), with a
#'   simultaneous band \code{adj.conf.low}, \code{adj.conf.high}; for generalized fits and with \code{trans} also
#'   \code{response}, \code{response.std.error}, \code{response.conf.low}, \code{response.conf.high} (and
#'   \code{response.adj.conf.*}). \code{NULL} with \code{contr} or \code{deriv}.}
#' \item{slopes}{With \code{deriv = 1} (\code{2}): the slopes (curvatures) in the same columns, with
#'   \code{statistic}, \code{p.value} and, with a simultaneous band, \code{p.adj}.}
#' \item{pairs}{With \code{contr}: the difference of the two curves (or every contrast, one below the other), as
#'   \code{covariatemeans()$pairs}; with a
#'   simultaneous band \code{p.adj} is the share of the simulated maxima at least as large (below 0.05 exactly where
#'   the band leaves out zero; the smallest value is 1/10000).}
#' \item{settings}{The options: \code{df_method}, \code{band}, \code{deriv}, \code{unconditional},
#'   \code{back_transform}, ...; with \code{contr}, \code{test}: whether the curves differ anywhere along the
#'   covariate, the max-|t| test (\code{statistic} the largest |t| over the \code{points}, \code{p.value} the share of
#'   simulated maxima at least as large, from the covariance of the fixed and smooth coefficients: the smallest level at
#'   which the simultaneous band leaves out zero somewhere). A Wald F test of the smooth coefficients is not used:
#'   they are shrunken, and the statistic would not have an F distribution. In a simulation of equal curves
#'   (200 data sets) it rejected 3.0\% at the 5\% level. Several contrasts: a data frame with a row for each, also with
#'   \code{p.adj} (see \sQuote{Several contrasts of curves}), and their weights in \code{contr_weights}.}
#' \item{significant}{With \code{contr} or \code{deriv}: the ranges of the covariate where the band asked for
#'   leaves out zero (with a column \code{contrast} for several contrasts).}
#' \item{plt}{\code{autoplot()} of the result with \code{plot_args}: a ggplot (one plotly widget for \code{threeD});
#'   drawn only when \code{plot = TRUE}.}
#' \item{pred_df}{The 1.x table: a data.frame with the predicted values, their limits \code{LL} and \code{UL} (the band
#'   asked for), \code{SE} and
#'   \code{df}; for generalized fits the means and limits are on the response scale (limits \code{h(eta -+ crit SE)}),
#'   \code{SE} on the link scale and \code{SE_mu} on the response scale (delta method), \code{df} when the limits
#'   are t; with \code{contr} the columns described in \sQuote{Comparing two curves} (several contrasts: the table
#'   \code{pairs}).}
#' @references
#' Ruppert, D., Wand, M. P. and Carroll, R. J. (2003), \emph{Semiparametric Regression}, Cambridge University Press.
#' @seealso \code{\link{semireg}}, \code{\link{tidy.pm_curves}}, \code{\link{semiboundary}},
#' \code{\link{covariatemeans}}, \code{\link{advice}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#' library(predictmeans)
#' data(Dialyzer, package = "nlme")
#' library(ggplot2)
#' ggplot(Dialyzer, aes(x = pressure, y = rate, col = QB)) +
#'   geom_line() +
#'   facet_wrap(vars(Subject))
#'
#' # a curve per blood flow rate, a random intercept and slope per dialyzer
#' fm <- semireg(rate ~ s(pressure, by = QB, bs = "os", k = 4) + (pressure | Subject),
#'               data = Dialyzer)
#' residplot(fm$semer, group = "QB")
#' anova(fm)   # fixed effects (Kenward-Roger) and a test of each smooth term
#'
#' # the curves with pointwise bands (t limits with Satterthwaite df), then simultaneous ones
#' out <- semipred(fm, "QB", "pressure")
#' out
#' autoplot(out)
#' \donttest{
#' autoplot(semipred(fm, "QB", "pressure", band = "simultaneous"), panel = character(0))
#' # the smooths of one term only, as written in the formula
#' semipred(fm, "QB", "pressure", sm_term = "s(pressure, by = QB)")$settings$sm_term
#' # at given pressures
#' semipred(fm, "QB", "pressure", at = c(0.5, 1, 1.5, 2))
#'
#' # the difference of the two curves, and where they differ
#' dif <- semipred(fm, "QB", "pressure", contr = c("300", "200"), band = "simultaneous")
#' dif$significant
#' head(as.data.frame(dif))
#'
#' # slopes of the curves, and where they differ from zero over the whole range
#' slp <- semipred(fm, "QB", "pressure", deriv = 1, band = "simultaneous")
#' slp$significant
#'
#' # a surface: copper grade over the plane and a smooth in depth (data(copper))
#' data(copper)
#' fcu <- semireg(log(grade) ~ s(zcoord, bs = "os") + s(xcoord, ycoord, bs = "ztps", k = 6),
#'                data = copper)
#' autoplot(semipred(fcu, covariate = "zcoord", trans = exp))
#' autoplot(semipred(fcu, covariate = c("xcoord", "ycoord"), trans = exp))
#'
#' # a binary response: the probability scale, and the odds ratio of two curves
#' set.seed(4)
#' db <- expand.grid(x = seq(0, 1, length = 25), g = factor(c("a", "b")), cl = factor(1:12))
#' db$y <- rbinom(nrow(db), 1, plogis(-1 + 2*sin(pi*db$x) + 0.8*(db$g == "b")*db$x +
#'                                      rnorm(12, 0, 0.5)[db$cl]))
#' fbin <- semireg(y ~ s(x, by = g, bs = "os", k = 6) + (1 | cl), family = binomial, data = db)
#' autoplot(semipred(fbin, "g", "x"))
#' head(as.data.frame(semipred(fbin, "g", "x", contr = c("b", "a"))))
#'
#' # several curves: all pairs in one band and one table of tests, or your own contrasts
#' set.seed(4)
#' d3 <- expand.grid(x = 0:10, g = factor(c("a", "b", "c")), block = factor(1:4))
#' d3$y <- sin(d3$x/2)*(1 + (d3$g == "c")) + rnorm(4, 0, 0.4)[d3$block] + rnorm(nrow(d3), 0, 0.4)
#' f3 <- semireg(y ~ s(x, by = g, bs = "os", k = 6) + (1 | block), data = d3)
#' p3 <- semipred(f3, "g", "x", contr = "pairwise", band = "simultaneous")
#' p3
#' autoplot(p3)
#' semipred(f3, "g", "x", contr = list("c vs a, b" = c(a = -0.5, b = -0.5, c = 1)))
#'
#' # curves by two factors with an empty cell (no data for a:v): its curve is NA, the curves
#' # of A average the cells each level has, and contr compares A on the cells both have
#' set.seed(2061)
#' d2 <- data.frame(x = runif(480, -2, 2), A = gl(2, 240, labels = c("a", "b")),
#'                  B = factor(sample(c("u", "v"), 480, TRUE)), id = gl(24, 20))
#' d2$y <- rpois(480, exp(1 + 0.6*sin(1.5*d2$x)*(d2$A == "b") + 0.4*d2$x*(d2$B == "v") +
#'                          rnorm(24, 0, 0.2)[d2$id]))
#' d2 <- subset(d2, !(A == "a" & B == "v"))
#' f2 <- semireg(y ~ s(x, A*B, bs = "os", k = 6) + (1 | id), family = poisson, data = d2)
#' autoplot(semipred(f2, "A:B", "x"))
#' dA <- semipred(f2, "A", "x", contr = c("a", "b"))
#' autoplot(dA)                                          # the ratio, on a log axis
#' # two cells of A:B (positions in the table of curves, or labels), here b:u against b:v
#' semipred(f2, "A:B", "x", contr = c("b:u", "b:v"))$settings$contrast
#' autoplot(semipred(f2, "A", "x", contr = c("a", "b"), contr_scale = "response"))
#' }
#' @name semipred
NULL

#' @export
semipred <- function(model, modelterm=NULL, covariate, sm_term=NULL, contr=NULL, at=NULL, boundary=NULL,
                     conf_level=0.95, trans=NULL, contr_scale=c("model", "response"), band=c("pointwise", "simultaneous"),
                     unconditional=getOption("predictmeans.semi_unconditional"), deriv=0, plot_args=list(),
                     mean_type=c("conditional", "overall"), bias_adjust=FALSE, sigma=NULL,
                     plot=getOption("predictmeans.plot", FALSE), ...) {
  # the stages, each taking the results of those before (as predictmeans(),
  # R/predictmeans-stages.R): checks, design, curves, the difference of two
  # curves, the result
  if (!deriv %in% 0:2) stop("'deriv' must be 0, 1 or 2.", call. = FALSE)
  pre <- pm_curve_preamble("semipred", match.call(), formals(sys.function()), conf_level, plot_args, plot,
                           model, mean_type, deriv)
  opt <- pm_sp_setup(model, modelterm, covariate, contr, at, boundary, trans, match.arg(contr_scale),
                     match.arg(band), deriv, pre)
  ds <- pm_sp_design(opt, sm_term, unconditional, deriv)
  cv <- pm_sp_curves(opt, ds, deriv, unconditional, bias_adjust, sigma)
  tb <- if (is.null(opt$contr)) pm_sp_curve_table(opt, ds, cv, deriv) else pm_sp_contrast(opt, ds, cv, deriv)
  pm_sp_result(opt, ds, cv, tb, deriv)
}

## semipred() stage 1: the arguments checked; the model term, covariate
## values, boundary and the levels compared (contr, as positions).
pm_sp_setup <- function(model, modelterm, covariate, contr, covariateV, boundary, trans, contr_scale, band, deriv,
                        pre) {
  # arguments removed in 2.0, conf_level, plot settings, zero inflation (one
  # preamble with covariatemeans(), R/covariatemeans.R)
  semireg <- model
  if (deriv > 0) {
    if (length(covariate) != 1) stop("'deriv' needs one covariate.", call. = FALSE)
    if (!is.null(trans)) stop("'trans' is not used with 'deriv': derivatives are on the model scale.", call. = FALSE)
  }
  trans_arg <- trans
  if (!inherits(semireg, "semireg") || is.null(semireg$CovMat)) {
    stop("semipred() takes a semireg() or semireg_tmb() fit; for other models use covariatemeans().", call. = FALSE)
  }
  pm_trans_arg(trans)
  if (is.null(modelterm) || all(modelterm%in%c("NULL", ""))) {
    modelterm <- covariate
  }
  typed <- NULL
  if (!setequal(modelterm, covariate)) {
    given <- modelterm
    modelterm <- pm_modelterm_arg(semireg$semer, modelterm)
    typed <- pm_typed_vars(given, modelterm)
  }
  vars_tab <- if (!setequal(modelterm, covariate)) unlist(strsplit(modelterm, ":"))
  # the plot settings as autoplot() arguments (also checks plotord)
  pargs <- pm_curve_plot_args(pre$pa, if (is.null(vars_tab)) character(0) else vars_tab,
                              if (!is.null(contr)) contr_scale, typed)
  mod_df <- semireg$data
  if (isFALSE(boundary)) boundary <- NULL
  if (isTRUE(boundary)) {
    # the region covered by the data (semiboundary())
    if (length(covariate) != 2) stop("'boundary = TRUE' needs two covariates.", call. = FALSE)
    boundary <- semiboundary(mod_df[, covariate])
  }
  if (!is.null(contr)) {
    trans <- NULL
    if (setequal(modelterm, covariate)) {
      stop("'contr' compares two levels of a factor term: give 'modelterm' (a factor, or factors as \"A:B\").",
           call. = FALSE)
    }
    # one factor or several: positions, labels or weights are resolved against the cells of the table of curves by
    # pm_sp_contr() (one rule; the levels of the grid, so numbers and labels name the same curves)
  }
  if (!is.null(covariateV)) covariateV <- pm_sp_at(covariateV, covariate)
  list(semireg = semireg, modelterm = modelterm, covariate = covariate, covariateV = covariateV,
       vars_tab = vars_tab, pargs = pargs, mod_df = mod_df, boundary = boundary, contr = contr, trans = trans,
       trans_arg = trans_arg, contr_scale = contr_scale, band = band, simultaneous = band == "simultaneous",
       level = pre$level, mean_type = pre$mean_type, draw = pre$draw,
       sr_terms = if (!is.null(modelterm) && !setequal(modelterm, covariate)) modelterm,
       health = pm_fit_health(semireg))       # (once: the boundary rule of the SEs, the contrast stop, the advice)
}

## The points of 'at': named columns (a matrix or data frame) are matched to
## the covariates by name, whatever their order; an unnamed matrix is taken in
## the order of 'covariate' (review-semireg-2 D). One covariate: a vector, or a
## one-column matrix or data frame. Returns a vector (one covariate) or a
## numeric matrix with columns named by 'covariate'.
pm_sp_at <- function(at, covariate) {
  if (is.data.frame(at)) at <- as.matrix(at)
  nm <- colnames(at)
  if (is.matrix(at) && !is.null(nm) && any(nzchar(nm))) {
    bad <- c(setdiff(covariate, nm), setdiff(nm, covariate))
    if (length(bad) || anyDuplicated(nm)) {
      stop("The columns of 'at' must be named by the covariate(s) ", paste(covariate, collapse = ", "),
           ", each once (", if (anyDuplicated(nm)) paste("repeated:", paste(unique(nm[duplicated(nm)]), collapse = ", "))
           else paste("not matched:", paste(bad, collapse = ", ")), ").", call. = FALSE)
    }
    at <- at[, covariate, drop = FALSE]
  }
  if (length(covariate) == 1) {
    if (is.matrix(at) && ncol(at) != 1) {
      stop("With one covariate 'at' must be a vector, or a matrix with one column.", call. = FALSE)
    }
    return(if (is.matrix(at)) as.vector(at) else at)
  }
  if (!(is.matrix(at) && ncol(at) == length(covariate))) {
    stop("With ", length(covariate), " covariates 'at' must be a matrix or data frame with one column per ",
         "covariate (each row a point).", call. = FALSE)
  }
  if (!is.numeric(at)) stop("'at' must be numeric.", call. = FALSE)
  colnames(at) <- covariate
  at
}

## semipred() stage 2: the rows of the curves (pm_semi_design(); derivatives,
## pm_semi_deriv()) with their coefficients and covariance.
pm_sp_design <- function(opt, sm_term, unconditional, deriv) {
  semireg <- opt$semireg
  sm_term <- pm_sm_resolve(semireg, sm_term)
  des <- pm_semi_design(semireg, opt$modelterm, opt$covariate, opt$covariateV, sm_term, opt$mod_df,
                        unconditional = unconditional)
  semer <- des$semer
  if (deriv > 0) des <- pm_semi_deriv(semireg, des, opt$modelterm, opt$covariate, sm_term, opt$mod_df, deriv)
  D_mx <- des$D_mx; beta_u <- des$beta_u; sm_Cov <- des$sm_Cov; sig.epsHat <- des$sig.epsHat
  ncond <- ncol(D_mx)
  if (opt$mean_type == "overall") {
    # overall means (1 - pi) mu of a zero-inflated fit: the rows of log m,
    # with the joint covariance of the count (fixed + smooth) and
    # zero-inflation coefficients from TMB's joint precision (unconditional:
    # its whole inverse) (R/zero-inflation.R)
    nzc <- ncol(lme4::getME(semer, "Z"))
    nb <- length(pm_sr_beta(semer))
    bz <- glmmTMB::fixef(semer)$zi
    Vj <- pm_tmb_cond_cov(semer, nzc, zi = TRUE, full = if (is.null(unconditional)) TRUE else isTRUE(unconditional))
    idx <- c(des$cov_idx, nb + nzc + seq_along(bz))
    a <- pm_zi_augment(D_mx, beta_u, pm_zi_X(semer, des$pred_df, names(bz)), bz, Vj[idx, idx, drop = FALSE])
    D_mx <- a$K; beta_u <- a$coef; sm_Cov <- a$vcov / sig.epsHat^2
  }
  # a surface's boundary: the points outside are dropped here, before the
  # bands, the df and the test of equal surfaces, so every table, the test and
  # pred_df use the same points (review-semireg-2 E)
  if (length(opt$covariate) == 2 && !is.null(opt$boundary)) {
    keep <- pm_sp_inside(opt, des$pred_df)
    if (!any(keep)) stop("No prediction point is inside 'boundary'.", call. = FALSE)
    des$keep <- which(keep)                  # (rows of the grid kept: bias_adjust variances, pm_cov_back())
    D_mx <- D_mx[keep, , drop = FALSE]
    des$D_mx <- des$D_mx[keep, , drop = FALSE]
    des$pred_df <- des$pred_df[keep, , drop = FALSE]
    rownames(des$pred_df) <- NULL
  }
  list(des = des, semer = semer, pred_df = des$pred_df, response = des$response, D_mx = D_mx, beta_u = beta_u,
       sm_Cov = sm_Cov, sig.epsHat = sig.epsHat, ncond = ncond)
}

## The df of rows D of the curves (pm_sr_ddf(), as predictmeans() on the fit):
## gaussian fits Satterthwaite at each point, generalized fits the inner-outer
## df of the design's strata (normal without strata). Returns the df and the
## label of the method (NULL: normal).
pm_sp_df <- function(opt, ds, D) {
  D <- D[, seq_len(ds$ncond), drop = FALSE]          # the count model's columns (mean_type = "overall")
  df <- if (is.null(ds$des$cov_idx)) rep(Inf, nrow(D)) else pm_sr_ddf(opt$semireg, D, ds$des$cov_idx, opt$sr_terms)
  lab <- attr(df, "method")
  fb <- attr(df, "df_fallback")
  df <- as.numeric(df)
  df[is.na(df)] <- Inf
  list(df = df, label = lab, fallback = if (isTRUE(fb > 0)) c(fb, length(df)))
}

## The df rule of response-scale differences, from their gradient (pm_diff_resp(), R/covariatemeans.R); NULL: the df of
## the model scale (generalized fits: inner-outer df)
pm_sp_resp_df <- function(opt, ds) if (pm_sr_gaussian(opt$semireg$semer)) function(G) pm_sp_df(opt, ds, G)$df

## The critical values: pointwise t, or the simultaneous band simulated by
## pm_sim_crit() (R/p-adjust.R), whose draws also give the adjusted p-values.
pm_sp_sim <- function(opt, ds, D, df) {
  if (opt$simultaneous) pm_sim_crit(D, ds$sm_Cov, opt$level, df = df, draws = TRUE) else
    list(crit = stats::qt(1 - opt$level/2, df))
}

## What fell back from the method asked for or chosen (settings$fallback, read
## by the advice; review-semireg-2 G): the smoothing-parameter correction not
## available, Satterthwaite df not available at some points (normal there).
## NULL when nothing did.
## Why the correction was wanted: asked for, or the default for a
## generalized fit ('asked' missing in results made before: asked).
pm_sp_unc_why <- function(unc) {
  if (isFALSE(as.logical(unc["asked"]))) "the default for generalized fits" else "unconditional = TRUE"
}

pm_sp_fallback <- function(unc, used, df_fallback) {
  out <- c(if (isTRUE(unc[["requested"]]) && !used) {
    paste0("The smoothing-parameter correction (", pm_sp_unc_why(unc), ") is not available for this fit: the SEs ",
           "and bands are conditional on the smoothing parameters, so somewhat too narrow.")
  }, if (length(df_fallback)) {
    paste0("Satterthwaite df could not be computed at ", df_fallback[1], " of ", df_fallback[2],
           " points: normal (z) limits there.")
  })
  if (length(out)) out
}

## semipred() stage 3: estimates, SEs and two-sided (1 - level) limits of the
## curves, pointwise or simultaneous, back-transformed; the columns of pred_df.
pm_sp_curves <- function(opt, ds, deriv, unconditional, bias_adjust, sigma) {
  semireg <- opt$semireg; semer <- ds$semer; pred_df <- ds$pred_df; response <- ds$response
  D_mx <- ds$D_mx; trans <- opt$trans; level <- opt$level
  df_label <- "normal (semireg)"
  df_fallback <- NULL
  # (with contr only the difference of two curves is reported: its own df
  # and critical value, pm_sp_contrast())
  stderr <- ds$sig.epsHat*sqrt(rowSums(as.matrix(D_mx %*% ds$sm_Cov) * as.matrix(D_mx)))
  # points that use a fitted cell at the boundary (separation): curve kept, SE and limits NA (R/fit-health.R); a
  # simultaneous band is taken over the other points (pm_sp_sim(): rows set to 0 are left out)
  bnd <- pm_separated_rows(D_mx, opt$health)
  stderr[bnd] <- NA
  if (is.null(opt$contr)) {
    dfl <- pm_sp_df(opt, ds, D_mx)
    df_fallback <- dfl$fallback
    df_mx <- dfl$df
    if (!is.null(dfl$label)) df_label <- dfl$label
    sim_m <- pm_sp_sim(opt, ds, if (any(bnd)) D_mx * !bnd else D_mx, df_mx)
    crit <- sim_m$crit
  } else {
    df_mx <- rep(Inf, nrow(D_mx))
    sim_m <- NULL
    crit <- stats::qnorm(1 - level/2)
  }
  y_hat <- as.numeric(D_mx%*%ds$beta_u)
  y_hat <- pm_separated_apply(D_mx, opt$health, y_hat, stderr)$est   # (separated points: their limit)
  eta_hat <- y_hat                                 # the model scale, for the stable tables
  # (overall means of a zero-inflated fit: TMB's joint inverse, always available)
  unc <- if (opt$mean_type == "overall") isTRUE(ds$des$unc[["requested"]]) else isTRUE(ds$des$unc[["used"]])
  LL <- y_hat - crit*stderr
  UL <- y_hat + crit*stderr
  glmm <- !isLMM(semer) && deriv == 0              # a generalized fit's curves: back-transformed by the inverse link
  fam <- if (!isLMM(semer)) (if (inherits(semer, "glmmTMB")) semer$modelInfo$family else slot(semer, "resp")$family)

  # the back-transformation of the curves: one rule with covariatemeans()
  # (pm_cov_back()): 'trans', else the inverse link, else the inverse of a
  # response transformed in the formula (log(y), sqrt(y), ...); bias_adjust
  # gives the mean of the response instead of the back-transformed fitted value
  # (the smooths' random effects are the curves, not variation to average over)
  bt <- if (deriv == 0) pm_cov_back(semer, trans, bias_adjust, sigma, exclude = names(semireg$smooths$maps),
                                    smooths = semireg$smooths, rg = ds$des$KK$refgrid, rows = ds$des$keep) else
    list(h = NULL, d = NULL, kind = "none", link_scale = FALSE, adjusted = FALSE)
  if (deriv > 0 && !isFALSE(bias_adjust)) warning("'bias_adjust' is not used with 'deriv' (model scale).", call. = FALSE)
  if (is.null(trans) && !is.null(bt$h) && !glmm) trans <- bt$h      # a transformed response: its inverse
  if (is.null(trans) || (glmm && isTRUE(bt$link_scale) && !isTRUE(bt$adjusted))) {
    if (glmm) {
      # the means and limits back-transformed with the inverse link, as
      # predictmeans() and covariatemeans() do: h(eta), h(eta -+ crit SE), and
      # the delta-method SE |h'(eta)| SE. (Before 2.0: limits h(eta) -+ crit
      # SE_mu, clipped to [0, 1] for binomial, with SE_mu from the weight
      # h'(eta)^2 / V(mu), which is |h'(eta)| only for canonical links.)
      stderr_mu <- abs(fam$mu.eta(y_hat))*stderr
      lim <- cbind(fam$linkinv(LL), fam$linkinv(UL))
      y_hat <- pm_limit_fix(y_hat, fam$linkinv(y_hat))
      LL <- pmin(lim[, 1], lim[, 2])
      UL <- pmax(lim[, 1], lim[, 2])
      pred_df$SE <- stderr                         # the link scale (the limits are h(eta -+ crit SE))
      pred_df$SE_mu <- stderr_mu
      if (any(is.finite(df_mx))) pred_df$df <- df_mx
    } else {
      pred_df$SE <- stderr
      pred_df$df <- df_mx
    }
  } else {
    h1 <- if (!is.null(bt$h)) bt$h else trans
    y_hat <- h1(y_hat)
    lim <- cbind(h1(LL), h1(UL))
    LL <- pmin(lim[, 1], lim[, 2])
    UL <- pmax(lim[, 1], lim[, 2])
    response <- "Trans_y"                          # the 1.x column of pred_df
  }
  # the back-transformation of the stable tables: 'trans', or the inverse
  # link of a generalized fit (curves only; slopes stay on the link scale)
  glm_back <- isTRUE(bt$link_scale)
  back_info <- if (!is.null(bt$h)) {
    if (isTRUE(bt$adjusted)) list(by = if (glm_back) "the inverse link" else if (!is.null(opt$trans_arg)) "trans" else
                                    "the inverse of the response transformation",
                                  estimate = "mean (bias adjusted)", average = "link")
    else list(by = if (!is.null(opt$trans_arg)) "trans" else if (glm_back) "the inverse link" else
                "the inverse of the response transformation",
              estimate = if (glm_back) (if (pm_sr_design_re(semireg)) "typical cluster (random effects at zero)" else
                                          "mean") else pm_median_label(semer, opt$trans_arg),          # (R/back-transform.R)
              average = "link")
  }
  pred_df[[response]] <- y_hat
  pred_df$LL <- LL
  pred_df$UL <- UL
  for (i in names(pred_df)) {
    if (is(pred_df[, i], "AsIs")) pred_df[, i] <- as.numeric(pred_df[, i])
  }
  list(pred_df = pred_df, response = response, eta_hat = eta_hat, stderr = stderr, df_mx = df_mx, sim_m = sim_m,
       df_label = df_label, df_fallback = df_fallback, unc = unc, glmm = glmm, bt = bt, glm_back = glm_back,
       back_info = back_info)
}

## Points inside the boundary of a surface (all points otherwise).
pm_sp_inside <- function(opt, d) {
  if (length(opt$covariate) == 2 && !is.null(opt$boundary)) pm_points_in_poly(d[, opt$covariate], opt$boundary) else
    rep(TRUE, nrow(d))
}

## semipred() stage 4 (no contr): the stable table of the curves or slopes
## (R/curves.R): model-scale values, pointwise limits, the simultaneous band in
## adj.conf.*, the covariates in their own units.
pm_sp_curve_table <- function(opt, ds, cv, deriv) {
  covariate <- opt$covariate; pred_df <- cv$pred_df; df_mx <- cv$df_mx
  curve_tab <- pm_curve_means(pred_df[, c(opt$vars_tab, covariate), drop = FALSE], cv$eta_hat, cv$stderr, df_mx,
                              stats::qt(1 - opt$level/2, df_mx), h = cv$bt$h, d = cv$bt$d,
                              crit_s = if (opt$simultaneous) cv$sim_m$crit, test = deriv > 0,
                              p_adj = if (opt$simultaneous && deriv > 0) pm_sim_padj(cv$sim_m, cv$eta_hat/cv$stderr, df_mx))
  significant <- NULL
  if (deriv > 0) {
    pred_df$includes0 <- pred_df$LL <= 0 & pred_df$UL >= 0
    pred_df$significant <- !pred_df$includes0
    sig <- pm_deriv_ranges(pred_df, opt$vars_tab, covariate)
    attr(pred_df, "significant") <- sig
    significant <- if (is.null(sig)) data.frame(level = character(0), from = numeric(0), to = numeric(0),
                                                direction = character(0), stringsAsFactors = FALSE) else sig
  }
  list(curve_tab = curve_tab, pairs_tab = NULL, pred_df = pred_df, significant = significant, contr_lev = NULL,
       curve_test = NULL, df_label = cv$df_label, df_fallback = cv$df_fallback, band_points = cv$sim_m$n)
}

## The curves of the table: their labels (one factor's levels, or cells of several factors pasted with ":") in the
## order of the table, that of each row ('lab'), and the rows of each curve (idx: points x curves).
pm_sp_cells <- function(opt, pred_df) {
  vars <- opt$vars_tab
  lab <- do.call(paste, c(lapply(pred_df[vars], as.character), sep = ":"))
  levs <- unique(lab)
  # (levels that contain ":" could paste two cells to one label: the cells are then not identified by labels)
  if (length(levs) != nrow(unique(pred_df[vars]))) {
    stop("The levels of ", paste(vars, collapse = ", "), " contain ':' so that two cells of '",
         opt$modelterm, "' have the ",
         "same label; rename the levels (without ':') to compare cells.", call. = FALSE)
  }
  list(lab = lab, levels = levs,
       idx = matrix(unlist(split(seq_along(lab), factor(lab, levels = levs))), ncol = length(levs)))
}

## What 'contr' asks for: the positions of two curves (two numbers or labels), or a matrix of weights (contrasts x
## curves) from a family of contrast_family(), a matrix, a data frame or a list of weights, as the 'ctrmatrix' of
## contrastmeans() (pm_ctrmatrix_arg(), R/checks.R). 'none': the curves without an estimate (no data in the cell).
pm_sp_contr <- function(contr, cells, none, modelterm) {
  levs <- cells$levels
  known <- paste(paste0(seq_along(levs), " = ", levs), collapse = ", ")
  no_curve <- function(k) stop("The curve of '", levs[k], "' cannot be estimated (no data in this ",
                               "cell): choose another cell.",
                               call. = FALSE)
  plain <- is.atomic(contr) && is.null(dim(contr))
  # (a named vector of weights that sum to 0 is a contrast: positions cannot sum to 0)
  weights <- plain && is.numeric(contr) && !is.null(names(contr)) && all(names(contr) %in% levs) &&
    isTRUE(abs(sum(contr)) < 1e-8)
  if (plain && length(contr) == 2 && !weights) {
    if (is.character(contr)) {
      i <- match(contr, levs)
      if (anyNA(i)) stop("'contr' must be two of the cells of '", modelterm, "' (positions in the table of curves, or ",
                         "labels): ", known, "; not ", paste(contr[is.na(i)], collapse = ", "), ".", call. = FALSE)
      contr <- i
    }
    if (any(!contr %in% seq_along(levs)) || contr[1] == contr[2]) {
      stop("'contr' must be two different positions among the cells of '", modelterm, "': ", known, ".", call. = FALSE)
    }
    # a cell without data has no curve: its model-scale estimate is NA (whatever the response column is called)
    for (k in contr) if (none[k]) no_curve(k)
    return(contr)
  }
  families <- eval(formals(contrast_family)$family)
  if (plain && is.character(contr)) {
    if (length(contr) != 1 || !contr %in% families) {
      stop("'contr' must be two curves of '", modelterm, "' (positions or labels: ", known,
           "), a family of contrasts (",
           paste0("\"", families, "\"", collapse = ", "),
           "), or weights of the curves (a matrix with a row per contrast, ",
           "or a named list).", call. = FALSE)
    }
    if (sum(!none) < 2) stop("'contr' needs at least two curves with data.", call. = FALSE)
    if (any(none)) message("Left out of the contrasts (no data in the cell): ", paste(levs[none], collapse = ", "))
    contr <- contrast_family(levs[!none], contr)
  }
  W <- pm_ctrmatrix_arg(contr, levs, arg = "contr", means = "curves")
  W <- matrix(W, nrow(W), dimnames = dimnames(W))                           # (without the attributes of the families)
  size <- apply(abs(W), 1, max)
  if (any(size == 0)) stop("'contr': a contrast has only zero weights.", call. = FALSE)
  if (any(abs(rowSums(W)) > 1e-8*size)) {
    stop("'contr': the weights of a contrast of curves must sum to 0 (", paste(levs, collapse = ", "), "). To average ",
         "the curves of a factor, leave it out of 'modelterm'.", call. = FALSE)
  }
  used <- colSums(abs(W)) > 0
  if (any(used & none)) no_curve(which(used & none)[1])
  pair <- pm_sp_is_pair(W)
  lab <- rownames(W)
  if (is.null(lab)) lab <- character(nrow(W))
  own <- ifelse(pair, paste(levs[max.col(W, "first")], "-", levs[max.col(-W, "first")]),
                paste("contrast", seq_len(nrow(W))))
  rownames(W) <- ifelse(is.na(lab) | !nzchar(lab), own, lab)
  if (anyDuplicated(rownames(W))) stop("'contr': two contrasts have the same name.", call. = FALSE)
  W
}

## The rows of the contrasts are dense (contrasts x points, a column per coefficient): their size checked first
## (200 MB; 30 curves in all pairs at 60 points are 26100 rows).
pm_sp_size <- function(nc, np, p) {
  if (as.numeric(nc)*np*p > 2.5e7) {
    stop(nc, " contrasts at ", np, " points are too many for one table: give fewer points in 'at' or only the ",
         "contrasts of interest.", call. = FALSE)
  }
}

## The rows of W that are differences of two curves (weights 1 and -1).
pm_sp_is_pair <- function(W) rowSums(W != 0) == 2 & rowSums(W == 1) == 1 & rowSums(W == -1) == 1

## semipred() stage 4 (contr): the difference between the two curves
## (surfaces): the one calculation of covariatemeans(contr = ) (pm_diff_table(),
## R/covariatemeans.R), with the covariance of the fixed and smooth
## coefficients; and the max-|t| test of equal curves. Several contrasts: pm_sp_contrasts().
pm_sp_contrast <- function(opt, ds, cv, deriv = 0) {
  covariate <- opt$covariate; level <- opt$level
  pred_df <- cv$pred_df; response <- cv$response; bt <- cv$bt
  significant <- NULL
  vars <- opt$vars_tab
  cells <- pm_sp_cells(opt, pred_df)
  lab <- cells$lab
  grp_fct_levl <- cells$levels
  grp_fct <- factor(lab, levels = grp_fct_levl)
  none <- colSums(!is.na(matrix(cv$eta_hat[cells$idx], nrow(cells$idx)))) == 0
  contr <- pm_sp_contr(opt$contr, cells, none, opt$modelterm)
  if (is.matrix(contr)) return(pm_sp_contrasts(opt, ds, cv, contr, cells, deriv))
  plt_df_lst <- lapply(split(pred_df, grp_fct), function(x) x[, !names(x) %in% vars, drop = FALSE])
  plt_df_contr <- plt_df_lst[[grp_fct_levl[contr[1]]]] - plt_df_lst[[grp_fct_levl[contr[2]]]]
  diff_covarn <- setdiff(names(plt_df_contr), c("SE", response, "LL", "UL"))
  plt_df_contr[, diff_covarn] <- plt_df_lst[[grp_fct_levl[contr[1]]]][, diff_covarn]
  D_mx_lst <- lapply(split(data.frame(as.matrix(ds$D_mx), check.names = FALSE), grp_fct), as.matrix)
  D_a <- D_mx_lst[[grp_fct_levl[contr[1]]]]
  D_b <- D_mx_lst[[grp_fct_levl[contr[2]]]]
  # a level whose curve averages over an empty cell: the two curves compared on
  # the cells both have, as predictmeans() pairs (R/empty-cells.R)
  nr <- nrow(D_a)
  cc <- pm_sp_common_cells(ds, Matrix::sparseMatrix(i = rep(seq_len(nr), 2), j = as.vector(cells$idx[, contr]),
                                                    x = rep(c(1, -1), each = nr), dims = c(nr, nrow(ds$D_mx))),
                           opt, deriv, !is.null(bt$v))
  if (!is.null(cc)) {
    if (any(cc$na)) stop("The two curves of 'contr' have no cell in common (empty cells), so they cannot be compared.",
                         call. = FALSE)
    D_a <- pm_sp_part_rows(ds, cc$W)
    D_b <- pm_sp_part_rows(ds, -cc$W)
  }
  dfl <- pm_sp_df(opt, ds, D_a - D_b)
  df_c <- dfl$df
  # (the df of the two curves themselves, for the advice on a difference judged between groups)
  curve_df <- tryCatch(pm_sp_df(opt, ds, rbind(D_a, D_b))$df, error = function(e) NULL)
  df_label <- if (!is.null(dfl$label)) dfl$label else cv$df_label
  # (points of the difference at the boundary, R/fit-health.R: left out of the simultaneous band)
  D_d <- D_a - D_b
  bnd_c <- pm_separated_rows(D_d, opt$health)
  sim_c <- pm_sp_sim(opt, ds, if (any(bnd_c)) D_d * !bnd_c else D_d, df_c)
  crit_c <- sim_c$crit
  one <- length(covariate) == 1
  # (random slopes or curves with bias_adjust: each row its own variance, pm_cov_back())
  v_ab <- if (!is.null(bt$v)) split(bt$v, grp_fct)
  res <- pm_diff_table(if (one) plt_df_contr[[covariate]] else seq_len(nrow(D_a)), D_a, D_b, ds$beta_u,
                       ds$sig.epsHat^2*as.matrix(ds$sm_Cov), df_c, crit_c,
                       h = if (is.null(bt$v)) bt$h else bt$hv, d1 = if (is.null(bt$v)) bt$d else bt$dv, kind = bt$kind,
                       va = v_ab[[grp_fct_levl[contr[1]]]], vb = v_ab[[grp_fct_levl[contr[2]]]],
                       work = bt$work, health = opt$health,
                       resp = pm_diff_resp(pm_sp_resp_df(opt, ds), ds$sm_Cov, level, opt$simultaneous))
  tab <- res$table
  pairs_tab <- pm_diff_pairs(tab, covariate, grp_fct_levl[contr], level, kind = res$kind, back = res$back,
                             crit_s = if (opt$simultaneous) crit_c,
                             p_adj = if (opt$simultaneous) pm_sim_padj(sim_c, tab$diff/tab$ses, df_c),
                             x = plt_df_contr[, covariate, drop = FALSE], resp = res$resp)
  contr_lev <- grp_fct_levl[contr]
  # the factor levels of the two cells (rows of the grid), for the advice on their data
  contr_cells <- pred_df[match(contr_lev, lab), vars, drop = FALSE]
  # do the curves differ anywhere? The max-|t| test over the covariate
  # values: the p-value is the smallest level at which the simultaneous band
  # of the difference leaves out zero somewhere (simulated with the
  # covariance of the fixed and smooth coefficients, as the band). A Wald F
  # test of the shrunken smooth coefficients would not have an F
  # distribution; this one needs none.
  sim_t <- if (opt$simultaneous) sim_c else pm_sim_crit(D_a - D_b, ds$sm_Cov, level, df = df_c, draws = TRUE)
  t_c <- tab$diff/tab$ses
  p_any <- suppressWarnings(min(pm_sim_padj(sim_t, t_c, df_c), na.rm = TRUE))
  # (no test when points of the difference are at the boundary: their SEs are NA, R/fit-health.R)
  curve_test <- if (is.finite(p_any) && !any(is.na(tab$ses) & !is.na(tab$diff))) data.frame(statistic = max(abs(t_c), na.rm = TRUE), method = "max-|t| (simulated)",
                                                   points = sum(is.finite(t_c)), p.value = p_any)
  if (one) significant <- res$significant
  if (cv$glmm) {
    # a GLMM: the columns of covariatemeans(contr = ); SE_contr on the model scale
    if (!one) {
      resp_sc <- opt$contr_scale == "response"
      plt_df_contr[[response]] <- if (resp_sc) tab$response.diff else tab$diff
      plt_df_contr$LL <- if (resp_sc) tab$response.LL else tab$LL
      plt_df_contr$UL <- if (resp_sc) tab$response.UL else tab$UL
    }
    pred_df <- cbind(plt_df_contr[setdiff(diff_covarn, c("SE_mu", "significant"))],
                     tab[setdiff(names(tab), c("xvar", "Df"))])
    pred_df$SE_contr <- tab$ses
  } else {
    # a linear model: the 1.x columns, then the indicator columns
    plt_df_contr[[response]] <- tab$diff
    plt_df_contr$LL <- tab$LL
    plt_df_contr$UL <- tab$UL
    if (!one) plt_df_contr$significant <- tab$significant
    pred_df <- plt_df_contr
    pred_df$SE_contr <- tab$ses
    pred_df$df <- tab$Df
    pred_df$SE <- NULL
    pred_df$SE_mu <- NULL
    pred_df$includes0 <- tab$includes0
    pred_df$significant <- tab$significant
  }
  if (one) attr(pred_df, "significant") <- res$significant
  if (!is.null(cc)) {
    pred_df$over <- cc$over
    pairs_tab$over <- cc$over
  }
  list(curve_tab = NULL, pairs_tab = pairs_tab, pred_df = pred_df, significant = significant, contr_lev = contr_lev,
       curve_test = curve_test, df_label = df_label, df_fallback = dfl$fallback, band_points = sim_c$n,
       curve_df = curve_df, contr_cells = contr_cells)
}

## semipred() stage 4, several contrasts of the curves ('W': contrasts x curves, pm_sp_contr()): the points of each
## contrast below each other in one table, so the df, the band and the tests come from one calculation. The
## simultaneous band and p.adj hold jointly over the points and the contrasts (one simulated maximum, pm_sim_crit());
## the test of each contrast is the max-|t| over its own points ('p.value': that of the call with its two curves) and
## adjusted for the others ('p.adj', from the joint maximum: below the level exactly where the joint band leaves out
## zero somewhere along that contrast).
pm_sp_contrasts <- function(opt, ds, cv, W, cells, deriv = 0) {
  covariate <- opt$covariate; level <- opt$level; bt <- cv$bt
  idx <- cells$idx
  np <- nrow(idx)
  D <- as.matrix(ds$D_mx)
  pm_sp_size(nrow(W), np, ncol(D))
  # rows of the table: the points of contrast 1, of contrast 2, ...; C: their weights over the rows of D
  weights <- function(W) {
    at <- which(W != 0, arr.ind = TRUE)
    Matrix::sparseMatrix(i = as.vector(outer(seq_len(np), (at[, 1] - 1)*np, "+")), j = as.vector(idx[, at[, 2]]),
                         x = rep(W[at], each = np), dims = c(nrow(W)*np, nrow(D)))
  }
  cc <- pm_sp_common_cells(ds, weights(W), opt, deriv, !is.null(bt$v))
  if (!is.null(cc) && any(cc$na)) {
    bad <- rowsum(as.integer(cc$na), rep(seq_len(nrow(W)), each = np))[, 1] > 0
    txt <- paste(rownames(W)[bad], collapse = ", ")
    if (all(bad)) stop("The curves of 'contr' have no cell in common (empty cells), so they cannot be compared: ",
                       txt, ".",
                       call. = FALSE)
    message("Left out (their curves have no cell in common): ", txt)
    keep <- rep(!bad, each = np)
    W <- W[!bad, , drop = FALSE]
    cc <- list(W = cc$W[keep, , drop = FALSE], sub = cc$sub[keep], over = cc$over[keep])
    if (!any(cc$sub)) cc <- NULL
  }
  id <- rep(seq_len(nrow(W)), each = np)
  rows_of <- function(s) {                       # the curves with positive (s = 1) or negative weights, summed
    P <- s*W
    P[P < 0] <- 0
    R <- as.matrix(weights(P) %*% replace(D, is.na(D), 0))
    if (!is.null(cc)) R[cc$sub, ] <- pm_sp_part_rows(ds, s*cc$W[cc$sub, , drop = FALSE])
    colnames(R) <- colnames(D)
    R
  }
  D_a <- rows_of(1)
  D_b <- rows_of(-1)
  D_d <- D_a - D_b
  dfl <- pm_sp_df(opt, ds, D_d)
  df <- dfl$df
  bnd <- pm_separated_rows(D_d, opt$health)
  sim <- pm_sim_crit(if (any(bnd)) D_d * !bnd else D_d, ds$sm_Cov, level, df = df, draws = TRUE, by = id)
  crit <- if (opt$simultaneous) sim$crit else stats::qt(1 - level/2, df)
  V <- ds$sig.epsHat^2*as.matrix(ds$sm_Cov)
  x <- ds$pred_df[idx[rep(seq_len(np), nrow(W)), 1], covariate, drop = FALSE]
  resp <- pm_diff_resp(pm_sp_resp_df(opt, ds), ds$sm_Cov, level, opt$simultaneous)
  # differences of two curves: the pairs' calculation, also on the response scale; other contrasts: their own there
  pairs <- all(pm_sp_is_pair(W))
  one <- length(covariate) == 1
  ab <- if (pairs) cbind(max.col(W, "first"), max.col(-W, "first"))
  vrow <- function(k) if (!is.null(bt$v)) bt$v[as.vector(idx[, k])]
  h <- if (is.null(bt$v)) bt$h else bt$hv
  d1 <- if (is.null(bt$v)) bt$d else bt$dv
  res <- pm_diff_table(if (one) x[[1]] else seq_along(id), D_a, D_b, ds$beta_u, V, df, crit, h = if (pairs) h, d1 = d1,
                       kind = bt$kind, va = vrow(ab[, 1]), vb = vrow(ab[, 2]), work = bt$work, health = opt$health,
                       resp = resp)
  if (!pairs && !is.null(h)) {
    res[c("table", "resp")] <- pm_sp_contrast_response(res$table, ds, W, cells, cc, D, V, h, d1, bt,
                                                               opt$health, df, crit,
                                                       resp)
    res$kind <- bt$kind
    res$back <- TRUE
  }
  tab <- res$table
  t <- tab$diff/tab$ses
  pairs_tab <- pm_diff_pairs(tab, covariate,
                             if (pairs) split(cells$levels[ab[id, ]], rep(1:2, each = length(id))), level,
                             kind = res$kind, back = res$back, crit_s = if (opt$simultaneous) crit,
                             p_adj = if (opt$simultaneous) pm_sim_padj(sim, t, df), x = x, resp = res$resp,
                             contrast = rownames(W)[id])
  if (!is.null(cc)) pairs_tab$over <- ifelse(cc$sub, cc$over, NA_character_)
  # the test of each contrast (none where points have an estimate but no SE, as for two curves)
  tests <- do.call(rbind, lapply(seq_len(nrow(W)), function(k) {
    r <- which(id == k)
    tr <- t[r]
    ok <- any(is.finite(tr)) && !any(is.na(tab$ses[r]) & !is.na(tab$diff[r]))
    p <- function(M) if (!ok || is.null(M)) NA_real_ else
      min(pm_sim_padj(list(M = M, tdist = sim$tdist), tr, df[r]), na.rm = TRUE)
    data.frame(contrast = rownames(W)[k], statistic = if (ok) max(abs(tr), na.rm = TRUE) else NA_real_,
               method = "max-|t| (simulated)", points = sum(is.finite(tr)),
               p.value = p(sim$M_by[, k]), p.adj = p(sim$M))
  }))
  sig <- if (one) {
    s <- pm_diff_ranges(tab, id)
    cbind(contrast = rownames(W)[s$by], s[names(s) != "by"])
  }
  used <- which(colSums(abs(W)) > 0)
  curve_df <- tryCatch(pm_sp_df(opt, ds, D[as.vector(idx[, used]), , drop = FALSE])$df, error = function(e) NULL)
  list(curve_tab = NULL, pairs_tab = pairs_tab, pred_df = pm_pairs_tidy(pairs_tab), significant = sig,
       contr_lev = rownames(W), contr_weights = W, curve_test = tests,
       df_label = if (!is.null(dfl$label)) dfl$label else
         cv$df_label, df_fallback = dfl$fallback, band_points = sim$n, curve_df = curve_df,
       contr_cells = cv$pred_df[idx[1, used], opt$vars_tab, drop = FALSE])
}

## The response scale of contrasts of three or more curves: sum_k c_k h(eta_k) at each point, its delta-method SE and
## profile limits, as contrastmeans() has them (pm_dist_contrasts(), R/response-limits.R). Each contrast in the space
## of its own curves (np points x their number; on their common cells where one averages over an empty cell). Returns
## the table with the columns of pm_diff_table() and its 'resp'.
pm_sp_contrast_response <- function(tab, ds, W, cells, cc, D, V, h, d1, bt, health, df, crit, resp) {
  np <- nrow(cells$idx)
  b <- as.numeric(ds$beta_u)
  at <- function(f, x, v) as.numeric(if (is.null(v)) f(x) else f(x, v))
  cell <- if (!is.null(cc)) match(cells$lab[ds$des$KK$refgrid$key], cells$levels)   # (the curve of each grid row)
  parts <- lapply(seq_len(nrow(W)), function(i) {
    k <- which(W[i, ] != 0)
    w <- W[i, k]
    r <- (i - 1)*np + seq_len(np)
    row <- as.vector(cells$idx[, k])
    K <- if (!is.null(cc) && any(cc$sub[r])) {
      R <- do.call(rbind, lapply(seq_along(k), function(j) {
        pm_sr_grid_rows(ds$des, (cc$W[r, , drop = FALSE] %*% Matrix::Diagonal(x = as.numeric(cell == k[j])))/w[j])
      }))
      colnames(R) <- colnames(D)
      R
    } else D[row, , drop = FALSE]
    KV <- K %*% V
    m <- pm_separated_apply(K, health, as.numeric(K %*% b), sqrt(pmax(rowSums(KV * K), 0)))
    v <- if (!is.null(bt$v)) bt$v[row]
    fin <- is.finite(m$est)
    G <- ifelse(fin, at(d1, m$est, v), 0) * K
    G <- Reduce(`+`, lapply(seq_along(k), function(j) w[j]*G[(j - 1)*np + seq_len(np), , drop = FALSE]))
    mu <- matrix(pm_limit_fix(m$est, at(h, m$est, v)), np)
    ws <- pm_work_scale(m$est, NULL, m$est, m$se, bt$work$h, NULL, v = if (is.null(v)) bt$work$s2 else v,
                        method = bt$work$method)
    list(est = drop(mu %*% w), G = G, sep = rowSums(matrix(m$sep, np)) > 0,
         dist = pm_dist_contrasts(ws, tcrossprod(KV, K), do.call(cbind, lapply(w, function(z) diag(z, np)))))
  })
  G <- do.call(rbind, lapply(parts, `[[`, "G"))
  se <- sqrt(rowSums((G %*% V) * G))
  se[is.na(tab$ses) | unlist(lapply(parts, `[[`, "sep"))] <- NA
  tab$response.diff <- unlist(lapply(parts, `[[`, "est"))
  tab$response.ses <- se
  rs <- resp(G, is.finite(se) & se > 0, df, crit)
  # (the limits of each contrast: the rows of the others are not in its search)
  dist <- function(q, side) {
    unlist(lapply(seq_along(parts), function(i) parts[[i]]$dist(q[(i - 1)*np + seq_len(np)], side)))
  }
  rs$lim <- pm_response_lim(tab$response.diff, se, dist)
  list(table = tab, resp = rs)
}

## Differences and contrasts of curves (rows C over the rows of the table of curves) when a curve averages over an
## empty cell: on the cells the curves have in common, point by point, from the weights of the common-cell
## comparisons of Kmatrix() (pm_empty_cells()$compare(), R/empty-cells.R), so the difference is that of predictmeans()
## pairs. NULL when no curve of C averages over an empty cell, else list(W: weights over the rows of the reference
## grid, sub: the rows of C compared so, na: no cell in common, over). A stop where the common-cell rows are not built
## (derivatives, overall means of a zero-inflated fit, row-wise bias_adjust variances, a surface's boundary): the rows
## of D there are not plain basis rows, so rebuilding them from the basis would compare the wrong quantity.
pm_sp_common_cells <- function(ds, C, opt, deriv = 0, row_var = FALSE) {
  ec <- ds$des$KK$empty_cells
  if (is.null(ec) || !any(ec$affected[Matrix::colSums(C != 0) > 0])) return(NULL)
  why <- c(if (deriv > 0) "'deriv'", if (opt$mean_type == "overall") "mean_type = \"overall\"",
           if (row_var) "bias_adjust with random slopes or curves", if (!is.null(ds$des$keep)) "'boundary'")
  if (length(why)) {
    stop("A curve of 'contr' averages over an empty cell (no data), so the curves are compared on the cells ",
         "they have in common; this is not available with ", paste(why, collapse = " or "),
         ". Compare two cells of the ",
         "full factor term instead (e.g. modelterm = \"A:B\" with a factor of the cells).", call. = FALSE)
  }
  ec$compare(as.matrix(C))[c("W", "sub", "na", "over")]
}

## The design rows of the grid weights W > 0 (the curves with positive weights of a comparison on common cells).
pm_sp_part_rows <- function(ds, W) {
  W@x[W@x < 0] <- 0
  D <- pm_sr_grid_rows(ds$des, Matrix::drop0(W))
  colnames(D) <- colnames(as.matrix(ds$D_mx))
  D
}

## Rows of the design of the fixed and smooth coefficients (the columns of des$D_mx) for the weights W over the rows of
## the reference grid: comparisons on common cells (semipred() curves, pm_srm_common())
pm_sr_grid_rows <- function(des, W) {
  rg <- des$KK$refgrid
  g <- list(grid = rg$grid, W = W, empty = rep(FALSE, nrow(W)))
  smooth_basis <- function(nd) do.call(cbind, pm_sm_predict(des$semireg$smooths, nd, des$sm_term))
  cbind(as.matrix(pm_refgrid_average(g, rg$basis))[, colnames(des$K), drop = FALSE],
        as.matrix(pm_refgrid_average(g, smooth_basis)))
}

## semipred() stage 5: the classed result (settings, legacy columns, plot
## data, advice, plot).
pm_sp_result <- function(opt, ds, cv, tb, deriv) {
  semireg <- opt$semireg
  pred_df <- tb$pred_df
  rownames(pred_df) <- NULL
  settings <- pm_curve_settings(semireg, opt$modelterm, opt$covariate, opt$level, tb$df_label, opt$mean_type,
                                cv$back_info, contr = tb$contr_lev, band = opt$band, test = tb$curve_test,
                                vcov = if (cv$unc) "unconditional (smoothing-parameter uncertainty included)" else
                                  if (isTRUE(ds$des$unc[["requested"]])) paste0("conditional on the smoothing parameters ",
                                    "(the correction, ", pm_sp_unc_why(ds$des$unc), ", is not available for this fit)")
                                  else "conditional on the smoothing parameters",
                                deriv = deriv, unconditional = cv$unc, boundary = !is.null(opt$boundary),
                                bias_adjust = cv$bt$sd,       # (the SD averaged over; one per point with slopes)
                                # a simultaneous band holds over these points only (the grid or 'at')
                                band_points = if (opt$simultaneous) tb$band_points,
                                fallback = pm_sp_fallback(ds$des$unc, cv$unc, tb$df_fallback),
                                sm_term = ds$des$sm_term,
                                sm_left_out = if (length(ds$des$sm_left_out)) ds$des$sm_left_out,
                                covariates = pm_cov_fixed(ds$des$pred_df, c(opt$vars_tab, opt$covariate)),
                                response = pm_response_label_info(semireg, opt$trans_arg, cv$glm_back, !is.null(cv$bt$h),
                                                                  from_formula = is.null(opt$trans_arg)),
                                contr_scale = if (!is.null(opt$contr)) opt$contr_scale,
                                contr_weights = tb$contr_weights)     # (several contrasts: contrasts x curves)
  out <- pm_curve_result(means = if (deriv == 0) tb$curve_tab, slopes = if (deriv > 0) tb$curve_tab,
                         pairs = tb$pairs_tab, settings = settings,
                         legacy = list(plt = FALSE, pred_df = pred_df, significant = tb$significant),
                         fun = "semipred")
  attr(out, "plot_data") <- pm_curve_plot_data(semireg, c(opt$vars_tab, opt$covariate), trans = opt$trans_arg)
  # (the fit's own rows first: within a level they print in this order)
  out <- pm_add_advice(out, pm_sr_fit_conv_advice(semireg, opt$health),
                       tryCatch(pm_semipred_advice(out, semireg, curve_df = if (is.null(opt$contr)) cv$df_mx else
                         tb$curve_df, cells = tb$contr_cells), error = function(e) NULL),
                       pm_sm_covariate_advice(semireg, ds$des$sm_term, opt$covariate))
  pm_curve_add_plot(out, opt$pargs, opt$draw)
}

## The smooth blocks of 'sm_term' (NULL: all). Each entry may be a block name
## (names(fit$u_lst), e.g. "s_pressure_QB200"), a smooth as mgcv labels it
## ("s(pressure):QB200"), a term as written in the formula
## ("s(pressure, by = QB, k = 4)": all its blocks, matched by its covariates
## and its 'by' or factor term) or a covariate ("pressure": every smooth of
## it). Returns block names in the order of the fit.
pm_sm_resolve <- function(fit, sm_term = NULL) {
  if (is.null(sm_term)) return(NULL)
  sm <- fit$smooths
  if (is.null(sm)) return(sm_term)                 # (1.x smoothZ fits: pm_semi_design() stops)
  blk <- intersect(names(fit$u_lst), names(sm$maps))
  # per block: the mgcv labels, covariates and 'by' variables of its smooths
  info <- lapply(blk, function(b) {
    s <- sm$sms[vapply(sm$maps[[b]], `[[`, 1L, "sm")]
    by <- unique(vapply(s, `[[`, "", "by"))
    by <- unique(c(by, unlist(sm$derived[intersect(by, names(sm$derived))])))
    list(labels = vapply(s, `[[`, "", "label"), vars = unique(unlist(lapply(s, `[[`, "term"))), by = by,
         pm = any(startsWith(vapply(s, function(z) as.character(if (is.null(z$id)) "" else z$id), ""), "pm:")))
  })
  names(info) <- blk
  norm <- function(z) gsub("\\s+", "", z)
  as_term <- function(t) {
    e <- tryCatch(str2lang(t), error = function(err) NULL)
    if (!is.call(e) || !deparse(e[[1]]) %in% c("s", "te", "t2", "ti")) return(NULL)
    a <- as.list(e)[-1]
    nm <- if (is.null(names(a))) rep("", length(a)) else names(a)
    un <- lapply(a[nm == ""], all.vars)
    v <- unlist(un)
    fac <- if ("by" %in% nm) all.vars(a[["by"]]) else character(0)
    # s(x, f1*f2): the factor term is an unnamed argument; its variables are not covariates
    cov_vars <- unique(unlist(lapply(info, `[[`, "vars")))
    fac <- c(fac, setdiff(v, cov_vars))
    # derived factors (f1_f2 of s(x, f1*f2)) count when all their factors are given
    fac <- c(fac, names(Filter(function(d) all(d %in% fac), sm$derived)))
    list(vars = intersect(v, cov_vars), fac = fac, basis = if ("xt" %in% nm) pm_sm_xt_name(a[["xt"]]))
  }
  pick <- lapply(sm_term, function(t) {
    if (t %in% blk) return(t)
    hit <- blk[vapply(info, function(i) norm(t) %in% norm(i$labels), logical(1))]
    if (length(hit)) return(hit)
    tm <- as_term(t)
    if (!is.null(tm) && length(tm$vars)) {
      # a factor term: the blocks of its factors, and the common curve of an
      # expanded s(x, f1*f2); none: the plain smooth only
      hit <- blk[vapply(info, function(i) setequal(i$vars, tm$vars) &&
                          if (length(tm$fac)) all(i$by %in% c(tm$fac, "NA")) && (any(i$by %in% tm$fac) || i$pm) else
                            all(i$by == "NA") && !i$pm, logical(1))]
      # smooths with the same label carry a tag ("s(u,v)[b1]", "s(x)[2]"): the
      # basis named in the term picks its own; otherwise one tag is needed
      tags <- lapply(info[hit], function(i) unique(sub("^.*\\[(.*)\\]$", "\\1", grep("\\]$", i$labels, value = TRUE))))
      if (!is.null(tm$basis) && any(vapply(tags, function(g) tm$basis %in% g, logical(1)))) {
        hit <- hit[vapply(tags, function(g) tm$basis %in% g, logical(1))]
      } else if (length(unique(unlist(tags))) > 1) {
        stop("'sm_term' \"", t, "\" matches several smooths written alike: give one by its label (",
             paste(unique(unlist(lapply(info[hit], `[[`, "labels"))), collapse = ", "), ") or block name (",
             paste(hit, collapse = ", "), ").", call. = FALSE)
      }
      if (length(hit)) return(hit)
    }
    hit <- blk[vapply(info, function(i) t %in% i$vars, logical(1))]
    if (length(hit)) return(hit)
    stop("'sm_term' \"", t, "\" is not a smooth of this fit. Give smooths as labelled (",
         paste(unique(unlist(lapply(info, `[[`, "labels"))), collapse = ", "), "), terms as written in the formula, ",
         "block names (", paste(blk, collapse = ", "), ") or covariates (",
         paste(unique(unlist(lapply(info, `[[`, "vars"))), collapse = ", "), ").", call. = FALSE)
  })
  blk[blk %in% unlist(pick)]
}

## Advice: smooths in the prediction that do not involve 'covariate' (they add
## a constant, their average over the grid, to the curve).
pm_sm_covariate_advice <- function(fit, blocks, covariate) {
  sm <- fit$smooths
  if (is.null(sm) || !length(blocks)) return(NULL)
  other <- blocks[vapply(blocks, function(b) {
    v <- unique(unlist(lapply(sm$sms[vapply(sm$maps[[b]], `[[`, 1L, "sm")], `[[`, "term")))
    !any(covariate %in% v)
  }, logical(1))]
  if (!length(other)) return(NULL)
  pm_advice("smooth_other_covariate", paste0(
    "The smooth(s) ", paste(other, collapse = ", "), " do not involve ", paste(covariate, collapse = ", "),
    ": they enter the curves as a constant (at the reference values of their own covariates). ",
    "sm_term = \"", covariate[1], "\" uses the smooths of ", covariate[1], " only."), "note")
}

## Has a semireg fit random terms besides its smooths (blocks, plots, ...)?
pm_sr_design_re <- function(semireg) {
  semer <- semireg$semer
  cn <- tryCatch(if (inherits(semer, "glmmTMB")) semer$modelInfo$reTrms$cond$cnms else lme4::getME(semer, "cnms"),
                 error = function(e) NULL)
  length(setdiff(names(cn), names(semireg$refit$smoothZ))) > 0
}




## The positions in CovMat of the fixed effects and of the smooth blocks
## 'blocks' (the order of the fit: that of u_lst and of Z).
pm_sr_cov_idx <- function(semireg, blocks) {
  ci <- semireg$Cov_ind
  p <- length(pm_sr_beta(semireg$semer))
  c(seq_len(p), unlist(lapply(blocks, function(b) (ci[match(b, names(ci)) - 1] + 1):ci[match(b, names(ci))])))
}

## The covariance (relative to sigma^2) of (beta, u of 'blocks') for
## semipred() and predict.semireg(): with unconditional = TRUE the
## smoothing-parameter correction (pm_sr_uncond(), R/semireg-engine.R;
## computed once per fit), when it is available. NULL 'unconditional': the
## default, with the correction for generalized models (not gaussian ones), as
## the coverage simulation showed (dev/sim-curve-difference.R). 'unc' records
## whether it was requested, used and asked for (review-semireg-2 G).
## cov = FALSE: only 'unc' (the design only: derivatives).
pm_sr_coef_cov <- function(semireg, blocks, unconditional = NULL, cov = TRUE) {
  asked <- !is.null(unconditional)
  if (is.null(unconditional)) unconditional <- !pm_sr_gaussian(semireg$semer)
  unc <- c(requested = isTRUE(unconditional), used = FALSE, asked = asked)
  if (!cov) return(list(V = NULL, unc = unc))
  idx <- pm_sr_cov_idx(semireg, blocks)
  V <- semireg$CovMat[idx, idx]
  if (isTRUE(unconditional)) {
    corr <- pm_sr_uncond_cached(semireg)
    if (!is.null(corr)) {
      V <- as.matrix(V) + corr[idx, idx]
      unc[["used"]] <- TRUE
    }
  }
  list(V = V, unc = unc)
}


## The design of semipred(): rows D = [K, Z] of the fixed part and the smooth
## basis on the reference grid of 'modelterm' (and covariate values), the
## estimates (beta, u) and their covariance up to sigma^2. Also used by
## predictmeans() for semireg fits.
pm_semi_design <- function(semireg, modelterm, covariate, covariateV, sm_term, mod_df, unconditional = NULL,
                           cov = TRUE, cov_reduce = mean, weights = "equal") {
  semer <- semireg$semer
  betaHat <- pm_sr_beta(semer)
  sig.epsHat <- sigma(semer) 
  
  # Kmatrix() understands 'semireg' objects directly: it uses the semireg
  # data and carries smooth-only covariates in its reference grid. The smooth
  # basis below is averaged over the same grid rows (pm_refgrid_average()), so
  # cov_reduce acts on the fixed and smooth parts alike. (Without 'modelterm' the rows are the covariates' values:
  # any one of them names the term.)
  KK <- Kmatrix(semireg, modelterm[1], covariate, covariateV, cov_reduce = cov_reduce, weights = weights)

  response <- response0 <- KK$response
  K <- KK$K[, colnames(model.matrix(semer)), drop=FALSE]
  pred_df <- KK$fctnames
  if (!(response %in% names(mod_df))) {   # all.vars(str2expression(response0))]
    mod_df[["response_y"]] <- eval(parse(text=response), mod_df)
    names(pred_df)[names(pred_df)==response] <- "response_y" 
    response <- "response_y"
  }
  
  if (is.null(semireg$smooths)) {
    stop("This fit has its smooths in 'smoothZ' (smZ(), before 2.0): refit it with the smooths in the formula ",
         "(see vignette(\"migrating\")).", call. = FALSE)
  }
  # the blocks by name, their design for the grid from the stored mgcv smooth
  # objects (R/semireg-smooth.R); random curves (s(x) | g) are random
  # effects, not part of the population curves
  blk <- intersect(names(semireg$u_lst), names(semireg$smooths$maps))
  if (is.null(sm_term)) sm_term <- blk
  bad <- setdiff(sm_term, blk)
  if (length(bad)) stop("'sm_term' must be among the smooth blocks: ", paste(blk, collapse = ", "), call. = FALSE)
  blocks <- blk[blk %in% sm_term]
  cc <- pm_sr_coef_cov(semireg, blocks, unconditional, cov)
  smooth_basis <- function(nd) do.call(cbind, pm_sm_predict(semireg$smooths, nd, blocks))
  ZN <- pm_refgrid_average(KK$refgrid, smooth_basis)
  list(semer = semer, semireg = semireg, KK = KK, smooth_basis = smooth_basis, K = K, ZN = ZN, mod_df = mod_df,
       pred_df = pred_df, response = response,
       response0 = response0, D_mx = cbind(K, ZN), beta_u = c(betaHat, do.call("c", unname(semireg$u_lst[blocks]))),
       sm_Cov = cc$V, sig.epsHat = sig.epsHat, cov_idx = pm_sr_cov_idx(semireg, blocks), sm_term = blocks,
       sm_left_out = setdiff(blk, blocks), unc = cc$unc)
}

## Derivatives of the curves of semipred(): the rows of the design D(x) on
## the grid replaced by dD/dx (deriv = 1) or d2D/dx2 (deriv = 2), by
## differences of the whole design (fixed part and every smooth basis; for
## the O'Sullivan basis they equal ZOSull(drv = ) to 1e-8, tested), the same
## grid rebuilt at three points x + c h, per unit of the covariate: central
## (c = -1, 0, 1), or one-sided (c = 0, -1, -2 at the upper end, 0, 1, 2 at
## the lower end, second order for slopes) where x + h or x - h leaves the
## domain of a basis defined only inside it (pspline2d: the declared grid).
## lvis is piecewise linear with a knot at every grid value: its slopes jump
## there and differences across a knot are no slope, so 'deriv' stops.
pm_semi_deriv <- function(semireg, des, modelterm, covariate, sm_term, mod_df, deriv) {
  xg <- unique(des$pred_df[[covariate]])
  r <- diff(range(xg))
  if (!is.finite(r) || r <= 0) stop("'deriv' needs more than one value of the covariate.", call. = FALSE)
  # a user basis defined only at the data's points (a lookup on a grid) has no slopes
  pts <- Filter(function(sm) isFALSE(sm$pm_ends_ok) && covariate %in% sm$term, semireg$smooths$sms)
  if (length(pts)) {
    stop("'deriv' needs the basis between and beyond the data's values, but the user basis of ",
         paste(vapply(pts, `[[`, "", "label"), collapse = ", "), " fails there (defined only at the data's points, ",
         "e.g. a grid lookup): slopes are not available.", call. = FALSE)
  }
  psp <- Filter(function(sm) inherits(sm, "pm_pspline.smooth") && covariate %in% sm$term, semireg$smooths$sms)
  if (any(vapply(psp, function(sm) sm$pm_basis$preset == "lvis", logical(1)))) {
    stop("'deriv' is not available for bs = \"lvis\": the surface is piecewise linear, its slopes jump at every ",
         "grid value. Use bs = \"pspline2d\" (cubic) for slopes.", call. = FALSE)
  }
  h <- pm_fd_h(0, r, order = deriv)            # R/deriv.R: 1e-5 or 1e-4 of the range
  dom <- c(-Inf, Inf)
  for (sm in psp) dom <- c(max(dom[1], sm$pm_basis$margins[[covariate]]$domain[1]),
                           min(dom[2], sm$pm_basis$margins[[covariate]]$domain[2]))
  side <- ifelse(xg + h > dom[2], 3L, ifelse(xg - h < dom[1], 2L, 1L))
  if (any(side == 3L & xg - 2*h < dom[1])) stop("The covariate range is too short for 'deriv'.", call. = FALSE)
  c3 <- rbind(c(-1, 0, 1), c(0, 1, 2), c(0, -1, -2))[side, , drop = FALSE]
  w3 <- if (deriv == 1) rbind(c(-1/2, 0, 1/2), c(-3/2, 2, -1/2), c(3/2, -2, 1/2))[side, , drop = FALSE] else
    matrix(c(1, -2, 1), length(xg), 3, byrow = TRUE)
  at <- function(v) pm_semi_design(semireg, modelterm, covariate, v, sm_term, mod_df, cov = FALSE)
  same <- function(a) identical(a$pred_df[names(a$pred_df) != covariate], des$pred_df[names(des$pred_df) != covariate])
  row_x <- match(des$pred_df[[covariate]], xg)
  D <- 0
  for (k in 1:3) {
    dk <- if (all(c3[, k] == 0)) des else at(xg + c3[, k] * h)
    if (!same(dk)) stop("The grid could not be rebuilt for the derivative.", call. = FALSE)
    D <- D + w3[row_x, k] * as.matrix(dk$D_mx)
  }
  D <- D/h^deriv
  dimnames(D) <- dimnames(as.matrix(des$D_mx))
  des$D_mx <- D
  des
}

## The ranges of the covariate where a derivative band leaves out zero, per
## level of the factor (pred_df in the units of the data).
pm_deriv_ranges <- function(pred_df, by, covariate) {
  grp <- if (length(by)) interaction(pred_df[by], sep = ":", drop = TRUE) else factor(rep("", nrow(pred_df)))
  out <- lapply(levels(grp), function(g) {
    d <- pred_df[grp == g, , drop = FALSE]
    runs <- rle(d$significant)
    end <- cumsum(runs$lengths)
    start <- end - runs$lengths + 1L
    k <- runs$values %in% TRUE                       # (NA: the curve of an empty cell)
    if (!any(k)) return(NULL)
    data.frame(level = g, from = d[[covariate]][start[k]], to = d[[covariate]][end[k]],
               direction = ifelse(d$LL[start[k]] > 0, "> 0", "< 0"), stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}
