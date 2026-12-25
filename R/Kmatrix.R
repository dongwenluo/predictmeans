#' Matrix of Coefficients in a Linear Model
#'
#' @description
#' This function obtains a matrix of coefficients (the linear functions \eqn{K} such that the
#'   predicted means are \eqn{K\hat\beta}) for models such as \code{aov}, \code{lm},
#'   \code{glm}, \code{gls}, \code{lme}, \code{lmer}, \code{glmer}, \code{glmmTMB}, \code{gam}
#'   (package \pkg{mgcv}) and \code{semireg}.
#'
#'   The predicted means are built on a reference grid: every combination of the factor levels in
#'   the model, with covariates fixed at their means (or other chosen values). Each row of \code{K}
#'   is the average of the grid rows (weighted as \code{weights} says; equal by default) for one level combination of
#'   \code{modelterm}. Combinations of nested factors that cannot exist (a term of the model holds both
#'   factors, e.g. \code{G/T}, and each level of one occurs with one level of the other) are left out of
#'   the averages; so are, with \code{weights = "equal"}, the empty cells of interaction terms (see
#'   \code{\link{predictmeans}}). When a mean cannot be estimated because two factors that share no term of the
#'   model are confounded in the data (not all their combinations occur: a factor nested in another only in the
#'   data, each pasture on one farm), the combinations of those two factors without data are left out as well,
#'   with a warning that names them: the mean is the average over the combinations that exist. The pair is found
#'   by trying, pairs among the factors averaged over first. Writing the nesting in the formula (\code{G/T}) or
#'   leaving out the aliased factor gives the same means; \code{weights = "cells"} weights the combinations by
#'   their numbers of observations. The design matrix of the grid is evaluated with the model's own stored basis
#'   information, so covariates may enter the model through transformations such as
#'   \code{poly(x, 2)}, \code{ns(x, 3)}, \code{bs(x)}, \code{log(x)}, \code{scale(x)} or
#'   \code{I(x^2)}, only through interactions (e.g. \code{A:x} without \code{x}, or \code{x:z}),
#'   or through smooth terms (\code{s(x)}, \code{te(x, z)}, \code{s(x, by = A)}) of a \code{gam}.
#' @usage
#' Kmatrix(model, modelterm, covariate=NULL, at=NULL, data=NULL, cov_reduce=mean,
#'         exclude=NULL,
#'         weights=c("equal", "proportional", "outer", "cells", "flat", "rows"),
#'         refgrid=FALSE, ...)
#' @param model A fitted model: \code{aov}, \code{lm}, \code{glm}, \code{gls}, \code{lme}, \code{lmer},
#' \code{glmer}, \code{glmmTMB}, \code{gam}/\code{bam} (package \pkg{mgcv}; for \code{gamm} use its
#' \code{$gam} component) or \code{semireg}.
#' @param modelterm Name (in "quotes") of the variables whose combinations give the rows of \code{K}: fixed-effect
#'   variables of the model joined by ":", e.g. "A" or "A:B". It need not be a term of the model: any combination
#'   of its factors can be asked for (e.g. "A:B" for \code{y ~ A + B}), and a covariate may be among them (its
#'   values as given in \code{covariate}, else its mean).
#'   A factor created in the model formula, e.g. \code{factor(dose)}, can be given either as
#'   "factor(dose)" or as "dose".
#' @param covariate The values of covariates; those not mentioned are at their means (see \code{cov_reduce}).
#'   \itemize{
#'   \item A named list (or named numeric vector) of values, e.g. \code{list(x = c(-1, 0, 1), z = 0.3)}: a covariate
#'     with one value is fixed there; one with several values gives rows of \code{K} for each value (all
#'     combinations for several such covariates). A data frame gives joint points: one set of rows for each of
#'     its rows.
#'   \item An unnamed numeric vector with one value for each covariate of the model, in the order they have in
#'     the model. With another length this is an error (before 2.0 the values were recycled, and names were
#'     ignored).
#'   \item The name of one or more covariates, in which case predictions are made over a range of values of those
#'     covariates (see \code{at}).
#'   }
#' For a \code{semireg} model this may also be a covariate that only appears in the smooth terms.
#' @param at Values for the covariate(s) named in \code{covariate} (\code{covariateV} before 2.0). For one covariate, a
#'   numeric vector. For several covariates,
#'   either a list of numeric vectors (all combinations are used; named by covariate, or in the order of
#'   \code{covariate}) or a matrix with one named column per covariate,
#'   where each row is one prediction point (e.g. a set of locations for a two-dimensional smooth).
#'   When \code{at} is \code{NULL}, 50 (one covariate) or 30 (several covariates) equally spaced values over the
#'   observed range are used.
#' @param data In some cases, you need to provide the data set used in model fitting, for example when the data
#' used to fit the model can no longer be found. Usually the data are recovered from the model.
#' @param ... Not used: arguments removed in 2.0 (\code{covariateV}, \code{prtnum}) stop with their 2.0 spelling.
#' @param cov_reduce How covariates that are not varied are handled. A function returning a single value, applied to
#'   each covariate
#' (the default \code{mean}; \code{median} is another choice), or the string \code{"average"}, which averages the
#' predictions over the observed values of those covariates instead of fixing them at one value. With
#' \code{"average"}, nonlinear terms such as \code{poly(x, 2)} or \code{s(x)} are averaged over the data, which for a
#' \code{gam} gives predicted means adjusted for (rather than evaluated at the centre of) a spatial or temporal trend.
#' @param exclude For \code{gam} models only: labels of smooth terms to leave out of the predictions (their columns of
#'   \code{K} are
#' set to zero), e.g. \code{"s(Block)"}. The default \code{NULL} excludes random-effect smooths (\code{bs = "re"} and
#' \code{bs = "fs"}), so the predicted means are population-level means, as for \code{lmer}. Use
#' \code{exclude = character(0)} to keep all smooth terms.
#' @param weights How the cells of the factors that are not in \code{modelterm} are weighted when averaging over them:
#'   \code{"equal"} (the default), \code{"proportional"}, \code{"outer"}, \code{"cells"}, \code{"flat"},
#'   \code{"rows"}, or your own weights. See the sections \emph{Averaging over the other factors} and
#'   \emph{Frequencies, your own weights and rows}.
#' @param refgrid Return the grid of all combinations (element \code{refgrid})? The default \code{FALSE} builds
#'   it only when it is needed (\code{semireg} models, means over empty cells). Otherwise each group of variables
#'   that share a model term is averaged on its own grid, which gives the same \code{K} and is much smaller
#'   when factors do not interact: for \code{y ~ Line + Block + Site} with 300, 90 and 4 levels, grids of 300,
#'   90 and 4 rows instead of 108,000.
#' @inheritSection predictmeans Averaging over the other factors
#' @section Frequencies, your own weights and rows:
#' \emph{Frequencies} count rows, except when a row stands for several cases or trials: binomial and quasibinomial
#' responses of any model class (trials) and class responses (\code{multinom}, \code{polr}, \code{clm}, \code{clmm},
#' \code{vglm} with case weights), and \code{survey::svyglm} fits, whose rows stand for as many population units as
#' their sampling weights. There they are the sums of the cases (or survey weights), so aggregated data and one row per
#' case weight the factor combinations alike (as emmeans); \code{settings$weights_by} says which. Precision weights
#' (\code{lm}, \code{lme}, \code{gls}) are not frequencies: rows are counted (emmeans counts them). Covariates are still
#' set from the rows (their mean, or the profiles of \code{cov_reduce = "average"}), and the \code{n} column of the
#' means counts rows.
#'
#' \emph{Your own weights} (e.g. the intended share of each site): a named numeric vector over the levels of one factor
#' averaged over (\code{c(A = 2, B = 1, C = 1)}), or a data frame with columns for one or more of those factors and a
#' numeric column \code{weight}. They are scaled to sum to 1 in each mean, as emmeans' numeric weights; factors averaged
#' over that the weights do not name get equal weights. Every combination of the named factors that has data needs a
#' weight (0 leaves it out); combinations without data get 0. The scaled weights are in \code{settings$user_weights}.
#'
#' \emph{\code{"rows"}} is G-computation, as emmeans' \code{counterfactuals} and marginaleffects'
#' \code{avg_predictions(variables = )}: each mean is the average, over the rows of the fit, of the prediction with the
#' variables of \code{modelterm} set to that level, each row keeping its own other factors and covariates
#' (\code{cov_reduce} is not used; covariates given in \code{covariate}/\code{at} are set). Each row counts once, or by
#' the cases, trials or survey weight it stands for, as in the other schemes. The mean is linear on the model scale, so
#' SEs and df are those of any mean; with \code{average = "response"} in \code{predictmeans()} the back-transformed rows
#' are averaged (the mean response of the population of the data with every unit given that level). Random effects are
#' at 0.
#' @section Survey designs:
#' For \code{survey::svyglm} fits the weighted means are population means, and \code{\link{predictmeans}},
#' \code{\link{contrastmeans}}, \code{\link{pm_joint}}, \code{\link{covariatemeans}} and \code{\link{pm_slopes}} give
#' SEs that include the sampling error of what is averaged over: the covariate mix for \code{weights = "rows"}, the
#' survey-weighted shares of the cells for \code{"proportional"} and \code{"cells"}, and of each factor's levels for
#' \code{"outer"}. It is one influence function per row through \code{survey::svyrecvar()}, with the covariance of its
#' two parts that \code{svypredmeans()} leaves out; for replicate-weight designs the replicates' coefficients, stored by
#' \code{svyglm(return.replicates = TRUE)} or else refitted. Holding the mix fixed covered single means 73-83\% in a
#' simulation, the full SEs 94-96\% (differences: about 95\% either way).
#' \code{options(predictmeans.survey_margins = FALSE)} holds it fixed (the 2.0.2 SEs); \code{settings$survey_margins}
#' says which. Covariates other than the term's stay at a fixed value, by default the unweighted sample mean (advice
#' \code{survey_covariates_fixed}); \code{weights = "rows"} averages over them.
#'
#' With \code{weights = "rows"} and \code{average = "response"} (or an identity link) the means are the predictive
#' margins of \code{survey::svypredmeans()} (Korn and Graubard; offsets at 0); with the default \code{average = "link"}
#' and another link the rows are averaged on the link scale, then back-transformed.
#' @return
#' \item{K}{Coefficients matrix. It has an attribute \code{"estimable"}, a logical vector with one value per row that is
#'  \code{FALSE} for rows that are not estimable functions of the model parameters (e.g. means for a missing cell in a
#'  rank-deficient model).}
#'  \item{fctnames}{A model frame contains factor(s) info in the model.}
#'  \item{response}{The name of response variable in the model.}
#'  \item{preddf}{The data of the predictor variables used in model fitting.}
#'  \item{refgrid}{\code{NULL}, or (see argument \code{refgrid}) the reference grid of all combinations: a list with the
#'    grid data (\code{grid}), the sparse
#'  weight matrix \code{W} that averages grid rows into rows of \code{K}, and the rows of \code{fctnames}
#'  (\code{target}), and \code{basis}, the function that gives the model's basis for grid rows. Any other basis
#'  evaluated on \code{grid}, e.g. the smooth terms of a \code{semireg} model, can be averaged in the same way as
#'  \code{W \%*\% basis}.}
#'  \item{empty_cells}{\code{NULL}, or when some means average over empty cells (\code{weights = "equal"}; see
#'  \code{\link{predictmeans}}): \code{affected}, which rows of \code{K} do so, \code{missing}, the empty cells, and
#'  \code{compare(C, together = FALSE)}, which gives comparisons \code{C} (rows over the rows of \code{K}) on the
#'  cells their means have in common (\code{together = TRUE}: the cells common to all the means of \code{C}).}
#' @references
#' Welham, S., Cullis, B., Gogel, B., Gilmour, A., & Thompson, R. (2004),
#' 	\emph{Prediction in linear mixed models}, Australian and New Zealand Journal of Statistics, 46(3), 325-347.
#' @seealso \code{\link{predictmeans}}, \code{\link{contrast_family}}, \code{\link{specify_contrast}}
#' @author
#' This function heavily depends on the codes from package "lsmeans".
#' @examples
#'   library(predictmeans)
#'   data(Oats, package="nlme")
#'   fm <- lme(yield ~ nitro*Variety, random=~1|Block/Variety, data=Oats)
#'   Kmatrix(fm, "Variety")$K
#'   Kmatrix(fm, "Variety", 0.5)$K
#'   Kmatrix(fm, "Variety", "nitro")$K
#'   Kmatrix(fm, "Variety", "nitro", at=seq(0, 0.6, 0.1))$K
#'   Kmatrix(fm, "Variety", list(nitro = c(0, 0.3, 0.6)))$K      # the same, values by name
#'   # not a term of the model
#'   Kmatrix(lm(yield ~ Block + Variety + nitro, data=Oats), "Block:Variety")$fctnames
#'
#'   # Covariates entering through transformations or only through interactions
#'   fm2 <- lm(yield ~ Block + Variety + poly(nitro, 2), data=Oats)
#'   Kmatrix(fm2, "Variety")$K
#'   fm3 <- lm(yield ~ Variety + Variety:nitro, data=Oats)
#'   Kmatrix(fm3, "Variety", "nitro", at=c(0, 0.3, 0.6))$K
#'
#'   # A smooth term in an mgcv model, averaged over the observed nitro values
#'   if (requireNamespace("mgcv", quietly = TRUE)) {
#'     fm4 <- mgcv::gam(yield ~ Variety + s(nitro, k = 4) + s(Block, bs = "re"), data = Oats)
#'     Kmatrix(fm4, "Variety", cov_reduce = "average")$K
#'   }
#' @name Kmatrix
NULL

#' @export
Kmatrix <- function(model, modelterm, covariate=NULL, at=NULL, data=NULL, cov_reduce=mean, exclude=NULL,
                    weights=c("equal", "proportional", "outer", "cells", "flat", "rows"), refgrid=FALSE, ...) {
  pm_defunct("Kmatrix", match.call(), strict = TRUE, formals_of = formals(sys.function()))

  user_w <- pm_weights_arg(weights)                # a scheme, or the user's weights (class pm_user_weights)
  weights <- pm_weights_label(user_w)
  mv <- pm_mv_front(pm_means_model(model), modelterm)      # (several responses: the term by response)
  model <- mv$model
  modelterm <- mv$modelterm
  if (pm_cat_is(model)) pm_cat_stop(model)        # a vector of means per row (R/categorical.R)

  ## 1. The model and the data of its fixed-effect variables
  info <- pm_model_info(model, data, exclude)
  model <- info$model
  Terms <- info$Terms
  rec <- pm_recover_data(info)
  model_data <- rec$data
  pv <- pm_predictors(info, model_data, rec$needed)
  X <- pv$X

  ## 2. The rows of K: the variables of 'modelterm' (factors: their levels;
  ## covariates: their values) and the values of the other covariates
  term_labels <- strsplit(pm_modelterm_arg(model, modelterm), ":", fixed = TRUE)[[1]]
  term_vars <- pm_term_vars(term_labels)
  pm_check_term_vars(term_labels, term_vars, pv)
  average_cov <- identical(cov_reduce, "average")
  if (!average_cov && !is.function(cov_reduce)) {
    stop("'cov_reduce' must be a function such as mean or median, or \"average\".")
  }
  cv <- pm_cov_values(covariate, at, pv$covariates, X)
  baselevs <- pm_base_values(pv, cv, cov_reduce, pm_pos_weight_rows(model, nrow(X)))
  facs <- c(term_vars, setdiff(cv$varied, term_vars))

  # Optionally average over the observed values of the covariates that are
  # not varied or given, instead of fixing them at one value.
  # weights = "rows" (G-computation): the other factors too, jointly with the covariates of each row: every data
  # row once, with the variables of the term (and covariates given in 'covariate'/'at') set to the grid's values
  rows_avg <- identical(weights, "rows")
  # frequency weights of the rows (cases, trials, survey weights): what each row counts, also for "rows"
  fw <- pm_freq_weights(model, nrow(X), weights)
  profiles <- prof_w <- NULL
  avg_vars <- character(0)
  if (average_cov || rows_avg) {
    avg_vars <- setdiff(c(if (rows_avg) pv$factors, pv$covariates), c(facs, names(cv$fixed)))
    if (length(avg_vars)) {
      pdat <- X[avg_vars]
      pkey <- do.call(paste, c(lapply(pdat, function(z) format(z, digits = 15)), sep = "\r"))
      first <- !duplicated(pkey)
      profiles <- pdat[first, , drop = FALSE]
      rownames(profiles) <- NULL
      pf <- factor(pkey, levels = pkey[first])
      # each row once, or by the cases / trials / survey weights it stands for (as the other schemes)
      prof_w <- if (rows_avg && !is.null(fw)) as.vector(rowsum(fw, pf, reorder = TRUE)) / sum(fw) else
        as.vector(table(pf)) / length(pkey)
    }
  }
  ## 3. The weights of the cells averaged over
  factor_names <- pv$factors
  by_factor <- any(term_vars %in% factor_names)
  # Nested factors: combinations that cannot exist are left out of the
  # averages. The formula says which factors are nested (a term with both, as
  # G/T or G:T). Nesting that is only in the data (y ~ droplet + vol, each vol
  # with one droplet) is confounding: see the fallback after assemble().
  nested_data <- pm_nested_pairs(X, factor_names)
  declared <- vapply(nested_data, function(p) any(vapply(pm_term_sets(Terms), function(s) all(c(p$a, p$b) %in% s),
                                                         logical(1))), logical(1))
  nested <- nested_data[declared]
  cw <- if (rows_avg) list(fun = NULL, sets = list()) else
    if (weights == "user") pm_user_cell_weights(user_w, X, setdiff(factor_names, facs)) else
    pm_cell_weights(weights, X, factor_names, setdiff(factor_names, facs), fw)
  Terms_rule <- Terms

  ## 4. The basis of the fixed effects for rows of predictor values,
  ## through pm_basis() (see ?pm_coef), with the covariates' values beside it
  basis <- pm_grid_basis(info, model_data, pv$xlev)
  Terms <- basis$Terms
  basis <- basis$fun
  cov_report <- setdiff(pv$covariates, facs)
  lc <- NULL
  basis_cov <- function(nd) {
    if (length(lc)) nd <- pm_set_level_covariates(nd, lc)
    B <- basis(nd)
    if (length(cov_report)) B <- cbind(B, matrix(unlist(lapply(nd[cov_report], as.numeric)), nrow(nd),
                                                 dimnames = list(NULL, paste0("\rcov:", cov_report))))
    B
  }
  dims <- pm_grid_dims(baselevs, cv$joint, profiles, prof_w)
  # the null space of the design matrix of the fit (rank-deficient fits only:
  # aliased or dropped coefficients), for the estimability check
  null_space <- NULL
  if (info$rank_deficient(colnames(basis(model_data[1, , drop = FALSE])))) {
    # (rows with prior weight 0 are not in the fit's information: a level whose rows all have weight 0, e.g. a
    # survey domain set by subset(), is not estimable)
    md <- model_data
    pos <- pm_pos_weight_rows(model, nrow(md))
    if (!is.null(pos)) md <- md[pos, , drop = FALSE]
    null_space <- if (inherits(model, c("coxph", "coxme"))) pm_surv_null_space(model, basis(model_data)) else
      if (info$builder == "gam") pm_null_space(basis(md)[, pm_gam_parametric(model), drop = FALSE]) else
      pm_null_space(basis(md))
  }
  # Covariates that are a function of a factor (a site-level value such as
  # the site mean): in a rank-deficient fit they are aliased with that factor,
  # and a grid row that pairs a level with any other value of the covariate
  # is not estimable. Each row then takes its level's value (pm_level_covariates()).
  lc <- if (!is.null(null_space) && !average_cov && !rows_avg) {
    pm_level_covariates(X, setdiff(pv$covariates, c(facs, names(cv$fixed))), factor_names)
  }
  if (length(lc)) {
    message("Covariate", if (length(lc) > 1) "s", " ", paste(names(lc), collapse = ", "), " ",
            if (length(lc) > 1) "are" else "is", " constant within the levels of ",
            paste(unique(vapply(lc, `[[`, "", "factor")), collapse = ", "),
            ": each mean uses the value of each level averaged over.")
    basis0 <- basis
    basis <- function(nd) basis0(pm_set_level_covariates(nd, lc))
  }

  ## 5. K: the basis averaged over the reference grid, and 6. estimability.
  ## 'confounded': pairs of factors whose combinations without data are left
  ## out of the averages as empty cells are (see below).
  assemble <- function(confounded = list()) {
    # empty cells of the interaction terms (R/empty-cells.R): with equal
    # weights, means average over the observed cells only
    empty_rule <- if (weights == "equal") pm_empty_rule(Terms_rule, factor_names, X, facs, nested, apply_rule = by_factor,
                                                        confounded = confounded)
    present <- NULL
    if (length(nested) || !is.null(empty_rule) || !is.null(cw$fun)) {
      present <- function(grid) {
        w <- if (is.null(cw$fun)) rep(1, nrow(grid)) else as.numeric(cw$fun(grid))
        if (length(nested)) w <- w * !pm_absent_by_design(grid, nested)
        if (!is.null(empty_rule)) w <- w * empty_rule$present(grid)
        w
      }
    }
    # The grid of all combinations is built only when it is needed
    # ('refgrid', semireg fits, comparisons on common cells); otherwise each
    # group of interacting variables is averaged on its own grid
    # (pm_average_by_groups()).
    need_grid <- isTRUE(refgrid) || isTRUE(info$semireg) || length(empty_rule$missing) > 0 || length(lc) > 0
    groups <- if (!need_grid) pm_dim_groups(dims, c(pm_basis_sets(info, Terms), cw$sets,
                                                   lapply(nested, function(p) c(p$a, p$b))))
    rg <- NULL
    if (need_grid || length(groups) < 2) {
      rg <- pm_make_refgrid(facs, dims, pv$matdat, present)
      Kc <- as.matrix(pm_refgrid_average(rg, basis_cov))
      target <- rg$target
      empty <- rg$empty
    } else {
      av <- pm_average_by_groups(facs, dims, pv$matdat, present, groups, pm_ref_positions(dims, X, pm_pos_weight_rows(model, nrow(X))),
                                 basis_cov)
      Kc <- av$K
      target <- av$target
      empty <- av$empty
      if (anyNA(Kc[!empty, , drop = FALSE])) {
        # a basis that is NA at some points (a soap film outside its boundary): the groups' common reference row may
        # be one of them and spread its NA to every mean, so average on the full grid, where each row is its own
        rg <- pm_make_refgrid(facs, dims, pv$matdat, present)
        Kc <- as.matrix(pm_refgrid_average(rg, basis_cov))
        target <- rg$target
        empty <- rg$empty
      }
    }
    is_cov <- startsWith(colnames(Kc), "\rcov:")
    K <- Kc[, !is_cov, drop = FALSE]
    # a row of K is estimable if it is orthogonal to the null space
    estimable <- rep(TRUE, nrow(K))
    null_proj <- NULL
    if (!is.null(null_space)) {
      null_proj <- K[, rownames(null_space), drop = FALSE] %*% null_space
      attr(null_proj, "scale") <- attr(null_space, "scale")
      estimable <- pm_estimable_rows(null_proj, K)
    }
    estimable[is.na(estimable) | empty] <- FALSE
    list(empty_rule = empty_rule, rg = rg, Kc = Kc, K = K, is_cov = is_cov, target = target, empty = empty,
         estimable = estimable, null_proj = null_proj, n_na = sum(!estimable & !empty))
  }
  out <- assemble()
  # Means that cannot be estimated because factors that do not interact in
  # the model are confounded in the data (not all their combinations occur:
  # each pasture on one farm; a spray volume used with one droplet size
  # only): the mean over all their combinations does not exist. As for empty
  # cells, the mean is then the average over the combinations that exist,
  # with a warning that names the factors (the maintainer's decision of
  # 2026-11-16). The pairs are found by trying, in the order below, and the
  # first choice that leaves no mean without an estimate is used.
  if (out$n_na > 0 && weights == "equal" && by_factor) {
    cand <- pm_confounded_pairs(X, factor_names, Terms_rule, nested)
    # first the pairs among the factors averaged over (the mean keeps its
    # meaning: only the averaging changes), then those with a factor of the
    # term (its levels then stand for different levels of the other factor)
    own <- vapply(cand, function(p) any(p %in% facs), logical(1))
    nu <- cand[!own]
    ow <- cand[own]
    tries <- c(lapply(nu, list), if (length(nu) > 1) list(nu), lapply(ow, list),
               if (length(ow) && length(cand) > 1) list(c(nu, ow)))
    best <- out
    for (tr in tries) {
      o <- tryCatch(assemble(tr), error = function(e) NULL)
      if (!is.null(o) && o$n_na < best$n_na) {
        best <- o
        if (o$n_na == 0) break
      }
    }
    out <- best
  }
  empty_rule <- out$empty_rule; rg <- out$rg; Kc <- out$Kc; K <- out$K; is_cov <- out$is_cov
  target <- out$target; empty <- out$empty; estimable <- out$estimable; null_proj <- out$null_proj

  fctnames <- target
  names(fctnames)[seq_along(term_vars)] <- term_labels
  rnK <- do.call("paste", c(fctnames[, seq_along(facs), drop = FALSE], sep=":"))
  rownames(K) <- rnK
  miss <- setdiff(info$coef_names, colnames(K))
  if (length(miss) != 0) {
    stop("The model's coefficients ", paste(utils::head(miss, 5), collapse = ", "), if (length(miss) > 5) ", ...",
         " have no column in the design of '", modelterm, "'. If a factor has levels without data, drop them ",
         "(droplevels()) and refit; for a new model class, pm_coef() and pm_basis() must give the same column ",
         "names (see ?pm_coef).", call. = FALSE)
  }
  names(estimable) <- rnK
  if (any(!estimable & !empty)) pm_note_nesting(nested_data[!declared], facs, weights)

  # means that average over empty cells: say which, and prepare their
  # comparisons on common cells (R/empty-cells.R)
  empty_cells <- if (length(empty_rule$missing)) pm_empty_cells(rg, empty_rule, basis, info$coef_names, null_space, rnK,
                                                                modelterm)

  K <- K[, info$coef_names, drop = FALSE]
  # a basis that is NA at the reference point (a soap film outside its boundary) gives no mean: not estimable
  estimable[rowSums(is.na(K)) > 0] <- FALSE
  attr(K, "estimable") <- estimable
  # components along non-estimable directions: a contrast of the rows is
  # estimable only when these cancel (used for pairwise differences)
  if (!is.null(null_proj)) {
    rownames(null_proj) <- rnK
    attr(K, "null_proj") <- null_proj
  }

  ## 7. Covariates that are fixed (not varied) are reported with the value used.
  if (length(cov_report)) {
    cov_vals <- Kc[, is_cov, drop = FALSE]
    if (any(empty)) cov_vals[empty, ] <- NaN
    colnames(cov_vals) <- cov_report
    rownames(cov_vals) <- NULL
    fctnames <- cbind(fctnames, cov_vals)
  }
  rownames(fctnames) <- NULL

  if (!is.null(rg)) {
    rg$basis <- basis    # the basis of the grid rows (for means averaged on the response scale)
    rg$null_space <- null_space          # (which grid cells are estimable: pm_grid_estimable())
  }
  # the means as averages of the data rows, for the SEs of survey margins (R/survey-margins.R), without the grid of
  # all combinations: the basis of the rows, the variables each mean sets (its row of fctnames) and those whose
  # rows it averages over ('within'). "rows": the term and the covariates given; "proportional": the term and every
  # covariate (at its reference value), over all rows; "cells": the same over the rows of the mean's own level;
  # "outer": the same over every combination of the factors averaged over ('outer'), weighted by products of shares.
  # (values: each mean's row of fctnames, covariates included, under the variables' own names: fctnames gives the
  # term's as its labels, factor(trt) for trt)
  target <- fctnames
  names(target)[seq_along(term_vars)] <- term_vars
  rows_basis <- if (rows_avg) list(basis = basis, values = target,
                                   fixed = intersect(c(facs, names(cv$fixed), names(cv$values), cv$varied),
                                                     names(target))) else
    if (weights %in% c("proportional", "cells", "outer") && inherits(pm_fit(model), "svyglm") && !average_cov &&
        !length(lc))
      list(basis = basis, values = target, fixed = intersect(c(facs, pv$covariates), names(target)),
           within = if (weights == "cells") intersect(facs, factor_names),
           outer = if (weights == "outer") setdiff(factor_names, facs))
  return(list(K=K, fctnames=fctnames, response=info$yname, preddf=X, refgrid=rg, data=model_data, rows_basis=rows_basis,
              empty_cells=empty_cells, level_covariates=lc, user_weights=cw$table,
              weights_by=if (weights == "equal") NA_character_ else if (weights == "user") "your weights" else
                if (rows_avg) (if (is.null(fw)) "each data row once" else if (inherits(pm_fit(model), "svyglm"))
                  "each data row by its survey weight" else "each data row by its cases or trials") else
                if (is.null(fw)) "rows" else
                if (inherits(pm_fit(model), "svyglm")) "survey weights" else "frequency weights"))
}

## ---- The steps of Kmatrix() ----

## The fixed-effect variables of the model, from the data used in the fit:
##   X           one column per variable (characters and logicals as factors)
##   xlev        levels of the factors
##   coerced     numeric variables used as factors in the formula (factor(dose))
##   factors     the variables whose levels are averaged over or define rows
##   covariates  the numeric variables (not offsets)
##   matdat      matrix covariates: their column means
##   excluded_only  variables only in excluded smooth terms (gam)
pm_predictors <- function(info, model_data, needed) {
  form <- as.formula(paste("~", paste(pm_bq(needed), collapse = "+")), env = info$envir)
  X <- model.frame(form, model_data, na.action = na.omit, drop.unused.levels = TRUE)
  for (v in names(X)) {
    if (is.character(X[[v]]) || is.logical(X[[v]])) X[[v]] <- factor(X[[v]])
  }
  coerced <- intersect(pm_coerced_vars(formula(info$Terms)), names(X))
  excluded_only <- intersect(info$excluded_only, names(X))
  is_fac <- vapply(X, is.factor, logical(1))
  is_mat <- vapply(X, is.matrix, logical(1))
  xlev <- lapply(X[is_fac], levels)
  matdat <- lapply(X[is_mat], function(obj) apply(obj, 2, mean, na.rm = TRUE))
  list(X = X, xlev = xlev, coerced = coerced, matdat = matdat, excluded_only = excluded_only,
       factors = setdiff(c(names(xlev), coerced), excluded_only),
       covariates = setdiff(names(X)[!is_fac & !is_mat], c(coerced, info$offset_vars, excluded_only)))
}

## The variables of 'modelterm' must be fixed-effect variables of the model.
pm_check_term_vars <- function(term_labels, term_vars, pv) {
  known <- c(pv$factors, pv$covariates)
  bad <- !term_vars %in% known
  if (any(term_vars %in% pv$excluded_only)) {
    stop(paste("Factor(s)", paste(term_labels[term_vars %in% pv$excluded_only], collapse = ", "),
               "only appear in smooth terms excluded from prediction (see 'exclude')."))
  }
  if (any(bad)) {
    hit <- known[match(tolower(term_vars[bad]), tolower(known))]
    stop("'", paste(term_labels[bad], collapse = "', '"), "' ", if (sum(bad) > 1) "are" else "is",
         " not in the fixed effects of the model.",
         if (!anyNA(hit)) paste0(" Did you mean '", paste(hit, collapse = "', '"), "'?") else
           if (any(grepl("[*+/|]", term_labels[bad]))) " Join the factors of a term with \":\", e.g. \"A:B\"." else
           paste0(" Their variables are: ", paste(known, collapse = ", "), "."), call. = FALSE)
  }
  invisible(TRUE)
}

## The covariate values asked for. 'covariate' may be
##   a named list or named numeric vector, e.g. list(x = c(-1, 0, 1), z = 0.3):
##     several values give rows of K (all combinations), one value fixes the
##     covariate; a data frame gives joint points, one row of K for each of
##     its rows (per level combination);
##   an unnamed numeric vector with one value for each covariate of the
##     model, in their order;
##   covariate names, with their values in 'at' (a vector for one
##     covariate; a list, by name or in the order of 'covariate', or a matrix
##     of joint points for several); without 'at', 50 (one covariate)
##     or 30 values over the observed range.
## Returns list(fixed (named list of single values), values (named list of
## the values that define rows), varied (their names, in order), joint).
pm_cov_values <- function(covariate, at, covs, X) {
  out <- list(fixed = list(), values = list(), varied = character(0), joint = NULL)
  if (pm_is_null(covariate)) return(out)
  known <- function(nm) {
    if (any(!nm %in% covs)) {
      stop("Unknown covariate(s) in 'covariate': ", paste(setdiff(nm, covs), collapse = ", "), ". ",
           if (length(covs)) paste0("The covariates of the model are: ", paste(covs, collapse = ", "), ".") else
             "The model has no covariates.", call. = FALSE)
    }
    if (anyDuplicated(nm)) stop("A covariate is given twice in 'covariate'.", call. = FALSE)
  }
  num <- function(v, nm) {
    if (!is.numeric(v) || !length(v) || anyNA(v)) stop("The values of covariate '", nm, "' must be numbers.", call. = FALSE)
    v
  }
  if (is.data.frame(covariate) || (is.matrix(covariate) && is.numeric(covariate) && !is.null(colnames(covariate)))) {
    joint <- as.data.frame(covariate)
    known(names(joint))
    out$joint <- joint
    out$varied <- names(joint)
  } else if (is.list(covariate)) {
    if (is.null(names(covariate)) || any(!nzchar(names(covariate)))) {
      stop("A list in 'covariate' must be named by covariate, e.g. list(x = c(0, 1), z = 2).", call. = FALSE)
    }
    known(names(covariate))
    for (nm in names(covariate)) {
      v <- unique(num(covariate[[nm]], nm))
      if (length(v) == 1) out$fixed[[nm]] <- v else out$values[[nm]] <- v
    }
    out$varied <- names(out$values)
  } else if (is.numeric(covariate)) {
    if (!is.null(names(covariate)) && all(nzchar(names(covariate)))) {
      known(names(covariate))
      out$fixed <- as.list(covariate)
    } else {
      if (length(covariate) != length(covs)) {
        stop("'covariate' has ", length(covariate), " value(s) and the model has ", length(covs), " covariate(s)",
             if (length(covs)) paste0(" (", paste(covs, collapse = ", "), ")"), ". Give one value for each, in ",
             "this order, or name them: covariate = c(", if (length(covs)) covs[1] else "x", " = 1).", call. = FALSE)
      }
      out$fixed <- setNames(as.list(unname(covariate)), covs)
    }
  } else if (is.character(covariate)) {
    known(covariate)
    if (!pm_is_null(at) && (is.matrix(at) || is.data.frame(at)) && length(covariate) > 1) {
      # joint points, one row per prediction point
      joint <- as.data.frame(at)
      if (is.matrix(at) && is.null(colnames(at))) names(joint) <- covariate
      if (!all(covariate %in% names(joint))) {
        stop("The columns of 'at' must be named ", paste(covariate, collapse = ", "))
      }
      out$joint <- joint[covariate]
    } else if (!pm_is_null(at)) {
      if (!is.list(at)) at <- list(at)
      if (length(at) != length(covariate)) {
        stop("'at' must have the values of ", length(covariate), " covariate(s): ",
             paste(covariate, collapse = ", "), ".", call. = FALSE)
      }
      by_name <- !is.null(names(at)) && all(nzchar(names(at)))
      if (by_name && !setequal(names(at), covariate)) {
        stop("The names of 'at' must be those in 'covariate': ", paste(covariate, collapse = ", "), ".",
             call. = FALSE)
      }
      for (i in seq_along(covariate)) {
        v <- num(at[[if (by_name) covariate[i] else i]], covariate[i])
        out$values[[covariate[i]]] <- if (length(covariate) == 1) v else sort(unique(v))
      }
    } else if (length(covariate) == 1) {
      x <- X[[covariate]]
      out$values[[covariate]] <- sort(unique(c(seq(min(x), max(x), length = 50), x)))
    } else {
      for (i in covariate) out$values[[i]] <- sort(unique(seq(min(X[[i]]), max(X[[i]]), length = 30)))
    }
    out$varied <- covariate
  } else {
    stop("'covariate' must be numbers (values), names of covariates, or a named list of values.", call. = FALSE)
  }
  out
}

## The rows of the fit with positive prior weight (logical over its n rows), or NULL when every row counts. Rows
## with weight 0 are not in the fit (a survey domain set by subset(), zero glm weights): they set neither the
## estimability of a mean nor the reference values of the covariates.
pm_pos_weight_rows <- function(model, n) {
  pw <- tryCatch(as.numeric(stats::weights(pm_fit(model))), error = function(e) NULL)
  if (length(pw) == n && any(pw == 0, na.rm = TRUE) && any(pw > 0, na.rm = TRUE)) !is.na(pw) & pw > 0
}

## The values of each variable in the reference grid: the levels of factors,
## the values given for covariates ('cv': pm_cov_values()), and 'cov_reduce'
## of the other covariates (their mean by default) over the rows 'pos' (pm_pos_weight_rows(); NULL: all).
pm_base_values <- function(pv, cv, cov_reduce, pos = NULL) {
  X <- pv$X
  reduce <- function(x) {
    if (!is.null(pos) && length(x) == length(pos)) x <- x[pos]
    if (identical(cov_reduce, "average")) return(mean(x, na.rm = TRUE))
    val <- cov_reduce(x)
    if (!is.numeric(val) || length(val) != 1) {
      stop("'cov_reduce' must return a single number.")
    }
    val
  }
  baselevs <- list()
  for (xname in names(X)) {
    obj <- X[[xname]]
    if (is.matrix(obj)) next                                   # matrix covariates: column means (matdat)
    baselevs[[xname]] <- if (is.factor(obj)) {
      factor(levels(obj), levels = levels(obj), ordered = is.ordered(obj))
    } else if (xname %in% pv$coerced) {
      sort(unique(obj))
    } else if (!is.null(cv$fixed[[xname]])) {
      cv$fixed[[xname]]
    } else if (!is.null(cv$values[[xname]])) {
      cv$values[[xname]]
    } else {
      reduce(obj)
    }
  }
  # Variables used only in excluded smooths: fixed at one value, never averaged.
  for (v in pv$excluded_only) baselevs[[v]] <- baselevs[[v]][1]
  baselevs
}

## Covariates that take one value within each level of a factor (with at
## least two distinct values): list(cov = list(factor =, values = named by
## level)). The first such factor is used.
pm_level_covariates <- function(X, covs, factor_names) {
  out <- list()
  for (cv in covs) {
    x <- X[[cv]]
    if (!is.numeric(x) || is.matrix(x)) next
    for (f in factor_names) {
      g <- X[[f]]
      if (!is.factor(g)) next
      ok <- !is.na(x) & !is.na(g)
      if (!any(ok)) next
      rng <- tapply(x[ok], droplevels(g[ok]), function(v) diff(range(v)))
      vals <- tapply(x[ok], droplevels(g[ok]), `[`, 1)
      if (all(rng <= 1e-10 * max(abs(vals))) && length(unique(vals)) > 1) {
        out[[cv]] <- list(factor = f, values = vals)
        break
      }
    }
  }
  out
}

## Set the level covariates of the rows of 'nd' to their level's value
## (levels without data keep the value they have).
pm_set_level_covariates <- function(nd, lc) {
  for (cv in names(lc)) {
    f <- lc[[cv]]$factor
    if (is.null(nd[[f]])) next
    v <- unname(lc[[cv]]$values[as.character(nd[[f]])])
    nd[[cv]] <- ifelse(is.na(v), nd[[cv]], v)
  }
  nd
}

## Means that cannot be estimated because a factor is nested in another in
## the data while the formula has them as separate effects: say so, and how
## to get the means of the combinations that exist.
pm_note_nesting <- function(undeclared, facs, weights) {
  if (!length(undeclared) || weights %in% c("cells", "flat")) return(invisible(NULL))
  said <- character(0)
  for (p in undeclared) {
    if (!any(c(p$a, p$b) %in% facs) || paste(p$b, p$a) %in% said) next     # (aliased factors: both directions)
    said <- c(said, paste(p$a, p$b))
    message("In the data '", p$b, "' is nested in '", p$a, "' (each level of ", p$b, " occurs with one level of ",
            p$a, "), and the model has them as separate effects, which cannot be told apart. To get the means, ",
            "write ", p$a, "/", p$b, " in the model formula (or use weights = \"cells\").")
  }
  invisible(NULL)
}

## The 'weights' argument of every front end: one of the schemes (match.arg), or the user's own weights (a named
## numeric vector or a data frame with a numeric 'weight' column), kept as class pm_user_weights for
## pm_user_cell_weights(), which knows the factors averaged over. pm_weights_label(): the scheme's name, "user".
pm_weight_schemes <- c("equal", "proportional", "outer", "cells", "flat", "rows")
pm_weights_arg <- function(weights) {
  if (inherits(weights, "pm_user_weights")) return(weights)
  if (is.character(weights)) return(match.arg(weights[1], pm_weight_schemes))
  if ((is.numeric(weights) && !is.null(names(weights))) || is.data.frame(weights)) {
    return(structure(list(w = weights), class = "pm_user_weights"))
  }
  stop("'weights' must be one of ", paste0('"', pm_weight_schemes, '"', collapse = ", "), ", a named numeric vector ",
       "(weights of the levels of a factor averaged over) or a data frame with a numeric column 'weight'.",
       call. = FALSE)
}
pm_weights_label <- function(weights) if (inherits(weights, "pm_user_weights")) "user" else weights

## The user's weights of the cells of the factors averaged over ('nuisance'), in the form of pm_cell_weights() plus
## 'table': the combinations with data and their weights scaled to sum to 1. Factors the weights do not name are
## averaged with equal weights (the grid holds each of their levels once per named combination).
pm_user_cell_weights <- function(uw, preddf, nuisance) {
  w <- uw$w
  if (!length(nuisance)) {
    stop("'weights' gives weights of factors averaged over, but these means average over no factor.", call. = FALSE)
  }
  levs_of <- function(v) { x <- preddf[[v]]; if (is.factor(x)) levels(x) else sort(unique(as.character(x))) }
  if (is.data.frame(w)) {
    wcol <- intersect(c("weight", "weights"), names(w))
    if (length(wcol) != 1 || !is.numeric(w[[wcol]])) {
      stop("A data frame of 'weights' needs one numeric column 'weight' beside the factor columns.", call. = FALSE)
    }
    vs <- setdiff(names(w), wcol)
    bad <- setdiff(vs, nuisance)
    if (!length(vs) || length(bad)) {
      stop("The columns of 'weights' must name factors averaged over (", paste(sQuote(nuisance), collapse = ", "), ")",
           if (length(bad)) paste0(", not ", paste(sQuote(bad), collapse = ", ")), ".", call. = FALSE)
    }
    tab <- lapply(w[vs], as.character)
    wt <- as.numeric(w[[wcol]])
  } else {
    hit <- nuisance[vapply(nuisance, function(v) all(names(w) %in% levs_of(v)), logical(1))]
    if (length(hit) != 1) {
      stop("The names of 'weights' must be the levels of one factor averaged over (", paste(sQuote(nuisance),
           collapse = ", "), ")", if (length(hit) > 1) "; they fit several: use a data frame with that factor's column",
           ".", call. = FALSE)
    }
    vs <- hit
    tab <- stats::setNames(list(names(w)), vs)
    wt <- unname(as.numeric(w))
  }
  if (anyNA(wt) || any(wt < 0) || !any(wt > 0)) stop("'weights' must be numbers >= 0, not all 0.", call. = FALSE)
  key_of <- function(df) do.call(paste, c(lapply(vs, function(v) as.character(df[[v]])), sep = "\r"))
  key <- key_of(tab)
  shown <- function(k) gsub("\r", ":", k, fixed = TRUE)
  if (anyDuplicated(key)) stop("'weights' gives two weights for ", shown(key[duplicated(key)][1]), ".", call. = FALSE)
  bad <- !Reduce(`&`, lapply(vs, function(v) tab[[v]] %in% levs_of(v)))
  if (any(bad)) stop("'weights' names levels not in the data: ", paste(shown(key[bad]), collapse = ", "), ".",
                     call. = FALSE)
  seen <- unique(key_of(preddf))
  miss <- setdiff(seen, key)
  if (length(miss)) {
    stop("'weights' has no weight for ", paste(shown(utils::head(miss, 5)), collapse = ", "),
         if (length(miss) > 5) paste0(" and ", length(miss) - 5, " more"), ": give each combination with data a ",
         "weight (0 leaves it out).", call. = FALSE)
  }
  map <- stats::setNames(wt, key)
  used <- key %in% seen
  table <- data.frame(tab, check.names = FALSE, stringsAsFactors = FALSE)[used, , drop = FALSE]
  table$weight <- wt[used] / sum(wt[used])
  rownames(table) <- NULL
  if (!any(table$weight > 0)) stop("'weights' gives weight 0 to every combination with data.", call. = FALSE)
  list(fun = function(grid) { v <- unname(map[key_of(grid)]); v[is.na(v)] <- 0; v }, sets = list(vs), table = table)
}

## The user's weights in one line for print() and pm_publish() (NULL without): the factors and each combination's
## scaled weight (the first 12).
pm_user_weights_text <- function(uw) {
  if (is.null(uw) || !nrow(uw)) return(NULL)
  vs <- setdiff(names(uw), "weight")
  lab <- paste(do.call(paste, c(uw[vs], sep = ":")), vapply(uw$weight, function(v) format(signif(v, 3)), ""))
  paste0("Averaged over ", paste(vs, collapse = ":"), " with your weights (scaled to sum 1): ",
         paste(utils::head(lab, 12), collapse = ", "), if (length(lab) > 12) paste0(" and ", length(lab) - 12, " more"),
         ".")
}

## Weights of the cells for the 'weights' schemes other than "equal":
## list(fun = function(grid) -> weight of each row's cell (NULL: equal), sets:
## the factors that are weighted jointly, so their combinations are needed).
pm_cell_weights <- function(weights, preddf, factor_names, nuisance, freq = NULL) {
  if (weights == "equal" || !length(factor_names)) return(list(fun = NULL, sets = list()))
  cell_key <- function(df, vs) {
    do.call(paste, c(lapply(vs, function(v) as.character(df[[v]])), sep = "\r"))
  }
  # number of observations in each grid row's combination of the factors 'vs':
  # rows, or the sum of the frequency weights (pm_freq_weights())
  count_of <- function(vs) {
    key <- cell_key(preddf, vs)
    tab <- if (is.null(freq)) table(key) else rowsum(freq, key)[, 1]
    function(grid) {
      n <- as.vector(tab[cell_key(grid, vs)])
      n[is.na(n)] <- 0
      n
    }
  }
  switch(weights,
    # same weights for every mean: frequencies of the averaged-over cells (SAS OM)
    proportional = list(fun = if (length(nuisance)) count_of(nuisance), sets = list(nuisance)),
    # product of each averaged-over factor's own frequencies
    outer = list(fun = if (length(nuisance)) {
      cnt <- lapply(nuisance, count_of)
      function(grid) Reduce(`*`, lapply(cnt, function(f) f(grid)))
    }, sets = list()),
    # each mean weights the cells by their own frequencies
    cells = list(fun = count_of(factor_names), sets = list(factor_names)),
    # equal weights over the non-empty cells
    flat = list(fun = local({cnt <- count_of(factor_names); function(grid) as.numeric(cnt(grid) > 0)}),
                sets = list(factor_names)))
}

## Frequency weights of the rows of the fit, for the 'weights' schemes that
## count observations (proportional, outer, cells, flat): what each row counts
## when its response is counts of cases or trials (pm_freq_w()), so
## aggregated data and one row per case give the same weights for the factor
## combinations (as emmeans). NULL (count rows) when the rows are cases: other
## responses (prior weights of lm, lme, gls are precisions) and all weights 1.
pm_freq_weights <- function(model, n, weights = "proportional") {
  if (weights %in% c("equal", "user")) return(NULL)
  w <- tryCatch(pm_freq_w(pm_cat_fit(pm_fit(model))), error = function(e) NULL)
  if (is.null(w)) return(NULL)
  w <- as.numeric(w)
  if (length(w) != n) {
    warning("predictmeans could not match the case counts (frequency weights) of the fit to the rows of its data; ",
            "the '", weights, "' weights count rows.", call. = FALSE)
    return(NULL)
  }
  if (all(w == 1)) NULL else w
}

## The number of cases or trials each row of the fit stands for (rows used in
## the fit, unpadded), or NULL when its rows are cases: binomial and
## quasibinomial responses (trials: the prior weights, or the row totals of a
## cbind() response) of any class, and class responses (multinom, polr, clm,
## clmm, vglm: their case weights). One rule by response, not by class.
pm_freq_w <- function(model) UseMethod("pm_freq_w")
#' @exportS3Method NULL
pm_freq_w.default <- function(model) NULL
pm_binomial_family <- function(model) {
  f <- tryCatch(stats::family(model)$family, error = function(e) "")
  isTRUE(f %in% c("binomial", "quasibinomial"))
}
#' @exportS3Method NULL
pm_freq_w.glm <- function(model) if (pm_binomial_family(model)) model$prior.weights      # (also mgcv gam)
#' @exportS3Method NULL
pm_freq_w.glmerMod <- function(model) if (pm_binomial_family(model)) model@resp$weights  # (unpadded by na.exclude)
#' @exportS3Method NULL
pm_freq_w.glmmTMB <- function(model) {
  if (!pm_binomial_family(model)) return(NULL)
  mf <- stats::model.frame(model)
  y <- stats::model.response(mf)
  w <- stats::model.weights(mf)
  if (is.null(w)) w <- rep(1, NROW(y))
  if (is.matrix(y)) w * rowSums(y) else w                  # cbind(successes, failures): trials
}
## survey::svyglm: each row stands for as many population units as its sampling weight, so the cells are counted
## by the survey weights (the fit's prior weights, rescaled to sum to n: the same shares) and the means are
## population means (as emmeans).
#' @exportS3Method NULL
pm_freq_w.svyglm <- function(model) model$prior.weights
#' @exportS3Method NULL
pm_freq_w.multinom <- function(model) model$weights
#' @exportS3Method NULL
pm_freq_w.vglm <- function(model) VGAM::weights(model, type = "prior")
## (the model frame rebuilt from the call when the fit does not keep it, as polr(model = FALSE):
## MASS's model.frame.polr() then fails)
#' @exportS3Method NULL
pm_freq_w.polr <- function(model) {
  if (!is.null(model$model)) return(stats::model.weights(model$model))
  cl <- model$call
  cl <- cl[c(1L, match(c("formula", "data", "weights", "subset", "na.action"), names(cl), 0L))]
  cl[[1L]] <- quote(stats::model.frame)
  # (clm: the variables of the nominal and scale formulas too, so rows with NA there are dropped as in the fit)
  if (inherits(model, "clm") && !inherits(model, "clmm")) cl$formula <- stats::formula(pm_clm_all_terms(model))
  stats::model.weights(eval(cl, environment(stats::formula(model))))
}
#' @exportS3Method NULL
pm_freq_w.clm <- pm_freq_w.polr
#' @exportS3Method NULL
pm_freq_w.clmm <- pm_freq_w.polr

## The basis of the fixed effects for rows of predictor values: list(fun,
## Terms). The levels of every factor of the model frame (incl. factor(x)
## terms and character variables) are fixed, so any rows give the same columns.
pm_grid_basis <- function(info, model_data, xlev) {
  model <- info$model
  Terms <- info$Terms
  # The grid holds characters and logicals as factors. Inside a call, as.numeric(x) or I(1 * x), a factor would give
  # its codes 1, 2, ... (or NA): there the values go back to the type they had in the fit.
  typed <- intersect(pm_vars_in_calls(Terms), names(model_data))
  typed <- typed[vapply(typed, function(v) is.character(model_data[[v]]) || is.logical(model_data[[v]]), logical(1))]
  as_fitted <- function(nd) {
    for (v in intersect(typed, names(nd))) {
      if (is.factor(nd[[v]])) {
        x <- as.character(nd[[v]])
        nd[[v]] <- if (is.logical(model_data[[v]])) as.logical(x) else x
      }
    }
    nd
  }
  if (info$builder == "gam") {
    gam_excl <- if (length(info$gam_exclude)) info$gam_exclude else NULL
    return(list(fun = function(nd) pm_basis(model, as_fitted(nd), exclude = gam_excl), Terms = Terms))
  }
  contrasts <- info$contrasts
  mf_fit <- model.frame(Terms, model_data, na.action = na.omit, drop.unused.levels = TRUE)
  if (is.null(attr(Terms, "predvars"))) Terms <- attr(mf_fit, "terms")
  is_lev <- vapply(mf_fit, function(z) is.factor(z) || is.character(z), logical(1))
  mxlev <- lapply(mf_fit[is_lev], function(z) if (is.factor(z)) levels(z) else sort(unique(z)))
  mxlev <- mxlev[!names(mxlev) %in% names(xlev)]
  # a term such as reorder(blk, y) can put its levels in another order here (rows left out, y at its mean): the fit's
  # order, which its coefficients belong to
  fr <- pm_model_frame(model)
  for (v in intersect(names(mxlev), names(fr))) {
    lv <- if (is.factor(fr[[v]])) levels(droplevels(fr[[v]]))
    if (!is.null(lv) && setequal(lv, mxlev[[v]])) mxlev[[v]] <- lv
  }
  # (only the levels of columns of the model frame that have them: not of a logical, nor of the xc in as.numeric(xc))
  xlev_all <- c(xlev[intersect(names(xlev), names(mf_fit)[is_lev])], mxlev)
  typed <- union(typed, names(mf_fit)[vapply(mf_fit, is.logical, logical(1))])
  fun <- function(nd) pm_basis(model, as_fitted(nd), terms = Terms, contrasts = contrasts, xlev = xlev_all)
  vars <- intersect(all.vars(Terms), names(model_data))
  pm_basis_stable_check(fun, model_data[stats::complete.cases(model_data[vars]), , drop = FALSE],
                        intersect(pm_vars_in_calls(Terms), vars))
  list(fun = fun, Terms = Terms)
}

## A term whose basis depends on the rows it is given (a function wrapping ns(), bs(), poly() or scale() without
## makepredictcall(), so 'predvars' cannot keep its knots or centre) gives a different basis on every grid: a
## silently wrong mean or curve (lm's predict() has the same flaw). Found by trying: the basis of a subset of the
## rows must equal those rows of the basis of all the data. The subsets: the first half of the rows, and for each
## numeric variable of the model ('vars') the half with its smallest values (balanced data sorted by replicate
## have the same values in their first half as in all the rows, so a knot or centre computed from them would not
## move: 2026-12-09).
## The variables that enter the model inside a call (ns(x), myc(x), log(x)), not as they are: only these can have a
## basis computed from the rows given, so only these get the ordered-half check (a plain x cannot).
pm_vars_in_calls <- function(Terms) {
  v <- as.list(attr(Terms, "variables"))[-1]
  resp <- attr(Terms, "response")
  if (isTRUE(resp > 0)) v <- v[-resp]
  unique(unlist(lapply(v[vapply(v, is.call, logical(1))], all.vars)))
}

## 'vars': the numeric variables whose lower half (in their order) is also checked (pm_vars_in_calls()).
pm_basis_stable_check <- function(fun, md, vars = character()) {
  n <- nrow(md)
  if (n < 4) return(invisible())
  if (n > 2000) md <- md[unique(round(seq(1, n, length.out = 2000))), , drop = FALSE]
  full <- tryCatch(as.matrix(fun(md)), error = function(e) NULL)
  if (is.null(full)) return(invisible())         # (other checks report errors on the data itself)
  m <- nrow(md) %/% 2
  num <- vars[vapply(vars, function(v) is.numeric(md[[v]]) && length(unique(md[[v]])) > 1, logical(1))]
  subsets <- c(list(seq_len(m)), lapply(utils::head(num, 10), function(v) sort(order(md[[v]])[seq_len(m)])))
  for (rows in subsets) {
    part <- tryCatch(as.matrix(fun(md[rows, , drop = FALSE])), error = function(e) NULL)
    if (is.null(part)) next                      # (half the rows may be too few for the basis: no verdict)
    ok <- identical(dim(part), dim(full[rows, , drop = FALSE])) &&
      isTRUE(all.equal(unname(part), unname(full[rows, , drop = FALSE]), tolerance = 1e-8, check.attributes = FALSE))
    if (!ok) {
      stop("A term of the model computes its basis from the rows it is given (e.g. a function wrapping ns(), bs(), ",
           "poly() or scale(), whose knots or centre are then not kept with the fit): predictions on new values ",
           "would use a different basis and be wrong. Write the basis function in the formula (ns(x, df = 4)), or ",
           "give the wrapper a makepredictcall() method.", call. = FALSE)
    }
  }
  invisible()
}

## The sets of variables that share columns of the basis: the variables of
## each term of the model (mgcv: of each parametric term and each smooth).
pm_basis_sets <- function(info, Terms) {
  if (info$builder != "gam") return(pm_term_sets(Terms))
  sm <- info$model$smooth
  c(pm_term_sets(stats::delete.response(info$model$pterms)),
    lapply(sm, function(s) setdiff(c(s$term, s$by), "NA")))
}

## The position, in each dimension of the grid, of the values of the first
## row of the data: an observed combination, which every restriction on the
## cells (observed cells, nested factors, frequencies) accepts.
pm_ref_positions <- function(dims, X, pos = NULL) {
  r <- if (is.null(pos)) 1L else which(pos)[1]           # (a row in the fit: weight 0 gives a share of 0 to its cell)
  lapply(dims, function(d) {
    if (length(d$vars) != 1 || nrow(d$values) == 1 || !d$vars %in% names(X)) return(1L)
    k <- match(as.character(X[[d$vars]][r]), as.character(d$values[[1]]))
    if (is.na(k)) 1L else k
  })
}

## Null space of a rank-deficient design X, for the estimability checks of
## Kmatrix(), the empty-cell contrasts, the pairs of predictmeans() and
## pm_slopes(). Computed on X with its columns scaled to unit length, so that
## the check does not depend on the units of a covariate (a site mean in
## metres or in millimetres). Returns D^-1 N (exact null vectors of X; D the
## column lengths) with attribute "scale" = D, or NULL for a full-rank X.
pm_null_space <- function(X) {
  X <- as.matrix(X)
  d <- sqrt(colSums(X^2))
  d[!is.finite(d) | d == 0] <- 1
  ev <- eigen(crossprod(sweep(X, 2, d, "/")), symmetric = TRUE)
  tol <- max(dim(X)) * max(ev$values) * .Machine$double.eps * 100
  N <- ev$vectors[, ev$values <= tol, drop = FALSE]
  if (!ncol(N)) return(NULL)
  N <- N / d
  rownames(N) <- colnames(X)
  structure(N, scale = stats::setNames(d, colnames(X)))
}

## Cells of a reference grid that are estimable: X, their full basis (rg$basis() of the grid rows, all columns).
## A probability or a response-scale mean averaged over cells is identified only when every cell it uses is,
## even where the linear average is (2026-12-10, outside review F01). All TRUE for a full-rank fit.
pm_grid_estimable <- function(rg, X) {
  N <- rg$null_space
  if (is.null(N)) return(rep(TRUE, nrow(X)))
  X <- as.matrix(X)
  cn <- rownames(N)
  if (!all(cn %in% colnames(X))) return(rep(TRUE, nrow(X)))
  pm_estimable_rows(structure(X[, cn, drop = FALSE] %*% N, scale = attr(N, "scale")), X[, cn, drop = FALSE])
}

## Rows of L (linear functions of the coefficients) that are estimable: their
## projection 'np' = L N on the null space (pm_null_space(), with its
## "scale") is zero relative to L in the scaled columns (L D^-1).
pm_estimable_rows <- function(np, L) {
  d <- attr(np, "scale")
  L <- as.matrix(L)
  # columns of L that are not in the design (none, or coefficients already
  # dropped) count as 0
  cn <- if (is.null(d)) NULL else intersect(names(d), colnames(L))
  Ls <- if (is.null(d)) L else sweep(L[, cn, drop = FALSE], 2, d[cn], "/")
  apply(abs(as.matrix(np)), 1, max) <= 1e-6 * apply(abs(Ls), 1, max)
}

