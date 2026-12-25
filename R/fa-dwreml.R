## pm_fa(): the factor analytic summary of a term rr(Site, k):Geno of a dwreml fit, with the specific variances of
## diag(Site):Geno (or Site:Geno, at(Site):Geno) beside it. "Site" and "Geno" below stand for the factor in rr() and
## the other factor(s) of the term.
##  * Effect of genotype j at site i: g_ij = sum_r l_ir f_jr + d_ij, f ~ N(0, 1), Var(d_ij) = psi_i. dwreml's loadings
##    are relative to sigma: l = sigma x loading and f = score/sigma (pm_dw_ranef_factors(), as in varcomp()).
##  * Loadings are defined only up to rotation: shown on their principal axes, L V = U D (svd of L), the scores V' f,
##    each factor with the sign that makes the sum of its loadings positive (Smith and Cullis 2018).
##  * OP_j = mean_i(l_i1) f_j1, RMSD_j = sqrt(mean_i (sum_{r > 1} l_ir f_jr)^2). OP, and the effects by site, are linear
##    in dwreml's effects with weights that depend on the loadings: their SEs and df come from the mixed model equations
##    and their derivatives by the variance parameters (pm_dw_mse(), R/ranef-dwreml.R).

#' Factor Analytic Summary of a Genotype by Environment Model
#'
#' @description
#' For a \code{dwreml} fit with a factor analytic term, \code{rr(Site, k):Geno}, usually with the specific variances
#' \code{diag(Site):Geno} beside it: the loadings of the sites, how much of the genetic variance at each site the
#' factors explain, the genetic correlations between sites, the overall performance and stability of every genotype,
#' and its total effect at every site, with standard errors. \code{autoplot()} draws the biplot, the variance
#' explained and performance against stability (\code{\link{autoplot.pm_fa}}).
#'
#' The effect of genotype \eqn{j} at site \eqn{i} is \eqn{g_{ij} = \sum_r \lambda_{ir} f_{jr} + \delta_{ij}}: common
#' factors \eqn{f} with variance 1 and a specific effect with variance \eqn{\psi_i}. The genetic covariance of the sites
#' is \eqn{\Lambda\Lambda' + \Psi}.
#' @details
#' \strong{Rotation.} Loadings and scores of a fit are arbitrary up to a rotation. They are shown on their principal
#' axes (singular value decomposition of \eqn{\Lambda}): FA1 explains the most, FA2 the most of what is left, and each
#' factor has the sign that makes the sum of its loadings positive. The effects by site, the total percentage explained
#' and the genetic correlations do not depend on the rotation; those of single factors, OP and RMSD do.
#'
#' \strong{Variance explained.} At site \eqn{i} by factor \eqn{r}: \eqn{100 \lambda_{ir}^2/(\sum_r \lambda_{ir}^2 +
#' \psi_i)}. Overall: the same ratio of the sums over the sites, so sites with more genetic variance count for more.
#'
#' \strong{Overall performance and stability} (Smith and Cullis 2018). OP is the mean FA1 loading times the genotype's
#' FA1 score: its expected effect at a site of average FA1 loading. RMSD is the root mean square, over the sites, of
#' the part of its effects that comes from the other factors: small for a genotype whose effects follow FA1. With one
#' factor it is not defined (\code{NA}). OP is an overall performance only when the FA1 loadings of all sites have the
#' same sign; the result says when they have not.
#'
#' \strong{Standard errors} are prediction-error SEs, \eqn{\sqrt{Var(\hat u - u)}}, that allow for the estimated
#' variance parameters, the loadings too: to the prediction-error variance of the mixed model equations is added twice
#' the variance that the estimated parameters bring into the prediction (Kackar and Harville 1984; Prasad and Rao 1990;
#' the first-order Kenward-Roger rule, as for the means of these fits). Limits are t limits with Satterthwaite df.
#' \code{vcov_adjust = FALSE} takes the parameters as known, as \code{\link{se_ranef}} and ASReml-R do, with normal
#' limits: quicker, but too short. Coverage of the 95\% limits in simulated trials (\code{dev/dwreml-probe/sim-fa.R}):
#' \tabular{lcccc}{
#'   \tab effects \tab parameters known \tab OP \tab parameters known \cr
#'   6 sites, 30 genotypes, 2 replicates \tab 95 \tab 91 \tab 95 \tab 91 \cr
#'   12 sites, 60 genotypes, 2 replicates \tab 95 \tab 92 \tab 95 \tab 93 \cr
#'   5 sites, 15 genotypes, 2 replicates \tab 95 \tab 88 \tab 95 \tab 93 \cr
#'   8 sites, 40 genotypes, 1 replicate \tab 96 \tab 86 \tab 94 \tab 91 \cr
#'   6 sites, 30 genotypes, 2 replicates, two factors \tab 95 \tab 92 \tab 95 \tab 85
#' }
#' Variances estimated as 0 are taken as known. The fit is evaluated four times per variance parameter, once per fit; a
#' message gives the time when it is long. Percentages and correlations are given without SEs;
#' \code{\link{varcomp}} has those of the variances and covariances of the \code{rr()} term.
#'
#' \strong{Which terms.} The specific term is found by its factors and need not be named: \code{diag(Site):Geno},
#' \code{Site:Geno} (one variance) or \code{at(Site):Geno}, for \code{rr(Site, k):vm(Geno, K)} with the same
#' \code{vm(Geno, K)}. Variances and correlations are then those of unrelated genotypes, as in \code{varcomp()}. Other
#' random terms of the genotypes (\code{Geno}, \code{ide(Geno)}) are left out, and named in the advice.
#'
#' \strong{Fitting two or more factors.} dwreml 1.0.95 often stops with "Average information matrix is singular" when
#' the residual has no variance parameter of its own (the default \code{~ units}). Give it one:
#' \code{residual = ~ idv(units)}, \code{~ dsum(~ units | Site)} or \code{ar1v(Row):ar1(Col)} within sites.
#' @param model A \code{dwreml} fit with a random term \code{rr(Site, k):Geno}.
#' @param term The \code{rr()} term, e.g. \code{"rr(Site, 2):Geno"}; needed only when the fit has several.
#' @param predict Add the predicted value of each genotype at each site to \code{effects}: the site's mean when
#'   \code{Site} is a fixed factor, else the overall mean, plus the effect?
#' @param conf_level Confidence level of the limits.
#' @param vcov_adjust Allow for the estimated variance parameters in the SEs and limits? \code{FALSE}: taken as known.
#' @param x A \code{pm_fa} result.
#' @param n Genotypes printed, those of the highest OP.
#' @param digits Digits printed.
#' @param what The table of \code{tidy()}.
#' @param ... Not used.
#' @return A list of class \code{pm_fa}:
#' \describe{
#' \item{\code{genotypes}}{a row per genotype: \code{estimate} (OP), \code{std.error}, \code{df} (with
#'   \code{vcov_adjust}), \code{conf.low}, \code{conf.high}, \code{rmsd}, the scores \code{FA1}, ... and
#'   \code{sites}, the number of sites with data of it}
#' \item{\code{sites}}{a row per site: the loadings \code{FA1}, ..., \code{specific} and \code{variance} (specific and
#'   whole genetic variance), \code{percent.FA1}, ... and \code{percent} (of the genetic variance explained)}
#' \item{\code{factors}}{\code{percent} and \code{cumulative} percentage explained by each factor, over the sites}
#' \item{\code{effects}}{a row per site and genotype: \code{estimate}, the total effect (factors and specific),
#'   \code{std.error}, \code{df}, limits, \code{common}, its part from the factors, and \code{n}, the plots of the
#'   genotype there (0: predicted from the other sites); with \code{predict = TRUE} also \code{prediction} with its
#'   SE, df and limits}
#' \item{\code{covariance}, \code{correlation}}{of the genotype effects between sites}
#' \item{\code{settings}}{the terms, factors, \code{conf_level} and \code{vcov_adjust}: \code{FALSE} also when the
#'   uncertainty of the parameters could not be computed (parameters tied by \code{vcm}), which the advice says}
#' }
#' \code{tidy()} gives one of the first four tables, or the correlations as a table with a row per pair of sites.
#' @references
#' Kackar, R. N. and Harville, D. A. (1984). Approximations for standard errors of estimators of fixed and random
#' effects in mixed linear models. \emph{Journal of the American Statistical Association}, 79, 853-862.
#'
#' Prasad, N. G. N. and Rao, J. N. K. (1990). The estimation of the mean squared error of small-area estimators.
#' \emph{Journal of the American Statistical Association}, 85, 163-171.
#'
#' Smith, A. B. and Cullis, B. R. (2018). Plant breeding selection tools built on factor analytic mixed models for
#' multi-environment trial data. \emph{Euphytica}, 214, 143.
#' @seealso \code{\link{autoplot.pm_fa}}, \code{\link{varcomp}}, \code{\link{se_ranef}}, \code{\link{heritability}}
#' @examples
#' \dontrun{
#' ## dwreml is not on CRAN; six counties, 64 maize hybrids, 3 replicates (Besag and Higdon 1999)
#' library(dwreml)
#' data(besag.met, package = "agridat")
#' d <- transform(besag.met, Row = factor(row), Col = factor(col))
#' d <- d[order(d$county, d$Row, d$Col), ]
#' fit <- dwreml(yield ~ county * rep, random = ~ rr(county, 2):gen + diag(county):gen,
#'               residual = ~ dsum(~ ar1v(Row):ar1(Col) | county),
#'               na.action = na.method(y = "include"), data = d)
#' fit <- update(fit)                         # until the parameters have converged
#' fa <- pm_fa(fit)
#' fa
#' head(fa$effects)
#' ggplot2::autoplot(fa)                      # biplot; also "pve", "stability", "performance"
#' ggplot2::autoplot(fa, "pve")
#' }
#' @aliases print.pm_fa tidy.pm_fa
#' @export
pm_fa <- function(model, term = NULL, predict = FALSE, conf_level = 0.95, vcov_adjust = TRUE) {
  if (!inherits(model, "dwreml")) {
    stop("pm_fa() summarises the factor analytic term rr() of a dwreml fit; not a fit of class '", class(model)[1],
         "'.", call. = FALSE)
  }
  stopifnot(is.numeric(conf_level), length(conf_level) == 1, conf_level > 0, conf_level < 1)
  pm_dw_fa_term(pm_dw_vc_terms(model)$G, term)                                  # (stops before any evaluation)
  e <- pm_dw_blup(model, "pm_fa()")
  a <- pm_dw_fa_parts(model, e, term)
  rot <- pm_fa_rotate(a$load)
  k <- ncol(a$load)
  p <- nrow(a$load)
  FA <- paste0("FA", seq_len(k))
  beta <- seq_len(ncol(e$p$X))
  u <- e$mme$b[-beta]
  own <- as.vector(a$own)                                     # (dwreml's scores: genotypes within factors)
  pick <- Matrix::sparseMatrix(i = seq_along(own), j = own + length(beta), x = 1,
                               dims = c(length(own), length(e$mme$b)))
  pm_dw_check_blup(model, replace(rep(0, length(u)), own, u[own]),
                   replace(rep(Inf, length(u)), own, sqrt(pm_dw_mse(model, e, pick, FALSE)$var)),
                   pm_dw_fa_weights(a, a$load/a$scale)$common)

  # OP, the effects by site and the predicted values: rows of L (beta, u), with their SEs and limits
  G <- nrow(a$own)
  at <- data.frame(rep(a$site, each = G), rep(a$geno, p))
  names(at) <- c(a$site_name, a$geno_name)
  if (predict) {
    fixed <- list(beta = e$p$coef[colnames(e$p$X)], X = e$p$X, data = e$base$data,
                  fixed = pm_ranef_fixed_factors(e$base$terms, e$base$data))
    K <- Matrix::Matrix(pm_ranef_fixed_part(model, fixed, intersect(a$site_name, fixed$fixed), as.character(at[[1]])),
                        sparse = TRUE)
  }
  L <- function(x) {
    w <- pm_dw_fa_weights(a, matrix(x$vparameters[a$par], p))
    total <- w$common + a$rest
    none <- Matrix::Matrix(0, G + nrow(total), length(beta), sparse = TRUE)
    rbind(cbind(none, rbind(w$op, total)), if (predict) cbind(K, total))
  }
  est <- as.vector(L(model) %*% e$mme$b)
  se <- pm_dw_fa_se(model, e, L, vcov_adjust)
  limits <- function(d, rows, what = "estimate", pre = "") {
    crit <- stats::qt(1 - (1 - conf_level)/2, se$df[rows])
    d[[what]] <- est[rows]
    d[[paste0(pre, "std.error")]] <- se$se[rows]
    if (se$adjusted) d[[paste0(pre, "df")]] <- se$df[rows]
    d[[paste0(pre, "conf.low")]] <- est[rows] - crit * se$se[rows]
    d[[paste0(pre, "conf.high")]] <- est[rows] + crit * se$se[rows]
    d
  }

  # genotypes: scores on the principal axes, OP and RMSD
  scores <- matrix(u[own], G)/a$scale
  scores <- scores %*% rot$rotation
  dimnames(scores) <- list(NULL, FA)
  genotypes <- limits(at[seq_len(G), 2, drop = FALSE], seq_len(G))
  other <- tcrossprod(scores[, -1, drop = FALSE], rot$load[, -1, drop = FALSE])
  genotypes$rmsd <- if (k > 1) sqrt(rowMeans(other^2)) else NA_real_
  genotypes <- data.frame(genotypes, scores, sites = rowSums(a$plots > 0), check.names = FALSE)

  # sites: loadings and the genetic variance they explain
  common <- rot$load^2
  variance <- rowSums(common) + a$specific
  pct <- 100 * cbind(common, rowSums(common))/ifelse(variance > 0, variance, NA)
  colnames(pct) <- c(paste0("percent.", FA), "percent")
  load <- rot$load
  colnames(load) <- FA
  sites <- data.frame(a$site, load, specific = a$specific, variance = variance, pct, check.names = FALSE)
  names(sites)[1] <- a$site_name
  share <- if (sum(variance) > 0) 100 * colSums(common)/sum(variance) else rep(NA_real_, k)
  covariance <- tcrossprod(load) + diag(a$specific, p)
  dimnames(covariance) <- rep(list(levels(a$site)), 2)
  sd <- sqrt(ifelse(variance > 0, variance, NA))

  # effects by site
  effects <- limits(at, G + seq_len(G * p))
  effects$common <- as.vector(tcrossprod(scores, rot$load))
  effects$n <- as.vector(a$plots)
  if (predict) effects <- limits(effects, G + G * p + seq_len(G * p), "prediction", "prediction.")
  out <- list(genotypes = genotypes, sites = sites,
              factors = data.frame(factor = FA, percent = share, cumulative = cumsum(share)), effects = effects,
              covariance = covariance, correlation = covariance/outer(sd, sd),
              settings = list(term = a$name, specific = a$specific_terms, site = a$site_name, genotype = a$geno_name,
                              k = k, conf_level = conf_level, vcov_adjust = se$adjusted, not_adjusted = se$why,
                              limits = if (se$adjusted) "t prediction intervals, Satterthwaite df" else
                                "normal prediction intervals",
                              model_class = class(model)[1], left_out = a$left_out,
                              response = deparse1(e$base$terms[[2]])))
  out <- structure(out, class = "pm_fa")
  pm_add_advice(out, pm_fa_advice(out, model))
}

## The weights of dwreml's effects in OP and in the common effects by site (genotypes within sites), for the loadings as
## fitted (relative to the scale of the scores)
pm_dw_fa_weights <- function(a, load) {
  G <- nrow(a$own)
  site <- rep(seq_len(nrow(load)), each = G)
  rot <- pm_fa_rotate(load)
  make <- function(i, j, x, n) {
    Matrix::sparseMatrix(i = i, j = as.vector(j), x = as.vector(x), dims = c(n, ncol(a$rest)))
  }
  list(op = make(rep(seq_len(G), ncol(load)), a$own, rep(mean(rot$load[, 1]) * rot$rotation[, 1], each = G), G),
       common = make(rep(seq_along(site), ncol(load)), a$own[rep(seq_len(G), nrow(load)), ], load[site, ],
                     length(site)))
}

## SEs and df of L (beta, u), with the estimated variance parameters allowed for (pm_dw_mse()) or, when that is not
## wanted or not possible ('why'), taken as known
pm_dw_fa_se <- function(m, e, L, adjust) {
  why <- NULL
  if (adjust) {
    r <- tryCatch(pm_dw_mse(m, e, L), error = function(e) e)
    if (!inherits(r, "error")) return(list(se = sqrt(r$mse), df = r$df, adjusted = TRUE))
    why <- conditionMessage(r)
  }
  se <- sqrt(pm_dw_mse(m, e, L, FALSE)$var)
  list(se = se, df = rep(Inf, length(se)), adjusted = FALSE, why = why)
}

## The rr() term asked for: its place among the terms
pm_dw_fa_term <- function(tms, term) {
  key <- function(x) gsub(" ", "", x, fixed = TRUE)
  name <- vapply(tms, `[[`, "", "name")
  rr <- which(vapply(tms, function(t) "rr" %in% vapply(t$factors, `[[`, "", "model"), NA))
  if (!length(rr)) {
    stop("pm_fa() needs a random term with a factor analytic part, e.g. rr(Site, 2):Geno + diag(Site):Geno",
         if (length(name)) paste0("; this dwreml fit has ", paste(name, collapse = ", ")), ".", call. = FALSE)
  }
  if (is.null(term)) {
    if (length(rr) == 1) return(rr)
    stop("This fit has several rr() terms: give one as 'term', ", paste0("\"", name[rr], "\"", collapse = " or "), ".",
         call. = FALSE)
  }
  hit <- if (is.character(term) && length(term) == 1) rr[key(name[rr]) == key(term)]
  if (length(hit) != 1) {
    stop("'term' must be an rr() term of the fit: ", paste0("\"", name[rr], "\"", collapse = " or "), ".",
         call. = FALSE)
  }
  hit
}

## The parts of the summary from the effects of the fit (e: pm_dw_blup()): load (sites x factors, times the scale of the
## scores), scale, and par, the places of the loadings in the parameters; own, dwreml's scores (genotypes x factors,
## places in its effects); rest, which turns dwreml's effects into the specific effects by site and genotype (genotypes
## within sites); specific, their variances; plots, of each genotype (rows) at each site
pm_dw_fa_parts <- function(m, e, term) {
  re <- e$re
  at <- pm_dw_fa_term(re$terms, term)
  tm <- re$terms[[at]]
  F <- re$factors[[at]]
  rr <- which(vapply(F, `[[`, "", "model") == "rr")
  refuse <- function(...) {
    stop("pm_fa() cannot summarise '", tm$name, "': ", ..., ". varcomp() and se_ranef() give its (co)variances and ",
         "effects.", call. = FALSE)
  }
  if (length(rr) > 1 || length(tm$parts) > 1) refuse("it is not one term with one rr()")
  site <- F[[rr]]$var
  v <- pm_dw_ranef_var(F[-rr], tm, unname(m$vparameters), e$s2)
  rows <- which(re$tab$group == tm$name)
  vars <- names(re$cells)[!vapply(re$cells[rows, , drop = FALSE], function(z) all(is.na(z)), NA)]
  geno <- setdiff(vars, site)
  if (!length(geno) || !site %in% vars || any(re$tab$term[rows] != "(Intercept)")) {
    refuse("it is not a term of two factors like rr(Site, 2):Geno")
  }
  if (diff(range(v)) > 1e-8 * max(v)) refuse("its scores have several variances")
  geno_of <- function(r) do.call(paste, c(unname(re$cells[r, geno, drop = FALSE]), sep = ":"))
  lev <- list(F[[rr]]$levels, unique(geno_of(rows)))
  place <- function(r) {                                             # (rows of the effects, genotypes within sites)
    i <- cbind(match(geno_of(r), lev[[2]]), match(re$cells[r, site], lev[[1]]))
    out <- matrix(NA_integer_, length(lev[[2]]), length(lev[[1]]))
    ok <- stats::complete.cases(i)
    out[i[ok, , drop = FALSE]] <- r[ok]
    as.vector(out)
  }
  common <- place(rows)
  if (anyNA(common)) refuse("not every site has every genotype in it")

  # its own effects: the scores of the factors, in the order of the term's pieces
  size <- attr(m$coefficients$random, "terms")
  start <- sum(size[seq_len(match(tm$parts, names(size)) - 1)])
  P <- F[match(pm_dw_pieces(tm$parts), vapply(F, `[[`, "", "name"))]
  is_rr <- vapply(P, function(f) !is.null(f$scores), NA)
  g <- pm_dw_grid(vapply(P, function(f) length(if (is.null(f$scores)) f$levels else f$scores), 1L))
  key <- do.call(paste, c(lapply(which(!is_rr), function(j) P[[j]]$levels[g[, j]]), sep = ":"))
  own <- matrix(NA_integer_, length(lev[[2]]), ncol(F[[rr]]$load))
  own[cbind(match(key, lev[[2]]), g[, is_rr])] <- start + seq_len(nrow(g))

  # the specific term(s): independent sites, the same genotypes with the same relationships
  kin <- function(F) {
    F <- F[!vapply(F, `[[`, "", "var") %in% site]
    sort(vapply(F, function(f) if (f$model %in% c("id", "idv")) f$var else gsub(" ", "", f$name, fixed = TRUE), ""))
  }
  rest <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(length(common), ncol(e$load)))
  specific <- numeric(length(lev[[1]]))
  found <- left <- character(0)
  for (k in setdiff(seq_along(re$terms), at)) {
    Fk <- re$factors[[k]]
    r <- which(re$tab$group == re$terms[[k]]$name)
    has <- names(re$cells)[!vapply(re$cells[r, , drop = FALSE], function(z) all(is.na(z)), NA)]
    if (!all(geno %in% has)) next
    of_site <- vapply(Fk, `[[`, "", "var") %in% site
    ok <- setequal(has, vars) && all(re$tab$term[r] == "(Intercept)") && identical(unname(kin(Fk)), unname(kin(F))) &&
      all(vapply(Fk[of_site], `[[`, "", "model") %in% c("id", "idv", "idh", "diag", "at"))
    if (ok) {
      i <- place(r)
      psi <- matrix(re$tab$variance[i], length(lev[[2]]))
      ok <- all(apply(psi, 2, function(v) all(is.na(v)) || (!anyNA(v) && diff(range(v)) <= 1e-8 * max(v))))
    }
    if (!ok) {
      left <- c(left, re$terms[[k]]$name)
      next
    }
    found <- c(found, re$terms[[k]]$name)
    specific <- specific + ifelse(is.na(psi[1, ]), 0, psi[1, ])
    w <- which(!is.na(i))
    rest <- rest + Matrix::sparseMatrix(i = w, j = seq_along(w), x = 1, dims = c(length(i), length(w))) %*%
      e$load[i[w], , drop = FALSE]
  }
  dat <- e$base$data
  dat_geno <- do.call(paste, c(lapply(geno, function(v) as.character(dat[[v]])), sep = ":"))
  plots <- table(factor(dat_geno, lev[[2]]), factor(as.character(dat[[site]]), lev[[1]]))
  list(name = tm$name, specific_terms = found, left_out = left, site_name = site,
       geno_name = paste(geno, collapse = ":"), site = factor(lev[[1]], lev[[1]]), geno = factor(lev[[2]], lev[[2]]),
       load = F[[rr]]$load * sqrt(v[1]), scale = sqrt(v[1]), par = F[[rr]]$par, own = own, rest = rest,
       specific = specific, plots = matrix(as.integer(plots), nrow(plots)))
}

## Loadings on their principal axes, load %*% rotation, the sum of each column positive
pm_fa_rotate <- function(L) {
  V <- svd(L, nu = 0, nv = ncol(L))$v
  R <- L %*% V
  s <- vapply(seq_len(ncol(R)), function(j) {
    r <- R[, j]
    if (abs(sum(r)) > 1e-8 * sum(abs(r))) sign(sum(r)) else if (any(r != 0)) sign(r[which.max(abs(r))]) else 1
  }, 0)
  V <- V * rep(s, each = nrow(V))
  list(load = L %*% V, rotation = V)
}

pm_fa_advice <- function(x, model) {
  s <- x$settings
  d <- x$sites
  site <- as.character(d[[1]])
  few <- function(v) paste0(paste(utils::head(v, 5), collapse = ", "), if (length(v) > 5) ", ...")
  rows <- pm_advice_dwreml(model, NULL)
  neg <- d$FA1 < 0 & !is.na(d$percent.FA1) & d$percent.FA1 > 1                     # (a loading next to 0 has no sign)
  if (any(neg)) {
    rows$sign <- pm_advice("fa_mixed_signs", paste0(
      "The FA1 loadings have both signs (negative: ", few(site[neg]), "): genotypes good at the other sites are poor ",
      "there, so one overall performance (OP) over all sites misleads. Compare genotypes by site (effects), or within ",
      "groups of sites with the same sign."), "caution")
  }
  if (!length(s$specific)) {
    rows$none <- pm_advice("fa_no_specific", paste0(
      "The model has no specific variances, so the factors explain 100% by construction and correlations between ",
      "sites are too extreme (", if (s$k == 1) "1 or -1 with one factor" else paste(s$k, "factors"), "): add diag(",
      s$site, "):", sub("^.*rr\\([^)]*\\):", "", s$term), " to the random terms."), "caution")
  } else if (any(zero <- d$specific == 0 & d$variance > 0)) {
    rows$zero <- pm_advice("fa_specific_zero", paste0(
      "The specific variance of ", few(site[zero]), " is estimated as 0, the edge of its range: \"100% explained\" ",
      "there is an estimate at its bound, not evidence that the factors describe the site completely."), "note")
  }
  if (length(s$left_out)) {
    rows$left <- pm_advice("fa_other_terms", paste0(
      "The random term", if (length(s$left_out) > 1) "s", " ", paste(s$left_out, collapse = ", "), " also hold",
      if (length(s$left_out) == 1) "s", " effects of ", s$genotype, ": they are not in the variances, correlations, ",
      "OP and effects given here (se_ranef() has them)."), "caution")
  }
  if (length(s$not_adjusted)) {
    rows$se <- pm_advice("fa_se_unadjusted", paste0(
      "The SEs take the variance parameters as known, so they and the limits are too small: their uncertainty could ",
      "not be computed (", sub("\\.$", "", s$not_adjusted), ")."), "caution")
  }
  if (length(rows)) do.call(rbind, unname(rows))
}

#' @rdname pm_fa
#' @exportS3Method print pm_fa
print.pm_fa <- function(x, n = 10, digits = getOption("predictmeans.digits", 4), ...) {
  s <- x$settings
  pct <- function(v) paste0(format(round(v, 1), nsmall = 1, trim = TRUE), "%")
  cat("Factor analytic summary of ", s$term,
      if (length(s$specific)) paste0(" with ", paste(s$specific, collapse = " + ")),
      "\n", nrow(x$sites), " levels of ", s$site, ", ", nrow(x$genotypes), " of ", s$genotype, "; explained: ",
      paste(x$factors$factor, pct(x$factors$percent), collapse = ", "),
      if (s$k > 1) paste0(", together ", pct(x$factors$cumulative[s$k])), "\n", sep = "")
  cat("\nLoadings (principal axes), specific and genetic variance, % explained:\n")
  print(x$sites, digits = digits, row.names = FALSE)
  if (nrow(x$sites) > 1 && nrow(x$sites) <= 12) {
    cat("\nGenetic correlations:\n")
    r <- format(round(x$correlation, 2), nsmall = 2)
    r[upper.tri(r)] <- ""
    print(r[-1, -ncol(r), drop = FALSE], quote = FALSE, right = TRUE)
  }
  g <- x$genotypes[order(-x$genotypes$estimate), , drop = FALSE]
  cat("\nOverall performance (estimate: OP, with prediction error SE and ", 100 * s$conf_level, "% limits)",
      if (s$k > 1) " and stability (rmsd)", if (nrow(g) > n) paste0(", the ", n, " highest"), ":\n", sep = "")
  if (s$k == 1) g$rmsd <- NULL
  if (all(g$sites == nrow(x$sites))) g$sites <- NULL
  print(utils::head(g, n), digits = digits, row.names = FALSE)
  cat("\nEffects by ", s$site, " and ", s$genotype, ": $effects. ",
      if (s$vcov_adjust) "SEs allow for the estimated loadings and variances." else
        "SEs take the loadings and variances as known:\ntoo small (?pm_fa).", "\n", sep = "")
  pm_print_advice(x)
  invisible(x)
}

#' @rdname pm_fa
#' @exportS3Method generics::tidy pm_fa
tidy.pm_fa <- function(x, what = c("genotypes", "effects", "sites", "factors", "correlation"), ...) {
  what <- match.arg(what)
  if (what == "correlation") {
    lev <- rownames(x$correlation)
    ij <- which(lower.tri(x$correlation), arr.ind = TRUE)
    return(data.frame(level1 = lev[ij[, 2]], level2 = lev[ij[, 1]], estimate = x$correlation[ij]))
  }
  if (what == "factors") return(stats::setNames(x$factors, c("term", "percent", "cumulative")))
  x[[what]]
}
