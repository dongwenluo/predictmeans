adiag <- function (..., pad = as.integer(0), do.dimnames = TRUE) # function from package 'magic'
{
  args <- list(...)
  if (length(args) == 1) {
    return(args[[1]])
  }
  if (length(args) > 2) {
    jj <- do.call("Recall", c(args[-1], list(pad = pad)))
    return(do.call("Recall", c(list(args[[1]]), list(jj),
                               list(pad = pad))))
  }
  a <- args[[1]]
  b <- args[[2]]
  if (is.null(b)) {
    return(a)
  }
  if (is.null(dim(a)) & is.null(dim(b))) {
    dim(a) <- rep(1, 2)
    dim(b) <- rep(1, 2)
  }
  if (is.null(dim(a)) & length(a) == 1) {
    dim(a) <- rep(1, length(dim(b)))
  }
  if (is.null(dim(b)) & length(b) == 1) {
    dim(b) <- rep(1, length(dim(a)))
  }
  if (length(dim.a <- dim(a)) != length(dim.b <- dim(b))) {
    stop("a and b must have identical number of dimensions")
  }
  s <- array(pad, dim.a + dim.b)
  s <- do.call("[<-", c(list(s), lapply(dim.a, seq_len), list(a)))
  ind <- lapply(seq(dim.b), function(i) seq_len(dim.b[[i]]) +
                  dim.a[[i]])
  out <- do.call("[<-", c(list(s), ind, list(b)))
  n.a <- dimnames(a)
  n.b <- dimnames(b)
  if (do.dimnames & !is.null(n.a) & !is.null(n.b)) {
    dimnames(out) <- mapply(c, n.a, n.b, SIMPLIFY = FALSE)
    names(dimnames(out)) <- names(n.a)
  }
  return(out)
}

vec2mat2 <- function (x, sep = "-")
{
  splits <- strsplit(x, sep)
  n.spl <- sapply(splits, length)
  if (any(n.spl != 2)) {
    stop("Names must contain exactly one '", sep, "' each;  instead got ",
         paste(x, collapse = ", "))
  }
  x2 <- t(as.matrix(as.data.frame(splits)))
  dimnames(x2) <- list(x, NULL)
  x2
}

## The "absorb" step of the insert-absorb letter algorithm (Piepho 2004), as
## in multcompView: while a column of the letter matrix A is contained in
## another, drop it, taking the pairs of columns (i < j) in order and checking
## j-in-i before i-in-j. multcompView rechecks every pair after each drop. Here
## only pairs with a 'changed' column are checked: the other columns came out
## of the previous absorb, so none of them is contained in another, and a
## column that only lost rows can't come to contain one. Same drops in the
## same order, so the same letters; 200 means take seconds instead of minutes.
pm_absorb <- function(A, changed) {
  repeat {
    k <- ncol(A)
    ch <- which(changed)
    if (k < 2 || length(ch) == 0) return(A)
    cs <- colSums(A)
    S <- crossprod(A + 0, A[, ch, drop = FALSE] + 0)   # S[i, t]: rows in both column i and column ch[t]
    i <- rep(seq_len(k), length(ch))
    cc <- rep(ch, each = k)
    s <- as.vector(S)
    ok <- i != cc
    c_in_i <- ok & s == cs[cc]                        # column cc within column i
    i_in_c <- ok & s == cs[i]                         # column i within column cc
    hit <- which(c_in_i | i_in_c)
    if (length(hit) == 0) return(A)
    p <- pmin(i, cc)[hit]
    q <- pmax(i, cc)[hit]
    first <- hit[order(p, q)[1]]
    pq <- c(min(i[first], cc[first]), max(i[first], cc[first]))
    q_in_p <- if (cc[first] == pq[2]) c_in_i[first] else i_in_c[first]
    drop <- if (q_in_p) pq[2] else pq[1]
    A <- A[, -drop, drop = FALSE]
    changed <- changed[-drop]
  }
}

## Letter groups aligned for printing: each letter in its own column ("a  ", " bc", "  c"), left-justified when a
## label has characters outside the letter set. The stored letters are trimmed (R/tidy.R).
pm_letters_align <- function(g) {
  set <- pm_letter_set()
  ch <- strsplit(ifelse(is.na(g), "", g), "")
  pos <- lapply(ch, match, set)
  if (anyNA(unlist(pos))) return(format(ifelse(is.na(g), "", g), justify = "left"))
  w <- max(c(0L, unlist(pos)))
  vapply(pos, function(p) { r <- rep(" ", w); r[p] <- set[p]; paste(r, collapse = "") }, "")
}

## The letters of letter groups: lowercase (a, b, c; the default since 2.0.1, as most journals print them) or
## uppercase (1.x), from options(predictmeans.letters = "lower" / "upper"). Every letter display uses it.
pm_letter_set <- function() {
  o <- getOption("predictmeans.letters", "lower")
  if (!(is.character(o) && length(o) == 1L && o %in% c("lower", "upper"))) {
    stop("options(predictmeans.letters = ) must be \"lower\" or \"upper\".", call. = FALSE)
  }
  if (o == "upper") LETTERS else letters
}

multcompLetters <- function (x, compare = "<", threshold = 0.05,   # function from package 'multcompView'
                             Letters = c(letters, LETTERS, "."), reversed = FALSE)
{
  x.is <- deparse(substitute(x))
  if (inherits(x, "dist")) {
    x <- as.matrix(x)
  }
  if (!is.logical(x)) {
    x <- do.call(compare, list(x, threshold))
  }
  dimx <- dim(x)
  {
    if ((length(dimx) == 2) && (dimx[1] == dimx[2])) {
      Lvls <- dimnames(x)[[1]]
      if (length(Lvls) != dimx[1]) {
        stop("Names requred for ", x.is)
      } else {
        x2. <- t(outer(Lvls, Lvls, paste, sep = ""))
        x2.n <- outer(Lvls, Lvls, function(x1, x2) nchar(x2))
        x2.2 <- x2.[lower.tri(x2.)]
        x2.2n <- x2.n[lower.tri(x2.n)]
        x2a <- substring(x2.2, 1, x2.2n)
        x2b <- substring(x2.2, x2.2n + 1)
        x2 <- cbind(x2a, x2b)
        x <- x[lower.tri(x)]
      }
    } else {
      namx <- names(x)
      if (length(namx) != length(x)) {
        stop("Names required for ", x.is)
      }
      x2 <- vec2mat2(namx)
      Lvls <- unique(as.vector(x2))
    }
  }
  n <- length(Lvls)
  LetMat <- array(TRUE, dim = c(n, 1), dimnames = list(Lvls, NULL))
  k2 <- sum(x)
  if (k2 == 0) {
    Ltrs <- rep(Letters[1], n)
    names(Ltrs) <- Lvls
    dimnames(LetMat)[[2]] <- Letters[1]
    return(Ltrs)
  }
  distinct.pairs <- x2[x, , drop = FALSE]
  for (i in 1:k2) {
    dpi <- distinct.pairs[i, ]
    ijCols <- (LetMat[dpi[1], ] & LetMat[dpi[2], ])
    if (any(ijCols)) {
      A1 <- LetMat[, ijCols, drop = FALSE]
      A1[dpi[1], ] <- FALSE
      LetMat[dpi[2], ijCols] <- FALSE
      LetMat <- cbind(LetMat, A1)
      LetMat <- pm_absorb(LetMat, c(ijCols, rep(TRUE, ncol(A1))))
    }
  }
  sortCols <- function(B) {
    firstRow <- apply(B, 2, function(x) which(x)[1])
    B <- B[, order(firstRow)]
    firstRow <- apply(B, 2, function(x) which(x)[1])
    reps <- (diff(firstRow) == 0)
    if (any(reps)) {
      nrep <- table(which(reps))
      irep <- as.numeric(names(nrep))
      k <- dim(B)[1]
      for (i in irep) {
        i. <- i:(i + nrep[as.character(i)])
        j. <- (firstRow[i] + 1):k
        B[j., i.] <- sortCols(B[j., i., drop = FALSE])
      }
    }
    B
  }
  LetMat. <- sortCols(LetMat)
  if (reversed) {
    LetMat. <- LetMat.[, rev(seq_len(ncol(LetMat.)))]
  }
  k.ltrs <- dim(LetMat.)[2]
  makeLtrs <- function(kl, ltrs = Letters) {
    kL <- length(ltrs)
    if (kl < kL) {
      return(ltrs[1:kl])
    }
    ltrecurse <- c(paste(ltrs[kL], ltrs[-kL], sep = ""),
                   ltrs[kL])
    c(ltrs[-kL], makeLtrs(kl - kL + 1, ltrecurse))
  }
  Ltrs <- makeLtrs(k.ltrs, Letters)
  dimnames(LetMat.)[[2]] <- Ltrs
  LetVec <- rep(NA, n)
  names(LetVec) <- Lvls
  for (i in 1:n) LetVec[i] <- paste(Ltrs[LetMat.[i, ]], collapse = "")
  nch.L <- nchar(Ltrs)
  blk.L <- rep(NA, k.ltrs)
  for (i in 1:k.ltrs) blk.L[i] <- paste(rep(" ", nch.L[i]),
                                        collapse = "")
  monoVec <- rep(NA, n)
  names(monoVec) <- Lvls
  for (j in 1:n) {
    ch2 <- blk.L
    if (any(LetMat.[j, ])) {
      ch2[LetMat.[j, ]] <- Ltrs[LetMat.[j, ]]
    }
    monoVec[j] <- paste(ch2, collapse = "")
  }
  return(monoVec)
}

######################## Functions from lmerTest begin #################

get_contrasts_type1 <- function(model) {
  terms <- terms(model)
  X <- model.matrix(model)
  p <- ncol(X)
  if(p == 0L) {
    return(list(matrix(numeric(0L), nrow=0L))) # no fixef
  }
  if(p == 1L && attr(terms, "intercept")) { # intercept-only model
    return(list(matrix(numeric(0L), ncol=1L)))
  }
  # Compute 'normalized' doolittle factorization of XtX:
  L <- if(p == 1L) {
    matrix(1L)
  } else {
    t(doolittle(crossprod(X))$L)
  }
  dimnames(L) <- list(colnames(X), colnames(X))
  # Determine which rows of L belong to which term:
  ind.list <- term2colX(terms, X)[attr(terms, "term.labels")]
  lapply(ind.list, function(rows) L[rows, , drop=FALSE])
}

term2colX <- function(terms, X) {
  # Compute map from terms to columns in X using the assign attribute of X.
  # Returns a list with one element for each term containing indices of columns
  #   in X belonging to that term.
  if(is.null(asgn <- attr(X, "assign"))) {
    stop("Invalid design matrix:",
         "design matrix 'X' should have a non-null 'assign' attribute",
         call. = FALSE)
  }
  term_names <- attr(terms, "term.labels")
  has_intercept <- attr(terms, "intercept") > 0
  col_terms <- if(has_intercept) {
    c("(Intercept)", term_names)[asgn + 1]
  } else {
    term_names[asgn[asgn > 0]]
  }
  if(!length(col_terms) == ncol(X)) {
    # should never happen.
    stop("An error happended when mapping terms to columns of X")
  }
  # get names of terms (including aliased terms)
  nm <- union(unique(col_terms), term_names)
  res <- lapply(setNames(as.list(nm), nm), function(x) numeric(0L))
  map <- split(seq_along(col_terms), col_terms)
  res[names(map)] <- map
  res[nm] # order appropriately
}

doolittle <- function(x, eps = 1e-6) {
  if(!is.matrix(x) || ncol(x) != nrow(x) || !is.numeric(x)){
    stop("argument 'x' should be a numeric square matrix")
  }
  stopifnot(ncol(x) > 1L)
  n <- nrow(x)
  L <- U <- matrix(0, nrow=n, ncol=n)
  diag(L) <- rep(1, n)
  for(i in 1:n) {
    ip1 <- i + 1
    im1 <- i - 1
    for(j in 1:n) {
      U[i,j] <- x[i,j]
      if (im1 > 0) {
        for(k in 1:im1) {
          U[i,j] <- U[i,j] - L[i,k] * U[k,j]
        }
      }
    }
    if ( ip1 <= n ) {
      for ( j in ip1:n ) {
        L[j,i] <- x[j,i]
        if ( im1 > 0 ) {
          for ( k in 1:im1 ) {
            L[j,i] <- L[j,i] - L[j,k] * U[k,i]
          }
        }
        L[j, i] <- if(abs(U[i, i]) < eps){
          0
          } else {
            L[j,i] / U[i,i]
          }
      }
    }
  }
  L[abs(L) < eps] <- 0
  U[abs(U) < eps] <- 0
  list( L=L, U=U )
}

# df_term <- function (model, term) {
# if(!getME(model, "is_REML"))
# stop("Kenward-Roger's method is only available for REML model fits")
# if(!requireNamespace("pbkrtest", quietly = TRUE))
# stop("pbkrtest package required for Kenward-Roger's method")
# Lc <- get_contrasts_type1(model)[[term]]
# Lc <- Kmatrix(model, term)$K
# vcov_beta_adj <- try(pbkrtest::vcovAdj(model), silent=TRUE) # Adjusted vcov(beta)
# ddf <- try(pbkrtest::Lb_ddf(L=Lc, V0=vcov(model),
# Vadj=vcov_beta_adj), silent=TRUE) # vcov_beta_adj need to be dgeMatrix!
# if(any(inherits(vcov_beta_adj, "try-error"), inherits(ddf, "try-error"))) {
# warning("Unable to compute Kenward-Roger Df: using Satterthwaite instead")
# if(!inherits(model, "lmerModLmerTest")) model <- as_lmerModLmerTest(model)
# beta <- model@beta
# # Compute Var(L beta) and eigen-decompose:
# VLbeta <- Lc %*% model@vcov_beta %*% t(Lc) # Var(contrast) = Var(Lbeta)
# eig_VLbeta <- eigen(VLbeta)
# P <- eig_VLbeta$vectors
# d <- eig_VLbeta$values
# tol <- max(sqrt(.Machine$double.eps) * d[1], 0)
# pos <- d > tol
# q <- sum(pos) # rank(VLbeta)

# PtL <- crossprod(P, Lc)[1:q, ]
# if(q == 1) { # 1D case:
# ddf <- contest1D(model, PtL, rhs=0, confint=FALSE)$df
# return(ddf)
# } # multi-D case proceeds:

# # Compute q-list of gradients of (PtL)' cov(beta) (PtL) wrt. varpar vector:
# grad_PLcov <- lapply(1:q, function(m) {
# vapply(model@Jac_list, function(J) qform(PtL[m, ], J), numeric(1L))
# })
# # Compute degrees of freedom for the q t-statistics:
# nu_m <- vapply(1:q, function(m) {
# 2*(d[m])^2 / qform(grad_PLcov[[m]], model@vcov_varpar) }, numeric(1L)) # 2D_m^2 / g'Ag
# # Compute ddf for the F-value:
# ddf <- get_Fstat_ddf(nu_m, tol=1e-8)
# }
# return(ddf)
# }

# ##########
# get_Fstat_ddf <- function(nu, tol=1e-8) {
# fun <- function(nu) {
# if(any(nu <= 2)) 2 else {
# E <- sum(nu / (nu - 2))
# 2 * E / (E - (length(nu))) # q = length(nu) : number of t-statistics
# }
# }
# stopifnot(length(nu) >= 1,
# # all(nu > 0), # returns 2 if any(nu < 2)
# all(sapply(nu, is.numeric)))
# if(length(nu) == 1L) return(nu)
# if(all(abs(diff(nu)) < tol)) return(mean(nu))
# if(!is.list(nu)) fun(nu) else vapply(nu, fun, numeric(1L))
# }

########################

#' Denominator Degrees of Freedom of the Means or Contrasts of an lmer Model
#'
#' @description
#' The denominator df of each mean of a model term, or of each row of a contrast matrix, for an \code{lmer} fit:
#'   Kenward-Roger (default), Satterthwaite, containment or between-within.
#' @usage
#' df_term(model, modelterm, covariate=NULL, ctrmatrix=NULL, ctrnames=NULL,
#'         df_method=c("Kenward-Roger", "Satterthwaite", "containment",
#'           "between-within", "KR-expected", "KR-average"), ...)
#' @param model Model object returned by \code{lmer}.
#' @param modelterm Name (in "quotes") of the model term whose means get df, as written in the model formula,
#'   e.g. "A" or "A:B".
#' @param covariate Name (in "quotes") of a covariate in the \code{model}, passed to \code{\link{Kmatrix}}.
#' @param ctrmatrix A contrast matrix on the fixed-effect coefficients (one column per coefficient of
#'   \code{fixef(model)}). When given, \code{modelterm} is ignored (except for "containment" and
#'   "between-within", which need it).
#' @param ctrnames Names of the rows of \code{ctrmatrix}, e.g. c("A vs D", "C vs B").
#' @param df_method The method for the degrees of freedom (called \code{type} before 2.0): "Kenward-Roger" (the
#'   default), "Satterthwaite", "containment", "between-within", "KR-expected" or "KR-average".
#'   Kenward-Roger needs a REML fit; for models fitted by ML, Satterthwaite is used with a warning.
#'   "containment" gives the SAS \code{DDFM=CONTAIN} df of \code{modelterm} (needed then) for every row, and
#'   "between-within" the SAS \code{DDFM=BETWITHIN} df (see \code{\link{predictmeans}}). "Kenward-Roger" uses the
#'   observed information of the variance parameters, as SAS \code{DDFM=KR}; "KR-expected" the expected
#'   information, as \pkg{pbkrtest} and \pkg{emmeans}; "KR-average" the average information, as Genstat.
#' @param ... Arguments removed in 2.0 (\code{type}, \code{vcov_adj}) stop with their 2.0 spelling.
#' @details
#' Kenward-Roger df that cannot be computed fall back to Satterthwaite with a warning. The Satterthwaite df equal
#' those of \pkg{lmerTest} and the Kenward-Roger df those of \pkg{pbkrtest} (\code{"KR-expected"}) and SAS
#' \code{DDFM=KR} (\href{https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-satterthwaite.R}{\code{tests/testthat/test-satterthwaite.R}}, \href{https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-kr-sas.R}{\code{test-kr-sas.R}}).
#' @return A numeric vector of df, one per mean of \code{modelterm} (rows of \code{Kmatrix(model, modelterm)$K})
#'   or per row of \code{ctrmatrix}.
#' @seealso \code{\link{predictmeans}} (argument \code{df_method}), \code{\link{anova.lmerMod}},
#'   \code{\link{contrastmeans}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lmer(yield ~ nitro*Variety+(1|Block/Variety), data=Oats)
#' df_term(fm, "nitro:Variety")
#' df_term(fm, "nitro:Variety", df_method = "containment")
#' # two contrasts of the 12 coefficients
#' cm <- rbind(c(-1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
#'             c(0, 0, 1, 0, 0, 0, 0, -1, 0, 0, 0, 0))
#' df_term(fm, ctrmatrix=cm, df_method="Satterthwaite")
#' @name df_term
NULL

#' @export
df_term <- function(model, modelterm, covariate=NULL, ctrmatrix=NULL, ctrnames=NULL,
                    df_method=c("Kenward-Roger", "Satterthwaite", "containment", "between-within", "KR-expected", "KR-average"), ...) {
  pm_unsupported_stop(model)                      # scam, gss, SpATS, fields, rms (R/foreign.R)
  pm_defunct("df_term", match.call(), strict = TRUE, formals_of = formals(sys.function()))
  pm_bayes_refuse(model, "df_term()")                    # (Bayesian fits: no df, R/bayes.R)
  pm_df_term(model, modelterm, covariate, ctrmatrix, ctrnames, type = match.arg(df_method))
}

## df_term() for the package's own callers: 'vcov_adj', a Kenward-Roger
## adjusted covariance already computed for 'type', is not computed again.
pm_df_term <- function(model, modelterm, covariate=NULL, ctrmatrix=NULL, ctrnames=NULL, type=c("Kenward-Roger", "Satterthwaite", "containment", "between-within", "KR-expected", "KR-average"), vcov_adj=NULL) {

  if (!inherits(model, "lmerMod")) {
    stop("df_term() takes an lmer() fit", if (inherits(model, "semireg")) " (for a semireg() fit: anova(fit) has the df)",
         ".", call. = FALSE)
  }

  type <- as.character(type)
  type <- match.arg(type)
  # the df method and its ingredients, decided as for every other function
  # (pm_df_method(), R/inference.R); a caller's 'vcov_adj' was made for 'type'
  if (is.null(vcov_adj)) {
    dfm <- pm_df_method(model, type)
    type <- dfm$df_type
    vcov_adj <- dfm$vcov_adj
  } else {
    if (type %in% c("KR-expected", "KR-average")) type <- "Kenward-Roger"
    if (type == "Kenward-Roger" && !getME(model, "is_REML")) {
      warning("Kenward-Roger df need a REML fit: using Satterthwaite instead")
      type <- "Satterthwaite"
    }
  }

  if (type %in% c("containment", "between-within")) {
    # one df per term (SAS DDFM=CONTAIN, DDFM=BETWITHIN): every row gets the df of 'modelterm'
    if (missing(modelterm)) stop(type, " df need 'modelterm'")
    cdf <- if (type == "containment") pm_containment_df(model) else pm_betwithin_df(model)
    d <- pm_term_df(cdf, modelterm)
    if (is.null(d)) stop("'", modelterm, "' is not a term of the model")
    n_row <- if (is.null(ctrmatrix)) nrow(Kmatrix(model, modelterm, covariate)$K) else NROW(rbind(ctrmatrix))
    return(rep(d, n_row))
  }

  if (!is.null(ctrmatrix)) {
    if (is.vector(ctrmatrix)) {
      Lc <- matrix(ctrmatrix, nrow=1)
    } else {
      Lc <- ctrmatrix
    }
    stopifnot(is.numeric(Lc), ncol(Lc)==length(fixef(model)))

    if (!is.null(ctrnames)) {
      rownames(Lc) <- ctrnames
    }
  } else {
    Lc <- Kmatrix(model, modelterm, covariate)$K
  }

  if (type=="Kenward-Roger") {
    # All rows at once; same values as pbkrtest::Lb_ddf() row by row.
    ddf <- if (is.null(vcov_adj) || inherits(vcov_adj, "pm_satt")) NULL else
      try(pm_kr_ddf(Lc, V0=vcov(model), Vadj=vcov_adj), silent=TRUE)

    # rows that cannot be estimated (confounded factors) may give NaN: not a failure
    if (is.null(ddf) || inherits(ddf, "try-error") ||
        any(ddf >= nrow(model.frame(model)) | ddf <= 0, na.rm = TRUE)) {
      warning("Unable to compute Kenward-Roger Df: using Satterthwaite instead")
      type <- "Satterthwaite"
    }
  }

  if (type == "Satterthwaite") {
    # all rows at once; same values as lmerTest. 'vcov_adj' may carry the
    # Satterthwaite ingredients already computed for this model.
    parts <- if (inherits(vcov_adj, "pm_satt")) vcov_adj else pm_satt_parts(model)
    ddf <- pm_satt_ddf(Lc, parts)
  }
  return(ddf)
}

##########
devfun_vp <- function(varpar, devfun, reml) {
  nvarpar <- length(varpar)
  sigma2 <- varpar[nvarpar]^2
  theta <- varpar[-nvarpar]
  df_envir <- environment(devfun)
  devfun(theta) # Evaluate deviance function at varpar
  n <- nrow(df_envir$pp$V)
  # Compute deviance for ML:
  dev <- df_envir$pp$ldL2() + (df_envir$resp$wrss() + df_envir$pp$sqrL(1))/sigma2 +
    n * log(2 * pi * sigma2)
  if(!reml) {
    return(dev)
  }
  # Adjust if REML is used:
  RX <- df_envir$pp$RX() # X'V^{-1}X ~ crossprod(RX^{-1}) = cov(beta)^{-1} / sigma^2
  dev + 2*c(determinant(RX)$modulus) - ncol(RX) * log(2 * pi * sigma2)
}

##########
get_covbeta <- function(varpar, devfun) {
  nvarpar <- length(varpar)
  sigma <- varpar[nvarpar] # residual std.dev.
  theta <- varpar[-nvarpar] # ranef var-par
  devfun(theta) # evaluate REML or ML deviance 'criterion'
  df_envir <- environment(devfun) # extract model environment
  sigma^2 * tcrossprod(df_envir$pp$RXi()) # vcov(beta)
}

######################## Functions from lmerTest end #################


#######################
# https://rpubs.com/bbolker/waldvar

# waldVar2 <- function(object) {
# ## test for/warn if ML fit?
# dd <- lme4::devfun2(object,useSc=TRUE,signames=FALSE)
# nvp <- length(attr(dd,"thopt"))+1 ## variance parameters (+1 for sigma)
# pars <- attr(dd,"optimum")[seq(nvp)] ## var params come first
# hh <- numDeriv::hessian(dd,pars)
# ## factor of 2: deviance -> negative log-likelihood
# vv <- 2*solve(hh)
# nn <- tn(object)
# dimnames(vv) <- list(nn,nn)
# return(vv)
# }

# tn <- function(object) {
# c(names(getME(object,"theta")),"sigma")
# }

# confintlmer <- function (object, parm, level = 0.95, ...)
# {
# cf <- coef(object)
# pnames <- names(cf)
# if (missing(parm))
# parm <- pnames
# else if (is.numeric(parm))
# parm <- pnames[parm]
# a <- (1 - level)/2
# a <- c(a, 1 - a)
# pct <- format.perc(a, 3)
# fac <- qnorm(a)
# ci <- array(NA, dim = c(length(parm), 2L), dimnames = list(parm, pct))
# ses <- sqrt(diag(object$vcov))[parm]
# ci[] <- cf[parm] + ses %o% fac
# ci
# }

# format.perc <- function (probs, digits) {
# paste(format(100 * probs, trim = TRUE, scientific = FALSE,
# digits = digits), "%")
# }

###################### for print
#' @exportS3Method print pdmlist
print.pdmlist = function(x, ...){
  op <- options(scipen = 6)
  on.exit(options(op), add = TRUE)
  pos = grep('predictmeansPlot|predictmeansBKPlot|predictmeansBarPlot|p_valueMatrix', names(x))
  # the stable tables (means, pairs, settings) are not printed, so the printed
  # output is the same as before; use tidy() or as.data.frame() to see them
  pos = union(pos, which(names(x) %in% c("means", "pairs", "settings")))
  if (length(pos)) x = x[names(x)[-pos]]
  out <- NextMethod()
  pm_print_advice(x)
  invisible(out)
}
########## R-function: ZOSull ##########
# For creation of O'Sullivan-type Z matrices.
# Last changed: 04 OCT 2021 by M.P.Wand.

ZOSull <- function(x,intKnots, range.x, drv=0) {
  if (drv>2) {
    stop("splines not smooth enough for more than 2 derivatives")
  }

  # Set defaults for `range.x' and `intKnots'
  if (missing(range.x)) {
    range.x <- c(1.05*min(x)-0.05*max(x),1.05*max(x)-0.05*min(x))
  }

  if (missing(intKnots))
  {
    numIntKnots <- min(length(unique(x)),35)
    intKnots <- quantile(unique(x),seq(0,1,length=
                                         (numIntKnots+2))[-c(1,(numIntKnots+2))])
  }
  numIntKnots <- length(intKnots)

  # Obtain the penalty matrix.
  allKnots <- c(rep(range.x[1],4),intKnots,rep(range.x[2],4))
  K <- length(intKnots) ; L <- 3*(K+8)
  xtilde <- (rep(allKnots,each=3)[-c(1,(L-1),L)]+
               rep(allKnots,each=3)[-c(1,2,L)])/2
  wts <- rep(diff(allKnots),each=3)*rep(c(1,4,1)/6,K+7)
  Bdd <- splines::spline.des(allKnots,xtilde,derivs=rep(2,length(xtilde)),
                             outer.ok=TRUE)$design
  Omega     <- t(Bdd*wts)%*%Bdd

  # Use the spectral decomposition of Omega to obtain Z.
  eigOmega <- eigen(Omega)
  indsZ <- 1:(numIntKnots+2)
  UZ <- eigOmega$vectors[,indsZ]
  LZ <- t(t(UZ)/sqrt(eigOmega$values[indsZ]))

  # Perform stability check.
  indsX <- (numIntKnots+3):(numIntKnots+4)
  UX <- eigOmega$vectors[,indsX]
  Lmat <- cbind(UX,LZ)
  stabCheck <- t(crossprod(Lmat,t(crossprod(Lmat,Omega))))
  if (sum(stabCheck^2) > 1.0001*(numIntKnots+2)) {
    warning("ZOSull(): numerical instability in the spectral decomposition of the penalty.", call. = FALSE)
  }

  # Obtain B and post-multiply by LZ matrix to get Z.
  B <- splines::spline.des(allKnots,x,derivs=rep(drv,length(x)),
                           outer.ok=TRUE)$design

  Z <- crossprod(t(B),LZ)

  # Order the columns of Z with respect to the eigenvalues of "Omega" (a
  # matrix also for one value of x)
  Z <- Z[, order(eigOmega$values[indsZ]), drop = FALSE]

  # Add the `range.x' and 'intKnots' as attributes
  # of the return object.
  attr(Z,"range.x") <- range.x
  attr(Z,"knots") <- intKnots

  # Return Z matrix with 2 attributes.
  return(Z)
}

############ R-function: Ztps ############
Ztps <- function(x, k, knots=NULL, range.x=NULL) {
  # Set up thin plate spline generalised
  # covariance function:
  tps.cov <- function(r,m=2,d=1)
  {
    r <- as.matrix(r)
    num.row <- nrow(r)
    num.col <- ncol(r)
    r <- as.vector(r)
    nzi <- (seq_along(r))[r!=0]
    ans <- rep(0,length(r))
    if ((d+1)%%2!=0) {
      ans[nzi] <- (abs(r[nzi]))^(2*m-d)*log(abs(r[nzi])) # d is even
    } else {
      ans[nzi] <- (abs(r[nzi]))^(2*m-d)
    }

    if (num.col>1) {
      ans <- matrix(ans,num.row,num.col)     # d is odd
    }
    return(ans)
  }

  # Set up function for matrix square-roots:
  matrix.sqrt <- function(A)
  {
    sva <- svd(A)
    if (min(sva$d)>=0) {
      Asqrt <- t(sva$v %*% (t(sva$u) * sqrt(sva$d)))
    } else {
      stop("Matrix square root is not defined")
    }
    return(Asqrt)
  }

  if(is.null(knots)) {
    x1_grid <- seq(range(x[,1])[1], range(x[,1])[2], length = k)
    x2_grid <- seq(range(x[,2])[1], range(x[,2])[2], length = k)
    knots <- expand.grid(x1_grid, x2_grid)
    names(knots) <- colnames(x)
  }

  if (!is.null(range.x)) {
    inBdry <- pm_points_in_poly(knots, range.x)
    knots <- knots[inBdry, ]
  }

  # Obtain  matrix of inter-knot distances:
  numKnots <- nrow(knots)

  dist.mat <- matrix(0,numKnots,numKnots)
  dist.mat[lower.tri(dist.mat)] <- dist(as.matrix(knots))
  dist.mat <- dist.mat + t(dist.mat)

  Omega <- tps.cov(dist.mat,d=2)

  # Obtain preliminary Z matrix of knot to data covariances:
  x.knot.diffs.1 <- outer(x[,1],knots[,1],"-")
  x.knot.diffs.2 <- outer(x[,2],knots[,2],"-")
  x.knot.dists <- sqrt(x.knot.diffs.1^2+x.knot.diffs.2^2)

  prelim.Z <- tps.cov(x.knot.dists,m=2,d=2)

  # Transform to canonical form:
  sqrt.Omega <- matrix.sqrt(Omega)
  Z <- t(solve(sqrt.Omega,t(prelim.Z)))
  attr(Z,"knots") <- knots
  if (!is.null(range.x)) {
    attr(Z,"range.x") <- range.x
  }
  return(Z)
}
########################################################################
#==========================================================================
#  https://www.r-bloggers.com/2021/08/r-dataframe-merge-while-keeping-orders-of-row-and-column/
#—————————————————————–
# Function : f_loj_krc
#—————————————————————–
# Left outer join while keeping orders of input rows and columns
# Meaning of input arguments are the same as those of merge()
#—————————————————————–
f_loj_krc <- function(x, y, by.x, by.y) {

  # save row id
  x.temp <- x; x.temp$temp.id <- seq_len(nrow(x.temp));

  # each column names
  x.cn <- colnames(x); y.cn <- colnames(y)

  # replace column names of y with same names of x
  # to avoid duplicate fields
  for(i in seq_along(by.y)) {
    colnames(y)[which(y.cn == by.y[i])] <- by.x[i]
  }
  by.y <- by.x # since two fields are the same now

  # new column names of y
  y.cn <- colnames(y)

  # remove only joining key fields which are redundant
  # and keep only new informative fields
  y.cn.not.key <- setdiff(y.cn, by.y)

  # left outer join
  df <- merge(x = x.temp, y = y, by.x=by.x, by.y=by.y, all.x = TRUE)

  # recover the original rows and columns orders
  df <- df[order(df$temp.id),c(x.cn, y.cn.not.key)]; rownames(df) <- NULL

  return(df)
}

########################################################
# To perform a multiple comparison test based on the confidence intervals for each treatment's mean value. Specifically, if the confidence intervals for two treatments overlap, then they are not significantly different from each other, and if the confidence intervals do not overlap, then the treatments are significantly different from each other.

## LL -- Lower Limit of CI
## UL -- Upper Limit of CI
## trt_n -- names of treatment

## Letters from the overlap of intervals (LL, UL): the engine of
## predictmeans(letter_ci = TRUE), whose intervals are the comparison intervals
## (R/comparison.R). Exported as ci_mcp() before 2.0: letters from overlapping
## confidence intervals (95% or 83.4%) do not answer the pairwise tests.
pm_ci_mcp <- function(LL, UL, trt_n=NULL) {

  stopifnot("Check your LL and UL input!"={
    is.numeric(LL)
	is.numeric(UL)
	length(LL)==length(UL)
	all(LL <= UL)   # a mean with SE 0 has LL = UL
  })
  trt_len <- length(LL)
  if(is.null(trt_n) || length(unique(trt_n))!=trt_len) {
    trt_n <- as.character(1:trt_len)
  }

  ci_mcp_letters_0 <- rep(pm_letter_set()[1], trt_len)
  names(ci_mcp_letters_0) <- trt_n

  results <- matrix(NA_real_, nrow = trt_len, ncol = trt_len)

  for (i in 1:trt_len) {
    for (j in (i+1):trt_len) {
      if (j > trt_len) break
      ci1 <- c(LL[i],  UL[i])
      ci2 <-  c(LL[j],  UL[j])
      if (max(ci1) < min(ci2) || max(ci2) < min(ci1)) {
        results[i,j] <- 0.01
      } else {
        results[i,j] <- 0.08
      }
    }
  }

  if (all(unique(na.omit(as.vector(results)))==0.08)) {
    ci_mcp_letters <- ci_mcp_letters_0
  } else {
    rownames(results) <- colnames(results) <- trt_n
    results[lower.tri(results)] <- t(results)[lower.tri(results)]
    ci_mcp_letters <- multcompLetters(results, Letters = pm_letter_set())
  }
  return(ci_mcp_letters)
}

## findbars() moved from lme4 to reformulas; use reformulas when installed.
pm_findbars <- function(f) {
  if (requireNamespace("reformulas", quietly = TRUE)) reformulas::findbars(f) else lme4::findbars(f)
}
pm_nobars <- function(f) {
  g <- if (requireNamespace("reformulas", quietly = TRUE)) reformulas::nobars(f) else lme4::nobars(f)
  # a covariance-structure term (ar1(x | g)) that nobars() left: dropped too
  if (inherits(g, "formula")) {
    tt <- stats::terms(g)
    bad <- grepl("|", attr(tt, "term.labels"), fixed = TRUE)
    if (any(bad)) {
      g2 <- stats::formula(stats::drop.terms(tt, which(bad), keep.response = length(g) == 3))
      environment(g2) <- environment(g)
      g <- g2
    }
  }
  g
}

## glmmTMB's covariance-structure terms: ar1(time + 0 | id), ou(), cs(),
## toep(), exp(), ... findbars() returns only the bar inside such a term, so
## a formula rebuilt from findbars() alone turns ar1() into an unstructured
## term. pm_special_terms(): these terms whole, as written;
## pm_plain_bars(): the other bars; pm_random_terms(): all random terms as
## text ("(1 | g)", "ar1(time + 0 | id)"), for rebuilding a formula.
pm_cov_structs <- c("diag", "us", "cs", "ar1", "ou", "exp", "gau", "mat", "toep", "rr", "homdiag", "hetar1",
                    "propto", "equalto")
pm_special_terms <- function(f) {
  out <- list()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    h <- as.character(e[[1]])[1]
    if (h %in% pm_cov_structs && length(e) >= 2 && is.call(e[[2]]) && as.character(e[[2]][[1]])[1] %in% c("|", "||")) {
      out[[length(out) + 1L]] <<- e
      return(invisible())
    }
    # (an empty argument, as in x[, 1], is the empty symbol: skipped, not passed on)
    args <- as.list(e)[-1]
    for (i in seq_along(args)) if (!identical(args[[i]], quote(expr = ))) walk(args[[i]])
  }
  walk(f[[length(f)]])
  out
}
pm_plain_bars <- function(f, specials = pm_special_terms(f)) {
  bars <- pm_findbars(f)
  if (!length(specials) || !length(bars)) return(bars)
  dp <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = " ")
  drop <- c(vapply(specials, function(s) dp(s[[2]]), ""), vapply(specials, dp, ""))
  bars[!vapply(bars, dp, "") %in% drop]
}
pm_random_terms <- function(f) {
  dp <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = " ")
  sp <- pm_special_terms(f)
  c(vapply(pm_plain_bars(f, sp), function(b) paste0("(", dp(b), ")"), ""), vapply(sp, dp, ""))
}

## Singular fit of a mixed model (a variance component estimated as zero, or
## a correlation as +-1), as lme4::isSingular(): TRUE or FALSE for lmer and
## glmer fits, NA for other classes. SAS notes such fits as "Estimated G
## matrix is not positive definite".
pm_singular <- function(model) {
  # clmm: a random-effect SD at 0 (below 1e-3, ordinal's own boundary), treated as known (pm_ord_vcov())
  if (inherits(model, "clmm")) return(any(vapply(model$ST, function(m) any(diag(as.matrix(m)) <= 1e-3), logical(1))))
  if (!inherits(model, "merMod")) return(NA)
  isTRUE(tryCatch(lme4::isSingular(model), error = function(e) FALSE))
}

## glmmTMB fits with zero inflation: the means of predictmeans(),
## covariatemeans() and semipred() are those of the conditional (count) part,
## mu, not the overall mean (1 - pi) mu. Returns "conditional" (the settings
## field) with the message as attribute, or NULL.
pm_zi_component <- function(model) {
  model <- pm_fit(model)
  if (!inherits(model, "glmmTMB")) return(NULL)
  zf <- model$modelInfo$allForm$ziformula
  if (is.null(zf) || identical(paste(deparse(zf), collapse = ""), "~0")) return(NULL)
  structure("conditional", note = paste0(
    "The model has zero inflation (ziformula ", paste(deparse(zf), collapse = ""), "): the means are those of ",
    "the conditional (count) part, mu, as emmeans and predict(type = \"conditional\") give; the overall mean is ",
    "(1 - pi) mu, with pi the probability of an extra zero. Ratios are of these means (the same for overall ",
    "means only when pi is the same)."))
}

## Removed in 2.0: predictmeans(letter_ci = TRUE).
#' @export
ci_mcp <- function(...) pm_defunct_fun("ci_mcp")

## Evaluate quietly (no warnings, no messages): for refits and fits whose
## notes the caller reports in its own way.
pm_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

## A number of draws, permutations or simulations given by the user: one
## positive whole number (0 too with zero = TRUE), else a stop naming the
## argument. One check for every resampling front end (nboot = 0 gave p = 1,
## nboot = 2.5 ran 2 draws; outside review 2026-12-21, item 7).
pm_check_count <- function(x, name, zero = FALSE) {
  ok <- is.numeric(x) && length(x) == 1 && !is.na(x) && is.finite(x) && x == round(x) && (x > 0 || (zero && x == 0))
  if (!ok) stop("'", name, "' must be a ", if (zero) "whole number >= 0" else "positive whole number", ", not ",
                paste(format(x), collapse = ", "), ".", call. = FALSE)
  invisible(x)
}

