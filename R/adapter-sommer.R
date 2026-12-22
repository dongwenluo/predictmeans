## Native adapter for sommer fits: mmes() (sommer >= 4.4) and the deprecated mmer(), single-trait gaussian models
## (dev/review-outer-scam-sommer.md, step S3).
##
## Coefficients: the fit's fixed effects (fit$b of mmes, fit$Beta of mmer), named as the columns of model.matrix() of
## the fixed formula on the fit's data (checked: the names must agree, so other contrasts at fit time stop clearly).
## Columns that mmes() dropped for rank (mmes_control(representation = list(fixedRank = "drop"))) are NA, as an lm's
## aliased coefficients. Covariance of the fixed effects: mmes keeps none, so it comes from sommer's predict() with
## the identity as D (predict(fit, D = I)$vcov, the C^11 block of the inverse of the mixed model equations); mmer
## keeps it (fit$VarBeta). No Kenward-Roger adjustment: the SEs are those of the fit (as sommer and SAS DDFM=CONTAIN).
## df: containment (pm_containment_core(), R/df-containment.R) from the fixed formula and the factors of each random
## term, the rule SAS uses by default for such models; a random term predictmeans cannot read as factors (a numeric
## covariate, splines, a relationship matrix of other columns) leaves the df to z tests, said by the advice
## 'sommer_df'.

## A stop of an adapter that Kmatrix() passes on as it is (not "Can't handle a model of class ...")
pm_adapter_stop <- function(...) {
  stop(structure(class = c("pm_adapter_error", "error", "condition"), list(message = paste0(...), call = NULL)))
}

pm_sommer_check <- function(model) {
  pm_need("sommer", "'sommer' models")
  mmer <- inherits(model, "mmer")
  ntrait <- if (mmer) length(unique(model$Beta$Trait)) else ncol(model$b)
  if (ntrait > 1) {
    pm_adapter_stop("predictmeans takes single-trait sommer fits; fit each trait on its own (multi-trait means are not ",
         "available).")
  }
  fam <- if (!mmer) model$family
  if (!is.null(fam) && !identical(fam$family, "gaussian")) {
    pm_adapter_stop("predictmeans takes gaussian sommer fits only; for the ", fam$family, " family use lme4::glmer() or ",
         "glmmTMB().")
  }
  invisible(TRUE)
}

#' @exportS3Method NULL
pm_fixed_terms.mmes <- function(model) stats::terms(model$fixedFormula)
#' @exportS3Method NULL
pm_fixed_terms.mmer <- function(model) stats::terms(stats::as.formula(model$call$fixed, env = pm_sommer_env(model)))
pm_sommer_env <- function(model) {
  e <- environment(model$call$fixed)
  if (is.null(e)) globalenv() else e
}

## The rows of the fit, its variables as given (mmes adds the column .sommer_row)
#' @exportS3Method pm_data mmes
pm_data.mmes <- function(model, ...) model$data[, setdiff(names(model$data), ".sommer_row"), drop = FALSE]
#' @exportS3Method pm_data mmer
pm_data.mmer <- function(model, ...) model$data

## Fixed-effect design on the fit's data, and the names of its columns that the fit estimated
pm_sommer_X <- function(model) {
  tt <- stats::delete.response(pm_fixed_terms(model))
  stats::model.matrix(tt, stats::model.frame(tt, pm_data(model), na.action = stats::na.pass))
}
## Coefficients (named as the columns of X, NA for columns mmes dropped for rank) and the covariance of the estimated
## ones, made once per fit (sommer's predict() is the costly step; a call of predictmeans() asks for both several
## times): kept in pm_sommer_cache for the last fit, recognised by its estimates and variance parameters.
pm_sommer_cache <- new.env(parent = emptyenv())
pm_sommer_parts <- function(model) {
  key <- list(class(model)[1], if (inherits(model, "mmer")) model$Beta else model$b, model$sigma, model$theta,
              model$llik, model$nobs, nrow(model$data), getOption("contrasts"))   # (contrasts: X is built anew)
  if (identical(pm_sommer_cache$key, key)) return(pm_sommer_cache$parts)
  pm_sommer_check(model)
  mmer <- inherits(model, "mmer")
  b <- if (mmer) model$Beta$Estimate else model$b[, 1]
  nm <- if (mmer) as.character(model$Beta$Effect) else rownames(model$b)
  nm[nm == "Intercept"] <- "(Intercept)"
  X <- pm_sommer_X(model)
  if (length(nm) != ncol(X) || !all(nm == colnames(X))) {
    pm_adapter_stop("The coefficients of the sommer fit (", paste(utils::head(nm, 4), collapse = ", "), ", ...) do not match ",
         "the columns of the fixed formula's design (", paste(utils::head(colnames(X), 4), collapse = ", "),
         ", ...): were other contrasts set when it was fitted? Set the same options(contrasts = ) and try again.")
  }
  # the fit's own X (the first columns of W = [X Z]) must be the one predictmeans builds: other contrasts with the
  # same column names (contr.helmert and contr.sum both give Env1, Env2) would give wrong means without a word
  W <- model$W
  if (!is.null(W) && nrow(W) == nrow(X) && ncol(W) >= ncol(X)) {
    Xf <- as.matrix(W[, seq_len(ncol(X)), drop = FALSE])
    if (max(abs(Xf - X)) > 1e-8 * max(1, abs(X))) {
      pm_adapter_stop("The fixed-effect design of the sommer fit differs from the one built now from its formula and data: ",
           "were other contrasts set when it was fitted (options(contrasts = ))? Set the same ones and try again.")
    }
  }
  names(b) <- nm
  fr <- if (!mmer) model$fixedRank
  if (length(fr$omitted)) b[fr$omitted] <- NA
  keep <- which(!is.na(b))
  if (mmer) {
    V <- as.matrix(model$VarBeta)
  } else {
    # Row j of D picks coefficient j; when mmes dropped columns, the row also carries the dropped columns' relation
    # to the kept ones (fit$fixedRank$relation), which sommer's predict() asks of an estimable row; the dropped
    # coefficients are 0 with no variance, so this is the covariance of the kept ones (= lmer() without them)
    D <- matrix(0, length(keep), nrow(model$bu), dimnames = list(names(b)[keep], rownames(model$bu)))
    D[cbind(seq_along(keep), keep)] <- 1
    if (length(fr$omitted)) {
      D[, fr$omitted] <- as.matrix(fr$relation[, fr$omitted, drop = FALSE])[match(keep, fr$retained), ]
    }
    V <- as.matrix(stats::predict(model, D = D)$vcov)
  }
  dimnames(V) <- list(names(b)[keep], names(b)[keep])
  parts <- list(coef = b, vcov = V)
  pm_sommer_cache$key <- key
  pm_sommer_cache$parts <- parts
  parts
}

#' @exportS3Method pm_coef mmes
pm_coef.mmes <- function(model, ...) pm_sommer_parts(model)$coef
#' @exportS3Method pm_coef mmer
pm_coef.mmer <- function(model, ...) pm_sommer_parts(model)$coef
#' @exportS3Method pm_vcov mmes
pm_vcov.mmes <- function(model, ...) pm_sommer_parts(model)$vcov
#' @exportS3Method pm_vcov mmer
pm_vcov.mmer <- function(model, ...) pm_sommer_parts(model)$vcov
#' @exportS3Method pm_linkinv mmes
pm_linkinv.mmes <- function(model, ...) NULL
#' @exportS3Method pm_linkinv mmer
pm_linkinv.mmer <- function(model, ...) NULL

## Random terms as factors: list(name, vars, pos) for each term of the random formula whose variables are all factors
## (or characters) of the data; NULL when one is not (numeric covariates, splines): then no containment df.
pm_sommer_random <- function(model) {
  rf <- if (inherits(model, "mmer")) model$call$random else model$randomFormula
  if (is.null(rf)) return(list())
  dat <- pm_data(model)
  labs <- attr(stats::terms(stats::as.formula(rf)), "term.labels")
  out <- lapply(seq_along(labs), function(i) {
    v <- intersect(all.vars(str2lang(labs[i])), names(dat))     # (a relationship matrix Gu = A is not a column)
    if (!length(v) || !all(vapply(dat[v], function(z) is.factor(z) || is.character(z), logical(1)))) return(NULL)
    list(name = labs[i], vars = v, pos = i)
  })
  if (any(vapply(out, is.null, logical(1)))) return(NULL)
  out
}

## Containment df of each fixed term: Z of a random term = the indicators of its factors' combinations
#' @exportS3Method NULL
pm_containment_df.mmes <- function(model) {
  re <- pm_sommer_random(model)
  if (is.null(re)) stop("a random term of the sommer fit is not made of factors", call. = FALSE)
  dat <- pm_data(model)
  X0 <- pm_sommer_X(model)
  X <- Matrix::Matrix(X0, sparse = TRUE)
  cols <- 0
  Zs <- lapply(re, function(e) {
    g <- droplevels(interaction(dat[e$vars], drop = TRUE))
    Matrix::sparseMatrix(i = seq_along(g), j = as.integer(g), x = 1, dims = c(length(g), nlevels(g)))
  })
  for (k in seq_along(re)) {
    re[[k]]$cols <- cols + seq_len(ncol(Zs[[k]]))
    cols <- cols + ncol(Zs[[k]])
  }
  Z <- if (length(Zs)) do.call(cbind, Zs) else Matrix::Matrix(0, nrow(X), 0, sparse = TRUE)
  pm_containment_core(X, Z, re, pm_fixed_terms(model), assign = attr(X0, "assign"))
}
#' @exportS3Method NULL
pm_containment_df.mmer <- pm_containment_df.mmes

## df rule: containment (also for "auto"); other methods need lme4 or nlme fits. When a random term is not made of
## factors, z tests (advice 'sommer_df').
#' @exportS3Method NULL
pm_df_rule.mmes <- function(model, df_method, kr_info) {
  if (!df_method %in% c("auto", "containment")) {
    warning("'df_method = \"", df_method, "\"' is not available for sommer fits; using containment df.",
            call. = FALSE)
  }
  if (is.null(pm_sommer_random(model))) return(list(df_type = "asymptotic", vcov_adj = NULL))
  list(df_type = "containment", vcov_adj = NULL)
}
#' @exportS3Method NULL
pm_df_rule.mmer <- pm_df_rule.mmes
