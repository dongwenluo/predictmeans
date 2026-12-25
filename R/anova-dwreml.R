## anova() and df_term() of dwreml fits. The hypotheses are those of every other class (R/anova.R, on R's own design
## matrix, pm_dw_base()); covariance, df and F statistics come from pm_inference(), as for the means.

## F tests of the fixed terms, in the layout of anova.lmerMod(): F, Df, Df.res, Pr(>F)
pm_anova_dwreml <- function(model, type = "III", ddf = "Kenward-Roger", basis = "design") {
  tt <- pm_fixed_terms(model)
  inf <- pm_inference(model, df_method = ddf)
  X <- pm_design_X(model)
  b_all <- pm_coef(model)
  b <- inf$mp$coef
  Phi <- pm_vcov(model)
  kept <- match(names(b), colnames(X))
  assign <- attr(X, "assign")
  hyps <- if (type != "I") {
    pm_anova_hyps(model, type, tt, b_all, replace(assign, setdiff(seq_along(assign), kept), NA),
                  if (inf$label == "KR-average") Phi else inf$mp$vcov)
  } else if (basis == "fitted") pm_type1_L_fitted(Phi, assign[kept], labels(tt)) else
    pm_type1_L(X[, kept, drop = FALSE], labels(tt), assign[kept])
  res <- vapply(names(hyps), function(k) {
    H <- hyps[[k]]
    if (!nrow(H)) return(c(0, 0, NA, NA))
    r <- inf$ftest(H, k)
    if (inf$label != "KR-average") return(r)
    Fv <- pm_waldF(H, b, Phi)                                                    # (Genstat's F: anova.lmerMod())
    c(r[1:2], Fv, stats::pf(Fv, r[1], r[2], lower.tail = FALSE))
  }, numeric(4))
  heading <- c(paste0("Analysis of Deviance Table (Type ", type, " ", pm_anova_f_kind(inf$label), ")\n"),
               paste("Response:", deparse(tt[[2]])),
               if (type == "I" && basis == "fitted") {
                 "Sequential hypotheses from the fitted model (X'V^-1 X), as Genstat"
               },
               pm_cells_note(attr(hyps, "map")))
  pm_anova_result(data.frame(res[3, ], res[1, ], res[2, ], res[4, ]), names(hyps), c("F", "Df", "Df.res", "Pr(>F)"),
                  heading)
}

#' @rdname anova.lmerMod
#' @exportS3Method anova dwreml
anova.dwreml <- function(object, ..., type = c("III", "II", "I"),
                         ddf = c("Kenward-Roger", "Satterthwaite", "KR-average", "residual"),
                         type1_basis = c("design", "fitted"), advice = TRUE) {
  if (...length()) {
    stop("anova() of a dwreml fit takes one fit and type, ddf, type1_basis and advice. Two fits with the same fixed ",
         "effects: dwreml::lrt(fit1, fit2) compares their variance models.", call. = FALSE)
  }
  type <- pm_anova_type(type[1])
  out <- pm_anova_dwreml(object, type, match.arg(ddf), match.arg(type1_basis))
  if (isTRUE(advice)) out <- pm_anova_add_advice(out, object, type)
  out
}

## df of the means of a term, or of the rows of 'ctrmatrix' (a column per estimable coefficient); NA: not estimable
pm_df_term_dwreml <- function(model, modelterm, covariate, ctrmatrix, ctrnames, type) {
  inf <- pm_inference(model, type)
  b <- names(inf$mp$coef)
  if (!is.null(ctrmatrix)) {
    L <- if (is.matrix(ctrmatrix)) ctrmatrix else rbind(ctrmatrix)
    stopifnot(is.numeric(L), ncol(L) == length(b))
    if (!is.null(ctrnames)) rownames(L) <- ctrnames
    return(stats::setNames(inf$df(L, modelterm), rownames(L)))
  }
  K <- Kmatrix(model, modelterm, covariate)$K
  est <- attr(K, "estimable")
  L <- pm_K_cols(K, inf$mp)
  bad <- !(is.null(est) | est) | is.na(rowSums(L))
  L[bad, ] <- 0
  stats::setNames(replace(inf$df(L, modelterm), bad, NA), rownames(K))
}
