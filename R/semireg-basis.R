## The df, SEs and joint tests of the means of a semireg() fit and of every combination C of them: pairs
## (predictmeans()), contrasts (contrastmeans()) and joint tests (pm_joint()), from one object, made once by
## pm_sr_basis() and kept in the result (attribute "df_basis", R/df-basis.R), so that a saved result gives the same
## contrasts as the fit. The means are D (beta, u), u the smooths' random coefficients; the rule for a row C:
##   the smooths cancel in C D (levels of a factor added to the smooth), gaussian REML fit by lme4: Kenward-Roger,
##     adjusted SE and df, as for the lmer fit (decision of 2026-11-26; coverage dev/sim-semireg-kr/)
##   else, gaussian fits: Satterthwaite for the combination of fixed and smooth coefficients, the smoothing parameters
##     held (pm_sr_satt_parts(), R/semireg-engine.R)
##   else (generalized fits): inner-outer df of the design's strata, normal without strata
##   the user's df: every row.
## All pieces are in the space of the means (m x m): the rows of 'K' are the means, a contrast is a row of C. With means
## over empty cells, whose comparisons are made on common cells and are no contrasts of the means (R/empty-cells.R), the
## space is that of the coefficients (beta, u): K = I, 'D' the means, 'cells' g$cells() of pm_srm_design(); pm_sr_rows()
## puts contrasts of the means in the space of the basis.
pm_sr_basis <- function(semireg, g, modelterm, vcov_adjust = TRUE, df = NULL) {
  des <- g$des
  semer <- des$semer
  p <- length(pm_sr_beta(semer))
  cells <- !is.null(g$cells)
  K <- if (cells) diag(ncol(g$D)) else g$D
  bs <- list(type = "semireg", K = K, fixed = des$cov_idx <= p, est = if (cells) as.numeric(des$beta_u) else g$est,
             D = if (cells) g$D, V = g$cov_beta, cells = g$cells, order = seq_len(g$n),
             rule = "one", df = Inf,
             label = "normal (semireg)", df_cases = NA_character_)
  if (!is.null(df)) {
    bs$df <- df
    bs$label <- paste0("user (", df, ")")
    bs$user <- TRUE
  } else if (pm_sr_gaussian(semer)) {
    satt <- pm_sr_satt_parts(semireg, K, des$cov_idx)
    if (inherits(satt, "pm_satt")) {
      bs$rule <- "S"
      bs$satt <- satt
      bs$label <- "Satterthwaite (fixed + smooth coefficients)"
    } else if (is.na(satt)) {
      bs$label <- "normal (semireg; Satterthwaite not available)"
      bs$failed <- TRUE
    }
  } else {
    io <- pm_sr_io(semireg)
    if (!is.null(io)) {
      bs$rule <- "io"
      bs$io <- io
      bs$terms <- modelterm
      bs$label <- pm_sr_io_label(io)
      bs$df_cases <- pm_df_cases(list(df_cases = attr(io, "count"), df_trials = attr(io, "trials_df")))
    }
  }
  if (isTRUE(vcov_adjust) && g$n > 1) bs$kr <- pm_sr_kr(semireg, K, bs$fixed)
  bs
}

## The basis as a result keeps it. Common cells need the fit: the results of contrastmeans() and pm_joint() of a fit
## (attribute "keep_cells", pm_semireg_result()) have them, a predictmeans() result has none (pm_result_basis() stops)
pm_sr_basis_keep <- function(bs, semireg) if (is.null(bs$cells) || isTRUE(attr(semireg, "keep_cells"))) bs

## Contrasts C of a result's means as rows of the basis: C in the basis's order of the means (a result with 'atvar' has
## another), or on common cells the rows of the coefficients. With 'sub', 'na', 'over' as pm_common_rows().
pm_sr_rows <- function(bs, C, together = FALSE) {
  C <- if (is.null(dim(C))) matrix(C, nrow = 1) else unname(as.matrix(C))
  C <- C[, order(bs$order), drop = FALSE]
  if (!is.null(bs$cells)) {
    cc <- bs$cells(C, together)
    return(list(C = cc$L, sub = cc$sub, na = cc$na, over = cc$over))
  }
  no <- rep(FALSE, nrow(C))
  list(C = C, sub = no, na = no, over = rep(NA_character_, nrow(C)))
}

## The df of combinations C of a result's means as they are, for differences on the response scale (their gradient): the
## rule of the means, no Kenward-Roger and no common cells
pm_sr_means_df <- function(bs, C) {
  C <- unname(rbind(C))[, order(bs$order), drop = FALSE]
  if (!is.null(bs$cells)) C <- C %*% bs$D
  bs$kr <- NULL
  pm_sr_basis_rows(bs, C)$df
}

## The rows C of the basis whose smooth parts cancel and that have the Kenward-Roger adjustment
pm_sr_kr_rows <- function(bs, C) {
  if (is.null(bs$kr)) return(rep(FALSE, nrow(C)))
  s <- C %*% bs$K[, !bs$fixed, drop = FALSE]
  rowSums(abs(s) > 1e-10) == 0
}

## For each row C of the basis: df (Inf: a z test), kr (adjusted by Kenward-Roger?), se (its adjusted SE, else NA) and
## failed (no Satterthwaite df there: a z test, said by the label and the advice)
pm_sr_basis_rows <- function(bs, C) {
  n <- nrow(C)
  kr <- pm_sr_kr_rows(bs, C)
  df <- rep_len(bs$df, n)
  if (bs$rule == "S") {
    df <- unname(pm_satt_ddf(C, bs$satt))
    df[is.nan(df) | (!is.na(df) & df <= 0)] <- NA
  } else if (bs$rule == "io") {
    df <- pm_sr_io_df(bs$io, C %*% bs$K[, bs$fixed, drop = FALSE], bs$terms)
  }
  se <- rep(NA_real_, n)
  if (any(kr)) {
    Ck <- C[kr, , drop = FALSE]
    se[kr] <- sqrt(rowSums((Ck %*% bs$kr) * Ck))
    if (!isTRUE(bs$user)) {
      d <- tryCatch(as.numeric(pm_kr_ddf(Ck, attr(bs$kr, "Phi"), bs$kr)), error = function(e) {
        message("Kenward-Roger df failed (", conditionMessage(e), "); using Satterthwaite df and unadjusted SEs.")
        NULL
      })
      if (is.null(d)) {
        se[kr] <- NA
        kr[] <- FALSE
      } else df[kr] <- d
    }
  }
  failed <- isTRUE(bs$failed) & !kr | is.na(df)
  df[is.na(df)] <- Inf
  list(df = df, kr = kr, se = se, failed = failed)
}

## Contrasts C of the means of a result (b, their covariance V), or on common cells: estimate, SE and df of the rule,
## correlation 'R' (unadjusted), the label of the df
pm_sr_contrasts <- function(bs, C, b, V) {
  cr <- pm_sr_rows(bs, C)
  r <- pm_sr_basis_rows(bs, cr$C)
  if (!is.null(bs$cells)) {
    C <- cr$C
    b <- bs$est
    V <- bs$V
  }
  vc <- C %*% tcrossprod(V, C)
  se <- sqrt(diag(vc))
  list(est = C %*% b, se = ifelse(r$kr, r$se, se), R = vc / tcrossprod(se), df = r$df, cr = cr[c("sub", "na", "over")],
       label = pm_sr_basis_label(bs, r, "contrasts"), adjusted = any(r$kr))
}

## The label of the df of some rows ('what': "pairs", "contrasts"), 'means' TRUE when the means' df are in it too
pm_sr_basis_label <- function(bs, rows, what, means = FALSE) {
  n <- length(rows$kr)
  k <- sum(rows$kr)
  lab <- bs$label
  nf <- sum(rows$failed)
  if (nf && !isTRUE(bs$failed)) lab <- paste0(lab, "; normal at ", nf, " of ", length(rows$failed), " rows")
  if (!k) return(lab)
  if (isTRUE(bs$user)) return(paste0(lab, "; Kenward-Roger adjusted SEs of the ", what))
  if (k == n && !means) return("Kenward-Roger (adjusted SEs)")
  paste0("Kenward-Roger (", if (k == n) what else paste0(k, " of ", n, " ", what, ", those of fixed effects only"),
         "; adjusted SEs); ", lab, if (k == n) " (means)" else if (means) paste0(" (means, other ", what, ")") else
           paste0(" (other ", what, ")"))
}

## Joint F test of C b = 0, C rows of the basis: c(df1, df2, F, p); V: the covariance of the result's means.
## Kenward-Roger when the smooths cancel in every row; else F from V with Satterthwaite's joint df (Fai and Cornelius
## 1996, as lmerTest), the smallest inner-outer df, or the user's. A direction without variance (a smooth at variance 0)
## is not tested.
pm_sr_basis_ftest <- function(bs, C, V) {
  r <- qr(t(C %*% bs$K))
  if (r$rank == 0) return(c(0, NA, NA, NA))
  C <- C[r$pivot[seq_len(r$rank)], , drop = FALSE]
  kr <- all(pm_sr_kr_rows(bs, C))
  if (kr && !isTRUE(bs$user)) {
    f <- tryCatch(pm_kr_ftest_parts(C, bs$est, attr(bs$kr, "Phi"), bs$kr), error = function(e) {
      message("Kenward-Roger F test failed (", conditionMessage(e), "); using Satterthwaite df and unadjusted SEs.")
      NULL
    })
    if (!is.null(f)) return(unname(c(f["ndf"], f["ddf"], f["stat"], f["p.value"])))
  }
  o <- order(bs$order)
  V <- if (is.null(bs$V)) V[o, o, drop = FALSE] else bs$V
  if (kr && isTRUE(bs$user)) V <- bs$kr
  V[is.na(V)] <- 0                                         # (means that are not estimable: no weight in C)
  CV <- C %*% tcrossprod(V, C)
  s <- sqrt(diag(CV))
  if (any(!is.finite(s))) return(c(nrow(C), NA, NA, NA))
  # (in units of each row's own SE, so that the check for a direction without variance has no scale)
  C <- C / ifelse(s > 0, s, 1)
  e <- eigen(C %*% tcrossprod(V, C), symmetric = TRUE)
  ok <- e$values > 1e-10 * max(e$values, 0)
  q <- sum(ok)
  if (q == 0) return(c(0, NA, NA, NA))
  P <- crossprod(e$vectors[, ok, drop = FALSE], C)
  est <- ifelse(is.na(bs$est), 0, bs$est)
  Fv <- sum(drop(P %*% est)^2 / e$values[ok]) / q
  d <- if (bs$rule == "S") unname(pm_satt_ddf(P, bs$satt)) else if (bs$rule == "io")
    pm_sr_io_df(bs$io, C %*% bs$K[, bs$fixed, drop = FALSE], bs$terms) else bs$df
  d[is.na(d)] <- Inf
  ddf <- if (bs$rule == "S" && q > 1) pm_satt_joint_ddf(d) else min(d)
  c(q, ddf, Fv, stats::pf(Fv, q, ddf, lower.tail = FALSE))
}

## The joint tests of a result, one for each set of contrasts: matrix of c(df1, df2, F, p), with attributes "over" (the
## common cells of a set whose means average over empty cells) and "label" (of the df)
pm_sr_joint <- function(bs, sets, V) {
  rows <- lapply(sets, function(C) pm_sr_rows(bs, C, together = TRUE))
  res <- t(vapply(seq_along(sets), function(s) if (any(rows[[s]]$na)) c(qr(t(sets[[s]]))$rank, NA, NA, NA) else
    pm_sr_basis_ftest(bs, rows[[s]]$C, V), numeric(4)))
  kr <- vapply(rows, function(r) !any(r$na) && all(pm_sr_kr_rows(bs, r$C)), NA)
  over <- vapply(rows, function(r) if (any(r$na)) "none" else c(r$over[r$sub], NA)[1], "")
  structure(res, over = over, label = pm_sr_basis_label(bs, list(kr = kr, failed = FALSE), "tests"))
}

## The means of a semireg() fit for contrastmeans() and pm_joint() ('fun'), whose arguments predictmeans() checks
pm_semireg_result <- function(semireg, modelterm, fun, weights, df_method, vcov_adjust = TRUE, vcov = NULL,
                              mean_type = NULL, permlist = NULL) {
  if (!is.null(mean_type)) {
    stop("'mean_type' is not available for semireg() fits in ", fun, "(): the comparisons are on the linear predictor.",
         call. = FALSE)
  }
  attr(semireg, "keep_cells") <- TRUE
  predictmeans(semireg, modelterm, weights = weights, df_method = df_method, vcov_adjust = vcov_adjust, vcov = vcov,
               permlist = permlist)
}
