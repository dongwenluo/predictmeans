## gam (bam, scam) fits with random effects as smooths, s(g, bs = "re") or bs = "fs": Satterthwaite df, the default for
## these fits (maintainer, 2026-12-29); gam fits without random effects keep the residual df (mgcv, emmeans).
##
## A mean or a difference that rests on the levels of a random effect (treatments on whole plots, a mean over a few
## blocks) has far fewer df than the residual ones: with 4 blocks a 5% test on those rejects about 10%
## (dev/sim-gam-random-df/). The df of a row l of the coefficients come from the fit itself: with C = (X'WX + S)^-1,
## S = sum_j lambda_j S_j the penalty, and V = sigma^2 l C l',
##   dV/dlog(lambda_j) = -sigma^2 l C lambda_j S_j C l',   dV/dlog(sigma^2) = V,   df = 2 V^2 / (g' I^-1 g),
## g these derivatives and I the expected REML information of (log lambda, log sigma^2) at the fitted values: with
## D = S^- - C,  I_jk = tr(lambda_j S_j D lambda_k S_k D)/2,  I_j,sigma = -tr(lambda_j S_j D)/2,  I_sigma = (n - p0)/2,
## p0 the number of coefficients without penalty. For a gaussian fit whose smooths are all random effects these are the
## df of lmer with the expected information, to all digits (test-gam-random-df.R), whatever criterion chose lambda; for
## other families the fit's working weights are taken as known. A variance estimated at 0 is left out, as
## Kenward-Roger does; one given by the user ('sp') counts as estimated, which can only give fewer df. The smoothing
## parameters of the smooths that are no random effects are held at their estimates, as for semireg() fits
## (pm_sr_satt_ddf(), R/semireg-engine.R): the df count the design's variances and the residual;
## with them free, a point where a wiggly curve's variance dominates gets about 2 df.

## Is smooth 's' a set of random effects (left out of the means by default, pm_model_info())?
pm_smooth_random <- function(s) inherits(s, c("random.effect", "fs.interaction"))
## Is this an mgcv-type fit with random effects?
pm_gam_has_re <- function(model) pm_smooth_fit(model) && any(vapply(model$smooth, pm_smooth_random, logical(1)))

## The pieces of these df, as pm_satt_parts() gives them for lmer (class "pm_satt": pm_satt_ddf(), pm_satt_ftest()),
## but the derivatives of the covariance are not stored as p x p matrices: pm_satt_grad() computes them for the rows
## asked for from 'C' and the penalties 'P'. Stops with the reason when the fit lacks a part.
pm_gam_satt_parts <- function(model) {
  scam <- inherits(model, "scam")
  nS <- vapply(model$smooth, function(s) length(s$S), 1L)
  sp <- if (is.null(model$full.sp)) model$sp else model$full.sp
  if (length(sp) != sum(nS)) stop("smoothing parameters that are not those of its smooths, e.g. 'paraPen'")
  C <- as.matrix(model$Vp)/model$sig2
  which_s <- rep(seq_along(nS), nS)
  P <- lapply(seq_along(which_s), function(k) {
    s <- model$smooth[[which_s[k]]]
    list(idx = s$first.para:s$last.para, S = sp[[k]]*s$S[[k - sum(nS[seq_len(which_s[k] - 1)])]], smooth = which_s[k])
  })
  # S^- of each smooth, S_j D
  Ginv <- lapply(seq_along(nS), function(i) if (nS[i]) {
    St <- Reduce(`+`, lapply(P[which_s == i], `[[`, "S"))
    if (pm_is_diag(St)) diag(ifelse(diag(St) > 0, 1/diag(St), 0), nrow(St)) else MASS::ginv(St)
  })
  SD <- lapply(P, function(a) {
    D <- -C[a$idx, , drop = FALSE]
    D[, a$idx] <- D[, a$idx] + Ginv[[a$smooth]]
    if (pm_is_diag(a$S)) diag(a$S)*D else a$S %*% D
  })
  tr <- vapply(seq_along(P), function(j) sum(diag(SD[[j]][, P[[j]]$idx, drop = FALSE])), 1)
  rk <- vapply(P, function(a) sum(diag(a$S %*% Ginv[[a$smooth]])), 1)
  # the effective df of the fit must follow from C and these penalties: else a penalty is not among them
  used <- sum(diag(C) > 0)
  if (!scam && !is.null(model$edf) && abs(used - sum(rk - tr) - sum(model$edf)) > 1e-3*sum(model$edf)) {
    stop("its covariance and penalties do not agree")
  }
  random <- vapply(model$smooth, pm_smooth_random, NA)[which_s]
  k <- which(random & tr > 1e-3*rk)                            # (else its variance is estimated at 0)
  n <- length(k)
  I <- matrix(0, n + 1, n + 1)
  for (a in seq_len(n)) for (b in a:n) {
    ab <- SD[[k[a]]][, P[[k[b]]]$idx, drop = FALSE]
    I[a, b] <- I[b, a] <- sum(ab * t(SD[[k[b]]][, P[[k[a]]]$idx, drop = FALSE]))/2
  }
  I[n + 1, seq_len(n)] <- I[seq_len(n), n + 1] <- -tr[k]/2
  pen <- sum(vapply(Ginv, function(G) if (is.null(G)) 0 else as.numeric(qr(G)$rank), 1))
  I[n + 1, n + 1] <- (length(model$y) - (used - pen))/2
  scale <- !isFALSE(model$scale.estimated)
  j <- c(seq_len(n), if (scale) n + 1)
  # (smooths with the same 'id' share their smoothing parameters: one parameter each)
  key <- vapply(seq_along(P), function(a) {
    s <- model$smooth[[P[[a]]$smooth]]
    if (is.null(s$id)) paste("p", a) else paste("id", s$id, sum(which_s[seq_len(a)] == which_s[a]))
  }, "")
  key <- c(key[k], "sigma")[j]
  U <- outer(key, unique(key), "==") + 0
  W <- if (length(j)) U %*% solve(crossprod(U, I[j, j, drop = FALSE] %*% U), t(U)) else matrix(0, 0, 0)
  if (any(!is.finite(W)) || any(diag(W) <= 0)) stop("the information of its variances is singular")
  smooth <- vapply(P[k], `[[`, 1L, "smooth")
  structure(list(vcov_beta = pm_vcov(model), vcov_varpar = W, C = C, s2 = model$sig2, P = P[k], scale = scale,
                 label = vapply(model$smooth[smooth], `[[`, "", "label"),
                 # (scam: from the coefficients to the working ones, exp() of which the constrained smooths use)
                 to_work = if (scam) ifelse(as.logical(model$p.ident), model$coefficients.t, 1)),
            class = c("pm_gam_satt", "pm_satt"))
}
pm_is_diag <- function(M) all(M[row(M) != col(M)] == 0)

## L dV_j L' for each variance parameter j: with full = FALSE only the diagonals, in columns
pm_gam_satt_dv <- function(parts, L, full = FALSE) {
  L <- as.matrix(L)
  # (only the columns a row uses: the random effects of a mean are mostly 0)
  nz <- which(colSums(is.na(L) | L != 0) > 0)
  L <- L[, nz, drop = FALSE]
  LC <- (if (is.null(parts$to_work)) L else L * rep(parts$to_work[nz], each = nrow(L))) %*% parts$C[nz, , drop = FALSE]
  form <- function(A, B) if (full) tcrossprod(A, B) else rowSums(A*B)
  out <- lapply(parts$P, function(a) {
    A <- LC[, a$idx, drop = FALSE]
    -parts$s2*form(if (pm_is_diag(a$S)) A * rep(diag(a$S), each = nrow(A)) else A %*% a$S, A)
  })
  if (parts$scale) out <- c(out, list(form(L %*% parts$vcov_beta[nz, nz, drop = FALSE], L)))
  if (full) out else matrix(as.numeric(unlist(out)), nrow = nrow(L))
}

## The df rule of these fits: Satterthwaite ("auto"); 'otherwise' is the rule of a gam without random effects, for
## "auto" with a covariance of the user's (pm_inference()) and for fits whose pieces are not available
#' @exportS3Method NULL
pm_df_rule.gam <- function(model, df_method, kr_info) {
  if (!pm_gam_has_re(model)) return(NextMethod())
  if (!df_method %in% c("auto", "Satterthwaite")) {
    warning("'df_method = \"", df_method, "\"' is not available for gam fits with random effects; using ",
            "\"Satterthwaite\".", call. = FALSE)
  }
  df_method <- "auto"
  other <- NextMethod()
  sp <- tryCatch(pm_gam_satt_parts(model), error = function(e) e)
  if (inherits(sp, "error")) {
    message("Satterthwaite df are not available for this fit (", conditionMessage(sp), "); using ",
            if (identical(other$df_type, "asymptotic")) "z tests" else "the residual df",
            ", which reject too often where a comparison rests on few levels of a random effect.")
    return(other)
  }
  # a scale that is a parameter of the family (scat, gaulss, betar) is not among these variances: no more df than the
  # residual ones, the rule of such a fit without random effects (z tests instead rejected 7% and 13%)
  if (!sp$scale && !identical(other$df_type, "asymptotic")) sp$max_df <- pm_model_df(model)
  list(df_type = "Satterthwaite", vcov_adj = sp, otherwise = other)
}
#' @exportS3Method NULL
pm_df_rule.scam <- pm_df_rule.gam

## gam_residual_df: df_method = "residual" where the comparisons (a caution) or only the limits of the means (a note)
## rest on random effects with far fewer df: a 5% test on the df used rejects over 6%. 'means', 'diffs': rows of the
## coefficients (pairs = TRUE: also the differences of the rows of 'means'); 'used': the df of the result; 'method':
## its df label; 'what' and 'single': the words for them.
pm_advice_gam_df <- function(model, means = NULL, diffs = NULL, pairs = FALSE, used, method,
                             what = "comparisons", single = "single means") {
  used <- used[!is.na(used)]
  if (!identical(method, "residual") || !length(used) || !pm_gam_has_re(model)) return(NULL)
  parts <- tryCatch(pm_gam_satt_parts(model), error = function(e) NULL)
  if (!length(parts$P)) return(NULL)
  used <- max(used)
  size <- function(df) 2*stats::pt(stats::qt(0.025, used), df)
  labels <- unique(parts$label)
  b <- names(pm_coef(model))
  low <- function(L) {
    L <- as.matrix(L)
    if (!is.null(colnames(L)) && !is.null(b)) L <- L[, b, drop = FALSE]
    L <- L[is.finite(rowSums(L)), , drop = FALSE]
    V <- rowSums((L %*% parts$vcov_beta)*L)
    ok <- V > 1e-12*max(c(V, 0))                                # (equal by the model: no test)
    df <- pm_satt_ddf(L[ok, , drop = FALSE], parts)
    G <- -pm_gam_satt_dv(parts, L[ok, , drop = FALSE])
    share <- vapply(labels, function(l) rowSums(G[, which(parts$label == l), drop = FALSE])/V[ok], numeric(sum(ok)))
    share <- matrix(share, nrow = sum(ok))
    k <- which(rowSums(share) > 0.05 & size(df) > 0.06)
    if (!length(k)) return(NULL)
    k <- k[which.min(df[k])]
    list(df = df[[k]], on = labels[share[k, ] >= 0.05 | share[k, ] == max(share[k, ])])
  }
  if (pairs && NROW(means) > 1) diffs <- rbind(diffs, pm_pair_matrix(nrow(means)) %*% replace(means, is.na(means), 0))
  d <- if (!is.null(diffs)) low(diffs)
  m <- if (!is.null(d)) d else if (!is.null(means)) low(means)
  if (is.null(m)) return(NULL)
  df <- format(signif(m$df, 2))
  few <- paste0("the residual df (", format(signif(used, 3)), ") but rest on the random effects ",
                paste(m$on, collapse = ", "), ": as few as ", df, " df (Satterthwaite)")
  how <- "The default df_method = \"auto\" uses the right df for each."
  if (!is.null(d)) {
    return(pm_advice("gam_residual_df", paste0("The ", what, " use ", few, ". A 5% test then rejects about ",
                                               format(round(100*size(m$df))), "% of true null hypotheses. ", how),
                     "caution"))
  }
  pm_advice("gam_residual_df", paste0(
    "The limits of ", single, " use ", few, ", so 95% limits cover about ", format(round(100*(1 - size(m$df)))), "%. ",
    if (pairs) "Their differences are not affected. ", how), "note")
}
