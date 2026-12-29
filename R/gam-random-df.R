## gam (bam, scam) fits with random effects as smooths, s(g, bs = "re") or bs = "fs": what the residual df leave out.
##
## Their t and F tests use the residual df (mgcv, emmeans). A mean or a difference that rests on the levels of a random
## effect (treatments on whole plots, a mean over a few blocks) has far fewer. The Satterthwaite df of a row l of the
## coefficients come from the fit itself: with C = (X'WX + S)^-1, S = sum_j lambda_j S_j the penalty, and
## V = sigma^2 l C l',
##   dV/dlog(lambda_j) = -sigma^2 l C lambda_j S_j C l',   dV/dlog(sigma^2) = V,   df = 2 V^2 / (g' I^-1 g),
## g these derivatives and I the expected REML information of (log lambda, log sigma^2) at the fitted values: with
## D = S^- - C,  I_jk = tr(lambda_j S_j D lambda_k S_k D)/2,  I_j,sigma = -tr(lambda_j S_j D)/2,  I_sigma = (n - p0)/2,
## p0 the number of coefficients without penalty. For a gaussian fit whose smooths are all random effects these are the
## df of lmer with the expected information, to all digits (test-gam-random-df.R), whatever criterion chose lambda; for
## other families the fit's working weights are taken as known. A variance estimated at 0 is left out, as
## Kenward-Roger does. Used by the advice 'gam_residual_df' only: the tests keep the residual df.

## Is smooth 's' a set of random effects (left out of the means by default, pm_model_info())?
pm_smooth_random <- function(s) inherits(s, c("random.effect", "fs.interaction"))

## The pieces of these df, or NULL: no random-effect smooth, or a fit without the parts they need
pm_gam_re_parts <- function(model) {
  if (!pm_smooth_fit(model) || !any(vapply(model$smooth, pm_smooth_random, logical(1)))) return(NULL)
  scam <- inherits(model, "scam")
  nS <- vapply(model$smooth, function(s) length(s$S), 1L)
  sp <- if (is.null(model$full.sp)) model$sp else model$full.sp
  if (length(sp) < sum(nS)) return(NULL)                      # (smooths that share a parameter in a bam() fit)
  sp <- utils::tail(sp, sum(nS))                              # (paraPen's come first)
  C <- as.matrix(model$Vp)/model$sig2
  which_s <- rep(seq_along(nS), nS)
  P <- lapply(seq_along(which_s), function(k) {
    s <- model$smooth[[which_s[k]]]
    list(idx = s$first.para:s$last.para, S = sp[[k]]*s$S[[k - sum(nS[seq_len(which_s[k] - 1)])]], smooth = which_s[k])
  })
  # S_j D, and its columns of the coefficients of smooth k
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
  use <- tr > 1e-3*rk                                          # (else its variance is estimated at 0)
  k <- which(use)
  n <- length(k)
  I <- matrix(0, n + 1, n + 1)
  for (a in seq_len(n)) for (b in a:n) {
    ab <- SD[[k[a]]][, P[[k[b]]]$idx, drop = FALSE]
    I[a, b] <- I[b, a] <- sum(ab * t(SD[[k[b]]][, P[[k[a]]]$idx, drop = FALSE]))/2
  }
  I[n + 1, seq_len(n)] <- I[seq_len(n), n + 1] <- -tr[k]/2
  pen <- sum(vapply(seq_along(nS), function(i) if (nS[i]) as.numeric(qr(Ginv[[i]])$rank) else 0, 1))
  I[n + 1, n + 1] <- (length(model$y) - (sum(diag(C) > 0) - pen))/2
  smooth <- vapply(P[k], `[[`, 1L, "smooth")
  list(C = C, s2 = model$sig2, P = P[k], I = I, scale = !isFALSE(model$scale.estimated),
       re = vapply(model$smooth[smooth], pm_smooth_random, logical(1)),
       label = vapply(model$smooth[smooth], `[[`, "", "label"),
       # (scam: from the coefficients to the working ones, exp() of which the constrained smooths use)
       to_work = if (scam) ifelse(as.logical(model$p.ident), model$coefficients.t, 1))
}
pm_is_diag <- function(M) all(M[row(M) != col(M)] == 0)

## The df of the rows of L (and with pairs = TRUE of all differences of two rows): 'df' all the variance and smoothing
## parameters estimated; 're' only those of the random effects and sigma^2; 'share' of the random effects (columns) in
## each row's variance. Rows with NA (a point outside the basis) or without variance: NA.
pm_gam_re_df <- function(parts, L, pairs = FALSE) {
  L <- as.matrix(L)
  L[!is.finite(rowSums(L)), ] <- 0
  if (!is.null(parts$to_work)) L <- L * rep(parts$to_work, each = nrow(L))
  LC <- L %*% parts$C
  pp <- if (pairs) pm_pair_index(nrow(L))
  # the diagonal of A S A' for the rows, or for the differences of rows
  quad <- function(A, B) {
    d <- rowSums(A*B)
    if (!pairs) return(d)
    M <- tcrossprod(A, B)
    d[pp$i] + d[pp$j] - 2*M[cbind(pp$i, pp$j)]
  }
  V <- quad(LC, L)*parts$s2
  G <- vapply(parts$P, function(a) quad(if (pm_is_diag(a$S)) LC[, a$idx, drop = FALSE] * rep(diag(a$S), each = nrow(L))
                                        else LC[, a$idx, drop = FALSE] %*% a$S, LC[, a$idx, drop = FALSE])*parts$s2,
              numeric(length(V)))
  G <- matrix(G, nrow = length(V))
  V[V <= 1e-12*max(c(V, 0))] <- NA                            # (equal by the model: no test)
  one <- function(k) {
    g <- cbind(-G[, k, drop = FALSE], if (parts$scale) V)
    j <- c(k, if (parts$scale) ncol(parts$I))
    2*V^2/rowSums((g %*% solve(parts$I[j, j, drop = FALSE]))*g)
  }
  share <- vapply(unique(parts$label[parts$re]), function(l) rowSums(G[, parts$label == l, drop = FALSE])/V,
                  numeric(length(V)))
  list(df = one(seq_along(parts$P)), re = if (any(parts$re)) one(which(parts$re)) else rep(Inf, length(V)),
       share = matrix(share, nrow = length(V), dimnames = list(NULL, unique(parts$label[parts$re]))))
}

## gam_residual_df: the comparisons (a caution) or only the limits of the means (a note) rest on random effects with
## far fewer df than those used: a 5% test on the df used rejects over 6%. 'means', 'diffs': rows of the coefficients
## (pairs = TRUE: also the differences of the rows of 'means'); 'used': the df of the result; 'vcov' its label; 'what'
## and 'single': the words for them.
pm_advice_gam_df <- function(model, means = NULL, diffs = NULL, pairs = FALSE, used, vcov = "model",
                             what = "comparisons", single = "single means") {
  if (!is.null(vcov) && !vcov %in% c("model", "unconditional (smoothing parameters)")) return(NULL)
  used <- used[!is.na(used)]
  parts <- if (length(used)) tryCatch(pm_gam_re_parts(model), error = function(e) NULL)
  if (is.null(parts) || !any(parts$re)) return(NULL)
  used <- max(used)
  size <- function(df) 2*stats::pt(stats::qt(0.025, used), df)
  low <- function(L, pairs = FALSE) {
    r <- tryCatch(pm_gam_re_df(parts, L, pairs), error = function(e) NULL)
    k <- if (!is.null(r)) which(size(r$re) > 0.06)
    if (!length(k)) return(NULL)
    k <- k[which.min(r$df[k])]
    s <- r$share[k, ]
    list(df = r$df[k], on = colnames(r$share)[s >= 0.05 | s == max(s)])
  }
  b <- names(pm_coef(model))
  cols <- function(L) if (!is.null(L)) if (is.null(colnames(L)) || is.null(b)) L else L[, b, drop = FALSE]
  means <- cols(means)
  diffs <- cols(diffs)
  d <- c(if (!is.null(diffs)) list(low(diffs)), if (pairs && NROW(means) > 1) list(low(means, TRUE)))
  d <- Filter(Negate(is.null), d)
  m <- if (length(d)) d[[which.min(vapply(d, `[[`, 1, "df"))]] else if (!is.null(means)) low(means)
  if (is.null(m)) return(NULL)
  df <- format(signif(m$df, 2))
  few <- if (is.finite(used)) paste0("the fit's residual df (", format(signif(used, 3)), ")") else
    "normal quantiles (z)"
  re <- paste(m$on, collapse = ", ")
  # (one number is for every mean and comparison: not offered when only the limits of the means need it)
  give <- length(d) > 0 || !pairs
  how <- c(if (!inherits(model, "scam")) paste0("semireg() fits such models, (1 | g) for s(g, bs = \"re\"), ",
                                                "with df that allow for them"),
           if (give) paste0("give the df, df_method = ", df))
  how <- if (length(how)) paste0("What to do: ", paste(how, collapse = "; or "), ".")
  if (length(d)) {
    return(pm_advice("gam_residual_df", paste0(
      "The ", what, " use ", few, " but rest on the random effects ", re, ": as few as ", df, " df (Satterthwaite). A ",
      "5% test then rejects about ", format(round(100*size(m$df))), "% of true null hypotheses. ", how), "caution"))
  }
  pm_advice("gam_residual_df", paste0(
    "The limits of ", single, " use ", few, " but rest on the random effects ", re, ": as few as ", df, " df ",
    "(Satterthwaite), so 95% limits cover about ", format(round(100*(1 - size(m$df)))), "%. ",
    if (pairs) "Their differences are not affected. ", how), "note")
}
