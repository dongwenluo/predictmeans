## Multiplicity adjustments, in one place for predictmeans() (the pairs table,
## the printed p-value matrices and the letters), contrastmeans(),
## pm_slopes() and the means of semireg fits.
##
## A family is the set of contrasts adjusted together: all the pairs, or with
## 'atvar' the pairs within each of its levels. pm_families() gives each
## family's contrasts and its size for each method; pm_adjust_p() the adjusted
## p-values and pm_adjust_crit() the simultaneous limits that go with them.
## Contrasts that cannot be estimated (NA) are left out of their family and
## stay NA.
##   tukey      Tukey-Kramer: |t| sqrt(2) against the studentized range of k
##              means (those taking part in the family's estimable pairs),
##              each pair with its own df (SAS ADJDFE=ROW)
##   sidak      1 - (1 - p)^m for m contrasts
##   scheffe    F = t^2/r on (r, df) df, r the rank of the family's contrasts
##              (as emmeans; k - 1 for the pairs among k independent means)
##   mvt        single-step multivariate t, P(max_j |T_j| >= |t_i|) with T
##              multivariate t with the contrasts' correlation R and df. This
##              is what SAS ADJUST=SIMULATE estimates by simulation; here it is
##              computed by mvtnorm::pmvt() (error below about 1e-4). Each
##              contrast uses its own df, rounded as emmeans does.
##   with permutation p-values ('perm_T': observed and permuted |t|), "tukey",
##              "mvt" and "westfall" use the family's permuted max |t|
##              (single step; "westfall" step down)
##   others     stats::p.adjust() (holm, hochberg, hommel, bonferroni, BH, BY)

pm_adjust_extra_methods <- c("sidak", "scheffe", "mvt")

## The families: 'fam' labels the family of each contrast (NA: in none),
## 'est' marks the estimable ones. Sizes: m (estimable contrasts), k (means
## in the estimable pairs, from 'ij', the two means of each pair; without
## 'ij', from the number of pairs k(k-1)/2) and r (rank of the rows of 'L',
## the estimable contrasts in coefficient space; or 'rank'; else k - 1).
## Only Scheffe reads r: with need_rank = FALSE it is NA and no QR is made
## (a third of the time of 200 means; outside review 2026-12-21, item 12).
pm_families <- function(fam, est, ij = NULL, L = NULL, rank = NULL, need_rank = TRUE) {
  lev <- unique(fam[!is.na(fam)])
  lapply(stats::setNames(lev, lev), function(f) {
    idx <- which(fam %in% f)
    ok <- idx[est[idx]]
    k <- if (!is.null(ij)) length(unique(c(ij[ok, 1], ij[ok, 2]))) else (1 + sqrt(1 + 8*length(idx)))/2
    r <- if (!need_rank) NA_real_ else if (!is.null(rank)) rank else
      if (!is.null(L) && length(ok)) qr(as.matrix(L[ok, , drop = FALSE]))$rank else k - 1
    list(idx = idx, ok = ok, m = length(ok), k = k, r = max(r, 1))
  })
}

## Adjusted p-values of contrasts with t statistics 't', p-values 'p' and df
## 'df', within the families 'fams' (pm_families()). R: correlation of the
## contrasts ("mvt"); perm_T: list(obs, T) of permutation p-values.
pm_adjust_p <- function(adj, t, p, df, fams, R = NULL, perm_T = NULL) {
  t <- as.vector(t)
  p <- as.vector(p)
  out <- rep(NA_real_, length(p))
  df <- rep_len(as.numeric(df), length(p))
  for (f in fams) {
    ok <- f$ok
    if (!length(ok)) next
    out[ok] <- if (adj == "none" || f$m < 2) {
      p[ok]
    } else if (!is.null(perm_T) && adj %in% pm_perm_maxt_methods) {
      pm_perm_maxT(perm_T$obs[ok], perm_T$T[ok, , drop = FALSE], stepdown = adj == "westfall", p_raw = p[ok],
                   exact = isTRUE(perm_T$exact))
    } else switch(adj,
      tukey = stats::ptukey(sqrt(2)*abs(t[ok]), f$k, df[ok], lower.tail = FALSE),
      sidak = 1 - (1 - p[ok])^f$m,
      scheffe = stats::pf(t[ok]^2/f$r, f$r, df[ok], lower.tail = FALSE),
      mvt = pm_p_mvt(t[ok], df[ok], pm_R_block(R, ok)),
      stats::p.adjust(p[ok], adj))
  }
  out
}

## The correlation of the contrasts in the rows of L (covariance V) for adj = "mvt", one family at a time: a
## function of the family's rows (pm_R_block()), each block made once. Never the pairs x pairs matrix of all the
## pairs, of which only the blocks within families are used; the family size is checked (pm_mvt_size()) before a
## block is made (outside review 2026-12-21, item 14).
pm_cor_rows <- function(L, V) {
  memo <- new.env(parent = emptyenv())
  function(ok) {
    key <- paste(ok, collapse = ",")
    if (is.null(memo[[key]])) {
      Lk <- L[ok, , drop = FALSE]
      memo[[key]] <- stats::cov2cor(as.matrix(Lk %*% tcrossprod(V, Lk)))
    }
    memo[[key]]
  }
}

## The block of the correlation R for the contrasts 'ok': R a matrix, or a function of the rows (pm_cor_rows()).
pm_R_block <- function(R, ok) if (is.function(R)) R(ok) else R[ok, ok, drop = FALSE]

## mvtnorm's integration handles up to 1000 contrasts in one family; checked before the correlation is made.
pm_mvt_size <- function(k) {
  if (k > 1000) stop("adj = \"mvt\" handles at most 1000 contrasts in a family (here ", k, "): use \"holm\" or ",
                     "\"bonferroni\", or 'atvar' for smaller families.", call. = FALSE)
}

pm_p_mvt <- function(t, df, R) {
  pm_need("mvtnorm", "adj = \"mvt\"")
  pm_mvt_size(length(t))
  R <- stats::cov2cor(as.matrix(R))
  k <- length(t)
  # pmvt() is a Monte Carlo integral: a fixed seed makes results repeat
  alg <- mvtnorm::GenzBretz(maxpts = 5e4, abseps = 1e-4)
  pm_with_seed(20240403, vapply(seq_len(k), function(i) {
    a <- abs(t[i])
    pr <- mvtnorm::pmvt(lower = rep(-a, k), upper = rep(a, k), df = pm_mvt_df(df[i]), corr = R, algorithm = alg)
    min(1, max(0, 1 - as.numeric(pr)))
  }, numeric(1)))
}

## Critical values c of simultaneous confidence limits (estimate +- c SE) that
## agree with the adjusted p-values: a contrast's adjusted p-value is below
## alpha exactly when its limits exclude 0 (as SAS AdjLower/AdjUpper and
## emmeans), with the family sizes of pm_families():
##   tukey       qtukey(1 - alpha, k, df)/sqrt(2), each pair's df
##   bonferroni  qt(1 - alpha/(2m), df)
##   sidak       qt(1 - (1 - (1 - alpha)^(1/m))/2, df)
##   scheffe     sqrt(r qf(1 - alpha, r, df))
##   mvt         the two-sided (1 - alpha) quantile of max |T| (mvtnorm::qmvt)
## With a permlist ('T': permuted |t|, one row per contrast, their joint
## distribution; 'Tp': each row's own, as its p-value (Freedman-Lane with V
## fixed: one reduced model per row), default T; 'exact': the complete
## enumeration, pm_perm_crit()): "tukey", "mvt"
## and "westfall" the (1 - alpha) quantile of the family's permuted max |t|
## (single-step; Westfall-Young's step-down has no simultaneous limits),
## "bonferroni" and "sidak" each contrast's permutation quantile (Tp) at the
## per-contrast level. NULL for the methods with no simultaneous limits
## (holm, hochberg, hommel and the false discovery rate methods).
## The LSD of each pair that goes with its p-value: half the width of the simultaneous limits when the result has
## them (single-step adjustments), else the unadjusted LSD (pairs$lsd); attr "adjusted". Used by the plots' LSD bar,
## the printed pairs, advice() and pm_publish().
pm_pairs_lsd <- function(pairs) {
  adjusted <- !is.null(pairs$adj.conf.high)
  out <- if (adjusted) (pairs$adj.conf.high - pairs$adj.conf.low) / 2 else pairs$lsd
  if (is.null(out)) return(NULL)
  structure(out, adjusted = adjusted)
}

pm_adjust_crit <- function(adj, alpha, df, fams, R = NULL, T = NULL, exact = FALSE, Tp = T) {
  perm <- !is.null(T)
  have <- if (perm) c("tukey", "mvt", "westfall", "bonferroni", "sidak") else
    c("tukey", "bonferroni", "sidak", "scheffe", "mvt")
  if (!adj %in% have) return(NULL)
  n_all <- max(c(0, unlist(lapply(fams, `[[`, "idx"))), length(df))
  df <- rep_len(as.numeric(df), n_all)
  out <- rep(NA_real_, n_all)
  for (f in fams) {
    ok <- f$ok
    m <- f$m
    if (!m) next
    a1 <- switch(adj, bonferroni = alpha/m, sidak = 1 - (1 - alpha)^(1/m), alpha)
    out[ok] <- if (perm) {
      if (adj %in% c("bonferroni", "sidak")) pm_perm_crit(Tp[ok, , drop = FALSE], a1, exact = exact) else
        pm_perm_crit(T[ok, , drop = FALSE], alpha, family = rep("f", m), exact = exact)
    } else switch(adj,
      tukey = {                    # one quantile for each distinct df
        du <- unique(df[ok])
        (stats::qtukey(1 - alpha, max(f$k, 2), du)/sqrt(2))[match(df[ok], du)]
      },
      bonferroni = , sidak = stats::qt(1 - a1/2, df[ok]),
      scheffe = sqrt(f$r*stats::qf(1 - alpha, f$r, df[ok])),
      mvt = pm_q_mvt(alpha, df[ok], pm_R_block(R, ok)))
  }
  out
}

## The critical value of the printed LSDs (LSD = SED x this value, with the
## one df 'Df' of the LSD tables): the half-width of the limits that agree
## with the p-values shown, for the same families of pairs (pm_families():
## all the pairs, or the pairs within a level of 'atvar').
##   none        t
##   tukey       studentized range of the k means compared, / sqrt(2) (the HSD)
##   bonferroni, sidak   t at the level adjusted for the m pairs
##   scheffe, mvt        their critical values (pm_adjust_crit())
##   holm, hochberg, hommel, BH, BY: step-wise methods have no critical value
##     for all pairs: t, and a note says the LSDs are not adjusted.
## Families of different sizes (levels of 'atvar' with different numbers of
## means): the largest value. Returns list(crit, adjusted, note). 'adjusted' given (TRUE when the pairs table has
## simultaneous limits): the LSDs come from the pairs (pm_lsd_from_pairs()), so only the note is made and 'crit'
## is t (no critical value computed twice: qmvt is slow).
pm_lsd_crit <- function(adj, level, Df, fams = NULL, R = NULL, adjusted = NULL) {
  t0 <- stats::qt(1 - level/2, df = Df)
  if (adj == "none" || !length(fams)) return(list(crit = t0, adjusted = FALSE, note = NULL))
  cr <- if (!is.null(adjusted)) {
    if (adjusted) t0 else NULL
  } else pm_adjust_crit(adj, level, rep(Df, max(unlist(lapply(fams, `[[`, "idx")))), fams, R = R)
  if (is.null(cr) || all(is.na(cr))) {
    return(list(crit = t0, adjusted = FALSE,
                note = paste0("These LSDs are not adjusted: '", adj, "' is a step-wise method and has no critical ",
                              "value for all pairs. Use the adjusted p-values for the comparisons.")))
  }
  list(crit = max(cr, na.rm = TRUE), adjusted = TRUE,
       note = paste0("LSDs adjusted by the '", adj, "' method: the half-width of the simultaneous confidence limits ",
                     "of a difference, which agree with the adjusted p-values."))
}

## mvtnorm's integer df, rounded as emmeans does (0: normal)
pm_mvt_df <- function(d) {
  if (d > 0) d <- max(1, d)
  if (is.infinite(d) || d > 9999) d <- 0
  as.integer(floor(d + 0.25))
}

## Two-sided multivariate t quantiles for each contrast's df (rounded by
## pm_mvt_df()); mvtnorm::qmvt() with a fixed seed.
pm_q_mvt <- function(alpha, df, R) {
  pm_need("mvtnorm", "adj = \"mvt\"")
  pm_mvt_size(length(df))
  R <- stats::cov2cor(as.matrix(R))
  d <- vapply(df, pm_mvt_df, integer(1))
  alg <- mvtnorm::GenzBretz(maxpts = 5e4, abseps = 1e-4)
  q <- vapply(unique(d), function(dd) pm_with_seed(20240403,
    mvtnorm::qmvt(1 - alpha, tail = "both.tails", df = dd, corr = R, algorithm = alg)$quantile), numeric(1))
  q[match(d, unique(d))]
}

## Evaluate 'expr' with a fixed random seed and leave the user's random
## number stream as it was.
pm_with_seed <- function(seed, expr) {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  } else {
    on.exit(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv()), add = TRUE)
  }
  set.seed(seed)
  expr
}

## Critical value for simultaneous bands over the rows of D (Ruppert, Wand
## and Carroll): the (1 - level) quantile of max_g |D_g theta| / se_g for
## theta ~ N(0, C), from 10000 draws.
## With finite df (one per row, e.g. Satterthwaite df of a gaussian semireg
## fit): a multivariate t, T_g = Z_g / sqrt(W_g/df_g), whose variance
## estimates W_g move together (one draw per simulated set: they all come
## from the same few variance parameters; with one df this is the exact
## multivariate t). The rows are put on one scale by their probabilities,
## max_g P(|t_df_g| < |T_g|), and the band of row g uses the t quantile of
## its own df at the simulated (1 - level) quantile of that maximum. Returns
## one value per row then; one value when every df is infinite.
## 'by' (an integer per row, 1, 2, ...; with draws = TRUE): also M_by, the maximum of each draw over the rows of each
## group (a contrast of curves): a column per group, the one the group's rows alone would give.
pm_sim_crit <- function(D, C, level, nsim = 10000, df = Inf, draws = FALSE, by = NULL) {
  D <- as.matrix(D)
  C <- as.matrix(C)
  se <- sqrt(rowSums((D %*% C) * D))
  ok <- is.finite(se) & se > 0
  df <- rep_len(df, nrow(D))
  df[is.na(df)] <- Inf
  tdist <- any(is.finite(df[ok]))
  if (!any(ok)) {
    cr <- if (tdist) stats::qt(1 - level/2, df) else stats::qnorm(1 - level/2)
    return(if (draws) list(crit = cr, M = NULL, tdist = tdist, n = 0L) else cr)
  }
  e <- eigen(C, symmetric = TRUE)
  A <- e$vectors * rep(sqrt(pmax(e$values, 0)), each = nrow(e$vectors))   # columns scaled
  DA <- D[ok, , drop = FALSE] %*% A
  gr <- if (!is.null(by)) split(seq_len(sum(ok)), factor(by[ok], levels = seq_len(max(by)))) else list(seq_len(sum(ok)))
  # (a row per draw, a column per group: the largest f(T[i, ], i) of its rows i)
  top <- function(T, f) vapply(gr, function(i) if (length(i)) f(T[i, , drop = FALSE], i) else rep(-Inf, ncol(T)),
                               numeric(ncol(T)))
  cmax <- function(T, i) apply(T, 2, max)
  # (in batches of draws, for the memory)
  batches <- function(f, size) do.call(rbind, unname(lapply(split(seq_len(nsim), ceiling(seq_len(nsim)/size)), f)))
  M <- pm_with_seed(20240403, {
    Z <- matrix(stats::rnorm(ncol(A)*nsim), ncol(A))
    if (!tdist) {
      batches(function(j) top(abs(DA %*% Z[, j, drop = FALSE])/se[ok], cmax), if (sum(ok) > 2000) 1000 else nsim)
    } else {
      # W_g/df_g: one uniform per draw for all rows (comonotone), its exact
      # chi-square quantile on each row's df (the Wilson-Hilferty cube-root
      # approximation used before made the critical value up to 0.8% too large
      # at df 8, against mvtnorm::qmvt()); in batches of 1000 draws (memory)
      zu <- stats::rnorm(nsim)
      d <- df[ok]
      big <- !is.finite(d) | d > 1e8
      # one quantile per distinct df and draw (the rows share the draw's uniform); rows with df Inf or > 1e8: 1
      ud <- unique(d[!big])
      iu <- match(d, ud)
      batches(function(j) {
        T <- abs(DA %*% Z[, j, drop = FALSE])/se[ok]
        r <- matrix(1, length(d), length(j))
        if (length(ud)) r[!big, ] <- pm_chisq_ratio(stats::pnorm(zu[j]), ud)[iu[!big], ]
        top(T/sqrt(r), function(T, i) pm_max_pt(T, d[i]))
      }, 1000)
    }
  })
  M_by <- unname(M)
  M <- if (ncol(M_by) == 1) M_by[, 1] else apply(M_by, 1, max)
  cr <- if (!tdist) as.numeric(stats::quantile(M, 1 - level)) else stats::qt(as.numeric(stats::quantile(M, 1 - level)), df)
  # (n: the number of points the maximum is taken over, those with a positive SE)
  if (draws) c(list(crit = cr, M = M, tdist = tdist, n = sum(ok)), if (!is.null(by)) list(M_by = M_by)) else cr
}

## qchisq(u, d)/d, a row per df 'd' and a column per probability 'u'. For many df: its logarithm, a smooth function of
## 1/sqrt(d), from its exact values at 32 Chebyshev nodes (barycentric interpolation; relative error below 1e-9
## for df >= 1 and the u of the draws, below 1e-6 for df 0.5 and u = 1e-12; tested), since one quantile per df and
## draw took most of the time of a band over many points.
pm_chisq_ratio <- function(u, d) {
  exact <- function(d) matrix(stats::qchisq(rep(u, each = length(d)), rep(d, length(u))), length(d))/d
  K <- 32
  if (length(d) <= 2*K) return(exact(d))
  s <- 1/sqrt(d)
  a <- min(s)
  b <- max(s)
  th <- (2*seq_len(K) - 1)*pi/(2*K)
  B <- outer((2*s - a - b)/(b - a), cos(th), "-")
  hit <- B == 0
  B <- rep((-1)^(seq_len(K) - 1)*sin(th), each = length(d))/B
  B <- B/rowSums(B)
  at <- rowSums(hit) > 0
  B[at, ] <- hit[at, ]                                       # (a df at a node: its value)
  exp(B %*% log(exact(1/((a + b)/2 + (b - a)/2*cos(th))^2)))
}

## The largest pt(T[i, j], d[i]) of each column j (T >= 0). pt() grows with T and with the df, so a row can only give
## it when pt(T, largest df) reaches pt(largest T of the column, smallest df): pt() is computed for those only.
pm_max_pt <- function(T, d) {
  m <- apply(T, 2, max)
  r <- range(d)
  if (r[1] == r[2]) return(stats::pt(m, r[1]))
  cut <- pmin(stats::qt(stats::pt(m, r[1], lower.tail = FALSE), r[2], lower.tail = FALSE)*(1 - 1e-6), m)
  w <- which(T >= rep(cut, each = nrow(T)))
  P <- matrix(0, nrow(T), ncol(T))
  P[w] <- stats::pt(T[w], d[(w - 1L) %% nrow(T) + 1L])
  apply(P, 2, max)
}

## Several independent tests of one question, one per trial (residvariogram(by =)):
## Holm's adjustment, so that a caution on any trial keeps the familywise level.
pm_adjust_trials <- function(p) stats::p.adjust(p, method = "holm")
