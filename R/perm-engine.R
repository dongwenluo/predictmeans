## Shared parts of the permutation and bootstrap tests (permmodels(),
## permlmer(), permanova.lmer(), bootmodels(), and permutation p-values of
## pairs and contrasts in predictmeans() and contrastmeans()):
##   pm_perm_stream()  permutation indices, with a seed of their own;
##   pm_perm_map()     refits, in parallel if asked, failures kept as NULL;
##   pm_perm_drop()    drops failed refits and counts them;
##   pm_perm_p()       p-values from rounded statistics;
##   pm_perm_tstats()  |t| of contrasts from a list of refits (permlist);
##   pm_perm_fl_t()    Freedman-Lane p-values of contrasts (lm/aov), from the
##                     permutation object of permmodels(method = "freedman-lane").
## See dev/permutation-plan.md, section 8.

## Permutation indices. pm_perm_stream(n, seed) returns a function that gives
## the next m permutations of 1:n as an n x m integer matrix; successive calls
## continue the same stream, so drawing in chunks gives the same permutations
## as drawing all at once. With a seed (or a saved random number 'state') the
## stream has its own random number state and the user's stream is left as it
## was; without one it draws from the user's stream (as set.seed() before the
## call would).
pm_perm_stream <- function(n, seed = NULL, state = NULL, flip = FALSE) {
  genv <- globalenv()
  shared <- is.null(seed) && is.null(state)
  if (!is.null(seed)) state <- pm_with_seed(seed, get(".Random.seed", envir = genv, inherits = FALSE))
  if (shared && !exists(".Random.seed", envir = genv, inherits = FALSE)) set.seed(NULL)
  start <- if (shared) get(".Random.seed", envir = genv, inherits = FALSE) else state
  # flip = TRUE: random signs (+1/-1) instead of permutations (wild bootstrap)
  draw <- if (flip) function(m) matrix(sample(c(-1L, 1L), n * m, replace = TRUE), nrow = n) else
    function(m) matrix(vapply(seq_len(m), function(i) sample.int(n), integer(n)), nrow = n)
  f <- function(m) {
    if (shared) return(draw(m))
    old <- get0(".Random.seed", envir = genv, inherits = FALSE)
    on.exit(if (is.null(old)) rm(".Random.seed", envir = genv) else assign(".Random.seed", old, envir = genv))
    assign(".Random.seed", state, envir = genv)
    out <- draw(m)
    state <<- get(".Random.seed", envir = genv, inherits = FALSE)
    out
  }
  # the random number state before the first draw: pm_perm_stream(n, state =
  # attr(f, "start")) gives the same permutations again
  attr(f, "start") <- start
  f
}

## Permutations from a matrix given by the user (e.g. permindex()), or from
## pm_perm_stream(): a function giving the next m permutations. 'perms' must
## have one row per observation and permutations of 1:n as columns.
pm_perm_source <- function(n, seed = NULL, perms = NULL, state = NULL, flip = FALSE) {
  if (is.null(perms)) return(pm_perm_stream(n, seed, state, flip))
  perms <- pm_perm_check_index(perms, n)
  pos <- 0L
  f <- function(m) {
    out <- perms[, pos + seq_len(m), drop = FALSE]
    pos <<- pos + m
    out
  }
  attr(f, "matrix") <- perms
  f
}

## Check a matrix of permutation indices: one row per observation used in
## the model, each column a permutation of 1:n.
pm_perm_check_index <- function(perms, n) {
  perms <- as.matrix(perms)
  if (nrow(perms) != n) {
    stop("'perms' must have one row per observation used in the model (", n, "), not ", nrow(perms), ".",
         call. = FALSE)
  }
  if (!is.numeric(perms) || any(perms != round(perms)) ||
      any(apply(perms, 2, function(p) anyDuplicated(p) > 0 || min(p) < 1 || max(p) > n))) {
    stop("each column of 'perms' must be a permutation of 1 to ", n, ".", call. = FALSE)
  }
  storage.mode(perms) <- "integer"
  perms
}

## Apply FUN to each element of X (usually one permuted or simulated data set
## each), on 'ncore' cores: forked processes (mclapply) on Unix, a socket
## cluster on Windows with 'packages' attached on each worker. An error in
## FUN gives NULL for that element, which pm_perm_drop() counts as a failure;
## the first message is kept as attribute "error", for pm_perm_all_failed().
pm_perm_map <- function(X, FUN, ncore = 1, packages = character()) {
  mapper <- pm_perm_mapper(ncore, packages, n = length(X))
  on.exit(mapper$stop(), add = TRUE)
  res <- mapper$map(X, pm_perm_catch(FUN))
  bad <- which(vapply(res, inherits, NA, "pm_perm_error"))
  if (length(bad)) {
    msg <- res[[bad[1]]]$message
    res[bad] <- list(NULL)
    attr(res, "error") <- msg
  }
  res
}
pm_perm_catch <- function(FUN) function(x) {
  tryCatch(FUN(x), error = function(e) structure(list(message = conditionMessage(e)), class = "pm_perm_error"))
}

## The workers of pm_perm_map() kept for several calls (batches of a
## bootstrap that stops early): a socket cluster on Windows is started once,
## not per batch (starting one takes seconds). Returns list(map(X, FUN),
## stop()); call stop() when done. 'n': the number of elements, when known
## (fewer than 2: no workers).
pm_perm_mapper <- function(ncore = 1, packages = character(), n = Inf) {
  ncore <- max(1L, as.integer(ncore))
  # at most 2 cores where R CMD check limits them (CRAN policy)
  lim <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))
  if (nzchar(lim) && lim != "false") ncore <- min(ncore, 2L)
  safe_of <- function(FUN) function(x) tryCatch(FUN(x), error = function(e) NULL)
  serial <- list(map = function(X, FUN) lapply(X, safe_of(FUN)), stop = function() invisible(NULL), ncore = 1L)
  ncore <- as.integer(min(ncore, n))      # (no more workers than tasks)
  if (ncore == 1L || n < 2) return(serial)
  if (.Platform$OS.type != "windows") {
    return(list(map = function(X, FUN) if (length(X) < 2L) lapply(X, safe_of(FUN)) else
      parallel::mclapply(X, safe_of(FUN), mc.cores = ncore), stop = function() invisible(NULL), ncore = ncore))
  }
  cl <- parallel::makeCluster(ncore)
  # a package that a worker cannot load stops the call, and the workers with it (no sockets left open)
  ok <- FALSE
  on.exit(if (!ok) parallel::stopCluster(cl))
  for (p in packages) {
    tryCatch(parallel::clusterCall(cl, library, p, character.only = TRUE), error = function(e) {
      stop("The worker processes (ncore = ", ncore, ") could not load package '", p, "': ", conditionMessage(e),
           " Install it, or use ncore = 1.", call. = FALSE)
    })
  }
  ok <- TRUE
  list(map = function(X, FUN) if (length(X) < 2L) lapply(X, safe_of(FUN)) else parallel::parLapplyLB(cl, X, safe_of(FUN)),
       stop = function() parallel::stopCluster(cl), ncore = ncore)
}

## Drop failed refits (NULL, or a try-error from a forked process). Returns
## the remaining results and the number dropped.
## When every one failed, it stops (all_failed = "stop"): no p-value can come from no draws (2026-12-10, outside
## review F05); "keep" returns the empty list for callers that handle it.
pm_perm_drop <- function(res, all_failed = c("stop", "keep")) {
  bad <- vapply(res, function(r) is.null(r) || inherits(r, "try-error"), logical(1))
  if (length(res) && all(bad) && match.arg(all_failed) == "stop") pm_perm_all_failed(length(res), attr(res, "error"))
  list(res = res[!bad], failures = sum(bad))
}

## 'exact' after the refits: refits that failed leave the complete
## enumeration incomplete, so the observed data count as one of the
## permutations again ((b + 1)/(B + 1)), with a warning. Used by every scheme
## that refits (raw, Freedman-Lane with refits, and their later use by
## predictmeans() and contrastmeans()).
pm_perm_complete <- function(exact, failures) {
  if (!isTRUE(exact) || failures == 0) return(isTRUE(exact))
  warning("'exact = TRUE' not used: ", failures, " refit", if (failures > 1) "s", " failed, so the permutations ",
          "left are not the complete enumeration; p = (b + 1)/(B + 1).", call. = FALSE)
  FALSE
}

## The stop when no resampled data set gave a statistic ('why': the message of the first refit, when known).
pm_perm_all_failed <- function(n, why = NULL) {
  stop("All ", n, " refits to the permuted (or simulated) data failed, so there is no resampling p-value",
       if (length(why)) paste0(" (the first one: ", sub("\\.$", "", why), ")"), ". Check ",
       "that the model can be refitted (update(model)) and converges (a covariate far from 0, such as a year, or in ",
       "very large units can prevent it: centre or rescale it); a model that fails on every resampled data ",
       "set is beyond what the data support.", call. = FALSE)
}

## 'exact' of permmodels(), checked once for every scheme. Leaving out the +1
## terms of pm_perm_p() is right only when the permutations are the complete
## set the design allows (the observed order is then one of them). Random
## draws never are, so exact = TRUE needs 'perms' whose columns are distinct
## permutations (the user vouches that they are all of them); otherwise it is
## ignored with a warning (before 2.0 it gave p = 0 with random draws).
pm_perm_exact <- function(exact, perms) {
  if (!isTRUE(exact)) return(FALSE)
  if (is.null(perms)) {
    warning("'exact = TRUE' needs 'perms' holding all the permutations the design allows; with random ",
            "permutations the observed statistic is counted as one of them (p = (b + 1)/(B + 1)).", call. = FALSE)
    return(FALSE)
  }
  if (anyDuplicated(t(as.matrix(perms)))) {
    warning("'exact = TRUE' ignored: the columns of 'perms' are not distinct, so they are not a complete ",
            "enumeration.", call. = FALSE)
    return(FALSE)
  }
  TRUE
}

## Permutation (or bootstrap) p-values. 'obs' holds k observed statistics and
## 'sims' the statistics from the permuted data sets (a k x B matrix, or a
## vector of length B when k = 1). Both are rounded to 'digits' decimals
## before they are compared, so numerical noise in statistics that are equal
## (an LRT of 0, the same F twice) does not decide the comparison. A
## p-value is (number of simulated >= observed + 1) / (number of simulated
## + 1), the observed data counting as one of the permutations, or without
## the +1 terms when 'exact' is TRUE (all permutations enumerated).
## Simulated statistics that are NA are left out (and a row with one keeps the
## +1 terms: the enumeration is then incomplete); an NA observed statistic,
## or no simulated statistic that is not NA, gives an NA p-value (never (0 + 1)/(0 + 1) = 1; outside review F05).
pm_perm_p <- function(obs, sims, exact = FALSE, digits = 6, rel_tol = NULL) {
  sims <- matrix(sims, nrow = length(obs))
  ok <- !is.na(sims)
  # ties: equal to 'digits'; or, for statistics from iterative refits (clmm), within a relative 'rel_tol'
  ge <- if (is.null(rel_tol)) round(sims, digits) >= round(obs, digits) else sims >= obs * (1 - rel_tol) - 1e-10
  ge[!ok] <- FALSE
  # a row with an NA statistic is no longer the complete enumeration: the +1 rule (pm_perm_complete())
  e <- !exact | rowSums(!ok) > 0
  p <- (rowSums(ge) + e) / (rowSums(ok) + e)
  p[is.na(obs) | rowSums(ok) == 0] <- NA
  p
}

## Statistics of mixed models refitted to permuted data ('sims', a row per test), those that equal the observed ones set
## to them. The optimiser stops at slightly different points: refits to the unpermuted data differed from the fit by up
## to 1.2e-4 of the statistic (or 1e-5 near 0), and rounding (pm_perm_p()) then took up to 14% of the equal
## statistics as smaller (p = 0.5 for 1 with the identity permutation; 420 fits of lmer, lme, glmer and semireg,
## 2026-12-29).
pm_perm_snap <- function(sims, obs) {
  o <- rep_len(as.vector(obs), length(sims))
  same <- which(abs(sims - o) <= pmax(1e-3 * abs(o), 1e-5))
  sims[same] <- o[same]
  sims
}

## |t| of the contrasts in the rows of rK for each refit in a permlist (a list
## of lists with $coef and $vcov): a k x B matrix. Only the variances are
## formed (rowSums((K V) * K), not the k x k K V K': 10 times faster at 50 means).
pm_perm_tstats <- function(refits, rK) {
  rK <- as.matrix(rK)
  matrix(vapply(refits, function(x) {
    v <- rowSums((rK %*% as.matrix(x$vcov)) * rK)
    abs(as.vector(rK %*% x$coef) / sqrt(v))
  }, numeric(nrow(rK))), nrow = nrow(rK))
}

## Number of refits that failed, as text for the notes under printed tables
## ("" when none failed).
pm_perm_failnote <- function(failures, what = "refits") {
  if (failures > 0) paste0(" (", failures, " ", what, " failed and were left out)") else ""
}

## Was a permlist given (predictmeans(), contrastmeans())? Old scripts pass
## "" or "NULL" for none.
pm_perm_given <- function(permlist) {
  if (is.null(permlist)) return(FALSE)
  if (is.character(permlist)) return(!all(permlist %in% c("NULL", "")))
  TRUE
}

## Number of permutations behind a permlist (refits, or a permutation object).
pm_perm_n <- function(permlist) {
  if (!is.null(permlist[["perm"]])) permlist[["perm"]]$nperm else length(permlist[[1]])
}

## Permutation object of permmodels(method = "freedman-lane"): what is needed
## to test any linear hypothesis later (pairs, contrasts) with the same
## permutations: the (weighted) design matrix X without aliased columns, the
## response z (offset removed, weighted), the random number state that
## regenerates the permutations, and names to check that a later call uses
## the same model.
pm_perm_fl_object <- function(X, z, nperm, exact, start, coef_names, idx = NULL) {
  structure(list(scheme = "freedman-lane", X = X, z = z, nperm = as.integer(nperm), exact = exact,
                 start = start, idx = idx, coef_names = coef_names),
            class = "pm_perm")
}

## Freedman-Lane p-values of the contrasts in the rows of L (columns: the
## model's non-aliased coefficients), one test per row: the model with that
## contrast set to 0 (X N, N a basis of the null space of the row) gives
## fitted values and residuals; the residuals are permuted, added back, and
## |t| of the row is computed again by least squares. The statistic is the
## t value of the fitted model (as predictmeans() shows it), so the
## p-value tests that comparison alone, whatever the other means are.
## keep_T = TRUE: also attr(p, "T"), the permuted |t| of each row from its own
## reduced model (k x B, rounded to 6 digits; NA where a statistic was not
## available), so that the limits of each row (pm_perm_crit()) go with its p.
## A row with fewer valid statistics than permutations keeps e = 1.
pm_perm_fl_t <- function(perm, L, model = NULL, ncore = 1, keep_T = FALSE) {
  if (identical(perm$scheme, "freedman-lane-refit")) return(pm_perm_fl_refit_t(perm, L, model, ncore))
  L <- pm_perm_L(perm, L, model)
  if (isTRUE(perm$robust)) return(pm_perm_fl_t_robust(perm, L, keep_T))
  X <- perm$X
  z <- perm$z
  n <- nrow(X)
  qrX <- qr(X)
  df_res <- n - qrX$rank
  XtXi <- pm_xtx_inv(qrX)
  se1 <- sqrt(rowSums((L %*% XtXi) * L))
  abs_t <- function(j, Y) {
    B <- qr.coef(qrX, Y)
    s <- sqrt(colSums(qr.resid(qrX, Y)^2) / df_res)
    abs(as.vector(L[j, , drop = FALSE] %*% B)) / (se1[j] * s)
  }
  k <- nrow(L)
  red <- lapply(seq_len(k), function(j) {
    q <- qr(t(L[j, , drop = FALSE]))
    N <- qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE]
    f0 <- if (ncol(N)) qr.fitted(qr(X %*% N), z) else rep(0, n)
    list(f0 = f0, e0 = z - f0, obs = round(abs_t(j, matrix(z)), 6))
  })
  count <- valid <- numeric(k)
  Tl <- list()
  perms <- pm_perm_source(n, perms = perm$idx, state = perm$start)
  chunk <- max(1L, min(perm$nperm, floor(2e6 / n)))
  done <- 0L
  while (done < perm$nperm) {
    m <- min(chunk, perm$nperm - done)
    idx <- perms(m)
    if (keep_T) Tc <- matrix(NA_real_, k, m)
    for (j in seq_len(k)) {
      tj <- round(abs_t(j, red[[j]]$f0 + matrix(red[[j]]$e0[idx], n)), 6)
      ok <- !is.na(tj)
      count[j] <- count[j] + sum(tj[ok] >= red[[j]]$obs)
      valid[j] <- valid[j] + sum(ok)
      if (keep_T) Tc[j, ] <- tj
    }
    if (keep_T) Tl[[length(Tl) + 1]] <- Tc
    done <- done + m
  }
  e <- !perm$exact | valid < perm$nperm
  p <- (count + e) / (valid + e)
  p[se1 == 0 | !is.finite(se1)] <- NA
  if (keep_T) attr(p, "T") <- do.call(cbind, Tl)
  p
}

## The rows of L (columns: the model's non-aliased coefficients) for the columns of perm$X, after checking that they
## belong to the model of the permutations. gam: through the map of pm_fl_design.gam(); a row that uses the penalised
## part of a smooth is a prediction, with no reduced model to permute.
pm_perm_L <- function(perm, L, model = NULL) {
  L <- matrix(as.numeric(as.matrix(L)), ncol = ncol(as.matrix(L)))
  if (ncol(L) != length(perm$coef_names) ||
      (!is.null(model) && !identical(pm_perm_coef_names(model), perm$coef_names))) {
    stop("'permlist' was made for a different model.", call. = FALSE)
  }
  map <- perm$map
  if (is.null(map)) return(L)
  small <- function(D) all(abs(D) <= 1e-8 * pmax(1, max(abs(L))))
  L0 <- L %*% map$U0
  Lk <- L0[, map$ok, drop = FALSE]
  if (!small(L %*% map$Up) || !small(L0 - Lk %*% map$M)) {
    stop("these comparisons involve the smooth terms of the gam fit (e.g. s(x, by = A)), for which there is no ",
         "permutation test: leave 'permlist' out.", call. = FALSE)
  }
  Lk
}

## Names of the non-aliased fixed-effect coefficients of a model.
pm_perm_coef_names <- function(model) {
  b <- pm_fixef(model)
  names(b)[!is.na(b)]
}

## With a permlist, permutation p-values compare the observed t statistics
## with those of the refits, which use the unadjusted covariance; the
## observed ones must use it too, so the Kenward-Roger adjustment
## (vcov_adjust) is not used. Returns the vcov_adjust to use.
pm_perm_vcov_adjust <- function(model, permlist, vcov_adjust, vcov_adjust_default) {
  if (!pm_perm_given(permlist) || !isTRUE(vcov_adjust)) return(vcov_adjust)
  if (!vcov_adjust_default && inherits(model, "lmerMod")) {
    warning("'vcov_adjust = TRUE' is not used with 'permlist': permutation p-values compare t statistics ",
            "from the unadjusted covariance, as the refits do.", call. = FALSE)
  }
  FALSE
}

## method = "auto" in permmodels(): the more robust scheme for the model
## class, from the simulation studies (dev/permutation-plan.md, section 7;
## dev/sim-study/). Freedman-Lane for every class: lm/aov (Freedman-Lane
## study: raw permutation liberal with covariates with extreme values),
## lmer/lme/gls (V fixed; study 1b), glm/glmer/glmmTMB (working scale; study
## 1b; raw permutation of a GLM response tests only the global null, and is
## not available for GLMMs).
pm_perm_auto_method <- function(model) {
  if (inherits(model, "clmm")) return("raw")                    # (clmm: whole clusters, R/perm-clmm.R)
  has <- function(k) !is.null(utils::getS3method("pm_fl_design", k, optional = TRUE,
                                                 envir = asNamespace("predictmeans")))
  # (is(): an lmerMod class of another package, or semireg()'s semerMod)
  fl <- vapply(if (isS4(model)) methods::is(model) else class(model), has, NA)
  # (aov with Error() and semireg fits have their own messages and routes)
  if (!any(fl) && !inherits(model, c("semireg", "aovlist"))) {
    stop("permmodels() handles lm, aov, glm, gls, lme, mmrm, lmer, glmer, glmmTMB, gam, semireg and clmm models, not ",
         class(model)[1], " models.", call. = FALSE)
  }
  "freedman-lane"
}

## ---- Multiplicity: Westfall-Young max-|t| -------------------------------------
## adj values that use the joint permutation distribution of a family's
## |t| statistics when a permlist is given: "tukey" and "mvt" give the
## single-step max-|t| (the permutation version of Tukey's and of the
## multivariate t adjustment), "westfall" the step-down max-|t| of Westfall
## and Young (1993), which is uniformly more powerful.
pm_perm_maxt_methods <- c("tukey", "mvt", "westfall")

## Adjusted p-values from the observed |t| of a family ('obs', length k) and
## their permuted values ('T', k x B, the same permutations for all rows).
## Single step: p_j = (#{b: max_i T[i, b] >= obs_j} + 1) / (B + 1), without
## the +1 terms when 'exact' (the complete enumeration, identity included;
## kept when a permutation had to be left out). Step down:
## the hypotheses in decreasing order of |t|, each compared with the maximum
## over itself and those after it, then made monotone (Westfall and Young
## 1993, algorithm 2.8). Statistics are rounded as in pm_perm_p();
## permutations with an NA statistic are left out. 'p_raw' (the unadjusted
## permutation p-values) is a floor: with V fixed they come from one reduced
## model per comparison and the joint distribution from one for the family,
## and an adjusted p-value is never below its unadjusted one.
pm_perm_maxT <- function(obs, T, stepdown = FALSE, digits = 6, p_raw = NULL, exact = FALSE) {
  T <- round(matrix(T, nrow = length(obs)), digits)
  obs <- round(obs, digits)
  out <- rep(NA_real_, length(obs))
  ok <- !is.na(obs)
  if (!any(ok)) return(out)
  full <- colSums(is.na(T[ok, , drop = FALSE])) == 0
  e <- !exact || !all(full)               # (a permutation left out: not the complete enumeration)
  T <- T[ok, full, drop = FALSE]
  o <- obs[ok]
  B <- ncol(T)
  if (!B) return(out)                     # (no draw with every statistic: no p-value, not 1; outside review F05)
  floor_raw <- function(x) if (is.null(p_raw)) x else pmax(x, p_raw)
  if (!stepdown) {
    mx <- if (B) apply(T, 2, max) else numeric(0)
    out[ok] <- (vapply(o, function(v) sum(mx >= v), numeric(1)) + e) / (B + e)
    return(floor_raw(out))
  }
  ord <- order(o, decreasing = TRUE)
  cm <- T[ord, , drop = FALSE]            # cm[s, b] = max over the hypotheses s, s + 1, ...
  if (nrow(cm) > 1) for (r in (nrow(cm) - 1):1) cm[r, ] <- pmax(cm[r, ], cm[r + 1, ])
  q <- cummax((rowSums(cm >= o[ord]) + e) / (B + e))
  res <- numeric(length(o))
  res[ord] <- q
  out[ok] <- res
  floor_raw(out)
}

## Permutation p-values of the contrasts in the rows of L (a family: the pairs
## of predictmeans() or the rows of a contrast matrix) from a permlist, and,
## with joint = TRUE, the joint permutation distribution of their |t|
## (obs: observed |t|; T: k x B) for pm_perm_maxT().
##   refits (method = "raw", bootmodels()): |t| of each refit; 'obs' is the
##     observed |t| as predictmeans() computes it;
##   Freedman-Lane with refits: one reduced model for the family;
##   Freedman-Lane, V fixed: p-values from one reduced model per row; the
##     joint distribution from one reduced model for the family.
## wald = TRUE: also the joint Wald F of the refits (contrastmeans(joint =
## TRUE)); the Freedman-Lane schemes give it at no extra cost.
pm_perm_family <- function(permlist, L, model, obs, ncore = 1, joint = FALSE, wald = FALSE) {
  perm <- permlist[["perm"]]
  model <- pm_mm_unadjusted(model)                 # (mmrm: the covariance of the refits)
  if (is.null(perm)) {
    refits <- permlist[[1]]
    Tm <- pm_perm_tstats(refits, L)
    ex <- isTRUE(attr(permlist, "exact"))       # (permmodels(exact = TRUE), refits all succeeded)
    out <- list(p = pm_perm_p(obs, Tm, ex), obs = obs, T = Tm, exact = ex)
    if (wald) {
      Lr <- pm_indep_rows(L)
      mp <- pm_model_parm(model, df = 0)
      out$Fobs <- pm_waldF(Lr, mp$coef, mp$vcov)
      out$F <- vapply(refits, function(x) pm_waldF(Lr, x$coef, x$vcov), numeric(1))
    }
    return(out)
  }
  if (identical(perm$scheme, "freedman-lane-refit")) {
    J <- pm_perm_fl_refit_t(perm, L, model, ncore, joint = TRUE)
    ex <- pm_perm_complete(perm$exact, J$failures)
    return(c(list(p = pm_perm_p(J$obs, J$T, ex), exact = ex), J[c("obs", "T", "Fobs", "F")]))
  }
  p <- pm_perm_fl_t(perm, L, model, keep_T = joint)
  if (!joint) return(list(p = p))
  J <- pm_perm_fl_T(perm, L, model)
  # Tp: each row's permuted |t| from its own reduced model, as its p-value (its limits; bonferroni, sidak); T: the
  # joint distribution (max-|t| p-values and simultaneous limits)
  c(list(p = as.vector(p), exact = perm$exact, Tp = attr(p, "T")), J)
}

## Rows of L without those that are linear combinations of others.
pm_indep_rows <- function(L) {
  r <- qr(t(L))
  L[r$pivot[seq_len(r$rank)], , drop = FALSE]
}

## The Wald quadratic form (L b)' (L V L')^-1 (L b), the one place it is
## computed (anova, F tests, Kenward-Roger, permutations). L with independent
## rows; V the covariance of b (dense or Matrix). 'Lb' if already computed.
pm_wald_quad <- function(L, b, V, Lb = L %*% b) {
  L <- as.matrix(L)
  S <- L %*% tcrossprod(as.matrix(V), L)
  r <- qr(S, tol = 1e-8)$rank                      # (q x q: cheap; solve() alone can pass a numerically singular S)
  if (r < nrow(L)) {
    stop("the joint test of these ", nrow(L), " contrasts needs their covariance to have rank ", nrow(L), ", but it ",
         "has rank ", r, ": e.g. a cluster-robust covariance (vcov = ~ cluster) with too few clusters (at most ",
         "clusters - 1 contrasts). Test fewer contrasts or use the model's covariance.", call. = FALSE)
  }
  as.numeric(crossprod(Lb, solve(S, Lb)))
}

## Wald F of L b = 0 (L with independent rows), covariance V.
pm_waldF <- function(L, b, V) pm_wald_quad(L, b, V) / nrow(L)

## Freedman-Lane, V fixed: the joint permutation distribution of the |t| of
## all rows of L, from the reduced model with all of them zero.
pm_perm_fl_T <- function(perm, L, model = NULL) {
  X <- perm$X
  z <- perm$z
  L <- pm_perm_L(perm, L, model)
  if (isTRUE(perm$robust)) return(pm_perm_fl_T_robust(perm, L))
  n <- nrow(X)
  qrX <- qr(X)
  df_res <- n - qrX$rank
  se1 <- sqrt(rowSums((L %*% pm_xtx_inv(qrX)) * L))
  abs_t <- function(Y) {
    s <- sqrt(colSums(qr.resid(qrX, Y)^2) / df_res)
    abs(L %*% qr.coef(qrX, Y)) / outer(se1, s)
  }
  q <- qr(t(L))
  N <- qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE]
  qrN <- if (ncol(N)) qr(X %*% N) else NULL
  f0 <- if (ncol(N)) qr.fitted(qrN, z) else rep(0, n)
  e0 <- z - f0
  # joint F of all rows: (RSS of the reduced model - RSS) / rank over RSS / df
  Fstat <- function(Y) {
    rss <- colSums(qr.resid(qrX, Y)^2)
    rss0 <- if (is.null(qrN)) colSums(Y^2) else colSums(qr.resid(qrN, Y)^2)
    ((rss0 - rss) / q$rank) / (rss / df_res)
  }
  perms <- pm_perm_source(n, perms = perm$idx, state = perm$start)
  chunk <- max(1L, min(perm$nperm, floor(2e6 / n)))
  done <- 0L
  Tl <- Fl <- list()
  while (done < perm$nperm) {
    m <- min(chunk, perm$nperm - done)
    Y <- f0 + matrix(e0[perms(m)], n)
    Tl[[length(Tl) + 1]] <- abs_t(Y)
    Fl[[length(Fl) + 1]] <- Fstat(Y)
    done <- done + m
  }
  list(obs = as.vector(abs_t(matrix(z))), T = do.call(cbind, Tl), Fobs = Fstat(matrix(z)), F = unlist(Fl))
}

## ---- Confidence intervals ------------------------------------------------------
## Permutation-t critical values: a contrast's interval is estimate +- c * SE,
## with c the critical value of its permutation test at level alpha, so the
## interval holds the values the test would not reject if the permutation
## distribution of |t| does not depend on them (as with a pivot; the same
## permutations, no new refits). A p-value (b + e)/(B + e) (e = 1, or 0 when
## 'exact') is <= alpha exactly when |t| exceeds the k-th largest permuted
## |t|, k = floor(alpha (B + e)) + 1 - e: floor(alpha (B + 1)) for sampled
## permutations, floor(alpha B) + 1 for the complete enumeration (Inf when B
## is too small). The statistics are rounded to 'digits' as for the p-values
## and c is that value plus half a rounding unit, so that the limits exclude
## 0 exactly when p <= alpha, ties included (the identity permutation of a
## complete enumeration ties with the observed |t|). 'family' (one label per
## row; NA for none): rows in a family share the critical value of the
## largest |t| of the family (simultaneous intervals, a permutation version
## of Tukey's), as pm_perm_maxT() tests. A row (or family) with an NA
## statistic keeps e = 1, as pm_perm_p() and pm_perm_maxT() do.
pm_perm_crit <- function(T, alpha, family = NULL, exact = FALSE, digits = 6) {
  T <- round(as.matrix(T), digits)
  kth <- function(x) {
    e <- !exact || anyNA(x)
    x <- sort(x[!is.na(x)], decreasing = TRUE)
    k <- floor(alpha * (length(x) + e)) + 1 - e
    if (k >= 1 && k <= length(x)) x[k] + 0.5 * 10^-digits else Inf
  }
  out <- apply(T, 1, kth)
  if (!is.null(family)) {
    for (f in unique(stats::na.omit(family))) {
      rows <- which(family == f)
      out[rows] <- kth(apply(T[rows, , drop = FALSE], 2, max))
    }
  }
  out
}

## Printing a permutation object (the 'perm' component of permmodels()):
## what it holds, not the random number state.
## The result of permmodels() and bootmodels(): the tables (COEFFICENTS,
## ANOVA) and what printing them says ('notes': the title of the coefficient
## table and a note under each table). Before 2.0 they were printed during the
## call (prt = TRUE); now print() shows them.
## The result of permmodels() and bootmodels(), for every scheme. With
## 'nperm' the notes also give the smallest p-value the permutations can give
## (1/(nperm + 1), or 1/nperm when 'exact'), so that a permutation p-value at
## that floor next to a model p-value near 0 is read as "as small as it can
## be", not as disagreement. 'model': an lmer fit, for the advice when it stopped short of its optimum.
pm_permmodels_result <- function(out, coef_note, anova_note, coef_title = "Coefficients of (fixed) effects:",
                                 nperm = NULL, exact = FALSE, failures = 0, model = NULL) {
  floor_note <- if (!is.null(nperm) && nperm > 0) {
    pmin <- if (isTRUE(exact)) 1/nperm else 1/(nperm + 1)
    paste0(" The smallest attainable p-value is ", if (isTRUE(exact)) paste0("1/", nperm) else paste0("1/(", nperm, " + 1)"),
           " = ", format(signif(pmin, 3), scientific = FALSE), ".")
  }
  if (inherits(model, "mmrm") && !identical(model$vcov, "Asymptotic")) {
    floor_note <- paste0(floor_note, " SEs and statistics: the model-based covariance, as in the refits, not the fit's ",
                         model$vcov, " one.")
  }
  if (!is.null(coef_note)) coef_note <- paste0(coef_note, floor_note)
  if (!is.null(anova_note)) anova_note <- paste0(anova_note, floor_note)
  out$notes <- list(coef_title = coef_title, coef = coef_note, anova = anova_note)
  class(out) <- c("pm_permmodels", "list")
  if (failures > 0) attr(out, "failures") <- failures
  if (isTRUE(exact)) attr(out, "exact") <- TRUE    # (the refits are the complete enumeration: pm_perm_family())
  pm_add_advice(out, pm_perm_advice(out, nperm, exact, failures), pm_short_advice(pm_fit_short(model)))
}

## The tables of permmodels() for printing: model p-values below 1e-4 (rounded
## to 0 in the stored tables) shown as "<1e-04"; the stored tables keep
## numbers. Columns: those whose name starts with "Pr(" or "p.value"
## (the permutation and bootstrap p-value columns are at least 1/(nperm + 1)).
pm_perm_print_table <- function(tab, raw = NULL, digits = NULL) {
  if (!is.data.frame(tab) && !is.matrix(tab)) return(tab)
  out <- as.data.frame(tab, check.names = FALSE, stringsAsFactors = FALSE)
  pcols <- grep("^Pr\\(|^p\\.value", colnames(out))
  for (j in pcols) {
    v <- suppressWarnings(as.numeric(as.character(out[[j]])))
    small <- !is.na(v) & v < 1e-4
    if (any(small)) {
      s <- as.character(out[[j]])
      s[small] <- "<1e-04"
      s[is.na(v)] <- ""
      s[!is.na(v) & !small] <- format(v[!is.na(v) & !small], scientific = FALSE, drop0trailing = TRUE)
      out[[j]] <- s
    }
  }
  # empty cells (the Residuals row, the intercept's permutation p) print blank
  na <- vapply(out, function(v) is.numeric(v) && anyNA(v), logical(1))
  out[na] <- lapply(out[na], function(v) ifelse(is.na(v), "", format(v, digits = digits)))
  out
}

#' @exportS3Method print pm_permmodels
print.pm_permmodels <- function(x, digits = getOption("predictmeans.digits", 4), ...) {
  op <- options(scipen = 6)
  on.exit(options(op), add = TRUE)
  n <- x$notes
  if (!is.null(x$COEFFICENTS)) {
    cat("\n", n$coef_title, "\n", sep = "")
    print(pm_perm_print_table(x$COEFFICENTS, digits = digits), digits = digits)
    if (!is.null(n$coef)) cat("\n", n$coef, "\n", sep = "")
  }
  cat("\nANOVA:\n")
  if (!is.null(attr(x$ANOVA, "heading"))) cat(attr(x$ANOVA, "heading"), "\n", sep = "")
  print(pm_perm_print_table(x$ANOVA, digits = digits), digits = digits)
  cat("\n", n$anova, "\n", sep = "")
  pm_print_advice(x)
  cat("\n")
  invisible(x)
}

#' @exportS3Method print pm_perm
print.pm_perm <- function(x, ...) {
  scheme <- c("freedman-lane" = "Freedman-Lane", "freedman-lane-refit" = "Freedman-Lane with refits")[x$scheme]
  if (is.na(scheme)) scheme <- x$scheme
  cat("Permutation object: ", scheme, if (isTRUE(x$robust)) " (robust HC3 statistics)", ", ", x$nperm,
      if (isTRUE(x$flip)) " sign flips (wild bootstrap)" else " permutations", if (!is.null(x$idx)) " (given)",
      ", ", length(x$coef_names), " coefficients.\n", sep = "")
  cat("Give the whole result of permmodels() to predictmeans() or contrastmeans() as 'permlist'.\n")
  invisible(x)
}
