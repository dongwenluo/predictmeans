## Native adapter for dwreml fits: gaussian mixed models with any variance structure (AR1 x AR1 fields, us(), corgh(),
## factor analytic, dsum() over sites, relationship matrices), written as in ASReml-R (dev/review-dwreml.md).
##
## Everything comes from evaluations of the fit by dwreml at given variance parameters (pm_dw_eval()), so nothing here
## depends on which structure was fitted:
##  * Omega = Sigma^-1 of the observed data: one more random term with a level per row and a known variance g; its
##    block of the coefficient matrix C of the mixed model equations, less I/g, with the other random effects and the
##    missing plots absorbed (pm_dw_omega()). Only sparse solves, no n x n matrix.
##  * Coefficients and covariance: generalised least squares with Omega on R's own model.matrix() of the fixed formula,
##    so no coefficient name of dwreml is read. Checked on every fit against dwreml's own equations (pm_dw_own()).
##  * SEs and df: first-order Kenward-Roger, the rule for gls and lme fits (R/satt-nlme.R; = SAS DDFM=KR(FIRSTORDER)),
##    with V_i = (d Omega / d theta_i) X by differences and the observed information from differences of dwreml's score.
## Never read: vcov(fit), Cinv (a triangle, or only part of the inverse with 0 for the rest) and CinvFull (repeated
## calls crash R). dwreml ignores weights, offsets and families without a word: such fits stop (pm_dw_check()).
## dwreml is not on CRAN: it is found by name, and is not in Suggests.

pm_dw_fun <- function(name) getExportedValue("dwreml", name)
pm_dw_has <- function(f) !is.null(f) && length(all.vars(f)) > 0

## Where the call's objects live: dwreml keeps the environment of the random and residual formulas, not of the fixed.
pm_dw_env <- function(m) {
  for (k in c("random", "residual")) {
    e <- if (!is.null(m$call[[k]])) environment(m$formulae[[k]])
    if (is.environment(e)) return(e)
  }
  globalenv()
}

## Was sigma2 estimated (the last row of the average information)? With dispersion = s, or a residual variance among the
## parameters (idv(units), dsum()), it was not, and dwreml's equations hold the variances themselves: the covariance is
## the inverse of C times pm_dw_s2().
pm_dw_has_s2 <- function(m) !is.null(m$ai) && nrow(m$ai) > length(m$vparameters)
pm_dw_s2 <- function(m) if (pm_dw_has_s2(m)) m$sigma2 else 1
## Was sigma2 given (dispersion = s)?
pm_dw_known_s2 <- function(m) isTRUE(is.finite(attr(m$mf, "family")$dispersion))

## Did the fixed formula have an offset()? "yes" or "no". The fit's own formula has lost it: only the call tells. When
## the call names a formula ('fo'): "missing" if it is not found, "other" if its terms are not those of the fit (an
## offset is no term; another response is allowed: a loop over traits). A formula redefined since with the same terms,
## but without its offset, cannot be told from the one fitted (dev/review-dwreml.md).
pm_dw_offset <- function(m) {
  f <- m$call$fixed
  if (!(is.call(f) && identical(f[[1]], as.name("~")))) {
    f <- tryCatch(eval(f, pm_dw_env(m)), error = function(e) NULL)
    if (!inherits(f, "formula")) return("missing")
    rhs <- function(f) {
      f <- stats::terms(stats::as.formula(call("~", f[[length(f)]])))
      lapply(strsplit(attr(f, "term.labels"), ":", fixed = TRUE), sort)
    }
    a <- tryCatch(rhs(f), error = function(e) NULL)
    if (is.null(a) || !setequal(a, rhs(m$formulae$fixed))) return("other")
  }
  if (sum(all.names(f) == "offset") > sum(all.names(f, functions = FALSE) == "offset")) "yes" else "no"
}

## Fits whose means would be those of another model stop here.
pm_dw_check <- function(m) {
  pm_need("dwreml", "'dwreml' models")
  lhs <- m$formulae$fixed[[2]]
  if (is.call(lhs) && identical(lhs[[1]], quote(cbind))) {
    pm_adapter_stop("predictmeans takes dwreml fits of one response: stack the responses in one column, sorted by trait ",
                    "within plot, and fit y ~ trait, random = ~ us(trait):Geno, residual = ~ id(plot):us(trait). The ",
                    "means, tests and plots are then given by trait.")
  }
  off <- pm_dw_offset(m)
  if (off %in% c("missing", "other")) {
    pm_adapter_stop("The fixed formula of the dwreml call, '", paste(deparse(m$call$fixed), collapse = " "), "', is ",
                    if (off == "missing") "not found" else "now another formula than the one fitted",
                    ", so an offset() in it (dwreml ignores offsets) cannot be ruled out. Write the formula in the call, or fit with ",
                    "do.call(dwreml, list(fixed = formula, ...)), in a loop too.")
  }
  if (off == "yes") {
    pm_adapter_stop("dwreml ignores offset() in the fixed formula: the fit is the model without it. Subtract the ",
                    "offset from the response and refit.")
  }
  # (the weights column, the family and a given sigma2 are attributes of the fit's data)
  w <- attr(m$mf, "Weights.col")
  if (length(w) && !is.na(w)) {
    w <- m$mf[[w]]
    if (!is.numeric(w) || anyNA(w) || diff(range(w)) > 1e-8 * max(abs(w))) {
      pm_adapter_stop("dwreml ignores 'weights': the fit is the unweighted model. Use nlme::lme() or lme4::lmer() for ",
                      "weights, or a residual variance per group (residual = ~ dsum(~ id(units) | group)).")
    }
  }
  f <- attr(m$mf, "family")
  if (!identical(f$family, "gaussian") || !identical(f$link, "identity")) {
    pm_adapter_stop("dwreml ignores 'family': the fit is a gaussian model. Use lme4::glmer() or glmmTMB() for other ",
                    "families.")
  }
  if ("pmrow" %in% names(m$mf)) {
    pm_adapter_stop("The dwreml fit has a variable called 'pmrow', a name predictmeans uses: rename it and refit.")
  }
  if (!isTRUE(m$converge[[1]] == 1)) {
    pm_adapter_stop("The likelihood of the dwreml fit had not converged: refit with more iterations (fit <- ",
                    "update(fit), or dwreml.options(maxit = 50)).")
  }
  invisible(TRUE)
}

## ---- Data and fixed terms ----

## The fixed formula in R's own terms: lin(x) is x, pol(x, k) spans poly(x, k), at(f) is f; a factor in lin() or pol()
## gets a column of its level numbers, "<name>.lin". (That they span the same space is checked in pm_dw_own().)
## Returns list(formula, data); other dwreml functions stop.
pm_dw_formula <- function(m, d) {
  env <- pm_dw_env(m)
  score <- function(v) {
    if (is.numeric(d[[v]])) return(as.name(v))
    nm <- paste0(v, ".lin")
    if (is.null(d[[nm]])) d[[nm]] <<- as.integer(d[[v]])
    as.name(nm)
  }
  walk <- function(e) {
    if (!is.call(e)) return(e)
    fn <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    v <- if (length(e) > 1 && is.name(e[[2]])) as.character(e[[2]]) else ""
    if (v %in% names(d)) {
      if (fn == "lin" && length(e) == 2) return(score(v))
      if (fn == "pol" && length(e) == 3) return(call("poly", score(v), abs(eval(e[[3]], env))))
      if (fn == "at" && length(e) == 2) return(as.name(v))
    }
    as.call(c(e[[1]], lapply(as.list(e)[-1], walk)))
  }
  f <- m$formulae$fixed
  sp <- attr(f, "specials")
  attributes(f) <- NULL
  rhs <- walk(f[[3]])
  bad <- intersect(names(sp)[lengths(sp) > 0], all.names(rhs))
  if (length(bad)) {
    pm_adapter_stop("predictmeans cannot rebuild the fixed term ", bad[1], "() of the dwreml fit; write it with R's ",
                    "own functions (I(), poly(), splines) or as a column of the data.")
  }
  list(formula = stats::as.formula(call("~", f[[2]], rhs), env = env), data = d)
}

## The rows of data 's' that the call's subset keeps, and those the fit used (without missing plots). dwreml keeps no
## row names, so only the order of the rows ties them to the fit; pm_check_refit_data() then compares the values.
pm_dw_subset <- function(s, m) {
  if (is.null(m$call$subset)) return(seq_len(nrow(s)))
  keep <- eval(m$call$subset, s, pm_dw_env(m))
  if (is.logical(keep)) which(keep) else seq_len(nrow(s))[keep]
}
pm_dw_used_rows <- function(s, m) {
  s <- s[pm_dw_subset(s, m), , drop = FALSE]
  s[stats::complete.cases(s[intersect(names(s), names(pm_dw_base(m)$rows))]), , drop = FALSE]
}

## The same values in two columns, missing ones included
pm_dw_same <- function(x, y) {
  if (!(is.numeric(x) && is.numeric(y))) return(identical(as.character(x), as.character(y)))
  ok <- !is.na(y)
  identical(!is.na(x), ok) && pm_same_cols(as.matrix(x[ok]), as.matrix(y[ok]))
}

## The data of the call (list(data, rows): all its rows, and those the fit kept, d), or NULL when it is not found or a
## column it shares with the fit has other values. 'need': variables the fit does not keep.
pm_dw_source <- function(m, d, need) {
  s <- tryCatch(as.data.frame(eval(m$call$data, pm_dw_env(m))), error = function(e) NULL)
  rows <- if (!is.null(s)) tryCatch(pm_dw_subset(s, m), error = function(e) NULL)
  both <- intersect(names(s), names(d))
  if (is.null(rows) || !length(both)) return(NULL)
  # rows na.method() left out: none, or for a missing covariate or factor, a missing response, or either
  all <- c(both, intersect(need, names(s)))
  y <- intersect(all.vars(m$formulae$fixed[[2]]), all)
  for (v in list(NULL, setdiff(all, y), y, all)) {
    r <- if (length(v)) rows[stats::complete.cases(s[rows, v, drop = FALSE])] else rows
    if (length(r) == nrow(d) && all(vapply(both, function(v) pm_dw_same(s[[v]][r], d[[v]]), NA))) {
      return(list(data = s, rows = r))
    }
  }
  NULL
}

## The terms of formula f with the values that belong to all rows of the data ('predvars': the knots of ns(x, 3), the
## centre of scale(x)). dwreml makes the columns of such a term from every row of the call's data, as R does, also from
## rows that subset or na.method() leave out, and keeps the columns, not always x. They are made here from the rows of
## the fit or, when that does not give the columns it kept, from the call's data. (poly(x, 2) and ns(x, 3) are the same
## after a shift or rescaling of x, which so cannot be seen.) Returns list(terms, rows: d with the variables it lacked,
## full and keep: all rows and those of the fit, when the fit left some out).
pm_dw_terms <- function(m, d, f) {
  tt <- stats::terms(f)
  vars <- as.list(attr(tt, "variables"))[-1]
  need <- setdiff(all.vars(f), c(names(d), "pi"))
  own <- as.list(attr(stats::terms(m$formulae$fixed), "variables"))[-1]      # (not those pm_dw_formula() wrote)
  made <- which(vapply(vars, function(e) is.call(e) && any(vapply(own, identical, NA, e)), NA))
  try_on <- function(s, rows) {
    pred <- attr(tt, "variables")
    for (i in which(vapply(vars, is.call, NA))) {
      # (the columns pm_dw_formula() adds are only in d; a constant, k of ns(x, k), is in neither)
      added <- any(setdiff(all.vars(vars[[i]]), names(s)) %in% names(d))
      z <- tryCatch(eval(vars[[i]], if (added) d else s, environment(f)), error = function(e) NULL)
      if (is.null(z)) return(NULL)
      if (i %in% made) {
        cols <- if (is.matrix(z)) lapply(seq_len(ncol(z)), function(j) z[rows, j]) else list(z[rows])
        if (!all(vapply(cols, function(x) any(vapply(d, function(k) pm_dw_same(x, k), NA)), NA))) return(NULL)
      }
      pred[[i + 1]] <- stats::makepredictcall(z, vars[[i]])
    }
    structure(tt, predvars = pred)
  }
  out <- if (!length(need)) try_on(d, seq_len(nrow(d)))
  if (!is.null(out)) return(list(terms = out, rows = d))
  s <- pm_dw_source(m, d, need)
  if (!is.null(s)) out <- try_on(s$data, s$rows)
  if (is.null(out)) {
    lost <- if (length(need)) need else unique(unlist(lapply(vars[made], all.vars)))
    pm_adapter_stop("The dwreml fit does not keep ", paste0("'", lost, "'", collapse = ", "), " of every row (used ",
                    "inside a function in its fixed formula), and its data were not found as they were when it was ",
                    "fitted. Keep the data frame unchanged, or make the term a column of the data and refit.")
  }
  need <- intersect(need, names(s$data))
  d[need] <- s$data[s$rows, need]
  c(list(terms = out, rows = d), if (nrow(s$data) > nrow(d)) list(full = s$data, keep = s$rows))
}

## What was computed for the last four fits (an environment each): 'base' (pm_dw_base()), 'parts' (pm_dw_parts()) and
## the Kenward-Roger parts by information (pm_dw_kr()); small, no matrix with a row per plot and variance parameter.
pm_dw_cache <- new.env(parent = emptyenv())
pm_dw_entry <- function(m) {
  key <- list(m$mf, m$formulae$fixed, m$call, m$vparameters, m$sigma2, m$coefficients$fixed, m$converge,
              getOption("contrasts"))
  for (e in pm_dw_cache$fits) if (identical(e$key, key)) return(e)
  e <- new.env(parent = emptyenv())
  e$key <- key
  pm_dw_cache$fits <- c(list(e), utils::head(pm_dw_cache$fits, 3))
  e
}

## Terms, observed rows and design of the fixed effects; 'rows' (the fit's data with the variables it lacked), and
## 'full' and 'keep' for the evaluations when the columns of a term belong to more rows (pm_dw_terms()).
pm_dw_base <- function(m) {
  store <- pm_dw_entry(m)
  if (!is.null(store$base)) return(store$base)
  pm_dw_check(m)
  d <- as.data.frame(m$mf)
  ff <- pm_dw_formula(m, d)
  d <- ff$data
  src <- pm_dw_terms(m, d, ff$formula)
  d <- src$rows
  y <- eval(ff$formula[[2]], d, environment(ff$formula))
  obs <- which(!is.na(y))
  # (a level without data goes, as in lmer(): it has no mean)
  own <- setdiff(c("units", "mv"), all.vars(ff$formula))                 # (columns dwreml adds)
  dat <- droplevels(d[obs, setdiff(names(d), own), drop = FALSE])
  frame <- stats::model.frame(src$terms, dat, na.action = stats::na.pass)
  if (anyNA(frame)) {
    pm_adapter_stop("The fixed terms of the dwreml fit have missing values in ",
                    paste0("'", names(frame)[vapply(frame, anyNA, NA)], "'", collapse = ", "), " (na.method(x = ",
                    "\"include\") takes them as 0): refit without those rows.")
  }
  tt <- attr(frame, "terms")
  store$base <- list(terms = tt, data = dat, frame = frame, y = as.numeric(y[obs]), obs = obs,
                     nmiss = length(y) - length(obs), X = stats::model.matrix(stats::delete.response(tt), frame),
                     rows = d, full = src$full, keep = src$keep)
  store$base
}

## ---- Evaluations of the fit ----

## The fit with the data its evaluations need (pm_dw_base()): 'pm_keep' are the rows of the fit in it, when not all
pm_dw_ready <- function(m, base) {
  m$mf <- if (is.null(base$keep)) base$rows else base$full
  m$pm_keep <- base$keep
  m
}

## One evaluation at the parameters held in m. type "C": coefficient matrix and right-hand side, nothing re-estimated;
## "score": the REML score (one iteration reports it after its step, so the step is made negligible). row_term: the
## G.param entry of the extra term 'pmrow'; start: the starting values only (to get that entry).
pm_dw_eval <- function(m, type = c("C", "score"), row_term = NULL, fixed = m$formulae$fixed, start = FALSE) {
  type <- match.arg(type)
  force(m)                                                      # (a fit made in the call runs with its own options)
  opt <- pm_dw_fun("dwreml.options")
  op <- opt()
  none <- stats::as.formula("Cij(TRUE) ~ -1 + NULL")
  set <- list(maxit = 1, trace = FALSE, vcoeff = TRUE, full_rank_X = TRUE, Cinv = none, CinvFull = none)
  set <- c(set, if (type == "C") list(fixgammas = TRUE, snp = TRUE) else list(step.size = 1e-10))
  on.exit(do.call(opt, op[c(names(set), "mumps")]))
  do.call(opt, c(set, icntl4 = 0))                                       # (icntl4: no log file in the user's folder)
  env <- pm_dw_env(m)
  cl <- m$call
  cl[[1]] <- call("::", as.name("dwreml"), as.name("dwreml"))
  cl[c("subset", "start.values", "weights", "family", "predict", "evaluate", intersect(names(cl), names(op)))] <- NULL
  environment(fixed) <- env
  cl$fixed <- fixed
  cl$random <- if (pm_dw_has(m$formulae$random)) m$formulae$random
  cl$residual <- if (pm_dw_has(m$formulae$residual)) m$formulae$residual
  cl$na.action <- pm_dw_fun("na.method")(y = "include", x = "include")
  cl$G.param <- m$G.param
  cl$R.param <- m$R.param
  d <- as.data.frame(m$mf)
  if (!is.null(m$pm_keep)) cl$subset <- seq_len(nrow(d)) %in% m$pm_keep   # (dwreml takes a logical one only)
  if (!is.null(row_term) || start) {
    id <- seq_len(nrow(d))
    if (!is.null(m$pm_keep)) id <- replace(rep(1L, nrow(d)), m$pm_keep, seq_along(m$pm_keep))
    d$pmrow <- factor(id)                                                # (a level per row of the fit)
    r <- if (is.null(cl$random)) quote(pmrow) else call("+", cl$random[[2]], quote(pmrow))
    cl$random <- stats::as.formula(call("~", r), env = env)
    if (start) {
      cl$G.param <- cl$R.param <- NULL
      cl$start.values <- TRUE
    } else cl$G.param <- c(cl$G.param, list(pmrow = row_term))
  }
  if (!is.null(cl$group)) cl$group <- pm_dw_group(m, names(d))
  cl$data <- d
  r <- NULL
  # (its notes were given when the user fitted the model)
  utils::capture.output(r <- tryCatch(suppressMessages(suppressWarnings(eval(cl, new.env(parent = env)))),
                                      error = function(e) e))
  if (inherits(r, "error")) pm_adapter_stop("dwreml could not evaluate the fit again (", conditionMessage(r), ").")
  r
}
## The columns of grp() terms, numbers in the user's data (group = list(z = 5:10)), as numbers in the evaluation's data
pm_dw_group <- function(m, columns) {
  env <- pm_dw_env(m)
  g <- tryCatch(as.list(eval(m$call$group, env)), error = function(e) NULL)
  nm <- tryCatch(names(as.data.frame(eval(m$call$data, env))), error = function(e) NULL)
  g <- lapply(g, function(k) match(if (is.numeric(k)) nm[k] else k, columns))
  if (!length(g) || anyNA(unlist(g))) {
    pm_adapter_stop("The columns of grp() in the dwreml fit are not found: its data (", deparse(m$call$data)[1], ") ",
                    "are needed as they were when it was fitted.")
  }
  g
}
## C as a symmetric sparse matrix (dwreml gives the triplets of one triangle)
pm_dw_C <- function(f) {
  t <- f$snp$C
  n <- length(f$snp$rhs)
  Matrix::sparseMatrix(i = pmax(t[, 1], t[, 2]), j = pmin(t[, 1], t[, 2]), x = t[, 3], dims = c(n, n), symmetric = TRUE)
}
## y' Sigma^-1 y explained by all effects of the equations C s = rhs
pm_dw_explained <- function(C, rhs, sigma2) sum(rhs * as.numeric(Matrix::solve(C, rhs)))/sigma2

## The fit with variance parameter i at 'val'
pm_dw_set <- function(m, i, val) {
  nm <- names(m$vparameters)[i]
  hit <- 0
  walk <- function(L) {
    for (a in seq_along(L)) for (b in seq_along(L[[a]])) {
      ini <- if (is.list(L[[a]][[b]])) L[[a]][[b]]$initial
      k <- which(names(ini) == nm & !is.na(ini))
      if (length(k)) {
        hit <<- hit + length(k)
        L[[a]][[b]]$initial[k] <- val
      }
    }
    L
  }
  m$G.param <- walk(m$G.param)
  m$R.param <- walk(m$R.param)
  if (hit != 1) pm_adapter_stop("the variance parameter ", nm, " was found ", hit, " times in the fit")
  m$vparameters[[i]] <- val
  m
}

## Omega = Sigma^-1 of the observed rows at the parameters of m, as two functions: times(V) = Omega V and
## solve(V) = Sigma V. 'base': y' Omega y explained by an intercept, missing plots and random effects.
pm_dw_omega <- function(m, row_term, obs) {
  f <- pm_dw_eval(m, "C", row_term, fixed = stats::update(m$formulae$fixed, . ~ 1))    # (Sigma does not depend on X)
  v <- f$vparameters[names(m$vparameters)]
  if (anyNA(v) || max(0, abs(v - m$vparameters)/pmax(abs(m$vparameters), 1e-300)) > 1e-8) {
    pm_adapter_stop("dwreml moved the variance parameters of the fit when it was evaluated again")
  }
  C <- pm_dw_C(f)
  fx <- rownames(f$coefficients$fixed)[drop(f$vcoeff$fixed) != 0]
  u <- c(fx, rownames(f$coefficients$random))
  is_row <- startsWith(u, "pmrow_")
  pr <- match(paste0("pmrow_", obs), u)
  # (missing plots: "mv_1", "mv_2", ...; a single one is "mv")
  oth <- which(!is_row & (seq_along(u) > length(fx) | startsWith(u, "mv_") | u == "mv"))
  if (length(u) != nrow(C) || anyNA(pr)) pm_adapter_stop("the equations of the dwreml fit could not be read")
  i <- seq_along(obs)
  o <- seq_along(oth) + length(obs)
  A <- C[c(pr, oth), c(pr, oth)]
  A <- Matrix::forceSymmetric(A - Matrix::sparseMatrix(i = i, j = i, x = 1/f$vparameters[["pmrow"]], dims = dim(A)))
  B <- A[o, i, drop = FALSE]
  s2 <- pm_dw_s2(m)
  # (A, 'other': the equations for the random effects, pm_ranef_cov.dwreml())
  list(base = pm_dw_explained(C[!is_row, !is_row], f$snp$rhs[!is_row], s2), A = A, other = u[oth],
       times = function(V) {
         as.matrix(A[i, i] %*% V - if (length(o)) Matrix::crossprod(B, Matrix::solve(A[o, o], B %*% V)) else 0)/s2
       },
       solve = function(V) {
         as.matrix(Matrix::solve(A, rbind(as.matrix(V), matrix(0, length(o), ncol(V)))))[i, , drop = FALSE] * s2
       })
}

## dwreml's own equations of the fit: the rank of its fixed effects and what they explain. Rank: its fixed and
## missing-plot effects less the missing plots (when a whole cell is missing, dwreml estimates the cell and drops a
## missing plot). The evaluation must be the fit: the same coefficients, variances of them and log-likelihood (in a
## balanced design another relationship matrix changes only the last two). What the fit stores can be one step of its
## iterations behind its variance parameters: in 3,043 simulated fits of nine structures by at most 0.0011 of a
## variance, 0.001 of a standard error and 0.0004 of the log-likelihood (dev/review-dwreml.md); the limits are ten and
## more times that.
pm_dw_own <- function(m, nmiss) {
  f <- pm_dw_eval(m)
  b <- function(x) x$coefficients$fixed[, 1]
  s2 <- pm_dw_s2(m)
  v <- drop(f$vcoeff$fixed)
  vm <- drop(m$vcoeff$fixed)
  same <- identical(names(b(f)), names(b(m))) &&
    all(abs(b(f) - b(m)) <= 0.05 * sqrt(pmax(v, 0) * s2) + 1e-6 * abs(b(m))) &&
    (is.null(vm) || all(abs(v - vm) <= 0.01 * abs(vm))) &&
    (is.null(m$loglik) || abs(f$loglik - m$loglik) <= 0.01 + 1e-6 * abs(m$loglik))
  if (!same) {
    pm_adapter_stop("dwreml evaluated the fit again and got other coefficients or variances: an object it used (a ",
                    "relationship matrix, a column of the data) has changed since, or the fit stopped too early. ",
                    "Refit the model, or continue it with fit <- update(fit).")
  }
  list(rank = sum(drop(f$vcoeff$fixed) != 0) - nmiss, explained = pm_dw_explained(pm_dw_C(f), f$snp$rhs, s2))
}

## Coefficients (NA: aliased) and their covariance by generalised least squares on R's design, checked against dwreml's
## own fit: the same rank, and the same y' Omega y explained by the fixed effects beyond an intercept.
pm_dw_parts <- function(m) {
  z <- pm_dw_base(m)
  store <- pm_dw_entry(m)
  if (!is.null(store$parts)) return(store$parts)
  m <- pm_dw_ready(m, z)
  t0 <- proc.time()[[3]]
  st <- pm_dw_eval(m, start = TRUE)
  row_term <- (if (is.null(st$G.param)) st$G else st$G.param)[["pmrow"]]
  om <- pm_dw_omega(m, row_term, z$obs)
  q <- qr(z$X)
  keep <- sort(q$pivot[seq_len(q$rank)])
  X <- z$X[, keep, drop = FALSE]
  OX <- om$times(X)
  Pi <- crossprod(X, OX)
  Phi <- chol2inv(chol((Pi + t(Pi))/2))
  dimnames(Phi) <- list(colnames(X), colnames(X))
  b <- drop(Phi %*% crossprod(OX, z$y))
  one <- om$times(matrix(1, length(z$obs), 1))
  own <- pm_dw_own(m, z$nmiss)
  ss <- c(sum(b * (Pi %*% b)) - sum(one * z$y)^2/sum(one), own$explained - om$base)
  if (own$rank != q$rank || abs(diff(ss)) > 1e-6 * abs(ss[2]) + 1e-9 * abs(own$explained)) {
    # (known case: pol() crossed with a factor, which dwreml fits with more effects than the polynomial has)
    pm_adapter_stop("The fixed effects of the dwreml fit are not those of its formula in R: ", own$rank,
                    " estimable effects against ", q$rank, ", sum of squares ", signif(ss[2], 8), " against ",
                    signif(ss[1], 8), ". Write lin() and pol() as x, I(x^2) or poly(x, 2) and refit.")
  }
  coef <- stats::setNames(rep(NA_real_, ncol(z$X)), colnames(z$X))
  coef[keep] <- b
  store$parts <- list(coef = coef, vcov = Phi, X = X, OX = OX, omega = om, row_term = row_term, obs = z$obs,
                      time = (proc.time()[[3]] - t0)/3)
  store$parts
}

## ---- Kenward-Roger and Satterthwaite ----

## Variance parameters at their bound: code "B", or "b", the last step went beyond it and was shortened (a variance that
## is still a small number, 1e-6 to 4e-4 of the residual variance: 0 in lmer() in all 20 such cases of 3,727 fits).
pm_dw_at_bound <- function(m) toupper(m$vparameters.con) == "B"
## Those that were estimated and are not at a bound (F fixed, S singular)
pm_dw_free <- function(m) {
  if (is.null(m$ai)) return(integer(0))
  which(!pm_dw_at_bound(m) & !(m$vparameters.con %in% c("F", "S")) &
          diag(as.matrix(m$ai))[seq_along(m$vparameters)] > 0)
}

## The step the fit's last iteration left, the largest of the parameters, in standard errors (average information x
## score): dwreml often stops with "parameters not converged" at a step of a thousandth of a standard error.
pm_dw_unfinished <- function(m) {
  free <- pm_dw_free(m)
  if (!length(free) || isTRUE(m$converge[[2]] == 1)) return(0)
  if (is.null(m$score)) return(Inf)                                     # (not known)
  A <- as.matrix(m$ai)[free, free, drop = FALSE]
  max(0, abs(A %*% m$score[free])/sqrt(diag(A)), na.rm = TRUE)
}

## Step of the differences, in the parameter's own units: relative for a variance; relative to 1 - r^2 for a
## correlation; for a covariance or a loading, which can be near 0, also from its standard error.
pm_dw_step <- function(m, i, h = 1e-3) {
  v <- m$vparameters[[i]]
  switch(m$vparameters.type[[i]], V = , G = h * abs(v), R = , P = h * max(1 - v^2, 1e-6),
         h * max(abs(v), sqrt(as.matrix(m$ai)[i, i])))
}
pm_dw_diff <- function(m, i, f) {
  h <- pm_dw_step(m, i)
  v <- m$vparameters[[i]]
  (f(pm_dw_set(m, i, v + h)) - f(pm_dw_set(m, i, v - h)))/(2 * h)
}

## Covariance of the variance parameters (free ones, then sigma2 when it was estimated). "average": the fit's own
## inverse average information; "observed": from differences of the score, profiled over sigma2, which dwreml
## re-estimates in an evaluation: I_gg = H + c c' / I_ss, the rows of sigma2 being the same in both informations at
## the maximum.
pm_dw_W <- function(m, information) {
  A <- as.matrix(m$ai)
  k <- length(m$vparameters)
  free <- pm_dw_free(m)
  all <- c(free, if (nrow(A) > k) nrow(A))
  est <- which(diag(A) > 0)
  A <- unname(A[c(all, setdiff(est, all)), c(all, setdiff(est, all)), drop = FALSE])
  if (length(est) > length(all)) {                                       # (a "b" parameter: known, so its information
    A <- pm_vc_inv(pm_vc_inv(A)[seq_along(all), seq_along(all), drop = FALSE])         # goes, not its covariance)
  }
  # (sigma2 alone: both informations are the same)
  if (information == "average" || !length(free)) return(structure(A, information = information))
  g <- seq_along(free)
  I <- pm_vc_inv(A)
  H <- vapply(free, function(i) pm_dw_diff(m, i, function(x) -pm_dw_eval(x, "score")$score[free]), numeric(length(g)))
  H <- matrix(H, length(g))
  I[g, g] <- (H + t(H))/2 + if (length(all) > length(g)) tcrossprod(I[g, -g, drop = FALSE])/I[-g, -g] else 0
  if (!pm_kr_info_check(I, "observed", "dwreml's average information (as \"KR-average\")")) {
    return(structure(A, information = "average"))
  }
  structure(pm_vc_inv(I), information = "observed")
}

## Parameters tied by 'vcm': the information of the free ones is not that of the fit
pm_dw_no_ties <- function(m) {
  if (!is.null(m$call$vcm)) stop("its variance parameters are tied by 'vcm'", call. = FALSE)
}

## pm_dw_W(), once per fit and information: for the df and for varcomp()
pm_dw_varpar_vcov <- function(m, information = "observed") {
  store <- pm_dw_entry(m)
  pm_dw_no_ties(m)
  if (is.null(store$W[[information]])) {
    store$W[[information]] <- pm_dw_W(pm_dw_ready(m, pm_dw_base(m)), information)
  }
  store$W[[information]]
}

## The first-order Kenward-Roger covariance with its parts P_i = X' V_i, V_i = (d Omega / d theta_i) X, and W; made once
## per fit and information. With W = T T' and Vt = V T the sum over the pairs of parameters, sum W_ij (V_i' Sigma V_j -
## P_i Phi P_j), is one over the columns of T: a product per parameter, not per pair.
pm_dw_kr <- function(m, information = "observed") {
  p <- pm_dw_parts(m)
  store <- pm_dw_entry(m)
  if (!is.null(store$kr[[information]])) return(store$kr[[information]])
  pm_dw_no_ties(m)
  free <- pm_dw_free(m)
  has_s2 <- pm_dw_has_s2(m)
  k <- length(free) + has_s2
  size <- 2 * 8 * length(p$X) * k/2^30
  if (size > 4) stop("it needs about ", signif(size, 2), " GB of memory", call. = FALSE)
  secs <- 4 * length(free) * p$time
  if (secs > 30) {
    message("Kenward-Roger df of the dwreml fit: ", 4 * length(free), " evaluations, about ", signif(secs, 1),
            " s, once per fit (df_method = \"residual\" skips them: unadjusted SEs, liberal tests).")
  }
  fit <- m
  m <- pm_dw_ready(m, pm_dw_base(m))
  dOX <- function(i) pm_dw_diff(m, i, function(x) pm_dw_omega(x, p$row_term, p$obs)$times(p$X))
  V <- vapply(free, function(i) as.vector(dOX(i)), numeric(length(p$X)))
  if (has_s2) V <- cbind(V, as.vector(-p$OX/m$sigma2))
  as_X <- function(v) matrix(v, nrow(p$X))
  W <- pm_dw_varpar_vcov(fit, information)
  P <- lapply(seq_len(k), function(i) pm_sym(crossprod(p$X, as_X(V[, i]))))
  Vt <- V %*% t(chol(W))
  Pt <- lapply(seq_len(k), function(i) crossprod(p$X, as_X(Vt[, i])))
  Q <- function(i, j) crossprod(as_X(Vt[, i]), p$omega$solve(as_X(Vt[, i])))
  PhiA <- pm_kr_first_order(p$vcov, Pt, Q, diag(k))
  store$kr[[information]] <- structure(PhiA, P = P, W = unclass(W), information = attr(W, "information"))
  store$kr[[information]]
}
pm_satt_parts_dwreml <- function(m) {
  kr <- pm_dw_kr(m)
  Phi <- pm_dw_parts(m)$vcov
  structure(list(vcov_beta = Phi, vcov_varpar = attr(kr, "W"),
                 Jac_list = lapply(attr(kr, "P"), function(a) -Phi %*% a %*% Phi)), class = "pm_satt")
}

## df rule: first-order Kenward-Roger for every structure, Satterthwaite on request; z tests, with a message and
## advice, when neither can be computed;
## "residual" (no evaluations for the variance parameters: quick in a large trial) only on request, with advice.
#' @exportS3Method NULL
pm_df_rule.dwreml <- function(model, df_method, kr_info) {
  pm_dw_parts(model)                                                     # (a fit predictmeans cannot take stops here)
  z_tests <- list(df_type = "asymptotic", vcov_adj = NULL)
  if (!pm_dw_has_s2(model) && !length(pm_dw_free(model))) return(z_tests)      # (every variance was given)
  if (df_method == "residual") {
    if (!pm_dw_known_s2(model)) return(list(df_type = NULL, vcov_adj = NULL))
    message("sigma^2 was given (dispersion =), so there are no residual df: using z tests.")
    return(z_tests)
  }
  if (df_method %in% c("containment", "between-within")) {
    warning("'df_method = \"", df_method, "\"' is not available for dwreml fits; using \"Kenward-Roger\".",
            call. = FALSE)
  }
  if (kr_info == "expected") {
    warning("The expected information is not available for dwreml fits; using the average information ",
            "(\"KR-average\").", call. = FALSE)
    kr_info <- "average"
  }
  kr <- tryCatch(pm_dw_kr(model, kr_info), error = function(e) e)
  if (inherits(kr, "error")) {
    message("Kenward-Roger and Satterthwaite df are not available for this dwreml fit (", conditionMessage(kr), "); ",
            "using z tests and unadjusted SEs, too liberal in small trials.")
    return(z_tests)
  }
  if (df_method == "Satterthwaite") {
    return(list(df_type = "Satterthwaite", vcov_adj = pm_satt_parts_dwreml(model)))
  }
  list(df_type = "Kenward-Roger", vcov_adj = kr, label = if (attr(kr, "information") == "average") "KR-average")
}

## ---- The adapter's methods ----

#' @exportS3Method NULL
pm_fixed_terms.dwreml <- function(model) pm_dw_base(model)$terms
#' @exportS3Method pm_data dwreml
pm_data.dwreml <- function(model, ...) pm_dw_base(model)$data
#' @exportS3Method pm_coef dwreml
pm_coef.dwreml <- function(model, ...) pm_dw_parts(model)$coef
#' @exportS3Method pm_vcov dwreml
pm_vcov.dwreml <- function(model, ...) pm_dw_parts(model)$vcov
#' @exportS3Method pm_contrasts dwreml
pm_contrasts.dwreml <- function(model, ...) attr(pm_dw_base(model)$X, "contrasts")
#' @exportS3Method pm_linkinv dwreml
pm_linkinv.dwreml <- function(model, ...) NULL
#' @exportS3Method NULL
pm_model_df.dwreml <- function(model, ...) nrow(pm_dw_base(model)$data) - ncol(pm_dw_parts(model)$X)
## Levels of the random terms: the combinations of a term's factors that stand outside any variance function (Geno in
## us(Site):Geno, Rep in at(Site):Rep), with observed plots.
#' @exportS3Method NULL
pm_re_levels.dwreml <- function(model) {
  if (!pm_dw_has(model$formulae$random)) return(NULL)
  d <- pm_dw_base(model)$data
  tl <- attr(stats::terms(model$formulae$random), "term.labels")
  n <- vapply(tl, function(t) {
    v <- Filter(function(p) is.name(str2lang(p)), strsplit(t, ":", fixed = TRUE)[[1]])
    if (length(v) && all(v %in% names(d)) && all(vapply(d[v], pm_is_factor, NA))) nrow(unique(d[v])) else NA_integer_
  }, 1L)
  n[!is.na(n)]
}
