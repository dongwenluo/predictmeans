## Smooth terms written in the formula of semireg() / semireg_tmb()
## (dev/review-semireg.md, step 3):
##   y ~ A + s(x, by = A) + s(x1, x2) + (1 | Block)
##
## The smooths are set up by mgcv (gam(fit = FALSE): bases, knots and the
## identifiability constraints, as for a gam) and turned into fixed and
## random parts with mgcv::smooth2random() (as gamm4 does). Each random part
## is a block of iid random effects: one placeholder (1 | name) in the lme4
## or glmmTMB formula, its Z replaced by the block (R/semireg-engine.R). The
## fixed part (the null space of the penalty: x, f:x, ...) is added to the
## formula as ordinary terms, so that Kmatrix() and predictmeans() treat it
## as any fixed effect; terms the user already wrote are not doubled.
## Prediction: PredictMat() on new data times the same linear map that gave
## each block on the data.

## The smooth terms of a formula: list(formula (fixed part, with the lme4
## random terms and without the smooths), groups (character vectors of
## smooth calls, each group set up by one gam(fit = FALSE) call), fixed
## (fixed terms of expanded smooths), derived (by-factors made from several
## factors), vars (variables of the smooths, never centred)) or NULL when
## there is none. 'data' tells factors from covariates.
##
## A factor (or a factor term) among the arguments of s() is expanded as an
## ANOVA-like split (dev/review-semireg.md, decision 2):
##   s(x, f)       common curve s(x) + a deviation curve per level of f, one
##                 variance for all of them
##   s(x, f1:f2)   the same with the cells of f1:f2
##   s(x, f1*f2)   common curve + deviations for f1, f2 and f1:f2, a
##                 variance each
##   s(x1, x2, f)  the same with surfaces
## The fixed part: x + f + f:x (with the factor terms of the formula: x +
## f1*f2 + f1:x + f2:x + f1:f2:x). Each piece is set up on its own, so no
## constraint is put between the common curve and the deviations: the mixed
## model separates them by their variances, as nested random effects.
pm_sm_parse <- function(formula, data = NULL) {
  # glmmTMB covariance-structure terms (ar1(), ou(), ...) are kept as written
  specials <- pm_special_terms(formula)
  # (lme4's findbars() splits '||' into '|' terms, so the random curve's '||' is caught here)
  dbl <- function(e) is.call(e) && (identical(e[[1]], as.name("||")) && is.call(e[[2]]) &&
                                      identical(e[[2]][[1]], as.name("s")) || any(vapply(as.list(e)[-1], dbl, TRUE)))
  if (dbl(formula[[length(formula)]])) stop("Write a random curve with '|': (s(x) | g).", call. = FALSE)
  bars <- pm_plain_bars(formula, specials)
  deparse1l <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = " ")
  # random curves (s(x) | g): (x | g), the straight lines per level with
  # correlated intercepts and slopes, plus the wiggly part of the smooth per
  # level with one variance (Durban et al., 2005; HRW section 9.2)
  rcurves <- list()
  for (i in seq_along(bars)) {
    lhs <- bars[[i]][[2]]
    if (!(is.call(lhs) && identical(as.character(lhs[[1]]), "s"))) next
    if (!identical(as.character(bars[[i]][[1]]), "|")) stop("Write a random curve with '|': (s(x) | g).", call. = FALSE)
    a <- as.list(lhs)[-1]
    an <- if (is.null(names(a))) rep("", length(a)) else names(a)
    if ("by" %in% an) stop("A random curve (s(x) | g) cannot have 'by'.", call. = FALSE)
    covs <- vapply(a[an == ""], deparse1l, "")
    if (is.null(lhs$bs)) lhs$bs <- "os"
    rcurves[[length(rcurves) + 1L]] <- list(call = deparse1l(lhs), group = deparse1l(bars[[i]][[3]]),
                                           # the data variables: the covariates and the group (not those of
                                           # xt, k, ..., which may be objects of the session)
                                           vars = c(unlist(lapply(a[an == ""], all.vars)), all.vars(bars[[i]][[3]])))
    bars[[i]] <- call("|", str2lang(paste(covs, collapse = " + ")), bars[[i]][[3]])
  }
  f_fixed <- pm_nobars(formula)
  is_sm <- function(e) is.call(e) && as.character(e[[1]])[1] %in% c("s", "te", "t2", "ti")
  rhs_terms <- attr(stats::terms(f_fixed, specials = c("s", "te", "t2", "ti")), "variables")[-1]
  sm_calls <- Filter(is_sm, as.list(rhs_terms))
  if (!length(sm_calls) && !length(rcurves)) return(NULL)
  # a smooth may only enter as a main term (not s(x):A)
  labs <- attr(stats::terms(f_fixed), "term.labels")
  sm_lab <- vapply(sm_calls, function(e) paste(deparse(e, width.cutoff = 500L), collapse = " "), "")
  bad <- labs[!labs %in% sm_lab & vapply(labs, function(l) any(vapply(sm_lab, grepl, logical(1), x = l,
                                                                         fixed = TRUE)), logical(1))]
  if (length(bad)) stop("A smooth can only be a term of its own: ", paste(bad, collapse = ", "), call. = FALSE)
  is_factor <- function(e) {
    if (is.call(e)) return(as.character(e[[1]]) %in% c(":", "*"))
    is.name(e) && !is.null(data) && as.character(e) %in% names(data) &&
      (is.factor(data[[as.character(e)]]) || is.character(data[[as.character(e)]]) ||
         is.logical(data[[as.character(e)]]))
  }
  plain <- character(0)
  groups <- list()
  fixed <- character(0)
  derived <- list()
  vars <- character(0)
  taken <- names(data)
  used <- character(0)
  tensors <- character(0)
  for (e in sm_calls) {
    # tensor products: t2() (Wood, Scheipl and Faraway 2013), whose penalties
    # make independent random effects (one variance per block); te() has
    # overlapping penalties, which such blocks cannot represent: it is fitted
    # as t2() with a message; ti() (the interaction alone, overlapping
    # penalties) is refused and pointed to t2() or mgcv::gam()
    fn <- as.character(e[[1]])
    if (fn == "ti") {
      stop("ti() is not available in semireg(): its penalties overlap, and semireg() fits each smooth as ",
           "independent random-effect blocks. Use t2(x1, x2) (main effects and interaction in one smooth), ",
           "s(x1, x2), or fit the ti() model with mgcv::gam(), which predictmeans() also accepts.", call. = FALSE)
    }
    if (fn %in% c("te", "t2")) {
      asked <- deparse1l(e)                 # (as written: te() is recorded beside the t2() fitted; K)
      if (fn == "te") {
        e[[1]] <- as.name("t2")
        message("te() is fitted as t2(), the tensor product whose penalties are random effects (Wood, Scheipl ",
                "and Faraway 2013); the fit differs a little from mgcv's te().")
      }
      ta <- as.list(e)[-1]
      tn <- if (is.null(names(ta))) rep("", length(ta)) else names(ta)
      if (any(vapply(ta[tn == ""], is_factor, logical(1)))) {
        stop("A factor in t2() is not available: give it as 'by' (t2(x1, x2, by = f)): ", deparse1l(e), call. = FALSE)
      }
      tensors <- c(tensors, stats::setNames(deparse1l(e), asked))
      vars <- c(vars, unlist(lapply(ta[tn == ""], all.vars)), if ("by" %in% tn) all.vars(ta[["by"]]))
      next
    }
    args <- as.list(e)[-1]
    nms <- if (is.null(names(args))) rep("", length(args)) else names(args)
    bs <- if ("bs" %in% nms) eval(args[["bs"]]) else "tp"
    # (as ti(): these penalties overlap, so mgcv::smooth2random() has no random effects for them)
    if (bs[1] %in% c("ad", "sz")) {
      stop("bs = \"", bs[1],
           "\" is not available in semireg(): its penalties overlap, and semireg() fits each smooth as ",
           "independent random-effect blocks. ",
           if (bs[1] == "ad") "Use one variance with more knots, s(x, bs = \"os\", k = 20)" else
             "Use a curve for each level, s(x, A), or a common curve and deviations, s(x) + s(x, A, bs = \"fs\")",
           ", or fit ", deparse1l(e), " with mgcv::gam(), which predictmeans() also accepts (random effects there: ",
           "s(g, bs = \"re\")).", call. = FALSE)
    }
    unnamed <- args[nms == ""]
    if ("by" %in% nms && length(all.vars(args[["by"]])) > 1) {
      stop("'by' must be one variable, not ", deparse1l(args[["by"]]), ": ", deparse1l(e), ". For a curve per cell of ",
           "two factors write s(x, f1:f2) or s(x, f1*f2), or make one factor (interaction(f1, f2, sep = \":\")) and ",
           "use it as 'by'.", call. = FALSE)
    }
    fac <- if (any(bs %in% c("fs", "re", "sz", "mrf"))) logical(length(unnamed)) else
      vapply(unnamed, is_factor, logical(1))
    vars <- c(vars, unlist(lapply(unnamed, all.vars)), if ("by" %in% nms) all.vars(args[["by"]]))
    if (!any(fac)) {
      plain <- c(plain, deparse1l(e))
      next
    }
    if (sum(fac) > 1) stop("Give the factors of a smooth as one term, e.g. s(x, f1*f2) or s(x, f1:f2): ",
                           deparse1l(e), call. = FALSE)
    if ("by" %in% nms) stop("A smooth with a factor term cannot also have 'by': ", deparse1l(e), call. = FALSE)
    covs <- vapply(unnamed[!fac], deparse1l, "")
    if (!length(covs)) stop("A smooth needs a covariate besides its factor term: ", deparse1l(e), call. = FALSE)
    fterm <- unnamed[fac][[1]]
    tl <- attr(stats::terms(stats::as.formula(paste("~", deparse1l(fterm)))), "term.labels")
    other <- args[nms != "" & nms != "id"]
    opt <- if (length(other)) paste0(", ", paste(names(other), "=", vapply(other, deparse1l, ""), collapse = ", ")) else ""
    cov_txt <- paste(covs, collapse = ", ")
    # each piece gets its own id "pm:<block name>" (unique): the pieces are
    # found by it, and it names their block
    uniq <- function(nm) {
      while (nm %in% used) nm <- paste0(nm, "_2")
      used <<- c(used, nm)
      nm
    }
    common <- paste0("s(", cov_txt, opt, ", id = \"pm:", uniq(pm_sm_name(paste0("s(", cov_txt, ")"), character(0))), "\")")
    groups <- c(groups, list(common))
    fixed <- c(fixed, covs)
    for (t in tl) {
      fs <- strsplit(t, ":", fixed = TRUE)[[1]]
      byv <- if (length(fs) == 1) fs else {
        nm <- paste(fs, collapse = "_")
        while (nm %in% taken) nm <- paste0(nm, "_by")
        taken <- c(taken, nm)
        derived[[nm]] <- fs
        nm
      }
      blk <- uniq(pm_sm_name(paste0("s(", cov_txt, "|", t, ")"), character(0)))
      groups <- c(groups, list(paste0("s(", cov_txt, ", by = ", byv, opt, ", id = \"pm:", blk, "\")")))
      fixed <- c(fixed, t, paste0(t, ":", covs))
    }
  }
  if (length(plain)) groups <- c(list(plain), groups)
  # (only the parametric part is used; interpret.gam() also evaluates each s()
  # term with mgcv::s(), which warns on predictmeans' own s(x, f1*f2) form)
  ig <- withCallingHandlers(mgcv::interpret.gam(f_fixed), warning = function(w) {
    if (grepl("number of items to replace", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
  })
  pf <- ig$pf
  rhs <- c(paste(deparse(pf[[3]], width.cutoff = 500L), collapse = " "),
           vapply(bars, function(b) paste0("(", paste(deparse(b, width.cutoff = 500L), collapse = " "), ")"), ""),
           vapply(specials, deparse1l, ""))
  f_new <- stats::as.formula(paste(paste(deparse(formula[[2]], width.cutoff = 500L), collapse = " "), "~",
                                   paste(rhs, collapse = " + ")), env = environment(formula))
  # the variables of the smooths (covariates, factors, 'by' variables): never
  # centred or scaled (a numeric 'by' multiplies the smooth)
  vars <- c(vars, unlist(lapply(rcurves, `[[`, "vars")))
  list(formula = f_new, groups = groups, fixed = unique(fixed), derived = derived, vars = unique(vars),
       rcurves = rcurves, tensors = tensors)
}

## The derived 'by' factors (cells of several factors) for data or new data.
pm_sm_derive <- function(data, derived, levels = NULL) {
  for (nm in names(derived)) {
    lab <- do.call(paste, c(lapply(data[derived[[nm]]], as.character), sep = ":"))
    data[[nm]] <- factor(lab, levels = if (is.null(levels[[nm]])) sort(unique(lab)) else levels[[nm]])
  }
  data
}

## Set up the smooths on 'data' and split them into fixed and random parts.
## 'sp': pm_sm_parse(). Returns list(blocks (named list of sparse n x q
## matrices, one variance each), fixed (character: fixed terms to add),
## smooths (what prediction needs: the mgcv smooth objects without their
## data, for each block the smooths it comes from with the linear maps, the
## derived 'by' factors), vars (variables of the smooths)).
pm_sm_build <- function(sp, data) {
  # lvis/pspline2d penalties sparse here (R/semireg-spatial.R)
  old_sparse <- pm_psp_state$sparse
  old_semireg <- pm_psp_state$semireg
  pm_psp_state$sparse <- pm_psp_state$semireg <- TRUE
  on.exit({pm_psp_state$sparse <- old_sparse; pm_psp_state$semireg <- old_semireg}, add = TRUE)
  gd <- pm_sm_derive(data, sp$derived)
  lev <- lapply(sp$derived, function(x) NULL)
  for (nm in names(sp$derived)) lev[[nm]] <- levels(gd[[nm]])
  gd$.pm_y <- 0
  sms <- list()
  for (g in sp$groups) {
    # in the formula's environment: objects named in s() (xt = list(knots = kn)) are found there
    # (mgcv's warning on repeated smooths of one covariate: pm_sm_check_repeated() decides)
    G <- withCallingHandlers(
      mgcv::gam(stats::as.formula(paste(".pm_y ~", paste(g, collapse = " + ")), env = environment(sp$formula)),
                data = gd, fit = FALSE),
      warning = function(w) if (grepl("repeated 1-d smooths", conditionMessage(w))) invokeRestart("muffleWarning"))
    sms <- c(sms, G$smooth)
  }
  # t2(): set up without the sum-to-zero constraint (as the bases "os" and
  # "ztps"): mgcv imposes it on the whole tensor product, which leaves a
  # little of the penalised space in the unpenalised one (5% on a test
  # surface), so the fixed part would not be the terms x1 + x2 + x1:x2. With
  # no constraint the unpenalised part is exactly 1, x1, x2, x1:x2 (the
  # products of the marginal null spaces), the intercept is the model's, and
  # the design is that of PredictMat() at prediction
  for (k in seq_along(sp$tensors)) {
    tc <- sp$tensors[[k]]
    ce <- str2lang(tc)
    ce[[1]] <- quote(mgcv::t2)
    spec <- eval(ce, envir = environment(sp$formula))
    # mgcv's t2 constructor abbreviates a $ name (er$value): no partial-match
    # warning from it when the user has warnPartialMatchDollar on
    op <- options(warnPartialMatchDollar = FALSE)
    new <- tryCatch(mgcv::smoothCon(spec, data = gd, knots = NULL, absorb.cons = FALSE), finally = options(op))
    # the term as written (te() fitted as t2(): the table shows both)
    asked <- names(sp$tensors)[k]
    if (!is.null(asked) && nzchar(asked) && asked != tc)
      new <- lapply(new, function(sm) { sm$pm_requested <- asked; sm$pm_fitted <- tc; sm })
    sms <- c(sms, new)
  }
  pm_sm_check_repeated(sms)
  sms <- pm_sm_unique_labels(sms, sp)
  blocks <- list()
  maps <- list()
  fixed <- sp$fixed
  id_of <- character(0)
  for (i in seq_along(sms)) {
    sm <- sms[[i]]
    # a smooth of a covariate with one value has no curve to estimate (before:
    # fitted with its slope dropped, silently)
    one <- sm$term[vapply(sm$term, function(v) is.numeric(data[[v]]) && length(unique(data[[v]])) < 2, logical(1))]
    if (length(one)) {
      stop("The smooth ", sm$label, " needs '", one[1], "' to vary, but it has one value in the data.", call. = FALSE)
    }
    Xd <- mgcv::PredictMat(sm, gd)
    sm$X <- Xd
    r <- mgcv::smooth2random(sm, names(gd), type = 2)
    nb <- length(r$rand)
    # a name not used by the data or by an earlier block (each smooth its own blocks)
    base <- pm_sm_name(sm$label, names(data))
    # (the components of an lvis or pspline2d smooth keep their names:
    # s_col_row_smooth_col, s_col_row_row_by_smooth_col, ...)
    tags <- if (inherits(sm, "pm_pspline.smooth") && length(names(r$rand)) == nb) names(r$rand) else seq_len(nb)
    blk_nm <- function(b) if (nb == 1) b else paste0(b, "_", tags)
    while (any(blk_nm(base) %in% c(names(data), names(blocks)))) base <- paste0(base, "_sm")
    for (j in seq_len(nb)) {
      R <- as.matrix(r$rand[[j]])
      nm <- blk_nm(base)[j]
      # a block lme4 cannot estimate: before, its error ("grouping factors must
      # have > 1 sampled level") did not say which smooth
      if (!any(R != 0)) {
        stop("The smooth block ", nm, " (", sm$label, ") is zero at every observation (a 'by' variable that is 0 ",
             "there?): it has nothing to estimate. Change the 'by' values or leave the term out.", call. = FALSE)
      }
      if (ncol(R) < 2) {
        stop("The smooth block ", nm, " (", sm$label, ") has a single random coefficient: its variance cannot be ",
             "estimated. Use a larger basis (more knots or segments, xt$nseg).", call. = FALSE)
      }
      blocks[[nm]] <- Matrix::Matrix(R, sparse = TRUE)
      maps[[nm]] <- list(list(sm = i, A = pm_sm_map(sm, Xd, R, r, j)))
      id_of[nm] <- if (!is.null(sm$id) && nb == 1) as.character(sm$id) else NA_character_
    }
    if (NCOL(r$Xf)) {
      if (!is.null(sm$id) && startsWith(as.character(sm$id), "pm:")) {
        # pieces of an expanded smooth: the fixed terms of the expansion must span them
        M <- stats::model.matrix(stats::as.formula(paste("~", paste(sp$fixed, collapse = " + "))), data)
        if (max(abs(qr.resid(qr(M), as.matrix(r$Xf)))) > 1e-8 * max(1, max(abs(r$Xf)))) {
          stop("The fixed part of the smooth ", sm$label, " is not spanned by its fixed terms.", call. = FALSE)
        }
      } else {
        fixed <- union(fixed, pm_sm_fixed_terms(sm, as.matrix(r$Xf), data))
      }
    }
  }
  # smooths with the same id share one variance: one block (the deviation
  # curves of an expanded smooth: named by it)
  for (id in unique(stats::na.omit(id_of))) {
    nms <- names(id_of)[!is.na(id_of) & id_of == id]
    own <- startsWith(id, "pm:")
    if (length(nms) < 2 && !own) next
    new_nm <- if (own) sub("^pm:", "", id) else paste0(nms[1], "_id")
    blk <- if (length(nms) > 1) do.call(cbind, blocks[nms]) else blocks[[nms]]
    mp <- unlist(maps[nms], recursive = FALSE)
    blocks[nms] <- NULL
    maps[nms] <- NULL
    blocks[[new_nm]] <- blk
    maps[[new_nm]] <- mp
  }
  # random curves (s(x) | g): the wiggly part of the smooth, a copy per level
  # of g, one variance; random effects, so not part of the population curves
  rcurves <- list()
  for (rc in sp$rcurves) {
    G <- mgcv::gam(stats::as.formula(paste(".pm_y ~", rc$call), env = environment(sp$formula)), data = gd, fit = FALSE)
    sm <- G$smooth[[1]]
    Xd <- mgcv::PredictMat(sm, gd)
    sm$X <- Xd
    r <- mgcv::smooth2random(sm, names(gd), type = 2)
    if (length(r$rand) != 1) stop("A random curve (s(x) | g) needs a smooth with one penalty (e.g. bs = \"os\"): ",
                                  rc$call, call. = FALSE)
    R <- as.matrix(r$rand[[1]])
    g <- droplevels(factor(eval(str2lang(rc$group), gd)))
    n <- nrow(R)
    q <- ncol(R)
    blk <- Matrix::drop0(Matrix::sparseMatrix(i = rep(seq_len(n), q), j = (as.integer(g) - 1L)*q + rep(seq_len(q), each = n),
                                              x = as.vector(R), dims = c(n, q*nlevels(g))))
    nm <- pm_sm_name(paste0(sm$label, "|", rc$group), c(names(data), names(blocks)))
    blocks[[nm]] <- blk
    sm$X <- NULL
    rcurves[[nm]] <- list(sm = sm, A = pm_sm_map(sm, Xd, R, r), group = rc$group, levels = levels(g))
  }
  # each block scaled as a random intercept (sum of squares n): the variance
  # is free, so the model is the same, but lme4's start (theta = 1: the block
  # adds a variance like the residual's) is then near the optimum whatever the
  # covariate's units (mgcv's own scaling left some fits at a worse local
  # optimum)
  n_obs <- nrow(data)
  for (nm in names(blocks)) {
    sc <- sqrt(sum(blocks[[nm]]^2)/n_obs)
    if (!is.finite(sc) || sc <= 0) next
    blocks[[nm]] <- blocks[[nm]]/sc
    if (!is.null(maps[[nm]])) maps[[nm]] <- lapply(maps[[nm]], function(m) { m$A <- m$A/sc; m })
    if (!is.null(rcurves[[nm]])) rcurves[[nm]]$A <- rcurves[[nm]]$A/sc
  }
  for (k in seq_along(sms)) sms[[k]]$X <- NULL
  vars <- unique(c(setdiff(unlist(lapply(sms, function(sm) c(sm$term, if (sm$by != "NA") sm$by))),
                           names(sp$derived)), unlist(sp$derived), unlist(lapply(sp$rcurves, `[[`, "vars"))))
  list(blocks = blocks, fixed = unique(fixed), vars = vars,
       smooths = structure(list(sms = sms, maps = maps, labels = vapply(sms, `[[`, "", "label"),
                                derived = sp$derived, levels = lev, rcurves = rcurves), class = "pm_smooths"))
}

## Smooths with the same mgcv label (s(u, v, bs = "user") with two bases;
## s(x) + s(x, k = 5)) get a tag, so each has its own label and blocks: the
## name of its basis function for a user basis (xt = list(basis = b1):
## "s(u,v)[b1]", block s_u_v_b1), else its position among the smooths with
## that label ("s(x)[2]", block s_x_2). Labels used once are unchanged.
pm_sm_unique_labels <- function(sms, sp) {
  labs <- vapply(sms, `[[`, "", "label")
  rep_lab <- unique(labs[duplicated(labs)])
  if (!length(rep_lab)) return(sms)
  # the basis functions named in the formula: xt = list(basis = <name>)
  env <- environment(sp$formula)
  fun_names <- unique(unlist(lapply(c(unlist(sp$groups), sp$tensors), function(t) {
    e <- tryCatch(str2lang(t), error = function(err) NULL)
    xt <- if (is.call(e)) as.list(e)$xt
    pm_sm_xt_name(xt)
  })))
  user_name <- function(sm) {
    f <- if (is.function(sm$xt)) sm$xt else if (is.list(sm$xt)) sm$xt$basis
    if (!is.function(f)) return(NA_character_)
    hit <- fun_names[vapply(fun_names, function(nm) {
      g <- tryCatch(get(nm, envir = env), error = function(err) NULL)
      identical(g, f)
    }, logical(1))]
    if (length(hit) == 1) hit else NA_character_
  }
  for (l in rep_lab) {
    i <- which(labs == l)
    tag <- vapply(sms[i], user_name, "")
    if (anyNA(tag) || anyDuplicated(tag)) tag <- as.character(seq_along(i))
    for (k in seq_along(i)) sms[[i[k]]]$label <- paste0(l, "[", tag[k], "]")
  }
  sms
}

## The name of a user basis function as written in a term: xt = b1 or
## xt = list(basis = b1); NULL for anything else.
pm_sm_xt_name <- function(xt) {
  if (is.call(xt) && identical(xt[[1]], as.name("list"))) xt <- as.list(xt)$basis
  if (is.name(xt)) as.character(xt)
}

## Two smooths of the same covariates with the same 'by' (s(u) + s(u, k = 5),
## s(x, z) + t2(x, z)) span nearly the same curves: their variances are not
## identified, and the df of tests fall below 1. mgcv only warns ("repeated
## 1-d smooths"); semireg stops. User bases are exempt: different functions
## of the same coordinates are the user's decomposition (the parts of a
## spatial surface).
pm_sm_check_repeated <- function(sms) {
  sms <- Filter(function(sm) !inherits(sm, "user.smooth"), sms)
  if (length(sms) < 2) return(invisible())
  key <- vapply(sms, function(sm) paste(c(sort(sm$term), sm$by, sm$by.level), collapse = "\r"), "")
  rep_key <- unique(key[duplicated(key)])
  if (length(rep_key)) {
    labs <- vapply(sms[key == rep_key[1]], `[[`, "", "label")
    stop("The smooths ", paste(labs, collapse = " and "), " are of the same covariate(s): their curves cannot be ",
         "told apart (their variances are not identified). Keep one, or give them different 'by' variables.",
         call. = FALSE)
  }
  invisible()
}

## A syntactic name for a smooth block, not a column of the data.
pm_sm_name <- function(label, taken) {
  nm <- gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", label))
  while (nm %in% taken) nm <- paste0(nm, "_sm")
  nm
}

## The fixed terms that span the null space of a smooth (its fixed columns
## Xf on the data, from smooth2random()), with the intercept: the variables
## of the smooth (x1 + x2), then their interaction (x1*x2), then squares;
## times the 'by' variable (f + f:x for a factor, z + z:x for a numeric one).
pm_sm_fixed_terms <- function(sm, Xf, data) {
  v <- sm$term
  by <- if (sm$by != "NA") sm$by
  cands <- list(v)
  if (length(v) > 1) cands <- c(cands, list(c(v, attr(stats::terms(stats::as.formula(paste("~", paste(v, collapse = "*")))),
                                                     "term.labels"))))
  cands <- c(cands, list(c(cands[[length(cands)]], paste0("I(", v, "^2)"))))
  # the smallest fixed part first: the constant alone (the model's intercept; a
  # user basis with null = "constant", lvis) must not gain a slope because the
  # covariate's line also spans it (review-semireg-2 C2)
  cands <- c(list(character(0)), cands)
  spans <- function(trm) {
    f <- stats::as.formula(paste("~", if (length(trm)) paste(trm, collapse = " + ") else "1"))
    M <- stats::model.matrix(f, data)
    # each column relative to its own size: with an absolute floor (1e-8 *
    # max(1, |Xf|), before 2026-11-29) the tiny x:w column of a surface on
    # coordinates of order 1e-5 passed as spanned and was left out of the
    # fixed part
    r <- qr.resid(qr(M), Xf)
    all(apply(abs(r), 2, max) <= 1e-8 * pmax(apply(abs(Xf), 2, max), .Machine$double.xmin))
  }
  for (cand in cands) {
    trm <- if (is.null(by)) cand else c(by, if (length(cand)) paste0(by, ":", cand))
    if (spans(trm)) return(trm)
  }
  # coordinates far from 0 for their range make the polynomial columns
  # numerically collinear (the kit's large-origin case)
  far <- Filter(function(v) is.numeric(data[[v]]) && {
    r <- range(data[[v]], na.rm = TRUE)
    diff(r) > 0 && max(abs(r)) > 1e4 * diff(r)
  }, v)
  stop("Can't find the fixed part of the smooth ", sm$label,
       if (isTRUE(sm$pm_user_penalised)) {
         paste0(": the null space of its xt$penalty (the functions it leaves unpenalised) must be spanned by the ",
                "constant, the covariates, their interaction and squares (penalties of up to third differences); ",
                "use a penalty with such a null space")
       } else "; write it in the formula", ".",
       if (length(far)) paste0(" The coordinate(s) ", paste(far, collapse = ", "), " are far from 0 for their range, ",
                               "so their polynomial columns are numerically ill-conditioned: centre them (x - mean(x)) ",
                               "and translate xt$grid with them."), call. = FALSE)
}

## The random-effect design of the smooth blocks for new data (a named list
## of sparse matrices, in the order of the blocks).
pm_sm_predict <- function(smooths, newdata, blocks = names(smooths$maps)) {
  if (length(smooths$derived)) newdata <- pm_sm_derive(newdata, smooths$derived, smooths$levels)
  P <- list()
  out <- lapply(blocks, function(b) {
    parts <- lapply(smooths$maps[[b]], function(m) {
      k <- as.character(m$sm)
      if (is.null(P[[k]])) P[[k]] <<- mgcv::PredictMat(smooths$sms[[m$sm]], newdata)
      P[[k]] %*% m$A
    })
    Matrix::Matrix(do.call(cbind, parts), sparse = TRUE)
  })
  stats::setNames(out, blocks)
}

## The linear map A from a smooth's design Xd (PredictMat() on the data) to
## one of its random parts R (Xd A = R), used again for prediction. For a
## smooth with one penalty it is smooth2random()'s own transformation (the
## eigenvectors of the penalty times 1/sqrt(eigenvalues)), exact even when
## Xd is not of full rank on the data (fewer distinct covariate values than
## basis columns). Otherwise it is found by regression; a factor smooth (bs =
## "fs") has a copy of its base design per level, and when a level has too
## few distinct values the map is built from the base design (the same for
## every level).
pm_sm_map <- function(sm, Xd, R, r = NULL, j = 1L) {
  ok <- function(A) max(abs(as.matrix(Xd %*% A) - R)) <= 1e-8*max(1, max(abs(R)))
  # the exact map of the smooth's own representation: block j's trans.A (lvis,
  # pspline2d), or mgcv's trans.U/trans.D (one block); it holds off the data
  # too, where a map solved on the data's rows need not (wide bases)
  if (!is.null(r$trans.A) && length(r$trans.A) >= j) {
    A <- as.matrix(r$trans.A[[j]])
    if (nrow(A) == ncol(Xd) && ok(A)) return(A)
  }
  if (!is.null(r$trans.U) && length(r$rand) == 1 && ncol(r$trans.U) == ncol(Xd)) {
    A <- t(t(r$trans.U)*r$trans.D)[, seq_len(ncol(R)), drop = FALSE]
    if (ok(A)) return(A)
  }
  # solved on the data's rows: unique only when the basis has full column rank there
  if (qr(Xd)$rank == ncol(Xd)) {
    A <- tryCatch(qr.solve(Xd, R), error = function(e) NULL)
    if (!is.null(A) && ok(A)) return(A)
  }
  if (inherits(sm, "fs.interaction") && !is.null(sm$Xb)) {
    nl <- length(sm$flev)
    q <- ncol(R) %/% nl
    Rb <- Reduce(`+`, lapply(seq_len(nl), function(j) R[, (j - 1)*q + seq_len(q), drop = FALSE]))
    B <- tryCatch(qr.solve(sm$Xb, Rb), error = function(e) NULL)
    if (!is.null(B)) {
      A <- as.matrix(Matrix::kronecker(Matrix::Diagonal(nl), B))
      if (ok(A)) return(A)
    }
  }
  stop("The smooth ", sm$label, " cannot be set up: its basis is not of full rank on the data ",
       "(too few distinct covariate values for 'k'?).", call. = FALSE)
}

## ---- The own bases as mgcv smooths ----
##
## bs = "os": the O'Sullivan penalised spline of Wand and Ormerod (2008),
## as smZ(x, k) and Harezlak, Ruppert and Wand (2018): k interior knots at
## quantiles of the unique x (default 6, as smZ()), the range widened by
## 1% (xt = list(knots = <interior knots>, range = c(lo, hi)) sets them).
## bs = "ztps": the thin-plate basis of Ztps() for two covariates (k knots
## per axis; xt = list(knots = <two-column matrix>) sets the knots). Both give the design [1, x, Z] with the identity penalty
## on Z; in semireg() no constraint (the constant and x are the fixed part), so the
## random effects have exactly smZ()'s design; in other fitters mgcv's sum-to-zero
## constraint (pm_sm_constraint()). (Registered as S3 methods of
## mgcv's generics in NAMESPACE.)

#' @exportS3Method mgcv::smooth.construct os.smooth.spec
smooth.construct.os.smooth.spec <- function(object, data, knots) {
  x <- data[[object$term]]
  k <- if (object$bs.dim < 0) 6 else object$bs.dim
  k <- min(k, length(unique(x)) - 2)
  xt <- if (is.list(object$xt)) object$xt else list()
  intKnots <- if (!is.null(xt$knots)) sort(as.numeric(xt$knots)) else if (!is.null(knots[[object$term]]))
    knots[[object$term]] else stats::quantile(unique(x), seq(0, 1, length = k + 2)[-c(1, k + 2)])
  range.x <- if (!is.null(xt$range)) as.numeric(xt$range) else c(1.01*min(x) - 0.01*max(x), 1.01*max(x) - 0.01*min(x))
  Z <- ZOSull(x, intKnots = intKnots, range.x = range.x)
  q <- ncol(Z)
  object$X <- cbind(1, x, Z)
  object$S <- list(diag(c(0, 0, rep(1, q))))
  object$rank <- q
  object$null.space.dim <- 2
  object$C <- pm_sm_constraint(object$X)
  object$bs.dim <- ncol(object$X)
  object$df <- ncol(object$X)
  object$intKnots <- intKnots
  object$range.x <- range.x
  class(object) <- c("os.smooth", "mgcv.smooth")
  object
}

#' @exportS3Method mgcv::Predict.matrix os.smooth
Predict.matrix.os.smooth <- function(object, data) {
  x <- data[[object$term]]
  pm_os_range_check(x, object$range.x, object$term)
  cbind(1, x, ZOSull(x, intKnots = object$intKnots, range.x = object$range.x))
}

## The identifiability constraint of the own bases. They hold the constant (and x) unpenalised: semireg() takes
## that part as fixed terms (no constraint, pm_sm_build() sets pm_psp_state$semireg), so its random effects have
## smZ()'s design. Any other fitter (gam, bam, gamm, gamm4, scam, brms) gets mgcv's sum-to-zero constraint
## colSums(X), which it absorbs: without it the constant doubles the model's intercept, gam's REML counts one
## unpenalised column too many (curves 1e-4 off semireg's) and gamm, gamm4 and brms cannot fit
## (dev/review-splines-other-classes.md). 'constant' FALSE: the basis has no constant column (user, null "none").
pm_sm_constraint <- function(X, constant = TRUE) {
  if (!constant || isTRUE(pm_psp_state$semireg)) return(matrix(0, 0, ncol(X)))
  matrix(colSums(X), 1)
}

## The O'Sullivan B-spline basis is zero outside range.x (the boundary knots),
## so a curve there is only its linear part and its SE too: a silent wrong
## answer. Values outside stop, with the range and what to do. (The fit's
## own range.x is the data range widened by 1%.)
pm_os_range_check <- function(x, range.x, term) {
  out <- !is.na(x) & (x < range.x[1] | x > range.x[2])
  if (any(out)) {
    stop("'", term, "' = ", format(x[out][1], digits = 6), " is outside the range of the O'Sullivan basis [",
         format(range.x[1], digits = 6), ", ", format(range.x[2], digits = 6), "]: the smooth is not defined ",
         "there. Predict within the data, or fit with s(", term, ", bs = \"os\", xt = list(range = c(lo, hi))) ",
         "covering the values.", call. = FALSE)
  }
  invisible(TRUE)
}

#' @exportS3Method mgcv::smooth.construct ztps.smooth.spec
smooth.construct.ztps.smooth.spec <- function(object, data, knots) {
  if (length(object$term) != 2) stop("bs = \"ztps\" is for two covariates.", call. = FALSE)
  x <- as.matrix(as.data.frame(data[object$term]))
  k <- if (object$bs.dim < 0) 10 else object$bs.dim
  kn0 <- if (is.list(object$xt) && !is.null(object$xt$knots)) as.matrix(object$xt$knots)
  Z <- if (is.null(kn0)) Ztps(x, k = k) else Ztps(x, knots = kn0)
  kn <- attr(Z, "knots")
  Z <- unclass(as.matrix(Z))
  q <- ncol(Z)
  object$X <- cbind(1, x, Z)
  object$S <- list(diag(c(0, 0, 0, rep(1, q))))
  object$rank <- q
  object$null.space.dim <- 3
  object$C <- pm_sm_constraint(object$X)
  object$bs.dim <- ncol(object$X)
  object$df <- ncol(object$X)
  object$ztps_k <- k
  object$ztps_knots <- kn
  class(object) <- c("ztps.smooth", "mgcv.smooth")
  object
}

#' @exportS3Method mgcv::Predict.matrix ztps.smooth
Predict.matrix.ztps.smooth <- function(object, data) {
  x <- as.matrix(as.data.frame(data[object$term]))
  Z <- unclass(as.matrix(Ztps(x, k = object$ztps_k, knots = object$ztps_knots)))
  cbind(1, x, Z)
}

## bs = "user": a basis of the user's own. xt = list(basis = <function>) (or
## xt = <function>): a function of the covariate(s), one argument per
## covariate in the order of s(), returning a matrix with one row per value.
## Its columns get iid random coefficients with one variance (as a matrix in
## smoothZ); the fixed part is the constant and the covariate(s), added to
## the formula as for bs = "os" (xt$null = "constant": the constant only;
## "none": no fixed part). The function is checked when the smooth is set up
## (pm_user_basis_check()) and its values again at prediction.

#' @exportS3Method mgcv::smooth.construct user.smooth.spec
smooth.construct.user.smooth.spec <- function(object, data, knots) {
  xt <- if (is.function(object$xt)) list(basis = object$xt) else object$xt
  f <- if (is.list(xt)) xt$basis
  if (!is.function(f)) {
    stop("bs = \"user\" needs the basis function: s(x, bs = \"user\", xt = list(basis = function(x) ...)).",
         call. = FALSE)
  }
  null <- if (is.list(xt) && !is.null(xt$null)) xt$null else if (is.list(xt) && !is.null(xt$penalty)) "none" else
    "linear"
  if (!null %in% c("linear", "constant", "none")) {
    stop("xt$null of bs = \"user\" must be \"linear\", \"constant\" or \"none\".", call. = FALSE)
  }
  x <- lapply(object$term, function(v) data[[v]])
  # the penalty is checked once, before the basis (its messages first); its size against the basis after
  P <- pm_user_penalty(if (is.list(xt)) xt$penalty, NULL, null, object$term)
  B <- pm_user_basis_check(f, x, object$term, null)
  object$pm_ends_ok <- attr(B, "ends_ok")
  attr(B, "ends_ok") <- NULL
  N <- pm_user_null(x, null)
  if (is.null(P)) {
    P <- structure(diag(ncol(B)), rank = ncol(B))
  } else if (ncol(P) != ncol(B)) {
    stop("xt$penalty of s(", paste(object$term, collapse = ", "), ", bs = \"user\") is ", ncol(P), " x ", ncol(P),
         " but the basis has ", ncol(B), " columns: one row and column per basis column.", call. = FALSE)
  }
  object$pm_user_penalised <- is.list(xt) && !is.null(xt$penalty)
  object$X <- cbind(N, B)
  # the penalty of the basis columns: iid coefficients (the identity) unless xt$penalty is given; its null space
  # becomes fixed terms through smooth2random() (pm_sm_fixed_terms()), as for mgcv's own bases
  object$S <- list(as.matrix(Matrix::bdiag(matrix(0, ncol(N), ncol(N)), P)))
  object$rank <- attr(P, "rank")
  object$null.space.dim <- ncol(N) + ncol(B) - attr(P, "rank")
  object$C <- pm_sm_constraint(object$X, pm_user_has_constant(N, B, P))
  object$bs.dim <- ncol(object$X)
  object$df <- ncol(object$X)
  object$user_basis <- f
  object$user_null <- null
  object$user_ncol <- ncol(B)
  class(object) <- c("user.smooth", "mgcv.smooth")
  object
}

#' @exportS3Method mgcv::Predict.matrix user.smooth
Predict.matrix.user.smooth <- function(object, data) {
  x <- lapply(object$term, function(v) data[[v]])
  lab <- paste0("s(", paste(object$term, collapse = ", "), ", bs = \"user\")")
  B <- tryCatch(pm_user_basis_value(object$user_basis, x),
                error = function(e) stop("The basis function of ", lab, " failed at the values to predict: ",
                                         conditionMessage(e), call. = FALSE))
  if (nrow(B) != length(x[[1]]) || ncol(B) != object$user_ncol || any(!is.finite(B))) {
    stop("The basis function of ", lab, " did not give ", object$user_ncol, " finite columns with a row per value ",
         "at the values to predict.", call. = FALSE)
  }
  cbind(pm_user_null(x, object$user_null), B)
}

## Whether the unpenalised part of a user basis (its null part N and the basis directions B v the penalty leaves
## alone, P v = 0) holds the constant: then it doubles the model's intercept outside semireg() and needs mgcv's
## constraint (pm_sm_constraint()); e.g. B-splines, which sum to 1, with a difference penalty.
pm_user_has_constant <- function(N, B, P) {
  if (ncol(N)) return(TRUE)                                  # null = "linear" or "constant": the constant itself
  if (attr(P, "rank") >= ncol(P)) return(FALSE)
  e <- eigen(P, symmetric = TRUE)
  U <- B %*% e$vectors[, e$values <= 1e-8 * max(abs(e$values), 1), drop = FALSE]
  one <- rep(1, nrow(B))
  r <- qr.resid(qr(U), one)
  sum(r^2) <= 1e-10 * length(one)
}

## The fixed part of a user basis: the constant and the covariates, the
## constant, or nothing.
pm_user_null <- function(x, null) {
  n <- length(x[[1]])
  switch(null, linear = cbind(1, do.call(cbind, x)), constant = matrix(1, n, 1), none = matrix(0, n, 0))
}

## The penalty of a user basis's columns (xt$penalty): a symmetric positive
## semi-definite matrix of the basis's size, e.g. crossprod(diff(diag(k),
## differences = 2)) for a P-spline; without it the identity (iid
## coefficients). Its null space (functions not penalised, e.g. straight
## lines) is fitted as fixed effects, so the basis must not also get a fixed
## part from xt$null: with a penalty xt$null is "none" (the default then).
## NULL without a penalty (the caller uses the identity); its size is checked
## against the basis by the caller.
pm_user_penalty <- function(P, k, null, term) {
  lab <- paste0("s(", paste(term, collapse = ", "), ", bs = \"user\")")
  if (is.null(P)) return(NULL)
  if (inherits(P, "Matrix")) P <- as.matrix(P)
  if (!is.matrix(P) || !is.numeric(P) || any(!is.finite(P)) || nrow(P) != ncol(P)) {
    stop("xt$penalty of ", lab, " must be a finite numeric square matrix (one row and column per basis ",
         "column).", call. = FALSE)
  }
  if (null != "none") {
    stop("With xt$penalty, the fixed part of ", lab, " is the penalty's null space (e.g. the straight line of a ",
         "second-difference penalty): leave out xt$null or set it to \"none\".", call. = FALSE)
  }
  sc <- max(abs(P))
  if (sc == 0 || max(abs(P - t(P))) > 1e-8 * sc) {
    stop("xt$penalty of ", lab, " must be symmetric and not zero.", call. = FALSE)
  }
  P <- (P + t(P))/2
  ev <- eigen(P, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < -1e-8 * max(ev)) {
    stop("xt$penalty of ", lab, " must be positive semi-definite (smallest eigenvalue ", signif(min(ev), 3), ").",
         call. = FALSE)
  }
  r <- sum(ev > 1e-8 * max(ev))
  if (r < 2) stop("xt$penalty of ", lab, " penalises fewer than 2 directions: nothing to smooth.", call. = FALSE)
  structure(P/sc, rank = r)
}

## The user's basis at x, as a numeric matrix (a sparse Matrix or a data frame
## is converted; for one value a vector is one row).
pm_user_basis_value <- function(f, x) {
  B <- do.call(f, unname(x))
  if (inherits(B, "Matrix") || is.data.frame(B)) B <- as.matrix(B)
  if (is.null(dim(B)) && is.numeric(B) && length(x[[1]]) == 1) B <- matrix(B, 1)
  if (!is.matrix(B) || !is.numeric(B)) stop("it must return a numeric matrix.", call. = FALSE)
  matrix(as.numeric(B), nrow(B), ncol(B))
}

## The checks of a user basis on the data, before the fit. Each stops with
## what is wrong and how to put it right:
##   1. the function runs on the data and returns a numeric matrix, a row per
##      value, at least one column, finite values;
##   2. the same values twice (no random numbers);
##   3. a row depends on its own covariate value only, not on the data set:
##      the rows of part of the data in another order, and of a single value
##      (as at prediction), equal those of the whole data (knots or a range
##      taken from the data fail here: prediction would use other ones);
##   4. the columns, with the fixed part, are linearly independent;
## and a warning when the function fails just beyond the ends of the data
## (slopes there, semipred(deriv = ), need it).
pm_user_basis_check <- function(f, x, term, null) {
  lab <- paste0("s(", paste(term, collapse = ", "), ", bs = \"user\")")
  fail <- function(...) stop("The basis function of ", lab, " ", ..., call. = FALSE)
  n <- length(x[[1]])
  B <- tryCatch(pm_user_basis_value(f, x), error = function(e) fail("failed on the data: ", conditionMessage(e)))
  if (nrow(B) != n) fail("must return a matrix with a row per value (", n, " rows), not ", nrow(B), ".")
  if (ncol(B) < 1) fail("returned no columns.")
  bad <- !is.finite(B)
  if (any(bad)) {
    i <- which(rowSums(bad) > 0)[1]
    fail("returned NA or infinite values (first at ", paste(term, "=", vapply(x, function(v) format(v[i]), ""),
                                                            collapse = ", "), ").")
  }
  same <- function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-8, check.attributes = FALSE))
  if (!same(pm_user_basis_value(f, x), B)) fail("gave different values on two calls (random numbers?).")
  # part of the data, in reverse order, without the smallest and largest
  # values of the first covariate; and a single value
  o <- order(x[[1]])
  cut <- max(1L, floor(n/10))
  part <- rev(o[(cut + 1):max(cut + 1, n - cut)])
  one <- o[ceiling(n/2)]
  for (idx in list(part, one)) {
    Bi <- tryCatch(pm_user_basis_value(f, lapply(x, function(v) v[idx])), error = function(e) e)
    if (inherits(Bi, "error")) {
      fail("failed on ", if (length(idx) == 1) "a single value (as at prediction)" else "part of the data", ": ",
           conditionMessage(Bi))
    }
    if (!identical(dim(Bi), c(length(idx), ncol(B)))) {
      fail("must return a matrix with a row per value and the same ", ncol(B), " columns for any number of values; ",
           "for ", length(idx), " value", if (length(idx) > 1) "s", " it returned ", nrow(Bi), " x ", ncol(Bi),
           if (length(idx) == 1) " (keep one row for one value, e.g. matrix(..., nrow = length(x)))", ".")
    }
    if (!same(Bi, B[idx, , drop = FALSE])) {
      fail("depends on the data it is given: the rows for the same values differ when it is evaluated on part ",
           "of the data", if (length(idx) == 1) " (one value, as at prediction)", ". Fix the knots and range in the ",
           "function, e.g. function(x) ZOSull(x, intKnots = c(...), range.x = c(lo, hi)).")
    }
  }
  rank_of <- function(M) {
    nrm <- sqrt(colSums(M^2))
    qr(sweep(M, 2, ifelse(nrm > 0, nrm, 1), "/"), tol = 1e-7)$rank
  }
  # Columns that are linearly dependent, or more columns than observations
  # (a spatial basis on a grid with missing plots), are allowed: the penalty
  # (iid coefficients) keeps the fit defined; lme4's Lambda'Z'Z Lambda + I is
  # positive definite for any Z. The fixed part must not lie in the basis's
  # span, which can be judged only when the basis leaves room for it on the data.
  rB <- rank_of(B)
  N <- pm_user_null(x, null)
  if (ncol(N) && rB + ncol(N) <= n && rank_of(cbind(N, B)) < rB + ncol(N)) {
    # the constant in the basis's span: only null = "none" helps; the
    # straight line only: null = "constant"
    # (against the basis's rank, not its columns: with dependent columns the
    # count always says "the constant"; review-semireg-bases)
    with_const <- rank_of(cbind(1, B)) < rB + 1
    lin <- paste0("a linear function of ", paste(term, collapse = ", "), "; the constant is not")
    fail("has columns in the span of the fixed part (", if (with_const) "the constant" else lin,
         "): remove them, or set xt = list(basis = ..., null = ", if (with_const) "\"none\"" else "\"constant\"", ").")
  }
  # just beyond the ends of the data (the slopes of semipred(deriv = ))
  ends <- lapply(x, function(v) { rg <- range(v); rg + c(-1, 1)*1e-4*max(diff(rg), 1e-8) })
  ok <- tryCatch({
    Be <- pm_user_basis_value(f, ends)
    nrow(Be) == 2 && ncol(Be) == ncol(B) && all(is.finite(Be))
  }, error = function(e) FALSE)
  # (a basis defined only at the data's points, e.g. a lookup on a field grid:
  # recorded; semipred(deriv = ) says so when slopes are asked for)
  attr(B, "ends_ok") <- ok
  B
}
