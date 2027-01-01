## Argument checks with messages that say what to type instead.

## The p-value adjustment method, matched in any letter case ("Tukey" ->
## "tukey", "bh" -> "BH"). 'tukey = FALSE' where only p.adjust() methods work.
## 'adj' and the deprecated 'pairwise' of predictmeans() (2026-12-07): NULL 'adj' (the default) = no comparisons
## asked for; a method ("none", "tukey", ...) = compare the pairs with that adjustment. 'pairwise' TRUE = adj "none"
## when no 'adj'; FALSE = the p-value matrices and letters not shown. A logical 'adj' is a 1.x positional
## 'pairwise'. The deprecation is said once per session. list(adj, pw, given): 'given' = comparisons asked for.
pm_adj_args <- function(adj, pw) {
  if (is.logical(adj) && length(adj) == 1 && !is.na(adj) && is.null(pw)) {
    pw <- adj
    adj <- NULL
  }
  if (!is.null(pw)) {
    if (!(is.logical(pw) && length(pw) == 1 && !is.na(pw))) stop("'pairwise' must be TRUE, FALSE or NULL.", call. = FALSE)
    if (!isTRUE(pm_once$pairwise)) {
      pm_once$pairwise <- TRUE
      message("'pairwise' is deprecated: ", if (pw) "adj = \"none\" (or another method) compares the pairs." else
              if (is.null(adj)) "without 'adj' (the default) no pairs are compared." else
              "with 'adj' the pairs are compared; pairwise = FALSE only leaves out the p-value matrices and letters.")
    }
  }
  list(adj = adj, pw = pw, given = !is.null(adj) || isTRUE(pw))
}

pm_match_adj <- function(adj, tukey = TRUE, westfall = FALSE) {
  # "westfall" (step-down permutation max-|t|) where a permlist can be given
  choices <- c("none", if (tukey) "tukey", "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr",
               "sidak", "scheffe", "mvt", if (westfall) "westfall")
  hit <- if (is.character(adj) && length(adj) == 1) choices[tolower(choices) == tolower(adj)] else character(0)
  if (length(hit) == 0) {
    stop("'adj' must be one of ", paste0('"', choices, '"', collapse = ", "), ", not ",
         paste(deparse(adj), collapse = ""), ".", call. = FALSE)
  }
  hit
}

## 'modelterm' is one string: fixed-effect variables of the model joined by
## ":" ("A", "A:B"). It need not be a term of the model: any combination of
## its factors gives means (Kmatrix() says which variables exist).
pm_check_modelterm <- function(model, modelterm) {
  if (!is.character(modelterm) || length(modelterm) != 1 || is.na(modelterm) || !nzchar(modelterm)) {
    stop("'modelterm' must be one character string such as \"A\" or \"A:B\".", call. = FALSE)
  }
  invisible(modelterm)
}

## 'modelterm' as the package uses it: its parts as the model's formula spells them. Spaces around ":" and
## backticks are dropped ("A : B", "`Trt level`"), and a variable that the formula has only as a factor
## ("dose" in y ~ factor(dose)) is given that label. Every front end with a 'modelterm' reads it here.
pm_modelterm_arg <- function(model, modelterm) {
  pm_check_modelterm(model, modelterm)
  tt <- tryCatch(stats::terms(model), error = function(e) NULL)
  labs <- if (!is.null(tt)) rownames(attr(tt, "factors"))
  known <- c(labs, if (!is.null(tt)) all.vars(tt))
  heads <- c("factor", "as.factor", "ordered", "as.ordered")
  one <- function(p) {
    if (!p %in% known) p <- trimws(p)
    if (grepl("^`.+`$", p) && substr(p, 2, nchar(p) - 1) %in% known) p <- substr(p, 2, nchar(p) - 1)
    if (p %in% labs) return(p)
    hit <- Filter(function(l) {
      e <- tryCatch(str2lang(l), error = function(err) NULL)
      is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% heads && identical(all.vars(e), p)
    }, labs)
    if (length(hit) == 1 && !grepl(":", hit, fixed = TRUE)) hit else p       # (factor(x, levels = 1:3): no term label)
  }
  paste(vapply(strsplit(modelterm, ":", fixed = TRUE)[[1]], one, ""), collapse = ":")
}

## Curves and slopes keep the name the user gave a factor of 'modelterm' ("dose" for factor(dose)) in the columns and
## settings of the result (as 2.0.2); the calculation and the advice use the formula's (pm_modelterm_arg()).
## pm_typed_vars(): the names given, named by the formula's, where they differ. pm_as_typed(): the result with them.
pm_typed_vars <- function(given, modelterm) {
  a <- strsplit(modelterm, ":", fixed = TRUE)[[1]]
  b <- gsub("^`(.+)`$", "\\1", trimws(strsplit(given, ":", fixed = TRUE)[[1]]))
  if (length(a) != length(b)) return(NULL)
  stats::setNames(b, a)[a != b]
}

pm_as_typed <- function(out, typed) {
  if (!length(typed)) return(out)
  to <- function(x) { i <- match(x, names(typed)); ifelse(is.na(i), x, typed[i]) }
  for (e in intersect(c("means", "slopes", "pairs", "pred_df"), names(out))) {
    if (is.data.frame(out[[e]])) names(out[[e]]) <- to(names(out[[e]]))
  }
  if (is.data.frame(attr(out, "plot_data"))) names(attr(out, "plot_data")) <- to(names(attr(out, "plot_data")))
  out$settings$modelterm <- paste(to(strsplit(out$settings$modelterm, ":", fixed = TRUE)[[1]]), collapse = ":")
  out
}

## 'trans' is a function (or NULL): a name in quotes failed later, inside the back-transformation.
pm_trans_arg <- function(trans) {
  if (!is.null(trans) && !is.function(trans)) {
    stop("'trans' must be a function, e.g. trans = exp",
         if (is.character(trans)) paste0(" (without quotes, not \"", trans[1], "\")"), ".", call. = FALSE)
  }
  invisible(trans)
}

## A fitted model, not data: a data frame, vector or formula given as 'model' stops here with what to give.
pm_check_model <- function(model) {
  if (is.null(model) || is.data.frame(model) || is.atomic(model) || is.function(model) || inherits(model, "formula")) {
    stop("'model' must be a fitted model, e.g. from lm() or lmer(), not ",
         if (is.null(model)) "NULL" else paste0("a ", class(model)[1], " object"), ".", call. = FALSE)
  }
  invisible(model)
}

## 'ctrmatrix' over the means 'levs' as a numeric matrix with one column per mean, for contrastmeans(), pm_joint()
## and their routes for a saved result. It may be
##   a matrix or numeric vector (one contrast), its columns named by level (levels not given: weight 0) or one per
##     mean in their order; a data frame of such columns; a list of such vectors, one contrast each (its names: the
##     contrasts');
##   the name of a family of contrast_family() ("trt.vs.ctrl", "poly", ...): made from 'src', the Kmatrix() or
##     predictmeans() result the means come from.
## The attributes of contrast_family(by = ) (the families of the adjustment) are kept.
## 'arg', 'means': the argument's name and what the columns are, for the messages (semipred(contr = ): curves).
pm_ctrmatrix_arg <- function(ctrmatrix, levs, src = NULL, ctrnames = NULL, arg = "ctrmatrix", means = "means") {
  families <- eval(formals(contrast_family)$family)
  if (is.character(ctrmatrix) && length(ctrmatrix) == 1 && ctrmatrix %in% families) {
    ctrmatrix <- contrast_family(if (is.null(src)) levs else src, ctrmatrix)
  }
  is_list <- is.list(ctrmatrix) && !is.data.frame(ctrmatrix)
  if (is_list && length(ctrmatrix) && all(vapply(ctrmatrix, is.numeric, logical(1)))) {
    nms <- names(ctrmatrix)
    ctrmatrix <- do.call(rbind, lapply(unname(ctrmatrix), pm_ctrmatrix_arg, levs = levs, arg = arg, means = means))
    if (nrow(ctrmatrix) == length(nms)) rownames(ctrmatrix) <- nms
  }
  if (is.data.frame(ctrmatrix)) ctrmatrix <- as.matrix(ctrmatrix)
  if (!is.numeric(ctrmatrix) || !length(ctrmatrix) || anyNA(ctrmatrix)) {
    stop("'", arg, "' must be a numeric matrix (one row per contrast), a vector or a list of vectors, without missing ",
         "values, or one of the families ", paste0("\"", families, "\"", collapse = ", "),
         " (see ?contrast_family).", call. = FALSE)
  }
  fam <- attributes(ctrmatrix)[c("family", "family_by")]
  if (is.null(dim(ctrmatrix))) ctrmatrix <- matrix(ctrmatrix, nrow = 1, dimnames = list(NULL, names(ctrmatrix)))
  cn <- colnames(ctrmatrix)
  if (any(cn %in% levs) && (!all(cn %in% levs) || anyDuplicated(cn))) {        # (never by position then: wrong signs)
    bad <- unique(c(setdiff(cn, levs), cn[duplicated(cn)]))
    stop("'", arg, "': ", paste0("'", bad, "'", collapse = ", "), if (all(cn %in% levs)) " is given twice" else
         paste0(if (length(bad) > 1) " are not levels" else " is not a level", " of the ", means, ": ",
                paste(levs, collapse = ", ")), ". Name every weight by its level, or give one weight for each of the ",
                means, ", ",
         "in this order, without names.", call. = FALSE)
  }
  if (!is.null(cn) && all(cn %in% levs)) {
    full <- matrix(0, nrow(ctrmatrix), length(levs), dimnames = list(rownames(ctrmatrix), levs))
    full[, cn] <- ctrmatrix
    ctrmatrix <- full
  } else if (ncol(ctrmatrix) != length(levs)) {
    stop("'", arg, "' must have one column for each of the ", length(levs), " ", means, ": ",
         paste(levs, collapse = ", "),
         ".", call. = FALSE)
  } else {
    colnames(ctrmatrix) <- levs
  }
  if (!is.null(ctrnames)) rownames(ctrmatrix) <- ctrnames
  attr(ctrmatrix, "family") <- fam$family
  attr(ctrmatrix, "family_by") <- fam$family_by
  ctrmatrix
}

## A combination of factors that is not a term of the model: its means are
## what the model implies for it, the sum of the effects of its parts.
pm_note_not_a_term <- function(model, modelterm) {
  tt <- tryCatch(if (inherits(model, "clm")) pm_clm_all_terms(model) else stats::terms(model), error = function(e) NULL)
  labs <- if (!is.null(tt)) attr(tt, "term.labels")
  if (is.null(labs)) return(invisible(NULL))
  if (!all(pm_term_vars(strsplit(modelterm, ":", fixed = TRUE)[[1]]) %in% all.vars(tt))) return(invisible(NULL))  # (Kmatrix() stops)
  key <- function(x) vapply(strsplit(x, ":", fixed = TRUE), function(v) paste(sort(pm_term_vars(v)), collapse = ":"), "")
  if (key(modelterm) %in% key(labs)) return(invisible(NULL))
  # (part of a larger term, or its factors inside one call, interaction(A, B): they do interact)
  mv <- pm_term_vars(strsplit(modelterm, ":", fixed = TRUE)[[1]])
  inside <- function(l) all(mv %in% all.vars(tryCatch(str2lang(l), error = function(e) NULL)))
  if (any(vapply(labs, inside, logical(1)))) return(invisible(NULL))
  message("'", modelterm, "' is not a term of the model: its factors do not interact there, so these means are the ",
          "sums of their effects (the differences between the levels of one factor are the same at every level ",
          "of the others).")
  invisible(NULL)
}

## A term of the formula that cannot be evaluated for the values the means need (model.frame() of the reference grid
## stopped with 'e'): interaction(A, B) with a combination that has no data or a numeric variable, cut(x, 3) for 'x'.
pm_grid_stop <- function(e, terms, newdata, xlev) {
  bad <- Filter(function(v) {
    l <- deparse1(v)
    if (!is.call(v) || l %in% names(newdata)) return(FALSE)
    x <- tryCatch(suppressWarnings(eval(v, newdata, environment(terms))), error = function(e) NULL)
    is.null(x) || (l %in% names(xlev) && !all(as.character(x) %in% c(xlev[[l]], NA)))
  }, as.list(attr(terms, "variables"))[-1])
  if (!length(bad)) stop(e)
  bad <- bad[[1]]
  v <- all.vars(bad)
  num <- vapply(v, function(v) is.numeric(newdata[[v]]), logical(1))   # (the model has a class for each value)
  v <- vapply(v, function(v) deparse1(as.name(v), backtick = TRUE), "")
  crossed <- identical(bad[[1]], quote(interaction))
  stop("The term ", deparse1(bad), " of the formula cannot be evaluated for these means (", conditionMessage(e), "). ",
       if (crossed) paste0("Give the factors themselves, ",
                           paste(ifelse(num, paste0("factor(", v, ")"), v), collapse = " * "),
                           ": the means are then over the combinations that have data.") else
         paste0("Make it a column of the data (data$f <- ", deparse1(bad), "), use that column in the formula and refit: ",
                "the means are then those of its levels."), call. = FALSE)
}

## The df of a term from a set of df by term ('one_df', named by term label):
## the term's own df; for a combination of variables that is not a term of
## the model (A:B in y ~ A + B), the smallest df of the model's terms made of
## its variables. NULL when no term of the model is made of them.
pm_term_df <- function(one_df, term) {
  vars_of <- function(x) strsplit(x, ":", fixed = TRUE)
  d <- one_df[intersect(term, names(one_df))]
  if (length(d)) return(min(unname(d)))
  tv <- unique(pm_term_vars(unlist(vars_of(term))))
  labs <- setdiff(names(one_df), "(Intercept)")
  inside <- vapply(vars_of(labs), function(v) all(pm_term_vars(v) %in% tv), logical(1))
  if (!any(inside)) return(NULL)
  min(unname(one_df[labs[inside]]))
}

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

## A model of an intercept only has no term for permmodels() or bootmodels() to test (they failed later, with a message
## about matrices). semireg() fits: their smooths are not tested there, and their own message says so.
pm_check_terms <- function(model, fun) {
  tt <- if (!inherits(model, "semerMod")) tryCatch(pm_fixed_terms(model), error = function(e) NULL)
  if (inherits(model, "gam") && inherits(model$pterms, "terms")) tt <- model$pterms       # (without the smooths)
  if (!is.null(tt) && !length(attr(tt, "term.labels"))) {
    stop(fun, " tests the ", if (inherits(model, "gam")) "parametric ", "terms of the fixed part of a model; this one ",
         "has only an intercept.", call. = FALSE)
  }
  invisible(model)
}
