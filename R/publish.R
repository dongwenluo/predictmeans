## pm_publish(): a table for a paper, made from a result (design: dev/review-publish.md). This file is the model:
## it reads the numbers of the result and stores them unrounded, with their roles, header structure and notes.
## It computes no statistic. The views (R/publish-views.R) turn it into text, LaTeX, Markdown or a flextable.

#' Tables for a Paper
#'
#' @description
#' \code{pm_publish()} turns a result into a table for a paper or report, typeset for LaTeX/PDF, Word (through
#' \pkg{flextable} or Markdown) or the console, so no number is copied by hand. Every number is read from the
#' result (its \code{means}, \code{pairs}, \code{contrasts}, or the table of \code{anova()} or \code{varcomp()});
#' nothing is computed again, so the table always agrees with \code{print()} and \code{tidy()}. The notes under the
#' table say what the numbers are (scale, df method, letters, SED/LSD, back-transformation) and carry the cautions
#' of \code{\link{advice}()}.
#'
#' The object holds the content only (numbers, roles, headers, notes); how it looks is decided when it is drawn:
#' \code{print()} (plain text), \code{format(x, "latex")}, \code{format(x, "markdown")},
#' \code{flextable::as_flextable(x)} (Word, PowerPoint), and in R Markdown or Quarto a chunk that returns the table
#' gives LaTeX for a PDF and Markdown otherwise. A chunk that returns a result itself (e.g. \code{pm}) shows its
#' \code{pm_publish()} tables the same way: every table \code{print()} shows (the ANOVA and the coefficients of
#' \code{permmodels()}, the slopes and their pairs of \code{pm_slopes()}, the class probabilities of an ordinal
#' fit, the pairs with their equivalence tests when only \code{equivalence} is given), with the advice once; a result
#' that \code{pm_publish()} cannot set (curves of more than 20 points without \code{at}, a surface) shows the
#' console view. Results of Bayesian fits give the same tables with the posterior median, SD, credible limits and pd.
#' \code{options(predictmeans.knit = "console")} gives the console view of \code{print()} for every result.
#' @param x A result of \code{\link{predictmeans}}, \code{\link{contrastmeans}}, \code{\link{semipred}},
#'   \code{\link{covariatemeans}}, \code{\link{pm_slopes}}, \code{\link{pm_joint}}, \code{\link{se_ranef}},
#'   \code{\link{permmodels}} (also \code{bootmodels()}), \code{\link{varcomp}},
#'   \code{\link{heritability}}, \code{\link{R2_model}} (in percent, as printed), \code{\link{pm_fa}},
#'   \code{\link{pm_equation}}
#'   (\code{type = "fitted"} or \code{"by"}), or an \code{anova()} table (of a model fitted with lme4: the
#'   package's own table; of a \code{\link{semireg}} fit).
#' @param table For \code{predictmeans()} results: \code{"means"} (the default), \code{"pairs"} (the pairwise
#'   comparisons: difference, SE, df, limits, p-values) or \code{"probs"} (the class probabilities of an ordinal fit);
#'   for curves \code{"means"}, \code{"pairs"} (with \code{contr}) or \code{"slopes"} (\code{semipred(deriv = )});
#'   for \code{pm_slopes()} \code{"slopes"} or \code{"pairs"}; for \code{permmodels()} \code{"anova"} or
#'   \code{"coefficients"}; for \code{anova()} of a \code{semireg()} fit \code{"fixed"} or \code{"smooth"}; for
#'   \code{pm_fa()} \code{"genotypes"}, \code{"sites"} or \code{"correlation"}.
#' @param layout For means: \code{"auto"} (the default): one factor long (one row per mean); two factors and no
#'   \code{atvar} wide (the first factor of \code{modelterm} down, the second across, the SE, SED and LSD in rows
#'   under the means, as a Genstat table of means); with \code{atvar} nested: the \code{atvar} factors (in the
#'   order given) are the outer row blocks, the other factors the rows within them, as the letters compare means
#'   within each block; more factors, or back-transformed means (the wide grid holds one scale), long.
#'   \code{"long"} or \code{"wide"} force one (wide needs two factors).
#' @param digits Decimals: one number for all estimates (2 by default; p-values have 3, df 1), or a named vector
#'   by role, e.g. \code{c(estimate = 1, std.error = 2, p.value = 4)}. The numbers are stored unrounded; the views
#'   round them.
#' @param caption The caption (title) of the table.
#' @param at For \code{semipred()} and \code{covariatemeans()} results: the covariate values whose means make the
#'   rows; they must be values of the result's grid (give \code{at} to the call that made it for other values).
#' @param ... Not used.
#' @return An object of class \code{pm_publish}: a list with \code{rows} (row headers), \code{cols} (column keys,
#'   labels, roles, scales and spanning headers), \code{cells} (row, column, unrounded value, letters),
#'   \code{digits}, \code{notes} (kind and text), \code{caption} and \code{styling}.
#' @details
#' Letters are those of the result (column \code{group} of \code{means}): superscripts by default, a column with
#' \code{print(x, letters = "column")}. A result without letters (no comparisons asked for, or more than 100
#' means) gives a table without letters. Means that cannot be estimated print as an en dash, with a note.
#' Back-transformed means are shown with their limits next to the model-scale means; SE, SED and LSD stay on the
#' model scale (a note says so).
#'
#' The note kinds: \code{scale}, \code{covariate} (the values the other covariates are held at),
#' \code{back_transform}, \code{df}, \code{letters}, \code{sed_lsd},
#' \code{adjustment}, \code{observed_cells}, \code{not_estimable}, \code{advice} (each line of
#' \code{advice(x)}) and \code{user} (\code{\link{pm_publish_note}}).
#' @seealso \code{\link{pm_publish_views}} (drawing the table), \code{\link{pm_publish_header}} (changing labels,
#'   digits, notes, caption; merging and stacking tables; numbers in the text with \code{pm_inline()}),
#'   \code{\link{pm_equation}} (the model as equations), \code{\link{pm_figure}} (figures)
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#' pm <- predictmeans(fm, "nitro:Variety", adj = "tukey")
#' summary(pm)
#' pm_publish(pm)                                   # wide: nitro down, Variety across
#' pm_publish(predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey"))   # nested
#' pm_publish(pm, layout = "long", digits = 1)
#' print(pm_publish(predictmeans(fm, "nitro", adj = "tukey")), letters = "column")
#' format(pm_publish(predictmeans(fm, "nitro", adj = "tukey")), "latex")
#' @export
pm_publish <- function(x, ...) UseMethod("pm_publish")

#' @export
pm_publish.default <- function(x, ...) {
  stop("pm_publish() takes a result of predictmeans(), contrastmeans(), semipred(), covariatemeans(), pm_slopes(), ",
       "pm_joint(), se_ranef(), permmodels(), pm_equation(), varcomp(), heritability(), R2_model(), pm_fa() or an ",
       "anova table; not an object of class '", class(x)[1], "'.", call. = FALSE)
}

## The decimals of each role: 'digits' a number (estimates) or a named vector (roles); p-values 3, df 1.
pm_publish_digits_of <- function(digits) {
  out <- c(estimate = 2, std.error = 2, conf.low = 2, conf.high = 2, sed = 2, lsd = 2, statistic = 2, vcov = 2,
           p.value = 3, df = 1)
  if (is.null(names(digits))) {
    if (length(digits) != 1 || !is.numeric(digits) || is.na(digits) || digits < 0) {
      stop("'digits' must be one number of decimals or a named vector by role, e.g. c(estimate = 1).", call. = FALSE)
    }
    out[setdiff(names(out), c("p.value", "df"))] <- digits
    return(out)
  }
  bad <- setdiff(names(digits), names(out))
  if (length(bad)) stop("'digits' has no role ", paste(bad, collapse = ", "), "; the roles: ",
                        paste(names(out), collapse = ", "), ".", call. = FALSE)
  out[names(digits)] <- digits
  out
}

## A pm_publish object from its parts (one place: every reader ends here).
pm_publish_new <- function(rows, head, cols, cells, notes, digits, caption = NULL, type, settings = NULL) {
  if (!is.null(caption) && (!is.character(caption) || length(caption) != 1)) {
    stop("'caption' must be one string.", call. = FALSE)
  }
  values <- attr(notes, "values")
  attr(notes, "values") <- NULL
  structure(list(rows = rows, head = head, cols = cols, cells = cells, digits = pm_publish_digits_of(digits),
                 notes = notes, note_values = values, caption = caption, type = type, settings = settings,
                 styling = list(labels = character(0), notes = character(0))),
            class = "pm_publish")
}

## The role of each cell (a cell's own, else its column's) and its decimals (by role; a merged or stacked table
## keeps each table's in cells$digits).
pm_publish_cell_roles <- function(x) {
  ifelse(is.na(x$cells$role), x$cols$role[match(x$cells$col, x$cols$key)], x$cells$role)
}

pm_publish_cell_digits <- function(x) {
  role <- pm_publish_cell_roles(x)
  d <- unname(x$digits[ifelse(role %in% names(x$digits), role, "estimate")])
  # a column (of one role) whose nonzero values would show as 0.00 gets the decimals of 2 significant digits of its
  # smallest value (at most 8): a slope of 0.0003 with SE 0.00007 is not "0.00 (0.00)"
  v <- abs(x$cells$value)
  grp <- paste(x$cells$col, role)
  for (g in unique(grp[!role %in% c("p.value", "df")])) {
    i <- which(grp == g)
    w <- v[i][is.finite(v[i]) & v[i] > 0]
    if (length(w) && any(w < 0.5 * 10^-d[i[1]])) d[i] <- min(8, max(d[i[1]], 1 - floor(log10(min(w)))))
  }
  if (!is.null(x$cells$digits)) d <- ifelse(is.na(x$cells$digits), d, x$cells$digits)
  d
}

## The levels of a factor column in their order (a factor's levels that occur, else first appearance).
pm_publish_levels <- function(v) {
  if (is.factor(v)) levels(droplevels(v)) else unique(as.character(v))
}

pm_publish_cols <- function(key, label, role, scale = "model", span = "") {
  data.frame(key = key, label = label, role = role, scale = scale, span = span, stringsAsFactors = FALSE)
}

## The level of the limits as a label ("95%").
pm_publish_pct <- function(s) paste0(format(100 * (1 - s$level)), "%")

## A result's table sorted by the levels of the factors 'by' (their order in the result), then by 'then' (a
## covariate).
pm_publish_sort <- function(d, by, then = NULL) {
  keys <- c(lapply(by, function(v) match(as.character(d[[v]]), pm_publish_levels(d[[v]]))),
            if (!is.null(then)) list(d[[then]]))
  d[do.call(order, unname(keys)), , drop = FALSE]
}

## The rows of a table from a sorted result: the header columns 'head' as text, more header columns 'text'
## (already text), 'block' from the factors 'blocks' (outer row blocks) and kind "value".
pm_publish_rows <- function(d, head, blocks = character(0), text = list()) {
  rows <- d[head]
  for (v in head) rows[[v]] <- as.character(rows[[v]])
  for (k in names(text)) rows[[k]] <- text[[k]]
  rows$block <- if (length(blocks)) do.call(paste, c(lapply(d[blocks], as.character), sep = ":")) else ""
  rows$kind <- "value"
  rownames(rows) <- NULL
  rows
}

## The columns of estimates (estimate, SE, limits; 'what' names the estimate) and the result columns they read;
## 'sim': the simultaneous limits; 'back_span' given: the back-transformed estimate and limits too, under it.
pm_publish_est_cols <- function(what, pct, scale = "model", span = "", sim = FALSE, back_span = NULL) {
  lim <- c(paste("Lower", pct), paste("Upper", pct))
  ci <- if (sim) "adj.conf." else "conf."
  cols <- pm_publish_cols(c("est", "se", "lo", "hi"), c(what, "SE", lim), c("estimate", "std.error", "conf.low",
                                                                           "conf.high"), scale, span)
  map <- list(est = "estimate", se = "std.error", lo = paste0(ci, "low"), hi = paste0(ci, "high"))
  if (!is.null(back_span)) {
    cols <- rbind(cols, pm_publish_cols(c("rest", "rlo", "rhi"), c(what, lim), c("estimate", "conf.low", "conf.high"),
                                        "response", back_span))
    map <- c(map, list(rest = "response", rlo = paste0("response.", ci, "low"), rhi = paste0("response.", ci, "high")))
  }
  list(cols = cols, map = map)
}

pm_publish_notes <- function(...) {
  n <- list(...)
  n <- n[!vapply(n, is.null, logical(1))]
  if (!length(n)) return(data.frame(kind = character(0), text = character(0), stringsAsFactors = FALSE))
  data.frame(kind = names(n), text = unname(unlist(n)), stringsAsFactors = FALSE)
}

## Cells from a data frame of values (rows in the table's order) and the columns to read: 'map' names each table
## column key by the result's column. 'letters': on the column with key 'letters_on'. A cell's 'role' is NA when
## it is its column's (the SE, SED and LSD rows of a wide table have their own).
pm_publish_cells <- function(d, map, letters = NULL, letters_on = NULL) {
  out <- do.call(rbind, lapply(names(map), function(k) {
    v <- d[[map[[k]]]]
    if (is.null(v)) return(NULL)
    data.frame(row = seq_len(nrow(d)), col = k, value = as.numeric(v),
               letters = if (!is.null(letters) && identical(k, letters_on)) letters else NA_character_,
               role = NA_character_, stringsAsFactors = FALSE)
  }))
  out
}

## The bias_adjust advice when the note of the back-transformed means already says it (and it adds no 'sigma').
pm_publish_bias_said <- function(x) {
  a <- tryCatch(advice(x), error = function(e) NULL)
  said <- isTRUE(x$settings$back_transform$bias_hint)
  if (said && !is.null(a) && !any(grepl("'sigma'", a$text[a$id == "bias_adjust"], fixed = TRUE))) "bias_adjust"
}

## Notes of every result: its advice, one line each, cautions first ('skip': ids said by the table's own notes).
pm_publish_advice_notes <- function(x, skip = NULL) {
  if (isFALSE(getOption("predictmeans.advice", TRUE))) return(NULL)        # (off as in print(): R/advice.R)
  a <- tryCatch(advice(x), error = function(e) NULL)
  if (!is.null(a)) a <- a[!a$id %in% skip, , drop = FALSE]
  if (is.null(a) || !nrow(a)) return(NULL)
  a <- a[order(a$level != "caution"), , drop = FALSE]
  stats::setNames(paste0(ifelse(a$level == "caution", "Caution: ", "Note: "), a$text), rep("advice", nrow(a)))
}

## The SED and LSD of the pairs (the LSD that goes with p.adj: adjusted when the result has simultaneous limits,
## as the LSD bar of the plots, R/autoplot.R). NULL without pairs.
pm_pairs_sed_lsd <- function(pairs) {
  if (is.null(pairs) || !nrow(pairs)) return(NULL)
  keep <- is.finite(pairs$std.error)
  if (!is.null(pairs$by)) keep <- keep & !is.na(pairs$by)
  if (!any(keep) && !is.null(pairs$by)) keep <- is.finite(pairs$std.error)
  lsd <- pm_pairs_lsd(pairs)
  adjusted <- isTRUE(attr(lsd, "adjusted"))
  lsd <- as.numeric(lsd)
  list(sed = pairs$std.error[keep], lsd = if (is.null(lsd)) NULL else lsd[keep & is.finite(lsd)],
       adjusted = adjusted, df = pairs$df[keep & is.finite(pairs$df)])
}

## What scale the numbers are on, when it is not the response itself (a link, a latent scale or a transformed
## response); NULL otherwise.
pm_publish_scale_note <- function(s, what) {
  r <- s$response
  if (!is.null(r) && (isTRUE(r$scale %in% c("link", "latent")) || !identical(r$expr, r$name)))
    paste0(what, " on the model scale: ", pm_scale_label(s, "model"), ".")
}

## The covariates held fixed (settings$covariates, without the covariate of a curve): "Means at x = 5.5." A
## covariate that takes one value per level of a factor (Kmatrix()) is held at its level's value.
pm_publish_cov_note <- function(s, what, exclude = NULL) {
  cv <- s$covariates
  if (is.null(cv) || !is.data.frame(cv)) return(NULL)
  cv <- cv[setdiff(names(cv), exclude)]
  if (!ncol(cv) || !nrow(cv)) return(NULL)
  one <- vapply(cv, function(v) length(unique(v)) == 1, logical(1))
  txt <- c(if (any(one)) paste0(names(cv)[one], " = ", vapply(cv[one], function(v) format(signif(v[1], 4), trim = TRUE),
                                                             "")),
           if (any(!one)) paste0(names(cv)[!one], " at the value of each level"))
  if (isTRUE(s$cov_reduce %in% c("average", "rows")) && all(one)) {
    return(paste0(what, " averaged over the observed values of ", paste(names(cv), collapse = ", "), " (mean ",
                  paste(sub("^.* = ", "", txt), collapse = ", "), ")."))
  }
  paste0(what, " at ", paste(txt, collapse = ", "), ".")
}

## The label of the LSD: its level and, when the result's adjustment has one, the method; a step-wise method has
## none ("not adjusted").
pm_publish_lsd_label <- function(s, sl) {
  paste0("LSD (", format(100 * s$level), "%", if (isTRUE(sl$adjusted)) paste0(", ", s$adjust) else
    if (!is.null(s$adjust) && !identical(s$adjust, "none")) ", not adjusted", ")")
}

## A step-wise adjustment (holm, BH, ...) has no LSD that goes with its adjusted p-values: one line saying so (print,
## summary and pm_publish()); NULL when the LSD is adjusted or there is no adjustment.
pm_stepwise_note <- function(s, adjusted) {
  if (isTRUE(adjusted) || is.null(s$adjust) || identical(s$adjust, "none")) return(NULL)
  paste0("'", s$adjust, "' is step-wise: no LSD goes with its adjusted p-values; compare the means by them.")
}

## Equal up to rounding error.
pm_all_equal <- function(v) length(v) > 0 && diff(range(v)) <= 1e-8 * max(abs(v))

## ----- predictmeans() results -------------------------------------------------------------------------------

#' @rdname pm_publish
#' @export
pm_publish.predictmeans <- function(x, table = c("means", "pairs", "probs"), layout = c("auto", "long", "wide"),
                                    digits = 2, caption = NULL, ...) {
  table <- match.arg(table)
  layout <- match.arg(layout)
  if (table == "pairs") return(pm_publish_pairs(x, digits, caption))
  if (table == "probs") return(pm_publish_probs(x, digits, caption))
  s <- x$settings
  vars <- unlist(strsplit(s$modelterm, ":"))
  atvar <- s$atvar
  # (the wide grid holds one scale: back-transformed means need the long layout, which shows both)
  if (layout == "auto") layout <- if (length(vars) == 2 && !length(atvar) && is.null(x$means$response)) "wide" else
    "long"
  if (layout == "wide" && length(vars) != 2) {
    stop("layout = \"wide\" needs two factors in modelterm; '", s$modelterm, "' has ", length(vars), ".",
         call. = FALSE)
  }
  if (layout == "wide") pm_publish_wide(x, vars, digits, caption) else pm_publish_long(x, vars, atvar, digits, caption)
}

## Notes of a table of means (each kind made here only).
pm_publish_means_notes <- function(x, means, has_letters, sedlsd_note = TRUE, back = FALSE) {
  s <- x$settings
  scale <- pm_publish_scale_note(s, "Means")
  bt <- if (back) paste0("Back-transformed means and limits: ", pm_scale_label(s, "response"),
                         if (!is.null(s$back_transform$estimate)) paste0(" (", s$back_transform$estimate, ")"),
                         "; SE, SED and LSD are on the model scale.",
                         if (!is.null(s$back_transform$note)) paste0(" ", s$back_transform$note))
  df <- means$df[is.finite(means$df)]
  sl <- pm_pairs_sed_lsd(x$pairs)
  # the df of the pairs (those of the SED, LSD and p-values) when they differ from those of the means
  pdf <- if (length(sl$df) && !(length(df) && pm_all_equal(c(df, sl$df)))) sl$df
  # (the averages of back-transformed cells have df of their own in mixed models: those of the limits shown)
  rdf <- if (back) means$response.df[is.finite(means$response.df)]
  # the df and the reference distribution (a semireg label names both parts itself), the permutation tests, the
  # covariance of the SEs: what print() says in its header
  perm <- identical(s$df_method, "permutation")
  dft <- if (perm) {
    paste0("Limits: the model's t limits of each mean; p-values", if (has_letters) " and letters", " from ", s$nperm,
           " permutations of the comparisons.")
  } else if (length(df) && grepl("(means", s$df_method, fixed = TRUE)) {
    paste0("Degrees of freedom: ", s$df_method, "; means {df}", if (length(pdf)) "; pairs {pdf}", ".")
  } else if (length(df)) {
    paste0("Degrees of freedom of the means (", s$df_method, "): {df}", if (length(rdf)) "; back-transformed: {rdf}",
           if (length(pdf)) "; of the pairs: {pdf}", ".")
  } else if (nrow(means)) "Limits and tests: normal (z), no degrees of freedom."
  vc <- c(if (isTRUE(s$vcov_adjust) && !identical(s$model_class, "semireg")) "Kenward-Roger adjusted",
          if (!is.null(s$vcov) && !identical(s$vcov, "model")) paste0("covariance ", s$vcov))
  vc <- if (length(vc)) paste0("SEs: ", paste(vc, collapse = ", "), ".")
  sed <- if (sedlsd_note && length(sl$sed)) {
    if (is.null(byr <- pm_pairs_response(x$pairs, s))) {
      paste0("SED: {sed}", if (length(sl$lsd)) paste0("; ", pm_publish_lsd_label(s, sl), ": {lsd}"), ".")
    } else {                                                   # (several responses: each one's own, R/multi-response.R)
      paste(vapply(split(x$pairs, factor(byr, unique(byr))), function(p) {
        k <- pm_pairs_sed_lsd(p)
        r <- function(v) paste(unique(format(signif(range(v), 3), trim = TRUE)), collapse = " to ")
        paste0(pm_pairs_response(p, s)[1], ": SED ", r(k$sed),
               if (length(k$lsd)) paste0("; ", pm_publish_lsd_label(s, k), " ", r(k$lsd)), ".")
      }, ""), collapse = " ")
    }
  }
  # a step-wise adjustment has no LSD that goes with its p-values (the SED line already says "not adjusted")
  lsd_un <- if (length(sl$lsd)) pm_stepwise_note(s, sl$adjusted)
  ids <- tryCatch(advice(x)$id, error = function(e) NULL)
  over <- if (!"empty_cells" %in% ids && !is.null(means$over) && any(!is.na(means$over))) {
    vars <- unlist(strsplit(s$modelterm, ":"))
    lab <- do.call(paste, c(lapply(means[!is.na(means$over), vars, drop = FALSE], as.character), sep = ":"))
    paste0("Averaged over their observed cells only: ", paste(lab, collapse = ", "), ".")
  }
  na <- if (any(is.na(means$estimate))) "\u2013 : not estimable from this design."
  fmt <- function(v) format(signif(v, 3))
  # asked for, so said under the means too: a document may show this table only (print() says the same)
  eqt <- pm_equiv_text(s, x$pairs, fmt)
  n <- pm_publish_notes(estimand = s$estimand, scale = scale, covariate = pm_publish_cov_note(s, "Means"),
                        back_transform = bt, df = dft,
                   vcov = vc,
                   letters = if (has_letters) paste0(pm_letters_note(x), ".",
                                                     if (!is.null(pm_comparison_text(s))) paste0(" ", pm_comparison_text(s, fmt))),
                   equivalence = if (!is.null(eqt)) paste0(eqt, if (!s$adjust %in% "none") " (not adjusted)", "."),
                   sed_lsd = sed,
                   lsd_unadjusted = lsd_un, observed_cells = over, not_estimable = na,
                   user_weights = pm_user_weights_text(s$user_weights))
  # the numbers in the notes ({df}, {rdf}, {pdf}, {sed}, {lsd}) are kept unrounded and written by pm_publish_grid()
  attr(n, "values") <- list(df = if (length(df)) df, rdf = if (length(rdf)) rdf, pdf = pdf,
                            sed = if (!is.null(sed)) sl$sed, lsd = if (!is.null(sed)) sl$lsd)
  n
}

pm_publish_note_df <- function(n, more = NULL) {
  v <- attr(n, "values")
  if (!is.null(more)) n <- rbind(n, data.frame(kind = names(more), text = unname(more), stringsAsFactors = FALSE))
  attr(n, "values") <- v
  n
}

pm_publish_letters <- function(means) {
  g <- pm_letters_of(means)                             # (a factor named 'group': letters in '.group', R/tidy.R)
  if (is.null(g)) return(NULL)
  g <- gsub(" ", "", as.character(g), fixed = TRUE)
  if (!any(nzchar(g), na.rm = TRUE)) return(NULL)
  g[is.na(g)] <- ""
  g
}

## Long and nested layouts: one row per mean; outer blocks from 'atvar'.
pm_publish_long <- function(x, vars, atvar, digits, caption) {
  s <- x$settings
  m <- x$means
  head <- c(atvar, setdiff(vars, atvar))
  m <- pm_publish_sort(m, head)
  rows <- pm_publish_rows(m, head, atvar)
  back <- !is.null(m$response)
  ec <- pm_publish_est_cols("Mean", pm_publish_pct(s), span = if (back) pm_scale_label(s, "model") else "",
                            back_span = if (back) pm_scale_label(s, "response"))
  cols <- ec$cols
  lt <- pm_publish_letters(m)
  cells <- pm_publish_cells(m, ec$map, lt, if (back) "rest" else "est")
  notes <- pm_publish_note_df(pm_publish_means_notes(x, m, !is.null(lt), back = back),
                              c(if (!is.null(x$probs)) c(probs = paste0("The class probabilities: pm_publish(x, ",
                                                                         "table = \"probs\").")),
                                pm_publish_advice_notes(x, skip = if (back) pm_publish_bias_said(x))))
  pm_publish_new(rows, head, cols, cells, notes, digits, caption, type = if (length(atvar)) "nested" else "long",
                 settings = s)
}

## Wide layout of two factors: the first down, the second across; the model-scale means with letters; SE, SED
## and LSD rows under them (one row each when equal, else a min and a max row).
pm_publish_wide <- function(x, vars, digits, caption) {
  s <- x$settings
  m <- x$means
  a <- vars[1]
  b <- vars[2]
  la <- pm_publish_levels(m[[a]])
  lb <- pm_publish_levels(m[[b]])
  keys <- paste0("b", seq_along(lb))
  cols <- pm_publish_cols(keys, lb, "estimate", "model", b)
  rows <- data.frame(la, block = "", kind = "value", stringsAsFactors = FALSE)
  names(rows)[1] <- a
  lt <- pm_publish_letters(m)
  ia <- match(as.character(m[[a]]), la)
  ib <- match(as.character(m[[b]]), lb)
  cells <- data.frame(row = ia, col = keys[ib], value = m$estimate,
                      letters = if (is.null(lt)) NA_character_ else lt, role = NA_character_,
                      stringsAsFactors = FALSE)
  # combinations without a mean in the result (cells without data): an en dash, with a note
  all_ab <- expand.grid(row = seq_along(la), col = keys, stringsAsFactors = FALSE)
  gone <- all_ab[!paste(all_ab$row, all_ab$col) %in% paste(cells$row, cells$col), , drop = FALSE]
  if (nrow(gone)) {
    cells <- rbind(cells, data.frame(row = gone$row, col = gone$col, value = NA_real_, letters = NA_character_,
                                     role = NA_character_, stringsAsFactors = FALSE))
  }
  # the rows under the means: the SE of the means, the SED and LSD of the pairs (in the first column)
  one <- is.null(s$response_factor)        # (several responses: SE, SED and LSD by response, in the notes)
  sl <- if (one) pm_pairs_sed_lsd(x$pairs)
  lsd_lab <- pm_publish_lsd_label(s, sl)
  extra <- list(SE = list(v = m$std.error[one & is.finite(m$std.error)], role = "std.error"),
                SED = list(v = sl$sed, role = "sed"))
  extra[[lsd_lab]] <- list(v = sl$lsd, role = "lsd")
  n0 <- nrow(rows)
  for (lab in names(extra)) {
    v <- extra[[lab]]$v
    if (!length(v)) next
    vals <- if (pm_all_equal(v)) stats::setNames(v[1], lab) else
      stats::setNames(range(v), paste(lab, c("min", "max")))
    for (k in seq_along(vals)) {
      r <- data.frame(names(vals)[k], block = "", kind = "summary", stringsAsFactors = FALSE)
      names(r)[1] <- a
      rows <- rbind(rows, r)
      cells <- rbind(cells, data.frame(row = nrow(rows), col = keys[1], value = unname(vals[k]),
                                       letters = NA_character_, role = extra[[lab]]$role, stringsAsFactors = FALSE))
    }
  }
  se_by <- if (!one) vapply(split(m$std.error, m[[s$response_factor]]), function(v) {
    v <- v[is.finite(v)]
    if (length(v)) paste(unique(format(signif(range(v), 3), trim = TRUE)), collapse = " to ") else "\u2013"
  }, "")
  notes <- pm_publish_note_df(pm_publish_means_notes(x, m, !is.null(lt), sedlsd_note = !one),
                              c(if (nrow(gone)) c(not_estimable = "\u2013 : no data for this combination."),
                                c(limits = paste0("Confidence limits of the means: layout = \"long\"",
                                                  if (!is.null(m$response)) ", with the back-transformed means", ".")),
                                if (!one) c(sed_lsd = paste0("SE of the means: ", paste(names(se_by), se_by,
                                                                                        collapse = "; "), ".")),
                                if (nrow(rows) > n0) c(sed_lsd = paste0(
                                "SE, SED and LSD in the rows under the means",
                                if (any(rows$kind == "summary" & grepl(" (min|max)$", rows[[a]])))
                                  " (min and max when they differ between means or pairs)", ".")),
                                pm_publish_advice_notes(x)))
  pm_publish_new(rows, a, cols, cells, notes, digits, caption, type = "wide", settings = s)
}

## The pairs of a predictmeans() result: one row per pair (blocks by 'atvar').
pm_publish_pairs <- function(x, digits, caption) {
  p <- x$pairs
  s <- x$settings
  if (is.null(p) || !nrow(p)) {
    stop("This result has no pairs (one mean, or more than 100 means without 'adj').", call. = FALSE)
  }
  if (!is.null(p$by) && any(!is.na(p$by))) p <- p[!is.na(p$by), , drop = FALSE]
  # within an atvar block the levels drop the atvar factors (the block shows them)
  vars <- unlist(strsplit(s$modelterm, ":"))
  short <- function(l) {
    if (is.null(p$by) || !length(s$atvar)) return(l)
    keep <- !vars %in% s$atvar
    vapply(strsplit(l, ":", fixed = TRUE), function(z) if (length(z) == length(vars))
      paste(z[keep], collapse = ":") else paste(z, collapse = ":"), "")
  }
  rows <- data.frame(Comparison = paste(short(p$level1), "-", short(p$level2)),
                     block = if (is.null(p$by)) "" else as.character(p$by), kind = "value", stringsAsFactors = FALSE)
  head <- "Comparison"
  if (!is.null(p$by)) {
    rows <- cbind(stats::setNames(data.frame(as.character(p$by), stringsAsFactors = FALSE),
                                  paste(s$atvar, collapse = ":")), rows)
    head <- c(paste(s$atvar, collapse = ":"), head)
  }
  adj <- !identical(s$adjust, "none")
  sim <- adj && !is.null(p$adj.conf.low)
  pm_publish_pairs_like(x, p, s, list(rows = rows, head = head, adj = adj, sim = sim, type = "pairs",
                                      equiv = !is.null(p$p.equiv) && length(s$equivalence) == 2), digits, caption)
}

## Class probabilities of an ordinal fit (x$probs): a block per level of the term, a row per class.
pm_publish_probs <- function(x, digits, caption) {
  pr <- x$probs
  if (is.null(pr) || !nrow(pr)) stop("This result has no class probabilities (ordinal fits with mean_type = ",
                                     "\"prob\" or \"class\").", call. = FALSE)
  s <- x$settings
  vars <- setdiff(names(pr)[seq_len(match("class", names(pr)))], "class")
  head <- c(vars, "class")
  pr <- pm_publish_sort(pr, head)
  rows <- pm_publish_rows(pr, head, vars)
  mc <- identical(attr(pr, "what"), "mean_class")
  ec <- pm_publish_est_cols(if (mc) "Mean class" else "Probability", pm_publish_pct(s), scale = "response")
  if (!is.null(pr$posterior.sd)) {                                       # (Bayesian: R/publish-bayes.R)
    ec$cols$label[ec$cols$key == "se"] <- "Posterior SD"
    ec$map$se <- "posterior.sd"
  }
  cols <- ec$cols
  cells <- pm_publish_cells(pr, ec$map)
  notes <- pm_publish_note_df(pm_publish_notes(probs = "Probability of each class; its limits as in the result."),
                              pm_publish_advice_notes(x))
  pm_publish_new(rows, head, cols, cells, notes, digits, caption, type = if (length(vars)) "nested" else "long",
                 settings = s)
}

## Rows of differences, contrasts or slopes with SE, df, limits and p (shared by pairs, contrastmeans() and
## pm_slopes()). 'lay': the rows and their headers (rows, head), whether the p-values are adjusted (adj) and the
## limits simultaneous (sim), and the type of table ("pairs", "contrasts" or "slopes").
pm_publish_pairs_like <- function(x, p, s, lay, digits, caption) {
  rows <- lay$rows; head <- lay$head; adj <- lay$adj; sim <- lay$sim; type <- lay$type
  pct <- pm_publish_pct(s)
  what <- switch(type, contrasts = "Contrasts", slopes = "Slopes", "Differences")
  cols <- pm_publish_cols(c("est", "se", "df", "lo", "hi", "p"),
                          c("Difference", "SE", "df", paste("Lower", pct), paste("Upper", pct),
                            if (adj) "Adjusted p" else "p"),
                          c("estimate", "std.error", "df", "conf.low", "conf.high", "p.value"))
  map <- list(est = "estimate", se = "std.error", df = "df", lo = if (sim) "adj.conf.low" else "conf.low",
              hi = if (sim) "adj.conf.high" else "conf.high", p = if (adj) "p.adj" else "p.value")
  # differences on the response scale (contr_scale = "response" of the curves), else ratios where the result has them
  # (predictmeans pairs with a ratio keep it: the exact back-transformation of the difference; the response
  # differences of the means are in the pairs table)
  # (with margins on the response scale, equivalence_scale = "response", the difference they are about)
  resp <- !is.null(p$response) && (identical(s$contr_scale, "response") || is.na(pm_ratio_col(p)) ||
                                     identical(attr(s$equivalence, "scale"), "response"))
  rcol <- if (resp) NA_character_ else pm_ratio_col(p)
  r_pointwise <- FALSE
  if (resp) {
    cols$span <- "Model scale"
    r_pointwise <- sim && is.null(p$response.adj.conf.low)
    rs <- if (sim && !r_pointwise) "response.adj.conf." else "response.conf."
    # (response.df: the df of the response differences when they are not those of the model-scale ones)
    rdf <- !is.null(p$response.df)
    cols <- rbind(cols, pm_publish_cols(c("rest", if (rdf) "rdf", "rlo", "rhi"),
                                        c(cols$label[1], if (rdf) "df", paste("Lower", pct), paste("Upper", pct)),
                                        c("estimate", if (rdf) "df", "conf.low", "conf.high"), "response",
                                        "Response scale"))
    map <- c(map, list(rest = "response", rlo = paste0(rs, "low"), rhi = paste0(rs, "high")),
             if (rdf) list(rdf = "response.df"))
  } else if (!is.na(rcol)) {
    # two sets of limits: spanning headers say which is which
    cols$span <- "Model scale"
    cols$span[cols$key %in% c("df", "p")] <- ""
    cols <- rbind(cols, pm_publish_cols(c("ratio", "rlo", "rhi"),
                                        c(pm_ucfirst(pm_ratio_label(rcol, s$average)), paste("Lower", pct),
                                          paste("Upper", pct)),
                                        c("estimate", "conf.low", "conf.high"), "response", "Ratio"))
    # the result's ratio limits, simultaneous with the simultaneous model-scale ones (pm_ratio_cols(), R/tidy.R)
    rs <- paste0(rcol, if (sim) ".adj.conf." else ".conf.")
    map <- c(map, list(ratio = rcol, rlo = paste0(rs, "low"), rhi = paste0(rs, "high")))
  }
  if (type != "pairs") cols$label[cols$key == "est"] <- if (type == "slopes") "Slope" else "Estimate"
  # posterior summaries (R/bayes-means.R): median, posterior SD, credible limits and pd, no tests
  bayes <- identical(s$inference, "Bayesian")
  if (bayes) {
    cols$label[cols$key == "se"] <- "Posterior SD"
    cols$label[cols$key == "p"] <- "pd"
    map$se <- "posterior.sd"
    map$p <- "pd"
  }
  # equivalence tests (TOST): their p-values; alone (no comparisons asked for) without the tests of difference
  equiv <- isTRUE(lay$equiv)
  if (equiv) {
    if (type == "pairs" && !isTRUE(s$compare)) {
      cols <- cols[cols$key != "p", ]
      map$p <- NULL
    }
    lab <- switch(pm_equiv_kind(s$equivalence), `non-inferiority` = "Non-inferiority p",
                  `non-superiority` = "Non-superiority p", "Equivalence p")
    cols <- rbind(cols, pm_publish_cols("pe", lab, "p.value"))
    map$pe <- "p.equiv"
  }
  if (bayes && !is.null(p$p.rope)) {                 # (margins given: the posterior probability within them)
    cols <- rbind(cols, pm_publish_cols("rope", "P(within margins)", "p.value"))
    map$rope <- "p.rope"
  }
  z <- !any(is.finite(p$df))                                          # z tests: no df column
  if (z) {
    cols <- cols[cols$key != "df", ]
    map$df <- NULL
  }
  cells <- pm_publish_cells(p, map)
  df <- p$df[is.finite(p$df)]
  notes <- pm_publish_notes(
    df = if (bayes) pm_publish_draws_note(s, pd = TRUE) else
      if (z) "z tests (normal reference distribution)." else if (length(df) && !is.null(s$df_method))
      paste0("Degrees of freedom: ", s$df_method, "."),
    equivalence = if (equiv) paste0(pm_equiv_desc(s$equivalence), ", not adjusted.") else
      if (!is.null(map$rope)) pm_publish_rope_note(s$equivalence),
    adjustment = if (bayes) { if (sim) "The limits are a simultaneous credible band (Besag et al. 1995)." } else
      if (equiv && type == "pairs" && !isTRUE(s$compare)) NULL else
      if (adj) paste0("p-values adjusted by '", s$adjust, "'",
                                 if (length(s$atvar) && type == "pairs")
                                   paste0(" within each level of ", paste(s$atvar, collapse = ":")),
                                 if (!is.null(s$families) && type == "contrasts")
                                   paste0(" within each level of ", paste(s$families$by, collapse = ":")),
                                 if (sim) "; the limits are simultaneous (they agree with the adjusted p-values)"
                                 else "; the limits are not adjusted", "."),
    scale = pm_publish_scale_note(s, what),
    covariate = pm_publish_cov_note(s, what, s[["covariate"]]),
    user_weights = pm_user_weights_text(s$user_weights),
    survey = pm_survey_text(s$survey_margins, s$weights),      # (contrasts, slopes, difference curves)
    back_transform = if (!is.na(rcol)) paste0("Ratios are exp() of the differences on the model scale; ",
                                              "their limits likewise.") else if (resp)
      paste0("Response scale: ", tolower(what), if (bayes) " from the draws" else
        " of the back-transformed means, with profile limits", if (r_pointwise) " (pointwise)", "."))
  notes <- pm_publish_note_df(notes, pm_publish_advice_notes(x))
  pm_publish_new(rows, head, cols, cells, notes, digits, caption, type = type, settings = s)
}
