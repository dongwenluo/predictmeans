## pm_publish() for the other results: contrastmeans(), the curves of covariatemeans() and semipred(), anova
## tables and varcomp(). Each reads the result's own table into the model of R/publish.R; nothing is computed.

#' @rdname pm_publish
#' @export
pm_publish.contrastmeans <- function(x, digits = 2, caption = NULL, ...) {
  p <- x$contrasts
  s <- x$settings
  if (is.null(p) || !nrow(p)) stop("This contrastmeans() result has no contrasts.", call. = FALSE)
  rows <- data.frame(Contrast = as.character(p$contrast), block = "", kind = "value", stringsAsFactors = FALSE)
  adj <- !is.null(s$adjust) && !identical(s$adjust, "none") && !is.null(p$p.adj)
  sim <- adj && !is.null(p$adj.conf.low)
  pm_publish_pairs_like(p, rows, "Contrast", s, adj, sim, digits, caption, x, type = "contrasts")
}

#' @rdname pm_publish
#' @param at For \code{covariatemeans()} and \code{semipred()} results: the covariate values of the table. They
#'   must be points of the curve (give them in the call's \code{at}); the table never interpolates. \code{NULL}: all
#'   points, when there are at most 20.
#' @export
pm_publish.pm_curves <- function(x, table = c("means", "pairs", "slopes"), at = NULL, digits = 2, caption = NULL,
                                 ...) {
  table <- match.arg(table)
  d <- x[[table]]
  s <- x$settings
  if (is.null(d) || !nrow(d)) {
    stop("This result has no ", table, " table", switch(table, pairs = " (it needs 'contr')",
                                                         slopes = " (it needs 'deriv' in semipred())", ""), ".",
         call. = FALSE)
  }
  cv <- s$covariate
  if (length(cv) != 1) {
    stop("pm_publish() takes curves of one covariate; for a surface use tidy(x) at chosen points.", call. = FALSE)
  }
  d <- pm_publish_at(d, cv, at)
  lab <- function(v) vapply(v, function(z) format(z, digits = 6, trim = TRUE), "")
  if (table == "pairs") {
    cmp <- paste(d$level1, "-", d$level2)
    rows <- data.frame(Comparison = cmp, cv = lab(d[[cv]]), block = cmp, kind = "value", stringsAsFactors = FALSE)
    names(rows)[2] <- cv
    nested <- length(unique(cmp)) > 1
    if (!nested) rows$block <- ""
    head <- if (nested) c("Comparison", cv) else cv
    if (!nested) rows$Comparison <- NULL
    adj <- !is.null(d$p.adj)
    s2 <- s
    s2$adjust <- pm_curve_band_label(x)
    s2$atvar <- NULL
    out <- pm_publish_pairs_like(d, rows, head, s2, adj, !is.null(d$adj.conf.low), digits, caption, x,
                                 type = "pairs")
    if (!nested) out$caption <- if (is.null(caption)) paste("Difference", cmp[1]) else caption
    return(out)
  }
  fac <- setdiff(names(d)[seq_len(match("estimate", names(d)) - 1)], cv)
  ord <- do.call(order, unname(c(lapply(fac, function(v) match(as.character(d[[v]]), pm_publish_levels(d[[v]]))),
                                  list(d[[cv]]))))
  d <- d[ord, , drop = FALSE]
  rows <- d[fac]
  for (v in fac) rows[[v]] <- as.character(rows[[v]])
  rows[[cv]] <- lab(d[[cv]])
  rows$block <- if (length(fac)) do.call(paste, c(lapply(d[fac], as.character), sep = ":")) else ""
  rows$kind <- "value"
  rownames(rows) <- NULL
  sim <- !is.null(d$adj.conf.low)
  pct <- paste0(format(100 * (1 - s$level)), "%")
  what <- if (table == "slopes") if (identical(as.numeric(s$deriv), 2)) "Curvature" else "Slope" else "Mean"
  back <- !is.null(d$response)
  cols <- pm_publish_cols(c("est", "se", "lo", "hi"), c(what, "SE", paste("Lower", pct), paste("Upper", pct)),
                          c("estimate", "std.error", "conf.low", "conf.high"), "model",
                          if (back) "Model scale" else "")
  map <- list(est = "estimate", se = "std.error", lo = if (sim) "adj.conf.low" else "conf.low",
              hi = if (sim) "adj.conf.high" else "conf.high")
  if (back) {
    cols <- rbind(cols, pm_publish_cols(c("rest", "rlo", "rhi"), c(what, paste("Lower", pct), paste("Upper", pct)),
                                        c("estimate", "conf.low", "conf.high"), "response", "Response scale"))
    map <- c(map, list(rest = "response", rlo = if (sim) "response.adj.conf.low" else "response.conf.low",
                       rhi = if (sim) "response.adj.conf.high" else "response.conf.high"))
    if (sim && is.null(d$response.adj.conf.low)) {
      stop("This result has a simultaneous band on the model scale only.", call. = FALSE)
    }
  }
  if (table == "slopes" && !is.null(d$p.value)) {
    cols <- rbind(cols, pm_publish_cols("p", if (is.null(d$p.adj)) "p" else "Adjusted p", "p.value"))
    map$p <- if (is.null(d$p.adj)) "p.value" else "p.adj"
  }
  cells <- pm_publish_cells(d, map)
  df <- d$df[is.finite(d$df)]
  bt <- s$back_transform
  notes <- pm_publish_notes(
    covariate = pm_publish_cov_note(s, if (table == "slopes") "Slopes" else "Curves", cv),
    df = if (length(df)) paste0("Degrees of freedom (", s$df_method, "): {df}."),
    band = paste0("Limits: ", if (sim) paste0("simultaneous, ", pm_curve_band_label(x)) else "pointwise",
                  if (!any(is.finite(d$df))) " (normal reference distribution)", "."),
    adjustment = if (!is.null(map$p) && map$p == "p.adj") paste0("p-values adjusted: ", pm_curve_band_label(x), "."),
    back_transform = if (back) paste0("Back-transformed by ", if (is.list(bt)) bt$by else "trans",
                                      "; SE on the model scale."))
  attr(notes, "values") <- list(df = if (length(df)) df)
  notes <- pm_publish_note_df(notes, pm_publish_advice_notes(x))
  pm_publish_new(rows, c(fac, cv), cols, cells, notes, digits, caption, type = if (length(fac)) "nested" else "long",
                 settings = s)
}

## The rows of a curve table at the covariate values 'at': points of the curve only (never interpolated).
pm_publish_at <- function(d, cv, at) {
  u <- sort(unique(d[[cv]]))
  if (is.null(at)) {
    if (length(u) > 20) {
      stop("The curve has ", length(u), " points; give the covariate values of the table with 'at' (points of ",
           "the curve: call the function with at = those values).", call. = FALSE)
    }
    return(d)
  }
  hit <- vapply(at, function(a) {
    j <- which(abs(u - a) <= 1e-8 * max(1, abs(a)))
    if (length(j)) u[j[1]] else NA_real_
  }, numeric(1))
  if (anyNA(hit)) {
    stop(cv, " = ", paste(at[is.na(hit)], collapse = ", "), " is not a point of the curve (", length(u),
         " points from ", format(min(u), digits = 4), " to ", format(max(u), digits = 4), "); call the function ",
         "with at = the values wanted: the table does not interpolate.", call. = FALSE)
  }
  d[d[[cv]] %in% hit, , drop = FALSE]
}

#' @rdname pm_publish
#' @export
pm_publish.anova <- function(x, digits = 2, caption = NULL, ...) {
  tab <- as.data.frame(x)
  num <- names(tab)[vapply(tab, is.numeric, logical(1))]
  if (!length(num)) stop("This anova table has no numeric columns.", call. = FALSE)
  role <- ifelse(grepl("^Pr\\(|^P\\(|p.value|^p$", num), "p.value",
                 ifelse(grepl("(^|[^a-z])(Df|DF|df)($|[^a-z])|NumDF|DenDF|Df.res", num), "df", "statistic"))
  rows <- data.frame(Term = rownames(tab), block = "", kind = "value", stringsAsFactors = FALSE)
  keys <- paste0("c", seq_along(num))
  cols <- pm_publish_cols(keys, num, role)
  cells <- pm_publish_cells(tab, stats::setNames(as.list(num), keys))
  cells <- cells[!is.na(cells$value), , drop = FALSE]                 # (empty in the table: blank, not "-")
  # columns of whole numbers (Df, npar) without decimals
  whole <- vapply(split(cells$value, cells$col), function(v) all(v == round(v)), logical(1))
  cells$digits <- ifelse(cells$col %in% names(whole)[whole] & !cols$role[match(cells$col, cols$key)] %in% "p.value",
                         0, NA)
  h <- attr(x, "heading")
  h <- trimws(gsub("\\s+", " ", unlist(strsplit(as.character(h), "\n", fixed = TRUE))))
  h <- sub("\\.$", "", h[nzchar(h)])
  # the lines as sentences; a line that ends with ":" runs on into the next
  h <- if (length(h)) paste0(h, ifelse(grepl(":$", h), " ", ". "), collapse = "")
  notes <- pm_publish_note_df(pm_publish_notes(method = if (length(h)) trimws(h)),
                              pm_publish_advice_notes(x))
  pm_publish_new(rows, "Term", cols, cells, notes, digits, caption, type = "anova", settings = NULL)
}

#' @rdname pm_publish
#' @export
pm_publish.pm_semi_anova <- function(x, table = c("fixed", "smooth"), digits = 2, caption = NULL, ...) {
  table <- match.arg(table)
  if (table == "fixed") {
    out <- pm_publish(x$fixed, digits = digits, caption = caption)
    more <- pm_publish_advice_notes(x)                                # the fit's own, beside the table's
    out$notes <- pm_publish_note_df(out$notes, more[!more %in% out$notes$text])
    return(out)
  }
  sm <- x$smooth
  if (is.null(sm) || !nrow(sm)) stop("This fit has no smooth terms to test.", call. = FALSE)
  rows <- data.frame(Smooth = as.character(sm$term), block = "", kind = "value", stringsAsFactors = FALSE)
  cols <- pm_publish_cols(c("var", "lrt", "p"), c("Variance", "LRT", "p"), c("vcov", "statistic", "p.value"))
  cells <- pm_publish_cells(sm, list(var = "variance", lrt = "LRT", p = "p.value"))
  cells <- cells[!is.na(cells$value), , drop = FALSE]
  ref <- unique(sm$test)
  notes <- pm_publish_note_df(pm_publish_notes(
    method = "Likelihood ratio tests of variance = 0 (the curve is its straight-line part).",
    reference = paste0("Reference distribution: ", paste(if (length(ref) > 1)
      paste0(ref, " (", vapply(ref, function(r) paste(sm$term[sm$test == r], collapse = ", "), ""), ")") else ref,
      collapse = "; "), ".")), pm_publish_advice_notes(x))           # (not those of the fixed effects)
  pm_publish_new(rows, "Smooth", cols, cells, notes, digits, caption, type = "anova", settings = NULL)
}

#' @rdname pm_publish
#' @export
pm_publish.pm_varcomp <- function(x, digits = 2, caption = NULL, ...) {
  tab <- x
  class(tab) <- "data.frame"
  if (!"vcov" %in% names(tab)) stop("This varcomp() table has no 'vcov' column.", call. = FALSE)
  lim <- grep("%$", names(tab), value = TRUE)
  # readable labels (varcomp() keeps them by component name; tables made before 2026-12-16 have none)
  lab <- attr(x, "labels")
  lab <- if (is.null(lab)) pm_vc_labels(rownames(tab)) else
    ifelse(rownames(tab) %in% names(lab), lab[rownames(tab)], pm_vc_labels(rownames(tab)))
  rows <- data.frame(Component = unname(lab), block = "", kind = "value", stringsAsFactors = FALSE)
  keys <- c("est", if ("SE" %in% names(tab)) "se", if (length(lim) == 2) c("lo", "hi"))
  cols <- pm_publish_cols(keys, c("Estimate", if ("SE" %in% names(tab)) "SE", if (length(lim) == 2) lim),
                          c("vcov", if ("SE" %in% names(tab)) "std.error", if (length(lim) == 2)
                            c("conf.low", "conf.high")))
  map <- c(list(est = "vcov"), if ("SE" %in% names(tab)) list(se = "SE"),
           if (length(lim) == 2) list(lo = lim[1], hi = lim[2]))
  # the tests of varcomp(test = TRUE): their columns, and each test's hypothesis and reference distribution
  tests <- attr(x, "tests")
  if (!is.null(tab$LRT)) {
    cols <- rbind(cols, pm_publish_cols(c("lrt", "p"), c("LRT", "p"), c("statistic", "p.value")))
    map <- c(map, list(lrt = "LRT", p = "p.value"))
  }
  tnote <- if (!is.null(tests) && nrow(tests)) {
    tests <- tests[!is.na(tests$test), , drop = FALSE]
    paste0("Likelihood ratio tests (each row's model refitted): ", paste0(
      unname(pm_vc_labels(tests$row, stats::setNames(rows$Component, rownames(tab)))), ": ",
      tests$hypothesis, ", ", tests$test, ifelse(nzchar(tests$note), paste0(" [", tests$note, "]"), ""),
      collapse = "; "), ".")
  }
  meth <- attr(x, "ci_method")
  notes <- pm_publish_note_df(pm_publish_notes(method = if (length(lim) == 2 && length(meth))
    paste0("Limits of the variances by the ", meth, " method."), tests = tnote), pm_publish_advice_notes(x))
  cells <- pm_publish_cells(tab, map)
  cells <- cells[!(cells$col %in% c("lrt", "p") & is.na(cells$value)), , drop = FALSE]   # (not tested: blank)
  pm_publish_new(rows, "Component", cols, cells, notes, digits, caption, type = "varcomp", settings = NULL)
}
