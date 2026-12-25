## Markdown view of a pm_publish() table (a pandoc pipe table) and the knitr method that picks LaTeX or Markdown
## for the output of a chunk. Draws pm_publish_grid() only.

## Text safe in a pipe table and in pandoc Markdown.
pm_md_escape <- function(x) gsub("([|*_^~\\\\])", "\\\\\\1", x)

pm_publish_markdown <- function(g) {
  nh <- length(g$head)
  cell <- pm_md_escape(g$text)
  has <- g$sup != ""
  cell[has] <- paste0(cell[has], "^", pm_md_escape(g$sup[has]), "^")
  rh <- pm_md_escape(pm_publish_rowtext(g))
  # a pipe table has one header row: a spanning header goes into the label of each of its columns
  lab <- ifelse(nzchar(g$cols$span), paste0(g$cols$span, ": ", g$cols$label), g$cols$label)
  heads <- c(pm_md_escape(g$head), pm_md_escape(lab))
  heads[!nzchar(heads)] <- " "
  row_line <- function(v) paste0("| ", paste(v, collapse = " | "), " |")
  align <- c(rep(":--", nh), ifelse(g$cols$role == "letters", ":--", "--:"))
  out <- c(row_line(heads), row_line(align),
           vapply(seq_len(nrow(cell)), function(i) row_line(c(rh[i, ], cell[i, ])), ""))
  if (length(g$caption) && nzchar(g$caption)) out <- c(out, "", paste0("Table: ", pm_md_escape(g$caption)))
  if (length(g$notes)) {
    n <- pm_md_escape(g$notes)
    out <- c(out, "", paste0(n, c(rep("\\", length(n) - 1), "")))   # (one paragraph, a line each)
  }
  out
}

#' @rdname pm_publish_views
#' @param options Chunk options (from knitr; not used).
#' @exportS3Method knitr::knit_print
knit_print.pm_publish <- function(x, options = NULL, ...) {
  latex <- isTRUE(knitr::is_latex_output())
  txt <- paste(c("", format(x, if (latex) "latex" else "markdown", ...), ""), collapse = "\n")
  meta <- if (latex && requireNamespace("rmarkdown", quietly = TRUE))
    lapply(pm_publish_latex_packages, rmarkdown::latex_dependency)
  knitr::asis_output(txt, meta = meta)
}

## Results in R Markdown / Quarto: a chunk that returns a result shows its pm_publish() tables (LaTeX for a PDF,
## Markdown otherwise), every table print() shows (pm_knit_tables()); options(predictmeans.knit = "console") gives
## the console view of print(). A result pm_publish() cannot set (curves of more than 20 points without 'at', a
## surface, ...) shows the console view.
pm_knit_publish <- function(x, options = NULL, ...) {
  if (identical(getOption("predictmeans.knit"), "console")) return(knitr::normal_print(x))
  tabs <- tryCatch(pm_knit_tables(x), error = function(e) NULL)
  if (!length(tabs)) return(knitr::normal_print(x))
  out <- lapply(tabs, knitr::knit_print, options = options, ...)
  if (length(out) == 1) return(out[[1]])
  knitr::asis_output(paste(unlist(out), collapse = "\n"), meta = do.call(c, lapply(out, attr, "knit_meta")))
}

## The tables of print(): one for most results; the class probabilities of an ordinal fit and the equivalence tests
## asked for alone with the means of predictmeans(); the means, differences or slopes of curves; the ANOVA and
## coefficients of permmodels()/bootmodels(), the slopes and their pairs of pm_slopes(), the fixed and smooth terms
## of anova(<semireg>), the sites, correlations and genotypes of pm_fa(). The fit's advice is given once, under the
## last table.
pm_knit_tables <- function(x) {
  has <- function(v) !is.null(v) && NROW(v) > 0
  tabs <- if (inherits(x, "predictmeans")) {
    s <- x$settings
    m <- pm_publish(x)
    if (has(x$probs)) m$notes <- m$notes[m$notes$kind != "probs", , drop = FALSE]     # (the table follows)
    list(m, if (has(x$probs)) pm_publish(x, "probs"),
         if (!isTRUE(s$compare) && length(s$equivalence) == 2 && has(x$pairs)) pm_publish(x, "pairs"))
  } else if (inherits(x, "pm_bayesmeans")) {
    m <- pm_publish(x)
    if (has(x$probs)) m$notes <- m$notes[m$notes$kind != "probs", , drop = FALSE]
    list(m, if (has(x$probs)) pm_publish(x, "probs"), if (has(x$pairs)) pm_publish(x, "pairs"))
  } else if (inherits(x, "pm_curves")) {
    lapply(c("means", "pairs", "slopes")[c(has(x$means), has(x$pairs), has(x$slopes))], pm_publish, x = x)
  } else if (inherits(x, "pm_permmodels")) {
    list(if (has(x$ANOVA)) pm_publish(x, "anova"), if (has(x$COEFFICENTS)) pm_publish(x, "coefficients"))
  } else if (inherits(x, "pm_slopes")) {
    list(pm_publish(x), if (has(x$pairs)) pm_publish(x, "pairs"))
  } else if (inherits(x, "pm_semi_anova")) {
    list(pm_publish(x), if (has(x$smooth)) pm_publish(x, "smooth"))
  } else if (inherits(x, "pm_fa")) {
    lapply(c("sites", if (nrow(x$sites) > 1) "correlation", "genotypes"), pm_publish, x = x)
  } else list(pm_publish(x))
  tabs <- tabs[!vapply(tabs, is.null, logical(1))]
  k <- length(tabs)
  if (k > 1) {
    adv <- unique(unlist(lapply(tabs, function(t) t$notes$text[t$notes$kind == "advice"])))
    for (i in seq_len(k)) tabs[[i]]$notes <- tabs[[i]]$notes[tabs[[i]]$notes$kind != "advice", , drop = FALSE]
    if (length(adv)) tabs[[k]]$notes <- rbind(tabs[[k]]$notes, data.frame(kind = "advice", text = adv,
                                                                         stringsAsFactors = FALSE))
  }
  tabs
}
#' @exportS3Method knitr::knit_print
knit_print.predictmeans <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.contrastmeans <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_bayesmeans <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_bayescontrasts <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_curves <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_slopes <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_joint <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_ranef <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_fa <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_permmodels <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_varcomp <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_heritability <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_r2 <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_bayes_r2 <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_semi_anova <- pm_knit_publish
