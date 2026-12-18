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

## Results in R Markdown / Quarto: a chunk that returns a result shows the console view, as print() (it says
## everything: back-transformed means, every table of permmodels(), the footer); with
## options(predictmeans.knit = "publish") its pm_publish() table (LaTeX for a PDF, Markdown otherwise), which shows
## one table. (Opt-in after the Rule 1 review of 2026-12-18: a default table silently dropped parts of the result.)
pm_knit_publish <- function(x, options = NULL, ...) {
  if (!identical(getOption("predictmeans.knit"), "publish")) return(knitr::normal_print(x))
  tab <- tryCatch(pm_publish(x), error = function(e) NULL)        # (a result pm_publish() cannot set: the console view)
  if (is.null(tab)) return(knitr::normal_print(x))
  knitr::knit_print(tab, options = options, ...)
}
#' @exportS3Method knitr::knit_print
knit_print.predictmeans <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.contrastmeans <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_curves <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_slopes <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_joint <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_ranef <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_permmodels <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_varcomp <- pm_knit_publish
#' @exportS3Method knitr::knit_print
knit_print.pm_semi_anova <- pm_knit_publish
