## Views of pm_publish() tables (design: dev/review-publish.md). pm_publish_grid() is the only place numbers
## become text (rounding, en dash, "<0.001", letters, joined limits); each view draws its grid and writes nothing
## back to the model.

#' Draw a pm_publish Table
#'
#' @description
#' A \code{\link{pm_publish}} table drawn as plain text (\code{print()}, \code{format(x, "text")}), LaTeX
#' (\code{format(x, "latex")}: booktabs, multirow, graphicx and threeparttable), Markdown for pandoc
#' (\code{format(x, "markdown")}) or a \pkg{flextable} for Word and PowerPoint (\code{flextable::as_flextable(x)}).
#' In R Markdown or Quarto a chunk that returns the table draws it as LaTeX for a PDF and as Markdown otherwise.
#' @param x A \code{pm_publish} table.
#' @param format \code{"text"}, \code{"latex"} or \code{"markdown"}.
#' @param letters \code{"superscript"} (the default): the letters after each mean as superscripts;
#'   \code{"column"}: in a column of their own.
#' @param ci \code{"columns"} (the default): lower and upper limits in two columns; \code{"joined"}: one column
#'   "(lower, upper)".
#' @param rotate LaTeX and flextable: the labels of the outer row blocks (nested tables) run vertically along their
#'   block (\code{TRUE}, the default); LaTeX falls back to a group row when a label is longer than its block.
#' @param decimal_mark The decimal mark, \code{"."} or \code{","}.
#' @param ... Passed on to \code{format()} from \code{print()}; not used otherwise.
#' @return \code{format()}: a character vector (lines). \code{print()}: \code{x}, invisibly.
#'   \code{as_flextable()}: a \code{flextable}.
#' @seealso \code{\link{pm_publish}}
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#' tab <- pm_publish(predictmeans(fm, "nitro", adj = "tukey"), caption = "Grain yield")
#' tab
#' print(tab, letters = "column", ci = "joined")
#' cat(format(tab, "latex"), sep = "\n")
#' cat(format(tab, "markdown"), sep = "\n")
#' @name pm_publish_views
NULL

## A number as text with 'd' decimals: NA an en dash, +-Inf as Inf, p-values below 10^-d as "<0.001".
pm_publish_num <- function(v, d, p = FALSE, decimal_mark = ".") {
  out <- rep("\u2013", length(v))
  inf <- is.infinite(v)
  out[inf] <- ifelse(v[inf] > 0, "Inf", "-Inf")
  ok <- is.finite(v)
  r <- round(v[ok], d)
  r[r == 0] <- 0                                                     # (no "-0.00")
  out[ok] <- formatC(r, format = "f", digits = d, decimal.mark = decimal_mark)
  if (p) {
    small <- ok & v < 10^-d
    out[small] <- paste0("<", formatC(10^-d, format = "f", digits = d, decimal.mark = decimal_mark))
  }
  out
}

## The table as text: row headers, column headers (with spanning headers), cell texts and superscript letters.
pm_publish_grid <- function(x, letters = c("superscript", "column"), ci = c("columns", "joined"), decimal_mark = ".") {
  letters <- match.arg(letters)
  ci <- match.arg(ci)
  cols <- x$cols
  lab <- x$styling$labels
  for (k in names(lab)) {
    hit <- cols$key == k | cols$role == k
    if (!any(hit)) stop("pm_publish_header(): no column or role '", k, "'.", call. = FALSE)
    cols$label[hit] <- lab[[k]]
  }
  nr <- nrow(x$rows)
  txt <- matrix("", nr, nrow(cols), dimnames = list(NULL, cols$key))
  sup <- txt
  cl <- x$cells
  role <- pm_publish_cell_roles(x)
  d <- pm_publish_cell_digits(x)
  isp <- role %in% c("p.value", "p.adj")
  for (k in unique(cl$col[role == "df"])) {                          # a column of whole df: no decimals
    w <- role == "df" & cl$col == k & is.finite(cl$value)
    if (any(w) && all(cl$value[w] == round(cl$value[w]))) d[w] <- 0
  }
  num <- vapply(seq_len(nrow(cl)), function(i) pm_publish_num(cl$value[i], d[i], isp[i], decimal_mark), "")
  idx <- cbind(cl$row, match(cl$col, cols$key))
  txt[idx] <- num
  sup[idx] <- ifelse(is.na(cl$letters), "", cl$letters)
  # letters in a column of their own, after the column that has them
  if (letters == "column" && any(sup != "")) {
    for (j in rev(which(colSums(sup != "") > 0))) {                  # (from the right: j stays valid)
      key <- paste0("let.", cols$key[j])
      lt <- matrix(sup[, j], nr, 1, dimnames = list(NULL, key))
      txt <- cbind(txt[, seq_len(j), drop = FALSE], lt, txt[, -seq_len(j), drop = FALSE])
      cols <- rbind(cols[seq_len(j), ], pm_publish_cols(key, "", "letters", cols$scale[j], cols$span[j]),
                    cols[-seq_len(j), ])
    }
    sup <- matrix("", nr, ncol(txt))
  }
  # limits joined: each conf.low followed by its conf.high becomes "(lower, upper)"
  if (ci == "joined") {
    j <- which(cols$role == "conf.low")
    j <- j[j < nrow(cols) & cols$role[j + 1] == "conf.high"]
    if (length(j)) {
      for (k in j) {
        both <- nzchar(txt[, k]) & nzchar(txt[, k + 1])
        txt[both, k] <- paste0("(", txt[both, k], ", ", txt[both, k + 1], ")")
        cols$label[k] <- sub("^Lower ", "", cols$label[k])
        cols$label[k] <- if (grepl("%$", cols$label[k])) paste(cols$label[k], "CI") else cols$label[k]
      }
      txt <- txt[, -(j + 1), drop = FALSE]
      sup <- sup[, -(j + 1), drop = FALSE]
      cols <- cols[-(j + 1), ]
    }
  }
  rh <- as.matrix(x$rows[x$head])
  list(head = ifelse(x$head == ".table", "", x$head), rowlab = rh, block = x$rows$block, kind = x$rows$kind, cols = cols, text = txt, sup = sup,
       notes = c(pm_publish_note_text(x, decimal_mark), x$styling$notes), caption = x$caption,
       nested = any(nzchar(x$rows$block)))
}

## Whether the outer labels of a nested table are drawn rotated along their blocks: when asked and every label
## fits its block (about 2 characters per row); else the views use group rows (LaTeX) or unrotated labels (Word).
pm_publish_rotate_fits <- function(g, rotate = TRUE) {
  if (!rotate || !g$nested || length(g$head) < 2) return(FALSE)
  b <- rle(g$block)
  all(nchar(b$values) <= 2 * b$lengths + 1)
}

## The notes with their numbers ({df}, {sed}, {lsd}) written at the table's digits: one value when all are equal,
## else the range and the mean.
pm_publish_note_text <- function(x, decimal_mark = ".") {
  txt <- x$notes$text
  for (k in names(x$note_values)) {
    v <- x$note_values[[k]]
    if (is.null(v)) next
    dk <- if (k %in% c("pdf", "rdf")) "df" else k
    d <- if (dk == "df" && all(v == round(v))) 0 else x$digits[[dk]]
    # (as in the cells: decimals enough that a nonzero value is not 0.00 and a range does not read "a to a")
    w <- abs(v[is.finite(v) & v != 0])
    if (dk != "df" && length(w)) {
      need <- function(u) min(8, max(d, 1 - floor(log10(u))))
      if (min(w) < 0.5 * 10^-d) d <- need(min(w))
    }
    f <- function(u) pm_publish_num(u, d, decimal_mark = decimal_mark)
    if (dk != "df" && !pm_all_equal(v) && f(min(v)) == f(max(v)))      # (a range that would read "a to a")
      d <- min(8, max(d, 1 - floor(log10(diff(range(v))))))
    val <- if (pm_all_equal(v) || f(min(v)) == f(max(v))) f(v[1]) else
      paste0(f(min(v)), " to ", f(max(v)), " (mean ", f(mean(v)), ")")
    txt <- gsub(paste0("{", k, "}"), val, txt, fixed = TRUE)
  }
  txt
}

## Header rows: the spanning headers (when any) over the column labels.
pm_publish_spans <- function(cols) {
  sp <- cols$span
  if (!any(nzchar(sp))) return(NULL)
  r <- rle(sp)
  data.frame(label = r$values, n = r$lengths, start = cumsum(r$lengths) - r$lengths + 1, stringsAsFactors = FALSE)
}

#' @rdname pm_publish_views
#' @export
format.pm_publish <- function(x, format = c("text", "latex", "markdown"), letters = c("superscript", "column"),
                              ci = c("columns", "joined"), rotate = TRUE, decimal_mark = ".", ...) {
  format <- match.arg(format)
  g <- pm_publish_grid(x, letters, ci, decimal_mark)
  switch(format, text = pm_publish_text(g), latex = pm_publish_latex(g, rotate), markdown = pm_publish_markdown(g))
}

#' @rdname pm_publish_views
#' @export
print.pm_publish <- function(x, ...) {
  cat(format(x, "text", ...), sep = "\n")
  invisible(x)
}

## Row header texts: the outer value only on the first row of its block (nested tables).
pm_publish_rowtext <- function(g) {
  rh <- g$rowlab
  if (g$nested && ncol(rh) > 1) {
    first <- !duplicated(g$block)
    rh[!first, 1] <- ""
  }
  rh
}

## Plain text: rules above, below the header and at the bottom; numbers right aligned.
pm_publish_text <- function(g) {
  # superscript letters after the number, padded so the numbers of a column stay aligned
  cell <- g$text
  for (j in seq_len(ncol(cell))) {
    if (any(nzchar(g$sup[, j]))) {
      cell[, j] <- paste0(g$text[, j], " ", formatC(g$sup[, j], width = max(nchar(g$sup[, j])), flag = "-"))
    }
  }
  rh <- pm_publish_rowtext(g)
  heads <- c(g$head, g$cols$label)
  body <- cbind(rh, cell)
  nh <- length(g$head)
  utf8 <- isTRUE(l10n_info()[["UTF-8"]])
  ascii <- function(v) if (utf8) v else gsub("[\u2013\u2212]", "-", v)   # (before padding: a dash in any locale)
  body[] <- ascii(body)
  heads <- ascii(heads)
  g$notes <- ascii(g$notes)
  if (!is.null(g$caption)) g$caption <- ascii(g$caption)
  w <- pmax(nchar(heads), apply(body, 2, function(v) max(nchar(v), 0)))
  sp <- pm_publish_spans(g$cols)
  if (!is.null(sp)) {                                  # (a spanning header wider than its columns widens them)
    for (i in seq_len(nrow(sp))) {
      js <- nh + sp$start[i] + seq_len(sp$n[i]) - 1
      need <- nchar(sp$label[i]) - (sum(w[js]) + 2 * (sp$n[i] - 1))
      if (need > 0) w[js[length(js)]] <- w[js[length(js)]] + need
    }
  }
  pad <- function(v, j) if (j <= nh) formatC(v, width = w[j], flag = "-") else formatC(v, width = w[j])
  line <- function(v) paste(vapply(seq_along(v), function(j) pad(v[j], j), ""), collapse = "  ")
  total <- sum(w) + 2 * (length(w) - 1)
  rule <- strrep(if (utf8) "\u2500" else "-", total)
  out <- c(if (length(g$caption) && nzchar(g$caption)) g$caption, rule)
  if (!is.null(sp)) {
    s <- rep("", length(w))
    for (i in seq_len(nrow(sp))) {
      js <- nh + sp$start[i] + seq_len(sp$n[i]) - 1
      wid <- sum(w[js]) + 2 * (length(js) - 1)
      s[js[1]] <- formatC(sp$label[i], width = -wid)
      s[js[-1]] <- NA
    }
    keep <- !is.na(s)
    ww <- w
    for (i in seq_len(nrow(sp))) {
      js <- nh + sp$start[i] + seq_len(sp$n[i]) - 1
      ww[js[1]] <- sum(w[js]) + 2 * (length(js) - 1)
    }
    out <- c(out, paste(vapply(which(keep), function(j) formatC(s[j], width = -ww[j]), ""), collapse = "  "))
  }
  out <- c(out, line(heads), rule)
  for (i in seq_len(nrow(body))) {
    if (i > 1 && g$kind[i] == "summary" && g$kind[i - 1] != "summary") out <- c(out, rule)
    out <- c(out, line(body[i, ]))
  }
  c(sub("\\s+$", "", out), rule, g$notes)
}
