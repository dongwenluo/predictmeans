## Word view of a pm_publish() table: a flextable (Suggests) with horizontal rules only, spanning headers, letters
## as superscripts, the outer row blocks merged (rotated when the label fits) and the notes in the footer. Draws
## pm_publish_grid() only.

#' @rdname pm_publish_views
#' @param font_size Font size in points of the Word table (the footer one point smaller).
#' @exportS3Method flextable::as_flextable
as_flextable.pm_publish <- function(x, letters = c("superscript", "column"), ci = c("columns", "joined"),
                                    rotate = TRUE, decimal_mark = ".", font_size = 9, ...) {
  if (!requireNamespace("flextable", quietly = TRUE)) {
    stop("as_flextable() of a pm_publish table needs the 'flextable' package: install.packages(\"flextable\").",
         call. = FALSE)
  }
  g <- pm_publish_grid(x, letters = match.arg(letters), ci = match.arg(ci), decimal_mark = decimal_mark)
  nh <- length(g$head)
  hk <- paste0(".h", seq_len(nh))
  d <- data.frame(g$rowlab, g$text, stringsAsFactors = FALSE, check.names = FALSE)
  names(d) <- c(hk, g$cols$key)
  nested <- g$nested && nh > 1
  if (nested) d[[1]] <- g$block                                       # one label per block, merged below
  ft <- flextable::flextable(d)
  ft <- flextable::set_header_labels(ft, values = stats::setNames(as.list(c(g$head, g$cols$label)), names(d)))
  sp <- pm_publish_spans(g$cols)
  if (!is.null(sp)) {
    ft <- flextable::add_header_row(ft, values = c(rep("", nh), sp$label), colwidths = c(rep(1, nh), sp$n))
  }
  # letters as superscripts after the number
  for (j in which(colSums(g$sup != "") > 0)) {
    i <- which(g$sup[, j] != "")
    ft <- flextable::compose(ft, i = i, j = g$cols$key[j],
                             value = flextable::as_paragraph(flextable::as_chunk(g$text[i, j]),
                                                             flextable::as_sup(g$sup[i, j])))
  }
  ft <- flextable::align(ft, j = seq_len(nh), align = "left", part = "all")
  ft <- flextable::align(ft, j = nh + which(g$cols$role != "letters"), align = "right", part = "all")
  if (!is.null(sp)) ft <- flextable::align(ft, i = 1, align = "center", part = "header")
  # rules: top, under the headers (and under each spanning header), above the summary rows, bottom
  ft <- flextable::border_remove(ft)
  thick <- officer::fp_border(width = 1)
  thin <- officer::fp_border(width = 0.5)
  ft <- flextable::hline_top(ft, border = thick, part = "header")
  ft <- flextable::hline_bottom(ft, border = thin, part = "header")
  if (!is.null(sp)) {
    for (k in which(nzchar(sp$label))) {
      ft <- flextable::hline(ft, i = 1, j = nh + sp$start[k] + seq_len(sp$n[k]) - 1, border = thin, part = "header")
    }
  }
  s1 <- which(g$kind == "summary")[1]
  if (!is.na(s1) && s1 > 1) ft <- flextable::hline(ft, i = s1 - 1, border = thin, part = "body")
  ft <- flextable::hline_bottom(ft, border = thick, part = "body")
  if (nested) {
    ft <- flextable::merge_v(ft, j = 1)
    blocks <- rle(g$block)
    rot <- pm_publish_rotate_fits(g, rotate)
    if (rot) {
      ft <- flextable::rotate(ft, j = 1, rotation = "btlr", align = "center", part = "body")
      ft <- flextable::align(ft, j = 1, align = "center", part = "body")
    } else {
      ft <- flextable::valign(ft, j = 1, valign = "top", part = "body")
    }
    ends <- cumsum(blocks$lengths)
    ends <- ends[-length(ends)]
    if (length(ends)) ft <- flextable::hline(ft, i = ends, border = officer::fp_border(width = 0.25, color = "grey60"),
                                             part = "body")
  }
  if (length(g$notes)) ft <- flextable::add_footer_lines(ft, values = g$notes)
  if (!is.null(g$caption) && nzchar(g$caption)) ft <- flextable::set_caption(ft, caption = g$caption)
  ft <- flextable::fontsize(ft, size = font_size, part = "all")
  ft <- flextable::fontsize(ft, size = font_size - 1, part = "footer")
  ft <- flextable::padding(ft, padding.top = 1, padding.bottom = 1, part = "all")
  ft <- flextable::autofit(ft)
  if (nested && rot) ft <- flextable::width(ft, j = 1, width = 0.3)  # autofit measures the unrotated label
  ft
}
