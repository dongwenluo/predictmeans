## LaTeX view of a pm_publish() table: booktabs rules, threeparttable notes, outer row blocks as rotated
## \multirow labels (or group rows when a label is longer than its block). Draws pm_publish_grid() only.

## Text safe in LaTeX: the special characters escaped, the en dash and minus as LaTeX dashes.
pm_tex_escape <- function(x) {
  x <- gsub("\\", "\\textbackslash{}", x, fixed = TRUE)
  x <- gsub("([&%$#_{}])", "\\\\\\1", x)
  x <- gsub("~", "\\textasciitilde{}", x, fixed = TRUE)
  x <- gsub("^", "\\textasciicircum{}", x, fixed = TRUE)
  x <- gsub("<", "$<$", x, fixed = TRUE)
  x <- gsub(">", "$>$", x, fixed = TRUE)
  x <- gsub("\u2013", "--", x, fixed = TRUE)
  gsub("\u2212", "$-$", x, fixed = TRUE)
}

## The LaTeX packages the table needs.
pm_publish_latex_packages <- c("booktabs", "multirow", "graphicx", "threeparttable")

pm_publish_latex <- function(g, rotate = TRUE) {
  nh <- length(g$head)
  cell <- pm_tex_escape(g$text)
  has <- g$sup != ""
  cell[has] <- paste0(cell[has], "\\textsuperscript{", pm_tex_escape(g$sup[has]), "}")
  rh <- pm_tex_escape(g$rowlab)
  nested <- g$nested && nh > 1
  # the outer label of each block rotated along it, when it fits (about 2.5 characters per row); else group rows
  blocks <- if (nested) rle(g$block) else NULL
  fits <- nested && rotate && all(nchar(blocks$values) <= 2.5 * blocks$lengths + 1)
  group_rows <- nested && !fits
  keep_head <- if (group_rows) seq_len(nh)[-1] else seq_len(nh)
  ncol_all <- length(keep_head) + ncol(cell)
  spec <- paste0(strrep("l", length(keep_head)), paste(ifelse(g$cols$role == "letters", "l", "r"), collapse = ""))
  row_line <- function(v) paste0(paste(v, collapse = " & "), " \\\\")
  head <- character(0)
  sp <- pm_publish_spans(g$cols)
  if (!is.null(sp)) {
    off <- length(keep_head)
    s <- c(rep("", off), unlist(lapply(seq_len(nrow(sp)), function(i)
      if (nzchar(sp$label[i])) paste0("\\multicolumn{", sp$n[i], "}{c}{", pm_tex_escape(sp$label[i]), "}") else
        rep("", sp$n[i]))))
    rules <- paste(vapply(which(nzchar(sp$label)), function(i)
      paste0("\\cmidrule(lr){", off + sp$start[i], "-", off + sp$start[i] + sp$n[i] - 1, "}"), ""), collapse = " ")
    head <- c(row_line(s), rules)
  }
  head <- c(head, row_line(c(pm_tex_escape(g$head[keep_head]), pm_tex_escape(g$cols$label))))
  body <- character(0)
  first <- !duplicated(g$block)
  for (i in seq_len(nrow(cell))) {
    if (i > 1 && g$kind[i] == "summary" && g$kind[i - 1] != "summary") body <- c(body, "\\midrule")
    lab <- rh[i, keep_head]
    if (nested && first[i]) {
      if (i > 1) body <- c(body, "\\addlinespace")
      if (group_rows) {
        body <- c(body, paste0("\\multicolumn{", ncol_all, "}{l}{\\textit{", rh[i, 1], "}} \\\\"))
      } else {
        n <- blocks$lengths[match(g$block[i], blocks$values)]
        lab[1] <- if (fits) paste0("\\multirow{", n, "}{*}{\\rotatebox[origin=c]{90}{", rh[i, 1], "}}") else rh[i, 1]
      }
    } else if (nested && !group_rows) {
      lab[1] <- ""
    }
    body <- c(body, row_line(c(lab, cell[i, ])))
  }
  notes <- if (length(g$notes)) c("\\begin{tablenotes}[flushleft]\\footnotesize",
                                  paste("\\item", pm_tex_escape(g$notes)), "\\end{tablenotes}")
  c(paste0("% needs \\usepackage{", paste(pm_publish_latex_packages, collapse = ", "), "}"),
    "\\begin{table}[htbp]", "\\centering", "\\begin{threeparttable}",
    if (length(g$caption) && nzchar(g$caption)) paste0("\\caption{", pm_tex_escape(g$caption), "}"),
    paste0("\\begin{tabular}{", spec, "}"), "\\toprule", head, "\\midrule", body, "\\bottomrule", "\\end{tabular}",
    notes, "\\end{threeparttable}", "\\end{table}")
}
