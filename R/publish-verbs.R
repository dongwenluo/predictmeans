## Verbs that change how a pm_publish() table is shown (headers, notes, caption, digits), a number for the running
## text read from the table, and tables side by side or one above the other. None of them changes a number.

#' Change, quote and combine publication tables
#'
#' Small functions that change how a \code{\link{pm_publish}} table is shown and return the table, so they can be
#' piped; none of them changes a number. \code{pm_inline()} gives one number (or a few) of the table for the running
#' text, written exactly as the table writes it. \code{pm_publish_merge()} puts tables of several responses side by
#' side under spanning headers; \code{pm_publish_stack()} puts tables one above the other.
#'
#' @param x A \code{pm_publish} table.
#' @param ... \code{pm_publish_header()}: new labels, named by column key or role (\code{estimate = "Yield (t/ha)"});
#'   the keys and roles are in \code{x$cols}. \code{pm_publish_note()}: notes to add (strings).
#'   \code{pm_publish_digits()}: decimals by role (\code{estimate = 1, p.value = 4}).
#' @param drop Kinds of notes to leave out (\code{x$notes$kind}, e.g. \code{"sed_lsd"}; \code{"user"} for notes
#'   added before).
#' @param caption The caption (one string), or \code{NULL} for none.
#' @param row The row: its labels in the order of the row headers (\code{c("Golden Rain", "0.2")}), or one
#'   string with them joined by \code{":"}.
#' @param pattern The text, with column keys or roles in braces: \code{{estimate}}, \code{{std.error}},
#'   \code{{conf.low}}, \code{{conf.high}}, \code{{p.value}}, \code{{df}}, \code{{letters}}, or a key such as
#'   \code{{rest}}.
#' @param col Which column when a role is in several: its label, key, spanning header or scale
#'   (\code{"model"}, \code{"response"}); in a wide table the level across (\code{"Marvellous"}).
#' @param decimal_mark The decimal mark.
#' @param tables A named list of \code{pm_publish} tables. Merged: the same rows; the names become the spanning
#'   headers. Stacked: the same columns; the names become row groups.
#' @return \code{pm_inline()}: a string; the others: a \code{pm_publish} table.
#' @details Notes found in every table of a merge or stack are kept once; the others start with the table's name.
#'   Each table keeps its own digits.
#' @seealso \code{\link{pm_publish}}, \code{\link{pm_publish_views}}
#' @examples
#' fm <- lm(yield ~ nitro * Variety + Block, data = transform(as.data.frame(nlme::Oats), nitro = factor(nitro)))
#' tb <- pm_publish(predictmeans(fm, "nitro", adj = "tukey"))
#' tb <- pm_publish_header(tb, estimate = "Yield (bushels/acre)")
#' tb <- pm_publish_caption(tb, "Table 1. Grain yield by nitrogen rate.")
#' tb <- pm_publish_note(tb, "Split-plot trial, 6 blocks.", drop = "df")
#' pm_publish_digits(tb, estimate = 1)
#' pm_inline(tb, "0.6", "{estimate} (95% CI {conf.low} to {conf.high})")
#' @name pm_publish_verbs
NULL

pm_publish_check <- function(x) {
  if (!inherits(x, "pm_publish")) stop("'x' must be a table made by pm_publish().", call. = FALSE)
  invisible(x)
}

#' @rdname pm_publish_verbs
#' @export
pm_publish_header <- function(x, ...) {
  pm_publish_check(x)
  lab <- list(...)
  if (!length(lab) || is.null(names(lab)) || any(!nzchar(names(lab))) ||
      !all(vapply(lab, function(v) is.character(v) && length(v) == 1, logical(1)))) {
    stop("pm_publish_header(): give the labels as key = \"label\" or role = \"label\".", call. = FALSE)
  }
  bad <- setdiff(names(lab), c(x$cols$key, x$cols$role))
  if (length(bad)) stop("pm_publish_header(): no column or role ", paste(bad, collapse = ", "), "; the keys: ",
                        paste(x$cols$key, collapse = ", "), ".", call. = FALSE)
  x$styling$labels[names(lab)] <- unlist(lab)
  x
}

#' @rdname pm_publish_verbs
#' @export
pm_publish_note <- function(x, ..., drop = NULL) {
  pm_publish_check(x)
  add <- unlist(list(...))
  if (length(add) && !is.character(add)) stop("pm_publish_note(): the notes must be strings.", call. = FALSE)
  if (length(drop)) {
    bad <- setdiff(drop, c(x$notes$kind, "user"))
    if (length(bad)) stop("pm_publish_note(): no note of kind ", paste(bad, collapse = ", "), "; the kinds: ",
                          paste(unique(c(x$notes$kind, "user")), collapse = ", "), ".", call. = FALSE)
    x$notes <- x$notes[!x$notes$kind %in% drop, , drop = FALSE]
    if ("user" %in% drop) x$styling$notes <- character(0)
  }
  x$styling$notes <- c(x$styling$notes, add)
  x
}

#' @rdname pm_publish_verbs
#' @export
pm_publish_caption <- function(x, caption) {
  pm_publish_check(x)
  if (!is.null(caption) && (!is.character(caption) || length(caption) != 1)) {
    stop("'caption' must be one string.", call. = FALSE)
  }
  x$caption <- caption
  x
}

#' @rdname pm_publish_verbs
#' @export
pm_publish_digits <- function(x, ...) {
  pm_publish_check(x)
  d <- unlist(list(...))
  if (!length(d) || is.null(names(d)) || !is.numeric(d) || anyNA(d) || any(d < 0)) {
    stop("pm_publish_digits(): give decimals by role, e.g. estimate = 1.", call. = FALSE)
  }
  bad <- setdiff(names(d), names(x$digits))
  if (length(bad)) stop("pm_publish_digits(): no role ", paste(bad, collapse = ", "), "; the roles: ",
                        paste(names(x$digits), collapse = ", "), ".", call. = FALSE)
  x$digits[names(d)] <- d
  if (!is.null(x$cells$digits)) {                                     # a merged table: the new digits for all
    role <- ifelse(is.na(x$cells$role), x$cols$role[match(x$cells$col, x$cols$key)], x$cells$role)
    x$cells$digits[role %in% names(d)] <- NA
  }
  x
}

#' @rdname pm_publish_verbs
#' @export
pm_inline <- function(x, row, pattern = "{estimate} ({conf.low}, {conf.high})", col = NULL, decimal_mark = ".") {
  pm_publish_check(x)
  g <- pm_publish_grid(x, decimal_mark = decimal_mark)
  rv <- as.matrix(x$rows[x$head])
  if (length(row) == 1 && length(x$head) > 1) row <- strsplit(row, ":", fixed = TRUE)[[1]]
  lab <- function(i) paste(rv[i, ], collapse = ":")
  if (length(row) != length(x$head)) {
    stop("pm_inline(): 'row' needs ", length(x$head), " label(s) (", paste(x$head, collapse = ", "), "), e.g. \"",
         lab(1), "\".", call. = FALSE)
  }
  i <- which(apply(rv, 1, function(r) all(r == row)))
  if (length(i) != 1) stop("pm_inline(): no row \"", paste(row, collapse = ":"), "\"; the rows: ",
                           paste(vapply(seq_len(nrow(rv)), lab, ""), collapse = ", "), ".", call. = FALSE)
  cols <- g$cols
  pick <- function(name) {
    if (name == "letters") {
      j <- which(cols$role == "estimate" & g$sup[i, ] != "")
      if (length(col)) j <- j[cols$label[j] %in% col | cols$key[j] %in% col | cols$span[j] %in% col |
                                cols$scale[j] %in% col]
      if (!length(j)) stop("pm_inline(): no letters in that row.", call. = FALSE)
      return(g$sup[i, j[1]])
    }
    j <- which(cols$key == name)
    if (!length(j)) {
      j <- which(cols$role == name)
      if (length(col)) j <- j[cols$label[j] %in% col | cols$key[j] %in% col | cols$span[j] %in% col |
                                cols$scale[j] %in% col]
    }
    if (length(j) != 1) {
      stop("pm_inline(): '{", name, "}' ", if (length(j)) paste0("is in columns ", paste(cols$key[j], collapse = ", "),
           ": choose one with 'col' or use its key") else "is no column of this table (or of 'col')",
           "; the keys: ", paste(cols$key, collapse = ", "), ".", call. = FALSE)
    }
    if (!nzchar(g$text[i, j])) stop("pm_inline(): '{", name, "}' is empty in that row.", call. = FALSE)
    g$text[i, j]
  }
  m <- gregexpr("\\{[^{}]+\\}", pattern)
  keys <- unique(gsub("[{}]", "", regmatches(pattern, m)[[1]]))
  out <- pattern
  for (k in keys) out <- gsub(paste0("{", k, "}"), pick(k), out, fixed = TRUE)
  out
}

## Tables of a merge or stack: a named list of pm_publish tables; their notes written out (each table's digits),
## kept once when in all tables, else headed by the table's name; each cell keeps its table's digits.
pm_publish_combine_check <- function(tables, what) {
  if (!is.list(tables) || length(tables) < 2 || is.null(names(tables)) || any(!nzchar(names(tables))) ||
      !all(vapply(tables, inherits, logical(1), "pm_publish"))) {
    stop(what, "(): 'tables' must be a named list of two or more pm_publish tables.", call. = FALSE)
  }
}

pm_publish_combine_notes <- function(tables) {
  txt <- lapply(tables, function(t) c(pm_publish_note_text(t), t$styling$notes))
  common <- Reduce(intersect, txt)
  own <- unlist(lapply(names(txt), function(nm) {
    v <- setdiff(txt[[nm]], common)
    if (length(v)) paste0(nm, ": ", v)
  }))
  data.frame(kind = rep(c("common", "table"), c(length(common), length(own))), text = c(common, own),
             stringsAsFactors = FALSE)
}

pm_publish_cell_digits <- function(t) {
  role <- ifelse(is.na(t$cells$role), t$cols$role[match(t$cells$col, t$cols$key)], t$cells$role)
  d <- unname(t$digits[ifelse(role %in% names(t$digits), role, "estimate")])
  if (!is.null(t$cells$digits)) d <- ifelse(is.na(t$cells$digits), d, t$cells$digits)
  d
}

pm_publish_labels_applied <- function(t) {
  lab <- t$styling$labels
  for (k in names(lab)) t$cols$label[t$cols$key == k | t$cols$role == k] <- lab[[k]]
  t$cols
}

#' @rdname pm_publish_verbs
#' @export
pm_publish_merge <- function(tables) {
  pm_publish_combine_check(tables, "pm_publish_merge")
  t1 <- tables[[1]]
  same <- vapply(tables, function(t) identical(t$head, t1$head) && identical(t$rows, t1$rows), logical(1))
  if (!all(same)) stop("pm_publish_merge(): the tables must have the same rows (", names(tables)[!same][1],
                       " differs from ", names(tables)[1], ").", call. = FALSE)
  cols <- cells <- NULL
  for (nm in names(tables)) {
    t <- tables[[nm]]
    k <- which(names(tables) == nm)
    cl <- pm_publish_labels_applied(t)
    cl$span <- ifelse(nzchar(cl$span), paste0(nm, ": ", cl$span), nm)
    pre <- paste0("t", k, ".")
    cl$key <- paste0(pre, cl$key)
    ce <- t$cells
    ce$digits <- pm_publish_cell_digits(t)
    ce$col <- paste0(pre, ce$col)
    ce$role <- ifelse(is.na(ce$role), t$cols$role[match(t$cells$col, t$cols$key)], ce$role)
    cols <- rbind(cols, cl)
    cells <- rbind(cells, ce)
  }
  out <- t1
  out$cols <- cols
  out$cells <- cells
  out$notes <- pm_publish_combine_notes(tables)
  out$note_values <- NULL
  out$styling <- list(labels = character(0), notes = character(0))
  out$type <- "merged"
  out$settings <- lapply(tables, `[[`, "settings")
  out
}

#' @rdname pm_publish_verbs
#' @export
pm_publish_stack <- function(tables) {
  pm_publish_combine_check(tables, "pm_publish_stack")
  t1 <- tables[[1]]
  cl1 <- pm_publish_labels_applied(t1)
  same <- vapply(tables, function(t) identical(t$head, t1$head) &&
                   identical(pm_publish_labels_applied(t)[c("key", "label", "span")], cl1[c("key", "label", "span")]),
                 logical(1))
  if (!all(same)) stop("pm_publish_stack(): the tables must have the same columns (", names(tables)[!same][1],
                       " differs from ", names(tables)[1], ").", call. = FALSE)
  rows <- cells <- NULL
  for (nm in names(tables)) {
    t <- tables[[nm]]
    r <- t$rows
    r$block <- ifelse(nzchar(r$block), paste0(nm, ":", r$block), nm)
    r <- cbind(.table = nm, r, stringsAsFactors = FALSE)
    ce <- t$cells
    ce$digits <- pm_publish_cell_digits(t)
    ce$role <- ifelse(is.na(ce$role), t$cols$role[match(t$cells$col, t$cols$key)], ce$role)
    ce$row <- ce$row + if (is.null(rows)) 0L else nrow(rows)
    rows <- rbind(rows, r)
    cells <- rbind(cells, ce)
  }
  rownames(rows) <- NULL
  out <- t1
  out$rows <- rows
  out$head <- c(".table", t1$head)
  out$cols <- cl1
  out$cells <- cells
  out$notes <- pm_publish_combine_notes(tables)
  out$note_values <- NULL
  out$styling <- list(labels = character(0), notes = character(0))
  out$type <- "stacked"
  out$settings <- lapply(tables, `[[`, "settings")
  out
}
