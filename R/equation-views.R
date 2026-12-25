## Views of a pm_equation() (design: dev/review-equations.md, part C): its lines are made of small nodes (symbols,
## variables, numbers, indicators, functions, distributions); each view renders the same nodes. This file is the only
## place where an equation becomes text: plain text (Unicode Greek letters where the console has UTF-8), LaTeX
## (align*) and Markdown (pandoc $$ math, which pandoc turns into native Word equations).

## ----- nodes (made by R/equation.R) -------------------------------------------------------------------------------

## A symbol: one part (alpha_i, beta_1) or a bracket of parts ((alpha gamma)_ij); each part a name (Greek or Latin)
## with its own subscript; 'sub' the subscript of the whole; 'sup' a superscript (sigma^2); 'hat' an estimate. subtext:
## 'sub' is text (a term's name), with the index 'idx' after it.
pm_eq_sym <- function(name, sub = "", part_sub = "", sup = "", hat = FALSE, subtext = FALSE, idx = "") {
  list(k = "sym", parts = lapply(seq_along(name), function(i) list(name = name[i], sub = rep_len(part_sub, length(name))[i])),
       sub = sub, sup = sup, hat = hat, subtext = subtext, idx = idx)
}
## A matrix or vector (bold in LaTeX) with a subscript of text and an index after it ('hat' "t": transposed); the direct
## product of matrices
pm_eq_mat <- function(name, sub = "", hat = "", idx = "") list(k = "mat", name = name, sub = sub, hat = hat, idx = idx)
pm_eq_kron <- function(nodes) list(k = "kron", nodes = nodes)
## A column vector of nodes: (u_0k, u_1k)'.
pm_eq_vec <- function(nodes) list(k = "vec", nodes = nodes)
## A variable of the data (an R expression as text) with the observation subscript.
pm_eq_var <- function(label, sub = "", hat = FALSE) list(k = "var", label = label, sub = sub, hat = hat)
pm_eq_num <- function(v) list(k = "num", v = v)
## [f = b]: 1 at level b of f, else 0.
pm_eq_ind <- function(var, level, sub = "") list(k = "ind", var = var, level = level, sub = sub)
pm_eq_txt <- function(s) list(k = "txt", s = s)
## A function of a node: link functions (log, logit, probit, cloglog, inverse, sqrt, inverse2), E().
pm_eq_fun <- function(f, arg) list(k = "fun", f = f, arg = arg)
## A distribution: N(0, sigma^2), Poisson(lambda), ...; args are nodes.
pm_eq_dist <- function(f, args) list(k = "dist", f = f, args = args)
## P(y <= c): the cumulative probability of an ordinal response ('hat': estimated).
pm_eq_cum <- function(y, c = "c", hat = FALSE) list(k = "cum", y = y, c = c, hat = hat)
## A function of time: h(t), h_0(t) (a symbol with "(t)" after its subscript).
pm_eq_at <- function(sym, arg = "t") list(k = "at", sym = sym, arg = arg)
## A product of nodes (written side by side).
pm_eq_prod <- function(...) list(k = "prod", nodes = list(...))
## A term of a sum: its sign and nodes; a line: left side, relation and the terms of the right side.
pm_eq_term <- function(..., sign = 1) list(sign = sign, nodes = list(...))
pm_eq_line <- function(lhs, rhs, rel = "=") list(lhs = lhs, rel = rel, rhs = rhs)

## ----- rendering ------------------------------------------------------------------------------------------------

pm_eq_greek <- c(alpha = "\u03b1", beta = "\u03b2", gamma = "\u03b3", delta = "\u03b4", epsilon = "\u03b5",
                 zeta = "\u03b6", eta = "\u03b7", theta = "\u03b8", iota = "\u03b9", kappa = "\u03ba",
                 lambda = "\u03bb", mu = "\u03bc", nu = "\u03bd", xi = "\u03be", pi = "\u03c0", rho = "\u03c1",
                 sigma = "\u03c3", tau = "\u03c4", upsilon = "\u03c5", phi = "\u03c6", chi = "\u03c7", psi = "\u03c8",
                 omega = "\u03c9", Sigma = "\u03a3", Phi = "\u03a6", Lambda = "\u039b")

## The renderer of a view: "text" (Unicode where the console has UTF-8, else Greek names), "latex" (also used
## inside Markdown math). 'digits': significant digits of numbers.
pm_eq_style <- function(view, digits = 4) {
  list(view = view, utf8 = view == "text" && isTRUE(l10n_info()[["UTF-8"]]), digits = digits)
}

pm_eq_tex_text <- function(s) {
  s <- gsub("\\", "\\textbackslash{}", s, fixed = TRUE)
  gsub("([_&%#$^{}~])", "\\\\\\1", s)
}

## A name: Greek letters by name, else Latin (one letter in math italic, longer names as text).
pm_eq_name <- function(n, st) {
  if (n %in% names(pm_eq_greek)) {
    return(if (st$view == "latex") paste0("\\", n) else if (st$utf8) pm_eq_greek[[n]] else n)
  }
  if (st$view == "latex") (if (nchar(n) == 1 && grepl("^[A-Za-z]$", n)) n else paste0("\\text{", pm_eq_tex_text(n), "}"))
  else n
}

pm_eq_subsup <- function(x, sub, sup, st) {
  if (st$view == "latex") {
    paste0(x, if (nzchar(sub)) paste0("_{", sub, "}"), if (nzchar(sup)) paste0("^{", sup, "}"))
  } else {
    paste0(x, if (nzchar(sub)) paste0("_", sub), if (nzchar(sup)) (if (st$utf8 && sup == "2") "\u00b2" else paste0("^", sup)))
  }
}

pm_eq_hat <- function(x, st, wide = FALSE) {
  if (st$view == "latex") return(paste0(if (wide) "\\widehat{" else "\\hat{", x, "}"))
  if (st$utf8 && !wide) paste0(x, "\u0302") else paste0("fitted ", x)
}

## A variable: an R expression with the observation subscript on each variable name: names, numbers, + - * / ^,
## log, exp, sqrt, I(); any other call as text with the subscript after it.
pm_eq_render_var <- function(nd, st) {
  e <- tryCatch(str2lang(nd$label), error = function(err) NULL)
  out <- if (is.null(e)) pm_eq_expr_text(nd$label, nd$sub, st) else pm_eq_render_expr(e, nd$sub, st)
  if (isTRUE(nd$hat)) pm_eq_hat(out, st, wide = nchar(nd$label) > 1) else out
}

pm_eq_expr_text <- function(txt, sub, st) {
  pm_eq_subsup(if (st$view == "latex") paste0("\\text{", pm_eq_tex_text(txt), "}") else txt, sub, "", st)
}

pm_eq_render_expr <- function(e, sub, st, top = TRUE) {
  latex <- st$view == "latex"
  if (is.name(e)) return(pm_eq_subsup(pm_eq_name(as.character(e), st), sub, "", st))
  if (is.numeric(e)) return(format(e))
  if (!is.call(e)) return(pm_eq_expr_text(deparse1(e), sub, st))
  f <- as.character(e[[1]])
  r <- function(z) pm_eq_render_expr(z, sub, st, top = FALSE)
  if (f == "(" && length(e) == 2) return(paste0("(", r(e[[2]]), ")"))
  if (f == "I" && length(e) == 2) return(pm_eq_render_expr(e[[2]], sub, st, top))
  if (f %in% c("+", "-", "*", "/") && length(e) == 3) {
    op <- switch(f, "*" = if (latex) " \\times " else " * ", paste0(" ", f, " "))
    out <- paste0(r(e[[2]]), op, r(e[[3]]))
    return(if (top) out else paste0("(", out, ")"))
  }
  if (f == "-" && length(e) == 2) return(paste0("-", r(e[[2]])))
  if (f == "^" && length(e) == 3) {
    return(if (latex) paste0(r(e[[2]]), "^{", r(e[[3]]), "}") else
      paste0(r(e[[2]]), if (st$utf8 && identical(e[[3]], 2)) "\u00b2" else paste0("^", r(e[[3]]))))
  }
  if (f %in% c("log", "exp", "sqrt", "log10", "log2") && length(e) == 2) {
    a <- pm_eq_render_expr(e[[2]], sub, st)
    if (!latex) return(paste0(f, "(", a, ")"))
    return(switch(f, log = paste0("\\log(", a, ")"), exp = paste0("\\exp(", a, ")"), sqrt = paste0("\\sqrt{", a, "}"),
                  log10 = paste0("\\log_{10}(", a, ")"), log2 = paste0("\\log_{2}(", a, ")")))
  }
  pm_eq_expr_text(deparse1(e), sub, st)
}

pm_eq_render <- function(nd, st) {
  switch(nd$k,
    sym = {
      if (nzchar(nd$sup) && nd$sup %in% names(pm_eq_greek)) nd$sup <- pm_eq_name(nd$sup, st)
      parts <- vapply(nd$parts, function(p) pm_eq_subsup(pm_eq_name(p$name, st), p$sub, "", st), "")
      if (isTRUE(nd$subtext) && st$view == "latex" && nzchar(nd$sub)) {
        nd$sub <- paste0("\\text{", pm_eq_tex_text(nd$sub), "}")
      }
      if (nzchar(nd$idx %||% "")) nd$sub <- paste0(nd$sub, if (nzchar(nd$sub)) ", ", nd$idx)
      if (length(parts) == 1) {
        p <- nd$parts[[1]]
        x <- pm_eq_name(p$name, st)
        if (isTRUE(nd$hat)) x <- pm_eq_hat(x, st)
        if (isTRUE(nd$subtext) && st$view != "latex" && nzchar(nd$sub)) return(pm_eq_subsup(x, paste0("{", nd$sub, "}"),
                                                                                           nd$sup, st))
        pm_eq_subsup(x, paste0(p$sub, nd$sub), nd$sup, st)
      } else {
        x <- paste0("(", paste(parts, collapse = ""), ")")
        if (isTRUE(nd$hat)) x <- pm_eq_hat(x, st, wide = TRUE)
        pm_eq_subsup(x, nd$sub, nd$sup, st)
      }
    },
    var = pm_eq_render_var(nd, st),
    num = pm_eq_format_num(nd$v, st),
    ind = {
      v <- pm_eq_render_var(pm_eq_var(nd$var, nd$sub), st)
      l <- if (st$view == "latex") paste0("\\text{", pm_eq_tex_text(nd$level), "}") else nd$level
      paste0("[", v, " = ", l, "]")
    },
    txt = if (st$view == "latex") paste0("\\text{", pm_eq_tex_text(nd$s), "}") else nd$s,
    fun = {
      a <- pm_eq_render(nd$arg, st)
      if (st$view == "latex") {
        switch(EXPR = nd$f, identity = a, log = paste0("\\log(", a, ")"), logit = paste0("\\operatorname{logit}(", a, ")"),
               probit = paste0("\\Phi^{-1}(", a, ")"), cloglog = paste0("\\log\\{-\\log(1 - ", a, ")\\}"),
               inverse = paste0("1/", a), inverse2 = paste0("1/", a, "^{2}"), sqrt = paste0("\\sqrt{", a, "}"),
               loglog = paste0("-\\log\\{-\\log(", a, ")\\}"), cauchit = paste0("\\tan\\{\\pi(", a, " - 1/2)\\}"),
               E = paste0("\\mathrm{E}(", a, ")"), Var = paste0("\\mathrm{Var}(", a, ")"),
               paste0("\\operatorname{", nd$f, "}(", a, ")"))
      } else {
        switch(EXPR = nd$f, identity = a, probit = paste0(pm_eq_name("Phi", st), "^-1(", a, ")"),
               cloglog = paste0("log(-log(1 - ", a, "))"), inverse = paste0("1/", a), inverse2 = paste0("1/", a, "^2"),
               loglog = paste0("-log(-log(", a, "))"), cauchit = paste0("tan(", pm_eq_name("pi", st), " (", a, " - 1/2))"),
               paste0(nd$f, "(", a, ")"))
      }
    },
    at = paste0(pm_eq_render(nd$sym, st), "(", nd$arg, ")"),
    mat = {
      x <- pm_eq_name(nd$name, st)
      t <- identical(nd$hat, "t")
      idx <- if (nzchar(nd$idx)) paste0(", ", nd$idx)
      if (st$view != "latex") {
        sub <- paste0(nd$sub, idx)
        return(paste0(pm_eq_subsup(x, if (nchar(sub) > 1) paste0("{", sub, "}") else sub, "", st), if (t) "'"))
      }
      sub <- paste0(if (nchar(nd$sub) > 1) paste0("\\text{", pm_eq_tex_text(nd$sub), "}") else nd$sub, idx)
      pm_eq_subsup(paste0(if (nd$name %in% names(pm_eq_greek)) "\\boldsymbol{" else "\\mathbf{", x, "}"), sub,
                   if (t) "\\top" else "", st)
    },
    kron = paste(vapply(nd$nodes, pm_eq_render, "", st = st), collapse = if (st$view == "latex") " \\otimes " else
      if (st$utf8) " \u2297 " else " (x) "),
    smooth = paste0(pm_eq_render(nd$sym, st), "(", paste(vapply(nd$args, pm_eq_render, "", st = st), collapse = ", "),
                    ")"),
    cum = {
      y <- pm_eq_render(nd$y, st)
      latex <- st$view == "latex"
      le <- if (latex) "\\le" else if (st$utf8) "\u2264" else "<="
      P <- if (latex) "\\Pr" else "P"
      if (isTRUE(nd$hat)) P <- if (latex) "\\widehat{\\Pr}" else pm_eq_hat("P", st)
      paste0(P, "(", y, " ", le, " ", nd$c, ")")
    },
    dist = {
      a <- paste(vapply(nd$args, pm_eq_render, "", st = st), collapse = ", ")
      paste0(if (st$view == "latex") paste0("\\mathrm{", nd$f, "}") else nd$f, "(", a, ")")
    },
    prod = paste(vapply(nd$nodes, pm_eq_render, "", st = st), collapse = if (st$view == "latex") "\\," else " "),
    pow = {
      b <- pm_eq_render(nd$base, st)
      e <- pm_eq_render(nd$exp, st)
      if (isTRUE(nd$abs)) b <- paste0("|", b, "|")
      if (st$view == "latex") paste0(b, "^{", e, "}") else paste0(b, "^(", gsub(" ", "", e), ")")
    },
    vec = paste0("(", paste(vapply(nd$nodes, pm_eq_render, "", st = st), collapse = ", "), ")",
                 if (st$view == "latex") "^{\\top}" else "'"),
    stop("unknown equation node '", nd$k, "'", call. = FALSE))
}

## Numbers by significant digits (never fixed decimals: a coefficient of a covariate in thousands keeps its digits).
pm_eq_format_num <- function(v, st) {
  s <- format(signif(v, st$digits), digits = st$digits, scientific = abs(v) >= 1e6 || (abs(v) < 1e-4 && v != 0),
              trim = TRUE)
  if (st$view == "latex" && grepl("e", s)) {
    m <- strsplit(s, "e", fixed = TRUE)[[1]]
    s <- paste0(m[1], " \\times 10^{", as.integer(m[2]), "}")
  }
  s
}

## The terms of a right side as text pieces with their signs ("+ 2.1 x", "- 0.3 [f = b]").
pm_eq_render_terms <- function(rhs, st) {
  vapply(seq_along(rhs), function(i) {
    t <- rhs[[i]]
    nodes <- t$nodes
    sgn <- t$sign
    # a negative number in front: its sign goes to the operator
    if (length(nodes) && nodes[[1]]$k == "num" && nodes[[1]]$v < 0) {
      nodes[[1]]$v <- -nodes[[1]]$v
      sgn <- -sgn
    }
    body <- paste(vapply(nodes, pm_eq_render, "", st = st), collapse = if (st$view == "latex") "\\," else " ")
    op <- if (sgn < 0) (if (i > 1) "- " else "-") else if (i > 1) "+ " else ""
    paste0(op, body)
  }, "")
}

## One line in a view, wrapped so that each row holds as many terms as fit: 76 characters of text (a console line),
## 90 characters of visible math in LaTeX and Markdown (typeset math is narrower: a full-width display line of a
## page), "lhs &= t1 + t2 + ... \\ &\quad + tk ...".
pm_eq_render_line <- function(ln, st, width = if (st$view == "latex") 90 else 76) {
  lhs <- paste(vapply(if (identical(ln$lhs$k, NULL)) ln$lhs else list(ln$lhs), pm_eq_render, "", st = st),
               collapse = " ")
  rel <- if (st$view == "latex") switch(ln$rel, "~" = "\\sim", ln$rel) else ln$rel
  pieces <- pm_eq_render_terms(ln$rhs, st)
  if (st$view == "latex") {
    if (!length(pieces)) return(paste0(lhs, " &", rel))
    rows <- pm_eq_fill(pieces, width, nchar(pm_eq_tex_visible(lhs)) + 3, pm_eq_tex_visible)
    return(paste0(c(paste0(lhs, " &", rel, " "), rep("&\\quad ", length(rows) - 1)), rows))
  }
  head <- paste0(lhs, " ", rel, " ")
  rows <- pm_eq_fill(pieces, width, nchar(head), nchar)
  paste0(c(head, rep(strrep(" ", nchar(head)), length(rows) - 1)), rows)
}

## Terms joined into rows, each as full as 'width' allows ('indent': the width of the left side; 'len': the
## visible length of a piece). A term longer than a row gets a row of its own.
pm_eq_fill <- function(pieces, width, indent, len) {
  rows <- character(0)
  cur <- ""
  for (p in pieces) {
    if (nzchar(cur) && indent + len(cur) + 1 + len(p) > width) {
      rows <- c(rows, cur)
      cur <- p
    } else {
      cur <- if (nzchar(cur)) paste(cur, p) else p
    }
  }
  c(rows, cur)
}

## The visible length of LaTeX math: text in \text{} and \mathrm{}, a Greek letter or other command as one
## character, no braces, sub- and superscript marks or spacing commands.
pm_eq_tex_visible <- function(x) {
  x <- gsub("\\\\(text|mathrm|operatorname)\\{([^{}]*)\\}", "\\2", x)
  x <- gsub("\\\\(,|;|quad|left|right)", "", x)
  x <- gsub("\\\\[A-Za-z]+", "x", x)
  nchar(gsub("[{}_^]", "", x))
}

## A sentence of text and nodes (the 'where' lines): nodes as inline math in LaTeX and Markdown.
pm_eq_render_sentence <- function(s, st, md = FALSE) {
  s <- Filter(Negate(is.null), s)
  paste(vapply(s, function(z) {
    if (is.character(z)) return(if (st$view == "latex" && !md) pm_eq_tex_text(z) else if (md) pm_md_escape(z) else z)
    m <- if (is.null(z$k)) paste(pm_eq_render_terms(z, st), collapse = " ") else pm_eq_render(z, st)
    if (st$view == "latex") paste0("$", m, "$") else m
  }, ""), collapse = "")
}

#' @rdname pm_equation
#' @param x A \code{pm_equation} object.
#' @param format \code{"text"} (the console; Unicode Greek letters where the console has UTF-8), \code{"latex"}
#'   (an \code{align*} environment and the notes as text) or \code{"markdown"} (pandoc \code{$$} math, which
#'   pandoc turns into native equations in Word).
#' @export
format.pm_equation <- function(x, format = c("text", "latex", "markdown"), ...) {
  format <- match.arg(format)
  st <- pm_eq_style(if (format == "text") "text" else "latex", x$digits)
  lines <- unlist(lapply(x$lines, pm_eq_render_line, st = st))
  where <- vapply(x$where, pm_eq_render_sentence, "", st = st, md = format == "markdown")
  notes <- if (format == "latex") pm_eq_tex_text(x$notes) else if (format == "markdown") pm_md_escape(x$notes) else
    x$notes
  switch(format,
    text = c(lines, if (length(where)) c("", where), if (length(notes)) c("", notes)),
    latex = c("\\begin{align*}", paste0(lines, c(rep(" \\\\", length(lines) - 1), "")), "\\end{align*}",
              if (length(where)) c("", paste0(where, c(rep(" \\\\", length(where) - 1), ""))),
              if (length(notes)) c("", notes)),
    markdown = c("$$", "\\begin{aligned}", paste0(lines, c(rep(" \\\\", length(lines) - 1), "")), "\\end{aligned}",
                 "$$", if (length(where)) c("", paste0(where, c(rep("\\", length(where) - 1), ""))),
                 if (length(notes)) c("", paste0(notes, c(rep("\\", length(notes) - 1), "")))))
}

#' @rdname pm_equation
#' @export
print.pm_equation <- function(x, ...) {
  cat(format(x, "text"), sep = "\n")
  pm_print_advice(x)
  invisible(x)
}

#' @rdname pm_equation
#' @param options Chunk options (from knitr; not used).
#' @exportS3Method knitr::knit_print
knit_print.pm_equation <- function(x, options = NULL, ...) {
  latex <- isTRUE(knitr::is_latex_output())
  knitr::asis_output(paste(c("", format(x, if (latex) "latex" else "markdown"), ""), collapse = "\n"),
                     meta = if (latex && requireNamespace("rmarkdown", quietly = TRUE))
                       list(rmarkdown::latex_dependency("amsmath")))
}
