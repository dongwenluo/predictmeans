# pm_equation() checked by its value: the fitted equation evaluated on the data must give predict().

# The right side of a fitted equation evaluated from its nodes at the rows of the fit's data (tests: it must equal
# predict() on the link scale; this checks the pairing of coefficients, indicators and columns, not the text).
# 'smooth_terms': predict(fit, type = "terms") of a gam; a term with a smooth takes its column (which already holds
# its indicator or numeric by).
pm_eq_eval <- function(eq, line = 1, data = NULL, smooth_terms = NULL) {
  p <- eq$parts
  mf <- if (is.null(data)) p$data else data
  val <- function(nd) {
    switch(nd$k, num = nd$v,
      ind = as.numeric(as.character(mf[[nd$var]]) == nd$level),
      var = if (nd$label %in% colnames(p$X)) p$X[, nd$label] else if (nd$label %in% names(mf)) mf[[nd$label]] else
        if (paste0("offset(", nd$label, ")") %in% names(mf)) mf[[paste0("offset(", nd$label, ")")]] else
          if (nd$label %in% p$offsets && "(offset)" %in% names(mf)) mf[["(offset)"]] else
            eval(str2lang(nd$label), mf, environment(stats::formula(p$terms))),
      stop("node '", nd$k, "' has no value"))
  }
  term_val <- function(t) {
    sm <- Filter(function(nd) nd$k == "smooth", t$nodes)
    if (length(sm)) return(t$sign * unname(smooth_terms[, sm[[1]]$label]))
    t$sign * Reduce(`*`, lapply(t$nodes, val), 1)
  }
  rowSums(vapply(eq$lines[[line]]$rhs, function(t) rep_len(term_val(t), nrow(mf)), numeric(nrow(mf))))
}

## The text of a pm_equation() with ASCII names (sigma, (x)) in every locale: in UTF-8 it has Greek letters.
eq_ascii <- function(eq) {
  old <- Sys.getlocale("LC_CTYPE")
  on.exit(suppressWarnings(Sys.setlocale("LC_CTYPE", old)))
  suppressWarnings(Sys.setlocale("LC_CTYPE", "C"))
  format(eq)
}
