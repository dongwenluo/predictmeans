## pm_publish() of Bayesian results: predictmeans() (means, pairs, class probabilities) and contrastmeans(). The rows of
## differences are those of every result (pm_publish_pairs_like(), R/publish.R), with the posterior median, SD, credible
## limits and pd.

#' @rdname pm_publish
#' @export
pm_publish.pm_bayesmeans <- function(x, table = c("means", "pairs", "probs"), digits = 2, caption = NULL, ...) {
  table <- match.arg(table)
  if (table == "probs") return(pm_publish_probs(x, digits, caption))
  if (table == "pairs") {
    if (is.null(x$pairs)) stop("This result has no pairs: adj = \"none\" compares the means.", call. = FALSE)
    return(pm_publish_pairs(x, digits, caption))
  }
  s <- x$settings
  vars <- strsplit(s$modelterm, ":", fixed = TRUE)[[1]]
  head <- c(s$atvar, setdiff(vars, s$atvar))
  m <- pm_publish_sort(x$means, head)
  back <- !is.null(m$response)
  ec <- pm_publish_est_cols("Median", pm_publish_pct(s), span = if (back) "Model scale" else "",
                            back_span = if (back) "Response scale")
  ec$cols$label[ec$cols$key == "se"] <- "Posterior SD"
  ec$map$se <- "posterior.sd"
  lt <- pm_publish_letters(m)
  cells <- pm_publish_cells(m, ec$map, lt, if (back) "rest" else "est")
  notes <- pm_publish_notes(
    df = pm_publish_draws_note(s),
    scale = if (!is.null(s$scale)) paste0("Scale: ", s$scale, "."),
    back_transform = if (back) paste0("Response scale: ", s$back_transform$estimate, "."),
    letters = if (!is.null(lt)) paste0("Means sharing a letter: the simultaneous band of their difference holds 0 ",
                                       "(not evidence that they are equal)."),
    not_estimable = if (anyNA(m$estimate)) "\u2013 : not estimable from this design.",
    probs = if (!is.null(x$probs)) "The class probabilities: pm_publish(x, table = \"probs\").")
  pm_publish_new(pm_publish_rows(m, head, s$atvar), head, ec$cols, cells,
                 pm_publish_note_df(notes, pm_publish_advice_notes(x)), digits, caption,
                 type = if (length(s$atvar)) "nested" else "long", settings = s)
}

#' @rdname pm_publish
#' @export
pm_publish.pm_bayescontrasts <- function(x, digits = 2, caption = NULL, ...) {
  pm_publish.contrastmeans(x, digits, caption, ...)
}

## What the numbers of a Bayesian table are (one wording: means and differences)
pm_publish_draws_note <- function(s, pd = FALSE) {
  paste0("Posterior medians, SDs and equal-tailed ", pm_publish_pct(s), " credible intervals of ", s$draws, " draws",
         if (pd) "; pd: the probability of direction", ".")
}

## The posterior probability within the margins ('equivalence'), on their scale
pm_publish_rope_note <- function(e) {
  v <- format(signif(pm_equiv_shown(e), 3), trim = TRUE)
  noun <- attr(e, "noun")
  paste0("P(within margins): the posterior probability that the ", if (is.null(noun)) "difference" else noun,
         " is between ", v[1], " and ", v[2], ".")
}
