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
  pm_publish_pairs_like(x, p, s, list(rows = rows, head = "Contrast", adj = adj, sim = sim, type = "contrasts",
                                      equiv = !is.null(p$p.equiv) && length(s$equivalence) == 2), digits, caption)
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
    cmp <- if (is.null(d$contrast)) paste(d$level1, "-", d$level2) else d$contrast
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
    out <- pm_publish_pairs_like(x, d, s2, list(rows = rows, head = head, adj = adj, sim = !is.null(d$adj.conf.low),
                                                 type = "pairs"), digits, caption)
    if (!nested) out$caption <- if (is.null(caption)) paste("Difference", cmp[1]) else caption
    return(out)
  }
  fac <- setdiff(names(d)[seq_len(match("estimate", names(d)) - 1)], cv)
  d <- pm_publish_sort(d, fac, then = cv)
  rows <- pm_publish_rows(d, fac, fac, text = stats::setNames(list(lab(d[[cv]])), cv))
  sim <- !is.null(d$adj.conf.low)
  what <- if (table == "slopes") if (identical(as.numeric(s$deriv), 2)) "Curvature" else "Slope" else "Mean"
  back <- !is.null(d$response)
  if (back && sim && is.null(d$response.adj.conf.low)) {
    stop("This result has a simultaneous band on the model scale only.", call. = FALSE)
  }
  ec <- pm_publish_est_cols(what, pm_publish_pct(s), span = if (back) "Model scale" else "", sim = sim,
                            back_span = if (back) "Response scale")
  cols <- ec$cols
  map <- ec$map
  bayes <- identical(s$inference, "Bayesian")          # (posterior summaries, R/bayes-means.R)
  if (bayes) {
    cols$label[cols$key == "se"] <- "Posterior SD"
    map$se <- "posterior.sd"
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
    smooths = if (length(s$sm_left_out)) paste0("Smooths left out of the ", if (table == "slopes") "slopes" else
      "curves", " ('sm_term'): ", paste(s$sm_left_out, collapse = ", "), "."),
    df = if (bayes) paste0("Posterior medians, SDs and equal-tailed ", pm_publish_pct(s), " credible intervals of ",
                           s$draws, " draws.") else if (length(df)) paste0("Degrees of freedom (", s$df_method, "): {df}."),
    band = paste0("Limits: ", if (sim) paste0("simultaneous, ", pm_curve_band_label(x)) else "pointwise",
                  if (!bayes && !any(is.finite(d$df))) " (normal reference distribution)", "."),
    adjustment = if (!is.null(map$p) && map$p == "p.adj") paste0("p-values adjusted: ", pm_curve_band_label(x), "."),
    back_transform = if (back) paste0("Back-transformed by ", if (is.list(bt)) bt$by else "trans",
                                      if (bayes) " per draw" else "; SE on the model scale", "."),
    survey = pm_survey_text(s$survey_margins, s$weights))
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
    j <- which(abs(u - a) <= 1e-8 * max(abs(u), abs(a)))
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
#' @param intercept For \code{anova()} tables (and those of \code{permmodels()}): keep the \code{(Intercept)} row
#'   (\code{FALSE}, the default, leaves
#'   it out: in a Type III table it tests whether the average of the cell means is zero, which is not a question of
#'   the study; SAS and Genstat do not show it). \code{anova()} itself keeps the row.
#' @export
pm_publish.anova <- function(x, digits = 2, caption = NULL, intercept = FALSE, ...) {
  tab <- as.data.frame(x)
  if (!isTRUE(intercept)) tab <- tab[rownames(tab) != "(Intercept)", , drop = FALSE]
  if (!nrow(tab)) {
    stop("This anova table has no row", if (!isTRUE(intercept) && "(Intercept)" %in% rownames(as.data.frame(x)))
      " but (Intercept) (intercept = TRUE keeps it)", ".", call. = FALSE)
  }
  notes <- pm_publish_note_df(pm_publish_notes(method = pm_publish_heading(attr(x, "heading"))),
                              pm_publish_advice_notes(x))
  pm_publish_numtab(tab, "Term", notes, digits, caption)
}

## The heading of an anova table as one note: its lines as sentences (a line that ends with ":" runs on into the
## next); NULL without one.
pm_publish_heading <- function(h) {
  h <- trimws(gsub("\\s+", " ", unlist(strsplit(as.character(h), "\n", fixed = TRUE))))
  h <- sub("\\.$", "", h[nzchar(h)])
  if (length(h)) trimws(paste0(h, ifelse(grepl(":$", h), " ", ". "), collapse = ""))
}

## A table of numbers whose rows are terms (anova tables, permmodels() tables): every numeric column, its role from
## its name, its label the name unless 'labels' gives one; empty cells blank; whole-number columns (Df) without
## decimals.
pm_publish_numtab <- function(tab, head, notes, digits, caption, labels = NULL) {
  num <- names(tab)[vapply(tab, is.numeric, logical(1))]
  if (!length(num)) stop("This table has no numeric columns.", call. = FALSE)
  role <- ifelse(grepl("^Pr\\(|^P\\(|p.value|^p$", num), "p.value",
                 ifelse(grepl("(^|[^a-z])(Df|DF|df)($|[^a-z])|NumDF|DenDF|Df.res", num), "df",
                        ifelse(num == "Estimate", "estimate", ifelse(num %in% c("Std. Error", "SE"), "std.error",
                                                                      "statistic"))))
  rows <- stats::setNames(data.frame(rownames(tab), "", "value", stringsAsFactors = FALSE), c(head, "block", "kind"))
  keys <- paste0("c", seq_along(num))
  lab <- ifelse(num %in% names(labels), labels[num], num)
  cols <- pm_publish_cols(keys, unname(lab), role)
  cells <- pm_publish_cells(tab, stats::setNames(as.list(num), keys))
  cells <- cells[!is.na(cells$value), , drop = FALSE]                 # (empty in the table: blank, not "-")
  whole <- vapply(split(cells$value, cells$col), function(v) all(v == round(v)), logical(1))
  cells$digits <- ifelse(cells$col %in% names(whole)[whole] & !cols$role[match(cells$col, cols$key)] %in% "p.value",
                         0, NA)
  pm_publish_new(rows, head, cols, cells, notes, digits, caption, type = "anova", settings = NULL)
}

#' @rdname pm_publish
#' @export
pm_publish.pm_semi_anova <- function(x, table = c("fixed", "smooth"), digits = 2, caption = NULL,
                                     intercept = FALSE, ...) {
  table <- match.arg(table)
  if (table == "fixed") {
    out <- pm_publish(x$fixed, digits = digits, caption = caption, intercept = intercept)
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
  limits <- if (length(lim) == 2 && length(meth)) paste0("Limits of the variances by the ", meth, " method.")
  said <- c(limits, attr(x, "note"))
  notes <- pm_publish_note_df(pm_publish_notes(method = if (length(said)) paste(said, collapse = " "), tests = tnote),
                              pm_publish_advice_notes(x))
  cells <- pm_publish_cells(tab, map)
  cells <- cells[!(cells$col %in% c("lrt", "p") & is.na(cells$value)), , drop = FALSE]   # (not tested: blank)
  pm_publish_new(rows, "Component", cols, cells, notes, digits, caption, type = "varcomp", settings = NULL)
}

## ----- pm_slopes(), se_ranef(), pm_joint() and permmodels() results ---------------------------------------------

## A note put first (what the table is).
pm_publish_first_note <- function(notes, kind, text) {
  rbind(data.frame(kind = kind, text = text, stringsAsFactors = FALSE), notes)
}

#' @rdname pm_publish
#' @export
pm_publish.pm_slopes <- function(x, table = c("slopes", "pairs"), digits = 2, caption = NULL, ...) {
  table <- match.arg(table)
  s <- x$settings
  cv <- s[["covariate"]]
  resp <- identical(s$scale, "response")
  # what the slopes are of: the model scale (a link or transformed response named), or the back-transformed mean
  r <- s$response
  of <- if (is.null(r)) { if (identical(s$scale, "link")) "the linear predictor" else "the mean" } else
    if (!resp) pm_scale_label(s, "model") else
    paste0("the ", if (identical(s$trans_by, "the inverse link")) "" else "back-transformed ",
           if (isTRUE(r$family %in% c("binomial", "quasibinomial")) ||
               isTRUE(r$link %in% c("logit", "probit", "cloglog"))) "probability" else "mean", " of ", r$name)
  what <- paste0(if (table == "slopes") "Slopes" else "Differences between slopes", " of ", of, " per unit of ", cv,
                 ", at ", cv, " = ", format(signif(s$at, 4), trim = TRUE),
                 if (resp) paste0(" (response scale by ", s$trans_by, "; SE by the delta method)"), ".")
  s2 <- s
  s2$response <- NULL                                # (the scale is named in the first note)
  if (table == "pairs") {
    p <- x$pairs
    if (is.null(p) || !nrow(p)) stop("This result has no pairs (one slope).", call. = FALSE)
    rows <- data.frame(Comparison = paste(p$level1, "-", p$level2), block = "", kind = "value",
                       stringsAsFactors = FALSE)
    adj <- !identical(s$adjust, "none")
    out <- pm_publish_pairs_like(x, p, s2, list(rows = rows, head = "Comparison", adj = adj,
                                                sim = adj && !is.null(p$adj.conf.low), type = "pairs"),
                                 digits, caption)
  } else {
    d <- x$slopes
    fac <- names(d)[seq_len(match("estimate", names(d)) - 1)]
    if (!length(fac)) {                              # (one slope, no 'modelterm': its row is named by the covariate)
      d <- cbind(Covariate = cv, d)
      fac <- "Covariate"
    }
    d <- pm_publish_sort(d, fac)
    out <- pm_publish_pairs_like(x, d, s2, list(rows = pm_publish_rows(d, fac), head = fac, adj = FALSE,
                                                sim = FALSE, type = "slopes"), digits, caption)
    if (!is.null(d$estimable) && any(!d$estimable)) {
      out$notes <- rbind(out$notes, data.frame(kind = "not_estimable", text = "\u2013 : slope not estimable.",
                                               stringsAsFactors = FALSE))
    }
  }
  out$notes <- pm_publish_first_note(out$notes, "method", what)
  out
}

#' @rdname pm_publish
#' @export
pm_publish.pm_ranef <- function(x, digits = 2, caption = NULL, ...) {
  s <- attr(x, "settings")
  d <- as.data.frame(x)
  if (!nrow(d)) stop("This se_ranef() result has no rows.", call. = FALSE)
  d$Group <- d$group
  d$Term <- d$term
  d$Level <- as.character(d$level)
  # a block for each group and each term, when there are several (the notes name a single one)
  blocks <- c(if (length(unique(d$group)) > 1) "Group", if (length(unique(d$term)) > 1) "Term")
  if (length(blocks)) d <- pm_publish_sort(d, blocks)
  rows <- pm_publish_rows(d, c(blocks, "Level"), blocks)
  pct <- paste0(format(100 * s$conf_level), "%")
  lim <- c(paste("Lower", pct), paste("Upper", pct))
  pred <- !is.null(d$prediction)
  ec <- pm_publish_est_cols("BLUP", pct, span = if (pred) "Random effect" else "")
  cols <- ec$cols
  map <- ec$map
  if (pred) {
    cols <- rbind(cols, pm_publish_cols(c("pest", "pse", "plo", "phi"), c("Predicted", "SE", lim),
                                        c("estimate", "std.error", "conf.low", "conf.high"), "model",
                                        "Predicted value"))
    map <- c(map, list(pest = "prediction", pse = "prediction.std.error", plo = "prediction.conf.low",
                       phi = "prediction.conf.high"))
    if (!is.null(d$response)) {
      cols <- rbind(cols, pm_publish_cols(c("rest", "rse", "rlo", "rhi"), c("Predicted", "SE", lim),
                                          c("estimate", "std.error", "conf.low", "conf.high"), "response",
                                          "Response scale"))
      map <- c(map, list(rest = "response", rse = "response.std.error", rlo = "response.conf.low",
                         rhi = "response.conf.high"))
    }
  }
  cells <- pm_publish_cells(d, map)
  one <- function(v, what) if (length(unique(v)) == 1) paste0(what, " ", unique(v))
  single <- c(one(d$group, "of"), one(d$term, "for"))
  se <- if (s$type != "prediction") paste0("conditional, ", s$conditional) else
    paste0("prediction error, sqrt(Var(u_hat - u))", if (isTRUE(s$vcov_adjust))
      ", allowing for the estimated variance parameters" else ", variance parameters taken as known (SAS Std Err Pred)")
  notes <- pm_publish_notes(
    method = paste0("Predicted random effects (BLUPs)", if (length(single)) paste0(" ", paste(single, collapse = " ")),
                    if (s$scale != "identity") paste0(", on the ", s$scale, " scale"), "."),
    se = paste0("SE: ", se, "; limits: ", pct, " ", s$limits, if (any(is.finite(d$df)))
      paste0(", df ", paste(pm_df_range(d$df[is.finite(d$df)]), collapse = " to ")), "."),
    prediction = if (pred) paste0("Predicted value: the fixed part (other factors averaged as in predictmeans()) ",
                                  "plus the random effect; intercept rows only", if (any(is.finite(d$prediction.df)))
                                    paste0("; t limits, df ", paste(pm_df_range(d$prediction.df[is.finite(
                                      d$prediction.df)]), collapse = " to ")), if (!is.null(d$response))
                                    "; response scale by the inverse link (SE by the delta method)", "."))
  notes <- pm_publish_note_df(notes, pm_publish_advice_notes(x))
  head <- c(blocks, "Level")
  pm_publish_new(rows, head, cols, cells, notes, digits, caption, type = if (length(blocks)) "nested" else "long",
                 settings = s)
}

#' @rdname pm_publish
#' @export
pm_publish.pm_fa <- function(x, table = c("genotypes", "sites", "correlation"), digits = 2, caption = NULL, ...) {
  table <- match.arg(table)
  s <- x$settings
  FA <- x$factors$factor
  pct <- paste0(format(100 * s$conf_level), "%")
  explained <- paste0(paste0(FA, " ", pm_fa_pct(x$factors$percent), collapse = ", "),
                      if (s$k > 1) paste0(", together ", pm_fa_pct(x$factors$cumulative[s$k])))
  model <- paste0("Factor analytic summary of ", s$term,
                  if (length(s$specific)) paste0(" with ", paste(s$specific, collapse = " + ")), ".")
  if (table == "genotypes") {
    d <- x$genotypes[order(-x$genotypes$estimate), , drop = FALSE]
    ec <- pm_publish_est_cols("OP", pct)
    cols <- rbind(ec$cols, if (s$k > 1) pm_publish_cols("rmsd", "RMSD", "estimate"),
                  pm_publish_cols(FA, FA, "estimate", span = "Scores"))
    map <- c(ec$map, if (s$k > 1) list(rmsd = "rmsd"), stats::setNames(as.list(FA), FA))
    # (the number of sites with data, when it differs)
    n <- if (any(d$sites != nrow(x$sites))) list(`Sites with data` = as.character(d$sites)) else list()
    head <- c(s$genotype, names(n))
    rows <- pm_publish_rows(d, s$genotype, text = n)
    notes <- pm_publish_notes(
      method = paste0(model, " OP: overall performance, the mean FA1 loading of the levels of ", s$site,
                      " times the FA1 score",
                      if (s$k > 1) paste0("; RMSD: root mean square of the effects by ", s$site,
                                          " from the other factors"),
                      ". Genetic variance explained: ", explained, "."),
      se = paste0("SE: prediction error, ", if (s$vcov_adjust) "allowing for the estimated loadings and variances" else
        "loadings and variances taken as known", "; limits: ", pct, " ", s$limits, "."))
  } else {
    d <- x$sites
    lev <- as.character(d[[1]])
    if (table == "sites") {
      P <- paste0("percent.", FA)
      cols <- rbind(pm_publish_cols(FA, FA, "estimate", span = "Loadings"),
                    pm_publish_cols(c("specific", "variance"), c("Specific", "Total"), "vcov",
                                    span = "Genetic variance"),
                    pm_publish_cols(c(P, "percent"), c(FA, "Total"), "estimate", span = "% explained"))
      map <- as.list(stats::setNames(cols$key, cols$key))
      notes <- pm_publish_notes(method = paste0(model, " Loadings on their principal axes. Over all levels of ", s$site,
                                                " the factors explain ", explained, "."))
    } else {
      r <- x$correlation
      r[upper.tri(r, TRUE)] <- NA
      d <- data.frame(d[1], r, check.names = FALSE)
      k <- seq_len(ncol(r) - 1) + 1
      names(d)[k] <- paste0("r", k)
      cols <- pm_publish_cols(names(d)[k], lev[k - 1], "estimate")
      map <- as.list(stats::setNames(cols$key, cols$key))
      d <- d[-1, , drop = FALSE]
      notes <- pm_publish_notes(method = paste0(model, " Genetic correlations between the levels of ", s$site, "."))
    }
    head <- s$site
    rows <- pm_publish_rows(d, head)
  }
  cells <- pm_publish_cells(d, map)
  cells <- cells[!is.na(cells$value), , drop = FALSE]
  # (scores, percentages and correlations have no units: a value near 0 needs no more decimals)
  unitless <- startsWith(cells$col, "percent") | (table == "genotypes" & cells$col %in% FA) | table == "correlation"
  dec <- pm_publish_digits_of(digits)[["estimate"]]
  cells$digits <- ifelse(unitless, dec, NA)
  if (table == "genotypes" && s$k > 1) {                                  # (RMSD: those its largest values need)
    cells$digits[cells$col == "rmsd"] <- min(8, max(dec, 1 - floor(log10(max(d$rmsd, 1e-8)))))
  }
  notes <- pm_publish_note_df(notes, pm_publish_advice_notes(x))
  pm_publish_new(rows, head, cols, cells, notes, digits, caption, type = "long", settings = s)
}

#' @rdname pm_publish
#' @export
pm_publish.pm_joint <- function(x, digits = 2, caption = NULL, ...) {
  d <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  term <- attr(x, "modelterm")
  first <- if ("df1" %in% names(d)) match("df1", names(d)) else 1
  by <- names(d)[seq_len(first - 1)]
  bayes <- !is.null(d$p.contour)
  if (length(by)) {
    head <- by
    rows <- pm_publish_rows(d, by)
  } else {
    head <- "Term"
    rows <- data.frame(Term = if (is.null(term)) as.character(seq_len(nrow(d))) else term, block = "",
                       kind = "value", stringsAsFactors = FALSE)
  }
  zden <- !bayes && !any(is.finite(d$df2))           # (Wald tests: no denominator df)
  keys <- if (bayes) c("df1", "d2", "p") else c("df1", if (!zden) "df2", "F", "p")
  cols <- pm_publish_cols(keys, if (bayes) c("df", "D2", "p (posterior)") else
    c(if (zden) "df" else "Num df", if (!zden) "Den df", "F", "p"),
    if (bayes) c("df", "statistic", "p.value") else c("df", if (!zden) "df", "statistic", "p.value"))
  map <- if (bayes) list(df1 = "df1", d2 = "d2", p = "p.contour") else
    c(list(df1 = "df1"), if (!zden) list(df2 = "df2"), list(F = "statistic", p = "p.value"))
  cells <- pm_publish_cells(d, map)
  cells$digits <- ifelse(cells$col == "df1", 0, NA)
  hyp <- attr(x, "hypothesis")
  notes <- pm_publish_notes(
    method = if (!is.null(term)) paste0(if (identical(hyp, "contrasts")) "Joint test of the contrasts given over the means of "
                                        else "Test of equal means of ", term,
                                        if (length(by)) paste0(" within each level of ", paste(by, collapse = ":")), "."),
    df = if (bayes) attr(x, "method") else if (zden) "Wald tests: F = chi-square / df (no denominator df)." else
      paste0("Denominator df: ", attr(x, "df_method"), "."),
    vcov = if (!is.null(attr(x, "vcov"))) paste0("Covariance: ", attr(x, "vcov"), "."),
    survey = pm_survey_text(attr(x, "survey_margins"), attr(x, "survey_weights")))
  notes <- pm_publish_note_df(notes, pm_publish_advice_notes(x))
  pm_publish_new(rows, head, cols, cells, notes, digits, caption, type = "anova", settings = NULL)
}

#' @rdname pm_publish
#' @export
pm_publish.pm_permmodels <- function(x, table = c("anova", "coefficients"), digits = 2, caption = NULL,
                                     intercept = FALSE, ...) {
  table <- match.arg(table)
  tab <- if (table == "anova") x$ANOVA else x$COEFFICENTS
  if (is.null(tab)) stop("This result has no ", table, " table.", call. = FALSE)
  tab <- as.data.frame(tab, check.names = FALSE, stringsAsFactors = FALSE)
  if (table == "anova" && !isTRUE(intercept)) tab <- tab[rownames(tab) != "(Intercept)", , drop = FALSE]
  for (j in names(tab)) if (is.character(tab[[j]])) {           # (blank cells stored as text: numbers again)
    v <- suppressWarnings(as.numeric(tab[[j]]))
    if (identical(is.na(v), is.na(tab[[j]]) | !nzchar(trimws(tab[[j]])))) tab[[j]] <- v
  }
  # the note of the permutation (or bootstrap) p-values, worded for a table: the column as it is labelled
  txt <- if (table == "anova") x$notes$anova else x$notes$coef
  lab <- c(Perm_p_value = "Permutation p", Boot_p_value = "Bootstrap p")
  if (!is.null(txt)) {
    for (k in names(lab)) txt <- gsub(k, lab[[k]], txt, fixed = TRUE)
    txt <- gsub("[\u2018\u2019\u201c\u201d']", "", sub("^Note: ", "", txt))
  }
  notes <- pm_publish_note_df(pm_publish_notes(
    method = if (table == "anova") pm_publish_heading(attr(x$ANOVA, "heading")),
    resampling = if (length(txt)) paste(txt, collapse = " ")), pm_publish_advice_notes(x))
  pm_publish_numtab(tab, "Term", notes, digits, caption, labels = lab)
}

#' @rdname pm_publish
#' @export
pm_publish.pm_equation <- function(x, digits = 2, caption = NULL, ...) {
  # (without 'digits', each coefficient gets the decimals of 2 significant digits of its SE, at least 2)
  d <- x$coefficients
  if (is.null(d)) {
    stop("This equation has no coefficient table: type = \"model\" has no numbers (use type = \"fitted\" or ",
         "\"by\"), and a polr fit needs Hess = TRUE for its SEs.", call. = FALSE)
  }
  s <- x$settings
  by <- if (x$type == "by") s$by else character(0)
  d$term[d$term == "(Intercept)"] <- "Intercept"
  rows <- pm_publish_rows(d, c(by, "term"), blocks = by)          # (a block per level, as nested means)
  names(rows)[names(rows) == "term"] <- "Coefficient"
  bayes <- isTRUE(s$bayes)
  z <- bayes || !any(is.finite(d$df))
  pct <- pm_publish_pct(s)
  key <- c("est", "se", if (!z) "df", "lo", "hi", "p")
  cols <- if (bayes) pm_publish_cols(key, c("Median", "Posterior SD", paste("Lower", pct), paste("Upper", pct), "pd"),
                                     c("estimate", "std.error", "conf.low", "conf.high", "p.value")) else
    pm_publish_cols(key, c("Estimate", "SE", if (!z) "df", paste("Lower", pct), paste("Upper", pct), "p"),
                    c("estimate", "std.error", if (!z) "df", "conf.low", "conf.high", "p.value"))
  map <- if (bayes) list(est = "estimate", se = "posterior.sd", lo = "conf.low", hi = "conf.high", p = "pd") else
    list(est = "estimate", se = "std.error", df = if (!z) "df", lo = "conf.low", hi = "conf.high", p = "p.value")
  cells <- pm_publish_cells(d, map[!vapply(map, is.null, logical(1))])
  if (missing(digits)) {
    # each coefficient to the precision of its SE (2 significant digits of the SE, at least 'digits' decimals):
    # a coefficient of year^2 is not 0.00
    sz <- ifelse(is.finite(d[[map$se]]) & d[[map$se]] > 0, d[[map$se]], abs(d$estimate))
    dec <- ifelse(is.finite(sz) & sz > 0, pmin(pmax(digits, 1 - floor(log10(sz))), 12), digits)
    on <- cells$col %in% c("est", "se", "lo", "hi")
    cells$digits <- ifelse(on, dec[cells$row], NA)
  }
  st <- pm_eq_style("text", x$digits)
  lhs <- paste(vapply(list(pm_eq_link_lhs(x$parts, "", hat = FALSE)), pm_eq_render, "", st = st), collapse = " ")
  what <- if (x$type == "by") paste0("Coefficients of the equations of ", lhs, if (length(by))
    paste0(" for each level of ", paste(by, collapse = ":")), " in ", paste(s$covariate, collapse = " and "), ".") else
      paste0("Coefficients of the fitted equation of ", lhs, ".")
  other <- x$notes[!grepl("^Estimates rounded|^The first ", x$notes)]
  other <- sub("^Bayesian fit: the numbers are posterior medians of [0-9]+ draws; ", "Bayesian fit: ", other)  # (in the df note)
  notes <- pm_publish_notes(method = what, df = if (bayes) paste0("Posterior medians, SDs and equal-tailed ", pct,
                                                                   " credible intervals of ", s$draws, " draws; pd: ",
                                                                   "the probability of direction.") else
    if (z) "z tests (normal reference distribution)." else paste0("Degrees of freedom: ", s$df_method, "."))
  notes <- rbind(notes, data.frame(kind = rep("equation", length(other)), text = other, stringsAsFactors = FALSE))
  notes <- pm_publish_note_df(notes, pm_publish_advice_notes(x))
  if (any(!d$estimable)) {
    notes <- rbind(notes, data.frame(kind = "not_estimable", text = "\u2013 : not estimable.", stringsAsFactors = FALSE))
  }
  pm_publish_new(rows, c(by, "Coefficient"), cols, cells, notes, digits, caption, type = "coefficients", settings = s)
}
