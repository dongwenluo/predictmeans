## Plots and summaries built from the stable result tables of predictmeans().
## They never compute statistics and never open devices or print, so they can
## be used in Shiny (renderPlot), reports or plotly::ggplotly().

#' Plots and Summary of Predicted Means
#'
#' @description
#' \code{autoplot()} draws a \code{\link{predictmeans}} result as a \pkg{ggplot2} object: the means with one LSD
#' bar (as predictmeans 1.x), as bars, as horizontal confidence intervals, or the pairwise p-values.
#' \code{plot()} draws the same and prints it. \code{print()} shows the means with a footer that states the
#' degrees of freedom, the number of pairs and how many differ, the SED and LSD ranges, the p-value adjustment and
#' the covariate values used; \code{summary()} shows the same with the table of pairs (at most 50 rows; all are in
#' the \code{pairs} element). The column names are those of the \code{means} and \code{pairs} tables. All are built
#' from the \code{means} and \code{pairs} tables of the result: they do not compute statistics, so they can be used
#' in reports and Shiny apps (e.g. \code{renderPlot(autoplot(pm))}) or made interactive with
#' \code{plotly::ggplotly()}. Titles, labels and font sizes are changed with \pkg{ggplot2}, e.g.
#' \code{autoplot(pm) + labs(title = "Yield") + theme_bw(14)}.
#' @usage
#' \method{autoplot}{predictmeans}(object, type = c("means", "bar", "ci", "pvalue", "pairs"),
#'          interval = c("lsd", "sed", "ci", "comparison", "none"),
#'          scale = c("auto", "model", "response"),
#'          data = FALSE, x = NULL, group = NULL, panel = NULL,
#'          scales = c("fixed", "free_y"), lines = TRUE,
#'          jitter = 0.1, values = FALSE, letters = FALSE, ...)
#'
#' \method{plot}{predictmeans}(x, ...)
#'
#' \method{plot}{pm_bayesmeans}(x, ...)
#'
#' \method{print}{predictmeans}(x, digits = getOption("predictmeans.digits", 4),
#'       legacy = identical(getOption("predictmeans.print"), "legacy"), ...)
#'
#' \method{summary}{predictmeans}(object, digits = getOption("predictmeans.digits", 4), ...)
#'
#' \method{print}{summary.predictmeans}(x, digits = x$digits, pairs_table = TRUE, ...)
#' @param object A result of \code{\link{predictmeans}}.
#' @param type \code{"means"} (the default): points joined by lines for each level of \code{group};
#'   \code{"bar"}: a bar chart of the means; \code{"ci"}: each mean with its confidence limits, drawn horizontally
#'   (one row per mean; on the response scale when the means are back-transformed); \code{"pvalue"}: a square level
#'   plot of the adjusted pairwise p-values (the plot of \code{\link{PMplot}}; with \code{atvar} the comparisons
#'   within each of its levels are blocks down the diagonal), which needs the \code{pairs} table; \code{"pairs"}:
#'   a forest plot of the pairwise comparisons, one row per pair with its limits (simultaneous ones when \code{adj}
#'   gives them) and a reference line; when the differences are log ratios (log or logit link, Cox models,
#'   \code{survreg} on log time) the ratios (ratios of means, odds, hazard or time ratios) are drawn on a log axis
#'   (\code{scale = "model"}: the differences).
#'   (\code{"response"} of earlier 2.0 versions is \code{type = "ci"} or \code{scale = "response"}.)
#' @param interval For \code{"means"} and \code{"bar"}: \code{"lsd"} (the default) draws one bar of the average LSD
#'   beside the means of each panel, as predictmeans 1.x: two means differ at the level of the result when they are
#'   further apart than the bar (exactly so when all the LSDs are equal; the caption gives their range when they are
#'   not). It is the LSD that goes with the p-values: adjusted when \code{adj} has a critical value. With
#'   \code{atvar} each panel (level of \code{atvar}) gets the LSD of the pairs compared within it. \code{"sed"} draws
#'   the average SED instead; \code{"ci"} confidence limits on each mean (for each mean, not for comparing means: two
#'   means can differ while their limits overlap); \code{"comparison"} comparison intervals (mean
#'   \eqn{\pm c\,SE}, \eqn{c = crit \times SED/(SE_1 + SE_2)} averaged over the pairs: means differ when their bars
#'   do not overlap; see \code{\link{predictmeans}}); \code{"none"}. One LSD bar replaces the half-LSD bars on each
#'   mean of earlier 2.0 versions: those said the same when the SEDs are equal, and looked like confidence limits.
#' @param scale \code{"model"}: the scale of the model (e.g. \code{log(y + 1)} or the link); \code{"response"}: the
#'   back-transformed means (needs them); \code{"auto"} (the default): \code{"response"} for \code{type = "ci"}
#'   when the means are back-transformed, else \code{"model"}. LSD and SED bars exist only on the model scale.
#' @param scales For \code{"means"} and \code{"bar"} with panels: \code{"fixed"} (the default), one y axis for all
#'   panels, with the LSD (SED) bar at the same place in each, from the lowest point of the plot, so equal LSDs look
#'   equal; \code{"free_y"}, each panel its own y range, with its bar from its own lowest point (the bars are
#'   then read within their panel only: the caption says so).
#' @param data Add the observations (\code{TRUE}; jittered points), from \code{\link{pm_data}} of the model, on the
#'   scale shown: the transformed response on the model scale, the original response on the response scale. For a
#'   link function the data are shown only on the response scale. A data frame can be given instead (with the
#'   factors of \code{modelterm} and the response).
#' @param x,group,panel Names of factors of \code{modelterm} for the x axis, the lines (colours) and the panels.
#'   The defaults: with \code{atvar}, the panels are its levels and x the first other factor; else x is the first
#'   factor, group the second and the panels the rest. These replace \code{plotord} of predictmeans 1.x.
#' @param lines For \code{type = "means"}: join the means of a group by lines (\code{TRUE}) or not.
#' @param jitter Horizontal jitter of the data points, in units of the x categories.
#' @param values For \code{type = "pvalue"}: print each p-value on its tile (the default is \code{FALSE}).
#' @param letters For bar charts (\code{type = "bar"}; other types stop): \code{TRUE} writes the letters of the result
#'   (column \code{group} of \code{means}, as printed) above each bar, draws one average LSD bar for the whole chart
#'   (the mean of the LSDs of the pairs the letters compare; \code{interval = "none"} for no bar) and no error bars,
#'   and says in one caption sentence what the letters mean (level, adjustment, within which \code{atvar} levels) and
#'   what the bar is. No LSD bar on the response scale (an LSD is a difference on the model scale) or with
#'   \code{scales = "free_y"} (one bar cannot be read across panels). The result must have letters (comparisons asked
#'   for with \code{adj}, \code{atvar} or
#'   \code{letter_ci}). For a journal figure add \code{\link{pm_figure}}.
#' @param digits Significant digits printed (4 by default). \code{options(predictmeans.digits = )} sets it for
#'   every print and summary method of the package; \code{\link{pm_publish}} has its own \code{digits} (decimals, 2).
#' @param legacy \code{TRUE} prints the tables of predictmeans 1.x (\code{"Predicted Means"},
#'   \code{"Standard Error of Means"}, ...), as \code{print()} did up to version 2.0.2;
#'   \code{options(predictmeans.print =
#'   "legacy")} makes it the default. The 1.x tables stay elements of the result either way.
#' @param pairs_table \code{FALSE} leaves out the table of pairs (as \code{print()}).
#' @param \dots For \code{plot()}: arguments of \code{autoplot()}, with \code{xvar} for its \code{x} (in \code{plot()}
#'   \code{x} is the
#'   result). In \code{autoplot()} an argument the method does not take stops (a misspelled one names the closest, e.g.
#'   \code{typr} for \code{type}).
#' @return
#' \code{autoplot()} returns a \code{ggplot} object; \code{plot()} prints it and returns it invisibly;
#' \code{summary()} returns an object whose print method shows the table and footer.
#' @seealso \code{\link{predictmeans}}, \code{\link{tidy.predictmeans}}, \code{\link{pm_data}}, \code{\link{advice}}
#' @author
#' Dongwen Luo, Siva Ganesh, John Koolaard and James Curran
#' @examples
#'   library(predictmeans)
#'   Oats <- as.data.frame(nlme::Oats)
#'   Oats$nitro <- factor(Oats$nitro)
#'   fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
#'   pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
#'   summary(pm)
#'   ggplot2::autoplot(pm)
#'   ggplot2::autoplot(pm, data = TRUE)
#'   ggplot2::autoplot(pm, type = "bar")
#'   ggplot2::autoplot(pm, type = "bar", letters = TRUE)
#'   ggplot2::autoplot(pm, type = "ci")
#'   ggplot2::autoplot(pm, type = "pvalue")
#'   plot(predictmeans(fm, "nitro:Variety"), xvar = "Variety", group = "nitro")
#'   fl <- lm(log(yield) ~ nitro * Variety, data = Oats)
#'   ggplot2::autoplot(predictmeans(fl, "nitro:Variety"), type = "ci", data = TRUE)
#' @name autoplot.predictmeans
#' @aliases plot.predictmeans print.predictmeans summary.predictmeans print.summary.predictmeans
NULL

#' @exportS3Method ggplot2::autoplot predictmeans
autoplot.predictmeans <- function(object, type = c("means", "bar", "ci", "pvalue", "pairs"),
                                  interval = c("lsd", "sed", "ci", "comparison", "none"),
                                  scale = c("auto", "model", "response"), data = FALSE, x = NULL, group = NULL,
                                  panel = NULL, scales = c("fixed", "free_y"), lines = TRUE, jitter = 0.1,
                                  values = FALSE, letters = FALSE, ...) {
  pm_check_dots(...)
  if (identical(type, "response")) {
    stop("type = \"response\" is now type = \"ci\" (horizontal intervals) or scale = \"response\".", call. = FALSE)
  }
  type <- match.arg(type)
  interval_given <- !missing(interval)
  interval <- match.arg(interval)
  scale <- match.arg(scale)
  # (several responses, each with its own unit: a scale for each panel, no LSD bar for the whole chart)
  resp <- object$settings$response_factor
  if (!is.null(resp) && missing(scales)) scales <- "free_y"
  if (!is.null(resp) && !interval_given && (isTRUE(letters) || is.null(object$pairs))) {
    interval <- "none"
    interval_given <- TRUE
  }
  scales <- match.arg(scales)
  # (scale "auto" is the model scale for bar charts, the only type with letters)
  if (isTRUE(letters)) interval <- pm_letters_check(object, type, interval, interval_given, scale, scales)
  # (the p-value and pairs plots draw exactly what a fit-health caution calls meaningless: its caption too)
  cap <- pm_advice_plot_caption(object)
  if (type %in% c("pvalue", "pairs")) {
    p <- if (type == "pvalue") pm_pvalue_plot(object, values = values) else pm_pairs_plot(object, scale)
    if (!is.null(cap)) {
      old_cap <- p$labels$caption
      p <- p + ggplot2::labs(caption = pm_wrap_title(paste(c(cap, old_cap), collapse = "; "), 11, rel = 1))
    }
    return(p)
  }
  s <- object$settings
  means <- object$means
  vars <- unlist(strsplit(s$modelterm, ":"))
  level <- s$level
  has_resp <- !is.null(means$response)
  if (scale == "auto") scale <- if (type == "ci" && has_resp) "response" else "model"
  if (scale == "response" && !has_resp) {
    stop("These means are not back-transformed; use scale = \"model\".", call. = FALSE)
  }
  if (scale == "response") {
    means$y <- means$response
    means$lo <- means$response.conf.low
    means$hi <- means$response.conf.high
  } else {
    means$y <- means$estimate
    means$lo <- means$conf.low
    means$hi <- means$conf.high
  }
  if (type == "ci") interval <- "ci"
  if (scale == "response" && interval %in% c("lsd", "sed", "comparison")) {
    message("LSD, SED and comparison bars are on the model scale; confidence limits are drawn on the response scale.")
    interval <- "ci"
  }
  if (interval == "comparison") {
    if (is.null(means$comparison.low)) {
      stop("There are no comparison intervals: they need the pairs (one mean, or more than 100 means without ",
           "adj = \"none\", or permutation tests without limits).", call. = FALSE)
    }
    means$lo <- means$comparison.low
    means$hi <- means$comparison.high
  }
  lay <- pm_plot_layout(vars, s$atvar, x, group, panel)
  # means over empty cells (column 'over'): open points; no comparison bars
  # for those whose pairs are not the differences of the shown means
  cmp <- s$comparison
  aff <- if (is.null(means$over)) rep(FALSE, nrow(means)) else !is.na(means$over)
  misread <- do.call(paste, c(lapply(means[vars], as.character), sep = ":")) %in% cmp$left_out
  if (any(misread) && interval == "comparison") means$lo[misread] <- means$hi[misread] <- NA_real_
  means$cells <- ifelse(aff, "observed cells", "all cells")
  # (complete separation: a mean at its limit -Inf/+Inf, drawn at the edge as an open triangle; R/fit-health.R)
  inf <- is.infinite(means$y)
  means$cells[inf] <- ifelse(means$y[inf] < 0, "-Inf", "+Inf")
  obs <- pm_plot_data(object, data, vars, scale)
  # bars: intervals cut at the bars' base 0 where every bar of the panel has one sign
  cut_status <- NULL
  if (type == "bar" && interval %in% c("ci", "comparison")) {
    # one sign decided over the bars a reader compares: within each atvar
    # level (the comparisons are within it), else over the whole plot
    within <- intersect(lay$panel, s$atvar)
    key <- if (length(within)) do.call(paste, c(lapply(means[within], as.character), sep = "\r")) else
      rep("all", nrow(means))
    means <- pm_bar_clip(means, key)
    cut_status <- attr(means, "status")
  }

  ylab <- pm_scale_label(s, scale)
  # with letters: one average LSD bar for the whole chart, of the pairs the letters compare
  bar <- if (interval %in% c("lsd", "sed")) pm_plot_bars(object, means, lay, interval, one = isTRUE(letters))
  # (the LSD/SED bar is said in the caption, so the title stays one line and the panels keep their height)
  int_label <- switch(interval, ci = paste0(" with ", (1 - level) * 100, "% confidence limits"),
                      comparison = " with comparison intervals", "")
  title <- pm_wrap_title(paste0(pm_scale_label(s, scale, "title"), int_label), 14)
  captions <- c(cap,
                if (any(aff)) "Open points: means over their observed cells only (column 'over')",
                if (any(misread) && interval == "comparison") "no bar where a mean's pairs are compared on common cells",
                pm_plot_cut_text(cut_status),
                if (isTRUE(letters)) pm_letters_caption(object, bar, scale) else bar$caption,
                if (!is.null(obs)) attr(obs, "caption"),
                if (!is.null(bar) && !isTRUE(letters) && scales == "free_y" && type != "ci" && length(lay$panel))
                  "free y scales: read each LSD bar within its own panel only")
  caption <- if (length(captions)) pm_wrap_title(pm_ucfirst(paste(captions, collapse = "; ")), 11, rel = 1)
  subtitle <- if (interval == "comparison") {
    pm_wrap_title(paste0("Means differ at the ", level * 100, "% level",
                         if (isTRUE(cmp$adjusted)) paste0(" (", cmp$adjust, ")") else
                           if (!identical(s$adjust, "none")) paste0(" (not adjusted: no interval goes with '", s$adjust, "')"),
                         " when their bars do not overlap", pm_comparison_caveat(cmp)), 11, rel = 1)
  }

  p <- if (type == "ci") {
    pm_plot_ci(means, lay, obs, jitter)
  } else {
    pm_plot_means(means, lay, obs, type, interval, lines, jitter, bar, free = scales == "free_y" && length(lay$panel) > 0)
  }
  if (isTRUE(letters)) p <- p + pm_letters_layer(means, lay, type, obs, interval, free = scales == "free_y")
  if (length(lay$panel)) {
    fs <- if (type != "ci") scales else if (is.null(resp)) "free_y" else "free"
    p <- p + if (length(lay$panel) == 2 && type != "ci") {
      ggplot2::facet_grid(stats::as.formula(paste(sprintf("`%s`", lay$panel), collapse = " ~ ")),
                          labeller = ggplot2::label_both, scales = fs)
    } else {
      ggplot2::facet_wrap(stats::as.formula(paste("~", paste(sprintf("`%s`", lay$panel), collapse = "+"))),
                          labeller = ggplot2::label_both, scales = fs)
    }
  }
  p + ggplot2::labs(x = if (type == "ci") NULL else lay$x, y = if (type == "ci") NULL else ylab,
                    title = title, subtitle = subtitle, caption = caption) +
    (if (type == "ci") ggplot2::labs(x = ylab)) +
    pm_theme(open = type == "bar")
}

#' @exportS3Method plot predictmeans
plot.predictmeans <- function(x, ...) {
  # 'x' of autoplot() (the factor on the x axis) cannot be given by name to
  # plot(): it is the object; use xvar =
  args <- list(...)
  if (!is.null(args$xvar)) { args$x <- args$xvar; args$xvar <- NULL }
  do.call(pm_plot_via_autoplot, c(list(x), args))
}

## Which factor goes where: x, group (lines/colours) and panels. With atvar
## the panels are its levels (the comparisons are within them).
pm_plot_layout <- function(vars, atvar, x = NULL, group = NULL, panel = NULL) {
  chk <- function(v, what) {
    bad <- setdiff(v, vars)
    if (length(bad)) stop("'", what, "' must name factors of modelterm; not: '", paste(bad, collapse = "', '"), "'.",
                          call. = FALSE)
    v
  }
  chk(c(x, group, panel), "x, group and panel")
  if (is.null(panel)) {
    panel <- if (length(atvar)) setdiff(atvar, c(x, group)) else character(0)
  }
  rest <- setdiff(vars, c(panel, x, group))
  if (is.null(x)) {
    x <- rest[1]
    if (is.na(x)) x <- setdiff(vars, c(group, panel))[1]
    if (is.na(x)) x <- vars[1]
    rest <- setdiff(rest, x)
  }
  if (is.null(group) && length(rest)) {
    group <- rest[1]
    rest <- rest[-1]
  }
  if (!length(atvar) || length(panel)) panel <- c(panel, rest)
  list(x = x, group = group, panel = unique(panel))
}

## The average LSD (or SED) of each panel: of the pairs compared within it
## (with atvar: within its levels), the LSDs that go with the p-values
## (adjusted when 'adj' has a critical value). Without a pairs table, the
## average of the result's summary. one = TRUE (bars with letters): one bar for
## the whole chart, in its first panel, the average over all the pairs the
## letters compare. Returns list(data (one row per panel: the panel factors,
## value), adjusted, caption, range (of the pairs' values)).
pm_plot_bars <- function(object, means, lay, interval, one = FALSE) {
  pairs <- object$pairs
  s <- object$settings
  key_of <- function(d) if (length(lay$panel)) do.call(paste, c(lapply(d[lay$panel], as.character), sep = "\r")) else
    rep("all", nrow(d))
  panels <- unique(means[lay$panel])
  if (!length(lay$panel)) panels <- data.frame(row.names = 1)
  if (one && length(lay$panel)) panels <- panels[do.call(order, unname(as.list(panels))), , drop = FALSE][1, , drop = FALSE]
  if (is.null(pairs)) {
    v <- if (interval == "lsd") object$LSD else object[["Standard Error of Differences"]]
    nm <- if (interval == "lsd") "Aveg.LSD" else "Aveg.SED"
    val <- if (is.numeric(v) && nm %in% names(v)) unname(v[[nm]]) else NA_real_
    panels$value <- val
    return(list(data = panels, adjusted = FALSE,
                caption = paste0("vertical bar: the average ", if (interval == "sed") "SED" else
                                   paste0("LSD (", s$level * 100, "%)"), " over all pairs of means")))
  }
  vars <- unlist(strsplit(s$modelterm, ":"))
  lab <- do.call(paste, c(lapply(means[vars], as.character), sep = ":"))
  m1 <- match(pairs$level1, lab)
  m2 <- match(pairs$level2, lab)
  k1 <- key_of(means[m1, , drop = FALSE])
  k2 <- key_of(means[m2, , drop = FALSE])
  keep <- !is.na(pairs$estimate) & (one | k1 == k2)
  if (!is.null(pairs$by)) keep <- keep & !is.na(pairs$by)
  if (one) k1[] <- "all"
  adjusted <- !is.null(pairs$adj.conf.high)
  val <- if (interval == "sed") pairs$std.error else as.numeric(pm_pairs_lsd(pairs))
  keep <- keep & is.finite(val)
  if (!any(keep)) {
    # no pairs within a panel (each panel one mean): all the pairs
    keep <- is.finite(val)
    k1[] <- "all"
  }
  agg <- tapply(val[keep], k1[keep], mean)
  panels$value <- unname(agg[if (length(lay$panel) && !one) key_of(panels) else "all"])
  r <- if (any(keep)) range(val[keep]) else c(0, 0)
  # (several responses have their own units: only whether the pairs of a panel differ)
  resp <- !is.null(s$response_factor) && any(keep)
  spread <- if (resp) max(tapply(val[keep], k1[keep], function(v) diff(range(v))/max(v))) else
    diff(r)/max(abs(r), 1)
  what <- if (interval == "sed") "SED" else paste0("LSD (", s$level * 100, "%",
                                                  if (adjusted) paste0(", ", s$adjust), ")")
  caption <- paste0("vertical bar: the average ", what, if (length(lay$panel) && !one) " of the pairs within each panel",
                    if (spread > 1e-8)
                      paste0("; the pairs' ", if (interval == "sed") "SEDs" else "LSDs", if (resp) " differ" else
                        paste0(" range from ", format(signif(r[1], 4)), " to ", format(signif(r[2], 4))),
                        ": use the pairs for each comparison"))
  list(data = panels, adjusted = adjusted && interval == "lsd", caption = caption, range = r)
}

## The observations for data = TRUE (the rows kept in the result by
## predictmeans(), pm_plot_rows()) or a data frame given: the factors of
## modelterm and .yplot on the scale shown. NULL when not asked for.
pm_plot_data <- function(object, data, vars, scale) {
  if (isFALSE(data) || is.null(data)) return(NULL)
  r <- object$settings$response
  if (!is.null(r$classes)) {           # class means of multinomial and non-parallel fits (R/categorical.R)
    message("The data are not shown with class means: the observations are classes, not values.")
    return(NULL)
  }
  if (is.data.frame(data)) {
    d <- if (is.null(object$settings$response_factor)) data else pm_mv_plot_data(data, object$settings)
    if (is.null(d$.y)) {
      nm <- if (!is.null(r)) r$name else NA
      if (is.na(nm) || !nm %in% names(d)) stop("The data must have the response '", nm, "'.", call. = FALSE)
      d$.y_orig <- d$.y <- d[[nm]]
    }
  } else {
    d <- attr(object, "plot_data")
    if (is.null(d)) stop("This result does not keep its observations; give the data: autoplot(x, data = df).",
                         call. = FALSE)
  }
  if (is.null(d$.y_orig)) d$.y_orig <- d$.y
  miss <- setdiff(vars, names(d))
  if (length(miss)) stop("The data have no column '", paste(miss, collapse = "', '"), "'.", call. = FALSE)
  if (scale == "model" && identical(r$scale, "latent")) {
    message("The data are not shown with latent means (classes of an ordinal response); mean_type = \"prob\" gives ",
            "the class probabilities.")
    return(NULL)
  }
  link <- identical(r$scale, "link")
  if (scale == "model" && link) {
    out <- NULL
    attr(out, "caption") <- NULL
    message("The data are not shown on the link scale; use scale = \"response\" (type = \"ci\") to see them.")
    return(NULL)
  }
  d$.yplot <- if (scale == "response") d$.y_orig else d$.y
  for (v in vars) d[[v]] <- factor(d[[v]], levels = levels(factor(object$means[[v]])))
  d <- d[stats::complete.cases(d[c(vars, ".yplot")]), , drop = FALSE]
  attr(d, "caption") <- "open points: the observations"
  d
}

## Means plot ("means": points and lines; "bar": bars) with one LSD/SED bar
## per panel beside the means, or bars on each mean.
pm_plot_means <- function(means, lay, obs, type, interval, lines, jitter, bar, free = FALSE) {
  sty <- pm_style_defaults
  x <- lay$x
  grp <- lay$group
  one <- is.null(grp)
  ng <- if (one) 1L else length(unique(means[[grp]]))
  has_bar <- !is.null(bar) && any(!is.na(bar$data$value))
  # the LSD/SED bar at the lower left of each panel, half a category step
  # left of the first level, from the lowest point shown (0 for bars)
  bar_lab <- if (has_bar) toupper(interval) else NULL
  xlev <- levels(factor(means[[x]]))
  means[[x]] <- factor(as.character(means[[x]]), levels = xlev)
  if (!is.null(obs)) obs[[x]] <- factor(as.character(obs[[x]]), levels = xlev)
  dodge_w <- if (one) 0 else if (type == "bar") 0.9 else 0.25
  dodge <- ggplot2::position_dodge(width = dodge_w)
  p <- if (one) ggplot2::ggplot(means, ggplot2::aes(x = .data[[x]], y = .data$y, group = 1)) else
    if (type == "bar") ggplot2::ggplot(means, ggplot2::aes(x = .data[[x]], y = .data$y, fill = .data[[grp]],
                                                         group = .data[[grp]])) else
      ggplot2::ggplot(means, ggplot2::aes(x = .data[[x]], y = .data$y, colour = .data[[grp]], group = .data[[grp]]))
  # the LSD/SED bar stands clear of the first category: a gap of 0.3 category from the left edge of what is drawn
  # there (bars, dodged points, jittered data), with room for its label centred above it
  left <- if (type == "bar") (if (one) 0.35 else 0.425) else if (one) 0 else dodge_w / 2
  if (!is.null(obs)) left <- max(left, jitter + if (one) 0 else dodge_w / 2)
  xb <- 1 - left - 0.3
  p <- p + ggplot2::scale_x_discrete(limits = xlev, drop = FALSE,
                                     expand = ggplot2::expansion(add = c(if (has_bar) 1 - xb + 0.45 else 0.6, 0.6)))
  if (type == "bar") {
    p <- p + if (one) ggplot2::geom_col(width = 0.7, fill = sty$bar_fill) else
      ggplot2::geom_col(position = dodge, width = 0.85)
    if (!one) p <- p + pm_group_scales(sty, ng)[[2]]
  }
  if (!is.null(obs)) {
    pos <- if (one) ggplot2::position_jitter(width = jitter, height = 0, seed = 1) else
      ggplot2::position_jitterdodge(jitter.width = jitter, jitter.height = 0, dodge.width = dodge_w, seed = 1)
    # position_jitterdodge() dodges by fill or colour (ggplot2 < 3.5 ignores
    # 'group'); the open grey circles draw no fill, and it adds no legend
    aes_o <- if (one) ggplot2::aes(x = .data[[x]], y = .data$.yplot) else
      ggplot2::aes(x = .data[[x]], y = .data$.yplot, group = .data[[grp]], fill = .data[[grp]])
    p <- p + ggplot2::geom_point(aes_o, data = obs, inherit.aes = FALSE, position = pos, colour = sty$points,
                                 shape = 1, size = 1.4, alpha = pm_point_alpha(nrow(obs), sty), show.legend = FALSE)
  }
  if (type == "means") {
    if (lines) p <- p + if (one) ggplot2::geom_line(linewidth = 0.5, colour = sty$line) else
      ggplot2::geom_line(ggplot2::aes(linetype = .data[[grp]]), position = dodge, linewidth = 0.9)
    p <- p + (if (one) ggplot2::geom_point(ggplot2::aes(shape = .data$cells), size = 2.2, colour = sty$line) else
      ggplot2::geom_point(ggplot2::aes(shape = .data$cells), size = 2.2, position = dodge)) +
      ggplot2::scale_shape_manual(values = pm_shape_values, guide = "none")
    if (!one) p <- p + pm_group_scales(sty, ng)[[1]]
  }
  if (interval %in% c("ci", "comparison")) {
    # bars: the whisker runs to the (cut) limit; caps only at ends not cut
    if (type == "bar") {
      p <- p + if (one) ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), colour = sty$line,
                                                linewidth = 0.6, na.rm = TRUE) else
        ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lo, ymax = .data$hi, group = .data[[grp]]),
                                position = dodge, colour = sty$line, linewidth = 0.6, na.rm = TRUE)
      for (end in c("cap_lo", "cap_hi")) {
        p <- p + if (one) ggplot2::geom_errorbar(ggplot2::aes(ymin = .data[[end]], ymax = .data[[end]]), width = 0.2,
                                                 colour = sty$line, linewidth = 0.6, na.rm = TRUE) else
          ggplot2::geom_errorbar(ggplot2::aes(ymin = .data[[end]], ymax = .data[[end]], group = .data[[grp]]),
                                 width = 0.2, position = dodge, colour = sty$line, linewidth = 0.6, na.rm = TRUE)
      }
    } else {
      p <- p + if (one) ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), width = 0.2,
                                               colour = sty$line, linewidth = 0.6, na.rm = TRUE) else
        ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), width = 0.2, linewidth = 0.6,
                               position = dodge, na.rm = TRUE)
    }
  }
  if (has_bar) {
    b <- bar$data
    key <- if (length(lay$panel)) do.call(paste, c(lapply(means[lay$panel], as.character), sep = "\r")) else
      rep("all", nrow(means))
    bkey <- if (length(lay$panel)) do.call(paste, c(lapply(b[lay$panel], as.character), sep = "\r")) else "all"
    ylo <- if (interval %in% c("ci", "comparison")) means$lo else means$y
    # fixed scales: the same place in every panel, from the lowest point of the
    # plot; free_y: from each panel's own lowest point
    low <- tapply(ylo, key, min, na.rm = TRUE)
    if (!free) low[] <- min(ylo, na.rm = TRUE)
    if (!is.null(obs)) {
      okey <- if (length(lay$panel)) do.call(paste, c(lapply(obs[lay$panel], as.character), sep = "\r")) else
        rep("all", nrow(obs))
      olow <- tapply(obs$.yplot, okey, min, na.rm = TRUE)
      low[] <- if (free) pmin(low, olow[names(low)], na.rm = TRUE) else min(low, olow, na.rm = TRUE)
    }
    if (type == "bar") low[] <- 0
    b$xb <- xb
    b$label <- bar_lab
    b$ymin <- unname(low[bkey])
    b$ymax <- b$ymin + b$value
    p <- p + ggplot2::geom_errorbar(ggplot2::aes(x = .data$xb, ymin = .data$ymin, ymax = .data$ymax), data = b,
                                    inherit.aes = FALSE, width = 0.15, linewidth = 0.8, colour = sty$lsd,
                                    na.rm = TRUE) +
      ggplot2::geom_text(ggplot2::aes(x = .data$xb, y = .data$ymax, label = .data$label), data = b,
                         inherit.aes = FALSE, vjust = -0.5, hjust = 0.5, size = 3, colour = sty$lsd, na.rm = TRUE)
    # room for the label above the bar (each panel's range with free scales)
    yr <- if (free) tapply(c(means$y, b$ymax), c(key, bkey), function(v) diff(range(v, na.rm = TRUE)))[bkey] else
      diff(range(c(means$y, b$ymin, b$ymax), na.rm = TRUE))
    b$ytop <- b$ymax + 0.12 * unname(yr)
    p <- p + ggplot2::geom_blank(ggplot2::aes(x = .data$xb, y = .data$ytop), data = b, inherit.aes = FALSE)
  }
  p
}

## Horizontal confidence intervals, one row per mean (the "back" plot of
## predictmeans 1.x): means and limits in the estimate colour, the
## observations as open grey points.
pm_plot_ci <- function(means, lay, obs, jitter) {
  sty <- pm_style_defaults
  rowvars <- setdiff(c(lay$x, lay$group), lay$panel)
  lab <- function(d) do.call(paste, c(lapply(d[rowvars], as.character), sep = ":"))
  levs <- unique(lab(means))
  means$row <- factor(lab(means), levels = rev(levs))
  p <- ggplot2::ggplot(means, ggplot2::aes(y = .data$row, x = .data$y))
  if (!is.null(obs)) {
    obs$row <- factor(lab(obs), levels = rev(levs))
    p <- p + ggplot2::geom_point(ggplot2::aes(y = .data$row, x = .data$.yplot), data = obs, inherit.aes = FALSE,
                                 position = ggplot2::position_jitter(width = 0, height = jitter, seed = 1),
                                 colour = sty$points, shape = 1, alpha = pm_point_alpha(nrow(obs), sty))
  }
  p + ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lo, xmax = .data$hi), width = 0.2, orientation = "y",
                             colour = sty$line, linewidth = 0.8, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$cells), colour = sty$line, size = 2.2) +
    ggplot2::scale_shape_manual(values = pm_shape_values, guide = "none")
}

## Point shapes of the means plots: all cells, observed cells (means over empty cells), estimates at -Inf/+Inf
pm_shape_values <- c("all cells" = 16, "observed cells" = 1, "-Inf" = 6, "+Inf" = 2, "TRUE" = 16, "FALSE" = 1)

## Level plot of the adjusted pairwise p-values: the plot of PMplot()
## (pm_ptile_plot(), R/PMplot.R), from the pairs table. With 'atvar' the
## comparisons within each of its levels are blocks down the diagonal.
pm_pvalue_plot <- function(object, values = FALSE) {
  pairs <- object$pairs
  if (is.null(pairs) || nrow(pairs) == 0) {
    stop("There are no pairwise comparisons to plot (one mean, or more than 100 means without 'adj').",
         call. = FALSE)
  }
  s <- object$settings
  vars <- unlist(strsplit(s$modelterm, ":"))
  cl <- s$response$classes                  # class means: the class is a factor of the means (R/categorical.R)
  if (!is.null(cl) && cl$what != "mean_class") vars <- c(vars, cl$var)
  all_levs <- do.call(paste, c(lapply(object$means[vars], as.character), sep = ":"))
  by <- if (is.null(pairs$by)) rep("all", nrow(pairs)) else pairs$by
  keep <- !is.na(by)
  groups <- unique(by[keep])
  mats <- lapply(groups, function(g) {
    pg <- pairs[keep & by == g, , drop = FALSE]
    levs <- intersect(all_levs, c(pg$level1, pg$level2))
    P <- matrix(NA_real_, length(levs), length(levs), dimnames = list(levs, levs))
    i <- match(pg$level1, levs)
    j <- match(pg$level2, levs)
    P[cbind(pmax(i, j), pmin(i, j))] <- pg$p.adj
    P
  })
  P <- pm_block_diag(mats)
  labs <- unlist(lapply(mats, rownames))
  if (!is.null(pairs$by)) {
    # the panel names the level of 'atvar': the axes show the other factors only
    other <- setdiff(vars, s$atvar)
    if (length(other) && length(other) < length(vars)) {
      key <- do.call(paste, c(lapply(object$means[other], as.character), sep = ":"))
      labs <- key[match(labs, all_levs)]
    }
  }
  title <- paste0("Pairwise p-values (adjusted by '", s$adjust, "') for '", s$modelterm, "'",
                  if (!is.null(pairs$by)) paste0("\nat each level of '", paste(s$atvar, collapse = ":"), "'"))
  pm_ptile_plot(P, labs, level = s$level, title = title,
                legend_title = if (identical(s$adjust, "none")) "p-value" else "Adjusted p-value",
                blocks = vapply(mats, nrow, integer(1)), values = values,
                block_names = if (!is.null(pairs$by)) as.character(groups))
}

#' @exportS3Method print predictmeans
print.predictmeans <- function(x, digits = getOption("predictmeans.digits", 4),
                               legacy = identical(getOption("predictmeans.print"), "legacy"), ...) {
  if (isTRUE(legacy)) return(NextMethod())                  # print.pdmlist(): the 1.x tables
  print(summary(x, digits = digits), pairs_table = FALSE)
  invisible(x)
}

#' @exportS3Method summary predictmeans
summary.predictmeans <- function(object, digits = getOption("predictmeans.digits", 4), ...) {
  s <- object$settings
  means <- object$means
  # the stored order (pm_col_order(), R/tidy.R) without the comparison intervals and bookkeeping
  # a covariate held at one value is said once, in the "Covariates fixed at" line, not as a constant column
  fixed <- if (is.data.frame(s$covariates) && nrow(s$covariates) == 1) names(s$covariates)
  tab <- means[setdiff(names(means), c("comparison.low", "comparison.high", "n", "estimable", fixed))]
  num <- vapply(tab, is.numeric, logical(1))
  tab[num] <- lapply(tab[num], function(z) signif(z, digits + 2))
  pairs <- object$pairs
  if (!is.null(pairs) && !is.null(pairs$by)) pairs <- pairs[!is.na(pairs$by), , drop = FALSE]
  # the SED and LSD summaries of the result (also there without a pairs table)
  structure(list(table = tab, settings = s, pairs = pairs, nonestimable = sum(!means$estimable), probs = object$probs,
                 sed = object[["Standard Error of Differences"]], lsd = object$LSD, digits = digits),
            class = "summary.predictmeans", advice = attr(object, "advice"))
}

## The comparison intervals, said only where the letters come from them (letter_ci = TRUE); print() and
## pm_publish() (one wording). NULL otherwise.
pm_comparison_text <- function(s, fmt = function(v) format(signif(v, 4))) {
  cmp <- s$comparison
  if (is.null(cmp) || !isTRUE(s$letter_ci)) return(NULL)
  paste0("Comparison intervals: mean +/- ", fmt(cmp$mult), " SE (", round(100 * cmp$conf_level, 1),
         "% intervals); means differ at the ", s$level * 100, "% level when these do not overlap",
         pm_comparison_caveat(cmp), ". The ", (1 - s$level) * 100, "% confidence limits are not for comparing means.")
}

## The equivalence (TOST), non-inferiority or non-superiority tests of the pairs (or contrasts: 'what'), in one line:
## the test and how many pass it. NULL without.
pm_equiv_text <- function(s, p, fmt = function(v) format(signif(v, 4)), what = "pairs") {
  eq <- s$equivalence
  if (length(eq) != 2 || is.null(p) || is.null(p$p.equiv)) return(NULL)
  neq <- sum(!is.na(p$p.equiv) & p$p.equiv < s$level)
  paste0(pm_equiv_desc(eq, fmt), ": ", neq, " of ", nrow(p), " ", what, " ",
         switch(pm_equiv_kind(eq), `non-inferiority` = "non-inferior", `non-superiority` = "non-superior", "equivalent"),
         " at the ", s$level * 100, "% level")
}

## "SED: 0.38 (equal for all pairs)" or "SED: min 0.38, mean 0.47, max 0.56"; NULL without a finite value
pm_range_text <- function(lab, v, fmt, differ = NULL) {
  r <- suppressWarnings(range(v, na.rm = TRUE))
  if (!all(is.finite(r))) return(NULL)
  if (diff(r) <= 1e-8 * max(abs(r))) return(paste0(lab, ": ", fmt(r[1]), " (equal for all pairs)"))
  paste0(lab, ": min ", fmt(r[1]), ", mean ", fmt(mean(v, na.rm = TRUE)), ", max ", fmt(r[2]), differ)
}

#' @exportS3Method print summary.predictmeans
print.summary.predictmeans <- function(x, digits = x$digits, pairs_table = TRUE, ...) {
  x$digits <- digits
  s <- x$settings
  fmt <- function(v) format(signif(v, x$digits))
  conf <- paste0((1 - s$level) * 100, "%")
  cat("Predicted means for '", s$modelterm, "' (", s$model_class, " model; df: ", s$df_method,
      if (isTRUE(s$vcov_adjust) && !identical(s$model_class, "semireg")) ", Kenward-Roger adjusted SEs" else "",
      if (!is.null(s$vcov) && !identical(s$vcov, "model")) paste0(", covariance: ", s$vcov) else "", ")\n", sep = "")
  cat("Confidence limits: ", conf, if (identical(s$df_method, "permutation"))
    " (the model's t limits of each mean; the permutation tests are of the comparisons)", "\n", sep = "")
  if (!is.null(s$estimand)) cat(s$estimand, "\n", sep = "")
  if (identical(s$response$scale, "latent")) {
    cat("Scale: latent mean of ", s$response$name, " (", s$response$link, "); differences are ",
        pm_ord_scale_text(s$response$family, s$response$link),
        if (identical(s$model_class, "clmm")) ", within a subject (random effects at 0)",
        "; class probabilities: mean_type = \"prob\"\n", sep = "")
  }
  if (!is.null(s$response$classes)) cat("Scale: ", pm_cat_scale_text(s$response$classes, s$response$name), "\n", sep = "")
  cat("\n")
  tab <- x$table
  for (k in intersect(c("group", ".group"), names(tab))) if (is.character(tab[[k]])) tab[[k]] <- pm_letters_align(tab[[k]])
  print(tab, row.names = FALSE, digits = x$digits)
  cat("\n")
  if (!is.null(x$probs)) {
    cat(if (identical(attr(x$probs, "what"), "mean_class")) "Mean class" else "Class probabilities",
        if (isTRUE(attr(x$probs, "population_average"))) " averaged over the random effects",
        " at each mean (delta-method SEs):\n", sep = "")
    print(x$probs, row.names = FALSE, digits = x$digits)
    cat("\n")
  }
  p <- x$pairs
  if (is.null(p) && is.numeric(x$sed) && all(c("Max.SED", "Min.SED", "Aveg.SED") %in% names(x$sed))) {
    # no comparisons asked for: the summaries over all pairs of means
    n <- nrow(x$table)
    cat(n*(n - 1)/2, " pairs of means, not tabulated (adj = \"none\" compares them).\n", sep = "")
    # (NA: several responses, no summary over their units)
    if (is.finite(x$sed[["Aveg.SED"]])) {
      cat("SED: min ", fmt(x$sed[["Min.SED"]]), ", mean ", fmt(x$sed[["Aveg.SED"]]), ", max ", fmt(x$sed[["Max.SED"]]),
          "\n", sep = "")
    }
    if (is.numeric(x$lsd) && "Aveg.LSD" %in% names(x$lsd) && is.finite(x$lsd[["Aveg.LSD"]])) {
      ddf <- attr(x$lsd, "Degree of freedom")
      r <- unname(x$lsd[c("Min.LSD", "Max.LSD")])
      lab <- paste0("LSD (", s$level * 100, "%", if (!is.null(ddf)) paste0(", ", paste(fmt(ddf), collapse = " to "), " df"), ")")
      if (isTRUE(attr(x$lsd, "equal"))) cat(lab, ": ", fmt(r[1]), " (equal for all pairs)\n", sep = "") else
        cat(lab, ": min ", fmt(r[1]), ", mean ", fmt(x$lsd[["Aveg.LSD"]]), ", max ", fmt(r[2]), "\n", sep = "")

    }
  }
  # comparisons asked for (adj, atvar, permlist, letter_ci, equivalence): otherwise the pairs only give the SED and
  # LSD summaries, and no test is reported (results made before this setting have none: as asked)
  asked <- !isFALSE(s$compare)
  if (!is.null(p) && nrow(p) > 0) {
    within <- if (!is.null(s$atvar)) paste0(" within each level of ", paste(s$atvar, collapse = " and ")) else ""
    ne <- sum(is.na(p$estimate))                           # pairs of non-estimable means
    nb <- sum(is.na(p$std.error) & !is.na(p$estimate))     # pairs at the boundary of the parameter space: no SE
    nsig <- sum(!is.na(p$p.adj) & p$p.adj < s$level)
    if (asked) cat(nrow(p), " pairwise comparisons", within,
        if (ne || nb) paste0(" (", paste(c(if (ne) paste(ne, "not estimable"),
                                           if (nb) paste(nb, "without SE: at the boundary")), collapse = ", "), ")"),
        "; ", nsig, " with ", if (identical(s$adjust, "none")) "p" else "adjusted p", " < ", s$level, ".",
        if (!pairs_table) " summary() lists them.", "\n", sep = "")
    if (asked && pairs_table) {
      pm_print_pairs(p, x$digits, s$adjust)
      cat("\n")
    }
    # (several responses: a line for each, never one summary over their units; R/multi-response.R)
    byr <- pm_pairs_response(p, s)
    for (k in if (is.null(byr)) "" else unique(byr)) {
      pk <- if (is.null(byr)) p else p[byr == k, , drop = FALSE]
      if (all(is.na(pk$std.error))) next
      of <- if (nzchar(k)) paste0(" of ", k)
      cat(pm_range_text(paste0("SED", of), pk$std.error, fmt), "\n", sep = "")
      # the LSDs that go with the p-values: adjusted when 'adj' has a critical value
      lsd <- pm_pairs_lsd(pk)
      lab <- paste0(pm_publish_lsd_label(s, list(adjusted = isTRUE(attr(lsd, "adjusted")))), of)     # (R/publish.R)
      lsd <- pm_range_text(lab, as.numeric(lsd), fmt, if (asked) " (they differ: use each pair's p-value or LSD)")
      if (!is.null(lsd)) cat(lsd, "\n", sep = "")
    }
    if (!asked) cat("No comparisons asked for: adj = \"none\" (or a method, e.g. \"tukey\") compares the ",
                    if (nrow(p) == 1) "two means" else paste(nrow(p), "pairs"), ".\n", sep = "")
    # equivalence asked for without comparisons: the TOST p-values only
    eqt <- if (!asked) pm_equiv_text(s, p, fmt)
    if (!is.null(eqt)) {
      cat(eqt, " (p.equiv).", if (!pairs_table) " summary() lists them.", "\n", sep = "")
      if (pairs_table) pm_print_pairs(p, x$digits, "none", equiv_only = TRUE)
    }
  }
  if (asked && !is.null(p) && nrow(p) > 0) {
    step <- pm_stepwise_note(s, isTRUE(attr(pm_pairs_lsd(p), "adjusted")))
    if (!is.null(step)) cat(step, "\n", sep = "")

    method <- if (identical(s$df_method, "permutation")) paste0("permutation (", s$nperm, " permutations)") else if (all(is.infinite(x$table$df))) "z tests" else "t tests"
    cat("p-values: ", method, if (identical(s$adjust, "none")) ", not adjusted" else paste0(", adjusted by '", s$adjust, "'"), ".\n", sep = "")
    eqt <- pm_equiv_text(s, p, fmt)                 # (equivalence or non-inferiority asked for: what p.equiv tests)
    if (!is.null(eqt)) cat(eqt, " (p.equiv, not adjusted).\n", sep = "")
    if (!is.null(pm_letters_of(x$table))) {
      cat("Means sharing a letter: no difference detected at the ", s$level * 100, "% level",
          within, " (not evidence that they are equal).\n", sep = "")
    }
    # the comparison intervals are explained only where they are used: letters from them (letter_ci, which sets adj
    # "none"); autoplot(interval = "comparison") says so in its caption
    cit <- pm_comparison_text(s, fmt)
    if (!is.null(cit)) cat(cit, "\n", sep = "")
  }
  bt <- s$back_transform
  if (!is.null(bt) && "response" %in% names(x$table)) {
    cat("Back-transformed by ", bt$by, ": 'response' is the ", bt$estimate, ".",
        if (!is.null(bt$note)) paste0(" ", bt$note) else if (identical(bt$average, "response"))
          " The back-transformed cells are averaged over the other factors.", "\n", sep = "")
  }
  if (!is.null(s$covariates)) {
    cv <- s$covariates
    if (nrow(cv) == 1) {
      cat(if (s$cov_reduce %in% c("average", "rows")) "Covariates averaged over their observed values (mean): " else
        "Covariates fixed at: ", paste(names(cv), fmt(unlist(cv)), sep = " = ", collapse = ", "), "\n", sep = "")
    }
  }
  uwt <- pm_user_weights_text(s$user_weights)
  if (!is.null(uwt)) cat(uwt, "\n", sep = "")
  if (x$nonestimable > 0) cat(x$nonestimable, "mean(s) cannot be estimated.\n")
  pm_print_advice(x)
  invisible(x)
}

## The pairs table as summary() prints it: the comparison, its limits (the simultaneous ones when the adjustment has
## them: they go with p.adj), then its test, the ratio when there is one and the difference of the back-transformed
## means ('response'; the order of pm_col_order()); p-values below 1e-4 as "<1e-04"; at most 'max_rows' rows.
pm_print_pairs <- function(p, digits, adjust, max_rows = 50, equiv_only = FALSE) {
  adj <- !is.null(p$adj.conf.low)
  rcol <- pm_ratio_col(p)
  # (p.adj: the adjusted p-values, or with a permlist the permutation p-values; the same as p.value otherwise)
  padj <- !identical(adjust, "none") || any(p$p.method %in% "permutation")
  keep <- c("by", "over", "contrast", "estimate", "std.error", "df",
            if (adj) c("adj.conf.low", "adj.conf.high") else c("conf.low", "conf.high"),
            if (!equiv_only) c("statistic", "p.value", if (padj) "p.adj"), "p.equiv", rcol, "response")
  tab <- p[intersect(keep, names(p))]
  if (!is.null(tab$by)) tab$by <- as.character(tab$by)
  n <- nrow(tab)
  if (n > max_rows) tab <- tab[seq_len(max_rows), , drop = FALSE]
  for (k in intersect(c("p.value", "p.adj", "p.equiv"), names(tab))) {
    tab[[k]] <- vapply(tab[[k]], function(v) if (is.na(v)) "NA" else format.pval(v, digits = digits, eps = 1e-4), "")
  }
  print(tab, row.names = FALSE, digits = digits)
  if (n > max_rows) cat("... ", n - max_rows, " more rows: the pairs element (tidy(x, \"pairs\")) has them all.\n", sep = "")
  invisible(NULL)
}

## Forest plot of the pairs table: each pair's estimate with its limits (the simultaneous ones when the pairs are
## adjusted and have them), a line at no difference; log ratios drawn as ratios on a log axis.
pm_pairs_plot <- function(object, scale = "auto") {
  pairs <- object$pairs
  if (is.null(pairs) || nrow(pairs) == 0) {
    stop("There are no pairwise comparisons to plot (one mean, or more than 100 means without 'adj').",
         call. = FALSE)
  }
  s <- object$settings
  rcol <- pm_ratio_col(pairs)
  if (scale == "response" && is.na(rcol)) {
    stop("These differences have no ratio scale (no log or logit link); use scale = \"model\".", call. = FALSE)
  }
  ratio <- !is.na(rcol) && scale != "model"
  # (with 'atvar' the pairs within each level; their limits are taken after this choice)
  if (!is.null(pairs$by) && any(!is.na(pairs$by))) pairs <- pairs[!is.na(pairs$by), , drop = FALSE]
  if (nrow(pairs) > 100) {
    stop(nrow(pairs), " pairs are too many to draw; plot a subset (atvar = , or fewer levels), or use ",
         "type = \"pvalue\".", call. = FALSE)
  }
  adj <- !identical(s$adjust, "none") && !is.null(pairs$adj.conf.low) && any(is.finite(pairs$adj.conf.low))
  lo <- if (adj) pairs$adj.conf.low else pairs$conf.low
  hi <- if (adj) pairs$adj.conf.high else pairs$conf.high
  f <- if (ratio) exp else identity
  d <- data.frame(est = f(pairs$estimate), lo = f(lo), hi = f(hi),
                  sig = as.character(!is.na(pairs$p.adj) & pairs$p.adj < s$level),   # (settings$level)
                  row = paste(pairs$level1, if (ratio) "/" else "-", pairs$level2))
  # (complete separation: a pair at its limit -Inf/+Inf, an open triangle at the edge; a ratio of 0 at the left
  # edge of the log axis, which cannot show 0)
  inf <- is.infinite(pairs$estimate)
  d$sig[inf] <- ifelse(pairs$estimate[inf] < 0, "-Inf", "+Inf")
  if (ratio && any(inf & pairs$estimate < 0)) {
    fin <- c(d$est, d$lo, d$hi, 1)
    d$est[inf & pairs$estimate < 0] <- min(fin[is.finite(fin) & fin > 0]) / 2
  }
  if (!is.null(pairs$by)) {
    # (with 'atvar': the panel names the level, so a row names only the levels compared; panels one above another,
    # each with the full width)
    d$by <- pairs$by
    if (!is.null(pairs$contrast)) d$row <- if (ratio) sub(" - ", " / ", pairs$contrast, fixed = TRUE) else pairs$contrast
  }
  d$row <- factor(d$row, levels = rev(unique(d$row)))
  what <- if (ratio) pm_ratio_label(rcol, s$average) else "difference"
  title <- pm_wrap_title(paste0("Pairwise ", sub("^ratio of", "ratios of", sub("(ratio|difference)$", "\\1s", what)),
                                " for '", s$modelterm, "' with ", (1 - s$level) * 100, "% ",
                                if (adj) paste0("simultaneous limits (", s$adjust, ")") else "confidence limits"), 14)
  caption <- paste0("Filled points: ", if (identical(s$adjust, "none")) "p" else "adjusted p", " < ", s$level,
                    if (!adj && !identical(s$adjust, "none")) "; the limits are not adjusted")
  pm_forest(d, ref = if (ratio) 1 else 0, log = ratio,
            xlab = if (ratio) paste0(what, " (log axis)") else paste("difference,", pm_scale_label(s, "model")),
            title = title, caption = caption, ncol = if (!is.null(d$by)) 1, free_x = !is.null(s$response_factor))
}

## A forest plot: one row per estimate ('d': est, lo, hi, row (a factor, top to bottom in reverse level order),
## sig (a key of pm_shape_values: "TRUE" filled, "FALSE" open, "-Inf"/"+Inf" triangles), optional by (panels)),
## a dashed reference line at 'ref', a log axis when 'log'. Used by the pairs of predictmeans(), contrastmeans()
## and varcomp(). free_x: each panel its own x axis (random intercepts and slopes are in different units).
pm_forest <- function(d, ref = 0, log = FALSE, xlab = NULL, title = NULL, caption = NULL, free_x = FALSE,
                      ncol = NULL) {
  sty <- pm_style_defaults
  ggplot2::ggplot(d, ggplot2::aes(x = .data$est, y = .data$row)) +
    (if (!is.null(ref)) ggplot2::geom_vline(xintercept = ref, linetype = sty$ref_linetype, colour = sty$ref,
                                            linewidth = sty$ref_linewidth)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lo, xmax = .data$hi), width = 0.2, orientation = "y",
                           colour = sty$line, linewidth = 0.8, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$sig), colour = sty$line, size = 2.2) +
    ggplot2::scale_shape_manual(values = pm_shape_values, guide = "none") +
    (if (log) ggplot2::scale_x_log10()) +
    (if (!is.null(d$by)) ggplot2::facet_wrap(~ by, scales = if (free_x) "free" else "free_y", ncol = ncol)) +
    ggplot2::labs(x = xlab, y = NULL, title = title, caption = caption) +
    pm_theme()
}

## Letters on a bar chart (autoplot(letters = TRUE)): the letters of the result (column 'group', the same as
## print() and the tables of pm_publish()), never computed here; bar charts only (maintainer, 2026-12-09), with one
## average LSD bar for the whole chart (interval = "lsd") or none, never error bars on the bars. Returns the interval.
pm_letters_check <- function(object, type, interval = "lsd", given = FALSE, scale = "link", scales = "fixed") {
  if (type != "bar") {
    stop("letters = TRUE draws on bar charts only: use type = \"bar\".", call. = FALSE)
  }
  if (given && !interval %in% c("lsd", "none")) {
    stop("letters = TRUE draws one average LSD bar for the whole chart (interval = \"lsd\") or none ",
         "(interval = \"none\"), not error bars on the bars.", call. = FALSE)
  }
  g <- pm_letters_of(object$means)
  if (is.null(g) || !any(nzchar(trimws(g)), na.rm = TRUE)) {
    stop("This result has no letters: they come with comparisons (adj = \"tukey\", \"holm\", ..., atvar, or ",
         "letter_ci = TRUE) of up to 100 means.", call. = FALSE)
  }
  interval <- if (given) interval else "lsd"
  # no LSD bar where it cannot be read: on the response scale (an LSD is a difference on the model scale), and
  # with free y scales (one bar for the whole chart, panels of different scales); said when it was asked for
  if (interval == "lsd" && (scale == "response" || scales == "free_y")) {
    if (given || scales == "free_y") {
      message("Letters without an LSD bar: ", if (scale == "response")
        "an LSD is a difference on the model scale, not the response scale." else
        "with scales = \"free_y\" one bar cannot be read across panels (use scales = \"fixed\" for it).")
    }
    interval <- "none"
  }
  interval
}

## The one caption sentence of a bar chart with letters: what the letters mean (level, adjustment, within which
## atvar levels, scale) and what the one LSD bar is (level, adjustment, the range of the pairs' LSDs it averages).
pm_letters_caption <- function(object, bar, scale) {
  s <- object$settings
  txt <- pm_letters_note(object, "bars")
  if (scale == "response") txt <- paste0(txt, " (tests on the model scale)")
  if (!is.null(bar) && any(is.finite(bar$data$value))) {
    r <- bar$range
    rng <- if (length(r) == 2 && diff(r) > 1e-8 * max(abs(r), 1))
      paste0(", whose LSDs range from ", format(signif(r[1], 4)), " to ", format(signif(r[2], 4)))
    # (the LSDs go with the letters' adjustment, except a step-wise adj: not adjusted)
    adj <- if (isTRUE(bar$adjusted)) paste0(", ", s$adjust) else
      if (!is.null(s$adjust) && !identical(s$adjust, "none")) ", not adjusted"
    txt <- paste0(txt, "; the vertical bar is the average LSD (", s$level * 100, "%", adj, ") of those pairs", rng)
  }
  txt
}

## The text that says what the letters mean, one sentence; used by the plots and the tables (one place).
pm_letters_note <- function(object, noun = "Means") {
  s <- object$settings
  note <- if (is.list(object$mean_table)) object$mean_table$Note else NULL
  pct <- paste0(format(100 * s$level), "%")
  within <- if (length(s$atvar)) paste0(" within each level of ", paste(s$atvar, collapse = ":")) else ""
  if (length(note) && any(grepl("overlap", note))) {
    return(paste0(noun, " sharing a letter have overlapping comparison intervals (no difference detected at the ",
                  pct, " level, which does not show they are equal)", within))
  }
  adj <- if (!is.null(s$adjust) && !identical(s$adjust, "none")) paste0(", p adjusted by '", s$adjust, "'") else
    ", p not adjusted"
  paste0(noun, " sharing a letter: no difference detected at the ", pct, " level", adj, within,
         " (not evidence that they are equal)")
}

## The letters as a text layer, above the highest point drawn for each mean (its upper limit when limits are
## drawn), dodged as the means are; below the bar for a negative bar.
## free: each panel its own y scale, so the letters' distance is a part of the panel's range.
pm_letters_layer <- function(means, lay, type, obs = NULL, interval = "lsd", free = FALSE) {
  d <- means
  d$.lab <- gsub(" ", "", as.character(pm_letters_of(d)), fixed = TRUE)
  # every mean stays in the data, so the letters dodge as the means; those without a letter are dropped after
  # dodging (na.rm)
  d$.lab[!is.finite(d$y) | is.na(d$.lab)] <- ""
  d$y[d$.lab == ""] <- NA
  drawn <- interval %in% c("ci", "comparison")
  top <- if (drawn) pmax(d$y, d$hi, na.rm = TRUE) else d$y
  bot <- if (drawn) pmin(d$y, d$lo, na.rm = TRUE) else d$y
  key <- function(e) {
    if (!free || !length(lay$panel)) return(rep("", NROW(e)))
    do.call(paste, c(lapply(e[lay$panel], as.character), sep = "\r"))
  }
  k <- key(d)
  ko <- if (!is.null(obs)) key(obs)
  one <- vapply(unique(k), function(j) {
    m <- means[k == j, , drop = FALSE]
    v <- c(m$y, if (drawn) c(m$lo, m$hi), if (type == "bar") 0, obs$.yplot[ko == j])
    v <- v[is.finite(v)]
    r <- if (length(v)) diff(range(v)) else 0
    if (r == 0) 1 else r
  }, 0)
  d$.rng <- unname(one)[match(k, unique(k))]
  neg <- type == "bar" & d$y < 0
  neg[is.na(neg)] <- FALSE
  d$.ly <- ifelse(neg, bot - 0.03 * d$.rng, top + 0.03 * d$.rng)
  d$.lab[d$.lab == ""] <- NA
  d$.vj <- ifelse(neg, 1, 0)
  x <- lay$x
  grp <- lay$group
  xlev <- levels(factor(means[[x]]))
  d[[x]] <- factor(as.character(d[[x]]), levels = xlev)
  pos <- if (is.null(grp)) "identity" else ggplot2::position_dodge(width = if (type == "bar") 0.9 else 0.25)
  aes <- if (is.null(grp)) ggplot2::aes(x = .data[[x]], y = .data$.ly, label = .data$.lab, vjust = .data$.vj) else
    ggplot2::aes(x = .data[[x]], y = .data$.ly, label = .data$.lab, vjust = .data$.vj, group = .data[[grp]])
  list(ggplot2::geom_text(aes, data = d, inherit.aes = FALSE, position = pos, size = 3.2, colour = "black",
                          na.rm = TRUE),
       ggplot2::geom_blank(ggplot2::aes(x = .data[[x]],
                                        y = .data$.ly + ifelse(.data$.vj == 0, 0.05, -0.05) * .data$.rng),
                           data = d[!is.na(d$.ly), , drop = FALSE], inherit.aes = FALSE))
}
