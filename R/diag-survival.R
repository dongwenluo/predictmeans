## Diagnostics of survival models (dev/review-classes-2.md, Step C2, P3): residplot() and pm_check() of coxph and
## survreg fits. Their residuals are not normal, so the normal-model checks (Q-Q, equal spread, normality tests) do
## not apply; instead:
##   coxph    deviance residuals against the linear predictor (outliers, functional form) and the proportional-
##            hazards check of survival::cox.zph(): scaled Schoenfeld residuals against time, one panel per
##            coefficient, and its tests per term and global.
##   survreg  deviance residuals against the linear predictor, and the Cox-Snell plot: the cumulative hazard of
##            r = -log S(t | x) (Nelson-Aalen, with the censoring) follows the 45-degree line when the distribution
##            fits.

pm_is_surv <- function(model) inherits(model, c("coxph", "survreg")) && !inherits(model, "coxme")

## The deviance residuals and linear predictor of a survival fit
## (the rows used in the fit: residuals() pads rows dropped by na.exclude with NA, linear.predictors does not)
pm_surv_resid <- function(model) {
  r <- stats::residuals(model, type = "deviance")
  if (inherits(model$na.action, "exclude")) r <- r[-model$na.action]
  data.frame(label = if (is.null(names(r))) as.character(seq_along(r)) else names(r),
             lp = as.numeric(model$linear.predictors), resid = as.numeric(r))
}

## cox.zph() of a Cox fit, or NULL when it cannot be computed. Per coefficient (terms = FALSE) where it can be,
## else per term (frailty fits allow only that)
pm_surv_zph <- function(model, terms = TRUE) {
  if (!inherits(model, "coxph")) return(NULL)
  z <- function(tm) tryCatch(survival::cox.zph(model, terms = tm), error = function(e) NULL)
  if (terms) z(TRUE) else if (is.null(r <- z(FALSE))) z(TRUE) else r
}

## Cox-Snell residuals of a survreg fit and the (weighted) Nelson-Aalen cumulative hazard of them; NULL for a fit
## with a scale per stratum
pm_surv_coxsnell <- function(model) {
  if (length(model$scale) > 1) return(NULL)
  y <- model$y
  if (is.null(y)) stop("The survreg fit keeps no response; refit with y = TRUE.", call. = FALSE)
  time <- if (ncol(y) == 2) y[, 1] else y[, 2]
  status <- y[, ncol(y)]
  dist <- survival::survreg.distributions[[model$dist]]
  base <- if (is.null(dist$dist)) dist else survival::survreg.distributions[[dist$dist]]
  tr <- if (is.null(dist$trans)) identity else dist$trans                # (model$y holds the times as given)
  w <- (tr(time) - model$linear.predictors) / model$scale
  r <- -log(base$density(w, model$parms)[, 2])
  wt <- if (length(model$weights) == length(r)) model$weights else NULL
  na <- survival::survfit(survival::Surv(r, status) ~ 1, weights = wt)
  data.frame(r = na$time, cumhaz = na$cumhaz)
}

pm_residplot_survival <- function(model, plot = TRUE, id = 3) {
  d <- pm_surv_resid(model)
  nlab <- pm_id_count(id)
  sty <- pm_style_defaults
  lab <- d[order(abs(d$resid), decreasing = TRUE)[seq_len(min(nlab, nrow(d)))], , drop = FALSE]
  p1 <- ggplot2::ggplot(d, ggplot2::aes(x = .data$lp, y = .data$resid)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = sty$guide) +
    ggplot2::geom_point(shape = 1, colour = sty$line, alpha = pm_point_alpha(nrow(d), sty)) +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = sty$trend, linewidth = 0.7) +
    ggplot2::geom_text(data = lab, ggplot2::aes(label = .data$label), size = 3, vjust = -0.6) +
    ggplot2::labs(x = "Linear predictor", y = "Deviance residuals",
                  title = "Residuals against the linear predictor") +
    pm_theme()
  p2 <- if (inherits(model, "coxph")) {
    z <- pm_surv_zph(model, terms = FALSE)
    if (is.null(z)) {
      NULL
    } else {
      zd <- do.call(rbind, lapply(colnames(z$y), function(k) data.frame(term = k, time = z$x, y = z$y[, k])))
      ggplot2::ggplot(zd, ggplot2::aes(x = .data$time, y = .data$y)) +
        ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = sty$guide) +
        ggplot2::geom_point(shape = 1, colour = sty$line, alpha = pm_point_alpha(nrow(zd), sty)) +
        ggplot2::geom_smooth(method = "loess", formula = y ~ x, colour = sty$trend, linewidth = 0.7) +
        ggplot2::facet_wrap(~ term, scales = "free_y") +
        ggplot2::labs(x = paste0("Time (", z$transform, " scale)"), y = "Scaled Schoenfeld residual (beta(t))",
                      title = "Proportional hazards (cox.zph)",
                      caption = "A flat line: the hazard ratio is constant in time") +
        pm_theme()
    }
  } else if (!is.null(cs <- pm_surv_coxsnell(model))) {
    ggplot2::ggplot(cs, ggplot2::aes(x = .data$r, y = .data$cumhaz)) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 2, colour = sty$guide) +
      ggplot2::geom_step(colour = sty$line, linewidth = 0.8) +
      ggplot2::labs(x = "Cox-Snell residual", y = "Cumulative hazard of the residuals",
                    title = paste0("Distribution (", model$dist, "): Cox-Snell plot"),
                    caption = "The curve follows the line when the distribution fits") +
      pm_theme()
  }
  plots <- Filter(Negate(is.null), list(p1, p2))
  if (plot) pm_print_grid(plots)
  invisible(structure(plots, class = c("pm_residplot", "list"), data = d))
}

pm_check_survival <- function(model, plot = FALSE) {
  out <- list()
  add <- function(...) out[[length(out) + 1]] <<- pm_check_row(...)
  fit_issue <- pm_check_fit(model)
  if (length(fit_issue)) add("Fit", "Fit", fit_issue, look = TRUE) else add("Fit", "Fit", "no warnings")
  d <- pm_surv_resid(model)
  r <- d$resid
  n <- sum(is.finite(r))
  big <- which(abs(r) > 3)
  ord <- big[order(abs(r[big]), decreasing = TRUE)]
  add("Residuals", "Outliers (|deviance residual| > 3)",
      paste0(length(big), " of ", n, if (length(ord)) paste0(": ", paste0(d$label[utils::head(ord, 3)], " (",
                                                                         round(r[utils::head(ord, 3)], 1), ")",
                                                                         collapse = ", ")),
             if (length(ord) > 3) ", ..."),
      note = if (length(big)) "Check these observations (times, censoring, covariates) before anything else." else "",
      look = length(big) > 0)
  if (inherits(model, "coxph")) {
    z <- pm_surv_zph(model, terms = TRUE)
    if (is.null(z)) {
      add("Proportional hazards", "Proportional hazards (cox.zph)", "not available for this fit", info = TRUE)
    } else {
      tb <- z$table
      # (the test of A:x alone, without the one of A, is another test when x has another origin)
      num <- names(which(attr(stats::terms(model), "dataClasses") == "numeric"))
      moves <- function(k) length(v <- strsplit(k, ":", fixed = TRUE)[[1]]) > 1 && any(v %in% num) && !all(v %in% num)
      for (k in rownames(tb)) {
        p <- tb[k, "p"]
        glob <- k == "GLOBAL"
        add("Proportional hazards", if (glob) "Proportional hazards: all terms" else paste0("Proportional hazards: ", k),
            paste0(format(signif(tb[k, "df"], 2)), " df, ", z$transform, " time"), p,
            note = if (p < 0.05 && !glob) paste0("The hazard ratio of ", k, " changes with time (see residplot()): ",
                                                 "stratify by it (strata()) or model the change (tt()), or report ",
                                                 "an average hazard ratio as such.",
                                                 if (moves(k)) paste(" This line depends on where the covariate is 0",
                                                                     "(centre it); 'all terms' does not.")) else "",
            look = p < 0.05)
      }
    }
  } else {
    strat <- length(model$scale) > 1
    add("Distribution", paste0("Distribution (", model$dist, ")"),
        if (strat) "no Cox-Snell plot (a scale per stratum)" else "Cox-Snell plot in residplot()",
        note = if (!strat) "The cumulative hazard of the Cox-Snell residuals follows the 45-degree line when the distribution fits." else "",
        info = TRUE)
  }
  res <- pm_check_finish(out, model, n)
  if (plot) pm_residplot_survival(model)
  res
}
