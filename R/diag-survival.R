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
pm_surv_resid <- function(model) {
  r <- stats::residuals(model, type = "deviance")
  data.frame(label = if (is.null(names(r))) as.character(seq_along(r)) else names(r),
             lp = as.numeric(stats::predict(model, type = "lp")), resid = as.numeric(r))
}

## cox.zph() of a Cox fit, or NULL when it cannot be computed (e.g. some penalized fits)
pm_surv_zph <- function(model, terms = TRUE) {
  if (!inherits(model, "coxph")) return(NULL)
  tryCatch(survival::cox.zph(model, terms = terms), error = function(e) NULL)
}

## Cox-Snell residuals of a survreg fit and the Nelson-Aalen cumulative hazard of them
pm_surv_coxsnell <- function(model) {
  y <- model$y
  if (is.null(y)) stop("The survreg fit keeps no response; refit with y = TRUE.", call. = FALSE)
  time <- if (ncol(y) == 2) y[, 1] else y[, 2]
  status <- y[, ncol(y)]
  dist <- survival::survreg.distributions[[model$dist]]
  base <- if (is.null(dist$dist)) dist else survival::survreg.distributions[[dist$dist]]
  tr <- if (is.null(dist$trans)) identity else dist$trans                # (model$y holds the times as given)
  w <- (tr(time) - stats::predict(model, type = "lp")) / model$scale
  r <- -log(base$density(w, model$parms)[, 2])
  na <- survival::survfit(survival::Surv(r, status) ~ 1)
  data.frame(r = na$time, cumhaz = na$cumhaz)
}

pm_residplot_survival <- function(model, plot = TRUE, id = 3) {
  d <- pm_surv_resid(model)
  nlab <- if (isTRUE(id)) 3L else if (isFALSE(id) || is.null(id)) 0L else as.integer(id)
  lab <- d[order(abs(d$resid), decreasing = TRUE)[seq_len(min(nlab, nrow(d)))], , drop = FALSE]
  p1 <- ggplot2::ggplot(d, ggplot2::aes(x = .data$lp, y = .data$resid)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    ggplot2::geom_point(shape = 1, alpha = if (nrow(d) > 200) max(0.15, 20 / sqrt(nrow(d)) / 10) else 0.8) +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "red", linewidth = 0.7) +
    ggplot2::geom_text(data = lab, ggplot2::aes(label = .data$label), size = 3, vjust = -0.6) +
    ggplot2::labs(x = "Linear predictor", y = "Deviance residuals",
                  title = "Residuals against the linear predictor") +
    ggplot2::theme_bw()
  p2 <- if (inherits(model, "coxph")) {
    z <- pm_surv_zph(model, terms = FALSE)
    if (is.null(z)) {
      NULL
    } else {
      zd <- do.call(rbind, lapply(colnames(z$y), function(k) data.frame(term = k, time = z$x, y = z$y[, k])))
      ggplot2::ggplot(zd, ggplot2::aes(x = .data$time, y = .data$y)) +
        ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
        ggplot2::geom_point(shape = 1, alpha = 0.4) +
        ggplot2::geom_smooth(method = "loess", formula = y ~ x, colour = "red", linewidth = 0.7) +
        ggplot2::facet_wrap(~ term, scales = "free_y") +
        ggplot2::labs(x = paste0("Time (", z$transform, " scale)"), y = "Scaled Schoenfeld residual (beta(t))",
                      title = "Proportional hazards (cox.zph)",
                      caption = "A flat line: the hazard ratio is constant in time") +
        ggplot2::theme_bw()
    }
  } else {
    cs <- pm_surv_coxsnell(model)
    ggplot2::ggplot(cs, ggplot2::aes(x = .data$r, y = .data$cumhaz)) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 2, colour = "grey40") +
      ggplot2::geom_step(colour = "red", linewidth = 0.7) +
      ggplot2::labs(x = "Cox-Snell residual", y = "Cumulative hazard of the residuals",
                    title = paste0("Distribution (", model$dist, "): Cox-Snell plot"),
                    caption = "The curve follows the line when the distribution fits") +
      ggplot2::theme_bw()
  }
  plots <- Filter(Negate(is.null), list(p1, p2))
  if (plot) pm_print_grid(plots)
  invisible(structure(plots, class = c("pm_residplot", "list"), data = d))
}

pm_check_survival <- function(model, plot = FALSE) {
  out <- list()
  add <- function(section, check, result, p = NA_real_, note = "", look = FALSE, info = FALSE) {
    out[[length(out) + 1]] <<- data.frame(section = section, check = check, result = result, p.value = p,
                                          look = look, status = if (look) "!" else if (info) "i" else "OK",
                                          note = note, stringsAsFactors = FALSE)
  }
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
      for (k in rownames(tb)) {
        p <- tb[k, "p"]
        glob <- k == "GLOBAL"
        add("Proportional hazards", if (glob) "Proportional hazards: all terms" else paste0("Proportional hazards: ", k),
            paste0(format(signif(tb[k, "df"], 2)), " df, ", z$transform, " time"), p,
            note = if (p < 0.05 && !glob) paste0("The hazard ratio of ", k, " changes with time (see residplot()): ",
                                                 "stratify by it (strata()) or model the change (tt()), or report ",
                                                 "an average hazard ratio as such.") else "",
            look = p < 0.05)
      }
    }
  } else {
    add("Distribution", paste0("Distribution (", model$dist, ")"), "Cox-Snell plot in residplot()",
        note = "The cumulative hazard of the Cox-Snell residuals follows the 45-degree line when the distribution fits.",
        info = TRUE)
  }
  res <- do.call(rbind, out)
  res <- res[order(match(res$section, pm_check_sections)), , drop = FALSE]
  row.names(res) <- NULL
  attr(res, "model") <- class(model)[1]
  attr(res, "n") <- n
  class(res) <- c("pm_check", "data.frame")
  res <- pm_check_advice(res)
  if (plot) pm_residplot_survival(model)
  res
}
