## pm_publish() of shares of variance: heritability() and R2_model() results. The wording that print() gives too (what
## the numbers are, the variances behind them) is in one place: pm_h2_kind(), pm_h2_variances() (R/heritability.R),
## pm_r2_title() (R/R2_glmm.R), pm_bayes_r2_title() (R/bayes-checks.R).

## The forms of heritability() as a reader of the table needs them: label, definition.
pm_h2_forms <- rbind(
  standard = c("Standard", "genotypic variance over the phenotypic variance of a genotype mean"),
  cullis = c("Cullis", "1 - mean variance of a difference of two BLUPs / (2 x genotypic variance)"),
  piepho = c("Piepho", paste("genotypic variance / (genotypic variance + half the mean variance of a difference of two",
                             "BLUEs)")),
  oakey = c("Oakey", paste("mean non-zero eigenvalue of I - inverse(G) C, with G the covariance of the genotypic",
                           "effects and C that of their prediction errors")),
  reliability = c("Reliability", "mean reliability of the BLUPs"),
  simulated = c("Simulated", "expected squared correlation of the genotypic effects and their BLUPs, simulated"),
  family = c("Family", "family variance / relationship, over the phenotypic variance of a single plant"),
  repeatability = c("Repeatability", "variance between subjects over the variance of a single record"))

## Shares have no units: an estimate or limit near 0 needs no more decimals than the others (an SE of 0.004 does: it is
## not 0.00).
pm_publish_share_cells <- function(d, map, digits) {
  cells <- pm_publish_cells(d, map)
  cells$digits <- ifelse(cells$col == "se", NA, pm_publish_digits_of(digits)[["estimate"]])
  cells
}

#' @rdname pm_publish
#' @export
pm_publish.pm_heritability <- function(x, digits = 2, caption = NULL, ...) {
  d <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  if (!all(c("method", "estimate") %in% names(d))) {
    stop("This part of a heritability() result has no 'method' and 'estimate' columns: give the whole result.",
         call. = FALSE)
  }
  lab <- unname(pm_h2_forms[d$method, 1])
  has <- !is.null(d$std.error) && any(is.finite(d$std.error))
  level <- attr(x, "conf_level")                                          # (NULL: rows taken out of a result)
  ec <- pm_publish_est_cols("Heritability", if (is.null(level)) "limit" else paste0(format(100 * level), "%"))
  k <- if (has) seq_len(4) else 1
  cells <- pm_publish_share_cells(d, ec$map[k], digits)
  cells <- cells[cells$col == "est" | !is.na(cells$value), , drop = FALSE]     # (no SE of this form: blank)
  kind <- if (!is.null(attr(x, "components"))) pm_h2_kind(x)
  notes <- pm_publish_note_df(pm_publish_notes(
    method = if (length(kind)) paste0(kind, "."),
    forms = paste0(paste0(lab, ": ", pm_h2_forms[d$method, 2], collapse = "; "), "."),
    variances = if (length(kind)) paste0(pm_h2_variances(x, 4), "."),
    se = if (has) pm_publish_h2_se(x, d, lab),
    simulated = if ("simulated" %in% d$method && length(attr(x, "mc_se")))
      paste0("Simulated: Monte Carlo SE ", format(attr(x, "mc_se"), digits = 2), " (", attr(x, "nsim"), " draws).")),
    pm_publish_advice_notes(x))
  rows <- data.frame(Form = lab, block = "", kind = "value", stringsAsFactors = FALSE)
  pm_publish_new(rows, "Form", ec$cols[k, ], cells, notes, digits, caption, type = "long", settings = NULL)
}

## Where the SEs and limits come from: the bootstrap for the mixed-model forms when it was run, else the delta method;
## the forms are named when they do not all have one.
pm_publish_h2_se <- function(x, d, lab) {
  nb <- attr(x, "nboot")
  boot <- isTRUE(nb > 0) & !d$method %in% pm_h2_component_forms
  ok <- is.finite(d$std.error)
  one <- function(i, text) {
    if (any(i)) paste0("SE and limits", if (!all(i)) paste0(" of ", paste(lab[i], collapse = ", ")), ": ", text, ".")
  }
  paste(c(one(ok & !boot, "delta method on the variance parameters (limits on the logit scale)"),
          one(ok & boot, paste(nb, "parametric bootstrap draws (percentile limits)"))), collapse = " ")
}

#' @rdname pm_publish
#' @export
pm_publish.pm_r2 <- function(x, digits = 2, caption = NULL, ...) {
  nak <- identical(attr(x, "method"), "nakagawa")
  head <- if (nak) "Type" else "Component"
  rows <- stats::setNames(data.frame(names(x), "", "value", stringsAsFactors = FALSE), c(head, "block", "kind"))
  cells <- pm_publish_share_cells(data.frame(percent = 100 * as.numeric(x)), list(est = "percent"), digits)
  notes <- pm_publish_note_df(pm_publish_notes(
    method = paste0(pm_r2_title(x), ". ", if (nak) pm_r2_nakagawa_text else
      "The percentage of the total variance explained by the model and by each part of it.")),
    pm_publish_advice_notes(x))
  pm_publish_new(rows, head, pm_publish_cols("est", "R2 (%)", "estimate"), cells, notes, digits, caption, type = "long",
                 settings = NULL)
}

pm_r2_nakagawa_text <- "Marginal: explained by the fixed effects; conditional: by the fixed and random effects."

#' @rdname pm_publish
#' @export
pm_publish.pm_bayes_r2 <- function(x, digits = 2, caption = NULL, ...) {
  d <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  ec <- pm_publish_est_cols("R2 (median)", paste0(format(100 * attr(x, "conf_level")), "%"))
  ec$cols$label[ec$cols$key == "se"] <- "Posterior SD"
  ec$map$se <- "posterior.sd"
  notes <- pm_publish_note_df(pm_publish_notes(method = paste0(pm_bayes_r2_title(x), ". ", pm_r2_nakagawa_text)),
                              pm_publish_advice_notes(x))
  rows <- data.frame(Type = d$R2, block = "", kind = "value", stringsAsFactors = FALSE)
  pm_publish_new(rows, "Type", ec$cols, pm_publish_share_cells(d, ec$map, digits), notes, digits, caption,
                 type = "long", settings = NULL)
}
