## pm_equation() for ordinal (polr, clm, clmm) and multinomial (multinom) fits (design: dev/review-equations.md,
## part C, E2). Ordinal: link P(y <= c) = theta_c - eta, the sign convention of MASS and ordinal (a positive effect
## raises the chance of a higher class). Multinomial: log(pi_c / pi_1) = eta_c, class 1 the reference, every
## coefficient of its own per class (written with the class index c).

## The left side: the link of P(y <= c) (ordinal) or the log odds of class c against class 1 (multinomial).
pm_eq_cat_lhs <- function(parts, sub, hat = FALSE, cls = "c", ref = "1") {
  y <- pm_eq_var(parts$response$label, sub)
  if (parts$kind == "ordinal") return(pm_eq_fun(parts$family$link, pm_eq_cum(y, cls, hat)))
  num <- pm_eq_sym("pi", paste0(sub, cls), hat = hat, subtext = !nzchar(sub))
  den <- pm_eq_sym("pi", paste0(sub, ref), hat = hat, subtext = !nzchar(sub))
  pm_eq_fun("log", pm_eq_prod(num, pm_eq_txt("/"), den))
}

## The right side: ordinal theta_c minus the linear predictor; multinomial each symbol with the class index c.
pm_eq_cat_rhs <- function(parts, rhs) {
  if (parts$kind == "ordinal") {
    return(c(list(pm_eq_term(pm_eq_sym("theta", "c"))), lapply(rhs, function(t) {
      t$sign <- -t$sign
      t
    })))
  }
  lapply(rhs, function(t) {
    if (length(t$nodes) && identical(t$nodes[[1]]$k, "sym")) t$nodes[[1]]$sub <- paste0(t$nodes[[1]]$sub, "c")
    t
  })
}

## What the response, classes and thresholds are ('where' sentences; no distribution line for ordinal fits, the
## categorical distribution for multinomial ones).
pm_eq_cat_dist <- function(parts, sub) {
  cl <- parts$classes
  shown <- if (length(cl) > 6) c(utils::head(cl, 5), "...", utils::tail(cl, 1)) else cl
  y <- pm_eq_var(parts$response$label, sub)
  w <- parts$weights
  indep <- list(if (length(parts$random)) "Given the random effects, the responses are independent" else
    "The responses are independent", if (!is.null(w)) paste0(" (case weights ", w, ")"), ".")
  if (parts$kind == "ordinal") {
    dist <- switch(parts$family$link, logit = "logistic", probit = "normal", cloglog = "Gumbel (minimum)",
                   loglog = "Gumbel (maximum)", cauchit = "Cauchy")
    return(list(lines = list(), where = list(
      list(y, paste0(": the class of the response, 1, ..., ", length(cl), " (", paste(shown, collapse = ", "),
                     "); c = 1, ..., ", length(cl) - 1, ".")),
      list(pm_eq_sym("theta", "c"), paste0(": the thresholds (cut-points) between classes c and c + 1, increasing ",
                                          "in c; the model is that of a latent ", dist, " variable cut at them, so ",
                                          "a positive effect raises the chance of a higher class.")),
      indep)))
  }
  pis <- list(pm_eq_sym("pi", paste0(sub, "1")), pm_eq_txt("..."), pm_eq_sym("pi", paste0(sub, length(cl))))
  list(lines = list(pm_eq_line(y, list(pm_eq_term(pm_eq_dist("Categorical", pis))), "~")),
       where = list(list(y, paste0(": the class of the response (", paste(shown, collapse = ", "), "); "),
                         pm_eq_sym("pi", paste0(sub, "c")), paste0(": the probability of class c = 1, ..., ",
                                                                   length(cl), "; class 1 (", cl[1],
                                                                   ") is the reference: its effects are 0.")),
                    indep))
}

## The fitted equations: ordinal, the link of P(y <= c) as theta_c - eta, eta and the thresholds; multinomial, one
## equation per class against the reference.
pm_eq_cat_fitted <- function(parts) {
  notes <- "Estimates rounded to {digits} significant digits."
  if (parts$kind == "ordinal") {
    eta <- pm_eq_sym("eta", hat = TRUE)
    rhs <- pm_eq_lp_rhs(parts, "", TRUE)
    th <- parts$thresholds
    lines <- c(list(pm_eq_line(pm_eq_cat_lhs(parts, "", TRUE), list(pm_eq_term(pm_eq_sym("theta", "c", hat = TRUE)),
                                                                    pm_eq_term(eta, sign = -1))),
                    pm_eq_line(eta, rhs)),
               lapply(seq_along(th), function(k) pm_eq_line(pm_eq_sym("theta", names(th)[k], hat = TRUE, subtext = TRUE),
                                                            list(pm_eq_term(pm_eq_num(th[[k]]))))),
               pm_eq_fitted_random(parts))
    if (length(parts$random)) notes <- c(notes, paste0("The equation is the fixed part: a typical unit (random ",
                                                       "effects 0), not the population average."))
    ind <- attr(rhs, "ind")
  } else {
    B <- parts$coef_classes
    ind <- FALSE
    lines <- lapply(rownames(B), function(cl) {
      p <- parts
      p$coef <- B[cl, ]
      rhs <- pm_eq_lp_rhs(p, "", TRUE)
      ind <<- ind || attr(rhs, "ind")
      pm_eq_line(pm_eq_cat_lhs(parts, "", TRUE, cls = cl, ref = parts$classes[1]), rhs)
    })
  }
  where <- if (ind) list(list("Indicators ", pm_eq_ind("f", "b"), " are 1 at level b of factor f, else 0."))
  list(lines = lines, where = where, notes = notes)
}

## The coefficient table of an ordinal or multinomial fit (type = "fitted"): the coefficients and thresholds with
## SEs from the fit's own vcov(), z tests. A polr fit without its Hessian has none (vcov() would refit it): NULL.
pm_eq_cat_coefs <- function(model, parts, conf_level) {
  level <- pm_conf_alpha(conf_level)
  if (inherits(model, "polr") && is.null(model$Hessian)) {
    return(list(coefficients = NULL, settings = list(level = level, df_method = "asymptotic (z)")))
  }
  V <- as.matrix(stats::vcov(model))
  if (parts$kind == "ordinal") {
    est <- c(parts$coef, parts$thresholds)
    nm <- c(names(parts$coef), names(parts$thresholds))
  } else {
    B <- parts$coef_classes
    est <- as.vector(t(B))
    nm <- as.vector(t(outer(rownames(B), colnames(B), paste, sep = ":")))
  }
  if (!all(nm %in% rownames(V))) stop("pm_equation(): the covariance matrix of this ", class(model)[1],
                                      " fit does not name its coefficients.", call. = FALSE)
  se <- sqrt(diag(V)[nm])
  crit <- stats::qnorm(1 - level/2)
  d <- data.frame(term = nm, estimate = est, std.error = se, df = Inf, statistic = est/se,
                  p.value = 2 * stats::pnorm(-abs(est/se)), conf.low = est - crit * se, conf.high = est + crit * se,
                  estimable = !is.na(est), stringsAsFactors = FALSE, row.names = NULL)
  list(coefficients = d, settings = list(level = level, df_method = "asymptotic (z)"))
}
