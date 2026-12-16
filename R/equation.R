## pm_equation(): the statistical model of a fit as equations for a paper (design: dev/review-equations.md, part C).
## pm_eq_parts() (one method per class) reads what the fit is: response, family and link, fixed terms, offsets,
## weights, random terms and residual structure, coefficients. The builders here turn the parts into lines of
## nodes; R/equation-views.R renders them. Nothing is estimated here: the numbers are the fit's own.

#' Model Equations for a Paper
#'
#' @description
#' \code{pm_equation()} writes the statistical model of a fit as equations for the methods section of a paper: the
#' model in symbols with its assumptions and what each index runs over (\code{type = "model"}), or the fitted
#' equation with the estimates (\code{type = "fitted"}). Everything is read from the fit (its formula, family,
#' link, offset, weights and coefficients); nothing is estimated again.
#'
#' \code{print()} gives plain text, \code{format(x, "latex")} an \code{align*} environment and
#' \code{format(x, "markdown")} pandoc math (Word gets native equations); in R Markdown or Quarto a chunk that
#' returns the equation gives LaTeX for a PDF and pandoc math otherwise.
#' @param model A fitted model: \code{lm}, \code{aov} or \code{glm} (more classes follow).
#' @param type \code{"model"} (the model in symbols) or \code{"fitted"} (the estimates, regression notation).
#' @param notation For \code{type = "model"}: \code{"effects"} (the default, as in design textbooks and Genstat:
#'   \eqn{y_{ij} = \mu + \alpha_i + \beta x_{ij} + \epsilon_{ij}}, one symbol per model term and an index per
#'   factor) or \code{"regression"} (one coefficient per column of the model matrix, factor levels as indicators
#'   \eqn{[f = b]}, the form of the coefficient table).
#' @param symbols Optional symbols for the effects of factors, by factor name, e.g. \code{c(nitro = "N")}; Greek
#'   letters by name (\code{"tau"}). Symbols reserved for other parts (\code{mu}, \code{beta}, \code{epsilon},
#'   \code{sigma}, ...) cannot be used.
#' @param digits Significant digits of the estimates in \code{type = "fitted"} (4 by default): significant, not
#'   decimal, digits, so a coefficient of a covariate measured in thousands keeps its precision.
#' @param ... Not used.
#' @return An object of class \code{pm_equation}: a list with \code{lines} (the equations as nodes), \code{where}
#'   (what the indices and symbols are), \code{notes}, \code{type}, \code{notation}, \code{digits} and \code{parts}
#'   (what was read from the fit).
#' @details
#' Effects notation: a factor main effect gets a Greek letter and the factor's index (\eqn{\alpha_i}); an interaction
#' the bracketed product of its factors' symbols (\eqn{(\alpha\gamma)_{ij}}); a factor whose main effect is not in
#' the model is nested in the others (\eqn{\tau_{j(i)}}); a covariate a slope \eqn{\beta} (\eqn{\beta_1, \beta_2}
#' when there are several), and a factor-by-covariate term a slope for each level (\eqn{(\alpha\beta)_i x_{ij}}).
#' The effects are identified by the contrasts of the fit (a note names them). Generalised linear models are
#' written as the link of the mean and the distribution of the response.
#'
#' The fitted equation uses the coefficients of the model matrix: a factor level enters as an indicator
#' \eqn{[f = b]} (1 at that level, else 0) when the fit uses treatment contrasts; other contrasts are named by
#' their columns, with a note. Aliased (NA) coefficients are left out, with a note.
#' @seealso \code{\link{pm_publish}} (tables), \code{\link{pm_figure}} (figures)
#' @examples
#' library(predictmeans)
#' Oats$nitro <- factor(Oats$nitro)
#' fl <- lm(yield ~ nitro * Variety + Block, data = Oats)
#' pm_equation(fl)
#' pm_equation(fl, notation = "regression")
#' format(pm_equation(lm(yield ~ nitro, data = Oats), type = "fitted"), "latex")
#' pm_equation(glm(count ~ spray, family = poisson, data = InsectSprays))
#' @export
pm_equation <- function(model, type = c("model", "fitted"), notation = c("effects", "regression"), symbols = NULL,
                        digits = 4, ...) {
  type <- match.arg(type)
  notation <- match.arg(notation)
  if (!is.numeric(digits) || length(digits) != 1 || is.na(digits) || digits < 1) {
    stop("'digits' must be one number of significant digits (at least 1).", call. = FALSE)
  }
  parts <- pm_eq_parts(model)
  out <- if (type == "fitted") pm_eq_fitted(parts) else if (notation == "effects") pm_eq_effects(parts, symbols) else
    pm_eq_regression(parts)
  out$notes <- gsub("{digits}", digits, out$notes, fixed = TRUE)
  structure(c(out, list(type = type, notation = if (type == "fitted") "regression" else notation, digits = digits,
                        parts = parts)), class = "pm_equation")
}

## ----- parts of a fit -------------------------------------------------------------------------------------------

## What a fit is, for the equations: response (expression), family (NULL: normal errors), fixed terms, offsets,
## weights, random terms, coefficients and the model matrix. One method per class.
pm_eq_parts <- function(model, ...) UseMethod("pm_eq_parts")

#' @exportS3Method NULL
pm_eq_parts.default <- function(model, ...) {
  stop("pm_equation() does not write equations for models of class '", class(model)[1], "' yet (lm, aov and glm ",
       "so far).", call. = FALSE)
}

#' @exportS3Method NULL
pm_eq_parts.lm <- function(model, ...) {
  if (inherits(model, "mlm")) stop("pm_equation() takes one response, not a multivariate lm.", call. = FALSE)
  tt <- stats::terms(model)
  mf <- stats::model.frame(model)
  glm <- inherits(model, "glm")
  fam <- if (glm) stats::family(model)
  if (glm && !fam$family %in% c("gaussian", "poisson", "binomial", "Gamma", "inverse.gaussian", "quasipoisson",
                                "quasibinomial")) {
    stop("pm_equation() does not know the family '", fam$family, "' yet.", call. = FALSE)
  }
  list(response = pm_eq_response(tt), family = fam, fixed = pm_eq_fixed(tt, mf),
       offsets = c(pm_eq_formula_offsets(tt), if (!is.null(model$call$offset)) deparse1(model$call$offset)),
       weights = if (!is.null(model$call$weights)) deparse1(model$call$weights), random = list(), data = mf, terms = tt,
       coef = stats::coef(model), X = stats::model.matrix(model), contrasts = pm_contrasts(model),
       sigma = if (!glm || fam$family == "gaussian") stats::sigma(model),
       dispersion = if (glm) summary(model)$dispersion)
}

pm_eq_response <- function(tt) {
  v <- as.list(attr(tt, "variables"))[-1]
  r <- attr(tt, "response")
  if (!isTRUE(r > 0)) stop("The model has no response.", call. = FALSE)
  list(label = deparse1(v[[r]]), expr = v[[r]])
}

pm_eq_formula_offsets <- function(tt) {
  o <- attr(tt, "offset")
  if (is.null(o)) return(character(0))
  v <- as.list(attr(tt, "variables"))[-1]
  vapply(o, function(i) deparse1(v[[i]][[2]]), "")
}

## The fixed terms: each term's factors and covariates (by the model frame's columns), the intercept, the levels.
pm_eq_fixed <- function(tt, mf) {
  fac <- attr(tt, "factors")
  labs <- attr(tt, "term.labels")
  vars <- rownames(fac)
  kind <- vapply(vars, function(v) {
    x <- mf[[v]]
    if (is.factor(x) || is.character(x) || is.logical(x)) "factor" else "covariate"
  }, "")
  levs <- lapply(vars[kind == "factor"], function(v) {
    x <- mf[[v]]
    if (is.factor(x)) levels(droplevels(x)) else sort(unique(as.character(x)))
  })
  names(levs) <- vars[kind == "factor"]
  terms <- lapply(labs, function(l) {
    p <- vars[fac[, l] > 0]
    list(label = l, factors = p[kind[p] == "factor"], covs = p[kind[p] == "covariate"])
  })
  list(terms = terms, intercept = attr(tt, "intercept") == 1, levels = levs,
       ncol = vapply(vars, function(v) NCOL(mf[[v]]), 1))
}

## ----- effects notation -----------------------------------------------------------------------------------------

pm_eq_reserved <- c("mu", "beta", "epsilon", "eta", "sigma", "rho", "pi", "phi", "lambda", "theta", "delta")
pm_eq_letters <- c("alpha", "gamma", "tau", "kappa", "nu", "xi", "omega", "zeta", "psi", "chi", "iota", "upsilon")

## Index letters and effect symbols of the factors (fixed terms, then grouping factors of random terms).
pm_eq_index <- function(parts, symbols) {
  fx <- unique(unlist(lapply(parts$fixed$terms, `[[`, "factors")))
  rg <- unique(unlist(lapply(parts$random, `[[`, "factors")))
  f <- unique(c(fx, rg))
  idx <- c("i", "j", "k", "l", "m", "n", "p", "q", "r", "s", "t")
  if (length(f) >= length(idx)) stop("pm_equation() writes models with at most ", length(idx) - 1, " factors.",
                                     call. = FALSE)
  id <- stats::setNames(idx[seq_along(f)], f)
  if (!is.null(symbols)) {
    if (is.null(names(symbols)) || !all(names(symbols) %in% fx)) {
      stop("'symbols' must be named by factors of the fixed terms: ", paste(fx, collapse = ", "), ".", call. = FALSE)
    }
    bad <- symbols[symbols %in% c(pm_eq_reserved, "e", "u", "v", "w", idx)]
    if (length(bad)) stop("The symbol(s) ", paste(bad, collapse = ", "), " are reserved for other parts of the ",
                          "equation.", call. = FALSE)
  }
  free <- setdiff(pm_eq_letters, symbols)
  sym <- stats::setNames(character(length(fx)), fx)
  for (v in fx) {
    sym[v] <- if (v %in% names(symbols)) symbols[[v]] else free[1]
    free <- setdiff(free, sym[v])
  }
  # the observations: every factor's index, and one more for replicates (or the only index of a regression)
  key <- if (length(f)) do.call(paste, c(lapply(parts$data[f], as.character), sep = "\r")) else NULL
  rep <- !length(f) || anyDuplicated(key) > 0
  obs <- paste0(paste(id, collapse = ""), if (rep) idx[length(f) + 1])
  list(id = id, sym = sym, obs = obs, rep = if (rep) idx[length(f) + 1], n = nrow(parts$data))
}

## The symbol of a fixed term (effects notation) and the covariates it multiplies.
pm_eq_term_nodes <- function(tm, fixed, ix, beta_sub) {
  mains <- vapply(fixed$terms, function(t) if (length(t$factors) == 1 && !length(t$covs)) t$factors else "", "")
  f <- tm$factors
  covs <- lapply(tm$covs, pm_eq_var, sub = ix$obs)
  if (length(tm$covs)) {
    # a slope: beta (with its number when there are several), by the levels of the term's factors
    b <- beta_sub[[paste(tm$covs, collapse = ":")]]
    s <- pm_eq_sym(c(ix$sym[f], "beta"), sub = paste(ix$id[f], collapse = ""), part_sub = c(rep("", length(f)), b))
    return(do.call(pm_eq_term, c(list(s), covs)))
  }
  nested <- f[!f %in% mains]
  outer <- setdiff(f, nested)
  if (length(nested) && length(outer)) {
    s <- pm_eq_sym(ix$sym[nested], sub = paste0(paste(ix$id[nested], collapse = ""), "(",
                                                paste(ix$id[outer], collapse = ""), ")"))
  } else {
    s <- pm_eq_sym(ix$sym[f], sub = paste(ix$id[f], collapse = ""))
  }
  pm_eq_term(s)
}

## The mean of the response of a glm (a symbol) and the left side (its link).
pm_eq_glm_mean <- function(fam, sub, hat = FALSE) {
  nm <- switch(fam$family, poisson = , quasipoisson = "lambda", binomial = , quasibinomial = "pi", "m")
  pm_eq_sym(nm, sub = sub, hat = hat)
}

pm_eq_link_lhs <- function(parts, sub, hat = FALSE) {
  fam <- parts$family
  if (is.null(fam)) return(pm_eq_var(parts$response$label, sub, hat = hat))
  lk <- switch(fam$link, "1/mu^2" = "inverse2", fam$link)
  pm_eq_fun(lk, pm_eq_glm_mean(fam, sub, hat))
}

## The distribution of the response (glm) or of the error (normal), as lines and 'where' sentences.
pm_eq_dist_lines <- function(parts, sub) {
  fam <- parts$family
  w <- parts$weights
  if (is.null(fam)) {
    v <- if (is.null(w)) pm_eq_sym("sigma", sup = "2") else
      pm_eq_prod(pm_eq_sym("sigma", sup = "2"), pm_eq_txt("/"), pm_eq_var(w, sub))
    return(list(lines = list(pm_eq_line(pm_eq_sym("epsilon", sub), list(pm_eq_term(pm_eq_dist("N", list(pm_eq_num(0), v)))),
                                        "~")),
                where = list(list(pm_eq_sym("epsilon", sub), ": independent errors", if (!is.null(w))
                  paste0(" with variance inversely proportional to the weights ", w), "."))))
  }
  m <- pm_eq_glm_mean(fam, sub)
  y <- pm_eq_var(parts$response$label, sub)
  phi <- pm_eq_sym("phi")
  e <- parts$response$expr
  d <- switch(fam$family,
    poisson = list(y, pm_eq_dist("Poisson", list(m)), NULL),
    quasipoisson = list(y, pm_eq_dist("quasi-Poisson", list(m, phi)),
                        list("quasi-Poisson: mean ", m, " and variance ", phi, " times the mean.")),
    binomial = , quasibinomial = {
      q <- fam$family == "quasibinomial"
      fn <- if (q) "quasi-binomial" else "Binomial"
      if (is.call(e) && identical(e[[1]], as.name("cbind")) && length(e) == 3) {
        s <- deparse1(e[[2]]); f <- deparse1(e[[3]])
        list(pm_eq_var(s, sub), pm_eq_dist(fn, c(list(pm_eq_prod(pm_eq_var(s, sub), pm_eq_txt("+"), pm_eq_var(f, sub)), m),
                                                   if (q) list(phi))),
             if (q) list("quasi-binomial: variance ", phi, " times the binomial variance."))
      } else if (!is.null(w)) {
        list(pm_eq_prod(pm_eq_var(w, sub), y), pm_eq_dist(fn, c(list(pm_eq_var(w, sub), m), if (q) list(phi))),
             list(y, ": the proportion of successes out of ", pm_eq_var(w, sub), " (the prior weights)."))
      } else {
        list(y, pm_eq_dist(if (q) "quasi-Bernoulli" else "Bernoulli", c(list(m), if (q) list(phi))), NULL)
      }
    },
    Gamma = list(y, pm_eq_dist("Gamma", list(m, phi)), list("Gamma: mean ", m, " and variance ", phi, " ",
                                                             pm_eq_sym("m", sub, sup = "2"), ".")),
    inverse.gaussian = list(y, pm_eq_dist("IG", list(m, phi)), list("IG: inverse Gaussian, mean ", m, " and variance ",
                                                                   phi, " ", pm_eq_sym("m", sub, sup = "3"), ".")),
    gaussian = list(y, pm_eq_dist("N", list(m, pm_eq_sym("sigma", sup = "2"))), NULL))
  where <- c(list(list("The responses are independent", if (!is.null(w) && !fam$family %in% c("binomial", "quasibinomial"))
    paste0("; the variance is divided by the prior weights ", w), ".")), if (!is.null(d[[3]])) list(d[[3]]))
  list(lines = list(pm_eq_line(d[[1]], list(pm_eq_term(d[[2]])), "~")), where = where)
}

## The levels a factor index runs over, as a 'where' sentence.
pm_eq_where_index <- function(ix, parts) {
  lev <- c(parts$fixed$levels, parts$levels_random)
  s <- lapply(names(ix$id), function(f) {
    l <- lev[[f]]
    shown <- if (length(l) > 6) c(utils::head(l, 5), "...", utils::tail(l, 1)) else l
    list(pm_eq_sym(ix$id[[f]]), paste0(" = 1, ..., ", length(l), ": the levels of ", f, " (",
                                       paste(shown, collapse = ", "), ")."))
  })
  if (!is.null(ix$rep)) {
    s <- c(s, list(list(pm_eq_sym(ix$rep), if (length(ix$id) == 1) ": the replicates of each level." else
      if (length(ix$id)) ": the replicates of each combination." else
      paste0(" = 1, ..., ", ix$n, ": the observations."))))
  }
  s
}

## The contrasts that identify the effects, as a note.
pm_eq_contrast_note <- function(parts) {
  f <- names(parts$fixed$levels)
  if (!length(f)) return(NULL)
  cn <- vapply(f, function(v) {
    k <- parts$contrasts[[v]]
    if (is.null(k)) "contr.treatment" else if (is.character(k)) k else "a user contrast matrix"
  }, "")
  txt <- vapply(unique(cn), function(k) paste0(paste(f[cn == k], collapse = ", "), ": ", k,
                                               switch(k, contr.treatment = " (the first level's effects are 0)",
                                                      contr.SAS = " (the last level's effects are 0)",
                                                      contr.sum = " (the effects sum to 0)", "")), "")
  paste0("The effects are identified by the contrasts of the fit: ", paste(txt, collapse = "; "), ".")
}

pm_eq_effects <- function(parts, symbols) {
  ix <- pm_eq_index(parts, symbols)
  fx <- parts$fixed
  combos <- unique(vapply(Filter(function(t) length(t$covs) > 0, fx$terms), function(t) paste(t$covs, collapse = ":"), ""))
  beta_sub <- stats::setNames(as.list(if (length(combos) > 1) as.character(seq_along(combos)) else rep("", length(combos))),
                              combos)
  rhs <- c(if (fx$intercept) list(pm_eq_term(pm_eq_sym("mu"))),
           lapply(fx$terms, pm_eq_term_nodes, fixed = fx, ix = ix, beta_sub = beta_sub),
           lapply(parts$offsets, function(o) pm_eq_term(pm_eq_var(o, ix$obs))))
  normal <- is.null(parts$family)
  if (normal) rhs <- c(rhs, list(pm_eq_term(pm_eq_sym("epsilon", ix$obs))))
  dl <- pm_eq_dist_lines(parts, ix$obs)
  # what each symbol stands for
  syms <- c(if (fx$intercept) list(list(pm_eq_sym("mu"), ": the overall constant")),
            lapply(seq_along(fx$terms), function(i) {
              t <- fx$terms[[i]]
              nd <- rhs[[i + fx$intercept]]$nodes[[1]]
              list(nd, if (length(t$covs)) {
                if (length(t$factors)) paste0(": the deviation of the slope of ", paste(t$covs, collapse = ":"),
                                              " for each level of ", paste(t$factors, collapse = ":")) else
                  paste0(": the slope of ", paste(t$covs, collapse = ":"))
              } else
                if (length(t$factors) == 1) paste0(": the effect of ", t$label) else {
                  mains <- vapply(fx$terms, function(u) if (length(u$factors) == 1 && !length(u$covs)) u$factors else "", "")
                  inner <- t$factors[!t$factors %in% mains]
                  outer <- setdiff(t$factors, inner)
                  if (length(inner) && length(outer)) paste0(": the effect of ", paste(inner, collapse = ":"),
                                                             " within ", paste(outer, collapse = ":")) else
                    paste0(": the interaction of ", paste(t$factors, collapse = " and "))
                })
            }))
  where <- c(pm_eq_where_index(ix, parts), list(unlist(lapply(seq_along(syms), function(i)
    c(syms[[i]], if (i < length(syms)) "; " else ".")), recursive = FALSE)), dl$where)
  notes <- c(pm_eq_contrast_note(parts), pm_eq_basis_note(parts),
             if (length(parts$offsets)) paste0("Offset (coefficient 1): ", paste(parts$offsets, collapse = ", "), "."))
  list(lines = c(list(pm_eq_line(pm_eq_link_lhs(parts, ix$obs), rhs)), dl$lines), where = where, notes = notes)
}

## Covariates with several columns (poly(), ns(), bs()): their terms stand for several coefficients.
pm_eq_basis_note <- function(parts) {
  nc <- parts$fixed$ncol
  m <- names(nc)[nc > 1 & !names(nc) %in% parts$response$label]
  if (length(m)) paste0("A term in ", paste(m, collapse = ", "), " stands for its ", paste(nc[m], collapse = ", "),
                        " columns, each with its own coefficient.")
}

## ----- regression notation and the fitted equation -------------------------------------------------------------

## The columns of the model matrix as nodes: indicators [f = b] for levels of factors coded by indicators
## (treatment contrasts, or all levels where the fit uses no contrast), else the column's name (with a note);
## covariates as variables. 'sub' the observation subscript ("" in fitted equations).
pm_eq_columns <- function(parts, sub) {
  X <- parts$X
  asg <- attr(X, "assign")
  fx <- parts$fixed
  b <- parts$coef
  other <- character(0)
  nodes <- lapply(seq_len(ncol(X)), function(j) {
    if (asg[j] == 0) return(list())
    tm <- fx$terms[[asg[j]]]
    pieces <- strsplit(colnames(X)[j], ":", fixed = TRUE)[[1]]
    if (length(pieces) != length(tm$factors) + length(tm$covs)) pieces <- colnames(X)[j]
    lapply(pieces, function(p) {
      cv <- tm$covs[startsWith(p, tm$covs)]
      fv <- tm$factors[startsWith(p, tm$factors)]
      if (length(cv) && (p %in% tm$covs || !length(fv))) return(pm_eq_var(p, sub))
      if (!length(fv)) return(pm_eq_var(p, sub))
      f <- fv[which.max(nchar(fv))]
      lev <- substring(p, nchar(f) + 1)
      cols <- colnames(X)[asg == asg[j]]
      nfc <- length(unique(vapply(strsplit(cols, ":", fixed = TRUE), function(z) {
        z[startsWith(z, f)][1]
      }, "")))
      ind <- pm_eq_indicator_coding(parts$contrasts[[f]], length(fx$levels[[f]])) || nfc == length(fx$levels[[f]])
      if (ind && lev %in% fx$levels[[f]]) return(pm_eq_ind(f, lev, sub))
      other <<- c(other, f)
      pm_eq_var(p, sub)
    })
  })
  attr(nodes, "other") <- unique(other)
  nodes
}

## Does a contrast code levels by indicators (treatment, SAS)?
pm_eq_indicator_coding <- function(k, nl) {
  if (is.null(k)) k <- "contr.treatment"
  m <- tryCatch(if (is.character(k)) get(k, mode = "function")(nl) else as.matrix(k), error = function(e) NULL)
  !is.null(m) && all(m %in% c(0, 1)) && all(colSums(m) == 1)
}

pm_eq_regression <- function(parts, fitted = FALSE) {
  b <- parts$coef
  keep <- !is.na(b)
  sub <- if (fitted) "" else "i"
  cn <- pm_eq_columns(parts, sub)
  k <- 0
  rhs <- lapply(which(keep), function(j) {
    co <- if (fitted) pm_eq_num(b[[j]]) else {
      s <- pm_eq_sym("beta", part_sub = as.character(k))
      k <<- k + 1
      s
    }
    do.call(pm_eq_term, c(list(co), cn[[j]]))
  })
  rhs <- c(rhs, lapply(parts$offsets, function(o) pm_eq_term(pm_eq_var(o, sub))))
  normal <- is.null(parts$family)
  if (normal && !fitted) rhs <- c(rhs, list(pm_eq_term(pm_eq_sym("epsilon", sub))))
  lhs <- pm_eq_link_lhs(parts, sub, hat = fitted)
  other <- attr(cn, "other")
  notes <- c(if (length(other)) paste0("Columns named for ", paste(other, collapse = ", "), " are those of ",
                                       if (length(other) > 1) "their" else "its",
                                       " contrasts (not indicators of levels): see the fit's contrasts."),
             if (any(!keep)) paste0("Aliased coefficients (NA in the fit) left out: ",
                                    paste(names(b)[!keep], collapse = ", "), "."),
             if (length(parts$offsets)) paste0("Offset (coefficient 1): ", paste(parts$offsets, collapse = ", "), "."),
             pm_eq_basis_note(parts))
  if (fitted) {
    where <- list(list("Indicators ", pm_eq_ind("f", "b"), " are 1 at level b of factor f, else 0."))
    if (!any(vapply(unlist(cn, recursive = FALSE), function(n) n$k == "ind", logical(1)))) where <- list()
    disp <- pm_eq_dispersion(parts)
    lines <- c(list(pm_eq_line(lhs, rhs)), disp)
    notes <- c(paste0("Estimates rounded to ", "{digits}", " significant digits."), notes)
    return(list(lines = lines, where = where, notes = notes))
  }
  dl <- pm_eq_dist_lines(parts, sub)
  w1 <- c(list(pm_eq_sym("i"), paste0(" = 1, ..., ", nrow(parts$data), ": the observations; "),
               pm_eq_sym("beta", part_sub = "0"), ", ..., ", pm_eq_sym("beta", part_sub = as.character(k - 1)),
               ": the coefficients of the columns of the model matrix"),
          if (any(vapply(unlist(cn, recursive = FALSE), function(n) n$k == "ind", logical(1))))
            list("; ", pm_eq_ind("f", "b", sub), " is 1 when observation ", pm_eq_sym("i"),
                 " has level b of factor f, else 0"), list("."))
  where <- c(list(w1), dl$where)
  list(lines = c(list(pm_eq_line(lhs, rhs)), dl$lines), where = where, notes = notes)
}

## The residual standard deviation or the dispersion of a fitted model, as lines.
pm_eq_dispersion <- function(parts) {
  fam <- parts$family
  if (is.null(fam) || fam$family == "gaussian") {
    s <- parts$sigma
    return(if (!is.null(s)) list(pm_eq_line(pm_eq_sym("sigma", hat = TRUE), list(pm_eq_term(pm_eq_num(s))))))
  }
  if (fam$family %in% c("poisson", "binomial")) return(list())
  list(pm_eq_line(pm_eq_sym("phi", hat = TRUE), list(pm_eq_term(pm_eq_num(parts$dispersion)))))
}

pm_eq_fitted <- function(parts) {
  out <- pm_eq_regression(parts, fitted = TRUE)
  out
}

## The right side of a fitted equation evaluated from its nodes at the rows of the fit's data (tests: it must equal
## predict() on the link scale; this checks the pairing of coefficients, indicators and columns, not the text).
pm_eq_eval <- function(eq) {
  p <- eq$parts
  mf <- p$data
  val <- function(nd) {
    switch(nd$k, num = nd$v,
      ind = as.numeric(as.character(mf[[nd$var]]) == nd$level),
      var = if (nd$label %in% colnames(p$X)) p$X[, nd$label] else if (nd$label %in% names(mf)) mf[[nd$label]] else
        if (paste0("offset(", nd$label, ")") %in% names(mf)) mf[[paste0("offset(", nd$label, ")")]] else
          if (nd$label %in% p$offsets && "(offset)" %in% names(mf)) mf[["(offset)"]] else
            eval(str2lang(nd$label), mf, environment(stats::formula(p$terms))),
      stop("node '", nd$k, "' has no value"))
  }
  rowSums(vapply(eq$lines[[1]]$rhs, function(t) rep_len(t$sign * Reduce(`*`, lapply(t$nodes, val), 1), nrow(mf)),
                 numeric(nrow(mf))))
}
