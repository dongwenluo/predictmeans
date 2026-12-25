## heritability() of dwreml fits: the random genotype term is Geno, vm(Geno, K) or both (their sum, the total genotypic
## effect). Everything is computed from two covariance matrices of the genotypes with data, at the fit's variance
## parameters: G, of their effects g, and C, of the prediction errors g_hat - g (mixed model equations, pm_dw_mme()).
##  * G is read from the equations, so it is right for any relationship matrix, however it was given: when every plot
##    has a free effect of its own the data say nothing about g, and what the precision A of pm_dw_omega() then leaves
##    for g is G^-1 (its Schur complement over the plots).
##  * Mean variance of a difference of two genotypes: 2 sigma^2_g for independent ones, so Cullis is 1 - v_BLUP / v_G
##    in general and "sigma^2_g" half of v_G.
##  * SEs: the delta method on the variance parameters, by differences of the forms over evaluations of the fit
##    (pm_dw_diff()), with their covariance as in varcomp() and for the df (pm_dw_varpar_vcov()).

pm_h2_component_forms <- c("standard", "family", "repeatability")

## The pieces of every form (pm_h2_components() for lmer fits); 'methods' without those the model does not define
pm_dw_h2 <- function(m, genotype, methods, n_env = NULL, n_rep = NULL, user_vars = NULL) {
  if (!length(m$coefficients$random)) {
    stop("heritability() needs a random term of the genotypes; this dwreml fit has no random effects.", call. = FALSE)
  }
  base <- pm_dw_base(m)
  p <- pm_dw_parts(m)
  dat <- base$data
  re <- pm_dw_ranef_terms(m, dat)
  tm <- pm_dw_h2_terms(m, re)
  hit <- pm_dw_h2_genotype(tm, genotype)
  gname <- paste(if (all(tm$vars[[hit[1]]] %in% pm_dw_pieces(genotype))) pm_dw_pieces(genotype) else
    tm$vars[[hit[1]]], collapse = ":")
  gv <- strsplit(gname, ":", fixed = TRUE)[[1]]
  gcol <- pm_h2_gcol(dat, gname)
  # from dwreml's effects to the genotypes with data: a relationship matrix can hold others, which stay in the equations
  # (rows of 0 in J); a variance at 0 has no effects
  use <- which(re$tab$group %in% tm$name[hit] & !(re$tab$variance %in% 0))
  to <- match(do.call(paste, c(unname(re$cells[use, gv, drop = FALSE]), sep = ":")), levels(gcol))
  g <- which(Matrix::colSums(re$load[use, , drop = FALSE] != 0) > 0)
  J <- Matrix::sparseMatrix(i = to[!is.na(to)], j = which(!is.na(to)), x = 1, dims = c(nlevels(gcol), length(use))) %*%
    re$load[use, g, drop = FALSE]
  matrices <- function(omega) pm_dw_h2_matrices(omega, p$X, re$own[g], J, pm_dw_s2(m))
  vf <- pm_dw_vc_fun(m)
  v <- suppressMessages(vf$fun(vf$x0))
  res <- grepl("^residual|^(cor|par)[.]residual", names(v))
  with <- setdiff(which(vapply(tm$vars, function(z) all(gv %in% z), NA)), hit)
  why <- if (length(hit) > 1 || !tm$independent[hit[1]]) "the genotypes are related (vm()) or have several terms" else
    if (!all(tm$independent[with])) "the terms with the genotype in them have several variances or are related" else
      if (sum(res) > 1) "the residuals are correlated or have several variances"
  lost <- if (!is.null(why)) intersect(methods, pm_h2_component_forms)
  if (length(lost)) {
    why <- paste0("the \"", lost[1], "\" form is not defined by the variance components of this fit (", why, ")")
    if (length(methods) == 1) stop(why, "; use the mixed-model forms, e.g. method = \"cullis\".", call. = FALSE)
    message("Left out: ", why, ".")
  }
  with <- if (is.null(why)) tm$name[with] else character(0)
  part <- c(tm$name[hit[1]], with, "residual")
  fx <- pm_h2_fixed_groups(attr(base$terms, "term.labels"), dat)
  usable <- if (is.null(user_vars)) names(dat) else intersect(names(dat), user_vars)
  mats <- if (length(g)) matrices(p$omega)
  c(list(s2g = if (length(g)) pm_h2_vdiff(mats$G)/2 else 0, terms = if (is.null(why)) v[with] else numeric(0),
         s2e = pm_dw_resvar(m), n_res = sum(res & !grepl("^(cor|par)", names(v))), related = !tm$independent[hit[1]],
         label = paste(tm$name[hit], collapse = " + "), methods = setdiff(methods, lost)),
    pm_h2_counts(dat, gcol, gname, with, n_env, n_rep), mats,
    list(incomplete = pm_h2_incomplete(dat, c(vapply(tm$vars, paste, "", collapse = ":"), fx), gname, usable),
         nested_in = pm_h2_nested_fixed(fx, dat, gcol), with_g = with, genotype = gname, matrices = matrices,
         size = c(length(g), nrow(p$X)),
         # (the components named as pm_vc_mer_fun() names them, for pm_h2_vfun())
         vc_fun = function(x) stats::setNames(vf$fun(x)[part], c(pm_h2_tnames(c(gname, with)), "residual")),
         x0 = vf$x0))
}

## The random terms: name, the data's factors in it, 'plain' (one effect per combination of their levels with one
## variance, related or not) and 'independent' (plain without a relationship matrix)
pm_dw_h2_terms <- function(m, re) {
  tms <- pm_dw_vc_terms(m)$G
  models <- lapply(m$G.param, function(G) vapply(G[names(G) != "variance"], function(z) unname(z$model), ""))
  name <- vapply(tms, `[[`, "", "name")
  vars <- lapply(name, function(g) {
    names(re$cells)[!vapply(re$cells[re$tab$group == g, , drop = FALSE], function(v) all(is.na(v)), NA)]
  })
  whole <- vapply(name, function(g) all(re$tab$term[re$tab$group == g] == "(Intercept)"), NA) &
    lengths(lapply(tms, `[[`, "parts")) == 1
  is <- function(ok) unname(whole & vapply(models, function(x) all(x %in% ok), NA))
  list(name = name, vars = vars, plain = is(c("id", "idv", "vm", "ide")), independent = is(c("id", "idv")))
}

## The terms of the genotypes: the one named ("vm(Geno, K)"), or every plain term of that factor alone
pm_dw_h2_genotype <- function(tm, genotype) {
  key <- function(x) gsub(" ", "", x, fixed = TRUE)
  alone <- tm$plain & vapply(tm$vars, function(v) length(v) > 0 && setequal(v, pm_dw_pieces(genotype)), NA)
  hit <- if (any(alone)) which(alone) else which(tm$plain & key(tm$name) == key(genotype))
  if (length(hit)) return(hit)
  has <- tm$name[vapply(tm$vars, function(v) any(pm_dw_pieces(genotype) %in% v), NA)]
  stop("heritability() needs a random term of the genotypes alone with one variance, e.g. ", genotype, " or vm(",
       genotype, ", K)", if (length(has)) paste0("; this dwreml fit has ", paste(has, collapse = ", "), ": where the ",
                                                  "levels of a term are the genotypes, give its whole name"), ".",
       call. = FALSE)
}

## G and C (x sigma^2) of the genotypes J u, for dwreml's effects u named 'own'
pm_dw_h2_matrices <- function(omega, X, own, J, s2) {
  k <- seq_len(ncol(X))
  mv <- which(startsWith(omega$other, "mv_") | omega$other == "mv")
  rows <- c(seq_len(nrow(X)), nrow(X) + mv)
  g <- nrow(X) + match(own, omega$other)
  A <- omega$A
  P <- as.matrix(A[g, g] - Matrix::crossprod(A[rows, g, drop = FALSE],
                                             Matrix::solve(A[rows, rows], A[rows, g, drop = FALSE])))
  as_g <- function(V) unname(pm_sym(as.matrix(J %*% V %*% Matrix::t(J))))
  list(G = as_g(chol2inv(chol(pm_sym(P))) * s2),
       C = as_g(pm_dw_mme(omega, X, own, s2)$V[-k, -k, drop = FALSE]))
}

## Mean variance of a difference of two genotype BLUEs (genotypes fixed, the variance parameters of the fit) from C and
## G: the prior of the genotypes has precision G^-1, so the data's own information on them is C^-1 - G^-1. When there is
## an intercept it is 0 for their mean, which leaves the differences as they are whatever value is put there. NA when
## it is 0 for anything else (genotypes nested in a fixed factor).
pm_h2_vblue_C <- function(C, G) {
  m <- nrow(C)
  info <- pm_sym(chol2inv(chol(C)) - chol2inv(chol(G)))
  size <- mean(diag(info))
  if (max(abs(rowSums(info))) < 1e-8 * size * m) info <- info + size/m
  if (rcond(info) < 1e-9) return(NA_real_)
  pm_h2_vdiff(solve(info))
}

## SEs by the delta method, named by form (NA: not known; the simulated form is left out, its value has Monte Carlo
## error)
pm_dw_h2_se <- function(m, comp, methods, vfun) {
  methods <- setdiff(methods, "simulated")
  out <- stats::setNames(rep(NA_real_, length(methods)), methods)
  if (comp$s2g <= 0 || !length(methods)) return(out)
  p <- pm_dw_parts(m)
  free <- pm_dw_free(m)
  mixed <- setdiff(methods, pm_h2_component_forms)
  runs <- 2 * length(free) * ((length(mixed) > 0) + is.null(pm_dw_entry(m)$W[["observed"]]))
  if (runs * p$time > 30) {
    message("SEs of the heritability: ", runs, " evaluations of the dwreml fit, about ", signif(runs * p$time, 1),
            " s.")
  }
  W <- tryCatch(pm_dw_varpar_vcov(m), error = function(e) {
    message("No SEs: ", conditionMessage(e), ".")
    NULL
  })
  if (is.null(W)) return(out)
  Vx <- pm_dw_vc_vcov(m, W)
  size <- pmax(abs(comp$x0), sqrt(diag(Vx)))
  for (f in setdiff(methods, mixed)) {
    J <- pm_num_jacobian(function(x) vfun[[f]](comp$vc_fun(x)), comp$x0, size)
    out[[f]] <- sqrt(drop(J %*% Vx %*% t(J)))
  }
  if (length(mixed) && length(free)) {
    ready <- pm_dw_ready(m, pm_dw_base(m))
    # (Oakey: the number of eigenvalues that are not 0 is the same for all parameters, so it moves as their sum)
    oakey <- "oakey" %in% mixed
    total <- function(e) if (oakey) nrow(e$C) - sum(chol2inv(chol(e$G)) * e$C)
    each <- if (oakey) pm_h2_oakey(comp$C, comp$G)/total(comp)
    forms <- function(x) {
      e <- comp$matrices(pm_dw_omega(x, p$row_term, p$obs))
      e$s2g <- pm_h2_vdiff(e$G)/2
      v <- pm_h2_point(m, utils::modifyList(comp, e), setdiff(mixed, "oakey"))
      c(v, oakey = each * total(e))[mixed]
    }
    D <- matrix(vapply(free, function(i) pm_dw_diff(ready, i, forms), numeric(length(mixed))), length(mixed))
    out[mixed] <- sqrt(rowSums((D %*% Vx[free, free, drop = FALSE]) * D))
  }
  out
}
