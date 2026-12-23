## Bayesian fits: families whose means are not one inverse link of K beta.
##
## Zero-inflated and hurdle families (overall means), mixture(), categorical() and ordinal models (class
## probabilities, mean class). Each quantity is computed per draw at the cells of the reference grid and averaged
## with the weights of the means (dev/review-bayes-2.md).

## The mean type of a Bayesian result, checked against the family: "overall" for zero-inflated and hurdle models,
## "prob" and "mean_class" for ordinal ones, else "conditional"
pm_bayes_mean_type <- function(model, mean_type) {
  mt <- if (is.null(mean_type)) "conditional" else mean_type
  if (mt == "overall" && is.null(model$zih)) {
    stop("mean_type = \"overall\" is for brms zero-inflated and hurdle models.", call. = FALSE)
  }
  if (mt == "overall" && model$zih$type == "hu" && model$zih$dist %in% c("negbinomial", "lognormal") &&
      is.null(model$zih$aux)) {
    stop("mean_type = \"overall\" of a hurdle_", model$zih$dist, " model needs one ",
         if (model$zih$dist == "negbinomial") "shape" else "sigma", " for all rows (the mean of the non-zero part ",
         "depends on it); here it is modelled by predictors.", call. = FALSE)
  }
  if (mt %in% c("prob", "mean_class") && is.null(model$ord)) {
    stop("mean_type = \"", mt, "\" is for ordinal models (cumulative, sratio, cratio, acat).", call. = FALSE)
  }
  if (!mt %in% c("conditional", "overall", "prob", "mean_class")) {
    stop("mean_type = \"", mt, "\" does not apply to a Bayesian fit.", call. = FALSE)
  }
  mt
}

## The overall mean of a zero-inflated or hurdle model at linear predictor x, for the draws of the cells idx (S x k
## matrix positions), mu = the inverse link of x: zero-inflated (1 - zi) mu; hurdle (1 - hu) E(y | y > 0), the mean
## of the zero-truncated count (Poisson mu / (1 - exp(-mu)); negative binomial mu / (1 - (k / (k + mu))^k)), and for
## the continuous parts lognormal exp(x + sigma^2 / 2), gamma mu. P: zi / hu of each draw and cell (S x k).
pm_bayes_overall_fun <- function(model, P) {
  z <- model$zih
  S <- nrow(P)
  inv <- if (is.null(model$linkinv)) identity else model$linkinv
  structure(function(x, idx) {
    p <- P[idx]
    a <- if (!is.null(z$aux)) z$aux[(idx - 1) %% S + 1]
    mu <- inv(x)
    if (z$type == "zi") return((1 - p) * mu)
    (1 - p) * switch(z$dist,
                     poisson = mu / (-expm1(-mu)),
                     negbinomial = mu / (1 - (a / (a + mu))^a),
                     lognormal = exp(x + a^2 / 2),
                     gamma = mu,
                     stop("hurdle family '", z$dist, "' is not handled.", call. = FALSE))
  }, cells = TRUE)
}

## The table of overall means, as pm_bayes_back()'s result: for each draw the overall mean at every cell of the
## reference grid, then averaged over the cells with the weights of the means (W, Kmatrix()$refgrid): the mean of the
## response over the cells, as glmmTMB's overall means (R/zero-inflation.R) and brms' posterior_epred() averaged over
## the other factors. bias_adjust = TRUE: each cell's mean over the random effects of the draw, those of mu and those
## of zi / hu (independent: the overall mean is (1 - E zi) E mu, and as a product for a hurdle). rows: the rows of W
## that are the means; ok: the estimable means. Also returns the cells' draws (Hc, S x cells) for the pairs.
pm_bayes_overall_tab <- function(model, draws, refgrid, rows, ok, level, bias) {
  if (is.null(refgrid)) stop("The reference grid of the means is needed for mean_type = \"overall\".", call. = FALSE)
  z <- model$zih
  W <- as.matrix(refgrid$W[rows, , drop = FALSE])
  cells <- which(colSums(W[ok, , drop = FALSE]) > 0)
  Xg <- as.matrix(refgrid$basis(refgrid$grid[cells, , drop = FALSE]))[, colnames(draws), drop = FALSE]
  S <- nrow(draws)
  Mg <- draws %*% t(Xg)
  zre <- !is.null(z$part) && !is.null(pm_bayes_re(model, z$type)$tab)       # (random effects in zi / hu)
  if (bias && isTRUE(pm_bayes_re(model)$cross)) {
    stop("bias_adjust = TRUE: the random effects of mu and ", z$type, " are correlated (the |ID| syntax), which ",
         "predictmeans does not integrate; use bias_adjust = FALSE.", call. = FALSE)
  }
  P <- pm_bayes_zi_part(model, refgrid, cells, S, bias)
  h <- pm_bayes_overall_fun(model, P)
  Hc <- if (bias) {
    zv <- pm_bayes_zvar(model, Xg)
    if (is.null(zv) && !zre) stop("bias_adjust = TRUE needs random effects to average over; this fit has none.",
                                  call. = FALSE)
    pm_bayes_popmean(h, Mg, if (is.null(zv)) matrix(0, S, length(cells)) else zv)
  } else matrix(h(as.vector(Mg), seq_along(Mg)), S)
  H <- Hc %*% t(W[, cells, drop = FALSE])
  H[, !ok] <- NA
  tab <- pm_bayes_summary(H, level)
  names(tab) <- c("response", "response.posterior.sd", "response.conf.low", "response.conf.high")
  list(tab = tab, draws = H, cells = cells, Hc = Hc,
       label = list(by = "the overall mean", average = "response",
                    estimate = paste0("posterior median of the overall mean ",
                                      if (z$type == "zi") "(1 - zi) mu" else "(1 - hu) E(y | y > 0)",
                                      if (z$dist == "binomial") " (per trial: a proportion)",
                                      " averaged over the cells of the mean",
                                      if (bias) paste0(" and the random effects of each draw (", if (zre) "mu and " else
                                        "", if (zre) z$type else "mu", ")") else
                                        if (isTRUE(model$random) || zre) " (random effects at zero: a typical cluster)")))
}

## The pairs of overall means, from the draws of each cell (pm_bayes_overall_tab()): the log of the ratio of the two
## overall means for each draw, over all the cells of each mean, or, when the pair is compared on the cells both
## means have (empty cells: cr$W, the comparison's weights over the grid rows), over those cells only. S x pairs.
pm_bayes_overall_pairs <- function(back, H, j, i, cr) {
  D <- log(H[, j, drop = FALSE]) - log(H[, i, drop = FALSE])
  if (any(cr$sub)) {
    Wp <- as.matrix(cr$W[, back$cells, drop = FALSE])
    for (r in which(cr$sub & !cr$na)) {
      D[, r] <- log(back$Hc %*% pmax(Wp[r, ], 0)) - log(back$Hc %*% pmax(-Wp[r, ], 0))
    }
  }
  D[, cr$na] <- NA
  D
}

## zi / hu of each draw at the cells 'cells' of the means' reference grid (S x length(cells)): one parameter, or,
## when modelled by predictors, the inverse link of its linear predictor (bias = TRUE: averaged over the random
## effects of that part, per draw; else at zero). Variables of the zi / hu part that the grid lacks (not in the
## mean's formula): each cell over all their levels (factors, equal weights, as predictmeans averages; zi / hu
## averaged as a probability) or at their mean (covariates)
pm_bayes_zi_part <- function(model, refgrid, cells, S, bias = FALSE) {
  pt <- model$zih$part
  if (is.null(pt)) return(matrix(model$zih$p, S, length(cells)))
  tt <- stats::delete.response(stats::terms(pt$formula))
  grid <- refgrid$grid[cells, , drop = FALSE]
  miss <- setdiff(all.vars(tt), names(grid))
  d <- model$data
  lv <- lapply(miss, function(v) if (is.numeric(d[[v]])) mean(d[[v]], na.rm = TRUE) else
    factor(levels(factor(d[[v]])), levels = levels(factor(d[[v]]))))
  names(lv) <- miss
  ex <- if (length(miss)) expand.grid(lv, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE) else data.frame(row.names = 1)
  big <- grid[rep(seq_len(nrow(grid)), each = nrow(ex)), , drop = FALSE]
  if (length(miss)) big <- cbind(big, ex[rep(seq_len(nrow(ex)), nrow(grid)), , drop = FALSE])
  xl <- c(model$xlev, lapply(d[intersect(miss, names(d))], function(z) if (!is.numeric(z)) levels(factor(z))))
  xl <- Filter(Negate(is.null), xl[intersect(names(xl), all.vars(tt))])
  Xb <- stats::model.matrix(tt, stats::model.frame(tt, big, na.action = stats::na.pass, xlev = xl))
  if (!setequal(colnames(Xb), pt$names)) {
    stop("The coefficients of the ", model$zih$type, " part (", paste(pt$names, collapse = ", "), ") do not match its ",
         "design on the grid.", call. = FALSE)
  }
  Xb <- Xb[, pt$names, drop = FALSE]
  Zb <- pt$draws %*% t(Xb)
  zv <- if (bias) pm_bayes_zvar(model, Xb, part = model$zih$type)
  Pb <- if (is.null(zv)) pt$linkinv(Zb) else pm_bayes_popmean(pt$linkinv, Zb, zv)
  t(rowsum(t(Pb), rep(seq_len(nrow(grid)), each = nrow(ex)))) / nrow(ex)
}

## brms categorical(): a mean is one probability per class, so only predictmeans() handles it (the other front ends
## would use one class predictor's draws); one check for all of them
pm_bayes_cat_refuse <- function(model, what) {
  m <- if (inherits(model, "brmsfit")) tryCatch(pm_bayes_wrap(model), error = function(e) NULL) else model
  if (inherits(m, "pm_bayesfit") && !is.null(m$cat)) {
    if (!is.null(m$cat$mixture)) {
      stop(what, " is not available for brms mixture() fits (a mean is a mixture of components); use predictmeans().",
           call. = FALSE)
    }
    stop(what, " is not available for brms categorical() fits (a mean is one probability per class); use ",
         "predictmeans(), whose pairs compare each class.", call. = FALSE)
  }
  invisible(NULL)
}

## The mean of one mixture component at linear predictor x (S x cells), its family's mean on the response scale;
## aux: the draws of its sigma / shape / phi where the mean needs them
pm_bayes_mix_mean <- function(family, link, x, aux) {
  inv <- stats::make.link(link)$linkinv
  switch(family,
         lognormal = exp(x + aux^2 / 2),
         weibull = exp(x),                                  # (brms: mu is the mean)
         inv(x))
}

## predictmeans() of a brms mixture() fit. mean_type = "overall" (the default here): the overall mean
## sum_k theta_k E_k per draw at each cell of the reference grid, averaged over the cells of the mean (as
## posterior_epred()); it does not depend on the components' labels. mean_type = "conditional": the mean of each
## component (the component a factor of the means), only for ordered components (brms order = "mu", the default for one
## family), since labels can switch between chains otherwise. Random effects at zero (a typical cluster).
pm_bayes_mix_means <- function(opt, est) {
  model <- opt$model
  mf <- model$cat$mixture
  mt <- if (isTRUE(opt$mean_type_default) || is.null(opt$mean_type)) "overall" else opt$mean_type
  if (!mt %in% c("overall", "conditional")) {
    stop("mean_type = \"", mt, "\" does not apply to a brms mixture() fit; use \"overall\" (the default) or ",
         "\"conditional\" (the mean of each component).", call. = FALSE)
  }
  if (mt == "conditional" && !mf$ordered) {
    stop("The components of this mixture are not ordered (order = \"none\"), so their labels can switch between ",
         "chains and the mean of each component is not identified; use mean_type = \"overall\", or refit with ",
         "order = \"mu\".", call. = FALSE)
  }
  if (isTRUE(opt$bias_adjust)) {
    stop("'bias_adjust' is not available for brms mixture() fits (the means are those of a typical cluster).",
         call. = FALSE)
  }
  if (!is.null(opt$permlist)) stop("Permutation tests do not apply to a Bayesian fit.", call. = FALSE)
  level <- opt$slevel
  K <- est$K
  KK <- est$KK
  flag <- attr(KK, "estimable")
  ok <- if (is.null(flag)) rep(TRUE, nrow(K)) else unname(flag[rownames(K)])
  if (!all(ok)) stop("Means over empty or aliased cells cannot be estimated for brms mixture() fits.", call. = FALSE)
  n <- nrow(K)
  draws <- model$cat$draws
  S <- nrow(draws[[1]])
  rg <- est$ctr.matrix$refgrid
  W <- as.matrix(rg$W[match(rownames(K), rownames(KK)), , drop = FALSE])
  cells <- which(colSums(W != 0) > 0)
  Xg <- as.matrix(rg$basis(rg$grid[cells, , drop = FALSE]))[, colnames(draws[[1]]), drop = FALSE]
  Wc <- t(W[, cells, drop = FALSE])
  # the mean of each component at each cell (S x cells), then averaged over the cells of each mean
  Ec <- lapply(seq_along(draws), function(k) {
    pm_bayes_mix_mean(mf$families[k], mf$links[k], draws[[k]] %*% t(Xg), mf$aux[[k]])
  })
  lab0 <- est$label
  rownames(lab0) <- NULL
  for (v in names(lab0)) if (is.matrix(lab0[[v]])) lab0[[v]] <- as.vector(lab0[[v]])
  if (mt == "overall") {
    H <- Reduce(`+`, lapply(seq_along(Ec), function(k) mf$theta[, k] * Ec[[k]])) %*% Wc
    means <- cbind(lab0, pm_bayes_summary(H, level))
    by0 <- if (!is.null(opt$atvar)) do.call(paste, c(lapply(lab0[opt$atvar], as.character), sep = " : "))
    var <- NULL
  } else {
    H <- do.call(cbind, lapply(Ec, function(e) e %*% Wc))
    var <- "component"
    means <- lab0[rep(seq_len(n), length(Ec)), , drop = FALSE]
    means[[var]] <- factor(rep(seq_along(Ec), each = n))
    means <- cbind(means, pm_bayes_summary(H, level))
    th <- pm_bayes_summary(mf$theta, level)
    means$theta <- rep(th$estimate, each = n)
    by0 <- NULL
  }
  if (is.data.frame(est$ndf)) {
    key <- function(df) do.call(paste, c(lapply(df[opt$vars], as.character), sep = "\r"))
    means$n <- est$ndf$Freq[match(key(means), key(est$ndf))]
  }
  rownames(means) <- NULL
  pairs <- NULL
  D <- NULL
  band <- !identical(opt$adj, "none")
  rope <- pm_equiv_margins(opt$equivalence)
  if (n > 1 && isTRUE(opt$compare)) {
    pp <- pm_pair_index(n)
    keep <- if (is.null(by0)) rep(TRUE, length(pp$i)) else by0[pp$i] == by0[pp$j]
    ii <- pp$i[keep]
    jj <- pp$j[keep]
    nb <- ncol(H) / n
    D <- do.call(cbind, lapply(seq_len(nb), function(c0) H[, (c0 - 1) * n + jj, drop = FALSE] -
                                 H[, (c0 - 1) * n + ii, drop = FALSE]))
    rn <- rownames(K)
    pairs <- data.frame(level1 = rep(rn[jj], nb), level2 = rep(rn[ii], nb), stringsAsFactors = FALSE)
    byp <- if (!is.null(var)) paste0(var, " = ", rep(seq_len(nb), each = length(ii))) else
      if (!is.null(by0)) by0[jj]
    if (!is.null(byp)) pairs$by <- byp
    fam <- if (is.null(byp)) rep(1L, ncol(D)) else match(byp, unique(byp))
    pairs <- cbind(pairs, pm_bayes_compare(D, level, band = band, rope = rope, families = fam))
  }
  settings <- pm_bayes_settings(model, opt$modelterm, level, if (band) "simultaneous (Besag et al. 1995)" else "none",
                                c(var, opt$atvar), NULL, rope, S)
  settings$mean_type <- mt
  settings$scale <- if (mt == "overall") {
    paste0("overall mean of the mixture sum_k theta_k E_k (components: ", paste(mf$families, collapse = ", "),
           "), per draw at each cell, averaged over the cells of the mean",
           if (isTRUE(model$random)) " (random effects at zero: a typical cluster)", "; pairs: differences")
  } else {
    paste0("mean of each mixture component (column 'component'; brms orders the components by their intercepts, ",
           "order = \"mu\", which fixes their labels; theta: its posterior median mixing proportion), averaged over ",
           "the cells of the mean; pairs within a component")
  }
  out <- structure(list(means = pm_col_order(means, c(opt$atvar, opt$vars)), pairs = pm_pairs_tidy(pairs, opt$vars, opt$atvar),
                         settings = settings), class = "pm_bayesmeans",
                   draws = list(means = H, pairs = D))
  do.call(pm_add_advice, c(list(out), pm_bayes_advice(model, S)))
}

## predictmeans() of a brms categorical fit: the probability of each class at each mean, per draw: the softmax of the
## class predictors (reference class 0) at each cell of the means' reference grid, averaged over the cells of the mean
## with its weights (as posterior_epred() averaged over the other factors; the rule of the class means of multinom
## fits, R/categorical.R). The class is a factor of the means (column named after the response) and the pairs are
## within each class, as for multinom fits. mean_type = "prob" (default): pairs as log odds ratios of the class
## (logit of each probability); "prob_diff": differences of probabilities; "link": the class predictors at the means
## (log(P[class] / P[reference])).
pm_bayes_cat_means <- function(opt, est) {
  model <- opt$model
  cf <- model$cat
  mt <- if (isTRUE(opt$mean_type_default) || is.null(opt$mean_type) || identical(opt$mean_type, "conditional")) "prob" else
    opt$mean_type
  if (!mt %in% c("prob", "prob_diff", "link")) {
    stop("mean_type = \"", mt, "\" does not apply to a brms categorical() fit (a mean is one probability per class); ",
         "use \"prob\" (the default), \"prob_diff\" or \"link\".", call. = FALSE)
  }
  ba <- isTRUE(opt$bias_adjust)
  if (!isFALSE(opt$bias_adjust) && !is.null(opt$bias_adjust) && !ba) {
    stop("For a Bayesian fit 'bias_adjust' is TRUE or FALSE.", call. = FALSE)
  }
  if (ba && mt == "link") {
    stop("'bias_adjust' applies to the class probabilities (mean_type = \"prob\" or \"prob_diff\"), not to the ",
         "class predictors.", call. = FALSE)
  }
  if (!is.null(opt$permlist)) stop("Permutation tests do not apply to a Bayesian fit.", call. = FALSE)
  level <- opt$slevel
  K <- est$K
  KK <- est$KK
  flag <- attr(KK, "estimable")
  ok <- if (is.null(flag)) rep(TRUE, nrow(K)) else unname(flag[rownames(K)])
  if (!all(ok)) {
    stop("Means over empty or aliased cells cannot be estimated for brms categorical() fits; leave out the ",
         "interaction or the empty cells.", call. = FALSE)
  }
  n <- nrow(K)
  S <- nrow(cf$draws[[1]])
  lev <- cf$levels
  others <- setdiff(lev, cf$reference)
  # draws of each class predictor at the means (link) or of each class probability averaged over the cells (prob)
  if (mt == "link") {
    Q <- lapply(cf$draws, function(d) pm_bayes_lin(d, K))
    names(Q) <- paste0("log(P[", others, "]/P[", cf$reference, "])")
  } else {
    rg <- est$ctr.matrix$refgrid
    W <- as.matrix(rg$W[match(rownames(K), rownames(KK)), , drop = FALSE])
    cells <- which(colSums(W != 0) > 0)
    Xg <- as.matrix(rg$basis(rg$grid[cells, , drop = FALSE]))[, colnames(cf$draws[[1]]), drop = FALSE]
    eta <- lapply(cf$draws, function(d) d %*% t(Xg))                       # each S x cells
    Wc <- t(W[, cells, drop = FALSE])
    Pc <- if (ba) pm_bayes_cat_popprob(model, eta, Xg) else pm_bayes_softmax(eta)   # (classes: S x cells each)
    Q <- lapply(Pc, function(p) p %*% Wc)
    names(Q) <- lev
  }
  cls <- names(Q)
  M <- do.call(cbind, Q)                                                   # S x (n * classes), class by class
  # the labels: the means' factors, then the class
  lab0 <- est$label
  rownames(lab0) <- NULL
  for (v in names(lab0)) if (is.matrix(lab0[[v]])) lab0[[v]] <- as.vector(lab0[[v]])
  var <- pm_bayes_cat_var(model, opt$vars, mt)
  means <- lab0[rep(seq_len(n), length(cls)), , drop = FALSE]
  means[[var]] <- factor(rep(cls, each = n), levels = cls)
  if (mt == "prob") {
    Lg <- stats::qlogis(M)                                                 # (logit scale: pairs as log odds ratios)
    means <- cbind(means, pm_bayes_summary(Lg, level))
    resp <- pm_bayes_summary(M, level)
    names(resp) <- c("response", "response.posterior.sd", "response.conf.low", "response.conf.high")
    means <- cbind(means, resp)
    D0 <- Lg
  } else {
    means <- cbind(means, pm_bayes_summary(M, level))
    D0 <- M
  }
  if (is.data.frame(est$ndf)) {
    key <- function(df) do.call(paste, c(lapply(df[opt$vars], as.character), sep = "\r"))
    means$n <- est$ndf$Freq[match(key(means), key(est$ndf))]
  }
  rownames(means) <- NULL
  # pairs within each class (and each level of the user's atvar)
  pairs <- NULL
  band <- !identical(opt$adj, "none")
  rope <- pm_equiv_margins(opt$equivalence)
  if (n > 1 && isTRUE(opt$compare)) {
    by0 <- if (!is.null(opt$atvar)) do.call(paste, c(lapply(lab0[opt$atvar], as.character), sep = " : "))
    pp <- pm_pair_index(n)
    keep <- if (is.null(by0)) rep(TRUE, length(pp$i)) else by0[pp$i] == by0[pp$j]
    ii <- pp$i[keep]
    jj <- pp$j[keep]
    rn <- rownames(K)
    D <- do.call(cbind, lapply(seq_along(cls), function(c0) D0[, (c0 - 1) * n + jj, drop = FALSE] -
                                 D0[, (c0 - 1) * n + ii, drop = FALSE]))
    byp <- paste0(var, " = ", rep(cls, each = length(ii)))
    if (!is.null(by0)) byp <- paste(byp, by0[rep(jj, length(cls))], sep = " : ")
    pairs <- data.frame(level1 = rep(rn[jj], length(cls)), level2 = rep(rn[ii], length(cls)), by = byp,
                        stringsAsFactors = FALSE)
    fam <- match(byp, unique(byp))
    pairs <- cbind(pairs, pm_bayes_compare(D, level, band = band, rope = rope, families = fam))
    if (mt == "prob") pairs <- pm_ratio_cols(pairs, "logit")
  }
  settings <- pm_bayes_settings(model, opt$modelterm, level, if (band) "simultaneous (Besag et al. 1995)" else "none",
                                c(var, opt$atvar), NULL, rope, S)
  settings$mean_type <- mt
  settings$bias_adjust <- ba
  settings$scale <- switch(mt,
    prob = paste0("logit of the probability of each class of ", cf$response, " (column '", var, "'), back-",
                  "transformed in 'response': the probabilities of each cell averaged over the cells of the mean",
                  if (ba) " and over the random effects of each draw (the population of clusters)" else
                    if (isTRUE(model$random)) " (random effects at zero: a typical cluster; bias_adjust = TRUE averages over them)",
                  "; pairs within a class: log odds ratios of that class"),
    prob_diff = paste0("probability of each class (column '", var, "'), averaged over the cells of the mean",
                       if (ba) " and the random effects of each draw" else if (isTRUE(model$random)) " (random effects at zero)",
                       "; pairs ",
                       "within a class: differences of probabilities"),
    link = paste0("the class predictors log(P[class] / P[", cf$reference, "]) (column '", var, "'); pairs within a ",
                  "predictor"))
  out <- structure(list(means = pm_col_order(means, c(opt$atvar, opt$vars)), pairs = pm_pairs_tidy(pairs, opt$vars, opt$atvar),
                         settings = settings), class = "pm_bayesmeans",
                   draws = list(means = D0, pairs = if (!is.null(pairs)) D))
  do.call(pm_add_advice, c(list(out), pm_bayes_advice(model, S)))
}

## Softmax of the class predictors (a list, one S x cells matrix per class other than the reference): the class
## probabilities, reference class first, as a list of S x cells matrices
pm_bayes_softmax <- function(eta) {
  E <- c(list(matrix(0, nrow(eta[[1]]), ncol(eta[[1]]))), eta)
  mx <- Reduce(pmax, E)
  E <- lapply(E, function(e) exp(e - mx))
  tot <- Reduce(`+`, E)
  lapply(E, function(e) e / tot)
}

## bias_adjust = TRUE of a brms categorical fit: each cell's class probabilities averaged over the random effects of
## the draw, the population of clusters. The class predictors' random effects at a cell form a normal vector with
## covariance Sigma (z' Sigma z per pair of predictors, so correlated terms (1 | p | g) are included); the mean of the
## softmax over it by a product Gauss-Hermite rule on its Cholesky factor (21 and 31 points per predictor must agree
## to 1e-6, else an error; closed-form Cholesky over all draws at once for up to 3 classes, a loop over draws beyond;
## the grid has 31^(classes - 1) points, so more than 4 classes stop).
pm_bayes_cat_popprob <- function(model, eta, Xg, rows = NULL) {
  cf <- model$cat
  re <- pm_bayes_re(model)
  if (is.null(re$tab)) stop("bias_adjust = TRUE needs random effects to average over; this fit has none.", call. = FALSE)
  M <- length(eta)
  if (M > 3) {
    stop("bias_adjust = TRUE of a brms categorical() fit is available for up to 4 classes (the average over the ",
         "random effects is a ", M, "-dimensional integral here); use bias_adjust = FALSE.", call. = FALSE)
  }
  S <- nrow(eta[[1]])
  nc <- ncol(eta[[1]])
  # covariance of the M class predictors' random effects at each cell, per draw: S x nc x M x M
  part <- function(x) {
    hit <- cf$dpars[startsWith(x, paste0(cf$dpars, "_"))]
    if (length(hit)) match(hit[1], cf$dpars) else NA_integer_
  }
  zval <- function(term) {
    t0 <- sub("^[^_]+_", "", term)
    if (t0 == "Intercept") return(rep(1, nc))
    if (t0 %in% colnames(Xg)) return(Xg[, t0])
    stop("The random-effect term '", t0, "' is not a column of the fixed-effect design (bias_adjust of a categorical ",
         "fit).", call. = FALSE)
  }
  Sig <- array(0, c(S, nc, M, M))
  for (i in seq_len(nrow(re$tab))) {
    a <- re$tab$a[i]
    b <- re$tab$b[i]
    pa <- part(a)
    pb <- part(b)
    if (is.na(pa) || is.na(pb)) next
    v <- outer(if (is.null(rows)) re$draws[, i] else re$draws[rows, i], zval(a) * zval(b))
    Sig[, , pa, pb] <- Sig[, , pa, pb] + v
    if (pa != pb || a != b) Sig[, , pb, pa] <- Sig[, , pb, pa] + v
  }
  rule <- function(n) {
    g <- pm_gauss_hermite(n)
    Z <- as.matrix(expand.grid(rep(list(g$z), M)))
    w <- apply(as.matrix(expand.grid(rep(list(g$w), M))), 1, prod)
    out <- lapply(seq_len(M + 1), function(k) matrix(0, S, nc))
    for (j in seq_len(nc)) {
      # each draw's Cholesky factor (lower triangle), vectorised over the draws: M = 1 or 2 in closed form
      if (M == 1) {
        L11 <- sqrt(pmax(Sig[, j, 1, 1], 0))
        U <- TRUE
      } else if (M == 2) {
        a11 <- pmax(Sig[, j, 1, 1], 0)
        L11 <- sqrt(a11)
        L21 <- ifelse(L11 > 0, Sig[, j, 2, 1] / L11, 0)
        L22 <- sqrt(pmax(Sig[, j, 2, 2] - L21^2, 0))
        U <- TRUE
      } else {
        U <- NULL
      }
      if (!is.null(U)) {
        # all nodes at once: each class predictor as an S x nodes matrix (eta + the node's random effects)
        e0 <- matrix(vapply(eta, function(e) e[, j], numeric(S)), S)     # S x M
        R <- nrow(Z)
        Ek <- lapply(seq_len(M), function(m) {
          b <- if (M == 1) outer(L11, Z[, 1]) else if (m == 1) outer(L11, Z[, 1]) else
            outer(L21, Z[, 1]) + outer(L22, Z[, 2])
          e0[, m] + b
        })
        mx <- Reduce(pmax, c(list(matrix(0, S, R)), Ek))
        Ex <- c(list(exp(-mx)), lapply(Ek, function(e) exp(e - mx)))
        tot <- Reduce(`+`, Ex)
        for (k in seq_len(M + 1)) out[[k]][, j] <- drop((Ex[[k]] / tot) %*% w)
        next
      }
      for (s in seq_len(S)) {
        C <- matrix(Sig[s, j, , ], M, M)
        L <- tryCatch(t(chol(C)), error = function(e) {
          ev <- eigen(C, symmetric = TRUE)
          ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), M)
        })
        U <- Z %*% t(L)                                   # nodes of the random effects (points x M)
        E <- cbind(0, sweep(U, 2, vapply(eta, function(e) e[s, j], 0), "+"))
        E <- exp(E - apply(E, 1, max))
        p <- colSums(E / rowSums(E) * w)
        for (k in seq_len(M + 1)) out[[k]][s, j] <- p[k]
      }
    }
    out
  }
  # (the mean of a softmax over normal random effects: Gauss-Hermite with 21 and 31 points per class predictor agree
  # to 1e-10 for random-effect SDs near 1 and to 1e-7 at 2.5)
  a <- rule(21)
  b <- rule(31)
  if (max(abs(unlist(a) - unlist(b))) > 1e-6) {
    stop("bias_adjust: the average over the random effects did not converge (random-effect variances too large for ",
         "the quadrature); use bias_adjust = FALSE.", call. = FALSE)
  }
  b
}

## The name of the class column: the response's name (if it is not taken), as pm_cat_carrier()
pm_bayes_cat_var <- function(model, vars, mt) {
  if (mt == "link") return("predictor")
  y <- model$cat$response
  if (is.null(y) || !identical(make.names(y), y)) y <- "class"
  if (y %in% c(vars, "y", "estimate", "response", "n", "by", "level1", "level2")) y <- paste0(y, "_class")
  y
}

## The latent scale of a cumulative model (settings$scale)
pm_bayes_ord_scale <- function(model) {
  paste0("latent mean x'b - mean(thresholds) (", model$ord$family, ", ", model$ord$link,
         if (isTRUE(model$ord$units)) paste0("; MCMCglmm: thresholds with tau_1 = 0, on the standard probit scale ",
                                             "(divided by sqrt(1 + units) per draw); class probabilities of an observation"),
         "); a positive difference: higher classes more likely",
         if (identical(model$ord$link, "logit") && model$ord$family == "cumulative")
           "; exp(difference): the odds ratio of a higher class")
}

## Class probabilities (or the mean class) of an ordinal model at each mean, for each draw: at each cell of the
## means' reference grid (cumulative: P(Y = k) = F(tau_k - eta) - F(tau_(k-1) - eta), tau the draw's thresholds),
## averaged over the cells of the mean with its weights; bias_adjust = TRUE averages each cell over the random effects
## of the draw (the population of clusters), else a typical cluster. rows: the rows of W that are the means
pm_bayes_probs <- function(model, draws, refgrid, rows, ok, lab, level, bias, what) {
  o <- model$ord
  F <- stats::make.link(o$link)$linkinv
  if (is.null(refgrid)) stop("The reference grid of the means is needed for class probabilities.", call. = FALSE)
  # the cells of the means' reference grid: x'b of each draw and cell (the probabilities use x'b itself)
  W <- as.matrix(refgrid$W[rows, , drop = FALSE])
  cells <- which(colSums(W[ok, , drop = FALSE] != 0) > 0)
  Xg <- as.matrix(refgrid$basis(refgrid$grid[cells, , drop = FALSE]))[, colnames(draws), drop = FALSE]
  M <- draws %*% t(Xg)
  S <- nrow(M)
  nk <- ncol(o$thr) + 1
  zv <- if (bias) pm_bayes_zvar(model, Xg, "bias_adjust = TRUE")
  # P(Y = k) at linear predictor x for the draws of cells idx, as brms defines each family: cumulative
  # P(Y <= k) = F(tau_k - eta); sratio P(Y = k | Y >= k) = F(tau_k - eta); cratio P(Y > k | Y >= k) = F(eta - tau_k);
  # acat (logit) log(P(Y = k + 1) / P(Y = k)) = eta - tau_k
  pk <- function(k, x, idx) {
    th <- o$thr[(idx - 1) %% S + 1, , drop = FALSE]
    if (!is.null(o$scale)) {                           # (MCMCglmm ordinal: on the scale sqrt(1 + units))
      sc <- o$scale[(idx - 1) %% S + 1]
      th <- th / sc
      x <- x / sc
    }
    switch(o$family,
           cumulative = (if (k < nk) F(th[, k] - x) else 1) - (if (k > 1) F(th[, k - 1] - x) else 0),
           sratio = (if (k < nk) F(th[, k] - x) else 1) *
             (if (k > 1) Reduce(`*`, lapply(seq_len(k - 1), function(j) 1 - F(th[, j] - x))) else 1),
           cratio = (if (k < nk) 1 - F(x - th[, k]) else 1) *
             (if (k > 1) Reduce(`*`, lapply(seq_len(k - 1), function(j) F(x - th[, j]))) else 1),
           acat = {
             Dm <- x - th                                       # (eta - tau_j, one column per cut point)
             cs <- cbind(0, Dm)
             for (j in seq_len(ncol(cs))[-1]) cs[, j] <- cs[, j - 1] + Dm[, j - 1]
             e <- exp(cs - apply(cs, 1, max))
             e[, k] / rowSums(e)
           })
  }
  # each cell's probabilities, then averaged over the cells of each mean with its weights (as posterior_epred()
  # averaged over the other factors)
  Wc <- t(W[, cells, drop = FALSE])
  P <- lapply(seq_len(nk), function(k) {
    h <- structure(function(x, idx) pk(k, x, idx), cells = TRUE)
    Pc <- if (bias) pm_bayes_popmean(h, M, zv) else matrix(h(as.vector(M), seq_along(M)), S)
    out <- Pc %*% Wc
    out[, !ok] <- NA
    out
  })
  if (what == "mean_class") {
    E <- Reduce(`+`, lapply(seq_len(nk), function(k) k * P[[k]]))
    out <- cbind(lab, pm_bayes_summary(E, level))
  } else {
    out <- do.call(rbind, lapply(seq_len(nk), function(k) {
      cbind(lab, class = o$levels[k], pm_bayes_summary(P[[k]], level))
    }))
    out <- out[order(rep(seq_len(nrow(lab)), nk)), , drop = FALSE]
  }
  rownames(out) <- NULL
  structure(out, what = what, population_average = bias, random = isTRUE(model$random))
}
