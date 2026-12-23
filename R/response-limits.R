## Limits and equivalence tests on the response scale: one method for the differences of back-transformed means (the
## pairs of predictmeans(), the contrasts of contrastmeans(), the curves of covariatemeans(contr = )) and for means
## averaged on that scale.
##
## The means' own limits are right on the model scale and are back-transformed. Estimate +- q SE (the delta method) is
## symmetric, which a difference of back-transformed means is not: 95% limits miss on one side in up to 6% (log scale)
## or 8% (correlated logits) of data sets in place of 2.5%, the 5% test of a margin rejects up to 10%, and
## probabilities get limits below 0 (dev/sim-response-limits/). So the limits of g(m) = sum_i c_i h(m_i) are its
## smallest and largest value over the means' own confidence region on the model scale,
##   (x - m)' V^-1 (x - m) <= q^2,
## the profile limits of g for the normal likelihood of the means (q: the t critical value). With an identity h this is
## est -+ q SE exactly; one mean alone gets its own limits; the limits of a pair leave out 0 exactly when the model-
## scale test with the same q is significant, whatever the link. The SE shown stays the delta-method SE.

## The working scale of the response means 'mu' (SE 'se'): m, s and the back-transformation h with h(m) = mu, so that
## h(m -+ q s) are their limits. Means that are h(model-scale mean) have it ('est', 'est_se'); means averaged on the
## response scale or bias-adjusted ('solve = TRUE') get m = h^-1(mu) by bisection from 'est' and s = se / |h'(m)|.
## NA where h does not reach mu.
pm_work_scale <- function(mu, se, est, est_se, h, d1, solve = FALSE) {
  if (!solve) return(list(m = est, s = est_se, h = h))
  dom <- attr(h, "domain")
  hc <- function(x) as.numeric(h(pm_clamp(x, dom)))
  ok <- is.finite(mu) & is.finite(est)
  m <- s <- rep(NA_real_, length(mu))
  if (!any(ok)) return(list(m = m, s = s, h = h))
  y <- mu[ok]
  lo <- hi <- pm_clamp(est[ok], dom)
  up <- hc(lo + 1e-3*(1 + abs(lo))) >= hc(lo)                       # increasing, or decreasing (an inverse link)
  below <- function(x) { v <- hc(x); is.na(v) | ifelse(up, v <= y, v >= y) }    # x at or below the solution
  step <- 1
  for (i in 1:12) {                                                 # (a bracket: at most +- 4095)
    lo <- ifelse(below(lo), lo, lo - step)
    hi <- ifelse(below(hi), hi + step, hi)
    step <- 2*step
  }
  for (i in 1:60) {
    mid <- (lo + hi)/2
    b <- below(mid)
    lo <- ifelse(b, mid, lo)
    hi <- ifelse(b, hi, mid)
  }
  x <- pm_clamp((lo + hi)/2, dom)
  x[!(abs(hc(x) - y) <= 1e-6*pmax(abs(y), 1e-8))] <- NA_real_
  m[ok] <- x
  s <- se/abs(as.numeric(d1(m)))
  s[!is.finite(s)] <- NA_real_
  list(m = m, s = s, h = h)
}

## Limits h(m -+ q s) of means on a working scale 'w' (matrices or vectors): list(lo, hi), ordered; infinite where the
## interval holds the pole of 1/y.
pm_work_limits <- function(w, q) {
  dom <- attr(w$h, "domain")
  pole <- attr(w$h, "pole")
  a <- w$m - q*w$s
  b <- w$m + q*w$s
  ha <- as.numeric(w$h(pm_clamp(a, dom)))
  hb <- as.numeric(w$h(pm_clamp(b, dom)))
  lo <- pmin(ha, hb)
  hi <- pmax(ha, hb)
  if (!is.null(pole)) {
    i <- which(a < pole & b > pole)
    lo[i] <- -Inf
    hi[i] <- Inf
  }
  dim(lo) <- dim(hi) <- dim(w$m)
  list(lo = lo, hi = hi)
}

## The distance from each contrast to its limit on one side, as a function of the critical value (one per row).
## 'w': working scale with matrices m, s (rows: contrasts, columns: their means), 'mu' and 'C' the response means and
## weights alike, 'corr(g)' the rows of g times the correlation matrix of the means. The largest increase of the
## contrast is at a point of the region's boundary, x = m + q s (R g)/sqrt(g' R g), with g its own gradient there
## (times s): a fixed point, found by steps that never decrease the contrast, from several starts (there can be more
## than one local maximum: the gradient at the means, at their limits, and each mean moved alone).
pm_limit_dist <- function(w, mu, C, corr) {
  dom <- attr(w$h, "domain")
  n <- nrow(C)
  k <- ncol(C)
  zero <- C == 0
  # (h acts on each element; 'rows(x, i)' when it differs by row; its derivative by central differences)
  h_i <- function(x, i) matrix(as.numeric(if (is.null(w$rows)) w$h(pm_clamp(x, dom)) else w$rows(x, i)), ncol = k)
  dh_i <- function(x, i) {
    e <- 1e-5*(1 + abs(x))
    (h_i(x + e, i) - h_i(x - e, i))/(2*e)
  }
  function(q, side = c("lower", "upper")) {
    up <- if (match.arg(side) == "upper") 1 else -1
    q <- rep_len(q, n)
    l <- pm_work_limits(w, q)
    inf <- rowSums(!zero & (is.infinite(l$lo) | is.infinite(l$hi))) > 0
    ok <- which(!inf & is.finite(q) & rowSums(!zero & !(is.finite(w$m) & is.finite(w$s))) == 0)
    out <- rep(NA_real_, n)
    out[which(inf)] <- Inf
    if (!length(ok)) return(out)
    Cu <- up*C
    # the displacement of a gradient g (rows i), and the increase of the contrast there
    move <- function(g, i) {
      v <- corr(g, i)
      a <- sqrt(rowSums(v*g))
      d <- (q[i]/a)*w$s[i, , drop = FALSE]*v
      d[!is.finite(d)] <- 0
      d
    }
    gain <- function(d, i) {
      y <- Cu[i, , drop = FALSE]*(h_i(w$m[i, , drop = FALSE] + d, i) - mu[i, , drop = FALSE])
      y[zero[i, , drop = FALSE]] <- 0
      rowSums(y)
    }
    grad <- function(d, i) {
      g <- Cu[i, , drop = FALSE]*dh_i(w$m[i, , drop = FALSE] + d, i)*w$s[i, , drop = FALSE]
      g[zero[i, , drop = FALSE] | !is.finite(g)] <- 0
      a <- sqrt(rowSums(corr(g, i)*g))
      g/ifelse(a > 0, a, 1)
    }
    climb <- function(g) {                                          # from the gradients g of the rows 'ok'
      f <- gain(move(g, ok), ok)
      act <- seq_along(ok)
      step <- rep(1, length(ok))
      for (it in 1:200) {                                           # (half the step too: the fixed point can oscillate)
        i <- ok[act]
        g0 <- g[act, , drop = FALSE]
        dg <- step[act]*(grad(move(g0, i), i) - g0)
        g1 <- g0 + dg
        f1 <- gain(move(g1, i), i)
        gh <- g0 + dg/2
        fh <- gain(move(gh, i), i)
        half <- which(fh > f1)
        g1[half, ] <- gh[half, ]
        f1[half] <- fh[half]
        better <- f1 >= f[act] & !is.na(f1)
        g[act[better], ] <- g1[better, ]
        f[act[better]] <- f1[better]
        step[act] <- ifelse(better, step[act], step[act]/4)
        act <- act[step[act] > 1e-6 & !(better & rowSums(abs(dg)) <= 1e-7)]
        if (!length(act)) break
      }
      f
    }
    g0 <- grad(0*w$m[ok, , drop = FALSE], ok)
    best <- climb(g0)
    far <- sign(g0)*q[ok]*w$s[ok, , drop = FALSE]
    far[!is.finite(far)] <- 0
    best <- pmax(best, climb(grad(far, ok)))
    if (k <= 6) for (j in seq_len(k)) {
      one <- g0
      one[, -j] <- 0
      best <- pmax(best, climb(one))
    }
    out[ok] <- pmax(best, 0)
    out
  }
}

## ... of the pairs i - j of a means table: a function of 'se', the SEs of their differences on the response scale
## (they give the correlation of the two means)
pm_dist_pairs <- function(w, means, i, j) {
  if (is.null(w)) return(NULL)
  mu <- means$response
  mu_se <- means$response.std.error
  function(se) {
    r <- (mu_se[i]^2 + mu_se[j]^2 - se^2)/(2*mu_se[i]*mu_se[j])
    r <- ifelse(is.finite(r), pmin(pmax(r, -1), 1), 0)
    pm_limit_dist(list(m = cbind(w$m[i], w$m[j]), s = cbind(w$s[i], w$s[j]), h = w$h, rows = w$rows),
                  cbind(mu[i], mu[j]), matrix(c(1, -1), length(i), 2, byrow = TRUE),
                  function(g, k) cbind(g[, 1] + r[k]*g[, 2], r[k]*g[, 1] + g[, 2]))
  }
}

## ... of the contrasts C mu, 'V' the covariance of the response means
pm_dist_contrasts <- function(w, mu, V, C) {
  if (is.null(w)) return(NULL)
  s <- sqrt(diag(V))
  R <- V/tcrossprod(ifelse(s > 0, s, 1))
  use <- which(colSums(C != 0) > 0)                                 # (the means some contrast uses)
  C <- C[, use, drop = FALSE]
  R <- R[use, use, drop = FALSE]
  row <- function(x) matrix(x[use], nrow(C), ncol(C), byrow = TRUE)
  d <- pm_limit_dist(list(m = row(w$m), s = row(w$s), h = w$h), row(mu), C, function(g, k) g %*% R)
  function(se) d
}

## Equivalence test of response-scale differences 'est' for margins c(lower, upper): each one-sided p-value from the
## critical value at which the limit reaches the margin, so p.equiv < a exactly when the 1 - 2a limits lie
## within the margins. dist = NULL: the delta method (pm_tost()).
pm_response_tost <- function(est, se, df, eqm, dist = NULL) {
  if (is.null(dist)) return(pm_tost(est, se, df, eqm))
  df <- rep_len(as.numeric(df), length(est))
  df[is.na(df)] <- Inf
  # P(estimate this far from the margin): 'gap' > 0 when the estimate is on the right side of it
  one <- function(gap, side, other) {
    if (all(is.infinite(gap))) return(rep(0, length(gap)))
    q <- ifelse(gap >= 0, pm_dist_solve(dist, gap, side), -pm_dist_solve(dist, -gap, other))
    stats::pt(q, df, lower.tail = FALSE)
  }
  p <- pmax(one(est - eqm[1], "lower", "upper"), one(eqm[2] - est, "upper", "lower"))
  p[is.na(est) | is.na(se)] <- NA_real_
  p
}

## The critical value q with dist(q, side) = gap > 0 (dist increases in q): a bracket, then false position (Illinois);
## Inf where no q reaches the gap, 0 for gap <= 0.
pm_dist_solve <- function(dist, gap, side) {
  n <- length(gap)
  use <- !is.na(gap) & gap > 0
  if (!any(use)) return(ifelse(is.na(gap), NA_real_, 0))
  f <- function(q) { d <- dist(q, side); ifelse(is.infinite(d), 1e300, d - gap) }
  lo <- rep(0, n)
  hi <- rep(1, n)
  flo <- -gap
  fhi <- f(hi)
  na <- is.na(fhi)
  for (i in 1:20) {
    k <- which(use & !na & fhi < 0)
    if (!length(k)) break
    lo[k] <- hi[k]
    flo[k] <- fhi[k]
    hi[k] <- 2*hi[k]
    fhi <- f(hi)
  }
  none <- use & !na & fhi < 0
  act <- which(use & !na & !none)                                   # (the rows still searched: the others are skipped)
  out <- ifelse(use, hi, 0)
  last <- rep(0, n)
  for (i in 1:80) {
    if (!length(act)) break
    q <- rep(NA_real_, n)
    q[act] <- ifelse(fhi >= 1e299 | i %% 8 == 0, (lo + hi)/2, (lo*fhi - hi*flo)/(fhi - flo))[act]
    fq <- f(q)
    out[act] <- q[act]
    a <- act[fq[act] < 0]
    b <- setdiff(act, a)
    fhi[a] <- ifelse(last[a] == -1, fhi[a]/2, fhi[a])               # (Illinois: the end that stays put is halved)
    flo[b] <- ifelse(last[b] == 1, flo[b]/2, flo[b])
    lo[a] <- q[a]
    flo[a] <- fq[a]
    hi[b] <- q[b]
    fhi[b] <- fq[b]
    last[a] <- -1
    last[b] <- 1
    act <- act[abs(fq[act]) > 1e-12*gap[act] & (hi - lo)[act] > 1e-10*(1 + hi[act])]
  }
  q <- out
  q[none] <- Inf
  q[na] <- NA_real_
  q
}

## Limits of response-scale differences 'est' (SE 'se') as a function of the critical value and the side; NA where
## there are none. dist = NULL: est -+ q se.
pm_response_lim <- function(est, se, dist = NULL) {
  force(est)
  force(se)
  function(q, side = c("lower", "upper")) {
    side <- match.arg(side)
    q <- rep_len(q, length(est))
    x <- if (is.null(dist)) q*se else dist(q, side)
    x[!is.finite(x) | is.na(se)] <- NA_real_
    if (side == "lower") est - x else est + x
  }
}

## Response-scale columns of a table of differences: response, response.std.error (delta method), response.df (when
## the difference has df of its own), limits and, with margins on that scale, p.equiv. 'est' = C h(m) and its gradient
## 'D' in the coefficients with covariance 'Vb'; 'bad': no difference (a mean without an SE). 'df': the df of 'D', a
## function or numbers; NULL with permutation results (no t limits). 'dist': made from the SEs by
## pm_dist_pairs()/pm_dist_contrasts() (a function of 'se'); NULL: estimate +- q SE.
pm_response_diff_cols <- function(tab, est, D, Vb, bad, df = NULL, level = 0.05, adj = "none", fams = NULL,
                                  dist = NULL, eqm = NULL) {
  se <- sqrt(pmax(rowSums((D %*% as.matrix(Vb)) * D), 0))
  if (!is.null(tab$over)) bad <- bad | !is.na(tab$over)
  est[bad] <- se[bad] <- NA_real_
  tab$response <- est
  tab$response.std.error <- se
  if (!is.null(dist)) dist <- dist(se)
  if (is.null(df)) {                                                # (permutation results: no t limits)
    if (!is.null(eqm)) tab$p.equiv <- pm_response_tost(est, se, tab$df, eqm, dist)
    return(tab)
  }
  d <- if (is.function(df)) df(D) else rep_len(as.numeric(df), length(est))
  if (!all(is.na(d) | is.na(est)) && !isTRUE(all.equal(d, tab$df))) tab$response.df <- d
  if (!is.null(eqm)) tab$p.equiv <- pm_response_tost(est, se, d, eqm, dist)
  lim <- pm_response_lim(est, se, dist)
  crit <- stats::qt(1 - level/2, d)
  tab$response.conf.low <- lim(crit, "lower")
  tab$response.conf.high <- lim(crit, "upper")
  # simultaneous limits only where the critical value holds for any m contrasts with their own df (Bonferroni,
  # Sidak); Tukey, mvt and Scheffe values belong to the model-scale differences' correlation and span
  if (adj %in% c("bonferroni", "sidak") && !is.null(fams)) {
    ca <- pm_adjust_crit(adj, level, d, fams)
    tab$response.adj.conf.low <- lim(ca, "lower")
    tab$response.adj.conf.high <- lim(ca, "upper")
  }
  tab
}
