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
## est -+ q SE exactly; one mean alone gets its own limits; the limits of a pair of means h(m_i), h increasing or
## decreasing, leave out 0 exactly when the model-scale test with the same q is significant (not for averages of
## back-transformed cells, another quantity, nor where the difference has df of its own, 'response.df'). The SE shown
## stays the delta-method SE.

## The working scale of the response means 'mu' (SE 'se'): m and s with h(m) = mu, so that h(m -+ q s) are their limits;
## 'v': the variances of a bias adjustment (one per mean; NULL: none), 'method' as pm_bias_funs(), so h is then the
## mean of the back-transformed response (pm_work_h()). Means that are h(model-scale mean) have m = 'est' and
## s = 'est_se'; means averaged on the response scale ('solve = TRUE') get m = h^-1(mu) by bisection from 'est' and
## s = se / |h'(m)| ('d1': h'). NA where h does not reach mu.
pm_work_scale <- function(mu, se, est, est_se, h, d1, solve = FALSE, v = NULL, method = "exact") {
  w <- list(m = est, s = est_se, h = h, v = if (any(v > 0)) rep_len(v, length(mu)), method = method)
  if (!solve) return(w)
  dom <- attr(h, "domain")
  hw <- pm_work_h(w)
  ok <- which(is.finite(mu) & is.finite(est))
  w$m <- w$s <- w$d <- rep(NA_real_, length(mu))
  if (!length(ok)) return(w)
  y <- mu[ok]
  hc <- function(x) hw$quick(x, ok)
  lo <- hi <- pm_clamp(est[ok], dom)
  up <- hc(lo + 1e-3*(1 + abs(lo))) >= hc(lo)                       # increasing, or decreasing (an inverse link)
  below <- function(x) { v <- hc(x); is.na(v) | ifelse(up, v <= y, v >= y) }    # x at or below the solution
  # (1/y: the solution is on the estimate's side of the pole)
  pole <- attr(h, "pole")
  near <- if (!is.null(pole)) pole + 1e-10*(lo - pole)
  lb <- if (is.null(pole)) -Inf else ifelse(lo > pole, near, -Inf)
  ub <- if (is.null(pole)) Inf else ifelse(lo > pole, Inf, near)
  step <- 1
  for (i in 1:12) {                                                 # (a bracket: at most +- 4095)
    lo <- ifelse(below(lo), lo, pmax(lo - step, lb))
    hi <- ifelse(below(hi), pmin(hi + step, ub), hi)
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
  w$m[ok] <- x
  w$d <- as.numeric(d1(w$m))
  if (!is.null(w$v)) w$m[ok] <- pm_clamp(x - (hw$exact(x, ok) - y)/w$d[ok], dom)    # (from quick to exact)
  w$s <- se/abs(w$d)
  w$s[!is.finite(w$s)] <- NA_real_
  w
}

## The back-transformation of a working scale: functions of the values x and of the mean each belongs to ('id').
## 'exact' is that of the table; 'quick' the same to about 1e-6 (one quadrature rule for the bias adjustment, no
## checks), for the search, whose error in the place of an extreme hardly changes the extreme.
pm_work_h <- function(w) {
  dom <- attr(w$h, "domain")
  h <- function(x) if (length(x)) as.numeric(w$h(x)) else numeric(0)         # (linkinv() of a glm stops on no values)
  if (is.null(w$v)) {
    f <- function(x, id) h(pm_clamp(x, dom))
    return(list(quick = f, exact = f))
  }
  v <- w$v
  if (identical(w$method, "taylor")) {
    f <- function(x, id) {
      x <- pm_clamp(x, dom)
      e <- 1e-4*pmax(1, abs(x))
      h(x) + v[id]/2*(h(x + e) - 2*h(x) + h(x - e))/e^2
    }
    return(list(quick = f, exact = f))
  }
  g <- pm_gauss_hermite(61)
  quick <- function(x, id) {
    colSums(g$w*matrix(h(outer(g$z, sqrt(v[id])) + rep(pm_clamp(x, dom), each = 61)), 61))
  }
  ex <- pm_bias_funs(list(h = h, d2 = NULL), 0, "exact")$h
  # (far from the means the exact one can stop, an overflow: the quick value is then infinite, or as good)
  list(quick = quick, exact = function(x, id) tryCatch(ex(pm_clamp(x, dom), v[id]), error = function(e) quick(x, id)))
}

## Limits h(m -+ q s) of means on a working scale 'w': list(lo, hi), ordered; infinite where the interval holds the pole
## of 1/y.
pm_work_limits <- function(w, q, h = pm_work_h(w)$exact) {
  pole <- attr(w$h, "pole")
  id <- seq_along(w$m)
  a <- w$m - q*w$s
  b <- w$m + q*w$s
  ha <- h(a, id)
  hb <- h(b, id)
  lo <- pmin(ha, hb)
  hi <- pmax(ha, hb)
  if (!is.null(pole)) {
    i <- which(a < pole & b > pole)
    lo[i] <- -Inf
    hi[i] <- Inf
  }
  list(lo = lo, hi = hi)
}

## The distance from each contrast C h(m) to its limit on one side, as a function of the critical value (one per row)
## and the side: the largest increase of up C h(x) over the region (up = 1 or -1). NA: no limits (a mean without an SE);
## Inf: a mean's own interval holds the pole. Contrasts of two means with weights of opposite signs (pairs) have one
## angle to search (pm_dist_two()); the others the space of their means (pm_dist_many()).
pm_limit_dist <- function(w, search, used) {
  hw <- pm_work_h(w)
  pole <- attr(w$h, "pole")
  known <- is.finite(w$m) & is.finite(w$s)
  no <- used(!known)
  function(q, side = c("lower", "upper")) {
    up <- if (match.arg(side) == "upper") 1 else -1
    q <- rep_len(q, length(no))
    out <- rep(NA_real_, length(q))
    ok <- !no & is.finite(q)
    if (!is.null(pole) && any(ok)) {                                # (the same q for every row, or each row's)
      at <- function(q) used(known & w$m - q*w$s < pole & w$m + q*w$s > pole)
      hit <- ok
      for (u in unique(q[ok])) hit[ok & q == u] <- at(u)[ok & q == u]
      out[hit] <- Inf
      ok <- ok & !hit
    }
    i <- which(ok)
    if (length(i)) out[i] <- pmax(search(hw, q, up, i), 0)
    out
  }
}

## ... of the pairs h(m_i) - h(m_j) of a means table; 'cov': the covariance of the two means on the working scale
pm_dist_pairs <- function(w, i, j, cov) {
  pm_limit_dist(w, function(hw, q, up, k) pm_dist_two(hw, w, cbind(i, j)[k, , drop = FALSE], cov[k],
                                                      matrix(c(1, -1), length(k), 2, byrow = TRUE), q[k], up),
                function(x) x[i] | x[j])
}

## ... of the contrasts C h(m); 'V': the covariance of the means on the working scale
pm_dist_contrasts <- function(w, V, C) {
  nz <- C != 0
  two <- rowSums(nz) == 2 & rowSums(C > 0) == 1
  id <- matrix(1L, nrow(C), 2)
  id[two, ] <- t(apply(nz[two, , drop = FALSE], 1, which))
  c2 <- cbind(C[cbind(seq_len(nrow(C)), id[, 1])], C[cbind(seq_len(nrow(C)), id[, 2])])
  search <- function(hw, q, up, k) {
    out <- numeric(length(k))
    p <- two[k]
    a <- k[p]
    b <- k[!p]
    if (length(a)) out[p] <- pm_dist_two(hw, w, id[a, , drop = FALSE], V[id[a, , drop = FALSE]], c2[a, , drop = FALSE],
                                         q[a], up)
    if (length(b)) {
      use <- which(colSums(nz[b, , drop = FALSE]) > 0)
      row <- function(x) matrix(x[use], length(b), length(use), byrow = TRUE)
      sd <- ifelse(w$s[use] > 0, w$s[use], 1)
      out[!p] <- pm_dist_many(hw, row(w$m), row(w$s), V[use, use, drop = FALSE]/tcrossprod(sd), C[b, use, drop = FALSE],
                              row(seq_along(w$m)), q[b], up)
    }
    out
  }
  pm_limit_dist(w, search, function(x) rowSums(nz[, x, drop = FALSE]) > 0)
}

## Two means: the boundary of the region is x1 = m1 + q s1 cos(a), x2 = m2 + q s2 (r cos(a) + sqrt(1 - r^2) sin(a)): the
## whole circle of angles is scanned, so a flat part of h (a probability at 1) or a second local maximum cannot stop the
## search, and the best two places refined. (r = -+1: the angles cover the segment that the region then is.)
pm_dist_two <- function(hw, w, id, cov, C, q, up) {
  m <- cbind(w$m[id[, 1]], w$m[id[, 2]])
  s <- cbind(w$s[id[, 1]], w$s[id[, 2]])
  r <- cov/(s[, 1]*s[, 2])
  r <- ifelse(is.finite(r), pmin(pmax(r, -1), 1), 0)
  r2 <- sqrt(1 - r^2)
  gain <- function(h) function(a, i) {
    u <- q[i]*cos(a)
    y <- up*(C[i, 1]*(h(m[i, 1] + s[i, 1]*u, id[i, 1])) +
               C[i, 2]*(h(m[i, 2] + s[i, 2]*(r[i]*u + r2[i]*q[i]*sin(a)), id[i, 2])))
    ifelse(is.nan(y), -Inf, y)
  }
  # (a step of the scan at most about a quarter of a unit of the model scale: h can change within one unit)
  J <- 64*2^pmin(ceiling(pmax(log2(q*pmax(s[, 1], s[, 2])/2.5), 0)), 5)
  f <- gain(hw$quick)
  fx <- gain(hw$exact)
  out <- numeric(length(q))
  for (n in unique(J)) {
    i <- which(J == n)
    a <- pm_circle_max(function(a, k) f(a, i[k]), length(i), n)
    out[i] <- fx(a, i)
  }
  out - up*rowSums(C*matrix(hw$exact(as.vector(m), as.vector(id)), ncol = 2))
}

## The angle at which f(angle, row) is largest, for each of n rows: J angles around the circle, then 'steps' golden
## sections around the best three local maxima of the scan.
pm_circle_max <- function(f, n, J = 64, steps = 36) {
  th <- 2*pi*(seq_len(J) - 1)/J
  rows <- seq_len(n)
  Y <- matrix(vapply(th, function(a) f(rep(a, n), rows), numeric(n)), n)
  top <- Y >= Y[, c(J, seq_len(J - 1)), drop = FALSE] & Y >= Y[, c(2:J, 1), drop = FALSE]
  Y[!top] <- -Inf
  k <- k1 <- max.col(Y, "first")
  for (j in 1:2) {
    Y[cbind(rows, k1)] <- -Inf
    k <- c(k, k1 <- max.col(Y, "first"))
  }
  k1 <- k[rows]
  i <- rep(rows, 3)
  g <- (sqrt(5) - 1)/2
  lo <- th[k] - 2*pi/J
  hi <- th[k] + 2*pi/J
  a <- hi - g*(hi - lo)
  b <- lo + g*(hi - lo)
  fa <- f(a, i)
  fb <- f(b, i)
  for (it in seq_len(steps)) {
    left <- fa >= fb                                                # (the maximum is left of b)
    lo <- ifelse(left, lo, a)
    hi <- ifelse(left, b, hi)
    a1 <- ifelse(left, hi - g*(hi - lo), b)
    b1 <- ifelse(left, a, lo + g*(hi - lo))
    fn <- f(ifelse(left, a1, b1), i)
    fa1 <- ifelse(left, fn, fb)
    fb <- ifelse(left, fa, fn)
    fa <- fa1
    a <- a1
    b <- b1
  }
  x <- cbind(matrix(ifelse(fa >= fb, a, b), n), th[k1])
  y <- cbind(matrix(pmax(fa, fb), n), f(th[k1], rows))              # (the scan's own point: the end of a segment)
  x[cbind(rows, max.col(y, "first"))]
}

## Contrasts of several means (rows of C, m, s and id; 'R': the correlation of the means, of every row):
## x = m + q s (L z), |z| <= 1, with L L' = R (its zero eigenvalues left out: means of an additive model) and one more
## column of zeros, so that the points |z| = 1 are those of the whole region. From the best of many directions, steps
## to the direction of the gradient, or along the circle through it, each uphill; at the end the circles through every
## axis are scanned for a higher point (a saddle, a flat part), and the climb goes on.
pm_dist_many <- function(hw, m, s, R, C, id, q, up) {
  size <- ceiling(2e4/ncol(C)^2)                                    # (blocks of contrasts: the memory of the starts)
  if (nrow(C) > size) {
    b <- split(seq_len(nrow(C)), (seq_len(nrow(C)) - 1) %/% size)
    return(unlist(lapply(b, function(i) pm_dist_many(hw, m[i, , drop = FALSE], s[i, , drop = FALSE], R,
                                                     C[i, , drop = FALSE], id[i, , drop = FALSE], q[i], up)),
                  use.names = FALSE))
  }
  C <- up*C
  zero <- C == 0
  n <- nrow(C)
  e <- eigen((R + t(R))/2, symmetric = TRUE)
  pos <- e$values > 1e-12*max(e$values, 1e-300)
  L <- cbind(e$vectors[, pos, drop = FALSE]*rep(sqrt(e$values[pos]), each = nrow(R)), 0)
  p <- ncol(L)
  unit <- function(D) { a <- sqrt(rowSums(D^2)); D/ifelse(a > 0, a, 1) }
  # the part of the unit vectors D at right angles to those of Z, of length 1 (0 where D is along Z, not its rounding)
  perp <- function(D, Z) {
    D <- D - rowSums(D*Z)*Z
    unit(D*(rowSums(D^2) > 1e-14))
  }
  X <- function(Z, i) m[i, , drop = FALSE] + q[i]*s[i, , drop = FALSE]*tcrossprod(Z, L)
  H <- function(x, i, h = hw$quick) matrix(h(as.vector(x), as.vector(id[i, , drop = FALSE])), nrow(x), ncol(x))
  val <- function(Z, i, h = hw$quick) {
    y <- C[i, , drop = FALSE]*H(X(Z, i), i, h)
    y[zero[i, , drop = FALSE]] <- 0
    y <- rowSums(y) - y0[i]
    ifelse(is.nan(y), -Inf, y)
  }
  all <- seq_len(n)
  y0 <- numeric(n)
  y0 <- val(matrix(0, n, p), all)                                   # (val(): the increase from the means)
  grad <- function(Z, i) {
    x <- X(Z, i)
    e <- 1e-5*(1 + abs(x))
    g <- C[i, , drop = FALSE]*(H(x + e, i) - H(x - e, i))/(2*e)*s[i, , drop = FALSE]
    g[zero[i, , drop = FALSE] | !is.finite(g)] <- 0
    unit(g %*% L)
  }
  # the best point of the circle through z towards the direction D (rows i): list(Z, f)
  circle <- function(Z, D, i, J) {
    D <- perp(D, Z)
    a <- pm_circle_max(function(a, k) val(cos(a)*Z[k, , drop = FALSE] + sin(a)*D[k, , drop = FALSE], i[k]),
                       length(i), J, 12)
    Z <- unit(cos(a)*Z + sin(a)*D)
    list(Z = Z, f = val(Z, i))
  }
  climb <- function(Z, i) {
    f <- val(Z, i)
    act <- seq_along(i)
    for (it in 1:200) {
      G <- grad(Z[act, , drop = FALSE], i[act])
      f1 <- val(G, i[act])
      no <- which(!(f1 > f[act] + 1e-6*abs(f1 - f[act])))           # (the step does not go up: along the circle)
      no <- no[rowSums(G[no, , drop = FALSE]^2) > 0]
      if (length(no)) {
        ci <- circle(Z[act[no], , drop = FALSE], G[no, , drop = FALSE], i[act[no]], 16)
        G[no, ] <- ci$Z
        f1[no] <- ci$f
      }
      up1 <- f1 > f[act]
      big <- f1 - f[act] > 1e-10*abs(f1)
      Z[act[up1], ] <- G[up1, ]
      f[act[up1]] <- f1[up1]
      act <- act[big]
      if (!length(act)) break
    }
    list(Z = Z, f = f)
  }
  axes <- rbind(diag(p), unit(L))
  axes <- axes[rowSums(axes^2) > 0, , drop = FALSE]
  same <- function(d, i = all) matrix(d, length(i), p, byrow = TRUE)
  # the starts: every axis, the gradient at the means and directions (C g) L, either way, g the slopes of h at the
  # highest point, all of one sign as h increases or decreases: a fixed sequence of g over three powers of ten, so that
  # any of the means can be the one on a flat part of h. All go uphill by small angles, each staying near its own local
  # maximum (a larger step can jump from the highest one to a lower one); then the best few at least 10 degrees apart
  # are followed to the end. (Many means: fewer starts and no axes)
  k <- ncol(C)
  few <- k <= 8
  g <- 10^(-3*(outer(seq_len(if (few) 128 else 16), log(seq_len(k) + 1)) %% 1))
  g <- rbind(1, g, -1, -g)
  at0 <- same(c(rep(0, p - 1), 1))
  ax <- if (few) rbind(axes, -axes)
  i <- rep(all, NROW(ax) + nrow(g) + 1)
  Z <- rbind(ax[rep(seq_len(NROW(ax)), each = n), , drop = FALSE], grad(at0, all),
             unit(((C*s)[rep(all, nrow(g)), , drop = FALSE]*g[rep(seq_len(nrow(g)), each = n), , drop = FALSE]) %*% L))
  f <- val(Z, i)
  a <- rep(0.3, length(i))
  D <- perp(grad(Z, i), Z)
  for (it in seq_len(if (few) 30 else 6)) {
    Z1 <- unit(cos(a)*Z + sin(a)*D)
    f1 <- val(Z1, i)
    b <- f1 > f
    a <- ifelse(b, pmin(1.5*a, 0.6), a/3)
    b <- which(b)
    Z[b, ] <- Z1[b, ]
    f[b] <- f1[b]
    D[b, ] <- perp(grad(Z[b, , drop = FALSE], i[b]), Z[b, , drop = FALSE])
  }
  S <- NULL
  f <- matrix(f, n)
  top <- if (few) 6 else 2
  for (u in seq_len(top)) {
    B <- Z[all + n*(max.col(f, "first") - 1), , drop = FALSE]
    S <- rbind(S, B)
    f[matrix(rowSums(Z*B[i, , drop = FALSE]), n) > 0.985] <- -Inf
  }
  r <- climb(S, rep(all, top))
  b <- max.col(matrix(r$f, n), "first")
  Z <- r$Z[all + n*(b - 1), , drop = FALSE]
  f <- r$f[all + n*(b - 1)]
  act <- all
  for (it in seq_len(if (few) 10 else 0)) {
    new <- Z[act, , drop = FALSE]
    fn <- f[act]
    for (j in seq_len(nrow(axes))) {
      D <- perp(same(axes[j, ], act), Z[act, , drop = FALSE])
      for (a in 2*pi*(1:15)/16) {
        z <- unit(cos(a)*Z[act, , drop = FALSE] + sin(a)*D)
        y <- val(z, act)
        b <- which(y > fn)
        new[b, ] <- z[b, ]
        fn[b] <- y[b]
      }
    }
    b <- which(fn > f[act] + 1e-8*abs(fn))
    act <- act[b]
    if (!length(act)) break
    r <- climb(new[b, , drop = FALSE], act)
    Z[act, ] <- r$Z
    f[act] <- r$f
  }
  y0 <- numeric(n)
  val(Z, all, hw$exact) - val(at0, all, hw$exact)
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
    fk <- f(ifelse(seq_len(n) %in% k, hi, NA))[k]
    fhi[k] <- pmax(fk, fhi[k])                                      # (dist does not decrease in q)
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
    act <- act[abs(fq[act]) > 1e-11*gap[act] & (hi - lo)[act] > 1e-10*(1 + hi[act])]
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
## function or numbers; NULL with permutation results (no t limits). 'dist': of pm_dist_pairs() or
## pm_dist_contrasts(); NULL: estimate +- q SE.
pm_response_diff_cols <- function(tab, est, D, Vb, bad, df = NULL, level = 0.05, adj = "none", fams = NULL,
                                  dist = NULL, eqm = NULL) {
  se <- sqrt(pmax(rowSums((D %*% as.matrix(Vb)) * D), 0))
  if (!is.null(tab$over)) bad <- bad | !is.na(tab$over)
  est[bad] <- se[bad] <- NA_real_
  tab$response <- est
  tab$response.std.error <- se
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
  # (the gradient is 0 at the means but the difference is not known exactly: the delta method has no SE)
  tab$response.std.error[which(se < 1e-8*(tab$response.conf.high - tab$response.conf.low))] <- NA_real_
  # simultaneous limits only where the critical value holds for any m contrasts with their own df (Bonferroni,
  # Sidak); Tukey, mvt and Scheffe values belong to the model-scale differences' correlation and span
  if (adj %in% c("bonferroni", "sidak") && !is.null(fams)) {
    ca <- pm_adjust_crit(adj, level, d, fams)
    tab$response.adj.conf.low <- lim(ca, "lower")
    tab$response.adj.conf.high <- lim(ca, "upper")
  }
  tab
}
