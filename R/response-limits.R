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
      e <- pmin(1e-4*pmax(1, abs(x)), 1e-4*pm_fd_room(w$h)(x))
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

## The distance from each contrast C h(m) to its limit on one side, as a function of the critical value (one per row)
## and the side: the largest increase of up C h(x) over the region (up = 1 or -1). NA: no limits (a mean without an
## SE); Inf: a mean's own interval holds the pole. 'id', 'C': the means of each row and their weights (0: a place not
## used). Contrasts of two means with weights of opposite signs (pairs) have one angle to search (pm_dist_two()); the
## others the space of their means (pm_dist_many()), and so do pairs of which h turns within a mean's interval
## (pm_turns()): their extreme can lie inside the region. ray = TRUE: list(d, along), along(t, i) the increase of the
## rows i at m + t (x - m), x the point found (pm_dist_solve()).
pm_limit_dist <- function(w, id, C, search) {
  hw <- pm_work_h(w)
  pole <- attr(w$h, "pole")
  known <- is.finite(w$m) & is.finite(w$s)
  used <- function(x) rowSums((C != 0) & matrix(x[id], nrow(id))) > 0
  no <- used(!known)
  m <- matrix(w$m[id], nrow(id))
  function(q, side = c("lower", "upper"), ray = FALSE) {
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
    X <- m
    if (length(i)) {
      r <- search(hw, q, up, i)
      out[i] <- pmax(r$d, 0)
      X[i, seq_len(ncol(r$x))] <- r$x
    }
    if (!ray) return(out)
    value <- function(x, i) {
      y <- up*C[i, , drop = FALSE]*hw$exact(as.vector(x), as.vector(id[i, , drop = FALSE]))
      y[C[i, , drop = FALSE] == 0] <- 0
      rowSums(y)
    }
    list(d = out, along = function(t, i) {
      m <- m[i, , drop = FALSE]
      value(m + t*(X[i, , drop = FALSE] - m), i) - value(m, i)
    })
  }
}

## The rows searched apart by 'b' (a kind or a block), f(rows) = list(d, x) for each: joined, x with k columns
pm_search_parts <- function(b, k, f) {
  d <- numeric(length(b))
  x <- matrix(0, length(b), k)
  for (a in split(seq_along(b), b)) {
    r <- f(a)
    d[a] <- r$d
    x[a, seq_len(ncol(r$x))] <- r$x
  }
  list(d = d, x = x)
}

## ... of the pairs h(m_i) - h(m_j) of a means table; 'cov': the covariance of the two means on the working scale
pm_dist_pairs <- function(w, i, j, cov) {
  id <- cbind(i, j, deparse.level = 0)
  C <- matrix(c(1, -1), length(i), 2, byrow = TRUE)
  pm_limit_dist(w, id, C, function(hw, q, up, r) {
    turn <- pm_turns(hw, w, id[r, , drop = FALSE], q[r])
    pm_search_parts(turn, 2, function(a) {
      many <- turn[a[1]]
      a <- r[a]
      i1 <- id[a, , drop = FALSE]
      if (!many) return(pm_dist_two(hw, w, i1, cov[a], C[a, , drop = FALSE], q[a], up))
      use <- sort(unique(as.vector(i1)))
      at <- matrix(match(i1, use), length(a))
      V <- diag(w$s[use]^2, length(use))
      V[at] <- V[at[, 2:1, drop = FALSE]] <- cov[a]
      pm_dist_many(hw, w, i1, V, C[a, , drop = FALSE], q[a], up, at)
    })
  })
}

## ... of the contrasts C h(m); 'V': the covariance of the means on the working scale. Each contrast is searched in the
## space of the means it uses (so its limits do not depend on the other contrasts), those with as many means together.
pm_dist_contrasts <- function(w, V, C) {
  k <- rowSums(C != 0)
  two <- k == 2 & rowSums(C > 0) == 1
  # (the means of each row first, in their order)
  K <- max(k, 1)
  id <- matrix(t(apply(C == 0, 1, order)), nrow(C))[, seq_len(K), drop = FALSE]
  C <- matrix(C[cbind(rep(seq_len(nrow(C)), K), as.vector(id))], nrow(C))
  pm_limit_dist(w, id, C, function(hw, q, up, r) {
    pair <- two[r]
    if (any(pair)) pair[pair] <- !pm_turns(hw, w, id[r[pair], 1:2, drop = FALSE], q[r[pair]])
    pm_search_parts(2*k[r] + pair, K, function(a) {
      p <- pair[a[1]]
      a <- r[a]
      u <- seq_len(k[a[1]])
      i1 <- id[a, u, drop = FALSE]
      c1 <- C[a, u, drop = FALSE]
      if (!length(u)) list(d = 0, x = i1) else if (p) pm_dist_two(hw, w, i1, V[i1], c1, q[a], up) else
        pm_dist_many(hw, w, i1, V, c1, q[a], up)
    })
  })
}

## Does h turn within m -+ q s of one of the two means of a row (a user's 'trans', a Taylor bias adjustment)?
pm_turns <- function(hw, w, id, q) {
  one <- function(j) {
    x <- w$m[j] + outer(q*w$s[j], seq(-1, 1, length.out = 33))
    y <- matrix(hw$quick(as.vector(x), rep(j, 33)), length(j))
    d <- y[, -1, drop = FALSE] - y[, -33, drop = FALSE]
    d[!is.finite(d)] <- 0
    small <- 1e-7*rowSums(abs(d))                                   # (rounding on a flat part)
    rowSums(d > small) > 0 & rowSums(d < -small) > 0
  }
  one(id[, 1]) | one(id[, 2])
}

## Two means: the boundary of the region is x1 = m1 + q s1 cos(a), x2 = m2 + q s2 (r cos(a) + sqrt(1 - r^2) sin(a)): the
## whole circle of angles is scanned, so a flat part of h (a probability at 1) or a second local maximum cannot stop the
## search, and the best three places refined. (r = -+1: the angles cover the segment that the region then is.)
pm_dist_two <- function(hw, w, id, cov, C, q, up) {
  m <- cbind(w$m[id[, 1]], w$m[id[, 2]])
  s <- cbind(w$s[id[, 1]], w$s[id[, 2]])
  r <- cov/(s[, 1]*s[, 2])
  r <- ifelse(is.finite(r), pmin(pmax(r, -1), 1), 0)
  r2 <- sqrt(1 - r^2)
  x1 <- function(a, i) m[i, 1] + s[i, 1]*q[i]*cos(a)
  x2 <- function(a, i) m[i, 2] + s[i, 2]*q[i]*(r[i]*cos(a) + r2[i]*sin(a))
  gain <- function(h) function(a, i) {
    y <- up*(C[i, 1]*h(x1(a, i), id[i, 1]) + C[i, 2]*h(x2(a, i), id[i, 2]))
    ifelse(is.nan(y), -Inf, y)
  }
  # (a step of the scan at most about a quarter of a unit of the model scale: h can change within one unit)
  J <- 64*2^pmin(ceiling(pmax(log2(q*pmax(s[, 1], s[, 2])/2.5), 0)), 5)
  f <- gain(hw$quick)
  a <- numeric(length(q))
  for (n in unique(J)) {
    i <- which(J == n)
    a[i] <- pm_circle_max(function(a, k) f(a, i[k]), length(i), n)
  }
  i <- seq_along(q)
  list(d = gain(hw$exact)(a, i) - up*rowSums(C*matrix(hw$exact(as.vector(m), as.vector(id)), ncol = 2)),
       x = cbind(x1(a, i), x2(a, i), deparse.level = 0))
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

## Contrasts of several means (rows of C, their means 'id'): x = m + q s u, u = L z, |z| <= 1, L L' the correlation of
## the means (pm_region_root(); 'at': their places in 'V'). The starts are the best ways to share the "budget"
## |z|^2 = 1 among the means (pm_budget_starts(): exact, to a grid, for independent and for equally correlated means)
## and the gradient at the means; for other correlations also fixed directions and every axis. All go uphill by small
## angles, each staying near its own local maximum (a larger step can jump from the highest one to a lower one); the
## best few at least 10 degrees apart are followed to the end; then the circles through every axis are scanned for a
## higher point (a saddle, a flat part), and the climb goes on.
pm_dist_many <- function(hw, w, id, V, C, q, up, at = id) {
  n <- nrow(C)
  k <- ncol(C)
  part <- function(b) pm_search_parts(b, k, function(i)
    pm_dist_many(hw, w, id[i, , drop = FALSE], V, C[i, , drop = FALSE], q[i], up, at[i, , drop = FALSE]))
  size <- max(1, floor(1e4/k))
  if (n > size) return(part((seq_len(n) - 1) %/% size))             # (the memory of the starts)
  L <- pm_region_root(V, at)
  if (length(unique(L$other)) > 1) return(part(L$other))
  other <- L$other[1]
  # (finer angles where q s is above 40: an SE that large on a link scale, h goes from end to end between two angles)
  fine <- 2^pmin(pmax(ceiling(log2(q*do.call(pmax, as.data.frame(matrix(w$s[id], n)))/40)), 0), 3)
  if (length(unique(fine)) > 1) return(part(fine))
  J <- 16*fine[1]
  C <- up*C
  m <- matrix(w$m[id], n)
  s <- matrix(w$s[id], n)
  p <- L$p
  all <- seq_len(n)
  unit <- function(D) { a <- sqrt(rowSums(D^2)); D/ifelse(a > 0, a, 1) }
  # the part of the unit vectors D at right angles to those of Z, of length 1 (0 where D is along Z, not its rounding)
  perp <- function(D, Z) {
    D <- D - rowSums(D*Z)*Z
    unit(D*(rowSums(D^2) > 1e-14))
  }
  H <- function(x, i, h = hw$quick) matrix(h(as.vector(x), as.vector(id[i, , drop = FALSE])), length(i), k)
  X <- function(U, i) m[i, , drop = FALSE] + q[i]*s[i, , drop = FALSE]*U
  sumh <- function(U, i, h = hw$quick) {
    y <- rowSums(C[i, , drop = FALSE]*H(X(U, i), i, h))
    ifelse(is.nan(y), -Inf, y)
  }
  at0 <- matrix(0, n, k)
  y0 <- sumh(at0, all)
  valu <- function(U, i) sumh(U, i) - y0[i]                         # the increase from the means, at u and at z
  val <- function(Z, i) valu(L$u(Z, i), i)
  grad <- function(Z, i) {
    x <- X(L$u(Z, i), i)
    e <- 1e-5*(1 + abs(x))
    g <- C[i, , drop = FALSE]*(H(x + e, i) - H(x - e, i))/(2*e)*s[i, , drop = FALSE]
    g[!is.finite(g)] <- 0
    unit(L$z(g, i))
  }
  # the best point of the circle through z towards the direction D (rows i): list(Z, f)
  circle <- function(Z, D, i, J) {
    D <- perp(D, Z)
    uz <- L$u(Z, i)
    ud <- L$u(D, i)
    a <- pm_circle_max(function(a, r) valu(cos(a)*uz[r, , drop = FALSE] + sin(a)*ud[r, , drop = FALSE], i[r]),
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
        ci <- circle(Z[act[no], , drop = FALSE], G[no, , drop = FALSE], i[act[no]], J)
        G[no, ] <- ci$Z
        f1[no] <- ci$f
      }
      up1 <- f1 > f[act]
      big <- (f1 - f[act] > 1e-10*abs(f1)) %in% TRUE                # (not where both overflow)
      Z[act[up1], ] <- G[up1, ]
      f[act[up1]] <- f1[up1]
      act <- act[big]
      if (!length(act)) break
    }
    list(Z = Z, f = f)
  }
  axis <- function(j, i) if (j > p) unit(L$axis(j - p, i)) else matrix(seq_len(p) == j, length(i), p, byrow = TRUE) + 0
  centre <- cbind(matrix(0, n, p - 1), 1)
  start <- c(list(grad(centre, all), unit(L$z(C*s, all))),
             lapply(pm_budget_starts(hw$quick, id, C, m, q*s, L$l), function(u) L$inv(u, all)))
  start <- lapply(start, function(Z) {                              # (a point well inside the region: its last column)
    a <- rowSums(Z^2)
    unit(Z + centre*sqrt(pmax(1 - a, 0))*(a < 0.8))
  })
  if (other) {
    # (directions (C g) L, g the slopes of h at the highest point: a fixed sequence over three powers of ten, so that
    # any of the means can be the one on a flat part of h)
    dir <- lapply(1:32, function(j)
      unit(L$z(C*s*rep(10^(-3*((j*log(seq_len(k) + 1)) %% 1)), each = n), all)))
    if (k <= 16) dir <- c(dir, lapply(seq_len(p + k), axis, all))
    start <- c(start, dir, lapply(dir, `-`))
  }
  i <- rep(all, length(start))
  Z <- do.call(rbind, start)
  f <- val(Z, i)
  if (!other && length(start) > 12) {                               # (the best 12 of each row)
    keep <- order(i, -f)[rep(1:12, each = n) + length(start)*(all - 1)]
    i <- i[keep]
    Z <- Z[keep, , drop = FALSE]
    f <- f[keep]
  }
  a <- rep(0.3, length(i))
  D <- perp(grad(Z, i), Z)
  for (it in 1:15) {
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
  for (u in 1:6) {
    B <- Z[all + n*(max.col(f, "first") - 1), , drop = FALSE]
    S <- rbind(S, B)
    f[matrix(rowSums(Z*B[i, , drop = FALSE]), n) > 0.985] <- -Inf
  }
  r <- climb(S, rep(all, 6))
  best <- function(r) {
    b <- all + n*(max.col(matrix(r$f, n), "first") - 1)
    list(Z = r$Z[b, , drop = FALSE], f = r$f[b])
  }
  if (!other || k > 16) r <- best(r)
  i <- rep(all, length(r$f)/n)
  act <- seq_along(i)
  for (it in 1:10) {
    Z <- new <- r$Z[act, , drop = FALSE]
    fn <- r$f[act]
    uz <- L$u(Z, i[act])
    for (j in seq_len(p + k)) {
      D <- perp(axis(j, i[act]), Z)
      ud <- L$u(D, i[act])
      for (a in 2*pi*seq_len(J - 1)/J) {
        y <- valu(cos(a)*uz + sin(a)*ud, i[act])
        b <- which(y > fn)
        new[b, ] <- cos(a)*Z[b, , drop = FALSE] + sin(a)*D[b, , drop = FALSE]
        fn[b] <- y[b]
      }
    }
    b <- which(fn > r$f[act] + 1e-8*abs(fn))
    act <- act[b]
    if (!length(act)) break
    r1 <- climb(unit(new[b, , drop = FALSE]), i[act])
    r$Z[act, ] <- r1$Z
    r$f[act] <- r1$f
  }
  U <- L$u(best(r)$Z, all)
  list(d = sumh(U, all, hw$exact) - sumh(at0, all, hw$exact), x = X(U, all))
}

## L with L L' = R, the correlation of the means of each row of 'id' (eigenvectors; zero eigenvalues left out: means of
## an additive model), and one more column of zeros, so that the points |z| = 1 are those of the whole region. For the
## rows i: u(Z, i) = L z, z(G, i) = L' g, inv(U, i) = the z nearest to u, axis(j, i) = row j of L; 'p': the columns.
## 'l': one common factor, R = diag(1 - l^2) + l l', and 'other': R is not of that form (to 0.02).
pm_region_root <- function(V, id) {
  k <- ncol(id)
  root <- function(j) {
    R <- V[j, j, drop = FALSE]
    d <- sqrt(diag(R))
    R <- R/tcrossprod(ifelse(d > 0, d, 1))
    R <- (R + t(R))/2
    lead <- function(e) pmin(abs(e$vectors[, 1])*sqrt(max(e$values[1], 0)), 1)*sign(e$vectors[, 1])
    e <- eigen(R, symmetric = TRUE)
    pos <- e$values > 1e-12*max(e$values, 1e-300)
    off <- row(R) != col(R)
    l <- if (max(0, abs(R[off])) > 1e-6) lead(e) else numeric(k)
    if (any(l != 0)) for (it in 1:20) {
      l0 <- l
      diag(R) <- l^2
      l <- lead(eigen(R, symmetric = TRUE))
      if (max(abs(abs(l) - abs(l0))) < 1e-3) break
    }
    list(L = e$vectors[, pos, drop = FALSE]*rep(sqrt(e$values[pos]), each = k), ev = e$values[pos], l = l,
         other = max(0, abs(R - tcrossprod(l))[off]) > 0.02)
  }
  key <- do.call(paste, as.data.frame(id))
  r <- lapply(which(!duplicated(key)), function(i) root(id[i, ]))
  key <- match(key, unique(key))
  p <- max(vapply(r, function(x) ncol(x$L), 0L)) + 1L
  zero <- function(x) numeric(p - ncol(x$L))
  ev <- do.call(rbind, lapply(r, function(x) c(1/x$ev, zero(x))))[key, , drop = FALSE]
  L <- lapply(r, function(x) cbind(x$L, matrix(0, k, length(zero(x)))))
  if (length(L) == 1) {                                             # (the same means in every row)
    L <- L[[1]]
    u <- function(Z, i) tcrossprod(Z, L)
    z <- function(G, i) G %*% L
    axis <- function(j, i) L[rep(j, length(i)), , drop = FALSE]
  } else {
    A <- aperm(array(unlist(L), c(k, p, length(L))), c(3, 1, 2))[key, , , drop = FALSE]
    n <- length(key)
    by_row <- function(B, l, i) {
      matrix(vapply(l, function(l) rowSums(B*l[i, , drop = FALSE]), numeric(length(i))), length(i), length(l))
    }
    A1 <- lapply(seq_len(k), function(j) matrix(A[, j, ], n))
    A2 <- lapply(seq_len(p), function(j) matrix(A[, , j], n))
    u <- function(Z, i) by_row(Z, A1, i)
    z <- function(G, i) by_row(G, A2, i)
    axis <- function(j, i) A1[[j]][i, , drop = FALSE]
  }
  list(p = p, u = u, z = z, inv = function(U, i) z(U, i)*ev[i, , drop = FALSE], axis = axis,
       l = do.call(rbind, lapply(r, `[[`, "l"))[key, , drop = FALSE], other = vapply(r, `[[`, NA, "other")[key])
}

## The best u = sqrt(1 - l^2) e + l b with |e|^2 + b^2 <= 1 (means with one common factor b; l = 0: independent) for
## sum_j C_j h(m_j + qs_j u_j): given b, each mean has its own e_j, and the best way to share the budget 1 - b^2 among
## them is found one mean after the other (dynamic programming, the budget in cells of 1/32), whatever the shape of h.
## A list of n x k matrices, one per value of b and budget (a little more or less than 1: the rounding to cells).
pm_budget_starts <- function(h, id, C, m, qs, l) {
  n <- nrow(C)
  k <- ncol(C)
  b <- if (max(abs(l)) > 1e-3) (-3:3)/4 else 0
  nb <- length(b)
  N <- n*nb
  i <- rep(seq_len(n), nb)
  b <- rep(b, each = n)
  e <- sqrt(0:35/32)                                                # the e_j that take 0, 1, 2, ... cells
  M <- length(e)
  l1 <- sqrt(pmax(1 - l^2, 0))
  best <- matrix(0, N, M)                                           # of the means so far, by the budget they may use
  cells <- sgn <- array(1L, c(N, M, k))
  for (j in seq_len(k)) {
    y <- function(e) {
      x <- m[i, j] + qs[i, j]*(l[i, j]*b + outer(l1[i, j], e))
      y <- C[i, j]*h(as.vector(x), rep(id[i, j], M))
      matrix(ifelse(is.nan(y), -Inf, pmin(y, 1e300)), N)
    }
    y1 <- y(e)
    y2 <- y(-e)
    sgn[, , j] <- ifelse(y2 > y1, -1L, 1L)
    y1 <- pmax(y1, y2)
    new <- matrix(-Inf, N, M)
    cell <- matrix(1L, N, M)
    for (a in seq_len(M)) {
      z <- best[, seq_len(M - a + 1), drop = FALSE] + y1[, a]
      up <- which(z > new[, a:M])
      new[up + N*(a - 1)] <- z[up]
      cell[up + N*(a - 1)] <- a
    }
    best <- new
    cells[, , j] <- cell
  }
  rows <- seq_len(N)
  U <- lapply(c(1, 1.05, 1.1, 0.93), function(size) {
    left <- pmin(round(32*(1 - b^2)*size), M - 1) + 1
    u <- matrix(0, N, k)
    for (j in k:1) {
      a <- cells[cbind(rows, left, j)]
      u[, j] <- l[i, j]*b + l1[i, j]*sgn[cbind(rows, a, j)]*e[a]
      left <- left - a + 1
    }
    lapply(split(rows, rep(seq_len(nb), each = n)), function(r) u[r, , drop = FALSE])
  })
  unlist(U, recursive = FALSE, use.names = FALSE)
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

## The critical value q with dist(q, side) = gap > 0 (dist does not decrease in q); Inf where no q reaches the gap, 0
## for gap <= 0. The point found at q gives the increase along the ray from the means through it, never more than
## dist: where the ray reaches the gap is an upper bound of q, and the next q to search; near the solution the point
## hardly moves, so a few searches are enough (as Newton's method). Without such a place q goes up 8 times, or
## half-way to a pole.
pm_dist_solve <- function(dist, gap, side) {
  n <- length(gap)
  out <- ifelse(is.na(gap), NA_real_, ifelse(gap == Inf, Inf, 0))
  act <- which(is.finite(gap) & gap > 0)
  q <- rep(1, n)
  lo <- rep(0, n)                                                   # (dist < gap there)
  hi <- rep(Inf, n)                                                 # (the interval holds the pole there)
  reached <- rep(FALSE, n)                                          # (a ray reached the gap at q: dist >= gap)
  for (it in 1:100) {
    if (!length(act)) break
    r <- dist(replace(rep(NA_real_, n), act, q[act]), side, ray = TRUE)
    d <- r$d[act]
    out[act] <- ifelse(is.na(d), NA_real_, q[act])
    pole <- act[d %in% Inf]
    hi[pole] <- q[pole]
    a <- act[is.finite(d)]
    up <- r$d[a] >= gap[a]
    t <- rep(NA_real_, length(a))
    t[up] <- pm_root(function(t, i) r$along(t, a[up][i]) - gap[a[up][i]], sum(up))
    # (below the gap at a q that a ray had reached: the search's rounding, q is the solution)
    low <- which(!up & !reached[a])
    lo[a[low]] <- q[a[low]]
    left <- low
    for (e in c(2, 4, 8)) {
      left <- left[q[a[left]]*e < hi[a[left]]]
      if (!length(left)) break
      g <- r$along(rep(e, length(left)), a[left])
      b <- left[!is.na(g) & g >= gap[a[left]]]
      if (length(b)) t[b] <- e*pm_root(function(t, i) r$along(e*t, a[b][i]) - gap[a[b][i]], length(b))
      left <- setdiff(left, b)
    }
    to <- which(!is.na(t))
    out[a[to]] <- q[a[to]] <- q[a[to]]*t[to]
    reached[a[to]] <- TRUE
    far <- c(pole, a[low[is.na(t[low])]])                           # (no ray to follow)
    reached[far] <- FALSE
    q[far] <- ifelse(is.finite(hi[far]), (lo[far] + hi[far])/2, 8*q[far])
    none <- far[lo[far] >= 2^20]
    out[none] <- Inf
    shut <- far[is.finite(hi[far]) & hi[far] - lo[far] <= 1e-10*(1 + hi[far])]
    out[shut] <- hi[shut]
    act <- sort(c(setdiff(far, c(none, shut)), a[to[abs(t[to] - 1) > 1e-8]]))
  }
  out
}

## The t in (0, 1] with f(t, i) = 0 for each of n rows, f < 0 at 0 and f >= 0 at 1: false position (Illinois: the end
## that stays put is halved), every eighth step a bisection.
pm_root <- function(f, n) {
  rows <- seq_len(n)
  lo <- rep(0, n)
  hi <- out <- rep(1, n)
  if (!n) return(out)
  flo <- f(lo, rows)
  fhi <- f(hi, rows)
  size <- abs(flo)
  last <- rep(0, n)
  act <- rows[fhi > 1e-13*size]
  for (i in 1:100) {
    if (!length(act)) break
    x <- ifelse(is.infinite(fhi) | i %% 8 == 0, (lo + hi)/2, (lo*fhi - hi*flo)/(fhi - flo))[act]
    y <- f(x, act)
    out[act] <- x
    neg <- is.na(y) | y < 0
    a <- act[neg]
    b <- act[!neg]
    fhi[a] <- ifelse(last[a] == -1, fhi[a]/2, fhi[a])
    flo[b] <- ifelse(last[b] == 1, flo[b]/2, flo[b])
    lo[a] <- x[neg]
    flo[a] <- y[neg]
    hi[b] <- x[!neg]
    fhi[b] <- y[!neg]
    last[a] <- -1
    last[b] <- 1
    act <- act[!(abs(y) <= 1e-13*size[act] | (hi - lo)[act] <= 1e-14)]
  }
  out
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
## pm_dist_contrasts(); NULL: estimate +- q SE. Where the gradient is 0 (h flat at the means, or the parts of the
## means cancel: an interaction contrast of an additive model with equal means) or nearly 0, its df are of a direction
## that hardly matters (or are rounding noise): the limits come from the other directions of the region. Where the
## gradient gives less than a tenth of the width of the 95% limits, the df are the smallest of the row's own on the
## model scale, its means' and their differences' ('low_df', a function of the rows; 'parts': the sum of |c_i| SE_i).
pm_response_diff_cols <- function(tab, est, D, Vb, bad, df = NULL, level = 0.05, adj = "none", fams = NULL,
                                  dist = NULL, eqm = NULL, parts = NULL, low_df = NULL) {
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
  lim <- pm_response_lim(est, se, dist)
  both <- function(q) list(lim(q, "lower"), lim(q, "upper"))
  crit <- stats::qt(1 - level/2, d)
  ci <- both(crit)
  if (is.function(df) && !is.null(dist) && any(is.finite(d) | is.nan(d))) {
    q <- stats::qt(0.975, d)
    wide <- if (level == 0.05) ci else both(q)
    flat <- which(parts > 0 & (se <= 1e-8*parts | q*se < 0.05*(wide[[2]] - wide[[1]])))
    if (length(flat)) {
      d[flat] <- pmin(low_df(flat), tab$df[flat], na.rm = TRUE)
      crit[flat] <- stats::qt(1 - level/2, d[flat])
      new <- both(replace(rep(NA_real_, length(d)), flat, crit[flat]))
      for (j in 1:2) ci[[j]][flat] <- new[[j]][flat]
    }
  }
  if (!all(is.na(d) | is.na(est)) && !isTRUE(all.equal(d, tab$df))) tab$response.df <- d
  if (!is.null(eqm)) tab$p.equiv <- pm_response_tost(est, se, d, eqm, dist)
  tab$response.conf.low <- ci[[1]]
  tab$response.conf.high <- ci[[2]]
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
