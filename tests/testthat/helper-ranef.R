# By hand, SEs and df that allow for the variance parameters: var = L C L' and t = L (beta, u) as functions of theta
# (dense matrices), their derivatives and the REML information by numDeriv; mse = var + 2 dt W dt',
# df = 2 mse^2/(dv W dv')
re_hand_mse <- function(theta, G, R, X, Z, y, L) {
  size <- theta
  point <- function(z) {
    Gt <- G(z * size)
    Rt <- R(z * size)
    Vi <- solve(Z %*% Gt %*% t(Z) + Rt)
    Phi <- solve(t(X) %*% Vi %*% X)
    b <- Phi %*% t(X) %*% Vi %*% y
    GZ <- Gt %*% t(Z) %*% Vi
    u <- GZ %*% (y - X %*% b)
    C12 <- -Phi %*% t(X) %*% t(GZ)
    C <- rbind(cbind(Phi, C12), cbind(t(C12), Gt - GZ %*% Z %*% Gt + GZ %*% X %*% Phi %*% t(X) %*% t(GZ)))
    c(L %*% rbind(b, u), rowSums((L %*% C) * L))
  }
  reml <- function(z) {
    V <- Z %*% G(z * size) %*% t(Z) + R(z * size)
    Vi <- solve(V)
    XVX <- t(X) %*% Vi %*% X
    r <- y - X %*% solve(XVX, t(X) %*% Vi %*% y)
    -(determinant(V)$modulus + determinant(XVX)$modulus + sum(r * (Vi %*% r)))/2
  }
  z <- rep(1, length(theta))
  W <- solve(-numDeriv::hessian(reml, z, method.args = list(r = 3)))
  J <- numDeriv::jacobian(point, z, method.args = list(r = 2))
  n <- seq_len(nrow(L))
  at <- point(z)
  mse <- at[-n] + 2 * rowSums((J[n, ] %*% W) * J[n, ])
  list(estimate = at[n], se = sqrt(mse), df = pmax(2 * mse^2/rowSums((J[-n, ] %*% W) * J[-n, ]), 1))
}

# A balanced one-way trial, y ~ 1 with random groups g, in closed form (Prasad and Rao): effects, SEs with the variances
# taken as known (known) and allowed for (se), df
re_one_way <- function(d) {
  a <- nlevels(d$g)
  n <- nrow(d)/a
  ms <- stats::anova(stats::lm(y ~ g, d))[["Mean Sq"]]
  B <- 1 - ms[2]/ms[1]
  dev <- as.vector(tapply(d$y, d$g, mean)) - mean(d$y)
  k <- (a - 1)/a
  s <- (ms[1] - ms[2])/n
  var <- s * (1 - B * k)
  mse <- var + 2 * dev^2 * (1 - B)^2 * (2/(a - 1) + 2/(a * (n - 1)))
  dl <- (1 - B * k)/n - s * k * ms[2]/ms[1]^2
  de <- -(1 - B * k)/n + s * k/ms[1]
  data.frame(estimate = B * dev, known = sqrt(var), se = sqrt(mse),
             df = 2 * mse^2/(dl^2 * 2 * ms[1]^2/(a - 1) + de^2 * 2 * ms[2]^2/(a * (n - 1))))
}
