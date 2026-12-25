# Shared by test-dwreml.R, test-dwreml-varcomp.R, test-dwreml-ranef.R and test-dwreml-r2.R.

dw_fit <- function(...) {                             # tight convergence, so that references agree to 1e-4 or better
  opt <- getExportedValue("dwreml", "dwreml.options")
  op <- opt()
  on.exit(utils::capture.output(do.call(opt, op[c("trace", "maxit", "ll.tol", "vp.tol", "mumps")])))
  utils::capture.output(opt(trace = FALSE, maxit = 300, ll.tol = 1e-12, vp.tol = 1e-9, icntl4 = 0))
  cl <- sys.call()                                    # (the call as written: a fit keeps the names of its data)
  cl[[1]] <- getExportedValue("dwreml", "dwreml")
  out <- NULL
  utils::capture.output(out <- suppressWarnings(eval(cl, parent.frame())))
  out
}
dw_na <- function(x = "fail") getExportedValue("dwreml", "na.method")(y = "include", x = x)
dw_oats <- function() {
  d <- as.data.frame(nlme::Oats)
  data.frame(Block = factor(as.character(d$Block)), Variety = factor(as.character(d$Variety)), nitro = d$nitro,
             N = factor(d$nitro), y = d$yield)
}
dw_lmer <- function(f, d) {
  ctl <- lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-9))
  suppressMessages(do.call(lme4::lmer, list(f, d, control = ctl)))              # (the data in the call: found again)
}
## the numbers of two results of the same call: estimates, SEs, df, p-values, n
dw_same <- function(a, b, tolerance = 1e-4) {
  a <- as.data.frame(tidy(a))
  b <- as.data.frame(tidy(b))
  expect_equal(nrow(a), nrow(b))
  k <- intersect(c("estimate", "std.error", "df", "statistic", "p.value", "n", "conf.low", "conf.high"),
                 intersect(names(a), names(b)))
  expect_true(length(k) >= 2)
  for (v in k) expect_equal(a[[v]], b[[v]], tolerance = tolerance, label = v)
}
## By hand: SEs and df of the rows of L with first-order Kenward-Roger (Kenward and Roger 1997 without the
## second-derivative term; one-row df = 2 v^2 / (g' W g)), W the inverse of the observed REML information of theta.
dw_hand <- function(Sigma, theta, X, y, L) {
  reml <- function(t) {
    S <- Sigma(t)
    XS <- solve(S, X)
    r <- y - X %*% solve(crossprod(X, XS), crossprod(XS, y))
    -0.5 * (determinant(S)$modulus + determinant(crossprod(X, XS))$modulus + sum(r * solve(S, r)))
  }
  expect_lt(max(abs(numDeriv::grad(reml, theta) * pmax(abs(theta), 0.1))), 1e-3)          # (theta is at the maximum)
  W <- solve(-numDeriv::hessian(reml, theta))
  S0 <- Sigma(theta)
  U <- solve(S0, X)
  Phi <- solve(crossprod(X, U))
  dS <- lapply(seq_along(theta), function(i) {
    matrix(numDeriv::jacobian(function(z) as.vector(Sigma(replace(theta, i, z))), theta[i]), nrow(S0))
  })
  P <- lapply(dS, function(D) -t(U) %*% D %*% U)
  M <- 0 * Phi
  for (i in seq_along(theta)) for (j in seq_along(theta)) {
    M <- M + W[i, j] * (t(U) %*% dS[[i]] %*% solve(S0, dS[[j]] %*% U) - P[[i]] %*% Phi %*% P[[j]])
  }
  PhiA <- Phi + 2 * Phi %*% M %*% Phi
  v <- diag(L %*% Phi %*% t(L))
  g <- vapply(P, function(p) diag(L %*% Phi %*% p %*% Phi %*% t(L)), v)
  list(estimate = drop(L %*% Phi %*% crossprod(U, y)), se = sqrt(diag(L %*% PhiA %*% t(L))), se0 = sqrt(v),
       df = 2 * v^2/diag(g %*% W %*% t(g)), W = W)
}
dw_ar <- function(r, n) r^abs(outer(seq_len(n), seq_len(n), "-"))

## Designs by hand (indicators of a factor's levels; of the combinations of two factors) and simulated data
re_dummy <- function(f, lev = levels(f)) outer(as.character(f), lev, "==") * 1
re_cross <- function(A, B) {
  t(vapply(seq_len(nrow(A)), function(i) kronecker(A[i, ], B[i, ]), numeric(ncol(A) * ncol(B))))
}
re_sites <- function() {                              # 4 sites x 30 genotypes x 3 replicates
  set.seed(12)                                        # (a seed whose us() fit converges in dwreml)
  d <- expand.grid(Rep = factor(1:3), Geno = factor(paste0("g_", 1:30)), Site = factor(paste0("S", 1:4)))
  G <- tcrossprod(c(2, 1.5, 1, 2.5)) + diag(c(1, 0.5, 1.5, 1))
  u <- t(chol(G)) %*% matrix(rnorm(120), 4)
  d$y <- as.integer(d$Site) + u[cbind(as.integer(d$Site), as.integer(d$Geno))] + rnorm(360, 0, 2)
  d$x <- as.integer(d$Rep) - 2
  d
}
re_K <- function(geno) {                              # a relationship matrix: 5 lines without data, in another order
  set.seed(2)
  A <- matrix(rnorm(35 * 60), 35)
  K <- cov2cor(tcrossprod(A) + diag(35) * 5)
  dimnames(K) <- rep(list(sample(c(levels(geno), paste0("new", 1:5)))), 2)
  K
}

# A stored run (dev/dwreml-probe/make-stored-run.R): the fit and dwreml's answers to each evaluation, so the arithmetic
# (Omega from the coefficient matrix, GLS, observed information, Kenward-Roger, Satterthwaite) is tested without dwreml.
dw_replay <- function(r, frame = parent.frame()) {
  eval_stored <- function(m, type = c("C", "score"), row_term = NULL, fixed = NULL, start = FALSE) {
    what <- paste(match.arg(type), !is.null(row_term), start)
    hit <- vapply(r$runs, function(z) z$what == what && max(abs(z$par - m$vparameters)) < 1e-9, NA)
    if (sum(hit) != 1) stop("not in the stored run: ", what)
    r$runs[[which(hit)]]$value
  }
  local_mocked_bindings(pm_dw_eval = eval_stored, pm_need = function(...) invisible(TRUE), .package = "predictmeans",
                        .env = frame)
}
