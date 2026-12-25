# pm_fa() of dwreml fits (R/fa-dwreml.R, R/autoplot-fa.R). Reference: the summary computed by hand from the fitted
# parameters. With loadings L (sites x factors), specific variances Psi, relationships K and residual variance R, the
# effects by site have covariance G = (L L' + Psi) x K and the scores f covariance I x K; for any effects a = C u with
# u ~ N(0, G): a_hat = Cov(a, y) P y and Var(a_hat - a) = Var(a) - Cov(a, y) P Cov(a, y)'.

fa_sites <- function(p = 6, n = 25, seed = 3, reps = 2) {       # two factors, p sites x n genotypes x 2 replicates
  set.seed(seed)
  d <- expand.grid(Rep = factor(seq_len(reps)), Geno = factor(paste0("g", seq_len(n))),
                   Site = factor(paste0("S", seq_len(p))))
  L <- cbind(rep_len(c(2, 1.5, 1.8, 2.5, 1.2, 2.2), p), rep_len(c(1.2, -1, 0.8, -0.6, 1.4, -1.5), p))
  sd <- rep_len(c(0.8, 0.6, 1, 0.7, 0.9, 0.5), p)
  g <- matrix(rnorm(2 * n), n) %*% t(L) + matrix(rnorm(n * p), n) * rep(sd, each = n)
  d$y <- 30 + 3 * (as.integer(d$Site) + g[cbind(as.integer(d$Geno), as.integer(d$Site))] + rnorm(nrow(d)))
  d
}
# loadings, specific and residual variances from dwreml's parameters (x sigma^2 when it was estimated). Two factors are
# fitted with idv(units): with sigma^2 estimated dwreml 1.0.95 stops (average information matrix singular)
fa_pars <- function(m, k, p, specific = "[^!]+:(vm\\()?Geno.*!Site_") {
  s2 <- if (nrow(m$ai) > length(m$vparameters)) m$sigma2 else 1
  v <- m$vparameters
  psi <- v[grepl(specific, names(v)) & m$vparameters.type == "V"] * s2
  psi[toupper(m$vparameters.con[names(psi)]) == "B"] <- 0
  list(L = matrix(v[grepl("!rr[0-9]+$", names(v))], p, k) * sqrt(s2), psi = unname(psi),
       s2 = if (nrow(m$ai) > length(v)) s2 else v[[length(v)]])
}
fa_hand <- function(d, L, psi, s2, K = diag(nlevels(d$Geno))) {
  e <- d[!is.na(d$y), ]
  p <- nlevels(d$Site)
  n <- nrow(K)
  X <- re_dummy(e$Site)
  Zg <- re_dummy(e$Geno, if (is.null(rownames(K))) levels(d$Geno) else rownames(K))
  Z <- re_cross(re_dummy(e$Site), Zg)                                                       # (genotypes within sites)
  G <- kronecker(tcrossprod(L) + diag(psi, p), K)
  Vi <- solve(Z %*% G %*% t(Z) + s2 * diag(nrow(e)))
  P <- Vi - Vi %*% X %*% solve(t(X) %*% Vi %*% X, t(X) %*% Vi)
  blup <- function(C, V) list(u = drop(C %*% P %*% e$y), se = unname(sqrt(pmax(diag(V - C %*% P %*% t(C)), 0))))
  sv <- svd(L)
  R <- sv$u %*% diag(sv$d, ncol(L))
  sg <- sign(colSums(R))
  R <- R * rep(sg, each = p)
  op <- kronecker(t(R[, 1]), K) * mean(R[, 1])                                             # Cov(OP, u)
  f <- vapply(seq_len(ncol(R)), function(j) blup(kronecker(t(R[, j]), K) %*% t(Z), K)$u, numeric(n))
  list(R = R, total = blup(G %*% t(Z), G), op = blup(op %*% t(Z), K * mean(R[, 1])^2), scores = f,
       common = as.vector(f %*% t(R)), rmsd = sqrt(rowMeans((f[, -1, drop = FALSE] %*% t(R[, -1, drop = FALSE]))^2)))
}
fa_same <- function(a, h, psi, tolerance = 1e-6) {
  FA <- paste0("FA", seq_len(ncol(h$R)))
  expect_equal(unname(as.matrix(a$sites[FA])), h$R, tolerance = tolerance)
  expect_equal(a$sites$specific, psi, tolerance = tolerance)
  v <- rowSums(h$R^2) + psi
  expect_equal(unname(as.matrix(a$sites[paste0("percent.", FA)])), 100 * h$R^2/v, tolerance = tolerance)
  expect_equal(a$sites$percent, 100 * rowSums(h$R^2)/v, tolerance = tolerance)
  expect_equal(a$factors$percent, 100 * colSums(h$R^2)/sum(v), tolerance = tolerance)
  expect_equal(unname(a$covariance), tcrossprod(h$R) + diag(psi), tolerance = tolerance)
  expect_equal(unname(a$correlation), cov2cor(tcrossprod(h$R) + diag(psi)), tolerance = tolerance)
  expect_equal(unname(as.matrix(a$genotypes[FA])), h$scores, tolerance = tolerance)
  expect_equal(a$genotypes$estimate, h$op$u, tolerance = tolerance)
  expect_equal(a$genotypes$std.error, h$op$se, tolerance = tolerance)
  if (length(FA) > 1) expect_equal(a$genotypes$rmsd, h$rmsd, tolerance = tolerance)
  expect_equal(a$effects$estimate, h$total$u, tolerance = tolerance)
  expect_equal(a$effects$std.error, h$total$se, tolerance = tolerance)
  expect_equal(a$effects$common, h$common, tolerance = tolerance)
}

test_that("pm_fa() equals the hand calculation: two factors, missing plots, genotypes absent at a site", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- fa_sites()
  d$y[c(5, 77)] <- NA
  d$y[d$Geno %in% c("g3", "g9") & d$Site == "S2"] <- NA
  m <- dw_fit(y ~ Site, random = ~ rr(Site, 2):Geno + diag(Site):Geno, residual = ~ idv(units), data = d,
              na.action = dw_na())
  a <- pm_fa(m)
  q <- fa_pars(m, 2, 6)
  fa_same(a, fa_hand(d, q$L, q$psi, q$s2), q$psi)
  # the loadings turned by any rotation give the same summary
  t <- 0.7
  o <- predictmeans:::pm_fa_rotate(q$L %*% matrix(c(cos(t), sin(t), -sin(t), cos(t)), 2))
  expect_equal(o$load, unname(as.matrix(a$sites[c("FA1", "FA2")])), tolerance = 1e-8)
  # the plots behind each effect
  expect_equal(a$effects$n, as.vector(table(d$Geno[!is.na(d$y)], d$Site[!is.na(d$y)])))
  expect_equal(a$genotypes$sites[match(c("g1", "g3", "g9"), a$genotypes$Geno)], c(6, 5, 5))
  # the rows of se_ranef(): the common part, and the total with the specific effects
  r <- split(as.data.frame(se_ranef(m)), se_ranef(m)$group)
  expect_equal(a$effects$common, r[["rr(Site, 2):Geno"]]$estimate)
  expect_equal(a$effects$estimate, r[[1]]$estimate + r[[2]]$estimate)
  expect_equal(paste(a$effects$Site, a$effects$Geno, sep = ":"), r[["rr(Site, 2):Geno"]]$level)
  # the covariance is that of varcomp()
  v <- varcomp(m, ci = FALSE)
  expect_equal(a$covariance["S3", "S1"], v["rr(Site, 2):Geno.S3.S1", "vcov"], tolerance = 1e-8)
  # predicted values: site means plus the effects
  b <- pm_fa(m, predict = TRUE, conf_level = 0.9)$effects
  pm <- predictmeans(m, "Site", adj = NULL)$means
  expect_equal(b$prediction, pm$estimate[match(b$Site, pm$Site)] + a$effects$estimate, tolerance = 1e-8)
  expect_equal(b$prediction.conf.high - b$prediction, qnorm(0.95) * b$prediction.std.error)
})

test_that("pm_fa(): the specific term in other forms, relationships, sites random", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- fa_sites()
  m <- dw_fit(y ~ Site, random = ~ rr(Site, 1):Geno + diag(Site):Geno, data = d)
  a <- pm_fa(m)
  q <- fa_pars(m, 1, 6)
  fa_same(a, fa_hand(d, q$L, q$psi, q$s2), q$psi)
  expect_true(all(is.na(a$genotypes$rmsd)))
  other <- list(dw_fit(y ~ Site, random = ~ Geno:diag(Site) + rr(Site, 1):Geno, data = d),
                dw_fit(y ~ Site, random = ~ rr(Site, 1):Geno + at(Site):Geno, data = d))
  for (o in other) {
    b <- pm_fa(o)
    expect_equal(b$sites, a$sites, tolerance = 1e-4)
    i <- match(paste(a$effects$Site, a$effects$Geno), paste(b$effects$Site, b$effects$Geno))
    expect_equal(b$effects[i, -(1:2)], a$effects[-(1:2)], tolerance = 1e-4, ignore_attr = TRUE)
    expect_length(b$settings$left_out, 0)
  }
  m <- dw_fit(y ~ Site, random = ~ rr(Site, 1):Geno + Site:Geno, residual = ~ idv(units), data = d)       # one variance
  q <- fa_pars(m, 1, 6, "^Site:Geno$")
  fa_same(pm_fa(m), fa_hand(d, q$L, rep(q$psi, 6), q$s2), rep(q$psi, 6))
  # related genotypes, five of them without data
  d <- fa_sites(n = 30)
  K <- re_K(d$Geno)
  assign("K", K, envir = globalenv())
  on.exit(rm("K", envir = globalenv()))
  m <- dw_fit(y ~ Site, random = ~ rr(Site, 1):vm(Geno, K) + diag(Site):vm(Geno, K),
              residual = ~ idv(units), data = d)
  a <- pm_fa(m)
  q <- fa_pars(m, 1, 6)
  i <- match(a$genotypes$Geno, rownames(K))
  fa_same(a, fa_hand(d, q$L, q$psi, q$s2, K[i, i]), q$psi)
  expect_equal(range(a$genotypes$sites), c(0, 6))
  # specific effects that are not related: another genetic effect, left out and named
  assign("K", K[levels(d$Geno), levels(d$Geno)], envir = globalenv())
  m <- dw_fit(y ~ Site, random = ~ rr(Site, 1):vm(Geno, K) + diag(Site):Geno, residual = ~ idv(units), data = d)
  a <- pm_fa(m)
  expect_identical(a$settings$left_out, "Site:Geno")
  expect_setequal(advice(a)$id, c("fa_no_specific", "fa_other_terms"))
})

test_that("pm_fa(): advice, print, tidy, plots and tables", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- fa_sites()
  m <- dw_fit(y ~ Site, random = ~ rr(Site, 2):Geno + diag(Site):Geno, residual = ~ idv(units), data = d)
  a <- pm_fa(m)
  expect_output(print(a, n = 3), "explained: FA1 [0-9.]+%, FA2 .*Genetic correlations.*the 3 highest.*too small \\(\\?pm_fa\\)")
  expect_identical(tidy(a), a$genotypes)
  expect_identical(tidy(a, "effects"), a$effects)
  co <- tidy(a, "correlation")
  expect_equal(nrow(co), 15)
  expect_equal(co$estimate[co$level1 == "S2" & co$level2 == "S5"], a$correlation["S5", "S2"])
  # the plots hold the numbers of the tables
  pve <- ggplot2::layer_data(ggplot2::autoplot(a, "pve"), 1)
  expect_equal(sort(as.vector(tapply(pve$xmax, pve$y, max))), sort(a$sites$percent))
  bi <- ggplot2::autoplot(a, "biplot", top = 4)
  expect_equal(nrow(ggplot2::layer_data(bi, 4)), 4)
  arrows <- ggplot2::layer_data(bi, 5)
  expect_equal(arrows$yend/arrows$xend, a$sites$FA2/a$sites$FA1)
  st <- ggplot2::autoplot(a, "stability")
  expect_equal(sort(ggplot2::layer_data(st, 4)$x), sort(utils::head(sort(a$genotypes$estimate, decreasing = TRUE), 10)))
  expect_equal(ggplot2::layer_data(ggplot2::autoplot(a, "performance", top = Inf), 3)$x,
               sort(a$genotypes$estimate, decreasing = TRUE))
  pdf(NULL)
  on.exit(grDevices::dev.off())
  for (w in c("biplot", "pve", "stability", "performance")) expect_invisible(plot(a, type = w))
  print(pm_figure(bi))
  expect_error(ggplot2::autoplot(a, factors = c(1, 3)), "two of the 2 factors")
  expect_error(ggplot2::autoplot(a, typr = "pve"), "did you mean 'type'")
  tab <- pm_publish(a)
  expect_equal(nrow(tab$rows), 25)
  expect_equal(tab$cells$value[tab$cells$col == "est"], sort(a$genotypes$estimate, decreasing = TRUE))
  expect_equal(sum(pm_publish(a, "correlation")$cells$value), sum(co$estimate))
  expect_equal(pm_publish(a, "sites")$cells$value[1:6], a$sites$FA1)
  expect_length(predictmeans:::pm_knit_tables(a), 3)
  # a site that ranks the genotypes in the opposite order
  o <- d
  o$y[o$Site == "S4"] <- 90 - o$y[o$Site == "S4"]
  b <- pm_fa(dw_fit(y ~ Site, random = ~ rr(Site, 1):Geno + diag(Site):Geno, residual = ~ idv(units), data = o))
  expect_match(advice(b)$text[advice(b)$id == "fa_mixed_signs"], "negative: S4")
  expect_match(ggplot2::autoplot(b, "performance")$labels$caption, "both signs")
  expect_error(ggplot2::autoplot(b, "stability"), "needs two or more factors")
  expect_identical(ggplot2::autoplot(b)$labels$x, "genetic variance explained (%)")
  expect_output(print(b), "Overall performance \\(estimate: OP, with prediction error SE and 95% limits\\), the")
  # other terms of the genotypes; no specific variances; which term
  b <- pm_fa(dw_fit(y ~ Site, random = ~ Geno + rr(Site, 1):Geno, residual = ~ idv(units), data = d))
  expect_setequal(intersect(advice(b)$id, c("fa_no_specific", "fa_other_terms")), c("fa_no_specific", "fa_other_terms"))
  expect_equal(b$sites$percent, rep(100, 6))
  expect_error(pm_fa(m, "rr(Site, 3):Geno"), "'term' must be an rr\\(\\) term of the fit: \"rr\\(Site, 2\\):Geno\"")
  expect_equal(pm_fa(m, "rr(Site,2):Geno"), a)
  expect_error(pm_fa(dw_fit(y ~ Site, random = ~ diag(Site):Geno, data = d)), "this dwreml fit has Site:Geno")
  expect_error(pm_fa(lm(y ~ Site, d)), "of a dwreml fit; not a fit of class 'lm'")
})

test_that("a stored dwreml run (two factors, missing plots) equals the hand calculation: pm_fa()", {
  r <- readRDS(test_path("_data", "dwreml-fa.rds"))
  dw_replay(r)
  d <- r$data
  a <- pm_fa(r$fit)
  q <- fa_pars(r$fit, 2, 5)
  expect_equal(sum(q$psi == 0), 2)
  fa_same(a, fa_hand(d, q$L, q$psi, q$s2), q$psi, tolerance = 1e-5)
  expect_identical(advice(a)$id, "fa_specific_zero")
  expect_equal(a$effects$n[a$effects$Geno == "g5"], as.vector(table(d$Site[d$Geno == "g5" & !is.na(d$y)])))
  expect_s3_class(ggplot2::autoplot(a), "ggplot")
})

test_that("labels of the plots do not overlap each other or the named points, and stay in the panel", {
  set.seed(4)
  x <- runif(12, 2, 98)
  y <- runif(12, 2, 68)
  w <- rep(c(7, 11), 6)
  p <- predictmeans:::pm_label_place(x, y, w, rep(3, 12), x, y, c(100, 70))
  i <- utils::combn(12, 2)
  apart <- abs(p$x[i[1, ]] - p$x[i[2, ]]) >= (w[i[1, ]] + w[i[2, ]])/2 | abs(p$y[i[1, ]] - p$y[i[2, ]]) >= 3
  expect_true(all(apart))
  expect_true(all(p$x - w/2 >= 0 & p$x + w/2 <= 100 & p$y >= 1.5 & p$y <= 68.5))
  on <- abs(outer(p$x, x, "-")) < w/2 & abs(outer(p$y, y, "-")) < 1.5
  expect_false(any(on))
})
