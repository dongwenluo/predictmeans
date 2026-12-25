# se_ranef() and heritability() of dwreml fits (R/ranef-dwreml.R, R/heritability-dwreml.R). References: lmer fits, a SAS
# PROC MIXED run (Std Err Pred), published heritabilities, nlme::lme() for a stored run, and for the structures lme4
# cannot fit a hand calculation from the fitted parameters: u_hat = G Z' P y, Var(u_hat - u) = G - G Z' P Z G.

re_hand <- function(X, Z, G, R, y) {
  Vi <- solve(Z %*% G %*% t(Z) + R)
  P <- Vi - Vi %*% X %*% solve(t(X) %*% Vi %*% X, t(X) %*% Vi)
  GZ <- G %*% t(Z)
  C <- G - GZ %*% P %*% t(GZ)
  list(u = drop(GZ %*% P %*% y), C = C, se = sqrt(pmax(diag(C), 0)),
       cond = sqrt(pmax(diag(G - GZ %*% Vi %*% t(GZ)), 0)))
}
re_same <- function(m, h, tolerance = 1e-6) {
  a <- se_ranef(m)
  expect_equal(a$estimate, h$u, tolerance = tolerance)
  expect_equal(a$std.error, h$se, tolerance = tolerance)
  expect_equal(se_ranef(m, type = "conditional")$std.error, h$cond, tolerance = tolerance)
  a
}
# the same rows of se_ranef() of a dwreml and an lmer fit ("Block:Variety" is "Variety:Block" there)
re_lmer <- function(m, l, tolerance = 1e-6, ...) {
  key <- function(r) {
    s <- lapply(strsplit(paste(r$group, r$level, sep = ":"), ":", fixed = TRUE), function(v) {
      k <- length(v)/2
      paste(sort(paste(v[seq_len(k)], v[-seq_len(k)])), collapse = " ")
    })
    paste(s, r$term)
  }
  a <- as.data.frame(se_ranef(m, ...))
  b <- as.data.frame(se_ranef(l, ...))
  i <- match(key(a), key(b))
  expect_false(anyNA(i) || nrow(a) != nrow(b))
  num <- names(a)[vapply(a, is.numeric, NA)]
  expect_equal(a[num], b[i, num], tolerance = tolerance, ignore_attr = TRUE)
}
re_vdiff <- function(C) mean(outer(diag(C), diag(C), "+")[lower.tri(C)] - 2 * C[lower.tri(C)])

test_that("se_ranef() of dwreml fits equals lmer: missing plots, empty cells, covariates, random slopes, predictions", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  o <- dw_oats()
  o$y[c(3, 17, 40)] <- NA
  seen <- droplevels(o[!is.na(o$y), ])
  for (f in list(y ~ Variety * N, y ~ Variety * nitro, y ~ nitro)) {
    m <- eval(bquote(dw_fit(.(f), random = ~ Block + Block:Variety, data = o, na.action = dw_na())))
    l <- dw_lmer(update(f, . ~ . + (1 | Block/Variety)), seen)
    re_lmer(m, l, predict = TRUE)
    re_lmer(m, l, predict = TRUE, type = "conditional")
  }
  e <- droplevels(o[!(o$Variety == "Victory" & o$N == "0.2"), ])                                 # an empty cell
  e <- e[!is.na(e$y), ]
  suppressWarnings(re_lmer(dw_fit(y ~ Variety * N, random = ~ Block/Variety, data = e),
                           dw_lmer(y ~ Variety * N + (1 | Block/Variety), e), predict = TRUE))
  h <- as.data.frame(nlme::Orthodont)
  h$Subject <- factor(as.character(h$Subject))
  h <- h[order(h$Subject, h$age), ]
  m <- dw_fit(distance ~ age, data = h,
              random = ~ str(~ Subject + Subject:age, ~ us(2, init = c(3, -0.1, 0.1)):id(27)))
  re_lmer(m, dw_lmer(distance ~ age + (age | Subject), h), predict = TRUE)
  expect_named(as.list(se_ranef(m)), "Subject")
  expect_equal(dim(as.list(se_ranef(m))$Subject), c(27L, 2L))
  expect_output(print(se_ranef(m)[1:2, ]), "F01")                                                  # (a subset prints)
})

test_that("se_ranef() of a dwreml fit equals SAS PROC MIXED Std Err Pred (dev/sas/se-ranef.sas)", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  o <- dw_oats()
  o <- o[!((o$Block == "I" & o$Variety == "Marvellous") | (o$Block == "III" & o$Variety == "Victory" & o$N == "0.4") |
             (o$Block == "V" & o$Variety == "Golden Rain" & o$N == "0") |
             (o$Block == "VI" & o$Variety == "Victory" & o$N == "0.6")), ]
  a <- as.data.frame(se_ranef(dw_fit(y ~ N * Variety, random = ~ Block + Variety:Block, data = droplevels(o))))
  a$level <- sub("Golden Rain", "GoldenRain", a$level)
  s <- readRDS(test_path("_data", "se-ranef-sas.rds"))
  i <- match(paste(s$group, s$level), paste(a$group, a$level))
  expect_false(anyNA(i))
  expect_equal(a$std.error[i], s$se, tolerance = 2e-4)
  expect_equal(a$estimate[i], s$est, tolerance = 2e-4)
})

test_that("se_ranef() of complex dwreml structures equals the hand calculation", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- re_sites()
  X <- model.matrix(~ Site, d)
  S <- re_dummy(d$Site)
  G <- re_dummy(d$Geno)
  I <- diag(nrow(d))
  # an unstructured genotype covariance over sites; its Cholesky form gives the same effects
  m <- dw_fit(y ~ Site, random = ~ us(Site):Geno, data = d)
  U <- diag(4)
  U[upper.tri(U, TRUE)] <- m$vparameters
  U <- (U + t(U) - diag(diag(U))) * m$sigma2
  a <- re_same(m, re_hand(X, re_cross(S, G), kronecker(U, diag(30)), I * m$sigma2, d$y))
  expect_identical(a$level[c(1, 31)], c("S1:g_1", "S2:g_1"))
  b <- se_ranef(dw_fit(y ~ Site, random = ~ chol(Site):Geno, data = d))
  expect_equal(b$std.error, a$std.error, tolerance = 1e-5)
  pred <- se_ranef(m, predict = TRUE)                                                         # (site mean + effect)
  fixed <- predictmeans(m, "Site", adj = "none", vcov_adjust = FALSE)$means
  expect_equal(pred$prediction - pred$estimate, rep(fixed$estimate, each = 30), tolerance = 1e-8)
  # factor analytic, missing plots: dwreml's 30 scores are shown as the 120 effects they imply
  e <- transform(d, y = replace(y, c(5, 90, 200, 201), NA))
  seen <- !is.na(e$y)
  m <- dw_fit(y ~ Site, random = ~ rr(Site, 1):Geno + diag(Site):Geno, data = e, na.action = dw_na())
  L <- m$vparameters[1:4]
  psi <- ifelse(m$vparameters.con[5:8] == "B", 0, m$vparameters[5:8])
  both <- as.matrix(Matrix::bdiag(kronecker(tcrossprod(L), diag(30)), kronecker(diag(psi), diag(30)))) * m$sigma2
  re_same(m, re_hand(X[seen, ], cbind(re_cross(S, G), re_cross(S, G))[seen, ], both, I[seen, seen] * m$sigma2,
                     e$y[seen]), tolerance = 1e-5)
  # the fit's own effects one step behind: no stop for those of a variance at 0, a stop for the others
  off <- startsWith(rownames(m$coefficients$random), paste0("Site_S", which(psi == 0)[1], ":"))
  expect_identical(sum(off), 30L)
  late <- m
  late$coefficients$random[off, 1] <- late$coefficients$random[off, 1] + 0.01
  expect_equal(se_ranef(late)$estimate, se_ranef(m)$estimate)
  late <- m
  late$coefficients$random[!off, 1] <- late$coefficients$random[!off, 1] + 1
  expect_error(se_ranef(late), "continue the fit")
  # a relationship matrix with lines that have no data; a variance at 0
  K <- re_K(d$Geno)
  assign("K", K, globalenv())
  on.exit(rm("K", envir = globalenv()))
  m <- dw_fit(y ~ Site, random = ~ vm(Geno, K) + Site:Rep, data = d)
  v <- ifelse(m$vparameters.con == "B", 0, m$vparameters) * m$sigma2
  a <- re_same(m, re_hand(X, cbind(re_dummy(d$Geno, rownames(K)), re_cross(S, re_dummy(d$Rep))),
                          as.matrix(Matrix::bdiag(v[1] * K, v[2] * diag(12))), I * m$sigma2, d$y), tolerance = 1e-5)
  expect_identical(a$level[1:35], rownames(K))
  expect_identical(unname(v[2]), 0)
  expect_true(all(a$estimate[36:47] == 0 & a$std.error[36:47] == 0))
  expect_true("variance_at_zero" %in% advice(a)$id)
  expect_false(any(grepl("test = TRUE", advice(a)$text)))                              # (varcomp(test = TRUE) refits)
  # heritability with the relationship matrix: G = v K of the 30 lines with data
  use <- match(levels(d$Geno), rownames(K))
  C <- re_hand(X, re_dummy(d$Geno, rownames(K)), v[[1]] * K, I * m$sigma2, d$y)$C[use, use]
  G <- v[[1]] * K[use, use]
  blue <- re_vdiff(m$sigma2/12 * diag(30))
  ev <- Re(eigen(diag(30) - solve(G, C))$values)
  expect_message(h <- heritability(m, "Geno", method = "all", nsim = 200, seed = 1), "Left out: the \"standard\" form")
  expect_equal(h$estimate[-5], c(1 - re_vdiff(C)/re_vdiff(G), re_vdiff(G)/(re_vdiff(G) + blue), mean(ev[ev > 1e-8]),
                                 mean(1 - diag(C)/diag(G))), tolerance = 1e-6)
  tb <- pm_publish(h)
  expect_identical(tb$cells$value[tb$cells$col == "est"], h$estimate)
  expect_match(tb$notes$text[tb$notes$kind == "variances"], "half the mean variance of a difference of two genotypes")
  expect_equal(heritability(m, "vm(Geno,K)")$estimate, h$estimate[1], tolerance = 1e-12)
  expect_output(print(h), "half the mean variance of a difference")
  expect_error(heritability(m, "Geno", method = "family", relationship = 0.5), "related")
})

test_that("dwreml field trials, AR(1) x AR(1) with missing plots: random varieties equal the hand calculation", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  set.seed(4)
  d <- expand.grid(Col = factor(1:8), Row = factor(1:12))
  d$trt <- factor(sample(rep(1:24, 4)))
  d$blk <- factor(ceiling(as.integer(d$Row)/3))
  d$y <- 10 + rnorm(24)[d$trt] * 1.5 + 2 * as.vector(t(chol(kronecker(dw_ar(0.7, 12), dw_ar(0.4, 8)))) %*% rnorm(96))
  d$y[c(5, 30, 31, 77)] <- NA
  i <- !is.na(d$y)
  m <- dw_fit(y ~ 1, random = ~ trt + blk, residual = ~ ar1(Row):ar1(Col), data = d, na.action = dw_na())
  r <- unname(m$vparameters)
  s2 <- m$sigma2
  R <- (kronecker(dw_ar(r[3], 12), dw_ar(r[4], 8)) * s2)[i, i]
  one <- matrix(1, sum(i), 1)
  trt <- re_dummy(d$trt)[i, ]
  blk <- re_dummy(d$blk)[i, ]
  h <- re_hand(one, cbind(trt, blk), diag(rep(r[1:2], c(24, 4))) * s2, R, d$y[i])
  re_same(m, h)
  # heritability: Cullis from the prediction errors, Piepho from the BLUEs by generalised least squares
  a <- heritability(m, "trt", method = c("cullis"))
  s2g <- r[1] * s2
  expect_equal(a$estimate, 1 - re_vdiff(h$C[1:24, 1:24])/(2 * s2g), tolerance = 1e-8)
  blue <- solve(t(trt) %*% solve(r[2] * s2 * tcrossprod(blk) + R, trt))
  expect_equal(heritability(m, "trt", method = "piepho")$estimate, s2g/(s2g + re_vdiff(blue)/2), tolerance = 1e-8)
  expect_error(heritability(m, "trt", method = "standard"), "residuals are correlated")
  # a random AR(1) term
  d$y <- 10 + 2 * as.vector(t(chol(kronecker(diag(12), dw_ar(0.7, 8)))) %*% rnorm(96)) + rnorm(96)
  m <- dw_fit(y ~ 1, random = ~ Row:ar1v(Col), data = d)
  g <- m$vparameters
  h <- re_hand(matrix(1, 96, 1), re_cross(re_dummy(d$Row), re_dummy(d$Col)),
               kronecker(diag(12), dw_ar(g[[1]], 8)) * g[[2]] * m$sigma2, diag(96) * m$sigma2, d$y)
  re_same(m, h)
})

test_that("dwreml terms: names of levels and components, the fit's own effects, clear stops", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  d <- re_sites()
  own <- function(m, group, level, term) {
    a <- se_ranef(m, predict = TRUE)
    first <- !duplicated(paste(a$group, a$term))
    expect_identical(a$group[first], group)
    expect_identical(a$level[first], level)
    expect_identical(a$term[first], term)
    expect_identical(is.na(a$prediction[first]), term != "(Intercept)")
    free <- a$std.error > 0
    expect_equal(a$estimate[free], m$coefficients$random[free, 1], tolerance = 1e-4, ignore_attr = TRUE)
    expect_equal(a$std.error[free], sqrt(m$vcoeff$random[free, 1] * m$sigma2), tolerance = 1e-4, ignore_attr = TRUE)
  }
  own(dw_fit(y ~ Site, random = ~ at(Site, "S1"):Geno + at(Site, "S2"):Rep, data = d),
      c("at(Site, S1):Geno", "at(Site, S2):Rep"), c("g_1", "1"), rep("(Intercept)", 2))
  own(dw_fit(y ~ Site, random = ~ Geno + x:Geno, data = d), c("Geno", "x:Geno"), c("g_1", "g_1"), c("(Intercept)", "x"))
  d$z <- d$y + rnorm(30)[d$Geno] * d$x * 1.5
  own(dw_fit(z ~ Site, random = ~ pol(x, 1):Geno, data = d), rep("pol(x, 1):Geno", 2), c("g_1", "g_1"),
      c("pol(x, 1)_0", "pol(x, 1)_1"))
  # (at(Site, S1): the mean of that site)
  a <- se_ranef(dw_fit(y ~ Site, random = ~ at(Site, "S1"):Geno, data = d), predict = TRUE)
  expect_equal(a$prediction - a$estimate, rep(mean(d$y[d$Site == "S1"]), 30), tolerance = 1e-8)
  m <- dw_fit(y ~ Site, random = ~ us(Site):Geno, data = d)
  expect_error(heritability(m, "Geno"), "alone with one variance")
  expect_error(se_ranef(m, "Geno"), "must be one of")
  m <- dw_fit(y ~ Site, data = d)
  expect_error(se_ranef(m), "has none")
  expect_error(heritability(m, "Geno"), "no random effects")
  m <- dw_fit(y ~ Site, random = ~ Geno, residual = ~ dsum(~ id(units) | Site), data = d)      # a variance per site
  expect_message(h <- heritability(m, "Geno", method = "all", nsim = 200, seed = 1), "several variances")
  expect_equal(attr(h, "components")$s2e, mean(m$vparameters[-1]), tolerance = 1e-10)
  expect_error(heritability(m, "Geno", nboot = 9), "'nboot' refits")
  expect_error(heritability(m, "Geno", method = "piepho", piepho = "refit"), "refits the model")
  m$converge[[2]] <- 0L                                          # variance parameters a tenth of a standard error away
  m$score[1] <- 0.1/sqrt(m$ai[1, 1])
  expect_true("not_converged" %in% advice(se_ranef(m))$id)
  expect_true("not_converged" %in% advice(heritability(m, "Geno"))$id)
})

test_that("heritability() of dwreml fits equals lmer and the published values; SEs of every form", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  same <- function(m, l, genotype, ...) {
    a <- heritability(m, genotype, ..., nsim = 200, seed = 1)
    b <- heritability(l, genotype, ..., nsim = 200, seed = 1)
    sim <- a$method == "simulated"
    expect_equal(a$estimate[!sim], b$estimate[!sim], tolerance = 1e-5)
    expect_equal(a$estimate[sim], b$estimate[sim], tolerance = 0.03)                             # (Monte Carlo)
    given <- is.finite(b$std.error)
    expect_equal(a[given, 3:5], b[given, 3:5], tolerance = 1e-4)
    expect_true(all(is.finite(a$std.error) == (is.finite(a$estimate) & !sim & a$estimate > 0)))
    expect_identical(advice(a)$id, advice(b)$id)
    k <- c("s2g", "terms", "s2e", "n_terms", "n_plots", "within")
    expect_equal(attr(a, "components")[k], attr(b, "components")[k], tolerance = 1e-5)
    invisible(a)
  }
  d <- read.csv(test_path("_data", "john-alpha.csv"), stringsAsFactors = TRUE)                  # an alpha design
  a <- same(dw_fit(yield ~ rep, random = ~ rep:block + gen, data = d),
            dw_lmer(yield ~ rep + (1 | rep:block) + (1 | gen), d), "gen", method = "all")
  expect_equal(round(a$estimate[2:5], 3), c(0.809, 0.808, 0.809, 0.775))        # Schmidt et al. (2019), their Figure 1
  # balanced: the line-mean forms are one number, and so are their SEs (delta method, by two routes)
  set.seed(11)
  r <- expand.grid(gen = factor(1:20), blk = factor(1:4))
  r$y <- 10 + rnorm(20, 0, 2)[r$gen] + rnorm(4)[r$blk] + rnorm(80, 0, 2)
  a <- heritability(dw_fit(y ~ 1, random = ~ blk + gen, data = r), "gen", method = "all", nsim = 200, seed = 1)
  expect_equal(a$estimate[1:4], rep(a$estimate[1], 4), tolerance = 1e-8)
  expect_equal(a$std.error[1:4], rep(a$std.error[1], 4), tolerance = 1e-5)
  # families in provenances (fixed, then random), plot means, a genotypic variance of 0
  set.seed(8)
  f <- expand.grid(rep = factor(1:3), fam = factor(1:24))
  f$prov <- factor((as.integer(f$fam) - 1) %/% 8 + 1)
  f$blk <- factor(sample(1:6, 72, TRUE))
  f$y <- rnorm(24)[f$fam] + rnorm(3)[f$prov] + rnorm(72)
  f$wv <- runif(72, 0.1, 0.2)
  f$nt <- sample(4:6, 72, TRUE)
  f <- f[-c(2, 9, 30), ]
  m <- dw_fit(y ~ prov, random = ~ fam + rep:blk, data = f)
  l <- dw_lmer(y ~ prov + (1 | fam) + (1 | rep:blk), f)
  a <- same(m, l, "fam", method = "all")
  expect_true(is.na(a$estimate[a$method == "piepho"]))
  same(m, l, "fam", method = "family", relationship = 1/3, within_variance = "wv", within_n = "nt")
  same(dw_fit(y ~ 1, random = ~ prov/fam, data = f), dw_lmer(y ~ 1 + (1 | prov/fam), f), "fam:prov", method = "all")
  f$y0 <- f$y - ave(f$y, f$fam) + rnorm(69, 0, 0.01)
  a <- same(dw_fit(y0 ~ 1, random = ~ fam, data = f), dw_lmer(y0 ~ 1 + (1 | fam), f), "fam", method = "all")
  expect_true(all(a$estimate == 0))
  # genotype x environment
  set.seed(5)
  e <- expand.grid(gen = factor(1:15), env = factor(1:3), rep = factor(1:2))
  e$y <- rnorm(15, 0, 2)[e$gen] + rnorm(3, 0, 3)[e$env] + rnorm(45)[interaction(e$gen, e$env)] + rnorm(90)
  e <- e[-(1:7), ]
  m <- dw_fit(y ~ env, random = ~ env:rep + gen + gen:env, data = e)
  l <- dw_lmer(y ~ env + (1 | env:rep) + (1 | gen) + (1 | gen:env), e)
  same(m, l, "gen", method = "all")
  same(m, l, "gen", method = "repeatability")
  same(m, l, "gen", method = "standard", n_env = 4, n_rep = 3)
})

# (the arithmetic on a stored run: dw_replay(), helper-dwreml.R; dev/dwreml-probe/make-stored-run.R)
test_that("a stored dwreml run (random subjects, AR(1), missing plots) equals lme: effects, SEs, heritability", {
  r <- readRDS(test_path("_data", "dwreml-ranef.rds"))
  dw_replay(r)
  d <- r$data
  d$t <- as.integer(d$Time)
  l <- nlme::lme(y ~ Group, d, random = ~ 1 | Subj, correlation = nlme::corAR1(form = ~ t | Subj), na.action = na.omit,
                 control = nlme::lmeControl(tolerance = 1e-10, msTol = 1e-12))
  a <- se_ranef(r$fit, predict = TRUE)
  b <- se_ranef(l, predict = TRUE)
  expect_identical(a$level, b$level)
  num <- names(a)[4:11]
  expect_equal(as.data.frame(a)[num], as.data.frame(b)[num], tolerance = 1e-3)
  expect_equal(se_ranef(r$fit, type = "conditional")$std.error, se_ranef(l, type = "conditional")$std.error,
               tolerance = 1e-3)
  h <- heritability(r$fit, "Subj")
  e <- pm_ranef_cov(l)
  expect_equal(h$estimate, 1 - re_vdiff(e$V[-(1:2), -(1:2)])/(2 * e$tab$variance[1]), tolerance = 1e-3)
  expect_true(h$std.error > 0.05 && h$std.error < 0.2)
  expect_true("h2_genotype_nested" %in% advice(h)$id)
})

# By hand, SEs and df that allow for the variance parameters: var = L C L' and t = L (beta, u) as functions of theta
# (dense matrices), their derivatives and the REML information by numDeriv; mse = var + 2 dt W dt', df = 2 mse^2/(dv W dv')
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

test_that("se_ranef(vcov_adjust = TRUE): a balanced one-way design in closed form", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  a <- 8
  n <- 4
  set.seed(2)
  d <- data.frame(g = factor(rep(seq_len(a), each = n)))
  d$y <- 10 + rnorm(a, 0, 1.2)[d$g] + rnorm(a * n)
  m <- dw_fit(y ~ 1, random = ~ g, data = d)
  ms <- stats::anova(stats::lm(y ~ g, d))[["Mean Sq"]]
  B <- 1 - ms[2]/ms[1]
  dev <- tapply(d$y, d$g, mean) - mean(d$y)
  k <- (a - 1)/a
  s <- (ms[1] - ms[2])/n
  var <- s * (1 - B * k)
  mse <- var + 2 * dev^2 * (1 - B)^2 * (2/(a - 1) + 2/(a * (n - 1)))
  dl <- (1 - B * k)/n - s * k * ms[2]/ms[1]^2
  de <- -(1 - B * k)/n + s * k/ms[1]
  df <- 2 * mse^2/(dl^2 * 2 * ms[1]^2/(a - 1) + de^2 * 2 * ms[2]^2/(a * (n - 1)))
  r <- se_ranef(m, vcov_adjust = TRUE)
  expect_equal(r$estimate, as.vector(B * dev), tolerance = 1e-6)
  expect_equal(r$std.error, as.vector(sqrt(mse)), tolerance = 1e-5)
  expect_equal(r$df, as.vector(df), tolerance = 1e-4)
  expect_equal(r$conf.high, r$estimate + stats::qt(0.975, r$df) * r$std.error)
  expect_equal(se_ranef(m)$std.error, rep(sqrt(var), a), tolerance = 1e-6)
  expect_true(all(se_ranef(m)$std.error < r$std.error))
  # what the result says of it
  expect_output(print(r), "allows for the estimated variance parameters; 95% t prediction intervals")
  expect_match(paste(pm_publish(r)$notes$text, collapse = " "), "allowing for the estimated variance parameters")
  expect_named(tidy(r), c("group", "level", "term", "estimate", "std.error", "df", "conf.low", "conf.high"))
  expect_false("df" %in% names(se_ranef(m)))
  expect_error(se_ranef(m, type = "conditional", vcov_adjust = TRUE), "type = \"prediction\"", fixed = TRUE)
  expect_error(se_ranef(dw_lmer(y ~ 1 + (1 | g), d), vcov_adjust = TRUE), "dwreml fits", fixed = TRUE)
  expect_error(se_ranef(m, vcov_adjust = NA), "TRUE or FALSE")
})

test_that("se_ranef(vcov_adjust = TRUE): random slopes, AR(1) errors and predicted values by hand; rr() as pm_fa()", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  h <- as.data.frame(nlme::Orthodont)
  h$Subject <- factor(as.character(h$Subject))
  h <- h[order(h$Subject, h$age), ]
  h$Age <- factor(h$age)
  X <- cbind(1, h$age)
  Zs <- stats::model.matrix(~ Subject - 1, h)
  same <- function(r, k, tolerance = 1e-3) {
    expect_equal(r$estimate, k$estimate, tolerance = 1e-5)
    expect_equal(r$std.error, k$se, tolerance = tolerance)
    expect_equal(r$df, k$df, tolerance = 10 * tolerance)
  }
  m <- dw_fit(distance ~ age, data = h,
              random = ~ str(~ Subject + Subject:age, ~ us(2, init = c(3, -0.1, 0.1)):id(27)))
  v <- varcomp(m)[c("Subject.(Intercept)", "Subject.age.(Intercept)", "Subject.age", "residual"), "vcov"]
  k <- re_hand_mse(v, function(t) kronecker(matrix(t[c(1, 2, 2, 3)], 2), diag(27)), function(t) t[4] * diag(108),
                   X, cbind(Zs, Zs * h$age), h$distance, cbind(0, 0, diag(54)))
  same(se_ranef(m, vcov_adjust = TRUE), k)
  m <- dw_fit(distance ~ age, random = ~ Subject, residual = ~ id(Subject):ar1(Age), data = h)
  v <- varcomp(m)
  th <- v[c("Subject", "cor.residual.Age", "residual"), "vcov"]
  R <- function(t) kronecker(diag(27), t[3] * t[2]^abs(outer(1:4, 1:4, "-")))
  L <- rbind(cbind(0, 0, diag(27)), cbind(1, mean(h$age), diag(27)))
  k <- re_hand_mse(th, function(t) t[1] * diag(27), R, X, Zs, h$distance, L)
  r <- as.data.frame(se_ranef(m, vcov_adjust = TRUE, predict = TRUE))
  same(data.frame(estimate = c(r$estimate, r$prediction), std.error = c(r$std.error, r$prediction.std.error),
                  df = c(r$df, r$prediction.df)), k, 2e-3)
  expect_equal(r$prediction.conf.low, r$prediction - stats::qt(0.975, r$prediction.df) * r$prediction.std.error)
  # loadings are parameters too: the effects by site are those of pm_fa() when no specific term adds to them
  set.seed(4)
  d <- expand.grid(Rep = factor(1:3), Geno = factor(1:25), Site = factor(paste0("S", 1:4)))
  f <- rnorm(25)
  d$y <- 5 + c(1, 1.5, 0.8, 1.2)[d$Site] * f[d$Geno] + rnorm(nrow(d))
  m <- dw_fit(y ~ Site, random = ~ rr(Site, 1):Geno, residual = ~ idv(units), data = d)
  a <- suppressMessages(se_ranef(m, vcov_adjust = TRUE))
  b <- suppressMessages(suppressWarnings(pm_fa(m)))$effects
  i <- match(paste(a$level), paste(b$Site, b$Geno, sep = ":"))
  for (w in c("estimate", "std.error", "df")) expect_equal(a[[w]], b[[w]][i], tolerance = 1e-8)
  # tied parameters: the correction cannot be computed, the SEs are those of vcov_adjust = FALSE, with advice
  local_mocked_bindings(pm_dw_no_ties = function(m) stop("its variance parameters are tied by 'vcm'", call. = FALSE),
                        .package = "predictmeans")
  a <- se_ranef(m, vcov_adjust = TRUE, predict = TRUE)
  b <- se_ranef(m, predict = TRUE)
  expect_identical(as.data.frame(a), as.data.frame(b))
  expect_identical(attr(a, "settings")$limits, attr(b, "settings")$limits)
  expect_match(advice(a)$text[advice(a)$id == "blup_se_unadjusted"], "too small.*tied by 'vcm'")
})

test_that("stacked responses: no predicted value, R2 or residual count over the responses", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  set.seed(3)
  d <- expand.grid(trait = factor(c("y1", "y2")), A = factor(c("a", "b", "c")), Geno = factor(1:12))
  d$plot <- factor(rep(1:36, each = 2))
  d$y <- 5 + 100 * (d$trait == "y2") + rnorm(12, 0, 2)[d$Geno] + rnorm(72)
  # effects common to the responses: a mean over them is no mean of anything
  m <- dw_fit(y ~ trait + trait:A, random = ~ Geno, residual = ~ id(plot):us(trait), data = d)
  expect_message(u <- se_ranef(m, predict = TRUE),
                 "No predicted values for 'Geno': .*common to the responses \\(y1, y2\\)")
  expect_true(all(is.na(u$prediction)) && all(is.finite(u$estimate)))
  expect_error(R2_model(m), "one response: this fit has several \\('trait': y1, y2\\)")
  h <- suppressWarnings(quiet(heritability(m, "Geno")))
  expect_match(paste(capture.output(print(h)), collapse = " "), "mean of 2 variances")            # (not the covariance)
  # effects by response have them
  m <- dw_fit(y ~ trait + trait:A, random = ~ diag(trait):Geno, residual = ~ id(plot):us(trait), data = d)
  u <- quiet(se_ranef(m, predict = TRUE))
  k <- tapply(u$prediction, grepl("y2", u$level) | grepl("y2", u$term), mean)
  expect_equal(as.vector(k), as.vector(tapply(d$y, d$trait, mean)), tolerance = 1e-4)
})
