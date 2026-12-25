# varcomp() of dwreml fits (R/varcomp-dwreml.R). References: the stored SAS PROC MIXED runs (COVTEST CL: estimates, SEs,
# limits), a hand calculation from Sigma(theta) (dw_hand(), helper-dwreml.R), nlme::gls(), and dwreml's own SEs from the
# average information. Not the "component" of dwreml's summary for chol(): it is no variance (see the test below).

vc_sigma <- function(L) sqrt(diag(L))                                  # (SEs of parameters from their covariance)

test_that("varcomp() of dwreml fits equals SAS PROC MIXED: variances, random slopes, AR(1), unstructured", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  S <- read.csv(test_path("_data", "sas", "proc-mixed-varcomp.csv.gz"), colClasses = "character")
  res <- list()
  # ('lim' FALSE: SAS's limits of covariances and correlations are Wald)
  cmp <- function(case, v, map, lim) {
    s <- S[S$case == case, ]
    k <- match(names(map), s$parm)
    stopifnot(!anyNA(k))
    r <- v[unname(map), ]
    one <- function(what, sas, r, use = TRUE) {
      data.frame(case = case, parm = names(map), what = what, sas = sas, r = r)[use, ]
    }
    res[[case]] <<- rbind(one("estimate", s$est[k], r$vcov), one("SE", s$se[k], r$SE),
                          one("lower", s$lower[k], r[, 3], lim), one("upper", s$upper[k], r[, 4], lim))
  }
  o <- dw_oats()
  gone <- o$Block == "I" & o$Variety == "Golden Rain"
  sets <- list(OATS = o, OATS_MISSWP = o[!gone, ],
               OATS_MISS = o[!gone & !(o$Block == "II" & o$Variety == "Victory" & o$N == "0.6"), ])
  for (k in names(sets)) {
    d <- droplevels(sets[[k]])
    cmp(k, varcomp(dw_fit(y ~ Variety * N, random = ~ Block + Block:Variety, data = d)),
        c(Intercept = "Block", Variety = "Block:Variety", Residual = "residual"), TRUE)
  }
  h <- as.data.frame(nlme::Orthodont)
  h$Subject <- factor(as.character(h$Subject))
  h <- h[order(h$Subject, h$age), ]
  h$Age <- factor(h$age)
  slope <- dw_fit(distance ~ age, data = h,
                  random = ~ str(~ Subject + Subject:age, ~ us(2, init = c(3, -0.1, 0.1)):id(27)))
  cmp("ORTHO_SLOPE", varcomp(slope), c("UN(1,1)" = "Subject.(Intercept)", "UN(2,1)" = "Subject.age.(Intercept)",
                                       "UN(2,2)" = "Subject.age", Residual = "residual"), c(TRUE, FALSE, TRUE, TRUE))
  cmp("ORTHO_AR1", varcomp(dw_fit(distance ~ age, random = ~ Subject, residual = ~ id(Subject):ar1(Age), data = h)),
      c(Intercept = "Subject", "AR(1)" = "cor.residual.Age", Residual = "residual"), c(TRUE, FALSE, TRUE))
  a <- c(8, 10, 12, 14)
  un <- outer(1:4, 1:4, function(i, j) paste0("residual.", a[i], ifelse(i == j, "", paste0(".", a[j]))))
  ij <- which(lower.tri(un, TRUE), arr.ind = TRUE)
  un <- stats::setNames(un[ij], sprintf("UN(%d,%d)", ij[, 1], ij[, 2]))
  cmp("ORTHO_UN", varcomp(dw_fit(distance ~ Age, residual = ~ id(Subject):us(Age), data = h)), un, ij[, 1] == ij[, 2])
  all <- do.call(rbind, res)
  all$ok <- ar1_agree(all$r, all$sas)
  expect(all(all$ok), paste(utils::capture.output(print(all[!all$ok, ], row.names = FALSE)), collapse = "\n"))
  expect_equal(nrow(all), 3 * 12 + 14 + 10 + 28)
})

test_that("varcomp() of dwreml field trials equals the hand calculation; average information: dwreml's own SEs", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  set.seed(4)
  d <- expand.grid(Col = factor(1:6), Row = factor(1:10))
  d$trt <- factor(unlist(lapply(1:10, function(i) sample(1:6))))
  d$plot <- factor(1:60)
  d$y <- 20 + drop(t(chol(kronecker(dw_ar(0.8, 10), dw_ar(0.6, 6)))) %*% rnorm(60)) + rnorm(60, 0, 0.7)
  d$y[c(7, 21, 44)] <- NA
  m <- dw_fit(y ~ trt, random = ~ plot, residual = ~ ar1(Row):ar1(Col), data = d, na.action = dw_na())
  v <- varcomp(m)
  expect_identical(rownames(v), c("plot", "cor.residual.Row", "cor.residual.Col", "residual"))
  ok <- !is.na(d$y)
  Sig <- function(t) (t[1] * diag(60) + t[4] * kronecker(dw_ar(t[2], 10), dw_ar(t[3], 6)))[ok, ok]
  h <- dw_hand(Sig, v$vcov, model.matrix(~ trt, d)[ok, ], d$y[ok], cbind(0, diag(5)))      # (theta is at the maximum)
  expect_equal(v$SE, vc_sigma(h$W), tolerance = 2e-3)
  # sites with their own field correlations; genotypes correlated between sites
  set.seed(11)
  e <- expand.grid(Row = factor(1:8), Col = factor(1:5), Site = factor(paste0("S", 1:2)))
  e$Geno <- factor(c(sample(rep(1:10, 4)), sample(rep(1:10, 4))))
  u <- matrix(rnorm(20), 2) * c(1, 1.5) + rep(rnorm(10), each = 2)
  e$y <- u[cbind(as.integer(e$Site), as.integer(e$Geno))] +
    c(t(chol(kronecker(dw_ar(0.4, 5), dw_ar(0.6, 8)))) %*% rnorm(40),
      1.4 * t(chol(kronecker(dw_ar(0.5, 5), dw_ar(0.3, 8)))) %*% rnorm(40))
  s <- dw_fit(y ~ Site, random = ~ corh(Site):Geno, residual = ~ dsum(~ ar1(Col):ar1(Row) | Site), data = e)
  v <- varcomp(s)
  expect_identical(rownames(v), c("Site:Geno.S1", "Site:Geno.S2", "cor.Site:Geno.Site", "cor.residual.Site_S1.Col",
                                  "cor.residual.Site_S1.Row", "residual.Site_S1", "cor.residual.Site_S2.Col",
                                  "cor.residual.Site_S2.Row", "residual.Site_S2"))
  Z <- model.matrix(~ Site:Geno - 1, e)
  Sig <- function(t) {
    G <- matrix(c(t[1], t[3] * sqrt(t[1] * t[2]), t[3] * sqrt(t[1] * t[2]), t[2]), 2)
    S <- Z %*% kronecker(diag(10), G) %*% t(Z)
    S[1:40, 1:40] <- S[1:40, 1:40] + t[6] * kronecker(dw_ar(t[4], 5), dw_ar(t[5], 8))
    S[41:80, 41:80] <- S[41:80, 41:80] + t[9] * kronecker(dw_ar(t[7], 5), dw_ar(t[8], 8))
    S
  }
  h <- dw_hand(Sig, v$vcov, model.matrix(~ Site, e), e$y, rbind(0:1, 1:0))
  expect_equal(v$SE, vc_sigma(h$W), tolerance = 5e-3)
  # information = "average": the SEs of dwreml's summary; "expected" is not there
  a <- varcomp(s, information = "average")
  own <- summary(s)$varcomp
  own <- own[c(2, 3, 1, 5, 6, 4, 8, 9, 7), ]
  expect_equal(a$vcov, own$component, tolerance = 1e-8)
  expect_equal(a$SE, own$std.error, tolerance = 1e-6)
  expect_message(b <- varcomp(s, information = "expected"), "not available for dwreml fits")
  expect_equal(b$SE, v$SE)
})

test_that("varcomp() of dwreml fits: us(), chol() and ante() of the highest order are one model; rr() by hand", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  set.seed(11)
  d <- expand.grid(Rep = factor(1:3), Site = factor(paste0("S", 1:3)), Geno = factor(1:30))
  L <- c(2, 1.5, 1)
  d$u <- (L %o% rnorm(30) + matrix(rnorm(90, 0, 0.8), 3))[cbind(as.integer(d$Site), as.integer(d$Geno))]
  d$y <- d$u + 2 * rnorm(270)
  a <- varcomp(us <- dw_fit(y ~ Site, random = ~ us(Site):Geno, data = d))
  ch <- dw_fit(y ~ Site, random = ~ chol(Site):Geno, data = d)
  b <- varcomp(ch)
  expect_equal(as.data.frame(b), as.data.frame(a), tolerance = 1e-3)
  expect_equal(a["Site:Geno.S1", "vcov"], us$vparameters[[1]] * us$sigma2)
  # dwreml's summary has the element of the Cholesky factor (of the ratios) x sigma^2: no variance (dwreml 1.0.95)
  expect_equal(summary(ch)$varcomp$component[1], sqrt(us$vparameters[[1]]) * us$sigma2, tolerance = 1e-3)
  # one factor and a variance per site: Lambda Lambda' and its SEs from the likelihood in (lambda, psi, sigma^2)
  f <- dw_fit(y ~ Site, random = ~ rr(Site, 1):Geno + diag(Site):Geno, data = d)
  skip_if(any(f$vparameters.con %in% c("B", "b")))
  v <- varcomp(f)
  l <- f$vparameters[1:3] * sqrt(f$sigma2)
  G <- tcrossprod(l)
  expect_equal(v$vcov[1:6], G[lower.tri(G, TRUE)], tolerance = 1e-6)
  Z <- model.matrix(~ Site:Geno - 1, d)
  Sig <- function(t) Z %*% kronecker(diag(30), tcrossprod(t[1:3]) + diag(t[4:6])) %*% t(Z) + t[7] * diag(270)
  h <- dw_hand(Sig, c(l, f$vparameters[4:6] * f$sigma2, f$sigma2), model.matrix(~ Site, d), d$y, diag(3))
  J <- numDeriv::jacobian(function(t) c(tcrossprod(t[1:3])[lower.tri(G, TRUE)], t[4:7]), c(l, f$vparameters[4:6], 1))
  expect_equal(v$SE, vc_sigma(J %*% h$W %*% t(J)), tolerance = 5e-3)
  # in the residual: us = chol = ante(k = 2) = corgh (three times)
  R <- expand.grid(Time = factor(1:3), Subj = factor(1:24))
  R$y <- as.vector(t(chol(matrix(c(1, 0.7, 0.4, 0.7, 1.6, 0.8, 0.4, 0.8, 2.2), 3))) %*% matrix(rnorm(72), 3))
  z <- lapply(list(~ id(Subj):us(Time), ~ id(Subj):chol(Time), ~ id(Subj):ante(Time, 2), ~ id(Subj):corgh(Time)),
              function(r) as.data.frame(varcomp(dw_fit(y ~ Time, residual = r, data = R))))
  expect_equal(z[[2]], z[[1]], tolerance = 1e-3)
  expect_equal(z[[3]], z[[1]], tolerance = 1e-3)
  i <- paste0("residual.", 1:3)
  expect_equal(as.matrix(z[[4]][i, ]), as.matrix(z[[1]][i, ]), tolerance = 1e-3)
  expect_equal(z[[4]]["cor.residual.Time.2.1", "vcov"],
               z[[1]]["residual.2.1", "vcov"]/sqrt(prod(z[[1]][i[1:2], "vcov"])), tolerance = 1e-4)
  # two factors: the variances of one, the correlations of the other
  A <- matrix(c(1, 0.5, 0.5, 2), 2)
  w <- expand.grid(Time = factor(1:3), Trait = factor(c("a", "b")), id = factor(1:30))
  w$y <- as.vector(t(chol(kronecker(A, dw_ar(0.6, 3)))) %*% matrix(rnorm(180), 6))
  k <- varcomp(dw_fit(y ~ Trait * Time, residual = ~ id(id):us(Trait):ar1(Time), data = w))
  expect_identical(rownames(k), c("cor.residual.Time", "residual.a", "residual.b.a", "residual.b"))
  Sig <- function(t) kronecker(diag(30), kronecker(matrix(t[c(2, 3, 3, 4)], 2), dw_ar(t[1], 3)))
  h <- dw_hand(Sig, k$vcov, model.matrix(~ Trait * Time, w), w$y, diag(6))
  expect_equal(k$SE, vc_sigma(h$W), tolerance = 5e-3)
})

test_that("varcomp() of dwreml fits: at a bound, a given sigma^2, a relationship matrix, units, other functions", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  set.seed(5)
  d <- expand.grid(Rep = factor(1:4), g = factor(1:12))
  d$x <- rnorm(48)
  K <- diag(12) * 0.6 + 0.4
  dimnames(K) <- list(levels(d$g), levels(d$g))
  assign("dw_K", K, envir = globalenv())             # (dwreml looks for it there)
  on.exit(rm("dw_K", envir = globalenv()))
  d$y <- 3 * rnorm(12)[d$g] + d$x + rnorm(48)
  d$y <- d$y - ave(d$y - d$x, d$Rep)                                    # (nothing between replicates)
  d$w <- d$x^2
  m <- dw_fit(y ~ x, random = ~ vm(g, dw_K) + Rep, data = d)
  v <- varcomp(m)
  expect_identical(rownames(v), c("vm(g, dw_K)", "Rep", "residual"))
  zero <- m$vparameters.con == "B"
  expect_identical(unname(zero), c(FALSE, TRUE))                       # (Rep at its bound: no SE, (0, NA); advice)
  expect_identical(unlist(v["Rep", ], use.names = FALSE), c(0, NA, 0, NA))
  expect_true("variance_at_zero" %in% advice(v)$id)
  expect_false(any(grepl("test = TRUE", advice(v)$text)))              # (no tests for dwreml fits)
  expect_message(varcomp(m, test = TRUE), "Tests of variance components are available for")
  expect_equal(v["vm(g, dw_K)", "vcov"], m$vparameters[[1]] * m$sigma2)
  # the same numbers in other units of the response
  d$y6 <- d$y * 1e6
  w <- varcomp(dw_fit(y6 ~ x, random = ~ vm(g, dw_K) + Rep, data = d))
  expect_equal(as.matrix(w)/1e12, as.matrix(v), tolerance = 1e-3)
  # sigma^2 given: known (as for lme)
  k <- varcomp(dw_fit(y ~ x, random = ~ g, dispersion = 1.2, data = d))
  expect_equal(unlist(k["residual", ], use.names = FALSE), c(1.2, 0, 1.2, 1.2))
  Z <- model.matrix(~ g - 1, d)
  h <- dw_hand(function(t) t * tcrossprod(Z) + 1.2 * diag(48), k["g", "vcov"], cbind(1, d$x), d$y, rbind(0:1, 1:0))
  expect_equal(k["g", "SE"], sqrt(h$W[1]), tolerance = 1e-3)
  # a weighted fit stops here too: dwreml ignored the weights
  expect_error(varcomp(dw_fit(y ~ x, random = ~ g, weights = w, data = d)), "weights")
  expect_error(CookD(m), "and varcomp\\(\\), se_ranef\\(\\), heritability\\(\\), .*, anova\\(\\), .*, not this")
  # a correlation at its bound; ties by vcm; the names of str() with correlations
  set.seed(3)
  z <- expand.grid(Time = factor(1:4), Subj = factor(1:10))
  z$y <- rep(rnorm(10), each = 4) + rnorm(40, 0, 0.05)
  b <- varcomp(dw_fit(y ~ Time, residual = ~ Subj:ar1(Time), data = z))
  expect_true(all(is.na(b["cor.residual.Time", -1])) && b["residual", "SE"] > 0)
  expect_match(advice(b)$text[advice(b)$id == "correlation_at_bound"], "it has no SE or interval")
  h <- as.data.frame(nlme::Orthodont)
  h$Subject <- factor(as.character(h$Subject))
  h$Age <- factor(h$age)
  h <- h[order(h$Subject, h$age), ]
  M <- cbind(c(1, 0, 0, 0, 0), c(0, 1, 1, 0, 0), c(0, 0, 0, 1, 1))
  dimnames(M) <- list(c("Subject", paste0("Subject:Age!Age_", c(8, 10, 12, 14))), c("a", "b", "c"))
  assign("dw_M", M, envir = globalenv())
  on.exit(rm("dw_M", envir = globalenv()), add = TRUE)
  f <- dw_fit(distance ~ Age, random = ~ Subject, residual = ~ id(Subject):diag(Age), vcm = dw_M, data = h)
  expect_message(e <- varcomp(f), "No SEs: its variance parameters are tied by 'vcm'")
  expect_true(all(is.na(e$SE)) && e["residual.8", "vcov"] == e["residual.10", "vcov"])
  s <- varcomp(dw_fit(distance ~ age, random = ~ str(~ Subject + Subject:age, ~ corgh(2):id(27)), data = h))
  expect_identical(rownames(s), c("Subject.(Intercept)", "Subject.age", "cor.Subject.age.(Intercept)", "residual"))
  expect_identical(unname(attr(s, "labels")[3]), "Subject: cor((Intercept), age)")
  # intervals off; Wald; tables and plot
  expect_identical(names(varcomp(m, ci = FALSE)), c("vcov", "SE"))
  expect_equal(varcomp(m, ci_method = "Wald")["residual", 3],
               v["residual", 1] * exp(-qnorm(0.975) * v["residual", 2]/v["residual", 1]))
  expect_s3_class(ggplot2::autoplot(v), "ggplot")
})

test_that("varcomp(): a residual structure with its own variances in each group equals gls() of the groups", {
  skip_on_cran()
  skip_if_not_installed("dwreml")
  h <- as.data.frame(nlme::Orthodont)
  h$Subject <- factor(as.character(h$Subject))
  h$Age <- factor(h$age)
  h <- h[order(h$Sex, h$Subject, h$age), ]
  f <- dw_fit(distance ~ Sex * Age, residual = ~ dsum(~ id(Subject):corv(Age) | Sex), data = h)
  v <- varcomp(f)
  u <- varcomp(dw_fit(distance ~ Sex * Age, residual = ~ dsum(~ id(Subject):us(Age) | Sex), data = h))
  for (s in c("Male", "Female")) {
    g <- nlme::gls(distance ~ Age, h[h$Sex == s, ], correlation = nlme::corCompSymm(form = ~ 1 | Subject),
                   control = nlme::glsControl(tolerance = 1e-10, msTol = 1e-12))
    expect_equal(unname(as.matrix(v[paste0(c("cor.residual.Sex_", "residual.Sex_"), s, c(".Age", "")), ])),
                 unname(as.matrix(varcomp(g))), tolerance = 1e-3)
    # unstructured: the covariance matrix of the children of each sex about the means
    w <- stats::var(matrix(h$distance[h$Sex == s], ncol = 4, byrow = TRUE))
    expect_equal(u[startsWith(rownames(u), paste0("residual.Sex_", s, ".")), "vcov"], w[lower.tri(w, TRUE)],
                 tolerance = 1e-4)
  }
  expect_false(any(startsWith(rownames(v), "par.")))
})

test_that("varcomp() of a stored dwreml run equals gls with the same AR(1) model", {
  r <- readRDS(test_path("_data", "dwreml-ar1.rds"))
  dw_replay(r)
  d <- r$data
  d$t <- as.integer(d$Time)
  g <- nlme::gls(y ~ Group * Time, d, correlation = nlme::corAR1(form = ~ t | Subj), na.action = na.omit,
                 control = nlme::glsControl(tolerance = 1e-10, msTol = 1e-12))
  a <- varcomp(r$fit)
  b <- varcomp(g)
  expect_identical(rownames(a), c("cor.residual.Time", "residual"))
  expect_equal(unname(as.matrix(a)), unname(as.matrix(b)), tolerance = 1e-3)
})
