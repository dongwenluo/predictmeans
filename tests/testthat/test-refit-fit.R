## A refit is the model of the fit, and the fit stays as it was (Rule 1 review of c16007e, 2026-12-24)

refit_data <- function(blocks = 12) {
  set.seed(4)
  d <- expand.grid(r = 1:4, A = factor(c("a", "b")), Blk = factor(seq_len(blocks)))
  d$x <- runif(nrow(d))
  u <- rnorm(blocks)
  d$y <- 1 + d$x + u[d$Blk] + (d$A == "b")*(-1.2*u[d$Blk] + 0.4*rnorm(blocks)[d$Blk]) + rnorm(nrow(d), 0, 0.6)
  d$cnt <- rpois(nrow(d), exp(d$y/2))
  d$g <- factor(rep(1:3, length.out = nrow(d)))
  d
}
set_contrasts <- function(ctr) options(contrasts = c(ctr, "contr.poly"))

test_that("CookD() leaves a gam with an estimated family parameter as it was, however the family was given", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  d <- refit_data()
  s <- mgcv::s
  d$cnt <- d$cnt*ifelse(d$Blk == 8, 8, 1)
  ref <- quiet(CookD(mgcv::gam(cnt ~ A + s(x, k = 5), data = d, family = mgcv::nb()), "Blk", plot = FALSE))
  fams <- list(mgcv::nb(), mgcv::nb)
  fits <- list(mgcv::gam(cnt ~ A + s(x, k = 5), data = d, family = fams[[1]]),
               mgcv::gam(cnt ~ A + s(x, k = 5), data = d, family = mgcv::nb))
  for (m in fits) {
    before <- list(m$family$getTheta(TRUE), residuals(m))
    ck <- quiet(CookD(m, "Blk", plot = FALSE))
    expect_identical(list(m$family$getTheta(TRUE), residuals(m)), before)
    expect_equal(ck, ref, tolerance = 1e-3)
  }
})

test_that("lme(random = rs[[i]]) and gls(correlation = cs[[i]]) in a loop: the structure of the fit, or a stop", {
  skip_on_cran()
  d <- refit_data()
  rs <- list(~ 1 | Blk, ~ 1 | g, list(Blk = nlme::pdDiag(~ A)))
  fits <- list()
  for (i in 1:3) fits[[i]] <- nlme::lme(y ~ A + x, d, random = rs[[i]], method = "ML")
  ref <- list(nlme::lme(y ~ A + x, d, random = ~ 1 | Blk, method = "ML"),
              nlme::lme(y ~ A + x, d, random = ~ 1 | g, method = "ML"),
              nlme::lme(y ~ A + x, d, random = list(Blk = nlme::pdDiag(~ A)), method = "ML"))
  P <- replicate(5, sample(nrow(d)))
  for (i in 1:3) {
    expect_equal(quiet(CookD(fits[[i]], "g", plot = FALSE)), quiet(CookD(ref[[i]], "g", plot = FALSE)),
                 tolerance = 1e-4)
    expect_equal(quiet(permmodels(fits[[i]], method = "raw", perms = P))$ANOVA,
                 quiet(permmodels(ref[[i]], method = "raw", perms = P))$ANOVA, tolerance = 1e-4)
  }
  cs <- list(nlme::corAR1(form = ~ 1 | Blk), nlme::corCompSymm(form = ~ 1 | Blk))
  gl <- list()
  for (i in 1:2) gl[[i]] <- nlme::gls(y ~ A + x, d, correlation = cs[[i]])
  expect_error(quiet(CookD(gl[[1]], "g", plot = FALSE)), "'correlation' came from a variable")
  expect_length(quiet(CookD(gl[[2]], "g", plot = FALSE)), 3)
})

test_that("contrasts of factors that are only in the random or zero-inflation terms are those of the fit", {
  skip_on_cran()
  d <- refit_data(40)
  op <- set_contrasts("contr.sum")
  on.exit(options(op))
  fits <- list(lme4::lmer(y ~ x + (A | Blk), d))
  if (requireNamespace("glmmTMB", quietly = TRUE)) {
    fits <- c(fits, list(glmmTMB::glmmTMB(cnt ~ x + (1 | Blk), d, family = poisson, ziformula = ~ A)))
  }
  a <- lapply(fits, function(m) list(quiet(varcomp(m, test = TRUE)), quiet(CookD(m, "g", plot = FALSE))))
  set_contrasts("contr.treatment")
  b <- lapply(fits, function(m) list(quiet(varcomp(m, test = TRUE)), quiet(CookD(m, "g", plot = FALSE))))
  expect_equal(a, b, tolerance = 1e-4)
})

test_that("the covariance of random intercepts and factor slopes is tested, as with a 0/1 variable", {
  skip_on_cran()
  d <- refit_data(40)
  d$b <- as.numeric(d$A == "b")
  lrt <- function(m) {
    v <- as.data.frame(quiet(varcomp(m, test = TRUE)))
    as.numeric(v[grepl("^Blk\\.(Ab|b)\\.\\(Intercept\\)$", rownames(v)), c("LRT", "p.value")])
  }
  ll <- function(m) as.numeric(logLik(m))
  ref <- 2*(ll(lme4::lmer(y ~ x + (b | Blk), d)) - ll(lme4::lmer(y ~ x + (b || Blk), d)))
  a <- lrt(lme4::lmer(y ~ x + (A | Blk), d))
  expect_equal(a[1], ref, tolerance = 1e-3)                          # (was 0, p = 1)
  expect_equal(a, lrt(lme4::lmer(y ~ x + (b | Blk), d)), tolerance = 1e-3)
  expect_equal(lrt(quiet(lme4::glmer(cnt ~ x + (A | Blk), d, poisson))),
               lrt(quiet(lme4::glmer(cnt ~ x + (b | Blk), d, poisson))), tolerance = 1e-2)
  expect_equal(lrt(quiet(semireg(y ~ x + (A | Blk), data = d))), a, tolerance = 1e-3)
})

test_that("arguments with a value per row stay with their rows: id of geeglm(), AR.start of bam()", {
  skip_on_cran()
  d <- refit_data()
  skip_if_not_installed("mgcv")
  s <- mgcv::s
  d$first <- d$r == 1 & d$A == "a"
  m <- mgcv::bam(y ~ A + s(x, k = 5), data = d, rho = 0.3, AR.start = first)
  d1 <- d[d$Blk != "1", ]
  b <- coef(m) - coef(mgcv::bam(y ~ A + s(x, k = 5), data = d1, rho = 0.3, AR.start = first))
  expect_equal(quiet(CookD(m, "Blk", plot = FALSE))[["1"]], drop(b %*% solve(vcov(m), b))/sum(m$edf), tolerance = 1e-4)
  skip_if_not_installed("geepack")
  g <- geepack::geeglm(y ~ A + x, id = Blk, data = d, corstr = "exchangeable")
  b <- coef(g) - coef(geepack::geeglm(y ~ A + x, id = Blk, data = d1, corstr = "exchangeable"))
  expect_equal(quiet(CookD(g, "Blk", plot = FALSE))[["1"]], drop(b %*% solve(g$geese$vbeta.naiv, b))/3,
               tolerance = 1e-6)
})

test_that("an offset of variables that are not columns of the data: the means of offset(log(x))", {
  skip_on_cran()
  d <- refit_data()
  ref <- quiet(predictmeans(glm(cnt ~ A + offset(log(x + 1)), poisson, d), "A"))$means$estimate
  expect_equal(quiet(predictmeans(glm(cnt ~ A + offset(log(d$x + 1)), poisson, d), "A"))$means$estimate, ref)
  skip_if_not_installed("glmmTMB")
  m <- glmmTMB::glmmTMB(cnt ~ A, d, family = poisson, offset = log(d$x + 1))
  expect_equal(quiet(predictmeans(m, "A"))$means$estimate, ref, tolerance = 1e-5)
})

test_that("polr and multinom fits read after options(contrasts = ) has changed: the same means and SEs", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  d <- pm_conf_data()
  op <- set_contrasts("contr.sum")
  on.exit(options(op))
  f <- list(nnet::multinom(cat ~ A*x + B, d, trace = FALSE), MASS::polr(ord ~ A*x + B, d, Hess = TRUE))
  a <- lapply(f, function(m) quiet(predictmeans(m, "A"))$means)
  # (nnet's own covariance, under the contrasts of the fit)
  expect_equal(unname(pm_cat_parts(f[[1]])$V), unname(vcov(f[[1]])), tolerance = 1e-6)
  set_contrasts("contr.treatment")
  expect_equal(lapply(f, function(m) quiet(predictmeans(m, "A"))$means), a)
})

test_that("refits of singular lmer fits reach the optimum whatever the variance the fit stopped at", {
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(A = factor(1:3), B = factor(1:2), r = 1:6)[-c(1, 2, 7, 20), ]
  d$x <- rnorm(nrow(d))
  d$b <- factor(d$r)
  d$c <- factor(rep(1:8, 4))
  d$y <- rnorm(nrow(d))
  for (f in list(y ~ A*B + x + (1 | b), y ~ A*B + (x | b) + (1 | c))) {
    m <- quiet(lme4::lmer(f, d))
    start <- pm_mer_start(m)
    expect_identical(start, as.numeric(lme4::getME(m, "lower") == 0))
    # the fit as it can come out on another machine: 1e-9 for a variance at 0
    near <- m
    near@pp <- m@pp$copy()
    near@pp$setTheta(start*1e-9)
    before <- lme4::getME(near, "theta")
    short <- 0
    for (i in 1:12) {
      d$y2 <- sample(d$y)
      new <- as.numeric(logLik(quiet(lme4::lmer(update(f, y2 ~ .), d))))
      expect_equal(as.numeric(logLik(quiet(pm_mer_refit(near, d$y2)))), new, tolerance = 1e-5)
      short <- short + (as.numeric(logLik(quiet(lme4::refit(near, d$y2)))) < new - 1e-3)
    }
    expect_gt(short, 0)                                                # (lme4::refit() itself stops short)
    expect_identical(lme4::getME(near, "theta"), before)
  }
})

test_that("refits of glmer fits go through both stages of glmer()", {
  skip_on_cran()
  # (until the review of f8109f2: 5 units of log-likelihood short for the fit's own response, a p-value of
  # 0.500 for 0.400)
  set.seed(5)
  d <- expand.grid(A = factor(1:3), B = factor(1:2), r = 1:3, g = factor(1:10))
  d$x <- rnorm(180)
  d$n <- rpois(180, exp(0.5 + rnorm(10, 0, 0.5)[d$g] + rnorm(10, 0, 0.3)[d$g]*d$x))
  ll <- function(m) as.numeric(logLik(m))
  for (f in list(n ~ A*B + x + (x | g), n ~ A + x + (1 | g))) {
    m <- quiet(lme4::glmer(f, d, family = poisson))
    before <- lme4::getME(m, c("theta", "beta"))
    expect_equal(ll(quiet(pm_mer_refit(m, d$n))), ll(m), tolerance = 1e-6)
    for (i in 1:2) {
      d$n2 <- quiet(simulate(m, seed = i))[[1]]
      expect_equal(ll(quiet(pm_mer_refit(m, d$n2))), ll(quiet(lme4::glmer(update(f, n2 ~ .), d, family = poisson))),
                   tolerance = 1e-5)
    }
    expect_identical(lme4::getME(m, c("theta", "beta")), before)
  }
  b <- lme4::cbpp
  y <- cbind(b$incidence, b$size - b$incidence)[sample(56), ]
  for (k in c(0, 1, 5)) {
    m <- quiet(lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), b, family = binomial, nAGQ = k))
    expect_equal(ll(quiet(pm_mer_refit(m, y))),
                 ll(quiet(lme4::glmer(y ~ period + (1 | herd), b, family = binomial, nAGQ = k))), tolerance = 1e-5)
  }
})

test_that("random slopes of a factor or logical keep the coding of the fit when options(contrasts = ) changes", {
  skip_on_cran()
  # (until 2026-12-24 varcomp() SEs, R2_model() and raw permutations took the new coding without a word)
  set.seed(3)
  d <- expand.grid(A = factor(1:3), r = 1:6, g = factor(1:8))[-c(1, 5, 40), ]
  d$L <- d$r > 3
  d$V <- factor(c("u", "v", "w"))[(d$r - 1) %/% 2 + 1]
  d$C <- as.character(d$V)
  d$y <- rnorm(8)[d$g] + rnorm(8)[d$g]*d$L*1.5 + rnorm(24, 0, 0.7)[interaction(d$g, d$V)] + rnorm(nrow(d))
  op <- set_contrasts("contr.sum")
  on.exit(options(op))
  fits <- list(quiet(lme4::lmer(y ~ A + (L | g), d)), quiet(lme4::lmer(y ~ A + L + (L | g), d)),
               quiet(lme4::lmer(y ~ A + V + (V | g), d)), nlme::lme(y ~ A, random = ~ L | g, data = d),
               nlme::lme(y ~ A, random = ~ C | g, data = d, control = nlme::lmeControl(opt = "optim")))
  slope <- c(FALSE, TRUE, TRUE, FALSE, FALSE)                          # (bias_adjust: the slope variable in the grid)
  if (requireNamespace("glmmTMB", quietly = TRUE)) {
    fits <- c(fits, list(quiet(glmmTMB::glmmTMB(y ~ A + V + (V | g), d))))
    slope <- c(slope, TRUE)
  }
  res <- function(i) {
    m <- fits[[i]]
    num <- function(x) as.matrix(Filter(is.numeric, as.data.frame(x)))
    quiet(list(num(varcomp(m)), unlist(Filter(is.numeric, as.list(R2_model(m)))), num(predictmeans(m, "A")$means),
               if (slope[i]) num(predictmeans(m, "A", trans = exp, bias_adjust = TRUE)$means)))
  }
  ref <- lapply(seq_along(fits), res)
  expect_false(anyNA(ref[[1]][[1]]))
  for (ctr in c("contr.treatment", "contr.helmert")) {
    set_contrasts(ctr)
    for (i in seq_along(fits)) expect_equal(res(i), ref[[i]], tolerance = 1e-5, info = paste(ctr, i))
  }
})

test_that("CookD() of a gam with an empty cell is that of the lm or glm fit", {
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(A = letters[1:3], B = c("u", "v"), r = 1:5, stringsAsFactors = TRUE)
  d <- d[!(d$A == "b" & d$B == "u") & !(d$A == "c" & d$B == "v" & d$r > 1), ]
  d$x <- rnorm(nrow(d))
  d$y <- rnorm(nrow(d)) + d$x
  d$n <- rpois(nrow(d), 4)
  d$AB <- droplevels(interaction(d$A, d$B))
  ck <- function(m) as.numeric(quiet(CookD(m, plot = FALSE)))
  ref <- ck(lm(y ~ A*B + x, d))
  expect_identical(sum(is.na(ref)), 1L)                                # (the only row of its cell)
  # (the fits differ in the column they leave out, and so may a fit and its refits)
  expect_equal(ck(mgcv::gam(y ~ A*B + x, data = d)), ref, tolerance = 1e-6)
  expect_equal(ck(mgcv::gam(y ~ A*B + x, data = d, method = "REML")), ref, tolerance = 1e-6)
  expect_equal(ck(mgcv::bam(y ~ A*B + x, data = d)), ref, tolerance = 1e-6)
  expect_equal(ck(mgcv::gam(n ~ A*B + x, poisson, d)), ck(glm(n ~ A*B + x, poisson, d)), tolerance = 1e-4)
  # a smooth, and two linear predictors: the same model with one factor for the cells
  expect_equal(ck(mgcv::gam(y ~ A*B + s(x, k = 4, sp = 1), data = d)),
               ck(mgcv::gam(y ~ AB + s(x, k = 4, sp = 1), data = d)), tolerance = 1e-6)
  g <- function(f) mgcv::gam(f, family = mgcv::gaulss(), data = d[-which(d$A == "c" & d$B == "v"), ])
  expect_equal(ck(g(list(y ~ A*B + x, ~ B))), ck(g(list(y ~ AB + x, ~ B))), tolerance = 1e-4)
})

test_that("CookD() with a quadratic of the year: as with the year centred", {
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(r = 1:4, year = 2001:2006)
  d$A <- gl(3, 1, 24)
  d$n <- rpois(24, 4)
  d$y <- rnorm(24)
  d$g <- factor(d$r)
  d$c <- d$year - 2003.5
  ck <- function(m) as.numeric(quiet(CookD(m, plot = FALSE)))
  # (it gave 0.024 for 0.044: a direction of the covariance was taken for an aliased one)
  expect_equal(ck(glm(n ~ A + year + I(year^2), poisson, d)), ck(glm(n ~ A + c + I(c^2), poisson, d)), tolerance = 2e-3)
  expect_equal(ck(nlme::gls(y ~ A + year + I(year^2), d)), ck(nlme::gls(y ~ A + c + I(c^2), d)), tolerance = 2e-3)
  expect_equal(ck(quiet(lme4::lmer(y ~ A + year + I(year^2) + (1 | g), d))),
               ck(quiet(lme4::lmer(y ~ A + c + I(c^2) + (1 | g), d))), tolerance = 0.03)  # (lme4's own estimates)
})

test_that("refits of glmer fits with a cs() term whose SD or correlation is at its bound", {
  skip_on_cran()
  skip_if_not_installed("lme4", "2.0")
  set.seed(8)
  d <- expand.grid(t = 1:6, A = factor(1:2), g = factor(1:12))
  d$x <- rnorm(nrow(d))
  d$b <- rbinom(nrow(d), 1, plogis(0.5 * rnorm(12)[d$g]))
  m <- quiet(lme4::glmer(b ~ A + cs(1 + x | g), d, family = binomial))
  set.seed(1)
  ll <- vapply(1:6, function(i) {
    d$b <<- sample(d$b)
    c(logLik(quiet(pm_mer_refit(m, d$b))), logLik(quiet(update(m, data = d))))
  }, numeric(2))
  expect_false(anyNA(ll))                                              # (a third of them stopped)
  expect_equal(ll[1, ], ll[2, ], tolerance = 1e-4)
  expect_null(pm_mer_inside(quiet(lme4::lmer(x ~ A + (1 | g), d))))
})
