## Freedman-Lane with refits for lmer/lme/gls (permmodels(method = "freedman-lane"), refit = TRUE)

test_that("Freedman-Lane with refits equals a direct computation (lmer, type III)", {
  skip_on_cran()
  Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
  m <- lme4::lmer(yield ~ nitro + Variety + (1 | Block), data = Oats)
  r <- permmodels(m, nperm = 19, type = "III", seed = 4, ncore = 1)
  # by hand: the model without Variety, its residuals decorrelated with its V
  m0 <- lme4::lmer(yield ~ nitro + (1 | Block), data = Oats)
  W0 <- pm_whiten(lme4::getME(m0, "Z") %*% lme4::getME(m0, "Lambda"))
  f0 <- fitted(m0) - as.vector(lme4::getME(m0, "Z") %*% lme4::getME(m0, "b"))
  e0 <- W0$solve(Oats$yield - f0)
  idx <- pm_perm_stream(nrow(Oats), 4)(19)
  Fv <- function(fit) { a <- pm_anova(fit, "III", "Chisq"); a["Variety", "Chisq"] / a["Variety", "Df"] }
  Fs <- apply(idx, 2, function(i) Fv(lme4::refit(m, f0 + W0$mult(e0[i]))))
  expect_equal(r$ANOVA["Variety", "Perm_p_value"],
               round((sum(round(Fs, 6) >= round(Fv(m), 6)) + 1) / 20, 4))
  # pairs of Variety: the family null is the term's null, so pair 1 v 2 is the coefficient's test
  pm <- predictmeans(m, "Variety", permlist = r, plot = FALSE, ncore = 1)
  expect_equal(pm$pairs$p.value[1], unname(r$COEFFICENTS["VarietyMarvellous", "Perm_p_value"]), tolerance = 1e-4)
  expect_match(attr(r$ANOVA, "heading"), "refitted")
})

test_that("Freedman-Lane with refits for lme and gls; refit = FALSE holds V", {
  skip_on_cran()
  Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
  m <- nlme::lme(yield ~ nitro + Variety, random = ~ 1 | Block, data = Oats)
  r <- permmodels(m, nperm = 19, type = "II", seed = 1, ncore = 1)
  expect_equal(r$perm$scheme, "freedman-lane-refit")
  expect_true(all(r$ANOVA$Perm_p_value > 0))
  r0 <- permmodels(m, nperm = 19, type = "II", seed = 1, refit = FALSE)
  expect_equal(r0$perm$scheme, "freedman-lane")
  expect_equal(r$ANOVA[, "F value"], r0$ANOVA[, "F value"])
  g <- nlme::gls(yield ~ nitro + Variety, correlation = nlme::corCompSymm(form = ~ 1 | Block), data = Oats)
  rg <- permmodels(g, nperm = 19, type = "III", seed = 1, ncore = 1)
  expect_identical(rownames(rg$ANOVA), c("nitro", "Variety"))
  pmg <- predictmeans(g, "nitro", permlist = rg, plot = FALSE, ncore = 1)
  expect_true(all(pmg$pairs$p.value > 0 & pmg$pairs$p.value <= 1))
})

test_that("Freedman-Lane with refits for GLMMs uses the working linear mixed model", {
  skip_on_cran()
  data(Clinical, package = "predictmeans", envir = environment())
  gm <- lme4::glmer(cbind(Favorable, Total - Favorable) ~ Treatment + (1 | Clinic), family = binomial, data = Clinical)
  r <- permmodels(gm, nperm = 19, seed = 1, ncore = 1)
  expect_match(attr(r$ANOVA, "heading"), "working linear mixed model refitted")
  expect_s4_class(r$perm$wmodel, "lmerMod")
  # the working LMM: z on the GLMM's terms with weights 1/(working variance)
  W <- pm_working(gm)
  dz <- Clinical; dz$z <- W$z; dz$w <- 1 / W$resvar
  wl <- lme4::lmer(z ~ Treatment + (1 | Clinic), data = dz, weights = w)
  expect_equal(unname(lme4::fixef(r$perm$wmodel)), unname(lme4::fixef(wl)), tolerance = 1e-6)
  # the pair (two levels) is the coefficient's test
  pm <- predictmeans(gm, "Treatment", permlist = r, plot = FALSE, ncore = 1)
  expect_equal(pm$pairs$p.value, unname(r$COEFFICENTS["Treatmentdrug", "Perm_p_value"]), tolerance = 1e-4)
  expect_equal(permmodels(gm, nperm = 19, seed = 1, refit = FALSE)$perm$scheme, "freedman-lane")
})

test_that("lme and gls: structures from a variable that changed, and 'contrasts' in the call", {
  skip_on_cran()
  set.seed(4)
  d <- data.frame(g = gl(12, 6), k = factor(rep(1:12, 6)), A = gl(3, 1, 72), B = gl(2, 3, 72), t = rep(1:6, 12))
  d$y <- rnorm(12)[d$g] + 2*rnorm(12)[d$k] + rnorm(72)
  perm <- function(m, ...) quiet(permmodels(m, nperm = 19, seed = 1, ...))
  boot <- function(m, ...) quiet(bootmodels(m, nsim = 9, seed = 1, ...))
  # (the refits took the random effects of the last fit of the loop without a word)
  rs <- list(~ 1 | g, ~ 1 | k)
  fits <- list()
  for (i in 1:2) fits[[i]] <- nlme::lme(y ~ A, data = d, random = rs[[i]])
  m <- nlme::lme(y ~ A, data = d, random = ~ 1 | g)
  p <- perm(fits[[1]])
  expect_equal(p$ANOVA, perm(m)$ANOVA)
  expect_equal(quiet(predictmeans(fits[[1]], "A", permlist = p))$pairs$p.value,
               quiet(predictmeans(m, "A", permlist = perm(m)))$pairs$p.value)
  expect_equal(boot(fits[[1]])$ANOVA, boot(m)$ANOVA)
  cs <- list(nlme::corAR1(form = ~ t | g), nlme::corCompSymm(form = ~ 1 | k))
  for (i in 1:2) fits[[i]] <- nlme::gls(y ~ A, data = d, correlation = cs[[i]])
  expect_error(perm(fits[[1]]), "'correlation' came from a variable")
  expect_error(boot(fits[[1]]), "'correlation' came from a variable")
  expect_s3_class(perm(fits[[2]])$ANOVA, "data.frame")
  # contrasts = in the call: the same tests (it stopped)
  m1 <- nlme::lme(y ~ A*B, data = d, random = ~ 1 | g, contrasts = list(A = "contr.sum"))
  m0 <- nlme::lme(y ~ A*B, data = d, random = ~ 1 | g)
  for (type in c("II", "III")) {
    expect_equal(perm(m1, type = type)$ANOVA, perm(m0, type = type)$ANOVA, tolerance = 1e-3)
  }
  expect_equal(boot(m1, type = "III")$ANOVA, boot(m0, type = "III")$ANOVA, tolerance = 1e-3)
})

test_that("the identity permutation gives p = 1 for every test, whatever path the optimiser takes", {
  skip_on_cran()
  for (s in 1:6) {
    set.seed(s)
    d <- expand.grid(time = 1:6, A = factor(1:3), Block = factor(1:4))
    d$wp <- interaction(d$Block, d$A)
    d$y <- sin(d$time/2) + rnorm(4, 0, .5)[d$Block] + rnorm(12, 0, .3)[d$wp] + rnorm(72, 0, .4)
    m <- suppressMessages(lme4::lmer(y ~ A * time + (1 | Block) + (1 | wp), data = d))
    for (k in c("freedman-lane", "raw")) {
      z <- suppressWarnings(suppressMessages(permmodels(m, perms = cbind(1:72), method = k)))
      p <- c(z$ANOVA[["Perm_p_value"]], z$COEFFICENTS[, "Perm_p_value"])
      expect_true(all(p[!is.na(p)] == 1), info = paste(s, k))
    }
  }
})
