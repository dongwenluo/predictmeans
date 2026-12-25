## Faults of dwreml 1.0.95 to report to its maintainer, a small example of each (Linux binary built under R 4.5.2,
## run in R 4.6.2).
## Each case in its own R session, because cases 1 to 3 end R:   Rscript --vanilla report-examples.R 1
library(dwreml)
dwreml.options(trace = FALSE)
data(oats)
data(shf)
shf <- shf[order(shf$Row, shf$Column), ]
case <- commandArgs(TRUE)[1]

if (case == "1") {        # AIC() after a model with one random term: "double free or corruption (out)", R aborts
  f <- dwreml(yield ~ Variety, random = ~ Blocks, data = oats)
  print(AIC(f))
}
if (case == "2a") {       # CinvFull, the same fit repeated: segmentation fault after a varying number of fits
  dwreml.options(CinvFull = Cij(TRUE) ~ 1 + Variety)
  for (i in 1:200) {
    f <- dwreml(yield ~ Variety, random = ~ Rep + RowBlk + ColBlk, data = shf)
    cat("fit", i, "\n")
  }
}
if (case == "2b") {       # CinvFull with maxit = 0: segmentation fault at once
  dwreml.options(CinvFull = Cij(TRUE) ~ 1 + Variety, maxit = 0)
  f <- dwreml(yield ~ Variety, random = ~ Rep + RowBlk + ColBlk, data = shf)
}
if (case == "3") {        # str() with a term and its product with a covariate: segmentation fault
  set.seed(1)
  d <- expand.grid(Rep = gl(2, 1), Geno = gl(30, 1), Site = gl(4, 1))
  d$x <- rnorm(4)[d$Site]
  d$y <- rnorm(240) + rnorm(30)[d$Geno]
  f <- dwreml(y ~ Site, random = ~ str(~ Geno:Site + Geno:x, ~ id(5):id(30)), data = d)
}
if (case == "4") {        # weights, offset() and family have no effect and give no message
  set.seed(1)
  oats$w <- rep(c(1, 5), 36)
  oats$x <- rnorm(72, 0, 20)
  f0 <- dwreml(yield ~ Variety, random = ~ Blocks, data = oats)
  f1 <- dwreml(yield ~ Variety, random = ~ Blocks, weights = w, data = oats)
  f1s <- dwreml(yield ~ Variety, random = ~ Blocks, weights = "w", data = oats)
  f2 <- dwreml(yield ~ Variety + offset(x), random = ~ Blocks, data = oats)
  print(c(plain = f0$sigma2, weights = f1$sigma2, `"w"` = f1s$sigma2, offset = f2$sigma2))    # 536.3 each time
  if (requireNamespace("lme4")) {                                                             # 536.3, 1443.1, 981.4
    print(c(plain = sigma(lme4::lmer(yield ~ Variety + (1 | Blocks), oats))^2,
            weights = sigma(lme4::lmer(yield ~ Variety + (1 | Blocks), oats, weights = w))^2,
            offset = sigma(lme4::lmer(yield ~ Variety + offset(x) + (1 | Blocks), oats))^2))
  }
  oats$z <- as.integer(oats$yield > 100)
  g0 <- dwreml(z ~ Variety, random = ~ Blocks, data = oats)
  g1 <- dwreml(z ~ Variety, random = ~ Blocks, family = binomial(), data = oats)
  print(all.equal(g0$coefficients, g1$coefficients))                                          # TRUE: gaussian fit
}
if (case == "5") {        # vcov(): one triangle, and 0 where C has no entry
  dwreml.options(Cinv = Cij(TRUE) ~ 1 + Variety * Nitrogen)
  f <- dwreml(yield ~ Variety * Nitrogen, random = ~ Blocks/Wplots, data = oats)
  V <- as.matrix(vcov(f))
  print(isSymmetric(V))                                                                       # FALSE
  print(V[1:3, 1:3])                                                                          # V[3, 2] is 0, not 47.2
  cat("SED of the two varieties from vcov():", sqrt(V[2, 2] + V[3, 3] - 2 * V[3, 2]), "\n")     # 13.7; right: 9.7
  if (requireNamespace("lme4")) {
    W <- as.matrix(vcov(lme4::lmer(yield ~ Variety * Nitrogen + (1 | Blocks/Wplots), oats)))
    print(unname(W[1:3, 1:3]))
    cat("lmer:", sqrt(W[2, 2] + W[3, 3] - 2 * W[3, 2]), "\n")
  }
}
if (case == "6") {        # stops, "converged", at a likelihood below that of a smaller model
  a <- dwreml(yield ~ Rep + Variety, random = ~ units, residual = ~ ar1(Row):ar1(Column), data = shf)
  b <- dwreml(yield ~ Rep + Variety, random = ~ RowBlk + ColBlk + units, residual = ~ ar1(Row):ar1(Column), data = shf)
  for (i in 1:5) b <- update(b)
  d <- dwreml(yield ~ Rep + Variety, random = ~ RowBlk + ColBlk + idv(units, init = 0.1),
              residual = ~ ar1(Row, init = 0.7):ar1(Column, init = 0.9), data = shf)
  print(c(smaller = a$loglik, larger = b$loglik, `larger, other start` = d$loglik))   # -671.93  -676.07  -670.42
  print(b$converge)
}
if (case == "7") {        # small points
  say <- function(what, e) cat(what, ": ", if (inherits(e, "try-error")) e[1] else "works\n", sep = "")
  f <- dwreml(yield ~ Variety, random = ~ Blocks, data = oats)
  say("logLik(f, B = FALSE)", try(logLik(f, B = FALSE), silent = TRUE))
  oats$y2 <- oats$yield / 2 + rnorm(72, 0, 5)
  say("cbind(yield, y2)", try(dwreml(cbind(yield, y2) ~ trait + trait:Variety, random = ~ us(trait):Blocks,
                                     residual = ~ units:us(trait), data = oats), silent = TRUE))
  say("log(yield)", try(dwreml(log(yield) ~ Variety, random = ~ Blocks, data = oats), silent = TRUE))
  fits <- list(a = f)
  say("update(fits$a)", try(update(fits$a), silent = TRUE))
  one <- function() {
    fixed <- yield ~ Variety
    dwreml(fixed = fixed, random = ~ Blocks, data = oats)
  }
  g <- one()
  say("update() of a fit made in a function", try(update(g), silent = TRUE))
  rel <- function() {
    A <- diag(6)
    dimnames(A) <- rep(list(levels(oats$Blocks)), 2)
    dwreml(yield ~ Variety, random = ~ vm(Blocks, A), data = oats)
  }
  say("vm() with a matrix made in a function", try(rel(), silent = TRUE))
  cat("mumps_log.txt in the working directory:", file.exists("mumps_log.txt"), "\n")
}
