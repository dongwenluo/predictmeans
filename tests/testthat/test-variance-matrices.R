## Marginal covariance of the response of lme and gls fits, block by block (R/build-variance-matrices.R), against
## nlme's own getVarCov() and vcov(): rows in any order, with varIdent() and corAR1().

var_data <- function() {
  set.seed(4)
  d <- expand.grid(t = 1:4, id = factor(1:15))
  d$g <- factor(ifelse(as.numeric(d$id) <= 7, "a", "b"))
  d$y <- rnorm(15)[d$id] + rnorm(60, sd = ifelse(d$g == "a", 0.5, 1.5)) + 0.3 * d$t
  d
}

# the blocks put back into one n x n matrix in the order of the data
full_sigma <- function(m, invert = FALSE) {
  B <- build_Sigma_mats(m, invert = invert, sigma_scale = TRUE)
  g <- attr(B, "groups")
  V <- matrix(0, length(g), length(g))
  for (k in levels(factor(g))) V[g == k, g == k] <- as.matrix(B[[k]])
  V
}

test_that("Sigma of lme and gls fits: equal to nlme's, and (X' Sigma^-1 X)^-1 to vcov(), rows in any order", {
  skip_on_cran()
  het <- nlme::varIdent(form = ~ 1 | g)
  ar <- nlme::corAR1(0.2, ~ t | id)
  for (shuffled in c(FALSE, TRUE)) {
    d <- var_data()
    if (shuffled) d <- d[sample(nrow(d)), ]
    rownames(d) <- NULL
    fits <- list(lme = nlme::lme(y ~ t + g, random = ~ 1 | id, data = d),
                 lme_var = nlme::lme(y ~ t + g, random = ~ 1 | id, weights = het, data = d),
                 lme_ar_var = nlme::lme(y ~ t + g, random = ~ 1 | id, correlation = ar, weights = het, data = d),
                 gls_var = nlme::gls(y ~ t + g, weights = het, data = d),
                 gls_ar = nlme::gls(y ~ t + g, correlation = ar, data = d),
                 gls_ar_var = nlme::gls(y ~ t + g, correlation = ar, weights = het, data = d))
    X <- model.matrix(~ t + g, d)
    for (nm in names(fits)) {
      m <- fits[[nm]]
      V <- full_sigma(m)
      expect_equal(unname(solve(t(X) %*% solve(V, X))), unname(as.matrix(vcov(m))), tolerance = 1e-10, label = nm)
      expect_equal(full_sigma(m, invert = TRUE), solve(V), tolerance = 1e-10, label = paste(nm, "inverse"))
      if (inherits(m, "lme")) for (k in c("1", "9")) {
        i <- which(d$id == k)
        expect_equal(V[i, i], unname(as.matrix(nlme::getVarCov(m, individuals = k, type = "marginal")[[1]])),
                     tolerance = 1e-10, label = paste(nm, k))
      }
    }
  }
  expect_error(build_Sigma_mats(lm(y ~ t, d)), "not available for models of class lm")
})
