## Saved Bayesian fits (tests/testthat/_data, made by dev/bayes/make-test-fits.R) and the small one made here.

# The saved brms fits are not in the CRAN tarball (size); the tests that use them skip when a file is absent
read_fit <- function(name) {
  path <- test_path("_data", name)
  skip_if_not(file.exists(path), paste("saved fit", name, "is not installed"))
  readRDS(path)
}
brms_fit <- function() {
  skip_if_not_installed("brms")
  read_fit("brms-cbpp.rds")
}
stan_fit <- function() {
  skip_if_not_installed("rstanarm")
  quiet(rstanarm::stan_glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), data = lme4::cbpp,
                         family = stats::binomial, chains = 2, iter = 1000, refresh = 0, seed = 1))
}

# the lung data as fitted: ecog 0-2, censoring cens = status == 1
lung_bayes <- function() {
  l <- survival::lung
  l <- l[stats::complete.cases(l[, c("time", "status", "ph.ecog", "sex", "age", "inst")]) & l$ph.ecog < 3, ]
  data.frame(time = l$time, status = l$status, ecog = factor(l$ph.ecog), sex = factor(l$sex), age = l$age,
             inst = factor(l$inst))
}
