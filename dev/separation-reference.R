## Outside reference for the separation rule (pm_health_sep_rows(), R/fit-health.R): which coefficients have no
## finite maximum likelihood estimate, by detectseparation's linear program (Kosmidis and Schumacher; binomial
## fits) and by the analytic rule for Poisson log-linear fits with a zero cell (detectseparation does not cover
## them: the coefficient of an all-zero level or cell goes to -Inf), with the sign of each infinite coefficient (the
## sign of detectseparation's direction: a check of pm_separated_limit() where the limit is determined). Writes the data and the reference to
## tests/testthat/ref-separation-*.csv, read by test-fit-health.R. Run: Rscript dev/separation-reference.R
## (needs detectseparation; simulated data only).
library(detectseparation)
set.seed(2)
base <- data.frame(A = factor(rep(c("a", "b", "c"), each = 30)), B = factor(rep(c("u", "v"), 45)),
                   B3 = factor(rep(c("b1", "b2", "b3"), 30)), x = round(rnorm(90), 4))
cases <- list()
add <- function(id, form, fam, y) cases[[id]] <<- list(form = form, fam = fam, y = y)
y <- rbinom(90, 1, c(0.3, 0.5, 0)[base$A]);                  add("level_c", "ev ~ A + x", "binomial", y)
add("level_c_AxB", "ev ~ A * B", "binomial", y)
y1 <- y; y1[which(base$A == "c")[1]] <- 1;                    add("quasi", "ev ~ A + x", "binomial", y1)
y2 <- rbinom(90, 1, 0.4); y2[base$A == "b" & base$B == "v"] <- 0
add("cell_bv_AxB", "ev ~ A * B", "binomial", y2);             add("cell_bv_AplusB", "ev ~ A + B", "binomial", y2)
y3 <- as.integer(base$x > 0.1);                               add("covariate", "ev ~ A + x", "binomial", y3)
y4 <- rbinom(90, 1, 0.4); y4[base$B3 == "b3"] <- 0; y4[base$A == "c"] <- 0
add("B3_plus_Ax", "ev ~ B3 + A:x", "binomial", y4)
add("all_events_c", "ev ~ A + x", "binomial", 1 - y)
add("clean", "ev ~ A * B + x", "binomial", rbinom(90, 1, 0.4))
yp <- rpois(90, 2); yp[base$A == "c"] <- 0;                   add("pois_level_c", "ev ~ A + B", "poisson", yp)
yq <- rpois(90, 2); yq[base$A == "b" & base$B == "v"] <- 0
add("pois_cell_AxB", "ev ~ A * B", "poisson", yq);            add("pois_cell_AplusB", "ev ~ A + B", "poisson", yq)
dat <- do.call(rbind, lapply(names(cases), function(k) cbind(case = k, base, ev = cases[[k]]$y)))
ref <- do.call(rbind, lapply(names(cases), function(k) {
  cs <- cases[[k]]
  d <- dat[dat$case == k, ]
  if (cs$fam == "binomial") {
    ds <- glm(as.formula(cs$form), binomial, d, method = "detect_infinite_estimates")
    inf <- names(coef(ds))[is.infinite(coef(ds))]
    sgn <- ifelse(coef(ds)[inf] > 0, "+", "-")
    src <- paste("detectseparation", packageVersion("detectseparation"))
  } else {
    # (analytic: the all-zero level or cell; its coefficient alone, under treatment coding, to -Inf)
    inf <- switch(k, pois_level_c = "Ac", pois_cell_AxB = "Ab:Bv", character(0))
    sgn <- rep("-", length(inf))
    src <- "analytic"
  }
  data.frame(case = k, formula = cs$form, family = cs$fam, infinite = paste(inf, collapse = " "),
             sign = paste(sgn, collapse = " "), source = src)
}))
print(ref)
write.csv(dat, "tests/testthat/ref-separation-data.csv", row.names = FALSE)
write.csv(ref, "tests/testthat/ref-separation.csv", row.names = FALSE)
