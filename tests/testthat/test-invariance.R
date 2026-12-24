## The answers must not depend on how the same data and model are written: contrast coding, order of the rows,
## character or factor, order of the levels, units of a covariate (each a new fit of the same model).

inv_data <- function() {
  set.seed(21)
  d <- expand.grid(A = factor(c("a1", "a2", "a3")), B = factor(c("b1", "b2")), Blk = factor(1:6))
  d <- d[-c(4, 17), ]                                                   # (unbalanced)
  d$x <- round(runif(nrow(d), 1, 5), 2)
  d$y <- 10 + as.numeric(d$A) + (d$B == "b2") * as.numeric(d$A) + 0.5 * d$x + rnorm(6)[d$Blk] + rnorm(nrow(d))
  d$n <- 20
  d$k <- rbinom(nrow(d), 20, plogis(-0.5 + 0.4 * as.numeric(d$A) - 0.3 * (d$B == "b2") + 0.1 * d$x))
  d
}

inv_fits <- list(
  lm = function(d) lm(y ~ A * B + x + Blk, data = d),
  glm = function(d) glm(cbind(k, n - k) ~ A * B + x, family = binomial, data = d),
  lmer = function(d) lme4::lmer(y ~ A * B + x + (1 | Blk), data = d),
  lme = function(d) nlme::lme(y ~ A * B + x, random = ~ 1 | Blk, data = d),
  gls = function(d) nlme::gls(y ~ A * B + x, correlation = nlme::corCompSymm(form = ~ 1 | Blk), data = d))

inv_changes <- list(
  coding = function(d) {
    contrasts(d$A) <- contr.sum(3)
    contrasts(d$B) <- contr.helmert(2)
    d
  },
  rows = function(d) d[sample(nrow(d)), ],
  character = function(d) transform(d, A = as.character(A), B = as.character(B)),
  levels = function(d) transform(d, A = factor(A, levels = c("a3", "a1", "a2"))),
  units = function(d) transform(d, x = 10 * x + 300))

# every number of a result in an order that does not depend on the order of the levels
inv_numbers <- function(m) {
  num <- function(z, keys) {
    z <- z[do.call(order, lapply(z[keys], as.character)), ]
    as.matrix(z[intersect(c("estimate", "std.error", "df", "conf.low", "conf.high", "response", "statistic", "p.value",
                            "p.adj"), names(z))])
  }
  p <- quiet(predictmeans(m, "A", adj = "tukey"))$pairs
  swap <- as.character(p$level1) > as.character(p$level2)               # (a pair the other way round)
  lo <- pmin(as.character(p$level1), as.character(p$level2))
  hi <- pmax(as.character(p$level1), as.character(p$level2))
  pairs <- cbind(ifelse(swap, -1, 1) * p$estimate, p$std.error, p$df, p$p.adj)[order(lo, hi), ]
  j <- quiet(pm_joint(m, "A:B"))
  list(means = num(quiet(predictmeans(m, "A:B", adj = "none"))$means, c("A", "B")),
       proportional = num(quiet(predictmeans(m, "B", weights = "proportional", adj = "none"))$means, "B"),
       pairs = pairs, joint = as.matrix(tidy(j)[c("statistic", "p.value")]))
}

test_that("means, pairs and joint tests do not depend on coding, row order, types, level order or units", {
  skip_on_cran()
  d0 <- inv_data()
  for (cl in names(inv_fits)) {
    r0 <- inv_numbers(quiet(inv_fits[[cl]](d0)))
    # (the variance components of the mixed models are optimised again in each fit)
    tol <- if (cl %in% c("lm", "glm")) 1e-6 else 2e-3
    for (ch in names(inv_changes)) {
      set.seed(1)
      r1 <- inv_numbers(quiet(inv_fits[[cl]](inv_changes[[ch]](d0))))
      for (k in names(r0)) {
        expect_equal(unname(r1[[k]]), unname(r0[[k]]), tolerance = tol, label = paste(cl, ch, k))
      }
    }
  }
})

test_that("a response in other units scales the means, SEs and limits, and leaves the tests alone", {
  skip_on_cran()
  d0 <- inv_data()
  d1 <- transform(d0, y = 100 * y - 7)
  for (cl in setdiff(names(inv_fits), "glm")) {
    a <- quiet(predictmeans(inv_fits[[cl]](d0), "A", adj = "holm"))
    b <- quiet(predictmeans(inv_fits[[cl]](d1), "A", adj = "holm"))
    expect_equal(b$means$estimate, 100 * a$means$estimate - 7, tolerance = 1e-4, label = cl)
    expect_equal(b$means$std.error, 100 * a$means$std.error, tolerance = 2e-3, label = cl)
    expect_equal(b$pairs$p.adj, a$pairs$p.adj, tolerance = 2e-3, label = cl)
  }
})
