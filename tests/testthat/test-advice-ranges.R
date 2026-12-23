# Advice on covariate ranges by factor level: curves beyond their cell's data, contrasts of curves with different
# ranges, factors confounded with the covariate, contrasts with few df. Numbers checked against ranges by hand.

rng_data <- function() {
  set.seed(3391)
  n <- 400
  d <- data.frame(G = factor(rep(c("R", "S"), each = n/2)), A = factor(sample(c("L", "E"), n, TRUE)))
  d$x <- ifelse(d$G == "R", runif(n, -70, -25), runif(n, -30, 55))
  d$col <- factor(paste(d$A, sample(1:3, n, TRUE)))
  d$y <- rpois(n, exp(2 + 0.01 * d$x + 0.8 * (d$A == "L") + rnorm(6, 0, 0.2)[as.integer(d$col)]))
  d
}
ids <- function(x) advice(x)$id

test_that("helpers: cell regions, overlap and confounding against ranges by hand", {
  d <- rng_data()
  reg <- pm_cell_regions(d, d$G, "x")
  expect_equal(reg$R$r, range(d$x[d$G == "R"]))
  expect_equal(reg$S$r, range(d$x[d$G == "S"]))
  a <- pm_advice_confounded(d, c("G", "A"), "x")
  expect_equal(a$id, "covariate_confounded")
  expect_match(a$text, "G and x")
  expect_false(grepl("A and x", a$text))                     # A covers the whole range in both groups
  # overlap of R and S: from max of the minima to min of the maxima
  o <- pm_advice_contr_overlap(data.frame(x = seq(-60, 50, 10)), c("R", "S"), "G", "x", d)
  lo <- max(reg$R$r[1], reg$S$r[1]); hi <- min(reg$R$r[2], reg$S$r[2])
  expect_match(o$text, paste0("from ", format(signif(lo, 4)), " to ", format(signif(hi, 4))), fixed = TRUE)
  expect_match(o$text, "overlap is small")
  # surfaces: semiboundary() region of each cell; points far outside are outside
  set.seed(5)
  s <- data.frame(u = runif(200), v = runif(200), g = factor(rep(c("a", "b"), each = 100)))
  s$u[s$g == "b"] <- s$u[s$g == "b"] + 2
  r2 <- pm_cell_regions(s, s$g, c("u", "v"))
  expect_equal(r2$a$kind, "outline")
  expect_equal(pm_in_region(cbind(c(0.5, 2.5), c(0.5, 0.5)), r2$a), c(TRUE, FALSE))
  tab <- expand.grid(u = seq(0, 3, 0.5), v = 0.5, g = factor(c("a", "b")))
  expect_equal(pm_advice_cell_ranges(tab, "g", c("u", "v"), s)$id, "extrapolation_cell")
})

test_that("marginal curves: cells averaged over without data are reported with their share", {
  skip_on_cran()
  d <- rng_data()
  fn <- quiet(semireg(y ~ s(x, A * G, bs = "os", k = 6) + (1 | col), family = poisson, data = d))
  a <- advice(quiet(semipred(fn, "A", "x")))
  expect_true("extrapolation_cell" %in% a$id)
  txt <- a$text[a$id == "extrapolation_cell"]
  expect_match(txt, "average over the cells of G")
  # by hand: a grid point of A = L misses data for one of its 2 G cells when outside that cell's range (+ margin)
  tab <- quiet(semipred(fn, "A", "x"))$means
  m <- 0.1 * diff(range(d$x))
  rr <- tapply(d$x[d$A == "L"], d$G[d$A == "L"], range)
  xl <- tab$x[tab$A == "L"]
  miss <- (xl < rr$R[1] - m | xl > rr$R[2] + m) | (xl < rr$S[1] - m | xl > rr$S[2] + m)
  expect_match(txt, paste0("L: ", sum(miss), " of ", length(xl), " points, where 50% of its 2 cells"), fixed = TRUE)
  # the contrast of A's curves says the same
  expect_true("extrapolation_cell" %in% ids(quiet(semipred(fn, "A", "x", contr = c("L", "E")))))
  # within G's overlap no cell lacks data: silent
  expect_false("extrapolation_cell" %in% ids(quiet(semipred(fn, "A", "x", at = c(-28, -27)))))
})

test_that("surfaces (copper): points outside the data's outline, by level and overall; boundary = TRUE silences", {
  skip_on_cran()
  data(copper, package = "predictmeans", envir = environment())
  cu <- copper
  f <- quiet(semireg(log(grade) ~ s(zcoord, bs = "os") + s(xcoord, ycoord, bs = "ztps", k = 6), data = cu))
  s1 <- quiet(semipred(f, covariate = c("xcoord", "ycoord")))
  expect_true("extrapolation_cell" %in% ids(s1))
  b <- semiboundary(cu[c("xcoord", "ycoord")])
  inbox <- pm_in_region(s1$means[c("xcoord", "ycoord")], list(kind = "box", r = apply(cu[c("xcoord", "ycoord")], 2, range)))
  n_out <- sum(inbox & !pm_points_in_poly(s1$means[c("xcoord", "ycoord")], b))
  expect_match(advice(s1)$text[ids(s1) == "extrapolation_cell"], paste0("^", n_out, " of ", nrow(s1$means), " points"))
  expect_false("extrapolation_cell" %in% ids(quiet(semipred(f, covariate = c("xcoord", "ycoord"), boundary = TRUE))))
  # a surface per zone (west, east): each zone's surface beyond its own data
  cu$zone <- factor(ifelse(cu$xcoord < stats::median(cu$xcoord), "west", "east"))
  fz <- quiet(semireg(log(grade) ~ s(zcoord, bs = "os") + s(xcoord, ycoord, by = zone, bs = "ztps", k = 6), data = cu))
  a <- advice(quiet(semipred(fz, "zone", c("xcoord", "ycoord"))))
  expect_match(a$text[a$id == "extrapolation_cell"], "surfaces go beyond the data of their own zone level")
})

test_that("no false alarms: additive blocks, level covariates; pairs of levels; factors made in the formula", {
  set.seed(1)
  rb <- expand.grid(rep = 1:5, Trt = factor(c("A", "B", "C")), Block = factor(1:4))
  rb$x <- runif(60, 0, 10)
  rb$y <- rnorm(60) + rb$x
  m <- lm(y ~ Block + Trt + x, rb)
  # an additive block shifts each cell's line alike: its cells need no data along x
  new <- c("extrapolation_cell", "contr_overlap", "covariate_confounded", "low_df_contrast")
  expect_false(any(new %in% ids(covariatemeans(m, "Trt", "x"))))
  expect_false(any(new %in% ids(covariatemeans(m, "Trt", "x", contr = c("A", "B")))))
  # a covariate constant within each level: aliasing, not this rule
  rb$xl <- c(2, 5, 8)[rb$Trt]
  expect_null(pm_advice_confounded(rb, "Trt", "xl"))
  # pairs: a and b disjoint, c covering both
  abc <- data.frame(g = factor(rep(c("a", "b", "c"), each = 20)), x = c(runif(20, 0, 1), runif(20, 9, 10), runif(20, 0, 10)))
  a <- pm_advice_confounded(abc, "g", "x")
  expect_match(a$text, "g and x: 3 of 3 pairs")
  # factors in terms with the covariate; factor() in the formula counts
  rb$B2 <- as.integer(rb$Block)
  fm <- lm(y ~ factor(B2) + Trt * x, rb)
  expect_setequal(pm_fixed_factors(fm, rb), c("B2", "Trt"))
  expect_equal(pm_fixed_factors(fm, rb, "x"), "Trt")
})

test_that("semipred and covariatemeans: the rules fire on confounded data and stay silent on balanced data", {
  skip_on_cran()
  d <- rng_data()
  fn <- quiet(semireg(y ~ s(x, A * G, bs = "os", k = 6) + (1 | col), family = poisson, data = d))
  expect_true(all(c("extrapolation_cell", "covariate_confounded") %in% ids(quiet(semipred(fn, "A:G", "x")))))
  r <- quiet(semipred(fn, "A", "x", contr = c("L", "E")))
  expect_true("low_df_contrast" %in% ids(r))
  expect_true(min(r$pairs$df) < 5)
  # within the overlap of G: no curve beyond its data, the confounding is still said
  r3 <- quiet(semipred(fn, "A:G", "x", at = seq(-29, -26, 1)))
  expect_false("extrapolation_cell" %in% ids(r3))
  expect_true("covariate_confounded" %in% ids(r3))
  fl <- quiet(lme4::lmer(log(y + 1) ~ A * G * x + (1 | col), data = d))
  expect_true(all(c("extrapolation_cell", "covariate_confounded") %in% ids(quiet(covariatemeans(fl, "A:G", "x")))))
  expect_true("contr_overlap" %in% ids(quiet(covariatemeans(fl, "A:G", "x", contr = c("L:R", "L:S")))))
  # balanced: every group over the whole range
  set.seed(77)
  db <- data.frame(x = runif(300), g = gl(3, 100), cl = gl(15, 20))
  db$y <- rpois(300, exp(1 + db$x))
  fb <- quiet(semireg(y ~ s(x, by = g, bs = "os", k = 5) + (1 | cl), family = poisson, data = db))
  new <- c("extrapolation_cell", "contr_overlap", "covariate_confounded", "low_df_contrast")
  expect_false(any(new %in% ids(semipred(fb, "g", "x"))))
  expect_false(any(new %in% ids(semipred(fb, "g", "x", contr = c(1, 2)))))
})

test_that("contr_overlap and low_df_contrast: their limits act, and they stay silent within them", {
  skip_on_cran()
  # contr_overlap, unit level: two cells with ranges 0-10 and 5-15
  d <- data.frame(x = c(seq(0, 10, length.out = 20), seq(5, 15, length.out = 20)), G = factor(rep(c("R", "S"), each = 20)))
  o <- pm_advice_contr_overlap(data.frame(x = seq(0, 15, 1)), c("R", "S"), "G", "x", d)
  expect_match(o$text, "both have data only from 5 to 10")
  expect_false(grepl("overlap is small", o$text))                      # (5 of 15: 33%, above the 20% limit)
  expect_null(pm_advice_contr_overlap(data.frame(x = seq(5, 10, 1)), c("R", "S"), "G", "x", d))   # (inside both)
  # the limit is read from pm_advice_limits: a higher overlap limit calls 33% small
  lim <- pm_advice_limits
  on.exit(assignInNamespace("pm_advice_limits", lim, "predictmeans"), add = TRUE)
  lim2 <- lim
  lim2$overlap <- 0.5
  assignInNamespace("pm_advice_limits", lim2, "predictmeans")
  expect_match(predictmeans:::pm_advice_contr_overlap(data.frame(x = seq(0, 15, 1)), c("R", "S"), "G", "x", d)$text,
               "overlap is small")
  assignInNamespace("pm_advice_limits", lim, "predictmeans")
  # low_df_contrast: below min_df only, and the curves' df named when they are much larger
  expect_null(pm_advice_low_df(c(5, 8)))
  a <- pm_advice_low_df(c(3.2, 9), df_curves = c(30, 31))
  expect_match(a$text, "The difference has 3.2 df \\(the curves 30.5\\)")
  expect_false(grepl("the curves", pm_advice_low_df(3, df_curves = 5)$text))
})
