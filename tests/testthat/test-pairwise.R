oats_pw <- function() transform(as.data.frame(nlme::Oats), nitro = factor(nitro))

test_that("adj, atvar and permlist ask for the comparisons; pairwise = FALSE (deprecated) only hides them", {
  fm <- lm(yield ~ nitro * Variety, data = oats_pw())
  # shown when comparisons are asked for
  d <- predictmeans(fm, "nitro")
  expect_false("Pairwise p-value" %in% names(d))
  expect_false(d$settings$adjust != "none")
  t <- predictmeans(fm, "nitro", adj = "tukey")
  expect_true("Pairwise p-value" %in% names(t))
  # FALSE hides the matrices and letters, the pairs are the same
  f <- suppressMessages(predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey", pairwise = FALSE))
  a <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
  expect_false(any(c("Golden Rain", "p_valueMatrix") %in% names(f)))
  expect_null(f$means$group)
  expect_equal(f$pairs, a$pairs)
  expect_equal(f$LSD, a$LSD)
  expect_identical(names(f$mean_table)[1:2], c("Variety", "nitro"))
  # adj = "none": the unadjusted p-values and letters
  p <- predictmeans(fm, "nitro", adj = "none")
  expect_true(all(c("Pairwise p-value", "p_valueMatrix") %in% names(p)))
  expect_false("Pairwise LSDs" %in% names(p))                    # each pair's LSD is pairs$lsd
  # many means: adj compares all the pairs even with pairwise = FALSE
  op <- options(predictmeans.max_means = 5)
  on.exit(options(op))
  expect_equal(nrow(suppressMessages(predictmeans(fm, "nitro:Variety", adj = "holm", pairwise = FALSE))$pairs), 66)
  expect_null(suppressMessages(predictmeans(fm, "nitro:Variety"))$pairs)
  expect_error(predictmeans(fm, "nitro", pairwise = "yes"), "TRUE, FALSE or NULL")
})

test_that("adj asks for the comparisons; pairwise is deprecated and gives the same results", {
  fm <- lm(yield ~ nitro * Variety, data = oats_pw())
  d <- predictmeans(fm, "nitro")                                   # (adj = NULL: none asked for)
  expect_false("Pairwise p-value" %in% names(d))
  n <- predictmeans(fm, "nitro", adj = "none")                     # (compare, unadjusted)
  expect_true("Pairwise p-value" %in% names(n))
  expect_equal(n$pairs$p.adj, n$pairs$p.value)
  expect_equal(d$pairs, n$pairs)                                   # (up to 100 means: the same table either way)
  pm_once$pairwise <- NULL
  expect_message(o <- predictmeans(fm, "nitro", pairwise = TRUE), "'pairwise' is deprecated")
  expect_identical(o$pairs, n$pairs)
  expect_identical(o[["Pairwise p-value"]], n[["Pairwise p-value"]])
  expect_identical(predictmeans(fm, "nitro", NULL, TRUE)$pairs, n$pairs)        # (1.x positional pairwise)
  expect_identical(predictmeans(fm, "nitro", pairwise = TRUE, adj = "holm")$settings$adjust, "holm")
  expect_error(predictmeans(fm, "nitro", adj = "nonsense"), "'adj' must be one of")
  expect_error(predictmeans(fm, "nitro", adj = NA), "'adj' must be one of")
  # a 1.x call with 'adj' in 6th place: the hint that it moved
  expect_error(predictmeans(fm, "nitro:Variety", NULL, TRUE, "Variety", "tukey"), "'adj' is now the 4th argument")
  pm_once$pairwise <- NULL
  expect_message(predictmeans(fm, "nitro", adj = "none", pairwise = FALSE), "only leaves out the p-value matrices")
  pm_once$pairwise <- NULL
  expect_message(predictmeans(fm, "nitro", pairwise = FALSE), "no pairs are compared")
})

test_that("one LSD when all are equal; the range, a note and advice when they differ", {
  d <- oats_pw()
  eq <- predictmeans(lm(yield ~ nitro * Variety, data = d), "nitro", adj = "tukey")
  expect_true(attr(eq$LSD, "equal"))
  expect_false(grepl("LSDs differ between pairs", attr(eq$LSD, "Note")))
  expect_false("lsd_varies" %in% advice(eq)$id)
  set.seed(4471)
  du <- d[-sample(nrow(d), 10), ]
  fu <- lm(yield ~ nitro * Variety, data = du)
  un <- predictmeans(fu, "nitro:Variety", adj = "tukey")
  expect_false(attr(un$LSD, "equal"))
  expect_match(attr(un$LSD, "Note"), "The LSDs differ between pairs")
  expect_match(advice(un)$text[advice(un)$id == "lsd_varies"], "^2 of 66 pairs are judged differently")
  expect_match(advice(un)$text[advice(un)$id == "lsd_varies"], "than by their own test")
  # a step-wise method: the pairs' LSDs are unadjusted, and the advice says so
  uh <- predictmeans(fu, "nitro:Variety", adj = "holm")
  a <- advice(uh)$text[advice(uh)$id == "lsd_varies"]
  expect_match(a, "their own unadjusted LSD")
  out <- capture.output(print(summary(un)))
  expect_true(any(grepl("they differ", out)))
  # no comparisons asked for: no advice, the summary is still there
  expect_false("lsd_varies" %in% advice(predictmeans(fu, "nitro:Variety"))$id)
})

test_that("semireg fits: the deprecated pairwise is read as for other fits", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(A = factor(rep(1:3, each = 20)), x = stats::runif(60))
  d$y <- stats::rnorm(60, as.numeric(d$A) + sin(3 * d$x))
  f <- suppressMessages(semireg(y ~ A + s(x), data = d))
  pm_once$pairwise <- NULL
  expect_message(r <- predictmeans(f, "A", pairwise = TRUE), "'pairwise' is deprecated")
  expect_equal(r$pairs, predictmeans(f, "A", adj = "none")$pairs)
})
