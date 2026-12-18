# One column order for every result table (pm_col_order(), pm_pairs_tidy(), R/tidy.R; 2026-12-18)

## Keys, model-scale statistics, each second-scale block whole, then letters and bookkeeping.
expect_col_rule <- function(tab, keys) {
  nm <- names(tab)
  expect_identical(nm[seq_along(keys)], keys)
  for (q in c("response", "ratio", "odds.ratio")) {
    b <- intersect(paste0(q, c("", ".std.error", ".conf.low", ".conf.high")), nm)
    if (length(b)) expect_identical(diff(match(b, nm)), rep(1L, length(b) - 1L))
  }
  if ("estimate" %in% nm && "response" %in% nm) expect_lt(match("estimate", nm), match("response", nm))
  tl <- intersect(c("group", "n", "estimable", "p.method"), nm)
  if (length(tl)) expect_identical(nm[seq(length(nm) - length(tl) + 1L, length(nm))], tl)
}

test_that("atvar: its factor first, pairs within its levels only, a short contrast, trimmed letters", {
  skip_on_cran()
  nb <- MASS::glm.nb(breaks ~ wool * tension, warpbreaks)
  p <- suppressWarnings(predictmeans(nb, "wool:tension", atvar = "tension", adj = "none"))
  expect_col_rule(p$means, c("tension", "wool"))
  expect_identical(as.character(p$means$tension), rep(c("L", "M", "H"), each = 2))
  expect_col_rule(p$pairs, c("by", "contrast", "level1", "level2"))
  expect_identical(p$pairs$contrast, rep("A - B", 3))
  expect_identical(p$pairs$by, c("L", "M", "H"))
  expect_false(anyNA(p$pairs$p.adj))
  expect_false(any(grepl(" ", p$means$group)))
  expect_false(any(advice(p)$id == "many_tests_unadjusted"))      # 3 pairs tested, not 15
  out <- utils::capture.output(print(summary(p)))
  expect_match(out[grep("estimate", out)[1]], "^ *tension +wool +estimate")
  st <- names(summary(p)$table)
  expect_identical(st[match("response", st) + 1L], "response.std.error")
  # the same numbers as without atvar, for the pairs both tables have
  q <- suppressWarnings(predictmeans(nb, "wool:tension", adj = "none"))
  expect_equal(p$pairs$p.value, q$pairs$p.value[match(paste(p$pairs$level1, p$pairs$level2),
                                                      paste(q$pairs$level1, q$pairs$level2))])
})

test_that("no atvar: the formula's factor order, full contrast labels, letters aligned only when printed", {
  fm <- lm(breaks ~ wool * tension, data = warpbreaks)
  p <- predictmeans(fm, "wool:tension", adj = "tukey")
  expect_col_rule(p$means, c("wool", "tension"))
  expect_col_rule(p$pairs, c("contrast", "level1", "level2"))
  expect_identical(p$pairs$contrast[1], "A:L - A:M")
  expect_identical(names(p$pairs)[match("conf.high", names(p$pairs)) + 1:2], c("adj.conf.low", "adj.conf.high"))
  expect_identical(p$means$group, trimws(p$means$group))
  expect_identical(pm_letters_align(c("a", "ab", "bc", "c", NA)), c("a  ", "ab ", " bc", "  c", "   "))
})

test_that("atvar as the second factor of an lmer fit comes first", {
  skip_on_cran()
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  Oats$Block <- factor(Oats$Block, ordered = FALSE)
  fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats)
  p <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
  expect_col_rule(p$means, c("Variety", "nitro"))
  expect_identical(nrow(p$pairs), 18L)
  expect_identical(p$pairs$contrast[1], "0 - 0.2")
  expect_identical(p$pairs$by[1], "Golden Rain")
})

test_that("contrasts, curves and slopes follow the same order", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(x = runif(60), f = gl(3, 20))
  d$y <- rpois(60, exp(d$x + as.numeric(d$f) / 3))
  g <- glm(y ~ f * x, poisson, d)
  cv <- covariatemeans(g, "f", "x", plot = FALSE, contr = c(2, 1))
  expect_col_rule(cv$pairs, c("contrast", "level1", "level2", "x"))
  cm <- covariatemeans(g, "f", "x", plot = FALSE)
  expect_col_rule(cm$means, c("f", "x"))
  s <- pm_slopes(g, "x", "f")
  expect_col_rule(s$slopes, "f")
  expect_col_rule(s$pairs, c("contrast", "level1", "level2"))
  ct <- contrastmeans(g, "f", ctrmatrix = rbind(c(1, -1, 0)))
  expect_col_rule(ct$contrasts, "contrast")
})
