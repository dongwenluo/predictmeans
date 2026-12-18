test_that("letters: two means share a letter exactly when they don't differ (40 means)", {
  set.seed(5)
  k <- 40
  m <- sort(rnorm(k, sd = 3))
  P <- 2*pnorm(-abs(outer(m, m, "-"))/sqrt(2))
  dimnames(P) <- list(paste0("t", 1:k), paste0("t", 1:k))
  lets <- multcompLetters(P, Letters = c(LETTERS, letters), threshold = 0.05)
  sets <- lapply(strsplit(lets, ""), function(x) setdiff(x, " "))
  share <- outer(seq_len(k), seq_len(k), Vectorize(function(i, j) length(intersect(sets[[i]], sets[[j]])) > 0))
  expect_equal(share[upper.tri(share)], (P >= 0.05)[upper.tri(P)])
})

test_that("letter_ci with atvar: letters from the overlap of the comparison intervals within each atvar group", {
  data(Oats, package = "nlme", envir = environment())
  Oats$nitro <- factor(Oats$nitro)
  fm <- nlme::lme(yield ~ nitro*Variety, random = ~1|Block/Variety, data = Oats)
  r <- predictmeans(fm, "nitro:Variety", atvar = "Variety", letter_ci = TRUE, plot = FALSE)
  tab <- r$mean_table$Table
  for (v in levels(Oats$Variety)) {
    g <- tab[tab$Variety == v, ]
    expect_equal(unname(g$LetterGrp), unname(pm_ci_mcp(g[[grep("^LL", names(g))]], g[[grep("^UL", names(g))]])))
  }
  expect_match(r$mean_table$Note, "overlap of the comparison intervals", fixed = TRUE)
  expect_match(r$mean_table$Note, "at each level of Variety$")
  expect_equal(r$means$group[match(paste(tab$Variety, tab$nitro), paste(r$means$Variety, r$means$nitro))],
               trimws(as.character(tab$LetterGrp)))
})

test_that("letter_ci: a mean without a CI gets no letter instead of an error", {
  tab <- data.frame(Mean = c(1, 2, NA, 9), "LL(83.4%)" = c(0, 1, NA, 8), "UL(83.4%)" = c(2, 3, NA, 10),
                    check.names = FALSE)
  lets <- pm_ci_letters(tab)
  expect_equal(trimws(lets[3]), "")
  expect_equal(trimws(lets[-3]), trimws(unname(pm_ci_mcp(c(0, 1, 8), c(2, 3, 10)))))
})

test_that("a factor named 'group' is kept; the letters go in '.group' (2026-12-18; left out before)", {
  set.seed(2)
  d <- data.frame(group = factor(rep(c("a", "b", "c"), each = 5)), y = rnorm(15, rep(c(0, 0.2, 3), each = 5)))
  p <- predictmeans(lm(y ~ group, d), "group", adj = "tukey")
  expect_equal(as.character(p$means$group), c("a", "b", "c"))
  expect_true(is.character(p$means$.group))
  out <- capture.output(summary(p))
  expect_true(any(grepl("sharing a letter", out)))
  b <- autoplot(p, type = "bar", letters = TRUE)
  expect_s3_class(b, "ggplot")
  labs <- lapply(seq_along(b$layers), function(i) ggplot2::layer_data(b, i)$label)
  lab <- unlist(labs[!vapply(labs, is.null, NA)])
  expect_identical(lab[nzchar(lab) & lab != "LSD"], p$means$.group)          # (the LSD bar has its own label)
})
