## pm_publish(): tables for a paper (R/publish.R, R/publish-views.R). Each number in the table is the result's,
## in its place; the views only round.

pb_fit <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  lme4::lmer(yield ~ Variety * nitro + (1 | Block/Variety), data = d)
}
## the value of each cell by its row headers and column key
pb_cell <- function(tab, key) {
  cl <- tab$cells[tab$cells$col == key & tab$rows$kind[tab$cells$row] == "value", ]
  hv <- do.call(paste, c(lapply(tab$rows[cl$row, tab$head, drop = FALSE], as.character), sep = ":"))
  stats::setNames(cl$value, hv)
}

test_that("long, wide and nested tables hold each mean of the result in its place", {
  skip_on_cran()
  m <- pb_fit()
  p1 <- suppressMessages(predictmeans(m, "nitro", adj = "tukey"))
  t1 <- pm_publish(p1)
  expect_identical(t1$type, "long")
  expect_equal(unname(pb_cell(t1, "est")[as.character(p1$means$nitro)]), p1$means$estimate)
  expect_equal(unname(pb_cell(t1, "hi")[as.character(p1$means$nitro)]), p1$means$conf.high)
  expect_identical(t1$cells$letters[t1$cells$col == "est"], gsub(" ", "", p1$means$group))
  # wide: nitro across, Variety down
  p2 <- suppressMessages(predictmeans(m, "Variety:nitro", adj = "tukey"))
  t2 <- pm_publish(p2)
  expect_identical(t2$type, "wide")
  cl <- t2$cells[t2$rows$kind[t2$cells$row] == "value", ]
  key <- paste(t2$rows$Variety[cl$row], t2$cols$label[match(cl$col, t2$cols$key)])
  expect_equal(cl$value[match(paste(p2$means$Variety, p2$means$nitro), key)], p2$means$estimate)
  sm <- t2$rows$Variety[t2$rows$kind == "summary"]
  expect_identical(sm, c("SE", "SED min", "SED max", "LSD (5%, tukey) min", "LSD (5%, tukey) max"))
  sv <- t2$cells$value[t2$rows$kind[t2$cells$row] == "summary"]
  expect_equal(sv[2:3], range(p2$pairs$std.error))
  expect_equal(sv[4:5], range((p2$pairs$adj.conf.high - p2$pairs$adj.conf.low) / 2))   # (the adjusted LSD)
  # nested: Variety blocks; the letters within them
  p3 <- suppressMessages(predictmeans(m, "nitro:Variety", atvar = "Variety", adj = "tukey"))
  t3 <- pm_publish(p3)
  expect_identical(t3$type, "nested")
  expect_identical(t3$head, c("Variety", "nitro"))
  expect_identical(rle(t3$rows$Variety)$lengths, c(4L, 4L, 4L))
  k3 <- paste(p3$means$Variety, p3$means$nitro, sep = ":")
  expect_equal(unname(pb_cell(t3, "est")[k3]), p3$means$estimate)
  expect_match(t3$notes$text[t3$notes$kind == "letters"], "within each level of Variety")
  expect_identical(pm_publish(p2, layout = "long")$type, "long")
  expect_error(pm_publish(p1, layout = "wide"), "needs two factors")
})

test_that("atvar orders the blocks: A:B:C with atvar B gives B/(A:C), atvar c(C, B) gives (C:B)/A", {
  skip_on_cran()
  set.seed(31)
  d <- expand.grid(A = factor(c("a1", "a2")), B = factor(c("b1", "b2")), C = factor(c("c1", "c2")), r = 1:3)
  d$y <- rnorm(nrow(d), 10 + as.integer(d$A) + 2 * as.integer(d$B))
  f <- lm(y ~ A * B * C, data = d)
  tb <- pm_publish(suppressMessages(predictmeans(f, "A:B:C", atvar = "B", adj = "holm")))
  expect_identical(tb$head, c("B", "A", "C"))
  expect_identical(unique(tb$rows$block), c("b1", "b2"))
  tcb <- pm_publish(suppressMessages(predictmeans(f, "A:B:C", atvar = c("C", "B"), adj = "holm")))
  expect_identical(tcb$head, c("C", "B", "A"))
  expect_identical(unique(tcb$rows$block), c("c1:b1", "c1:b2", "c2:b1", "c2:b2"))
  pm <- suppressMessages(predictmeans(f, "A:B:C", atvar = c("C", "B"), adj = "holm"))
  k <- do.call(paste, c(pm$means[c("C", "B", "A")], sep = ":"))
  expect_equal(unname(pb_cell(tcb, "est")[k]), pm$means$estimate)
})

test_that("no letters, back-transformed means, not estimable means and advice are handled and said", {
  skip_on_cran()
  m <- pb_fit()
  t0 <- pm_publish(suppressMessages(predictmeans(m, "nitro")))
  expect_true(all(is.na(t0$cells$letters)))
  expect_false("letters" %in% t0$notes$kind)
  expect_false(any(grepl("[A-Z]$", format(t0)[4:7])))                    # (no empty or stray letters)
  g <- glm(cbind(c(5, 8, 12, 3, 6, 9), c(15, 12, 8, 17, 14, 11)) ~ f, family = binomial,
           data = data.frame(f = factor(rep(1:3, 2))))
  pg <- suppressMessages(predictmeans(g, "f", adj = "tukey"))
  tg <- pm_publish(pg)
  expect_equal(unname(pb_cell(tg, "rest")), pg$means$response)
  expect_equal(unname(pb_cell(tg, "rlo")), pg$means$response.conf.low)
  expect_identical(unique(tg$cols$scale), c("model", "response"))
  expect_true(all(c("scale", "back_transform") %in% tg$notes$kind))
  expect_true(all(!is.na(tg$cells$letters[tg$cells$col == "rest"])))   # (letters on the reported mean)
  # a mean that cannot be estimated: an en dash and a note
  set.seed(32)
  d <- expand.grid(A = factor(1:3), B = factor(1:2), r = 1:3)
  d <- d[!(d$A == 3 & d$B == 2), ]
  d$y <- rnorm(nrow(d))
  fa <- lm(y ~ A * B, data = d)
  tw <- pm_publish(suppressWarnings(suppressMessages(predictmeans(fa, "A:B"))))   # (wide: the empty cell 3:2)
  expect_true(is.na(tw$cells$value[tw$cells$row == 3 & tw$cells$col == "b2"]))
  expect_identical(unname(pm_publish_grid(tw)$text[3, "b2"]), "\u2013")
  expect_true("not_estimable" %in% tw$notes$kind)
  pa <- suppressWarnings(suppressMessages(predictmeans(fa, "A")))                 # (A = 3 over its observed cells)
  ta <- pm_publish(pa)
  expect_true("empty_cells" %in% advice(pa)$id)                                    # said once, by advice()
  expect_false("observed_cells" %in% ta$notes$kind)
  adv <- advice(pa)                                                                # (advice lines become notes)
  expect_gt(nrow(adv), 0)
  expect_true(all(vapply(adv$text, function(a) any(grepl(a, ta$notes$text, fixed = TRUE)), TRUE)))
})

test_that("the text view rounds as asked and draws letters as superscripts or a column, limits apart or joined", {
  skip_on_cran()
  m <- pb_fit()
  p1 <- suppressMessages(predictmeans(m, "nitro", adj = "tukey"))
  t1 <- pm_publish(p1, digits = c(estimate = 1, std.error = 3))
  g <- pm_publish_grid(t1)
  expect_identical(unname(g$text[, "est"]), formatC(round(p1$means$estimate, 1), format = "f", digits = 1))
  expect_identical(unname(g$text[, "se"]), formatC(round(p1$means$std.error, 3), format = "f", digits = 3))
  expect_identical(unname(g$sup[, "est"]), gsub(" ", "", p1$means$group))
  gc <- pm_publish_grid(t1, letters = "column", ci = "joined")
  expect_identical(gc$cols$key, c("est", "let.est", "se", "lo"))
  expect_match(gc$text[1, "lo"], "^\\(.*, .*\\)$")
  expect_error(pm_publish(p1, digits = c(colour = 1)), "no role colour")
  expect_identical(pm_publish_num(c(0.0004, 0.0123, NA, -Inf), 3, p = TRUE), c("<0.001", "0.012", "\u2013", "-Inf"))
  expect_identical(pm_publish_num(-0.001, 2), "0.00")
  expect_identical(pm_publish_num(1.5, 1, decimal_mark = ","), "1,5")
  expect_error(pm_publish(lm(1 ~ 1)), "takes a result of")
})

test_that("pairs of predictmeans() hold the differences, their limits and adjusted p of the result", {
  skip_on_cran()
  m <- pb_fit()
  p3 <- suppressMessages(predictmeans(m, "nitro:Variety", atvar = "Variety", adj = "tukey"))
  tp <- pm_publish(p3, table = "pairs")
  pr <- p3$pairs[!is.na(p3$pairs$by), ]
  expect_equal(tp$cells$value[tp$cells$col == "est"], pr$estimate)
  expect_equal(tp$cells$value[tp$cells$col == "lo"], pr$adj.conf.low)      # (simultaneous, as p.adj)
  expect_equal(tp$cells$value[tp$cells$col == "p"], pr$p.adj)
  expect_identical(tp$rows$Comparison[1], "0 - 0.2")
  expect_match(tp$notes$text[tp$notes$kind == "adjustment"], "simultaneous")
})

test_that("the covariate note names fixed and level-wise covariates, never ' = ' alone (outside review 2026-12-21)", {
  note <- function(cv) pm_publish_cov_note(list(covariates = cv), "Means")
  expect_identical(note(data.frame(x = c(1, 2))), "Means at x at the value of each level.")
  expect_identical(note(data.frame(x = c(1.5, 1.5))), "Means at x = 1.5.")
  expect_identical(note(data.frame(x = c(1.5, 1.5), z = c(1, 2))), "Means at x = 1.5, z at the value of each level.")
  expect_null(note(data.frame()))
})
