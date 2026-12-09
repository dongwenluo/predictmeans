## Verbs of pm_publish() tables (R/publish-verbs.R): they change only how the table is shown.

pvb_tables <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  d$protein <- d$yield / 10 + rep(c(0.3, -0.1, 0.2, 0), length.out = nrow(d))
  f1 <- lm(yield ~ nitro * Variety + Block, data = d)
  f2 <- lm(protein ~ nitro * Variety + Block, data = d)
  list(y = pm_publish(suppressMessages(predictmeans(f1, "nitro", adj = "tukey"))),
       p = pm_publish(suppressMessages(predictmeans(f2, "nitro", adj = "tukey"))),
       w = pm_publish(suppressMessages(predictmeans(f1, "nitro:Variety", adj = "tukey"))),
       n = pm_publish(suppressMessages(predictmeans(f1, "nitro:Variety", atvar = "Variety", adj = "tukey"))))
}

test_that("header, note, caption and digits change the styling only", {
  skip_on_cran()
  tb <- pvb_tables()$y
  t2 <- pm_publish_caption(pm_publish_note(pm_publish_header(tb, estimate = "Yield", se = "SE (mean)"),
                                           "Six blocks.", drop = "df"), "Table 1")
  expect_identical(t2$cells, tb$cells)
  g <- pm_publish_grid(t2)
  expect_identical(g$cols$label[1:2], c("Yield", "SE (mean)"))
  expect_identical(g$caption, "Table 1")
  expect_false(any(grepl("Degrees of freedom", g$notes)))
  expect_identical(g$notes[length(g$notes)], "Six blocks.")
  expect_identical(pm_publish_grid(pm_publish_note(t2, drop = "user"))$notes, g$notes[-length(g$notes)])
  t3 <- pm_publish_digits(tb, estimate = 1, std.error = 3)
  expect_identical(t3$cells, tb$cells)
  expect_identical(pm_publish_grid(t3)$text[1, c("est", "se")], c(est = "79.4", se = "3.758"))
  expect_error(pm_publish_header(tb, colour = "x"), "no column or role colour")
  expect_error(pm_publish_note(tb, drop = "colour"), "no note of kind colour")
  expect_error(pm_publish_digits(tb, colour = 1), "no role colour")
  expect_error(pm_publish_caption(tb, 1), "one string")
})

test_that("pm_inline() gives the numbers exactly as the table writes them", {
  skip_on_cran()
  tb <- pvb_tables()
  g <- pm_publish_grid(tb$y)
  expect_identical(pm_inline(tb$y, "0.6"), unname(paste0(g$text[4, "est"], " (", g$text[4, "lo"], ", ", g$text[4, "hi"], ")")))
  expect_identical(pm_inline(tb$y, "0.6", "{estimate}{letters}"), unname(paste0(g$text[4, "est"], g$sup[4, "est"])))
  gw <- pm_publish_grid(tb$w)
  expect_identical(pm_inline(tb$w, "0.2", "{estimate}", col = "Marvellous"), unname(gw$text[2, "b2"]))
  expect_error(pm_inline(tb$w, "0.2", "{estimate}"), "is in columns b1, b2, b3")
  gn <- pm_publish_grid(tb$n)
  expect_identical(pm_inline(tb$n, "Victory:0.4", "{estimate}"), unname(gn$text[11, "est"]))
  expect_identical(pm_inline(tb$n, c("Victory", "0.4"), "{estimate}"), unname(gn$text[11, "est"]))
  expect_error(pm_inline(tb$y, "0.9"), "no row \"0.9\"")
  expect_identical(pm_inline(tb$y, "0.6", "{estimate}", decimal_mark = ","), sub(".", ",", unname(g$text[4, "est"]), fixed = TRUE))
})

test_that("merge and stack keep each table's numbers and digits, and their notes once", {
  skip_on_cran()
  tb <- pvb_tables()
  m <- pm_publish_merge(list(Yield = tb$y, Protein = pm_publish_digits(tb$p, estimate = 3)))
  gm <- pm_publish_grid(m)
  gy <- pm_publish_grid(tb$y)
  gp <- pm_publish_grid(pm_publish_digits(tb$p, estimate = 3))
  expect_identical(unname(gm$text[, paste0("t1.", colnames(gy$text))]), unname(gy$text))
  expect_identical(unname(gm$text[, paste0("t2.", colnames(gp$text))]), unname(gp$text))
  expect_identical(unique(gm$cols$span), c("Yield", "Protein"))
  expect_false(anyDuplicated(gm$notes) > 0)
  expect_identical(sum(grepl("^Degrees of freedom", gm$notes)), 1L)            # common to both: once
  expect_true(any(grepl("^Yield: SED", gm$notes)) && any(grepl("^Protein: SED", gm$notes)))
  expect_identical(unname(pm_publish_grid(pm_publish_digits(m, estimate = 1))$text[1, c("t1.est", "t2.est")]),
                   unname(c(pm_publish_grid(pm_publish_digits(tb$y, estimate = 1))$text[1, "est"],
                            pm_publish_grid(pm_publish_digits(tb$p, estimate = 1))$text[1, "est"])))
  expect_error(pm_publish_merge(list(Yield = tb$y, Both = tb$w)), "the same rows")
  s <- pm_publish_stack(list(Yield = tb$y, Protein = tb$p))
  gs <- pm_publish_grid(s)
  expect_identical(nrow(gs$text), 8L)
  expect_identical(unname(gs$text[5:8, ]), unname(pm_publish_grid(tb$p)$text))
  expect_identical(gs$head, c("", "nitro"))
  expect_true(any(grepl("multicolumn|rotatebox", format(s, "latex"))))
  expect_error(pm_publish_stack(list(Yield = tb$y, Both = tb$w)), "the same columns")
  expect_error(pm_publish_merge(list(tb$y, tb$p)), "named list")
})
