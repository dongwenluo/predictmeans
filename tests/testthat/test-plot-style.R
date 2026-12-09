test_that("pm_clip_interval() cuts bar intervals at the baseline 0", {
  r <- pm_clip_interval(y = c(2, 5, -3, 0, NA), lo = c(-1, 3, -4, -1, -1), hi = c(5, 7, 1, 1, 1))
  expect_equal(r$lo, c(0, 3, -4, 0, -1))
  expect_equal(r$hi, c(5, 7, 0, 1, 1))
  expect_equal(r$cut_lo, c(TRUE, FALSE, FALSE, TRUE, FALSE))
  expect_equal(r$cut_hi, c(FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_error(pm_clip_interval(1:2, 1, 1:2), "same length")
})

test_that("cutting at 0 keeps the overlap of comparison intervals of same-sign bars", {
  # opposite-sign bars can lose an overlap (dev/review-plot-style.md, decision 8)
  set.seed(6617)
  ov <- function(l1, h1, l2, h2) !(h1 < l2 || h2 < l1)
  for (i in 1:2000) {
    y <- abs(rnorm(2, sd = 3)) * sample(c(-1, 1), 1); h <- abs(rnorm(2, sd = 2))
    cut <- pm_clip_interval(y, y - h, y + h)
    expect_identical(ov(cut$lo[1], cut$hi[1], cut$lo[2], cut$hi[2]), ov(y[1] - h[1], y[1] + h[1], y[2] - h[2], y[2] + h[2]))
  }
})

test_that("pm_point_alpha() lowers transparency only for many points", {
  expect_equal(pm_point_alpha(50), pm_style_defaults$point_alpha)
  expect_equal(pm_point_alpha(10000), 0.2)
  expect_equal(pm_point_alpha(1e6), 0.15)
})

test_that("pm_theme() is theme_bw with the open variant for bars", {
  th <- pm_theme()
  expect_s3_class(th$panel.grid.minor, "element_blank")
  expect_identical(th$legend.position, "right")
  expect_identical(pm_theme(open = TRUE)$legend.position, "top")      # (bar charts)
  expect_s3_class(pm_theme(open = TRUE)$panel.border, "element_blank")
  expect_s3_class(pm_theme(open = TRUE)$panel.grid.major, "element_blank")
})

test_that("curve style names are a subset of the style list", {
  expect_true(all(names(pm_curve_style_defaults) %in% names(pm_style_defaults)))
  expect_identical(pm_curve_style()$ref, pm_style_defaults$ref)
  expect_equal(pm_base_par()$ref_lwd, pm_style_defaults$ref_linewidth * ggplot2::.pt)
})

test_that("bar charts cut intervals at 0 only in panels of one sign (choice (a))", {
  d <- data.frame(y = c(1, 1.5, 0.2, 0.6, 3, 4, 5, 6) - c(0, 0, 0, 0, 0, 0, 0, 0),
                  f = factor(rep(c("a", "b", "c", "d"), each = 2)))
  pm <- predictmeans(lm(y ~ f, data = d), "f", adj = "none")
  g <- ggplot2::autoplot(pm, type = "bar", interval = "ci")
  lr <- ggplot2::layer_data(g, which(vapply(g$layers, function(l) inherits(l$geom, "GeomLinerange"), NA)))
  expect_true(all(lr$ymin >= 0))
  expect_true(any(pm$means$conf.low < 0))                 # the table keeps the full limits
  expect_match(g$labels$caption, "cut at 0")
  # bars of both signs, one interval across 0: nothing cut, the caption says why
  d$y <- c(0.1, 0.9, -2, -3, 3, 4, 5, 6)
  pm2 <- predictmeans(lm(y ~ f, data = d), "f", adj = "none")
  g2 <- ggplot2::autoplot(pm2, type = "bar", interval = "comparison")
  lr2 <- ggplot2::layer_data(g2, which(vapply(g2$layers, function(l) inherits(l$geom, "GeomLinerange"), NA)))
  expect_equal(sort(lr2$ymin), sort(pm2$means$comparison.low))
  expect_match(g2$labels$caption, "both signs")
  # point plots are never cut
  g3 <- ggplot2::autoplot(pm, type = "means", interval = "ci")
  expect_null(g3$labels$caption)
  # panels that are not atvar levels: one sign over the whole plot (bars are compared across panels)
  d2 <- data.frame(y = c(0.1, 0.9, 1, 2, -3, -4, -5, -6), f = factor(rep(c("a", "b"), 4)),
                   g = factor(rep(c("p", "q"), each = 4)))
  pm3 <- predictmeans(lm(y ~ f * g, data = d2), "f:g", adj = "none")
  g4 <- ggplot2::autoplot(pm3, type = "bar", interval = "ci", x = "f", panel = "g")
  expect_match(g4$labels$caption, "both signs")
  # with atvar the comparisons are within a level: panel p (all positive) is cut, q left as it is
  pm4 <- predictmeans(lm(y ~ f * g, data = d2), "f:g", atvar = "g", adj = "none")
  lr4 <- ggplot2::layer_data(ggplot2::autoplot(pm4, type = "bar", interval = "ci"), 2)
  expect_true(all(lr4$ymin[lr4$y > 0] == 0))
})

test_that("line and point colours have 3:1 contrast on white; palette survives colour-blindness", {
  skip_if_not_installed("colorspace")
  s <- pm_style_defaults
  cols <- c(line = s$line, diff_line = s$diff_line, ref = s$ref, points = s$points, guide = s$guide,
            s$palette[1:5])
  cr <- colorspace::contrast_ratio(cols, "white")
  expect_true(all(cr >= 3), info = paste(names(cols)[cr < 3], collapse = ", "))
  # the first six palette colours stay apart (CIELAB distance > 10) under deutan and protan simulation
  for (sim in list(colorspace::deutan, colorspace::protan)) {
    lab <- methods::as(colorspace::hex2RGB(sim(s$palette[1:6])), "LAB")@coords
    expect_gt(min(stats::dist(lab)), 10)
  }
})
