## Figures for a paper: letters on plots of means, forest plots of contrasts and variance components, the
## publication theme, figure size and saving (R/publish-figure.R, R/autoplot-forest.R).

pf_fit <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  lme4::lmer(yield ~ Variety * nitro + (1 | Block/Variety), data = d)
}

test_that("letters on bar charts: the result's letters, one average LSD bar, no error bars, one caption", {
  skip_on_cran()
  m <- pf_fit()
  pm <- suppressMessages(predictmeans(m, "Variety:nitro", atvar = "Variety", adj = "tukey"))
  p <- ggplot2::autoplot(pm, type = "bar", letters = TRUE)
  lay <- Filter(function(l) inherits(l$geom, "GeomText") && !is.null(l$data$.lab), p$layers)[[1]]$data
  key <- function(d) paste(d$Variety, d$nitro)
  expect_identical(lay$.lab[match(key(pm$means), key(lay))], gsub(" ", "", pm$means$group))
  expect_true(all(grepl("^[a-z]+$", lay$.lab)))                          # (lowercase)
  expect_true(all(lay$.ly > lay$y))                                      # (above each bar)
  cap <- gsub("\\s+", " ", p$labels$caption)
  expect_match(cap, "within each level of Variety")
  expect_match(cap, "average LSD (5%, tukey)", fixed = TRUE)
  expect_identical(p$labels$title, "Means of yield for 'Variety:nitro'")
  # one LSD bar, in the first panel, the mean of the LSDs of the pairs the letters compare; no error bars
  eb <- Filter(function(l) inherits(l$geom, "GeomErrorbar"), p$layers)
  expect_length(eb, 1)
  expect_equal(nrow(eb[[1]]$data), 1L)
  expect_identical(as.character(eb[[1]]$data$Variety), levels(factor(pm$means$Variety))[1])
  w <- pm$pairs[!is.na(pm$pairs$by), ]
  expect_equal(eb[[1]]$data$value, mean(pm_pairs_lsd(w)), tolerance = 1e-8)
  expect_length(Filter(function(l) inherits(l$geom, "GeomLinerange"), p$layers), 0)
  expect_length(Filter(function(l) inherits(l$geom, "GeomErrorbar"),
                       ggplot2::autoplot(pm, type = "bar", interval = "none", letters = TRUE)$layers), 0)
  expect_error(ggplot2::autoplot(suppressMessages(predictmeans(m, "nitro")), type = "bar", letters = TRUE),
               "no letters")
  expect_error(ggplot2::autoplot(pm, letters = TRUE), "bar charts only")
  expect_error(ggplot2::autoplot(pm, type = "ci", letters = TRUE), "bar charts only")
  expect_error(ggplot2::autoplot(pm, type = "bar", interval = "ci", letters = TRUE), "not error bars")
  expect_null(Filter(function(l) inherits(l$geom, "GeomText") && !is.null(l$data$.lab),
                     ggplot2::autoplot(pm, type = "bar")$layers)[1][[1]])  # (none unless asked)
  # no atvar: all the pairs, with the range of their LSDs (Kenward-Roger df)
  pa <- suppressMessages(predictmeans(m, "nitro:Variety", adj = "tukey"))
  pb <- ggplot2::autoplot(pa, type = "bar", letters = TRUE)
  l <- pm_pairs_lsd(pa$pairs)
  expect_equal(Filter(function(l) inherits(l$geom, "GeomErrorbar"), pb$layers)[[1]]$data$value, mean(l))
  expect_match(gsub("\\s+", " ", pb$labels$caption), format(signif(max(l), 4)), fixed = TRUE)
  # free y scales: no bar (one bar cannot be read across panels), said
  bar_layer <- function(p) Filter(function(l) inherits(l$geom, "GeomErrorbar"), p$layers)
  expect_message(pf <- ggplot2::autoplot(pm, type = "bar", letters = TRUE, scales = "free_y"), "free_y")
  expect_length(bar_layer(pf), 0)
  # response scale: no bar; said only when the bar was asked for
  g <- glm(breaks ~ wool * tension, family = poisson, data = warpbreaks)
  pg <- suppressMessages(predictmeans(g, "tension", adj = "tukey"))
  expect_message(pr <- ggplot2::autoplot(pg, type = "bar", letters = TRUE, scale = "response", interval = "lsd"),
                 "model scale")
  expect_length(bar_layer(pr), 0)
  expect_no_message(ggplot2::autoplot(pg, type = "bar", letters = TRUE, scale = "response"))
  # uppercase on request
  op <- options(predictmeans.letters = "upper")
  on.exit(options(op))
  pu <- suppressMessages(predictmeans(m, "Variety:nitro", atvar = "Variety", adj = "tukey"))
  expect_identical(pu$means$group, toupper(pm$means$group))
  options(predictmeans.letters = "big")
  expect_error(pm_letter_set(), "\"lower\" or \"upper\"")
  options(op)
  # a mean that is NA: the other letters still dodge as their bars
  pn <- suppressMessages(predictmeans(m, "nitro:Variety", atvar = "nitro", adj = "tukey"))
  pn$means$estimate[2] <- NA
  bn <- ggplot2::ggplot_build(ggplot2::autoplot(pn, type = "bar", letters = TRUE))
  il <- which(vapply(bn$plot$layers, function(l) inherits(l$geom, "GeomText") && !is.null(l$data$.lab), TRUE))
  ib <- which(vapply(bn$plot$layers, function(l) inherits(l$geom, "GeomBar") || inherits(l$geom, "GeomRect") ||
                       inherits(l$geom, "GeomCol"), TRUE))[1]
  xl <- sort(round(bn$data[[il]]$x, 6))
  xb <- sort(round(bn$data[[ib]]$x[is.finite(bn$data[[ib]]$y)], 6))
  expect_true(all(xl %in% xb))
})

test_that("forest plots draw the contrasts and the variance components of the result", {
  skip_on_cran()
  m <- pf_fit()
  cm <- suppressMessages(contrastmeans(m, "nitro", ctrmatrix = rbind("0.2 - 0" = c(-1, 1, 0, 0),
                                                                      "0.6 - 0" = c(-1, 0, 0, 1)), adj = "holm"))
  d <- ggplot2::autoplot(cm)$data
  expect_equal(d$est, cm$contrasts$estimate)
  expect_equal(d$lo, cm$contrasts$conf.low)                              # (holm: limits not adjusted)
  cb <- suppressMessages(contrastmeans(m, "nitro", ctrmatrix = rbind("0.2 - 0" = c(-1, 1, 0, 0),
                                                                      "0.6 - 0" = c(-1, 0, 0, 1)), adj = "bonferroni"))
  expect_equal(ggplot2::autoplot(cb)$data$lo, cb$contrasts$adj.conf.low)  # (simultaneous: those of p.adj, as the table)
  expect_identical(pm_publish(cb)$cells$value[pm_publish(cb)$cells$col == "lo"], cb$contrasts$adj.conf.low)
  expect_identical(levels(d$row), rev(cm$contrasts$contrast))
  v <- suppressMessages(varcomp(m))
  expect_s3_class(v, "pm_varcomp")
  dv <- ggplot2::autoplot(v)$data
  expect_equal(dv$est, v$vcov)
  expect_equal(dv$hi, v[["97.5 %"]])
  expect_match(ggplot2::autoplot(v)$labels$title, "95% confidence limits")
  g <- glm(cbind(c(5, 8, 12, 3, 6, 9), c(15, 12, 8, 17, 14, 11)) ~ f, family = binomial,
           data = data.frame(f = factor(rep(1:3, 2))))
  cg <- suppressWarnings(suppressMessages(contrastmeans(g, "f", ctrmatrix = rbind("2 / 1" = c(-1, 1, 0)))))
  dg <- ggplot2::autoplot(cg)$data
  expect_equal(dg$est, cg$contrasts$odds.ratio)                          # (ratios on a log axis)
  expect_equal(ggplot2::autoplot(cg, scale = "model")$data$est, cg$contrasts$estimate)
})

test_that("pm_figure() moves the titles to the legend text and sets one text size; pm_save() writes the size", {
  skip_on_cran()
  m <- pf_fit()
  pm <- suppressMessages(predictmeans(m, "nitro", adj = "tukey"))
  p0 <- ggplot2::autoplot(pm, type = "bar", letters = TRUE)
  size0 <- Filter(function(l) inherits(l$geom, "GeomText"), p0$layers)[[1]]$aes_params$size
  f <- pm_figure(p0, width = "double")
  expect_identical(Filter(function(l) inherits(l$geom, "GeomText"), p0$layers)[[1]]$aes_params$size, size0)
  expect_null(f$labels$title)
  expect_match(attr(f, "pm_figure")$legend[["title"]], "Means of yield")
  expect_match(attr(f, "pm_figure")$legend[["caption"]], "sharing a letter")
  txt <- Filter(function(l) inherits(l$geom, "GeomText"), f$layers)
  expect_equal(unname(vapply(txt, function(l) l$aes_params$size * ggplot2::.pt, 0)), rep(11, length(txt)))
  expect_identical(pm_figure(ggplot2::autoplot(pm), text = "keep")$labels$title, ggplot2::autoplot(pm)$labels$title)
  png_file <- tempfile(fileext = ".png")
  msg <- testthat::capture_messages(pm_save(f, png_file, dpi = 100))
  expect_match(msg[1], "175 x 131 mm, 100 dpi")
  expect_match(msg[2], "For the figure legend: Means of yield.*\\. Bars sharing a letter")
  hdr <- readBin(png_file, "raw", 24)                                   # (PNG header: width, height in pixels)
  wh <- c(sum(as.integer(hdr[17:20]) * 256^(3:0)), sum(as.integer(hdr[21:24]) * 256^(3:0)))
  expect_true(all(abs(wh - c(175, 131) / 25.4 * 100) <= 1))
  pdf_file <- tempfile(fileext = ".pdf")
  expect_match(testthat::capture_messages(pm_save(f, pdf_file))[1], "vector")
  expect_true(file.size(pdf_file) > 0)
  expect_error(pm_save(f, tempfile(fileext = ".jpg")), "writes")
})

test_that("pm_save() opens the cairo device only when it starts, else the platform's own", {
  # a device that cannot start only warns (cairo on macOS without XQuartz): not opened, nothing drawn elsewhere
  n <- length(grDevices::dev.list())
  expect_false(pm_open_device(function() warning("unable to load shared object R_X11.so")))
  expect_false(pm_open_device(function() stop("no device")))
  expect_false(pm_open_device(NULL))
  expect_length(grDevices::dev.list(), n)
  png_file <- tempfile(fileext = ".png")
  expect_true(pm_open_device(function() grDevices::png(png_file)))
  graphics::plot.new()
  grDevices::dev.off()
  expect_true(file.exists(png_file))
})

test_that("pm_publish_style() takes options and arguments, and refuses unknown settings", {
  expect_identical(pm_publish_style()$single, 85)
  old <- options(predictmeans.publish = list(base_size = 8, dpi = 1000))
  on.exit(options(old))
  expect_identical(pm_publish_style()$dpi, 1000)
  expect_identical(pm_publish_style(dpi = 300)$dpi, 300)
  expect_error(pm_publish_style(colour = "red"), "not colour")
  expect_warning(pm_publish_style(base_size = 6), "below the smallest text")
  # sizes by width: named; a width not given keeps the default; unnamed stops
  expect_equal(unname(pm_publish_style(base_size = c(single = 8, double = 12))$base_size), c(8, 10, 12))
  expect_error(pm_publish_style(base_size = c(8, 9, 10)), "named by width")
})

test_that("pm_figure() fits the figure: legend on top, upright letters wider than their bars, room for the LSD label", {
  skip_on_cran()
  m <- pf_fit()
  pa <- suppressMessages(predictmeans(m, "nitro:Variety", adj = "tukey"))
  f1 <- pm_figure(ggplot2::autoplot(pa, type = "bar", letters = TRUE), width = "single")
  expect_identical(f1$theme$legend.position, "top")                # (bar chart)
  expect_identical(pm_figure(ggplot2::autoplot(pa), width = "double")$theme$legend.position, "right")
  expect_identical(ggplot2::autoplot(pa)$theme$legend.position, "right")
  expect_identical(ggplot2::autoplot(pa, type = "bar")$theme$legend.position, "top")
  expect_identical(pm_figure(ggplot2::autoplot(pa) + ggplot2::theme(legend.position = "none"))$theme$legend.position,
                   "none")                                          # (a legend left out stays out)
  il <- Filter(function(l) inherits(l$geom, "GeomText") && !is.null(l$data$.lab), f1$layers)[[1]]
  expect_equal(il$aes_params$angle, 90)                             # ("abcdef" is wider than a bar at 85 mm)
  pn <- suppressMessages(predictmeans(m, "nitro", adj = "tukey"))
  f2 <- pm_figure(ggplot2::autoplot(pn, type = "bar", letters = TRUE), width = "single")
  ln <- Filter(function(l) inherits(l$geom, "GeomText") && !is.null(l$data$.lab), f2$layers)[[1]]
  expect_null(ln$aes_params$angle)                                  # (one letter fits)
  # the LSD label: the left expansion holds half of it beyond the bar's x
  pv <- suppressMessages(predictmeans(m, "Variety:nitro", atvar = "Variety", adj = "tukey"))
  expect_message(f3 <- pm_figure(ggplot2::autoplot(pv, type = "bar", letters = TRUE), width = "single"),
                 "use a wider figure")
  ex <- ggplot2::ggplot_build(f3)$plot$scales$get_scales("x")$expand
  xb <- Filter(function(l) inherits(l$geom, "GeomText") && !is.null(l$data$xb), f3$layers)[[1]]$data$xb
  expect_gt(ex[2], 1 - xb)
  expect_no_message(f4 <- pm_figure(ggplot2::autoplot(pv, type = "bar", letters = TRUE), width = "double"))
  # text by width: 9, 10, 11 pt (single, 1.5, double column); one size set by the user for all
  expect_equal(f3$theme$text$size, 9)
  expect_equal(f4$theme$text$size, 11)
  expect_equal(suppressMessages(pm_figure(ggplot2::autoplot(pv, type = "bar"), width = "onehalf"))$theme$text$size, 10)
  op <- options(predictmeans.publish = list(base_size = 8))
  on.exit(options(op))
  expect_equal(pm_figure(ggplot2::autoplot(pv, type = "bar"), width = "double")$theme$text$size, 8)
  options(op)
  # x labels wider than their place: at 45 degrees
  fp <- pm_figure(ggplot2::autoplot(pa, type = "pvalue"), width = "double")
  expect_equal(fp$theme$axis.text.x$angle, 45)
  expect_null(pm_figure(ggplot2::autoplot(pn, type = "bar"), width = "double")$theme$axis.text.x$angle)
})

