## Figures for a paper: letters on plots of means, forest plots of contrasts and variance components, the
## publication theme, figure size and saving (R/publish-figure.R, R/autoplot-forest.R).

pf_fit <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  lme4::lmer(yield ~ Variety * nitro + (1 | Block/Variety), data = d)
}

test_that("letters on plots of means are the result's letters, in the place of each mean", {
  skip_on_cran()
  m <- pf_fit()
  pm <- suppressMessages(predictmeans(m, "Variety:nitro", atvar = "Variety", adj = "tukey"))
  p <- ggplot2::autoplot(pm, letters = TRUE)
  lay <- Filter(function(l) inherits(l$geom, "GeomText") && !is.null(l$data$.lab), p$layers)[[1]]$data
  key <- function(d) paste(d$Variety, d$nitro)
  expect_identical(lay$.lab[match(key(pm$means), key(lay))], gsub(" ", "", pm$means$group))
  expect_true(all(lay$.ly > lay$y))                                      # (above each mean)
  expect_match(p$labels$caption, "within each level of Variety")
  b <- ggplot2::autoplot(pm, type = "bar", interval = "ci", letters = TRUE)
  lb <- Filter(function(l) inherits(l$geom, "GeomText") && !is.null(l$data$.lab), b$layers)[[1]]$data
  expect_true(all(lb$.ly > lb$conf.high))                                # (above the upper limit when drawn)
  expect_error(ggplot2::autoplot(suppressMessages(predictmeans(m, "nitro")), letters = TRUE), "no letters")
  expect_error(ggplot2::autoplot(pm, type = "ci", letters = TRUE), "\"means\" or \"bar\"")
  expect_null(Filter(function(l) inherits(l$geom, "GeomText") && !is.null(l$data$.lab),
                     ggplot2::autoplot(pm)$layers)[1][[1]])                # (none unless asked)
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
  p0 <- ggplot2::autoplot(pm, letters = TRUE)
  size0 <- Filter(function(l) inherits(l$geom, "GeomText"), p0$layers)[[1]]$aes_params$size
  f <- pm_figure(p0, width = "double")
  expect_identical(Filter(function(l) inherits(l$geom, "GeomText"), p0$layers)[[1]]$aes_params$size, size0)
  expect_null(f$labels$title)
  expect_match(attr(f, "pm_figure")$legend[["title"]], "Means of yield")
  expect_match(attr(f, "pm_figure")$legend[["caption"]], "sharing a letter")
  txt <- Filter(function(l) inherits(l$geom, "GeomText"), f$layers)
  expect_true(all(vapply(txt, function(l) l$aes_params$size * ggplot2::.pt, 0) == 9))
  expect_identical(pm_figure(ggplot2::autoplot(pm), text = "keep")$labels$title, ggplot2::autoplot(pm)$labels$title)
  png_file <- tempfile(fileext = ".png")
  msg <- testthat::capture_messages(pm_save(f, png_file, dpi = 100))
  expect_match(msg[1], "175 x 131 mm, 100 dpi")
  expect_match(msg[2], "For the figure legend: Means of yield.*\\. Means sharing a letter")
  hdr <- readBin(png_file, "raw", 24)                                   # (PNG header: width, height in pixels)
  wh <- c(sum(as.integer(hdr[17:20]) * 256^(3:0)), sum(as.integer(hdr[21:24]) * 256^(3:0)))
  expect_true(all(abs(wh - c(175, 131) / 25.4 * 100) <= 1))
  pdf_file <- tempfile(fileext = ".pdf")
  expect_match(testthat::capture_messages(pm_save(f, pdf_file))[1], "vector")
  expect_true(file.size(pdf_file) > 0)
  expect_error(pm_save(f, tempfile(fileext = ".jpg")), "writes")
})

test_that("pm_publish_style() takes options and arguments, and refuses unknown settings", {
  expect_identical(pm_publish_style()$single, 85)
  old <- options(predictmeans.publish = list(base_size = 8, dpi = 1000))
  on.exit(options(old))
  expect_identical(pm_publish_style()$dpi, 1000)
  expect_identical(pm_publish_style(dpi = 300)$dpi, 300)
  expect_error(pm_publish_style(colour = "red"), "not colour")
  expect_warning(pm_publish_style(base_size = 6), "below the smallest text")
})
