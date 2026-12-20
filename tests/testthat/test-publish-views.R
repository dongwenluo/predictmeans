## Views of pm_publish() tables: LaTeX, Markdown, knitr, flextable (R/publish-latex.R, R/publish-markdown.R,
## R/publish-flextable.R). Snapshots of an lm fit (exact numbers on every platform).

pv_tables <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  f <- lm(yield ~ nitro * Variety + Block, data = d)
  list(wide = pm_publish(suppressMessages(predictmeans(f, "nitro:Variety", adj = "tukey")), caption = "Grain yield"),
       nested = pm_publish(suppressMessages(predictmeans(f, "nitro:Variety", atvar = "Variety", adj = "tukey"))),
       one = pm_publish(suppressMessages(predictmeans(f, "nitro", adj = "tukey"))))
}

## The text view's UTF-8 rule and dashes as ASCII (fixed strings: the same in any locale)
pv_ascii <- function(x) {
  for (ch in c("\u2500", "\u2013", "\u2212")) x <- gsub(ch, "-", x, fixed = TRUE)
  x
}

test_that("LaTeX and Markdown views are stable (snapshots)", {
  skip_on_cran()
  tb <- pv_tables()
  expect_snapshot(cat(format(tb$wide, "latex"), sep = "\n"))
  expect_snapshot(cat(format(tb$nested, "latex"), sep = "\n"))
  expect_snapshot(cat(format(tb$one, "markdown", letters = "column", ci = "joined"), sep = "\n"))
  # (the text view draws its rules and dashes in UTF-8 where the locale has it: folded to ASCII, one snapshot for all)
  expect_snapshot(cat(pv_ascii(capture.output(print(tb$nested))), sep = "\n"))
})

test_that("LaTeX escapes text, rotates outer labels that fit and uses group rows for those that do not", {
  skip_on_cran()
  expect_identical(pm_tex_escape("a_b & 5% <0.001 \u2013"), "a\\_b \\& 5\\% $<$0.001 --")
  tb <- pv_tables()
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  short <- pm_publish(suppressMessages(predictmeans(lm(yield ~ nitro * Variety + Block, data = d), "nitro:Variety",
                                                    atvar = "nitro", adj = "tukey")))
  tex <- format(short, "latex")
  expect_true(any(grepl("\\multirow{3}{*}{\\rotatebox[origin=c]{90}{0.2}}", tex, fixed = TRUE)))
  expect_false(any(grepl("\\multirow{", format(short, "latex", rotate = FALSE), fixed = TRUE)))
  tex2 <- format(tb$nested, "latex")                                  # "Golden Rain" is longer than 4 rows
  expect_true(any(grepl("\\multicolumn{5}{l}{\\textit{Golden Rain}}", tex2, fixed = TRUE)))
  expect_false(any(grepl("rotatebox", tex2, fixed = TRUE)))
  expect_true(any(grepl("\\begin{tablenotes}", tex, fixed = TRUE)))
})

test_that("the LaTeX table compiles (where pdflatex is installed)", {
  skip_on_cran()
  skip_if(!nzchar(Sys.which("pdflatex")), "no pdflatex")
  # (a TeX installation without these packages is a setup difference, not a failure; kpsewhich finds them)
  sty <- c("booktabs.sty", "multirow.sty", "graphicx.sty", "threeparttable.sty")
  found <- if (nzchar(Sys.which("kpsewhich"))) nzchar(suppressWarnings(system2("kpsewhich", sty, stdout = TRUE)))
  skip_if(length(found) < length(sty) || !all(found), "TeX packages booktabs, multirow, graphicx or threeparttable missing")
  tb <- pv_tables()
  dir <- tempfile()
  dir.create(dir)
  tex <- c("\\documentclass{article}", "\\usepackage{booktabs, multirow, graphicx, threeparttable}",
           "\\begin{document}", format(tb$wide, "latex"), format(tb$nested, "latex"), "\\end{document}")
  writeLines(tex, file.path(dir, "t.tex"))
  old <- setwd(dir)
  on.exit(setwd(old))
  system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", "t.tex"), stdout = FALSE, stderr = FALSE)
  expect_true(file.exists(file.path(dir, "t.pdf")))
})

test_that("knitr gives Markdown with superscripts and notes; pandoc keeps them in Word", {
  skip_on_cran()
  skip_if_not_installed("rmarkdown")
  skip_if_not(rmarkdown::pandoc_available())
  tb <- pv_tables()
  k <- knit_print.pm_publish(tb$one)
  expect_s3_class(k, "knit_asis")
  expect_match(k, "79.39^a^", fixed = TRUE)
  md <- tempfile(fileext = ".md")
  writeLines(format(tb$one, "markdown"), md)
  docx <- tempfile(fileext = ".docx")
  rmarkdown::pandoc_convert(md, to = "docx", output = docx)
  txt <- tempfile(fileext = ".txt")
  rmarkdown::pandoc_convert(docx, to = "plain", output = txt)
  plain <- readLines(txt)
  expect_true(any(grepl("Means sharing a letter", plain)))
})

test_that("the Word view (flextable) has the table's text, superscript letters, spans and notes", {
  skip_on_cran()
  skip_if_not_installed("flextable")
  tb <- pv_tables()
  g <- pm_publish_grid(tb$wide)
  ft <- flextable::as_flextable(tb$wide)
  expect_s3_class(ft, "flextable")
  body <- ft$body$dataset
  expect_identical(unname(as.matrix(body[, g$cols$key])), unname(g$text))
  ic <- flextable::information_data_chunk(ft)
  expect_identical(ic$txt[ic$.part == "header" & ic$.row_id == 1 & ic$.col_id == "b1"], "Variety")  # spanning
  expect_identical(nrow(ft$footer$dataset), length(g$notes))
  ch <- ic[ic$.part == "body" & ic$.row_id == 1 & ic$.col_id == "b1", ]
  expect_identical(ch$txt, c("80.00", "ab"))
  expect_identical(ch$vertical.align, c("baseline", "superscript"))
  expect_identical(ft$caption$value, "Grain yield")
  fn <- flextable::as_flextable(tb$nested)                             # long labels: merged, not rotated
  expect_identical(fn$body$dataset[[1]][1:4], rep("Golden Rain", 4))
  fc <- flextable::as_flextable(tb$one, letters = "column", ci = "joined")
  expect_identical(fc$body$dataset$let.est, c("a", "b", "c", "c"))
  docx <- tempfile(fileext = ".docx")
  flextable::save_as_docx(ft, fn, path = docx)
  expect_gt(file.size(docx), 0)
})
